"""EIS circuit fit sweep steps: fit every spectrum in one file, then summarise every file.

Files load with praxis load_data (Bio-Logic .mpr through galvani; .csv or
.txt with frequency, Re(Z) and -Im(Z) or Im(Z) columns). A file with several
spectra (EC-Lab 'cycle number') gives one fit per spectrum. Each spectrum:
inductive points (Im Z > 0) dropped with impedance.py ignoreBelowX, a
lin-KK validity test (impedance.py linKK, c = 0.85), then a CustomCircuit fit
with initial values guessed from the data. Fits weight each point by 1/|Z|
by default; impedance.py's own default is unweighted, which lets the large
low-frequency impedances dominate.

Usage:
    eis.py fit --file FILE --out DIR [--circuit 'R0-p(R1,CPE1)-W1'] [--weighting modulus|none] [--style nature]
    eis.py summary --results DIR --out-csv FILE --out-figure FILE [--style nature]
    eis.py --selftest
"""

import argparse
import csv
import json
import re
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import impedance.models.circuits.elements as _elements
from impedance.models.circuits import CustomCircuit
from impedance.models.circuits.fitting import extract_circuit_elements
from impedance.preprocessing import ignoreBelowX
from impedance.validation import linKK
from praxis.core.loader import load_data
from praxis.core.utils import apply_style

# impedance.py 1.7.1 builds circuit strings from NumPy scalars and eval()s them in
# a namespace without `np`; under NumPy 2 their repr is `np.float64(...)`, so linKK
# raises NameError. Adding `np` to that namespace restores the 1.x behaviour.
_elements.circuit_elements.setdefault("np", np)

KK_MAX_RESIDUAL_PCT = 1.0  # lin-KK residuals above this (% of |Z|) mark a spectrum as suspect
KK_MIN_M = 8  # fewer RC elements than this: lin-KK stopped too early to judge


def _col(df: pd.DataFrame, *patterns: str) -> str | None:
    for p in patterns:
        for c in df.columns:
            if re.search(p, str(c), re.IGNORECASE):
                return c
    return None


def spectra(path: Path):
    """Yield (label, frequencies, complex Z) for each spectrum in a file."""
    df = load_data(path)
    f = _col(df, r"^freq")
    re_ = _col(df, r"^re\(z\)", r"z'?\s*real|^z'\s*(\(|/|$)|zreal")
    im_neg = _col(df, r"^-im\(z\)", r"^-z''")
    im = None if im_neg else _col(df, r"^im\(z\)", r"z''|zimag|z_imag")
    if not f or not re_ or not (im_neg or im):
        raise ValueError(f"{path.name}: need frequency, Re(Z) and Im(Z) columns, got {list(df.columns)}")
    z = df[re_].to_numpy(float) + 1j * (-df[im_neg].to_numpy(float) if im_neg else df[im].to_numpy(float))
    groups = df["cycle number"].to_numpy() if "cycle number" in df.columns else np.ones(len(df))
    for g in pd.unique(groups):
        m = groups == g
        label = f"{path.stem}_c{int(g)}" if len(pd.unique(groups)) > 1 else path.stem
        fr, zz = df[f].to_numpy(float)[m], z[m]
        keep = (fr > 0) & np.isfinite(zz)
        yield label, fr[keep], zz[keep]


def initial_guess(circuit: str, f: np.ndarray, z: np.ndarray) -> list[float]:
    """Order-of-magnitude starting values per element from the spectrum."""
    r_hf = float(z.real[np.argmax(f)])
    arc = max(float(z.real.max() - z.real.min()), 1e-3 * max(abs(r_hf), 1e-3))
    f_apex = float(f[np.argmax(-z.imag)])
    guess, n_r = [], 0
    for el in extract_circuit_elements(circuit):
        kind = re.match(r"[A-Za-z]+", el).group()
        if kind == "R":
            guess.append(max(r_hf, 1e-6) if n_r == 0 else arc / 2)
            n_r += 1
        elif kind == "C":
            guess.append(1 / (2 * np.pi * f_apex * arc / 2))
        elif kind == "CPE":
            guess += [1 / (2 * np.pi * f_apex * arc / 2), 0.9]
        elif kind == "W":
            guess.append(arc / 10)
        elif kind in ("Wo", "Ws"):
            guess += [arc / 2, 1.0]
        elif kind == "L":
            guess.append(1e-7)
        else:
            raise ValueError(f"No starting value rule for element {el}; use R, C, CPE, W, Wo, Ws or L")
    return guess


def fit_spectrum(label, f, z, circuit, weighting):
    f, z = ignoreBelowX(f, z)
    if f.size < 8:
        return None, {"spectrum": label, "points": int(f.size), "status": "too few capacitive points"}
    order = np.argsort(f)[::-1]
    f, z = f[order], z[order]
    M, mu, z_kk, res_real, res_imag = linKK(f, z, c=0.85, max_M=50, fit_type="complex", add_cap=True)
    kk_max = float(100 * max(np.abs(res_real).max(), np.abs(res_imag).max()))
    cc = CustomCircuit(circuit, initial_guess=initial_guess(circuit, f, z))
    cc.fit(f, z, weight_by_modulus=(weighting == "modulus"))  # impedance.py default maxfev (1e5)
    z_fit = cc.predict(f)
    w = np.abs(z) if weighting == "modulus" else np.ones(f.size)
    chi2 = float(np.sum((np.abs(z - z_fit) / w) ** 2) / max(1, 2 * f.size - len(cc.parameters_)))
    names, units = cc.get_param_names()
    row = {"spectrum": label, "points": int(f.size), "f_min_Hz": float(f.min()), "f_max_Hz": float(f.max()),
           "kk_M": int(M), "kk_mu": round(float(mu), 3), "kk_max_residual_pct": round(kk_max, 3),
           # The mu criterion can stop lin-KK after a handful of RC elements; that residual is no verdict.
           "kk_ok": (kk_max <= KK_MAX_RESIDUAL_PCT) if M >= KK_MIN_M else None, "circuit": circuit, "weighting": weighting,
           "chi2_reduced": float(f"{chi2:.3e}"), "status": "fitted"}
    conf = cc.conf_ if cc.conf_ is not None else [np.nan] * len(names)
    for n, u, v, e in zip(names, units, cc.parameters_, conf):
        row[f"{n} ({u})"] = float(f"{v:.5g}")
        row[f"{n} stderr"] = float(f"{e:.2g}") if np.isfinite(e) else None
    return (f, z, z_fit), row


def fit_file(path: Path, out: Path, circuit: str, weighting: str, style: str):
    out.mkdir(parents=True, exist_ok=True)
    apply_style(style)
    rows = []
    for label, f, z in spectra(path):
        data, row = fit_spectrum(label, f, z, circuit, weighting)
        rows.append(row)
        if data is None:
            continue
        f, z, z_fit = data
        fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.0, 2.8))
        a1.plot(z.real, -z.imag, "o", ms=2, label="data")
        a1.plot(z_fit.real, -z_fit.imag, "-", lw=0.8, label="fit")
        a1.set_aspect("equal", adjustable="datalim")  # Nyquist needs equal axes or arcs look like ellipses
        a1.set_xlabel("Z' (Ω)")
        a1.set_ylabel("−Z'' (Ω)")
        a1.legend(frameon=False)
        a2.loglog(f, np.abs(z), "o", ms=2)
        a2.loglog(f, np.abs(z_fit), "-", lw=0.8)
        a2.set_xlabel("Frequency (Hz)")
        a2.set_ylabel("|Z| (Ω)")
        a3 = a2.twinx()
        a3.semilogx(f, -np.angle(z, deg=True), "s", ms=1.5, color="C2")
        a3.semilogx(f, -np.angle(z_fit, deg=True), "-", lw=0.6, color="C2")
        a3.set_ylabel("−Phase (°)")
        fig.suptitle(f"{label}  {circuit}  KK max {row['kk_max_residual_pct']:.2f} %", fontsize=6)
        fig.tight_layout()
        fig.savefig(out / f"{label}.png", bbox_inches="tight")
        fig.savefig(out / f"{label}.svg", bbox_inches="tight")
        plt.close(fig)
        pd.DataFrame({"freq_Hz": f, "z_real": z.real, "z_imag": z.imag,
                      "fit_real": z_fit.real, "fit_imag": z_fit.imag}).to_csv(out / f"{label}.csv", index=False)
    (out / "fits.json").write_text(json.dumps(rows, indent=2))
    print(json.dumps(rows))


def summary(results: Path, out_csv: Path, out_fig: Path, style: str):
    rows = [r for p in sorted(results.glob("*/fits.json")) for r in json.loads(p.read_text())]
    if not rows:
        sys.exit(f"No fits.json under {results}")
    cols = list(dict.fromkeys(k for r in rows for k in r))
    out_csv.parent.mkdir(parents=True, exist_ok=True)
    with open(out_csv, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols)
        w.writeheader()
        w.writerows(rows)
    apply_style(style)
    fig, ax = plt.subplots()
    for p in sorted(results.glob("*/*.csv")):
        d = pd.read_csv(p)
        ax.plot(d["z_real"], -d["z_imag"], "o", ms=1.2, label=p.stem[:30])
        ax.plot(d["fit_real"], -d["fit_imag"], "-", lw=0.5, color="0.3")
    ax.set_aspect("equal", adjustable="datalim")
    ax.set_xlabel("Z' (Ω)")
    ax.set_ylabel("−Z'' (Ω)")
    ax.legend(frameon=False, fontsize=4)
    out_fig.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_fig, bbox_inches="tight")
    plt.close(fig)


def selftest():
    # Synthetic R0-p(R1,CPE1) spectrum; the fit must recover R0 and R1 within 1 %.
    f = np.logspace(5, -1, 50)
    true = CustomCircuit("R0-p(R1,CPE1)", initial_guess=[10.0, 50.0, 1e-4, 0.85])
    z = true.predict(f, use_initial=True)
    data, row = fit_spectrum("synthetic", f, z, "R0-p(R1,CPE1)", "modulus")
    assert abs(row["R0 (Ohm)"] - 10) < 0.1 and abs(row["R1 (Ohm)"] - 50) < 0.5, row
    hdr = pd.DataFrame(columns=["Freq (Hz)", "Z' (Ohm)", "Z'' (Ohm)"])
    assert _col(hdr, r"^re\(z\)", r"z'?\s*real|^z'\s*(\(|/|$)|zreal") == "Z' (Ohm)"
    print("selftest ok")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", nargs="?", choices=["fit", "summary"])
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--file", type=Path)
    ap.add_argument("--out", type=Path)
    ap.add_argument("--circuit", default="R0-p(R1,CPE1)-W1")
    ap.add_argument("--weighting", choices=["modulus", "none"], default="modulus")
    ap.add_argument("--style", default="nature")
    ap.add_argument("--results", type=Path)
    ap.add_argument("--out-csv", type=Path)
    ap.add_argument("--out-figure", type=Path)
    a = ap.parse_args()
    if Path(a.circuit).is_file():  # the platform may hand over the parameter file instead of its value
        text = Path(a.circuit).read_text().strip()
        a.circuit = json.loads(text) if text.startswith('"') else text
    if a.selftest:
        selftest()
    elif a.cmd == "fit":
        fit_file(a.file, a.out, a.circuit, a.weighting, a.style)
    elif a.cmd == "summary":
        summary(a.results, a.out_csv, a.out_figure, a.style)
    else:
        ap.error("give a command or --selftest")
