"""Tests for log joining, the time window and DCD time in namd_report.py.

Synthetic logs cover the cases the sample runs do not: column changes,
restarts that overlap, minimisation lines and segments that restart at step 0.
"""

import argparse
import json
import shutil
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))  # namd_report.py sits next to this file

import pytest
from namd_report import analyse, analyse_trajectory, join_pieces, parse_log, window_stats

EXAMPLES = Path(__file__).parent.parent / "examples" / "runs"


def _log(path: Path, steps, dt=2.0, first=0, total="TOTAL3", minimise=0) -> Path:
    lines = [f"Info: TIMESTEP {dt}", f"Info: FIRST TIMESTEP {first}"]
    lines.append(f"ETITLE: TS TEMP POTENTIAL {total}")
    if minimise:
        lines.append(f"TCL: Minimizing for {minimise} steps")
        lines += [f"ENERGY: {s} 0.0 -9000.0 -9000.0" for s in range(first, first + minimise + 1, 100)]
        first += minimise
    lines.append("TCL: Running for 1000 steps")
    lines += [f"ENERGY: {s} 300.0 -1000.0 -500.0" for s in steps]
    lines.append("WallClock: 10.0  CPUTime: 10.0  Memory: 100 MB")
    path.write_text("\n".join(lines) + "\n")
    return path


def test_column_change_keeps_every_piece_on_the_time_axis(tmp_path: Path) -> None:
    pieces = [
        parse_log(_log(tmp_path / "a.log", range(0, 500_001, 50_000))),
        parse_log(_log(tmp_path / "b.log", range(0, 500_001, 50_000), total="TOTALAVG")),
        parse_log(_log(tmp_path / "c.log", range(0, 500_001, 50_000))),
    ]
    header, rows, notes = join_pieces(pieces)
    assert rows[-1][0] == pytest.approx(3.0)  # three 1 ns pieces
    assert "TOTAL3" in header and "TOTALAVG" in header
    middle = [r for r in rows if r[1] == 1.0]
    assert middle and all(r[header.index("TOTAL3")] != r[header.index("TOTAL3")] for r in middle)  # NaN
    assert not notes


def test_overlapping_restart_replaces_the_earlier_rows(tmp_path: Path) -> None:
    # The first run crashed after step 600; the restart file was written at step 400.
    a = parse_log(_log(tmp_path / "a.log", range(0, 601, 100)))
    b = parse_log(_log(tmp_path / "b.log", range(400, 1001, 100), first=400))
    header, rows, notes = join_pieces([a, b])
    steps = [r[header.index("TS")] for r in rows]
    assert steps == list(range(0, 1001, 100))
    assert rows[-1][0] == pytest.approx(1000 * 2e-6)
    assert "replacing 3 earlier energy lines" in notes[0]


def test_minimisation_lines_stay_off_the_time_axis(tmp_path: Path) -> None:
    piece = parse_log(_log(tmp_path / "a.log", range(10_000, 11_001, 100), dt=1.0, minimise=10_000))
    assert piece["minimisation_rows"] == 101
    header, rows, _ = join_pieces([piece])
    assert rows[0][header.index("TEMP")] == 300.0
    assert rows[-1][0] == pytest.approx(1000 * 1e-6)


def test_window_is_a_fraction_of_time_not_of_samples() -> None:
    # Dense samples in the first ns, sparse in the second: the last half of the time is 6 samples.
    t = [i * 0.01 for i in range(100)] + [1.0 + i * 0.2 for i in range(6)]
    stats = window_stats(t, [1.0] * len(t), 0.5)
    assert stats["from_ns"] >= 1.0 - 1e-9
    assert stats["samples"] == 6


def test_two_dcd_segments_give_one_time_axis(tmp_path: Path) -> None:
    src = EXAMPLES / "kcsa-production"
    run = tmp_path / "run"
    run.mkdir()
    shutil.copy(src / "kcsa_ca.pdb", run / "kcsa_ca.pdb")
    shutil.copy(src / "kcsa_ca.dcd", run / "seg_1.dcd")
    shutil.copy(src / "kcsa_ca.dcd", run / "seg_2.dcd")
    out = tmp_path / "out"
    out.mkdir()
    res = analyse_trajectory(run, "name CA", out)
    times = [float(line.split(",")[1]) for line in (out / "trajectory.csv").read_text().splitlines()[1:]]
    assert res["frames"] == len(times) and res["dcd_files"] == 2
    assert all(b > a for a, b in zip(times, times[1:]))


def test_failed_analysis_writes_its_reason(tmp_path: Path) -> None:
    import namd_report

    out = tmp_path / "out"
    argv = sys.argv
    sys.argv = ["namd_report.py", "analyse", "--run", str(tmp_path / "missing"), "--out", str(out)]
    try:
        namd_report.main()
    finally:
        sys.argv = argv
    status = json.loads((out / "result.json").read_text())["status"]
    assert status.startswith("failed: FileNotFoundError")


def test_sample_runs_still_match_the_readme(tmp_path: Path) -> None:
    out = tmp_path / "prod"
    analyse(argparse.Namespace(run=EXAMPLES / "kcsa-production", selection="name CA", window=0.5, out=out))
    res = json.loads((out / "result.json").read_text())
    assert res["simulated_ns"] == pytest.approx(20.0, abs=1e-3)
    assert res["equilibration"]["TEMP"]["from_ns"] == pytest.approx(10.0, abs=0.05)
