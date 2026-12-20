#!/usr/bin/env python3
"""
Batch generation with vLLM over a prompts JSONL, sharded for a Horus map.

    split     check the prompts, number them and write N shard files (stdlib)
    generate  one shard through vLLM's LLM.chat, with an optional JSON schema
    merge     outputs in input order, stats per shard and one HTML report (stdlib)

Each prompts line is one JSON object:
    {"id": "...", "prompt": "..."}                     one user turn
    {"id": "...", "messages": [{"role": ..., "content": ...}, ...]}
"id" is optional (the line number is used). A system prompt given as a
parameter is put in front of rows that have no system message.

Usage:
    vllm_batch.py split --prompts p.jsonl --num_shards 2 --out shards/
    vllm_batch.py generate --shard shards/shard_00.jsonl --model_name M ... --out out/
    vllm_batch.py merge --results generated/ --outputs o.jsonl --stats s.json --report r.html
    vllm_batch.py selftest
"""

import argparse
import html
import json
import subprocess
import sys
import time
from pathlib import Path

ROLES = {"system", "user", "assistant"}


def param(value: str) -> str:
    """A number, string or choice parameter: the value itself or the file holding it."""
    try:
        is_file = Path(value).is_file()
    except OSError:  # a long literal value is not a valid file name
        is_file = False
    raw = Path(value).read_text().strip() if is_file else value
    try:
        parsed = json.loads(raw)
        return parsed if isinstance(parsed, str) else raw
    except json.JSONDecodeError:
        return raw


def read_number(value: str) -> float:
    return float(param(value))


def read_text(value: str) -> str:
    return param(value)


def to_messages(row: object, system: str) -> list[dict]:
    if not isinstance(row, dict):
        raise ValueError("each line must be a JSON object")
    if "messages" in row:
        msgs = row["messages"]
    elif "prompt" in row:
        msgs = [{"role": "user", "content": row["prompt"]}]
    else:
        raise ValueError('expected "prompt" or "messages"')
    ok = (
        isinstance(msgs, list)
        and msgs
        and all(isinstance(m, dict) and m.get("role") in ROLES and isinstance(m.get("content"), str) for m in msgs)
    )
    if not ok or msgs[-1]["role"] != "user":
        raise ValueError("messages must be role/content objects ending with a user turn")
    if system and msgs[0]["role"] != "system":
        msgs = [{"role": "system", "content": system}, *msgs]
    return msgs


# ---------------------------------------------------------------- split


def split(prompts: str, num_shards: int, system: str, out: str) -> dict:
    rows, errors = [], []
    for n, line in enumerate(Path(prompts).read_text().splitlines(), 1):
        if not line.strip():
            continue
        try:
            row = json.loads(line)
            rows.append({"index": len(rows), "id": str(row.get("id", n)), "messages": to_messages(row, system)})
        except (json.JSONDecodeError, ValueError) as e:
            errors.append(f"line {n}: {e}")
    if errors:
        sys.exit("prompts file has bad lines:\n" + "\n".join(errors[:20]))
    if not rows:
        sys.exit("prompts file is empty")
    ids = [r["id"] for r in rows]
    if len(set(ids)) != len(ids):
        sys.exit("ids must be unique")
    k = max(1, min(int(num_shards), len(rows)))
    Path(out).mkdir(parents=True, exist_ok=True)
    width = len(str(k - 1))
    for s in range(k):
        # Contiguous blocks keep each shard's rows in input order.
        lo, hi = s * len(rows) // k, (s + 1) * len(rows) // k
        with open(Path(out) / f"shard_{s:0{width}d}.jsonl", "w") as f:
            f.writelines(json.dumps(r) + "\n" for r in rows[lo:hi])
    print(f"{len(rows)} prompts in {k} shards")
    return {"rows": len(rows), "shards": k}


# ---------------------------------------------------------------- generate


def gpu_info() -> dict:
    try:
        q = subprocess.run(
            ["nvidia-smi", "--query-gpu=name,driver_version,memory.total", "--format=csv,noheader"],
            capture_output=True,
            text=True,
            check=True,
        ).stdout.strip()
        name, driver, mem = [x.strip() for x in q.splitlines()[0].split(",")]
        return {"gpu": name, "driver": driver, "gpu_memory": mem}
    except (OSError, subprocess.CalledProcessError, ValueError):
        return {"gpu": "none", "driver": None, "gpu_memory": None}


def check_reply(text: str, finish_reason: str | None, validate=None) -> tuple[object, str | None]:
    """Parse a reply; return (parsed JSON or None, error or None). validate raises on a schema mismatch."""
    if finish_reason == "length":
        return None, "truncated at max_tokens"
    if validate is None:
        return None, None
    try:
        parsed = json.loads(text)
    except json.JSONDecodeError:
        return None, "not valid JSON"
    try:
        validate(parsed)
    except Exception as e:  # jsonschema.ValidationError
        return parsed, f"does not match the schema: {getattr(e, 'message', e)}"[:300]
    return parsed, None


def too_long(prompt_tokens: list[int], max_tokens: int, max_model_len: int) -> set[int]:
    """Positions of prompts that leave no room for a full reply within max_model_len."""
    return {i for i, n in enumerate(prompt_tokens) if n + max_tokens > max_model_len}


def generate(a: argparse.Namespace) -> None:
    t0 = time.time()
    info = gpu_info()
    print(f"GPU {info['gpu']}, driver {info['driver']}", flush=True)

    import torch
    import vllm
    from vllm import LLM, SamplingParams
    from vllm.sampling_params import StructuredOutputsParams

    rows = [json.loads(x) for x in Path(a.shard).read_text().splitlines() if x.strip()]
    fmt = read_text(a.output_format)
    structured = validate = None
    if fmt == "json":
        import jsonschema  # installed with vLLM

        schema = json.loads(Path(a.schema).read_text())
        validate = jsonschema.validators.validator_for(schema)(schema).validate
        structured = StructuredOutputsParams(json=schema)

    t_load = time.time()
    model = read_text(a.model_name)
    max_model_len = int(read_number(a.max_model_len))
    max_tokens = int(read_number(a.max_tokens))
    llm = LLM(model=model, max_model_len=max_model_len, seed=int(read_number(a.seed)))
    load_s = time.time() - t_load

    # One prompt at or over max_model_len makes vLLM reject the whole chat()
    # call, so count tokens with the chat template and hold those rows back.
    from transformers import AutoTokenizer

    tok = AutoTokenizer.from_pretrained(model)
    counts = [
        len(
            tok.encode(
                tok.apply_chat_template(r["messages"], tokenize=False, add_generation_prompt=True),
                add_special_tokens=False,
            )
        )
        for r in rows
    ]
    skip = too_long(counts, max_tokens, max_model_len)
    send = [r for i, r in enumerate(rows) if i not in skip]

    # Every sampling field is set here: passing SamplingParams drops the
    # model's generation_config defaults, and max_tokens would default to 16.
    params = SamplingParams(
        temperature=read_number(a.temperature),
        top_p=1.0,
        max_tokens=max_tokens,
        seed=int(read_number(a.seed)),
        structured_outputs=structured,
    )
    t_gen = time.time()
    outs = llm.chat([r["messages"] for r in send], params, use_tqdm=False) if send else []
    gen_s = time.time() - t_gen
    by_index = {r["index"]: o for r, o in zip(send, outs, strict=True)}

    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    prompt_tok = gen_tok = failed = 0
    with open(out / "outputs.jsonl", "w") as f:
        for i, r in enumerate(rows):
            o = by_index.get(r["index"])
            if o is None:
                rec = {
                    "index": r["index"],
                    "id": r["id"],
                    "output": "",
                    "finish_reason": None,
                    "prompt_tokens": counts[i],
                    "output_tokens": 0,
                }
                error = f"prompt too long: {counts[i]} tokens + {max_tokens} reply > {max_model_len}"
            else:
                c = o.outputs[0]
                rec = {
                    "index": r["index"],
                    "id": r["id"],
                    "output": c.text,
                    "finish_reason": c.finish_reason,
                    "prompt_tokens": len(o.prompt_token_ids),
                    "output_tokens": len(c.token_ids),
                }
                parsed, error = check_reply(c.text, c.finish_reason, validate)
                if parsed is not None:
                    rec["json"] = parsed
            rec["error"] = error
            failed += error is not None
            prompt_tok += rec["prompt_tokens"] if o is not None else 0
            gen_tok += rec["output_tokens"]
            f.write(json.dumps(rec, ensure_ascii=False) + "\n")

    cache = llm.llm_engine.vllm_config.cache_config
    stats = {
        "shard": Path(a.shard).name,
        "requests": len(rows),
        "failed": failed,
        "prompt_tokens": prompt_tok,
        "output_tokens": gen_tok,
        "load_seconds": round(load_s, 1),
        "generate_seconds": round(gen_s, 2),
        "wall_seconds": round(time.time() - t0, 1),
        "output_tokens_per_s": round(gen_tok / gen_s, 1) if gen_s else None,
        "total_tokens_per_s": round((prompt_tok + gen_tok) / gen_s, 1) if gen_s else None,
        "requests_per_s": round(len(send) / gen_s, 2) if gen_s else None,
        "kv_cache_tokens": getattr(cache, "kv_cache_size_tokens", None),
        "too_long": len(skip),
        "settings": {
            "model": model,
            "max_model_len": max_model_len,
            "max_tokens": max_tokens,
            "temperature": read_number(a.temperature),
            "output_format": fmt,
        },
        "versions": {"vllm": vllm.__version__, "torch": torch.__version__, "cuda": torch.version.cuda},
        **info,
    }
    (out / "stats.json").write_text(json.dumps(stats, indent=2))
    print(json.dumps(stats, indent=2))


# ---------------------------------------------------------------- merge


def merge(results: str, outputs: str, stats_path: str, report: str) -> dict:
    recs, shards = [], []
    dirs = [p for p in Path(results).iterdir() if p.is_dir()]
    for d in sorted(dirs, key=lambda p: (not p.name.isdigit(), int(p.name) if p.name.isdigit() else 0, p.name)):
        shards.append(json.loads((d / "stats.json").read_text()))
        recs += [json.loads(x) for x in (d / "outputs.jsonl").read_text().splitlines() if x.strip()]
    recs.sort(key=lambda r: r["index"])
    Path(outputs).parent.mkdir(parents=True, exist_ok=True)
    with open(outputs, "w") as f:
        f.writelines(json.dumps({k: v for k, v in r.items() if k != "index"}, ensure_ascii=False) + "\n" for r in recs)
    gen_s = sum(s["generate_seconds"] for s in shards)
    out_tok = sum(s["output_tokens"] for s in shards)
    total = {
        "requests": len(recs),
        "failed": sum(r["error"] is not None for r in recs),
        "too_long": sum(s.get("too_long", 0) for s in shards),
        "shards": len(shards),
        "prompt_tokens": sum(s["prompt_tokens"] for s in shards),
        "output_tokens": out_tok,
        "generate_seconds": round(gen_s, 2),
        "load_seconds": round(sum(s["load_seconds"] for s in shards), 1),
        "wall_seconds": round(sum(s["wall_seconds"] for s in shards), 1),
        "output_tokens_per_s": round(out_tok / gen_s, 1) if gen_s else None,
    }
    doc = {"total": total, "shards": shards}
    Path(stats_path).parent.mkdir(parents=True, exist_ok=True)
    Path(stats_path).write_text(json.dumps(doc, indent=2))
    Path(report).parent.mkdir(parents=True, exist_ok=True)
    Path(report).write_text(render(doc, recs))
    print(json.dumps(total, indent=2))
    return doc


def render(doc: dict, recs: list[dict]) -> str:
    e = html.escape
    t, shards = doc["total"], doc["shards"]
    first = shards[0] if shards else {}
    cols = [
        "shard",
        "requests",
        "failed",
        "too_long",
        "prompt_tokens",
        "output_tokens",
        "load_seconds",
        "generate_seconds",
        "wall_seconds",
        "output_tokens_per_s",
        "requests_per_s",
        "kv_cache_tokens",
    ]
    head = "".join(f"<th>{e(c.replace('_', ' '))}</th>" for c in cols)
    body = "".join("<tr>" + "".join(f"<td>{e(str(s.get(c)))}</td>" for c in cols) + "</tr>" for s in shards)
    sample = "".join(
        f"<tr><td>{e(r['id'])}</td><td>{e(r['finish_reason'] or '')}</td><td><pre>{e(r['output'])}</pre></td>"
        f"<td>{e(r['error'] or '')}</td></tr>"
        for r in recs[:8]
    )
    failed = [r for r in recs if r["error"]]
    fails = "".join(f"<li>{e(r['id'])}: {e(r['error'])}</li>" for r in failed[:50]) or "<li>none</li>"
    setting = "".join(f"<li>{e(k)}: {e(str(v))}</li>" for k, v in first.get("settings", {}).items())
    hw = (
        f"{e(str(first.get('gpu')))}, driver {e(str(first.get('driver')))}, "
        f"vLLM {e(str(first.get('versions', {}).get('vllm')))}, torch {e(str(first.get('versions', {}).get('torch')))}"
    )
    return f"""<!doctype html><html><head><meta charset="utf-8"><title>vLLM batch generation</title>
<style>body{{font:14px system-ui,sans-serif;max-width:1100px;margin:2rem auto;padding:0 1rem}}
table{{border-collapse:collapse;width:100%}}td,th{{border:1px solid #ddd;padding:4px 6px;text-align:left;vertical-align:top}}
pre{{white-space:pre-wrap;margin:0}}.k{{display:inline-block;margin-right:2rem}}.k b{{font-size:1.4rem;display:block}}</style></head>
<body><h1>vLLM batch generation</h1>
<p><span class="k"><b>{t["requests"]}</b>requests</span><span class="k"><b>{t["failed"]}</b>failed</span>
<span class="k"><b>{t["output_tokens"]}</b>output tokens</span><span class="k"><b>{t["output_tokens_per_s"]}</b>output tokens/s</span>
<span class="k"><b>{t["generate_seconds"]} s</b>generation</span><span class="k"><b>{t["load_seconds"]} s</b>model load</span></p>
<h2>Shards</h2><table><tr>{head}</tr>{body}</table>
<h2>Settings and hardware</h2><ul>{setting}<li>{hw}</li></ul>
<h2>Failures</h2><ul>{fails}</ul>
<h2>First outputs</h2><table><tr><th>id</th><th>finish</th><th>output</th><th>error</th></tr>{sample}</table>
</body></html>"""


# ---------------------------------------------------------------- selftest


def selftest() -> None:
    import tempfile

    assert param("x" * 600) == "x" * 600

    # replies: cut, not JSON, wrong schema, good; prompts that leave no room for the reply
    def need_a(doc):
        if "a" not in doc:
            raise ValueError("'a' is a required property")

    assert check_reply('{"a": 1}', "length", need_a) == (None, "truncated at max_tokens")
    assert check_reply("{oops", "stop", need_a) == (None, "not valid JSON")
    assert check_reply('{"b": 1}', "stop", need_a)[1].startswith("does not match the schema")
    assert check_reply('{"a": 1}', "stop", need_a) == ({"a": 1}, None)
    assert check_reply("free text", "stop") == (None, None)
    assert too_long([100, 3840, 3841, 5000], 256, 4096) == {2, 3}
    with tempfile.TemporaryDirectory() as tmp:
        p = Path(tmp)
        lines = [json.dumps({"id": f"r{i}", "prompt": f"q{i}"}) for i in range(5)]
        lines.append(json.dumps({"messages": [{"role": "system", "content": "s"}, {"role": "user", "content": "x"}]}))
        (p / "in.jsonl").write_text("\n".join(lines) + "\n\n")
        assert split(str(p / "in.jsonl"), 4, "SYS", str(p / "shards")) == {"rows": 6, "shards": 4}
        files = sorted((p / "shards").iterdir())
        rows = [json.loads(x) for f in files for x in f.read_text().splitlines()]
        assert [r["index"] for r in rows] == list(range(6))
        assert rows[0]["messages"][0] == {"role": "system", "content": "SYS"}
        assert rows[5]["messages"][0]["content"] == "s" and len(rows[5]["messages"]) == 2
        assert rows[5]["id"] == "6"  # no id: the line number
        # merge restores input order across shards
        for i, f in enumerate(reversed(files)):
            d = p / "gen" / f"{i:02d}"
            d.mkdir(parents=True)
            part = [json.loads(x) for x in f.read_text().splitlines()]
            recs = [
                {"index": r["index"], "id": r["id"], "output": "{}", "finish_reason": "stop", "error": None}
                for r in part
            ]
            if part[0]["index"] == 0:
                recs[0]["error"] = "not valid JSON"
            (d / "outputs.jsonl").write_text("\n".join(json.dumps(r) for r in recs))
            stat = {"prompt_tokens": 3, "output_tokens": 4, "generate_seconds": 1.0, "load_seconds": 2.0}
            (d / "stats.json").write_text(json.dumps({**stat, "wall_seconds": 3.0, "shard": f.name}))
        doc = merge(str(p / "gen"), str(p / "o.jsonl"), str(p / "s.json"), str(p / "r.html"))
        out = [json.loads(x) for x in (p / "o.jsonl").read_text().splitlines()]
        assert [r["id"] for r in out] == ["r0", "r1", "r2", "r3", "r4", "6"]
        assert doc["total"]["failed"] == 1 and doc["total"]["output_tokens_per_s"] == 4.0
    print("selftest ok")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("split")
    s.add_argument("--prompts", required=True)
    s.add_argument("--num_shards", required=True)
    s.add_argument("--system_prompt", required=True)
    s.add_argument("--out", required=True)
    g = sub.add_parser("generate")
    for k in ("shard", "model_name", "output_format", "schema", "max_model_len"):
        g.add_argument(f"--{k}", required=True)
    for k in ("max_tokens", "temperature", "seed", "out"):
        g.add_argument(f"--{k}", required=True)
    m = sub.add_parser("merge")
    for k in ("results", "outputs", "stats", "report"):
        m.add_argument(f"--{k}", required=True)
    sub.add_parser("selftest")
    a = ap.parse_args()
    if a.cmd == "split":
        split(a.prompts, int(read_number(a.num_shards)), read_text(a.system_prompt), a.out)
    elif a.cmd == "generate":
        generate(a)
    elif a.cmd == "merge":
        merge(a.results, a.outputs, a.stats, a.report)
    else:
        selftest()


if __name__ == "__main__":
    main()
