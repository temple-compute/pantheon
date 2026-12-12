#!/usr/bin/env python3
"""
Check a JSONL fine-tuning dataset, turn every row into chat messages and
split off a held-out evaluation set. Standard library only.

Each line is one JSON object in one of three shapes:
    {"messages": [{"role": "user", "content": "..."}, {"role": "assistant", "content": "..."}]}
    {"prompt": "...", "completion": "..."}
    {"instruction": "...", "input": "...", "output": "..."}    (input optional)
The last assistant message is what the model learns to write.

Usage:
    prepare.py --data data.jsonl --eval_size 100 --seed 42 --train train.jsonl --eval eval.jsonl
    prepare.py --selftest
"""

import argparse
import json
import random
import sys

ROLES = {"system", "user", "assistant"}


def to_messages(row: object) -> list[dict]:
    """One dataset row as a chat, ending with the assistant reply to learn."""
    if not isinstance(row, dict):
        raise ValueError("each line must be a JSON object")
    if "messages" in row:
        msgs = row["messages"]
    elif "prompt" in row and "completion" in row:
        msgs = [{"role": "user", "content": row["prompt"]}, {"role": "assistant", "content": row["completion"]}]
    elif "instruction" in row and "output" in row:
        user = row["instruction"] + (f"\n\n{row['input']}" if row.get("input") else "")
        msgs = [{"role": "user", "content": user}, {"role": "assistant", "content": row["output"]}]
    else:
        raise ValueError('expected "messages", "prompt" + "completion", or "instruction" + "output"')
    ok = isinstance(msgs, list) and len(msgs) >= 2 and all(
        isinstance(m, dict) and m.get("role") in ROLES and isinstance(m.get("content"), str) for m in msgs
    )
    if not ok or msgs[-1]["role"] != "assistant":
        raise ValueError('"messages" must be {"role", "content"} objects ending with an assistant reply')
    return [{"role": m["role"], "content": m["content"]} for m in msgs]


def selftest() -> None:
    chat = [{"role": "user", "content": "q"}, {"role": "assistant", "content": "a"}]
    assert to_messages({"messages": chat}) == chat
    assert to_messages({"prompt": "q", "completion": "a"}) == chat
    assert to_messages({"instruction": "q", "input": "", "output": "a"}) == chat
    assert to_messages({"instruction": "q", "input": "x", "output": "a"})[0]["content"] == "q\n\nx"
    for bad in ({"text": "q"}, {"messages": chat[:1]}, {"messages": chat[::-1]}, ["q", "a"]):
        try:
            to_messages(bad)
        except ValueError:
            continue
        raise AssertionError(f"accepted {bad}")


def main() -> None:
    if "--selftest" in sys.argv:
        selftest()
        return
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", required=True)
    ap.add_argument("--eval_size", type=float, required=True)
    ap.add_argument("--seed", type=float, default=42)
    ap.add_argument("--train", required=True)
    ap.add_argument("--eval", required=True)
    args = ap.parse_args()

    rows = []
    with open(args.data, encoding="utf-8") as f:
        for n, line in enumerate(f, 1):
            if not line.strip():
                continue
            try:
                rows.append(to_messages(json.loads(line)))
            except (json.JSONDecodeError, ValueError) as e:
                sys.exit(f"{args.data} line {n}: {e}")

    eval_size = int(args.eval_size)
    if not 1 <= eval_size < len(rows):
        sys.exit(f"eval_size must be between 1 and {len(rows) - 1} for {len(rows)} rows, got {eval_size}")
    random.Random(int(args.seed)).shuffle(rows)
    for path, part in ((args.eval, rows[:eval_size]), (args.train, rows[eval_size:])):
        with open(path, "w", encoding="utf-8") as f:
            f.writelines(json.dumps({"messages": m}, ensure_ascii=False) + "\n" for m in part)
    print(f"{len(rows)} rows: {len(rows) - eval_size} train, {eval_size} held out")


if __name__ == "__main__":
    main()
