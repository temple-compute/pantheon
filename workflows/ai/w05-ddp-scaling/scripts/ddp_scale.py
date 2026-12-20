#!/usr/bin/env python3
"""
DDP scaling test with checkpoint and resume, in one file.

Launcher (default): train with N processes through torchrun, save a
torch.distributed.checkpoint (DCP) checkpoint half way, resume from it in a
second torchrun launch, and write result.json:
    ddp_scale.py --procs 4 --data text.txt --device cpu --out slot/
    ddp_scale.py --procs 1 --data text.txt --device cuda --bf16 --peak_tflops 121 --out gpu/
--procs is a number or a file holding one (a map item).

Worker (started by torchrun, one per process): train a small character-level
Transformer with DistributedDataParallel from a global step to --stop_at,
save or load the DCP checkpoint, and write throughput for that launch.
The backend follows the device: NCCL on CUDA (one process per GPU), gloo on CPU.
"""

import argparse
import json
import os
import shutil
import statistics
import subprocess
import sys
import time
from pathlib import Path

import torch
import torch.distributed as dist
import torch.distributed.checkpoint as dcp
import torch.nn as nn
import torch.nn.functional as F
from torch.distributed.checkpoint.state_dict import get_state_dict, set_state_dict
from torch.distributed.checkpoint.stateful import Stateful
from torch.nn.parallel import DistributedDataParallel as DDP
from torch.utils.data import DataLoader, Dataset, DistributedSampler

WARMUP = 5  # steps per launch left out of the throughput


class Windows(Dataset):
    """Non-overlapping windows of seq_len + 1 characters: input and next-character target."""

    def __init__(self, ids, seq_len):
        self.ids, self.seq_len = ids, seq_len

    def __len__(self):
        return (len(self.ids) - 1) // self.seq_len

    def __getitem__(self, i):
        chunk = self.ids[i * self.seq_len : i * self.seq_len + self.seq_len + 1]
        return chunk[:-1], chunk[1:]


class TinyGPT(nn.Module):
    """Decoder-only Transformer: token and position embeddings, pre-norm blocks, causal mask."""

    def __init__(self, vocab, seq_len, d_model, layers, heads):
        super().__init__()
        self.tok = nn.Embedding(vocab, d_model)
        self.pos = nn.Embedding(seq_len, d_model)
        block = nn.TransformerEncoderLayer(
            d_model, heads, 4 * d_model, dropout=0.0, batch_first=True, norm_first=True
        )
        self.blocks = nn.TransformerEncoder(block, layers, enable_nested_tensor=False)
        self.norm = nn.LayerNorm(d_model)
        self.head = nn.Linear(d_model, vocab, bias=False)
        mask = nn.Transformer.generate_square_subsequent_mask(seq_len)
        self.register_buffer("mask", mask, persistent=False)

    def forward(self, x):
        t = x.size(1)
        h = self.tok(x) + self.pos(torch.arange(t, device=x.device))
        h = self.blocks(h, mask=self.mask[:t, :t], is_causal=True)
        return self.head(self.norm(h))


class AppState(Stateful):
    """Model, optimizer and step as one DCP Stateful, so dcp.save/load handle them together."""

    def __init__(self, model, optim):
        self.model, self.optim, self.step = model, optim, 0

    def state_dict(self):
        model_sd, optim_sd = get_state_dict(self.model, self.optim)
        return {"model": model_sd, "optim": optim_sd, "step": self.step}

    def load_state_dict(self, sd):
        set_state_dict(
            self.model, self.optim, model_state_dict=sd["model"], optim_state_dict=sd["optim"]
        )
        self.step = sd["step"]


def checksum(model):
    """Sum of every weight in float64: equal before save and after load if resume is exact."""
    return float(sum(p.detach().double().sum().item() for p in model.parameters()))


def worker(argv):
    ap = argparse.ArgumentParser(prog="ddp_scale.py worker")
    ap.add_argument("--data", required=True)
    ap.add_argument("--device", choices=["cpu", "cuda"], default="cpu")
    ap.add_argument("--stop_at", type=int, required=True, help="global step to stop at")
    ap.add_argument("--save", action="store_true", help="save a DCP checkpoint at stop_at")
    ap.add_argument("--resume", action="store_true", help="load the DCP checkpoint first")
    ap.add_argument("--ckpt", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--batch", type=int, default=16, help="sequences per process per step")
    ap.add_argument("--seq_len", type=int, default=128)
    ap.add_argument("--d_model", type=int, default=256)
    ap.add_argument("--layers", type=int, default=4)
    ap.add_argument("--heads", type=int, default=4)
    ap.add_argument("--lr", type=float, default=1e-3)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--bf16", action="store_true", help="autocast to bfloat16 (CUDA only)")
    ap.add_argument("--peak_tflops", type=float, default=0.0, help="device peak for MFU; 0 skips it")
    a = ap.parse_args(argv)

    cuda = a.device == "cuda"
    local_rank = int(os.environ["LOCAL_RANK"])  # set by torchrun
    if cuda:
        torch.cuda.set_device(local_rank)
        device = torch.device("cuda", local_rank)
        dist.init_process_group("nccl", device_id=device)
    else:
        device = torch.device("cpu")
        dist.init_process_group("gloo")
    rank, world = dist.get_rank(), dist.get_world_size()

    text = open(a.data, encoding="utf-8").read()
    chars = sorted(set(text))
    stoi = {c: i for i, c in enumerate(chars)}
    ids = torch.tensor([stoi[c] for c in text], dtype=torch.long)
    data = Windows(ids, a.seq_len)
    # Each rank reads its own shard; set_epoch reshuffles every epoch.
    sampler = DistributedSampler(data, num_replicas=world, rank=rank, shuffle=True, seed=a.seed, drop_last=True)
    loader = DataLoader(data, batch_size=a.batch, sampler=sampler, drop_last=True, pin_memory=cuda)

    torch.manual_seed(a.seed)
    model = TinyGPT(len(chars), a.seq_len, a.d_model, a.layers, a.heads).to(device)
    ddp = DDP(model, device_ids=[local_rank] if cuda else None)
    optim = torch.optim.AdamW(ddp.parameters(), lr=a.lr)
    state = AppState(ddp, optim)

    loaded_checksum = None
    if a.resume:
        dcp.load({"app": state}, checkpoint_id=a.ckpt)
        loaded_checksum = checksum(model)
    start = state.step

    steps_per_epoch = len(loader)
    losses, marks = [], []
    step = start
    dist.barrier()
    while step < a.stop_at:
        epoch, skip = divmod(step, steps_per_epoch)
        sampler.set_epoch(epoch)
        for i, (x, y) in enumerate(loader):
            if i < skip:
                continue  # resume mid-epoch on the same batches
            if step >= a.stop_at:
                break
            x, y = x.to(device, non_blocking=True), y.to(device, non_blocking=True)
            with torch.autocast(device.type, dtype=torch.bfloat16, enabled=cuda and a.bf16):
                logits = ddp(x)
            loss = F.cross_entropy(logits.float().flatten(0, 1), y.flatten())
            optim.zero_grad(set_to_none=True)
            loss.backward()  # DDP all-reduces the gradients here
            optim.step()
            losses.append(loss.item())  # .item() waits for the device
            marks.append(time.perf_counter())
            step += 1
    state.step = step

    # Mean of the last 10 losses over all ranks: one more collective.
    tail = torch.tensor(statistics.fmean(losses[-10:]), device=device)
    dist.all_reduce(tail, op=dist.ReduceOp.AVG if cuda else dist.ReduceOp.SUM)
    tail_loss = tail.item() if cuda else tail.item() / world

    saved_checksum = None
    if a.save:
        dcp.save({"app": state}, checkpoint_id=a.ckpt)
        saved_checksum = checksum(model)

    timed = len(marks) - 1 - WARMUP
    elapsed = marks[-1] - marks[WARMUP] if timed > 0 else float("nan")
    tokens_step = world * a.batch * a.seq_len
    tps = tokens_step * timed / elapsed if timed > 0 else float("nan")
    n_params = sum(p.numel() for p in model.parameters())
    n_embed = model.tok.weight.numel() + model.pos.weight.numel()
    # PaLM model FLOPs per token: 6N (non-embedding) plus 12 * layers * d_model * seq_len for attention.
    flops_token = 6 * (n_params - n_embed) + 12 * a.layers * a.d_model * a.seq_len
    tflops = tps * flops_token / 1e12 / world  # per process (per GPU)

    if rank == 0:
        out = {
            "phase": "resume" if a.resume else "train",
            "processes": world,
            "backend": dist.get_backend(),
            "device": torch.cuda.get_device_name(device) if cuda else "cpu",
            "torch": torch.__version__,
            "nccl": ".".join(map(str, torch.cuda.nccl.version())) if cuda else None,
            "threads_per_process": torch.get_num_threads(),
            "batch_per_process": a.batch,
            "seq_len": a.seq_len,
            "global_batch_tokens": tokens_step,
            "parameters": n_params,
            "start_step": start,
            "end_step": step,
            "steps_per_epoch": steps_per_epoch,
            "timed_steps": timed,
            "tokens_per_s": tps,
            "step_time_ms": 1000 * elapsed / timed if timed > 0 else None,
            "model_tflops_per_process": tflops,
            "mfu": tflops / a.peak_tflops if a.peak_tflops else None,
            "first_loss": losses[0],
            "last10_loss": tail_loss,
            "saved_checksum": saved_checksum,
            "loaded_checksum": loaded_checksum,
            "peak_gpu_memory_gb": torch.cuda.max_memory_allocated(device) / 2**30 if cuda else None,
        }
        with open(a.out, "w") as f:
            json.dump(out, f, indent=2)
        print(json.dumps(out))
    dist.destroy_process_group()


def read_num(value, kind=int):
    p = Path(value)
    return kind(json.loads(p.read_text()) if p.is_file() else value)


def torchrun():
    exe = shutil.which("torchrun", path=str(Path(sys.executable).parent))
    return [exe] if exe else [sys.executable, "-m", "torch.distributed.run"]


def launch(argv):
    ap = argparse.ArgumentParser(prog="ddp_scale.py")
    ap.add_argument("--procs", required=True)
    ap.add_argument("--data", required=True)
    ap.add_argument("--device", choices=["cpu", "cuda"], default="cpu")
    ap.add_argument("--steps", default="100", help="number or file")
    ap.add_argument("--threads", default="2", help="CPU threads per process; number or file")
    ap.add_argument("--batch", type=int, default=16)
    ap.add_argument("--seq_len", type=int, default=128)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--bf16", action="store_true")
    ap.add_argument("--peak_tflops", default="0", help="GPU peak for MFU; number or file")
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)

    procs = read_num(a.procs)
    steps = read_num(a.steps)
    threads = read_num(a.threads)
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    ckpt = out / "checkpoint"
    env = {**os.environ, "OMP_NUM_THREADS": str(threads)}

    common = [
        "--data", a.data, "--device", a.device, "--ckpt", str(ckpt),
        "--batch", str(a.batch), "--seq_len", str(a.seq_len), "--seed", str(a.seed),
        "--peak_tflops", str(read_num(a.peak_tflops, float)),
    ] + (["--bf16"] if a.bf16 else [])
    base = torchrun() + ["--standalone", f"--nproc-per-node={procs}", str(Path(__file__).resolve()), "worker"]

    phases = [
        ("train", ["--stop_at", str(steps // 2), "--save"]),
        ("resume", ["--stop_at", str(steps), "--resume"]),
    ]
    results = {}
    for name, extra in phases:
        dest = out / f"{name}.json"
        cmd = base + common + extra + ["--out", str(dest)]
        print("+", " ".join(cmd), flush=True)
        subprocess.run(cmd, env=env, check=True)
        results[name] = json.loads(dest.read_text())

    train, resume = results["train"], results["resume"]
    timed = train["timed_steps"] + resume["timed_steps"]
    summary = {
        "processes": procs,
        "backend": train["backend"],
        "device": train["device"],
        "torch": train["torch"],
        "nccl": train["nccl"],
        "threads_per_process": threads if a.device == "cpu" else None,
        "global_batch_tokens": train["global_batch_tokens"],
        "parameters": train["parameters"],
        "steps": steps,
        "checkpoint_step": train["end_step"],
        "resumed_from_step": resume["start_step"],
        "resume_exact": resume["loaded_checksum"] == train["saved_checksum"],
        # Time-weighted over both launches: total timed tokens / total timed seconds.
        "tokens_per_s": timed
        / (
            train["timed_steps"] / train["tokens_per_s"] + resume["timed_steps"] / resume["tokens_per_s"]
        ),
        "step_time_ms": (train["step_time_ms"] * train["timed_steps"] + resume["step_time_ms"] * resume["timed_steps"])
        / timed,
        "model_tflops_per_process": resume["model_tflops_per_process"],
        "mfu": resume["mfu"],
        "loss_at_checkpoint": train["last10_loss"],
        "loss_at_end": resume["last10_loss"],
        "peak_gpu_memory_gb": resume["peak_gpu_memory_gb"],
    }
    (out / "result.json").write_text(json.dumps(summary, indent=2))
    print(json.dumps(summary, indent=2))
    if not summary["resume_exact"]:
        sys.exit("resume did not restore the saved weights")



if __name__ == "__main__":
    if sys.argv[1:2] == ["worker"]:
        worker(sys.argv[2:])
    else:
        launch(sys.argv[1:])
