"""Audit sequence plausibility for the fixed PET panel. No sampling or sequence search."""

import argparse
import csv
import hashlib
import json
import os
from pathlib import Path

os.environ["HF_HUB_OFFLINE"] = "1"
os.environ["HF_HUB_DISABLE_PROGRESS_BARS"] = "1"
import torch
from transformers import EsmForMaskedLM, EsmTokenizer

PANEL = "ca05476945845e419f7a7c499d90d14edbc7c2b18f3425917cf32a82e531c1cd"


def sha(file):
    with file.open("rb") as fh:
        return hashlib.file_digest(fh, "sha256").hexdigest()


@torch.inference_mode()
def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, default=Path("runs/cache"))
    parser.add_argument("--size", choices=["8M", "35M"], required=True)
    parser.add_argument("--out", type=Path, default=Path("runs/frontier-features"))
    args = parser.parse_args()
    panel = Path("runs/frontier-input.json")
    if sha(panel) != PANEL:
        raise ValueError("Regenerate the frozen 99-member PET input")
    seqs = json.loads(panel.read_text())
    folder = "esm35" if args.size == "35M" else "esm"
    hashes = Path("data/frontier/model_sources.txt")
    local = args.cache / folder
    expected = set()
    for row in hashes.read_text().splitlines():
        check, name, _ = row.split()
        if Path(name).parent.name == folder:
            if sha(args.cache / name) != check:
                raise ValueError(f"Checkpoint mismatch for {name}")
            expected.add(Path(name).name)
    if len(expected) != 5 or "model.safetensors" not in expected:
        raise ValueError("Missing weight record")
    torch.set_num_threads(3)
    torch.manual_seed(20261231)
    model = EsmForMaskedLM.from_pretrained(
        str(local), local_files_only=True, use_safetensors=True, attn_implementation="eager"
    ).eval()
    tokenizer = EsmTokenizer.from_pretrained(str(local), local_files_only=True)
    args.out.mkdir(exist_ok=True, parents=True)
    output = args.out / ("pll_" + args.size + ".csv")
    with output.open("w", newline="") as h:
        w = csv.writer(h, lineterminator="\n")
        w.writerow(["sequence_sha256", "length", "mean_log_p", "four_site_mean", "other_site_mean"])
        for i, s in enumerate(seqs.values(), 1):
            tokens = tokenizer(s, return_tensors="pt").input_ids
            if tokens.shape != (1, 263) or tokenizer.unk_token_id in tokens:
                raise ValueError("Unexpected PET sequence representation")
            values = []
            for pos in torch.arange(1, 262).split(8):
                ii = torch.arange(len(pos))
                masked = tokens.repeat(len(pos), 1)
                masked[ii, pos] = tokenizer.mask_token_id
                obs = model(masked).logits[ii, pos].log_softmax(-1)[ii, tokens[0, pos]]
                values.append(obs.double())
            lp = torch.cat(values)
            positions = torch.zeros(261, dtype=torch.bool)
            positions[[91, 203, 208, 252]] = True
            means = [v.mean().item() for v in [lp, lp[positions], lp[~positions]]]
            w.writerow([hashlib.sha256(s.encode()).hexdigest(), 261, *[round(x, 7) for x in means]])
            h.flush()
            if i in (1, 99) or i % 10 == 0:
                print(args.size, i, flush=True)


if __name__ == "__main__":
    main()
