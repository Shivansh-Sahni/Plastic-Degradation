"""Retrospective scoring of the exact published panel. No optimization or sampling."""

import argparse
import csv
import json
import os
from hashlib import sha256
from pathlib import Path

os.environ["HF_HUB_OFFLINE"] = "1"
import torch
from sources import check
from transformers import EsmForMaskedLM, EsmTokenizer


@torch.inference_mode()
def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, default=Path("runs/cache"))
    parser.add_argument("--inputs", type=Path, default=Path("runs/features.json"))
    parser.add_argument("--out", type=Path, default=Path("runs/features"))
    args = parser.parse_args()
    check(args.cache, "esm")
    if (
        sha256(args.inputs.read_bytes()).hexdigest()
        != "8db196aa1ea63d9bb6feb5c9ea407fe8d0ad6dd40d1ea3dc05a6d53312c0ba0b"
    ):
        raise ValueError("Recreate the source panel with feature_inputs.py")
    q = json.loads(args.inputs.read_text())
    torch.set_num_threads(4)
    torch.manual_seed(20261230)
    model = EsmForMaskedLM.from_pretrained(
        str(args.cache / "esm"),
        local_files_only=True,
        use_safetensors=True,
        attn_implementation="eager",
    ).eval()
    tokenizer = EsmTokenizer.from_pretrained(str(args.cache / "esm"), local_files_only=True)

    def tokens(s):
        ids = tokenizer(s, return_tensors="pt").input_ids
        if ids.shape[1] != len(s) + 2 or tokenizer.unk_token_id in ids:
            raise ValueError("Token mismatch")
        return ids

    parent = tokens(q["parent"])
    outputs = []
    for pos in torch.arange(1, parent.shape[1] - 1).split(12):
        masked = parent.repeat(len(pos), 1)
        idx = torch.arange(len(pos))
        masked[idx, pos] = tokenizer.mask_token_id
        score = model(masked).logits[idx, pos].log_softmax(dim=-1)
        outputs.append(score - score[idx, parent[0, pos]].unsqueeze(1))
    odds = torch.cat(outputs)
    args.out.mkdir(exist_ok=True, parents=True)
    with (args.out / "design_scores.csv").open("w", newline="") as h:
        w = csv.writer(h, lineterminator="\n")
        w.writerow(["sample_id", "substitutions", "esm_sum", "esm_per_substitution"])
        for name, s in q["designs"].items():
            if s == q["parent"]:
                continue
            if len(s) != len(q["parent"]):
                raise ValueError("Indels in panel")
            n = sum(x != y for x, y in zip(s, q["parent"], strict=True))
            score = odds[torch.arange(len(s)), tokens(s)[0, 1:-1]].sum().item()
            w.writerow([name, n, round(score, 5), round(score / n, 6)])
    with (args.out / "film_embeddings.csv").open("w", newline="") as h:
        w = csv.writer(h, lineterminator="\n")
        w.writerow(["enzyme"] + [f"e{i}" for i in range(model.config.hidden_size)])
        for key, s in q["film"].items():
            vector = model.esm(tokens(s)).last_hidden_state[0, 1:-1].mean(0)
            w.writerow([key, *[round(x, 6) for x in vector.tolist()]])


if __name__ == "__main__":
    main()
