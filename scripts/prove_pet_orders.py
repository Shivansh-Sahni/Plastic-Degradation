"""Find witnesses for the in-sample ordering optima. The normal check needs no optimizer."""

import argparse
import json
from functools import cache
from itertools import combinations
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, linprog, milp
from scipy.sparse import csr_matrix, vstack

from plastic_degradation.frontier.orders import fingerprint, tasks, verify_order
from plastic_degradation.pet import inputs


@cache
def layout(n):
    ix = np.triu_indices(n, 1)
    index = np.zeros((n, n), int)
    index[ix] = np.arange(len(ix[0]))
    triples = np.array(list(combinations(range(n), 3)))
    i, j, k = triples.T
    return ix, triples, np.stack([index[i, j], index[j, k], index[i, k]], axis=1)


def optimum(ids, v):
    n = len(v)
    ix, triples, tr = layout(n)
    c = (v - v.T)[ix]
    # Start with the pairwise majority, breaking ties by net total wins.
    margin = (v - v.T).sum(axis=1)
    x = ((c > 0) | ((c == 0) & (margin[ix[0]] >= margin[ix[1]]))).astype(int)
    active = set()
    for _ in range(100):
        h = x[tr[:, 0]] + x[tr[:, 1]] - x[tr[:, 2]]
        errors = set(np.where((h < 0) | (h > 1))[0])
        if not errors:
            break
        inputs.require(bool(errors - active), "No new triangle violations")
        active.update(errors)
        sel = tr[sorted(active)]
        z = len(sel)
        mat = csr_matrix(
            (np.tile([1, 1, -1], z), sel.ravel(), 3 * np.arange(z + 1)), shape=(z, len(c))
        )
        ans = milp(
            -c,
            integrality=1,
            bounds=Bounds(0, 1),
            constraints=LinearConstraint(mat, 0, 1),
            options={"mip_rel_gap": 0.0, "time_limit": 120},
        )
        inputs.require(ans.success, ans.message)
        x = np.rint(ans.x).astype(int)
    else:
        raise ValueError("Triangle separation did not finish")
    rel = np.zeros((n, n), int)
    rel[ix] = x
    rel[(ix[1], ix[0])] = 1 - x
    order = np.argsort(-rel.sum(axis=1)).tolist()
    prices = []
    scale = 1
    if active:
        # The independent checker accepts any dual prices proving the integer bound.
        lp = linprog(
            -c, A_ub=vstack([mat, -mat]), b_ub=np.repeat([1, 0], z), bounds=(0, 1), method="highs"
        )
        inputs.require(lp.success, lp.message)
        dual = -lp.ineqlin.marginals
        scale = 1000000
        for idx, val in zip(
            sorted(active), np.rint(scale * (dual[:z] - dual[z:])).astype(int), strict=True
        ):
            if val:
                prices.append([*triples[idx].tolist(), int(val)])
    verify_order(v, order, prices, scale)
    return {"order": order, "triangles": prices, "scale": scale, "digest": fingerprint(ids, v)}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=Path("runs/order_proofs.json"))
    opts = p.parse_args()
    src = Path("data/pet")
    inputs.verify_files(src)
    meta, activity = inputs.engineered(src)
    panel = inputs.erickson(src)[2]
    proof = {}
    for key, ids, v in tasks(meta, activity, panel):
        try:
            proof[key] = optimum(ids, v)
        except Exception as err:
            raise RuntimeError(f"Check {key}") from err
        if len(proof) % 20 == 0:
            print(len(proof), key, flush=True)
    opts.out.parent.mkdir(exist_ok=True, parents=True)
    opts.out.write_text(json.dumps(proof, sort_keys=True, separators=(",", ":")) + "\n")
    print(len(proof), "verified optima")


if __name__ == "__main__":
    main()
