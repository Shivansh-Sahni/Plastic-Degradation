"""What can be learned about material-specific sign changes with missing PET readings?"""

from itertools import combinations, product

import numpy as np
import pandas as pd

from ..pet.designs import SETTINGS
from ..pet.inputs import require, save
from .cohort import PAIRS, differences, four_letters

MATS = ("F", "C")
VIEWS = ("mean", "envelope")


def intervals(wells, view):
    """Rows index material, columns are two wells in the same assay."""
    x = np.asarray(wells, dtype=float)
    require(x.shape == (2, 2) and np.all(np.isfinite(x)) and x.min() >= 0, "Partial well grid")
    if view == "mean":
        mean = x.mean(axis=1).round(10)
        return np.stack([mean, mean], axis=1)
    require(view == "envelope", "Unknown uncertainty view")
    return np.sort(x, axis=1)


def signs(a, b):
    return (b[:, 0] > a[:, 1]).astype(int) - (b[:, 1] < a[:, 0]).astype(int)


def opposed(a, b):
    u, v = signs(a, b)
    return bool(u * v < 0)


def gap(a, b):
    # Interior excludes the full outer ranges of the two endpoints, including ties.
    return np.column_stack((np.minimum(a[:, 1], b[:, 1]), np.maximum(a[:, 0], b[:, 0]))).astype(
        float
    )


def choose(a, b):
    """Compare scale-free gaps using endpoints only. Ties go to film."""
    bounds = gap(a, b)
    width = bounds[:, 1] - bounds[:, 0]
    scale = bounds.sum(axis=1)
    score = np.divide(width, scale, out=np.zeros(2), where=scale > 0)
    return int(score[1] > score[0])


def certificate(a, b, mid, margin=0.0):
    """For strictly opposing endpoints, infer that at least one edge reverses."""
    require(opposed(a, b), "Certificate requires opposing endpoints")
    g = gap(a, b)
    delta = np.broadcast_to(np.asarray(margin, dtype=float), (2,))
    require(
        (delta >= 0).all() and (np.diff(g, axis=1).ravel() > 2 * delta).all(),
        "Insufficient endpoint separation",
    )
    g[:, 0] = (g[:, 0] + delta).round(12)
    g[:, 1] = (g[:, 1] - delta).round(12)
    single = (mid[:, 0] > g[:, 0]) & (mid[:, 1] < g[:, 1])
    # A no-reversal path exists iff the intermediate can be low on both axes
    # or high on both axes. Each range is allowed to vary independently.
    low = np.all(mid[:, 0] <= g[:, 0])
    high = np.all(mid[:, 1] >= g[:, 1])
    both = not (low or high)
    require(not single.any() or both, "Incorrect partial-information certificate")
    return bool(single[0]), bool(single[1]), both


def summaries(a, b):
    widths = gap(a, b)
    return {
        "opposed": opposed(a, b),
        "F_direction": signs(a, b)[0],
        "C_direction": signs(a, b)[1],
        "F_low": widths[0, 0],
        "F_high": widths[0, 1],
        "C_low": widths[1, 0],
        "C_high": widths[1, 1],
    }


def endpoints(grids):
    rows = []
    witnesses = []
    for key in sorted(k for k in grids if k.startswith("PF")):
        for t, h in SETTINGS:
            pair = [grids[key][arm, t, h] for arm in ("P", "J")]
            for view in VIEWS:
                a, b = [intervals(x, view) for x in pair]
                rows.append(dict(background=key, temp=t, ph=h, view=view, **summaries(a, b)))
                if view != "mean" or not opposed(a, b):
                    continue
                # Two algebraic completions of the very same additive model.
                p, j = a[:, 0], b[:, 0]
                for name, cc, ig in (
                    ("midpoint", (p + j) / 2, (p + j) / 2),
                    ("corners", np.minimum(p, j), np.maximum(p, j)),
                ):
                    require(np.allclose(cc + ig, p + j), "Construction is not additive")
                    edges = 0
                    for m in [cc, ig]:
                        u = np.column_stack((m, m))
                        edges += int(opposed(a, u)) + int(opposed(u, b))
                    require(edges == (4 if name == "midpoint" else 0), "Sign witness failed")
                    witnesses.append(
                        {
                            "background": key,
                            "temp": t,
                            "ph": h,
                            "assumption": name,
                            "reversing_edges": edges,
                            "additive": True,
                            "evidence": "algebraic_witness_only",
                        }
                    )
    return pd.DataFrame(rows), pd.DataFrame(witnesses)


def inferential_masks():
    """Linear estimability for two materials with their two endpoints always observed."""
    block = np.array([[1, 0, 0, 0], [1, 1, 0, 0], [1, 0, 1, 0], [1, 1, 1, 1]])
    x = np.kron(np.eye(2), block)
    rows = []
    for mask in product([0, 1], repeat=4):
        extra = [k for i, k in enumerate([1, 2, 5, 6]) if mask[i]]
        data = x[[0, 3, 4, 7, *extra]]
        rank = np.linalg.matrix_rank(data)
        row = {"mask": "M" + "".join(map(str, mask)), "extra_readouts": len(extra), "rank": rank}
        for j, term in [(1, "CC"), (2, "IG"), (3, "interaction")]:
            for k, vec in [
                ("film", np.eye(8)[j]),
                ("powder", np.eye(8)[j + 4]),
                ("material_difference", np.eye(8)[j] - np.eye(8)[j + 4]),
            ]:
                row[term + "_" + k] = np.linalg.matrix_rank(np.vstack([data, vec])) == rank
        rows.append(row)
    return pd.DataFrame(rows)


def full_grids(src):
    activity = pd.read_excel(src / "norton_baker.xlsx", "activity")
    only = {name for pair in PAIRS for name in pair} | {"TfCut2_WT", "TfCut2_WT_ICCG"}
    data = activity[activity.rnd.eq("RND5") & activity.sample_id.isin(only)]
    w = data.pivot(
        index="sample_id",
        columns=["temperature", "ph", "substrate", "replicate"],
        values="activity",
    )
    keys = {f"PF{i:02d}": v for i, v in enumerate(PAIRS, 1)}
    keys["WT"] = ("TfCut2_WT", "TfCut2_WT_ICCG")
    designs = pd.read_excel(src / "norton_baker.xlsx", "designs")
    wt = designs[designs.rnd.eq("RND5")].set_index("sample_id").aa
    require(
        four_letters(wt[keys["WT"][0]]) == "QDFE"
        and four_letters(wt[keys["WT"][1]]) == "GCIC"
        and differences(*[wt[i] for i in keys["WT"]]) == (92, 204, 209, 253),
        "Control mismatch",
    )
    grids = {}
    for family, (p, j) in keys.items():
        result = {}
        for label, identifier in [("P", p), ("J", j)]:
            for t, h in SETTINGS:
                val = np.array(
                    [[w.at[identifier, (t, h, m, r)] for r in (1, 2)] for m in ("aFilm", "cryPow")]
                )
                require(np.isfinite(val).all() and val.min() >= 0, "Incomplete paired endpoints")
                result[label, t, h] = val
        grids[family] = result
    return grids


def audit_background_rectangles(grids, proteins):
    """Mask one material on complete routes made of background and joint-block changes."""
    # PF05 starts with N at 204. Its background difference overlaps the block.
    ids = sorted(k for k in grids if k != "PF05")
    rows = []
    for left, right in combinations(ids, 2):
        scope = "control" if "WT" in (left, right) else "designed"
        if scope == "designed":
            for site in (92, 204, 209, 253):
                require(
                    proteins[left + "-P"][site - 1] == proteins[right + "-P"][site - 1],
                    "Background change overlaps toggled block",
                )
        for t, h in SETTINGS:
            for view in VIEWS:
                for source, target in [(left, right), (right, left)]:
                    a = intervals(grids[source]["P", t, h], view)
                    b = intervals(grids[target]["J", t, h], view)
                    for middle, arm, first in [(source, "J", "joint"), (target, "P", "background")]:
                        u = intervals(grids[middle][arm, t, h], view)
                        opp = opposed(a, b)
                        f, c, both = certificate(a, b, u) if opp else (False, False, False)
                        direct = opposed(a, u) or opposed(u, b)
                        if view == "mean" and opp:
                            require(both == direct, "Complete observation test failed")
                        rows.append(
                            {
                                "scope": scope,
                                "temp": t,
                                "ph": h,
                                "view": view,
                                "start": source,
                                "finish": target,
                                "first": first,
                                "opposed_endpoints": opp,
                                "F_only": f,
                                "C_only": c,
                                "first_material": MATS[choose(a, b)] if opp else "undecided",
                                "relative_gap": (f, c)[choose(a, b)] if opp else False,
                                "either_single": f or c,
                                "both_materials": both,
                                "direct_edge": direct,
                            }
                        )
    return pd.DataFrame(rows)


def grouped(paths):
    rows = []
    for (scope, view, temp), g in paths.groupby(["scope", "view", "temp"]):
        d = g[g.opposed_endpoints]
        row = {
            "scope": scope,
            "view": view,
            "temp": temp,
            "routes": len(g),
            "opposed_endpoints": len(d),
        }
        for k in ["F_only", "C_only", "either_single", "both_materials", "direct_edge"]:
            row[k] = int(d[k].sum())
        row["missed_by_singles"] = row["both_materials"] - row["either_single"]
        row["unresolved_with_both"] = len(d) - row["both_materials"]
        rows.append(row)
    return pd.DataFrame(rows)


def run(src, out, proteins):
    grids = full_grids(src)
    e, w = endpoints(grids)
    routes = audit_background_rectangles(grids, proteins)
    for name, df in [
        ("endpoint_gaps", e),
        ("witnesses", w),
        ("observability", inferential_masks()),
        ("observed_routes", routes),
        ("route_summary", grouped(routes)),
    ]:
        save(df, out, name)
    return routes, grids
