"""How many distinct intermediate values could be omitted across overlapping questions?"""

from collections import defaultdict

import numpy as np
import pandas as pd

from ..pet.inputs import require, save
from .paths import gap, intervals


def common(gaps, middle):
    """A single observed material settles every query iff it lies in every open gap."""
    x = np.stack(gaps)
    lo = x[:, :, 0].max(axis=0)
    hi = x[:, :, 1].min(axis=0)
    width = np.maximum(hi - lo, 0)
    frac = np.divide(width, lo + hi, out=np.zeros(2), where=hi + lo > 0)
    # Selection depends only on the endpoints. Tie and empty intersections choose film.
    chosen = int(frac[1] > frac[0])
    inside = (middle[:, 0] > lo) & (middle[:, 1] < hi)
    return {
        "queries": len(x),
        "F_common": width[0],
        "C_common": width[1],
        "first": "FC"[chosen],
        "single_possible": bool(width.max() > 0),
        "film": bool(inside[0]),
        "powder": bool(inside[1]),
        "policy": bool(inside[chosen]),
        "oracle": bool(inside.any()),
    }


def summarize(groups, available, values):
    details = []
    for mid, requests in sorted(groups.items()):
        details.append(
            dict(
                middle="|".join(map(str, mid)),
                already_known=mid in available,
                **common(requests, values[mid]),
            )
        )
    new = [r for r in details if not r["already_known"]]
    n = len(new)
    result = {
        "eligible_routes": sum(map(len, groups.values())),
        "distinct_middles": len(details),
        "in_endpoints": len(details) - n,
        "unseen": n,
        "nonempty_intersection": sum(r["single_possible"] for r in new),
        "both_reads": 2 * n,
    }
    for k in ["film", "powder", "policy", "oracle"]:
        result[k + "_reads"] = 2 * n - sum(r[k] for r in new)
    require(
        result["both_reads"] >= result["policy_reads"] >= result["oracle_reads"] >= n,
        "Shared accounting",
    )
    return result, details


def designed(routes, grids):
    rows = []
    details = []
    for (scope, view, t), group in routes.groupby(["scope", "view", "temp"]):
        cells = {}
        known = set()
        requests = defaultdict(list)
        for u in group[group.opposed_endpoints].itertuples():
            a = (u.start, "P", t, u.ph)
            b = (u.finish, "J", t, u.ph)
            m = (u.start, "J", t, u.ph) if u.first == "joint" else (u.finish, "P", t, u.ph)
            for k in (a, b, m):
                cells[k] = intervals(grids[k[0]][k[1:]], view)
            known.update((a, b))
            requests[m].append(gap(cells[a], cells[b]))
        result, detail = summarize(requests, known, cells)
        rows.append(dict(source=scope + "_" + str(t), view=view, **result))
        details.extend(dict(source=scope + "_" + str(t), view=view, **r) for r in detail)
    return rows, details


def run(routes, grids, out, external):
    rows, details = designed(routes, grids)
    # Condition panels are kept separate for each material pair and uncertainty view.
    for (pair, view), items in sorted(external.items()):
        totals = pd.DataFrame(items).sum().astype(int).to_dict()
        rows.append(dict(source="conditions_" + pair, view=view, **totals))
    save(pd.DataFrame(rows), out, "common_gaps")
    save(pd.DataFrame(details), out, "common_gap_details")
