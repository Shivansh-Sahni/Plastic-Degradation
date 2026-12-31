"""Replay a one-material decision on complete molecular and condition contrasts."""

from collections import defaultdict
from itertools import combinations

import numpy as np
import pandas as pd

from ..pet.inputs import BUFFERS, TEMPS, require, save
from . import shared
from .paths import certificate, choose, gap, opposed


def evaluate(a, b, m):
    if not opposed(a, b):
        return None
    selected = choose(a, b)
    f, c, both = certificate(a, b, m)
    paid = (f, c)[selected]
    require(not paid or both, "A single read contradicted full information")
    return {
        "first_material": "C" if selected else "F",
        "film": f,
        "powder": c,
        "relative_gap": paid,
        "either": f or c,
        "full": both,
    }


def frame(panel):
    d = panel[panel.enzyme.ne("204")]
    require(d.enzyme.nunique() == 18, "Unexpected target panel")
    return {
        (r.enzyme, r.temp, r.buffer, r.material): (r.mg_L, r.sd, r.capped) for r in d.itertuples()
    }


def external(panel, pooled=None):
    """Complete temperature × buffer rectangles, without capped readings."""
    cells = frame(panel)
    cohorts = []
    for substrate in ("C", "A"):
        for enzyme in sorted({i[0] for i in cells}):
            for view in ("mean", "sd_stress"):
                count = 0
                eligible = []
                known = set()
                requests = defaultdict(list)
                # A rectangle is removed if any measurement in it is right-censored.
                points = {}
                for t in TEMPS:
                    for buf in BUFFERS:
                        pair = [cells[enzyme, t, buf, m] for m in ("F", substrate)]
                        if any(p[2] for p in pair):
                            continue
                        points[t, buf] = np.array(
                            [
                                [max(0, v - s), v + s] if view == "sd_stress" else [v, v]
                                for v, s, _ in pair
                            ]
                        )
                for t, u in combinations(TEMPS, 2):
                    for g, h in combinations(BUFFERS, 2):
                        coords = [(t, g), (u, h), (t, h), (u, g)]
                        if not set(coords) <= points.keys():
                            continue
                        count += 1
                        p, q, r, s = coords
                        for start, end, mid in [(p, q, r), (p, q, s), (r, s, p), (r, s, q)]:
                            result = evaluate(points[start], points[end], points[mid])
                            if result is not None:
                                eligible.append(result)
                                known.update((start, end))
                                requests[mid].append(gap(points[start], points[end]))
                row = {
                    "pair": "F" + substrate,
                    "enzyme": enzyme,
                    "view": view,
                    "rectangles": count,
                    "routes": 4 * count,
                    "opposed_endpoints": len(eligible),
                }
                for k in ("film", "powder", "relative_gap", "either", "full"):
                    row[k] = sum(r[k] for r in eligible)
                row["powder_chosen"] = sum(r["first_material"] == "C" for r in eligible)
                cohorts.append(row)
                if pooled is not None:
                    pooled["F" + substrate, view].append(
                        shared.summarize(requests, known, points)[0]
                    )
    return pd.DataFrame(cohorts)


def performance(routes, outside):
    data = []
    for (scope, view, temp), r in routes.groupby(["scope", "view", "temp"]):
        z = r[r.opposed_endpoints]
        record = {
            "source": scope + "_" + str(temp),
            "view": view,
            "routes": len(r),
            "opposed_endpoints": len(z),
            "film": z.F_only.sum(),
            "powder": z.C_only.sum(),
            "relative_gap": z.relative_gap.sum(),
            "either": z.either_single.sum(),
            "full": z.both_materials.sum(),
            "powder_chosen": z.first_material.eq("C").sum(),
        }
        data.append(record)
    for (pair, view), r in outside.groupby(["pair", "view"]):
        keys = (
            "routes",
            "opposed_endpoints",
            "film",
            "powder",
            "relative_gap",
            "either",
            "full",
            "powder_chosen",
        )
        data.append(dict(source="conditions_" + pair, view=view, **{k: r[k].sum() for k in keys}))
    d = pd.DataFrame(data)
    for k in ("film", "powder", "relative_gap"):
        d[k + "_reads_per_route"] = 2.0 - d[k] / d.opposed_endpoints.replace(0, np.nan)
    return d


def omissions(routes, outside):
    """Repeat summaries omitting one background or enzyme at a time."""
    rows = []
    for (view, temp), g in routes[routes.scope.eq("designed")].groupby(["view", "temp"]):
        g = g[g.opposed_endpoints]
        for fam in sorted(set(routes.start) - {"WT"}):
            r = g[g.start.ne(fam) & g.finish.ne(fam)]
            rows.append(
                [
                    "designed_" + str(temp),
                    view,
                    fam,
                    len(r),
                    r.relative_gap.sum(),
                    r.both_materials.sum(),
                ]
            )
    for (pair, view), g in outside.groupby(["pair", "view"]):
        for key in sorted(g.enzyme):
            r = g[g.enzyme.ne(key)]
            rows.append(
                [
                    "conditions_" + pair,
                    view,
                    key,
                    r.opposed_endpoints.sum(),
                    r.relative_gap.sum(),
                    r.full.sum(),
                ]
            )
    return pd.DataFrame(
        rows, columns=["source", "view", "omitted", "opposed_endpoints", "relative_gap", "full"]
    )


def run(routes, panel, out, grids):
    comparison = defaultdict(list)
    outside = external(panel, comparison)
    shared.run(routes, grids, out, comparison)
    require((outside["either"] <= outside.full).all(), "Invalid read comparison")
    save(outside, out, "condition_routes")
    save(performance(routes, outside), out, "read_cost")
    save(omissions(routes, outside), out, "read_omissions")
