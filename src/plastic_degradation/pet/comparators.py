"""Revisit the published optimum-condition comparison and detect reused time series."""

import re
from itertools import combinations

import numpy as np
import openpyxl
import pandas as pd

from .inputs import read_measure, require, save


def optimum(times):
    rows = []
    for setting in ["NP7.5", "C6", "both"]:
        d = times[times.hour.gt(0)].copy()
        if setting != "both":
            d = d[(d.enzyme != "611") | d.buffer.eq(setting)]
        d["key"] = d.enzyme + " " + d.buffer
        wide = d.pivot(index="key", columns=["material", "hour"], values="mg_L")
        require(wide.shape[1] == 24 and not wide.isna().any().any(), "Incomplete time series")
        c = wide.corr(method="kendall")
        for a, b in combinations(c.columns, 2):
            rows.append([setting, len(wide), *a, *b, c.loc[a, b]])
    data = pd.DataFrame(
        rows, columns=["setting_611", "profiles", "material1", "hour1", "material2", "hour2", "tau"]
    )
    data["pair"] = data.material1 + data.material2
    summary = (
        data.groupby(["setting_611", "profiles", "pair"])
        .tau.agg(["size", "min", "median", "max"])
        .reset_index()
    )
    return data, summary


def d5_overlap(src, times):
    book = openpyxl.load_workbook(src / "erickson.xlsx", data_only=True)
    w = book["Table D5"]
    rows = []
    for h, n in [(4, 7), (18, 7), (32, 6)]:
        for i in range(n):
            col = 2 + i * 4
            key = str(w.cell(h, col).value)
            cond = w.cell(h + 1, col).value.strip()
            buffer, temp = re.split(r"\s*/\s*", cond)
            if key == "716" and temp == "608C":
                temp = "60°C"  # Supplementary Table 12
            require(re.fullmatch(r"\d{2}[°*]C", temp) is not None, "Review D5 condition " + temp)
            for j, k in enumerate("FC"):
                c = col + 2 * j
                for r in range(h + 4, h + 13):
                    t = w.cell(r, 1).value
                    mean, sd, _ = read_measure(w.cell(r, c).value, w.cell(r, c + 1).value)
                    rows.append(
                        [key, int(temp[:2]), buffer, k, t, mean, sd, w.cell(r, c).coordinate, cond]
                    )
    early = pd.DataFrame(
        rows,
        columns=[
            "enzyme",
            "temp",
            "buffer",
            "material",
            "hour",
            "mg_L",
            "sd",
            "cell",
            "source_condition",
        ],
    )
    match = early.merge(
        times,
        on=["enzyme", "temp", "buffer", "material", "hour"],
        suffixes=("_D5", "_D7"),
        validate="1:1",
        how="left",
    )
    match["same_reported_mean_and_sd"] = np.isclose(match.mg_L_D5, match.mg_L_D7) & np.isclose(
        match.sd_D5, match.sd_D7
    )
    match.loc[match.mg_L_D7.isna(), "same_reported_mean_and_sd"] = False
    return match


def run(src, out, times):
    grid, summary = optimum(times)
    save(grid, out, "optimum_pairs")
    save(summary, out, "optimum_summary")
    save(d5_overlap(src, times), out, "D5_comparison")
