"""Read the authors' source files with explicit cell maps, units and censor flags."""

import re
from hashlib import sha256
from pathlib import Path

import numpy as np
import openpyxl
import pandas as pd

BUFFERS = ("C6", "NP7", "NP7.5", "H7.5", "B8", "G9")
TEMPS = (30, 40, 50, 60, 70)
MATERIALS = ("F", "A", "C")
PANELS = {
    "erickson.xlsx": "4f0e4396df42ac1e27a59e9d69331b6edead674b90746aced4561e9677932965",
    "norton_baker.xlsx": "96d5276673f6b9666854f1502da291daec21241aa5a4cea8c0dc4080b650826c",
}
ID_CONTROLS = {
    "LCC (WT)": "LCC",
    "IsPETase (WT)": "IsPETase",
    "IsPETase (W159H/S238F)": "W159H/S238F",
}


def require(test, reason):
    if not test:
        raise ValueError(reason)


def digest(x):
    return sha256(x if isinstance(x, bytes) else x.encode()).hexdigest()


def verify_files(root):
    for name, expected in PANELS.items():
        require(
            digest((root / name).read_bytes()) == expected, f"Unexpected source data for {name}"
        )


def save(data, out, name):
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    data.to_csv(out / (name + ".csv"), index=False, float_format="%.10g", lineterminator="\n")


def read_measure(mean, sd):
    capped = mean in ("500+", "500*")
    value = 500.0 if capped else float(mean)
    sd = float(sd)
    require(np.isfinite([value, sd]).all() and min(value, sd) >= 0, "Invalid product or SD")
    return value, sd, capped


def erickson(root):
    book = openpyxl.load_workbook(root / "erickson.xlsx", data_only=True)
    seq = {}
    for tab in ("Table D1", "Table D2"):
        for key, protein, *_ in list(book[tab].values)[3:]:
            if key is None:
                continue
            key = ID_CONTROLS.get(key, str(key))
            require(key not in seq and isinstance(protein, str), "Construct mismatch")
            seq[key] = protein.strip()
    require(len(seq) == 93, "Unexpected construct count")

    def grid(sheet, blocks):
        out = []
        for header, n, material in blocks:
            w = book[sheet]
            for col in range(3, 3 + n * 2, 2):
                key = str(w.cell(header, col).value)
                require(key in seq, f"No sequence for {key}")
                for step in range(30):
                    row = header + 2 + step
                    if step % 6 == 0:
                        temp = int(str(w.cell(row, 1).value)[:2])
                    buf = w.cell(row, 2).value.strip()
                    require(
                        (temp, buf) == (TEMPS[step // 6], BUFFERS[step % 6]), "Cell map shifted"
                    )
                    val, sd, capped = read_measure(
                        w.cell(row, col).value, w.cell(row, col + 1).value
                    )
                    out.append(
                        (key, temp, buf, material, val, sd, capped, w.cell(row, col).coordinate)
                    )
        df = pd.DataFrame(
            out, columns=["enzyme", "temp", "buffer", "material", "mg_L", "sd", "capped", "cell"]
        )
        require(
            not df.duplicated(["enzyme", "temp", "buffer", "material"]).any(), "Duplicated assay"
        )
        return df

    film = grid("Table D3", [(i, 10 if i != 207 else 5, "F") for i in range(3, 208, 34)])
    panel = grid("Table D6", [(5, 19, "F"), (40, 19, "C"), (75, 19, "A")])
    joint = film.merge(
        panel, on=["enzyme", "temp", "buffer", "material"], suffixes=("_d3", "_d6"), validate="1:1"
    )
    require(len(joint) == 570, "Missing film controls")
    for col in ("mg_L", "sd", "capped"):
        joint["change_" + col] = ~np.isclose(
            joint[col + "_d3"], joint[col + "_d6"], atol=1e-8, rtol=1e-8
        )
    changes = joint[joint.filter(like="change_").any(axis=1)]
    w = book["Table D7"]
    rows = []
    for h, n in [(4, 8), (18, 8), (32, 4)]:
        for j in range(n):
            c = 2 + 6 * j
            key = str(w.cell(h, c).value)
            buf, temp = re.split(r"\s*/\s*", w.cell(h + 1, c).value.strip())
            temp = int(temp[:2])
            require(buf in BUFFERS and temp in TEMPS, "Unknown reaction setting")
            for k, material in enumerate(MATERIALS):
                col = c + 2 * k
                name = w.cell(h + 2, col).value.strip()
                require(
                    name == ("Amorphous Film", "Amorphous Powder", "Crystalline Powder")[k], name
                )
                for r in range(h + 4, h + 13):
                    hour = w.cell(r, 1).value
                    val, sd, cap = read_measure(w.cell(r, col).value, w.cell(r, col + 1).value)
                    require(not cap, "Unexpected capped time series")
                    rows.append(
                        (key, temp, buf, material, hour, val, sd, w.cell(r, col).coordinate)
                    )
    times = pd.DataFrame(
        rows, columns=["enzyme", "temp", "buffer", "material", "hour", "mg_L", "sd", "cell"]
    )
    require(len(times) == 540 and not times.duplicated(list(times)[:5]).any(), "D7 key error")
    return seq, film, panel, times, changes


def engineered(root):
    f = root / "norton_baker.xlsx"
    d = pd.read_excel(f, "designs")
    a = pd.read_excel(f, "activity")
    keys = ["rnd", "sample_id"]
    require(
        (len(d), len(a)) == (886, 18451) and not d.duplicated(keys).any(),
        "Design metadata mismatch",
    )
    d = d[(d.category == "evdesign") & (d.original_scaffold == "TfCut2")].copy()
    d["seq_hash"] = d.aa.map(digest)
    d["novel_in_r5"] = ~d.seq_hash.isin(d[d.rnd != "RND5"].seq_hash)
    d["parent"] = d.parent_rnd.fillna("?") + "|" + d.parent_sample_id.fillna("?")
    a["source_row"] = a.index + 2
    t = a.merge(
        d[keys + ["seq_hash", "parent", "mutation_count_to_scaffold", "novel_in_r5"]],
        on=keys,
        validate="m:1",
    )
    t = t.rename(columns={"temperature": "temp", "substrate": "material"})
    t.material = t.material.map({"aFilm": "F", "cryPow": "C"})
    group = keys + ["temp", "ph", "material"]
    require(
        not t.duplicated(group + ["replicate"]).any() and t.material.notna().all(),
        "Unmatched design",
    )
    require(t.activity.ge(0).all() and t.replicate.isin([1, 2]).all(), "Unknown assay value")
    t["calculated"] = t.groupby(group).activity.transform("mean")
    t["abs_mean_difference"] = (t.calculated - t.mean_activity).abs()
    cohort = d[d.rnd == "RND5"][
        [
            "sample_id",
            "parent",
            "seq_hash",
            "novel_in_r5",
            "mutation_count_to_scaffold",
            "contains_iccg",
            "initial_iccg_addition",
        ]
    ].copy()
    r5 = t[t.rnd == "RND5"]
    cohort["wells"] = cohort.sample_id.map(r5.groupby("sample_id").size())
    cohort["complete"] = cohort.wells.eq(32)
    require(
        len(cohort) == 82 and cohort.seq_hash.nunique() == 82 and cohort.complete.sum() == 81,
        "Check final round",
    )
    return cohort.reset_index(drop=True), t
