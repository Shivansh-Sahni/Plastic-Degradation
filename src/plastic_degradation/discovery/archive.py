"""Coverage and association in reported links. The archive contains no matched negatives."""

from collections import defaultdict

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact

from ..pet.inputs import digest, require, save
from ..pet.ranking import SEED

ENV = "Isolation environment"
FLAG = "Degradation extrapolated from enzyme"
OPEN_WATER = {"Marine", "River/Lake"}
LAND = {"Soil", "Compost"}
UNKNOWN = {"Uncultured", "Actinomycetota", "Nocardioidaceae", "Micromonosporaceae"}
# Exclude polymer-specific names from the name comparison instead of inferring the answer.
GENERIC = {
    "Cutinase": "cutinase",
    "Lipase": "lipase",
    "Triacylglycerol lipase": "lipase",
    "Esterase": "esterase",
    "Carboxylesterase": "esterase",
    "P-nitrobenzylesterase": "esterase",
    "Hydrolase": "hydrolase",
    "Serine hydrolase": "hydrolase",
    "Protease": "protease",
    "Laccase": "redox",
    "Oxidoreductase": "redox",
}


def read(root):
    d = pd.read_csv(
        root / "raw/plasticdb/degraders_list.tsv", sep="\t", dtype=str, keep_default_na=False
    )
    key = pd.read_csv(root / "discovery/polymer_classes.csv")
    s = d[d.Sequence.ne("")].copy()
    require(set(s.Plastic) == set(key.Plastic) and len(s) == 413, "Polymer mapping changed")
    s["source_line"] = s.index + 2
    s = s.merge(key, on="Plastic", validate="m:1")
    s["environment"] = s[ENV].replace("", "missing")
    s["name_bin"] = s.Enzyme.str.strip().map(GENERIC).fillna("unclassified")
    s["taxon"] = s.Microorganism.str.split().str[0].replace(dict.fromkeys(UNKNOWN, "unknown"))
    s["sequence_id"] = s.Sequence.map(digest)
    s["ref_id"] = s.Ref.map(digest)
    s["analytical_keyword"] = s.Evidence.str.contains(
        r"(?:^|;)(?:HPLC|GPC|GC|MS|LC-MS|NMR|GC-MS)(?:;|$)", case=False
    )
    s["canonical"] = s.Sequence.str.fullmatch("[ACDEFGHIKLMNPQRSTVWY]+")
    s["motif"] = s.Sequence.str.contains(r"G.S.G")
    s["chemistry"] = np.where(s.backbone.eq("ester"), s.ring_context + "_ester", s.backbone)
    return s


def coverage(s, group):
    return s.groupby(group, as_index=False).agg(
        records=("source_line", "size"),
        sequences=("sequence_id", "nunique"),
        references=("ref_id", "nunique"),
        taxon_tokens=("taxon", "nunique"),
        analytical_rows=("analytical_keyword", "sum"),
        extrapolated_rows=(FLAG, lambda x: x.eq("Yes").sum()),
        missing_environment=(ENV, lambda x: x.eq("").sum()),
    )


def unique(s, fields):
    keep = s.groupby("sequence_id")[fields].nunique().eq(1).all(axis=1)
    return s[s.sequence_id.isin(keep[keep].index)].drop_duplicates("sequence_id").copy()


def overlap(s):
    z = s.loc[s[ENV].isin(OPEN_WATER | LAND) & s.canonical & ~s.taxon.eq("unknown")].copy()
    z["origin"] = np.where(z[ENV].isin(OPEN_WATER), "aquatic", "terrestrial")
    z = unique(z, ["origin", "taxon"])
    counts = z.groupby(["taxon", "origin"]).agg(n=("sequence_id", "size"), motif=("motif", "sum"))
    idx = pd.MultiIndex.from_product(
        [sorted(z.taxon.unique()), ["aquatic", "terrestrial"]], names=["taxon", "origin"]
    )
    support = counts.reindex(idx, fill_value=0).reset_index()
    support["both"] = support.groupby("taxon").n.transform("min").gt(0)
    return support


def association(s):
    """Unambiguous sequence records. Multiple links from one reference are not independent."""
    rows = []
    for scope, g in [
        ("all", s),
        ("analytical_keyword", s[s.analytical_keyword]),
        ("flag_no", s[s[FLAG].eq("No")]),
        ("without_generic_PHA", s[s.Plastic.ne("PHA")]),
    ]:
        u = unique(g[g.canonical], ["chemistry"])
        u = u[u.chemistry.isin(["aromatic_ester", "aliphatic_ester"])]
        for item, v in [
            ("motif", u),
            ("cutinase_name", unique(g, ["name_bin"]).query("name_bin != 'unclassified'")),
        ]:
            if item == "cutinase_name":
                v = u[u.sequence_id.isin(v.sequence_id)]
            x = v.chemistry.eq("aromatic_ester")
            y = v.motif if item == "motif" else v.name_bin.eq("cutinase")
            cells = [int((a & b).sum()) for a in [x, ~x] for b in [y, ~y]]
            a, b, c, d = cells
            odds, p = fisher_exact([[a, b], [c, d]])
            rows.append([scope, item, a, b, c, d, odds, p])
    return pd.DataFrame(
        rows,
        columns=[
            "scope",
            "indicator",
            "aromatic_yes",
            "aromatic_no",
            "aliphatic_yes",
            "aliphatic_no",
            "unadjusted_odds_ratio",
            "descriptive_fisher_p",
        ],
    )


def components(u, refs):
    """Connect exact Ref strings and proteins transitively to isolate shared reports."""
    links = defaultdict(set)
    for seq, r in refs[["sequence_id", "ref_id"]].itertuples(index=False, name=None):
        links[seq].add(r)
        links[r].add(seq)
    labels = {}
    for seq in sorted(u.sequence_id):
        if seq in labels:
            continue
        stack = [seq]
        while stack:
            v = stack.pop()
            if v in labels:
                continue
            labels[v] = seq
            stack.extend(links[v] - labels.keys())
    return u.sequence_id.map(labels).to_numpy()


def compare(s, draws=999):
    """Report-blocked prediction of recorded ester category on the same sequences."""
    eligible = s[s.canonical]
    single = unique(eligible, ["chemistry", "taxon", "name_bin"])
    single = single[
        single.chemistry.isin(["aromatic_ester", "aliphatic_ester"])
        & single.name_bin.ne("unclassified")
        & single.taxon.ne("unknown")
    ]
    require(single.chemistry.nunique() == 2, "No matched classes")
    blocks = components(single, s)
    y = single.chemistry.eq("aromatic_ester").to_numpy(float)
    train = (blocks[:, None] != blocks[None, :]).astype(float)
    prior = (train @ y) / train.sum(1)
    require(np.isfinite(prior).all(), "Single reference block")
    pred = {"prior": prior}
    support = {}
    for k in ["name_bin", "taxon", "motif"]:
        x = single[k].to_numpy()
        neighbors = train * (x[:, None] == x[None, :])
        support[k] = int((neighbors.sum(1) > 0).sum())
        pred[k] = (neighbors @ y + 2 * prior) / (neighbors.sum(1) + 2)
    errors = {k: (p - y) ** 2 for k, p in pred.items()}
    groups = np.unique(blocks)
    rng = np.random.default_rng(SEED + 64)
    weights = rng.exponential(size=(draws, len(groups)))
    rows = []
    for k, err in errors.items():
        avg = np.array([err[blocks == b].mean() for b in groups])
        dif = err - errors["taxon"]
        delta = np.array([dif[blocks == b].mean() for b in groups])
        samples = weights @ delta / weights.sum(1)
        rows.append(
            [
                k,
                len(single),
                int(y.sum()),
                len(groups),
                support.get(k, len(single)),
                err.mean(),
                avg.mean(),
                delta.mean(),
                *np.quantile(samples, [0.025, 0.975]),
            ]
        )
    return pd.DataFrame(
        rows,
        columns=[
            "feature",
            "n",
            "aromatic",
            "blocks",
            "seen_category",
            "sequence_brier",
            "block_brier",
            "delta_vs_taxon",
            "weight_q025",
            "weight_q975",
        ],
    )


def run(root, out):
    s = read(root)
    cols = [
        "source_line",
        "sequence_id",
        "ref_id",
        "Plastic",
        "chemistry",
        "environment",
        "taxon",
        "name_bin",
        "canonical",
        "motif",
        "analytical_keyword",
        FLAG,
    ]
    save(s[cols], out, "archive_links")
    for key in ("chemistry", "environment"):
        save(coverage(s, key), out, "archive_" + key)
    save(coverage(s, ["chemistry", "name_bin"]), out, "archive_names")
    save(overlap(s), out, "archive_overlap")
    save(association(s), out, "archive_associations")
    save(compare(s), out, "archive_prediction")
