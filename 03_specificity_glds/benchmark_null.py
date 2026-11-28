"""Directional random-set benchmark; D4a/D10d definition.

The sampling universe is alphabetical. The expression matrix retains the
original DepMap gene-column order, as in cohort_ssgsea.R. Reordering that matrix
changes GSVA's tied-rank ordering. Never reuse a pre-existing sets/scores file.
"""
from pathlib import Path
import hashlib
import json
import subprocess
import sys
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "lib"))
from ah_common import corr
from sheet_output import Sheet
RAW = ROOT / "data/raw"
OUT = ROOT / "work"
RESULTS = OUT / "results"
SEED = 20261030


def main():
    d = pd.read_csv(OUT / "cohort_table.csv", index_col=0)
    sc = pd.read_csv(OUT / "ssgsea_scores_141.csv", index_col=0)
    universe = sorted(c.split(" (")[0] for c in
                      pd.read_csv(RAW / "OmicsExpressionProteinCodingGenesTPMLogp1.csv",
                                  nrows=0, index_col=0).columns)
    assert len(universe) == len(set(universe))
    rng = np.random.default_rng(SEED)
    draws = [rng.choice(universe, 200, replace=False).tolist() for _ in range(1000)]
    pd.DataFrame({"set": [f"random{i+1}" for i in range(1000) for _ in range(200)],
                  "gene": [g for draw in draws for g in draw]}).to_csv(
                      OUT / "random_sets_long.csv", index=False)
    script = r'''
.libPaths(c("rlib", .libPaths()))
suppressPackageStartupMessages(library(GSVA))
stopifnot(as.character(packageVersion("GSVA")) == "2.0.0")
e <- read.csv("data/raw/OmicsExpressionProteinCodingGenesTPMLogp1.csv", check.names=FALSE)
mat <- as.matrix(e[, -1]); rownames(mat) <- e[[1]]
colnames(mat) <- sub(" \\(.*\\)$", "", colnames(mat))
model <- read.csv("data/raw/Model.csv")
ids <- model$ModelID[model$OncotreeLineage %in% c("Pancreas", "Bowel")]
mat <- t(mat[intersect(rownames(mat), ids), , drop=FALSE])
s <- read.csv("work/random_sets_long.csv", stringsAsFactors=FALSE)
sets <- split(s$gene, s$set)
score <- gsva(ssgseaParam(mat, sets, alpha=.25), verbose=FALSE)
write.csv(t(score), "work/random_benchmark_scores_fixed.csv")
'''
    script_path = ROOT / "score_random.R"
    script_path.write_text(script)
    result = subprocess.run(["Rscript", str(script_path)], cwd=ROOT,
                            capture_output=True, text=True)
    (OUT / "random_gsva_fixed.log").write_text(result.stdout + result.stderr)
    result.check_returncode()
    scores = pd.read_csv(OUT / "random_benchmark_scores_fixed.csv", index_col=0)
    pr = pd.read_pickle(OUT / "out/prism_selected.pkl")
    ct = pd.read_pickle(OUT / "out/ctrp_depmap.pkl")
    endpoints = {"GDSC2": d.LN_IC50,
                 "PRISM": pr[pr.name.eq("oxaliplatin")].set_index("depmap_id").auc.reindex(d.index),
                 "CTRPv2": ct[next(c for c in ct if c.startswith("OXALIPLATIN ("))].reindex(d.index)}
    d["TNFA"] = sc["HALLMARK_TNFA_SIGNALING_VIA_NFKB"]
    rows = []
    for screen, y in endpoints.items():
        d["endpoint"] = y
        for adj, covs in [("marginal", []), ("lineage", ["pancreas"])]:
            obs = corr(d, "TNFA", "endpoint", covs)["rho"]
            null = []
            for col in scores:
                z = d.copy()
                z["null"] = scores[col].reindex(d.index)
                null.append(corr(z, "null", "endpoint", covs)["rho"])
            null = np.array(null)
            count = int((null <= obs).sum())
            rows.append(dict(screen=screen, adjustment=adj, n_null=len(null),
                             null_mean=float(null.mean()), null_sd=float(null.std(ddof=1)),
                             null_q2_5=float(np.quantile(null, .025)),
                             null_q97_5=float(np.quantile(null, .975)),
                             observed_rho=obs, count_at_or_below=count,
                             percentile=100 * (1 + count) / 1001))
    table = pd.DataFrame(rows)
    table.to_csv(RESULTS / "Hallmark_benchmark_null.csv", index=False)
    path = RESULTS / "Hallmark_benchmark.csv"
    base = pd.read_csv(path, dtype=str)
    base = base[base.row.astype(int) < 162]
    s = Sheet("Hallmark_benchmark")
    for r in base.itertuples(index=False):
        s.add(int(r.row), int(r.col), r.value)
    s.row(162, ["C. Directional random-gene-set percentiles"])
    s.row(163, ["Screen", "n null sets", "Null mean marginal", "Null SD",
                "Null q2.5", "Null q97.5", "Observed TNFA rho marginal",
                "Percentile marginal", "Null mean lineage-adj",
                "Null SD lineage-adj", "Observed TNFA rho lineage-adj",
                "Percentile lineage-adj"])
    for i, screen in enumerate(endpoints):
        m = table[table.screen.eq(screen)].set_index("adjustment")
        a, b = m.loc["marginal"], m.loc["lineage"]
        s.row(164+i, [screen, int(a.n_null), a.null_mean, a.null_sd,
                       a.null_q2_5, a.null_q97_5, a.observed_rho, a.percentile,
                       b.null_mean, b.null_sd, b.observed_rho, b.percentile])
    s.row(168, ["Percentile = 100 × (1 + #null ≤ observed) / 1001; "
                "NumPy default_rng(20261030); alphabetical sampling universe; "
                "DepMap matrix gene order for GSVA tied-rank scoring."])
    s.save()
    receipt = dict(seed=SEED, universe_n=len(universe), sets=1000,
                   sampling_order="alphabetical", scoring_order="original DepMap columns",
                   sets_sha256=hashlib.sha256((OUT/"random_sets_long.csv").read_bytes()).hexdigest(),
                   scorer="GSVA 2.0.0 ssGSEA alpha=0.25")
    (OUT / "benchmark_definition.json").write_text(json.dumps(receipt, indent=2))
    print(table[["screen", "adjustment", "observed_rho", "count_at_or_below", "percentile"]].to_string(index=False))


if __name__ == "__main__":
    main()
