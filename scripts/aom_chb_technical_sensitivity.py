#!/usr/bin/env python3
"""Reproduce the CHB technical checks and fixed-definition CLR grid."""

import argparse
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, spearmanr
import statsmodels.formula.api as smf

from aom_qin_covariate_sensitivity import PATHWAYS


def analyse_chb(profiles, manifest, qc):
    raw = pd.read_csv(profiles, sep="\t", index_col=0)
    raw = raw.loc[~raw.index.str.contains("|", regex=False)].copy()
    raw.columns = raw.columns.str.replace("_Abundance", "", regex=False)
    raw.index = raw.index.str.split(":").str[0]
    group = pd.read_csv(manifest, sep="\t").set_index("run_accession", verify_integrity=True).group
    reads = pd.read_csv(qc, sep="\t").set_index("run_accession", verify_integrity=True).reads_processed
    if set(raw.columns) != set(group.index) or set(raw.columns) != set(reads.index):
        raise ValueError("CHB sample IDs disagree")
    raw = raw[group.index]
    if group.value_counts().to_dict() != {"S": 11, "M": 9} or not raw.index.is_unique:
        raise ValueError("Unexpected CHB profile dimensions")
    if not np.isfinite(raw).all().all() or (raw < 0).any().any():
        raise ValueError("Invalid pathway values")
    if reads.isna().any() or (reads <= 0).any() or (raw.sum() <= 0).any():
        raise ValueError("Invalid depth or sample totals")
    annotated = raw.drop(index=["UNMAPPED", "UNINTEGRATED"])
    if (annotated.sum() <= 0).any():
        raise ValueError("No annotated abundance for a sample")
    rel = annotated.div(annotated.sum())
    numerator = rel.loc[sorted(PATHWAYS)].sum()
    score = np.log(numerator + 1e-9) - np.log((1 - numerator).clip(lower=0) + 1e-9)
    qc_values = pd.DataFrame({
        "UNMAPPED fraction": raw.loc["UNMAPPED"] / raw.sum(),
        "UNINTEGRATED fraction": raw.loc["UNINTEGRATED"] / raw.sum(),
        "Annotated pathway fraction": annotated.sum() / raw.sum(),
        "Reads processed by MetaPhlAn": reads,
    })
    np.testing.assert_allclose(qc_values.iloc[:, :3].sum(axis=1), 1.0)
    summaries = []
    for label, x in qc_values.items():
        ref, test = x[group == "M"], x[group == "S"]
        row = {"Measure": label, "All median": float(x.median())}
        for name, v in (("M", ref), ("S", test)):
            row.update({f"{name} mean": float(v.mean()), f"{name} median": float(v.median()),
                        f"{name} Q1": float(v.quantile(.25)), f"{name} Q3": float(v.quantile(.75))})
        row["Nominal Mann-Whitney P"] = mannwhitneyu(ref, test, alternative="two-sided", method="asymptotic").pvalue
        row["Spearman rho with selected score"] = spearmanr(x.loc[score.index], score).statistic
        summaries.append(row)
    data = pd.DataFrame({
        "score": score, "injury": group.eq("S").astype(int),
        "unmapped": qc_values["UNMAPPED fraction"], "log_reads": np.log(reads),
    })
    models = []
    for description, formula in (
        ("Unadjusted", "score ~ injury"),
        ("With UNMAPPED fraction", "score ~ injury + unmapped"),
        ("With log processed reads", "score ~ injury + log_reads"),
    ):
        model = smf.ols(formula, data=data, missing="raise").fit(cov_type="HC3", use_t=True)
        if model.model.rank != model.model.exog.shape[1]:
            raise ValueError(f"Rank-deficient model: {description}")
        lo, hi = model.conf_int().loc["injury"]
        models.append({"Model": description, "M n": 9, "S n": 11, "Mean difference, S minus M": model.params["injury"],
                       "HC3 95% CI lower": lo, "HC3 95% CI upper": hi, "Nominal P": model.pvalues["injury"]})

    grid = []
    is_test = group.eq("S").to_numpy()
    allocations = np.array(list(combinations(range(len(group)), int(is_test.sum()))))
    settings = [(epsilon, PATHWAYS, "All six pathways") for epsilon in (1e-9, 1e-8, 1e-6, 1e-5, 1e-4)]
    settings.append((1e-9, PATHWAYS - {"P163-PWY"}, "Without P163-PWY in member mean"))
    for epsilon, members, label in settings:
        logs = np.log(rel + epsilon)
        vals = (logs.loc[sorted(members)].mean() - logs.mean()).to_numpy()
        observed = vals[is_test].mean() - vals[~is_test].mean()
        sums = vals[allocations].sum(axis=1)
        deltas = sums / 11 - (vals.sum() - sums) / 9
        p = np.mean(np.abs(deltas) >= abs(observed) - 1e-12)
        grid.append({"Pseudocount": epsilon, "Member set": label, "Module pathways": len(members), "CLR reference pathways": len(rel),
                     "Mean difference, S minus M": observed, "Nominal exact P": p})
    return pd.DataFrame(summaries), pd.DataFrame(models), pd.DataFrame(grid), score


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("profiles", "manifest", "qc", "output_dir"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    data = analyse_chb(args.profiles, args.manifest, args.qc)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    for name, table in zip(("chb_qc", "chb_technical_models", "chb_clr_grid"), data[:3]):
        table.to_csv(args.output_dir / f"{name}.tsv", sep="\t", index=False)
        print(table.to_string(index=False))


if __name__ == "__main__":
    main()
