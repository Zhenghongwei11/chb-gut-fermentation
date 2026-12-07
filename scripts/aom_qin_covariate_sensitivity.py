#!/usr/bin/env python3
"""Reproduce the AOM Qin covariate sensitivity from the public profiles and metadata."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.formula.api as smf

PATHWAYS = {"CENTFERM-PWY", "PWY-5676", "PWY-5677", "P163-PWY", "P41-PWY", "PWY-5100"}
FORMULAS = {
    "Unadjusted": "score ~ case",
    "Age, sex and BMI adjusted": "score ~ case + age + C(gender) + BMI",
}


def analyse(input_dir):
    meta = pd.read_csv(input_dir / "metadata.tsv", sep="\t")
    raw = pd.read_csv(input_dir / "pathway_abundance_unstratified.tsv", sep="\t", index_col=0)
    if not meta.sample_id.is_unique or not meta.subject_id.is_unique:
        raise ValueError("Expected one profile per participant")
    if set(meta.sample_id) != set(raw.columns) or set(meta.study_name) != {"QinN_2014"}:
        raise ValueError("Profile and phenotype identifiers do not agree")
    expected_groups = meta.study_condition.map({"control": "healthy", "cirrhosis": "cirrhosis"})
    if not expected_groups.equals(meta.group):
        raise ValueError("Analysis group differs from the study-condition phenotype")
    raw = raw.loc[~raw.index.str.contains(r"\||^UNMAPPED$|^UNINTEGRATED$", regex=True)]
    raw.index = raw.index.str.split(":").str[0]
    if not raw.index.is_unique or raw.isna().any().any() or (raw < 0).any().any() or (raw.sum() <= 0).any():
        raise ValueError("Invalid pathway matrix")
    present = sorted(PATHWAYS & set(raw.index))
    if present != sorted(PATHWAYS - {"P41-PWY"}):
        raise ValueError("Unexpected selected pathways in the Qin resource")
    rel = raw.div(raw.sum())
    numerator = rel.loc[present].sum()
    score = np.log(numerator + 1e-9) - np.log((1 - numerator).clip(lower=0) + 1e-9)
    data = meta.merge(score.rename("score"), left_on="sample_id", right_index=True, validate="one_to_one")
    data["case"] = data.group.eq("cirrhosis").astype(int)
    if len(data) != 237 or data[["age", "BMI", "gender", "score"]].isna().any().any():
        raise ValueError("Unexpected complete-case set")
    if set(data.gender) != {"male", "female"} or data.groupby("case").gender.nunique().ne(2).any():
        raise ValueError("Expected both recorded sex categories in each arm")
    # One case has a nonspecific disease field but a cirrhosis study-condition/subtype.
    discordant = data.case.eq(1) & ~data.disease.str.contains("cirrhosis", na=False)
    if discordant.sum() != 1 or not data.loc[discordant, "disease_subtype"].str.contains("cirrhosis").all():
        raise ValueError("Unexpected disagreement among phenotype fields")
    subtype = data.disease_subtype.fillna("").str.split(";")
    hbv = subtype.map(lambda tokens: "HBV" in tokens)
    if (hbv & data.case.eq(0)).any() or hbv.sum() != 99:
        raise ValueError("Unexpected HBV-coded case count")
    ascites = subtype.map(lambda tokens: "ascites" in tokens)
    rows = []
    for sample, subset in [
        ("All linked participants", data),
        ("Excluding one discordant disease field", data.loc[~discordant]),
        ("HBV-coded cirrhosis cases versus healthy controls", data.loc[data.case.eq(0) | hbv]),
    ]:
        if subset.groupby("case").gender.nunique().ne(2).any():
            raise ValueError(f"Recorded sex does not overlap: {sample}")
        for covariate in ("age", "BMI"):
            limits = subset.groupby("case")[covariate].agg(["min", "max"])
            if limits["min"].max() >= limits["max"].min():
                raise ValueError(f"No {covariate} overlap: {sample}")
        for name, formula in FORMULAS.items():
            fit = smf.ols(formula, data=subset, missing="raise").fit(cov_type="HC3", use_t=True)
            if fit.model.rank != fit.model.exog.shape[1]:
                raise ValueError("Rank-deficient adjustment model")
            lo, hi = fit.conf_int().loc["case"]
            rows.append({
                "Analysis set": sample, "Model": name,
                "Cirrhosis n": int(subset.case.sum()), "Control n": int((1 - subset.case).sum()),
                "Score difference": fit.params["case"], "HC3 95% CI lower": lo,
                "HC3 95% CI upper": hi, "Nominal P": fit.pvalues["case"],
                "Max leverage": fit.get_influence().hat_matrix_diag.max(),
            })
    covariates = [
        {
            "Group": group.capitalize(), "n": len(subset), "Median age (years)": subset.age.median(),
            "Age range (years)": f"{subset.age.min():g} to {subset.age.max():g}",
            "Male n (%)": f"{subset.gender.eq('male').sum()} ({subset.gender.eq('male').mean():.1%})",
            "Median BMI": subset.BMI.median(),
            "BMI range": f"{subset.BMI.min():g} to {subset.BMI.max():g}",
            "Recorded alcohol use n": int(subset.alcohol.eq("yes").sum()),
            "HBV code present n": int(hbv.loc[subset.index].sum()),
            "Ascites code present n": int(ascites.loc[subset.index].sum()),
            "Child-Pugh score recorded n": int(subset.ctp.notna().sum()),
            "Child-Pugh range": f"{subset.ctp.min():g} to {subset.ctp.max():g}" if subset.ctp.notna().any() else None,
            "Medication field populated n": int(subset.antibiotics_family.notna().sum()),
        }
        for group, subset in data.groupby("group", sort=True)
    ]
    return pd.DataFrame(rows), pd.DataFrame(covariates), len(raw.index) - len(present)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input_dir", type=Path, help="Qin curated metadata and unstratified profiles")
    parser.add_argument("output_dir", type=Path)
    args = parser.parse_args()
    estimates, summary, background_n = analyse(args.input_dir)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    estimates.to_csv(args.output_dir / "qin_adjustment.tsv", sep="\t", index=False)
    summary.to_csv(args.output_dir / "qin_covariates.tsv", sep="\t", index=False)
    print(estimates.to_string(index=False))
    print(summary.to_string(index=False))
    print(f"Qin background pathways: {background_n}")


if __name__ == "__main__":
    main()
