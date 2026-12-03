#!/usr/bin/env python3
"""
Menopause timing of CT studies for women in the SL INT GWAS cohort (Aim 2C rerun of the 9/29
checks), on the final-QC study table from build_hepatic_fat_phenotype.py. Part 1 only so far.

Study = one accession; study table = one row per person x accession x phase (native + PV,
liver and spleen both present, final QC). Writes summary tables only, no per-person rows.

Run with:
    python3 menopause_rerun.py [--outdir DIR]
"""
import argparse
import sys
from datetime import date
from pathlib import Path

import pandas as pd

from build_hepatic_fat_phenotype import CLEAN_CACHE_FILE, PHASES, PHASE_PRIORITY, load_and_qc, study_level

# ============================================================================
# SETTINGS
# ============================================================================
BASE = Path("/project/verma_shared/projects/Liver_IDPs")
PHENO_FILES = {anc: BASE / "covariates" / f"hepatic_fat_pheno_SL_transformed_{anc}.csv" for anc in ("EUR", "AFR")}
STACKED_FILE = BASE / "covariates" / "hepatic_fat_pheno_SL_transformed_EUR_AFR.csv"
PHENO_DIR = Path("/static/PMBB/PMBB-Release-2026-4.0/Phenotype/4.0")
PERSON_FILE = PHENO_DIR / "PMBB-Release-2026-4.0_phenotype_person.txt"
GYN_FILE = PHENO_DIR / "PMBB-Release-2026-4.0_phenotype_gyn_hx.txt"
COVARIATE_FILE = PHENO_DIR / "PMBB-Release-2026-4.0_phenotype_covariates.txt"
MENO_COL = "age_menopause"
FEMALE = 2                       # Sex: 1 = male, 2 = female (build_hepatic_fat_phenotype.py)
PRE_MAX, POST_MIN = 45, 55       # age proxy: <45 pre, 45-54 excluded, >=55 post
GROUPS = ["EUR", "AFR", "total"]

# 9/29 numbers (Release 2024-3.0 pre-release files, genotyped women, no final QC, phases mixed)
OLD_929 = {
    "women in cohort": 9384,
    "women with >=1 study <45": 2533,
    "women with >=1 study >=55": 5716,
    "women with known menopause age": 1364,
    "women with >=1 pre study (true)": 350,
    "women with >=1 post study (true)": 1186,
    "years post-menopause, median": 13.15,
    "years until menopause, median": 3.14,
}


def section(title):
    print(f"\n{'=' * 70}\n{title}\n{'=' * 70}")


def by_group(df, func):
    """func(sub) -> dict, for EUR, AFR and total; returns one row per group."""
    rows = []
    for g in GROUPS:
        sub = df if g == "total" else df[df["ancestry"] == g]
        rows.append({"group": g, **func(sub)})
    return pd.DataFrame(rows)


# ============================================================================
# LOAD
# ============================================================================
def load_cohort():
    section("Cohort: women in the SL INT GWAS files")
    parts = []
    for anc, path in PHENO_FILES.items():
        d = pd.read_csv(path, usecols=["person_id", "Sex", "phase_pv", "n_studies"], dtype={"person_id": str})
        d["ancestry"] = anc
        parts.append(d)
        print(f"{path.name}: {len(d):,} people, Sex counts {d['Sex'].value_counts().sort_index().to_dict()}")
    cohort = pd.concat(parts, ignore_index=True)
    if cohort["person_id"].duplicated().any():
        sys.exit("Some person_id appear in both the EUR and AFR files")
    if STACKED_FILE.exists():
        stacked = set(pd.read_csv(STACKED_FILE, usecols=["person_id"], dtype=str)["person_id"])
        print(f"Same IDs as {STACKED_FILE.name}: {stacked == set(cohort['person_id'])}")
    women = cohort[cohort["Sex"] == FEMALE].copy()
    women["gwas_phase"] = women["phase_pv"].map({0: "native", 1: "portal_venous"})
    print(f"Women (Sex == {FEMALE}): " + ", ".join(f"{a} {(women['ancestry'] == a).sum():,}" for a in PHENO_FILES)
          + f", total {len(women):,}")
    return women


def load_birth_dates():
    cols = ["person_id", "year_of_birth", "month_of_birth", "day_of_birth"]
    p = pd.read_csv(PERSON_FILE, sep="\t", usecols=cols, dtype={"person_id": str})
    if p["person_id"].duplicated().any():
        sys.exit(f"{PERSON_FILE.name}: duplicated person_id")
    n_no_md = (p["month_of_birth"].isna() | p["day_of_birth"].isna()).sum()
    p["birth_date"] = pd.to_datetime(dict(year=p["year_of_birth"], month=p["month_of_birth"].fillna(7),
                                          day=p["day_of_birth"].fillna(1)), errors="coerce")
    print(f"{PERSON_FILE.name}: {len(p):,} people; month/day missing (set to Jul 1): {n_no_md:,}; "
          f"no usable birth date: {p['birth_date'].isna().sum():,}")
    return p[["person_id", "birth_date"]]


def check_birth_vs_sample_age(birth):
    """Validates the birth dates: age at sample_date from birth date vs the release's sample_age."""
    c = pd.read_csv(COVARIATE_FILE, sep="\t", usecols=["person_id", "sample_date", "sample_age"], dtype={"person_id": str})
    c = c.merge(birth, on="person_id")
    c["calc"] = (pd.to_datetime(c["sample_date"], errors="coerce") - c["birth_date"]).dt.days / 365.25
    diff = (c["calc"] - pd.to_numeric(c["sample_age"], errors="coerce")).dropna()
    print(f"Birth-date check vs covariates sample_age (n {len(diff):,}): median diff {diff.median():+.2f} y, "
          f"|diff| <= 1 y for {(diff.abs() <= 1).mean():.1%}")


def load_menopause_age():
    g = pd.read_csv(GYN_FILE, sep="\t", dtype={"person_id": str})
    print(f"{GYN_FILE.name}: {len(g):,} rows, columns {g.columns.tolist()}")
    g[MENO_COL] = pd.to_numeric(g[MENO_COL], errors="coerce")
    g = g.dropna(subset=[MENO_COL])
    n_vals = g.groupby("person_id")[MENO_COL].nunique()
    print(f"  people with a menopause age: {len(n_vals):,}; with >1 distinct value: {(n_vals > 1).sum():,} "
          f"(median of their values used)")
    return g.groupby("person_id")[MENO_COL].median().rename("meno_age").reset_index()


def load_studies(women, birth):
    """Final-QC SL study table (one row per person x accession x phase) for cohort women, with age at study."""
    section("Study table (final QC, from build_hepatic_fat_phenotype.py)")
    _, qc = load_and_qc()
    study = study_level(qc, "SL")
    study = study[study["person_id"].isin(set(women["person_id"]))].copy()

    idp = pd.read_pickle(CLEAN_CACHE_FILE)[["person_id", "accession", "phase", "study_date"]]
    idp = idp[idp["phase"].isin(PHASES)]
    idp["person_id"] = idp["person_id"].astype(str)
    idp["study_date"] = pd.to_datetime(idp["study_date"], errors="coerce")
    n_dates = idp.groupby(["person_id", "accession"])["study_date"].nunique()
    print(f"Accessions with >1 study_date across rows: {(n_dates > 1).sum():,} (earliest date used)")
    dates = idp.groupby(["person_id", "accession"])["study_date"].min().reset_index()

    study = (study.merge(dates, on=["person_id", "accession"], how="left")
                  .merge(birth, on="person_id", how="left")
                  .merge(women[["person_id", "ancestry", "gwas_phase", "n_studies"]], on="person_id"))
    study["age_at_study"] = (study["study_date"] - study["birth_date"]).dt.days / 365.25
    study["in_gwas_value"] = study["phase"] == study["gwas_phase"]
    print(f"Rows: {len(study):,}; missing study_date {study['study_date'].isna().sum():,}; "
          f"missing age at study {study['age_at_study'].isna().sum():,}")

    # GWAS value check: studies in her chosen phase should equal n_studies in the phenotype file
    chosen = study[study["in_gwas_value"]].groupby("person_id").size()
    expected = women.set_index("person_id")["n_studies"]
    mismatch = (chosen.reindex(expected.index).fillna(0) != expected).sum()
    print(f"Women whose chosen-phase study count != n_studies in the GWAS file: {mismatch:,} (expect 0)")
    missing = len(set(women["person_id"]) - set(study["person_id"]))
    print(f"Cohort women with no study in the table: {missing:,} (expect 0)")
    return study


# ============================================================================
# SANITY CHECKS
# ============================================================================
def sanity(study, outdir):
    section("Sanity: one row per accession x phase; studies per woman")
    dup = study.duplicated(["person_id", "accession", "phase"]).sum()
    print(f"Duplicated person x accession x phase rows: {dup:,} (expect 0)")
    if dup:
        sys.exit("Study table is not one row per accession x phase")
    both = study.groupby(["person_id", "accession"])["phase"].nunique()
    print(f"Accessions with both native and PV rows: {(both > 1).sum():,} of {len(both):,}")

    def f(sub):
        per = sub.groupby("person_id")["accession"].nunique()
        return {"women": sub["person_id"].nunique(), "studies (accessions)": sub[["person_id", "accession"]].drop_duplicates().shape[0],
                "accession x phase rows": len(sub), "studies per woman, median": per.median(),
                "studies per woman, mean": round(per.mean(), 2), "studies per woman, max": per.max()}
    t = by_group(study, f)
    print(t.to_string(index=False))
    t.to_csv(outdir / "part0_sanity_studies_per_woman.tsv", sep="\t", index=False)


# ============================================================================
# PART 1
# ============================================================================
def one_per_accession(study):
    """One row per person x accession (age at study is the same across phases of one accession)."""
    return (study.sort_values("in_gwas_value", ascending=False)
                 .drop_duplicates(["person_id", "accession"]))


def part1_age_proxy(study, women, outdir):
    section("1.1 Age proxy: <45 pre, 45-54 excluded, >=55 post (age at each study)")
    s = study.dropna(subset=["age_at_study"]).copy()
    s["proxy"] = pd.cut(s["age_at_study"], [-1, PRE_MAX, POST_MIN, 200], right=False,
                        labels=["pre (<45)", "excluded (45-54)", "post (>=55)"])
    n_women = women.groupby("ancestry").size().to_dict()
    n_women["total"] = len(women)
    rows = []
    for g in GROUPS:
        sub = s if g == "total" else s[s["ancestry"] == g]
        acc = one_per_accession(sub)
        for lab in s["proxy"].cat.categories:
            w = acc.loc[acc["proxy"] == lab, "person_id"].nunique()
            rows.append({"group": g, "proxy": lab, "studies": int((acc["proxy"] == lab).sum()),
                         "accession x phase rows": int((sub["proxy"] == lab).sum()),
                         "women with >=1": w, "% of cohort women": round(100 * w / n_women[g], 1)})
        per = acc.groupby("person_id")["proxy"].agg(set)
        w = per.map(lambda x: "pre (<45)" in x and "post (>=55)" in x).sum()
        rows.append({"group": g, "proxy": "both <45 and >=55", "studies": None, "accession x phase rows": None,
                     "women with >=1": int(w), "% of cohort women": round(100 * w / n_women[g], 1)})
    t = pd.DataFrame(rows)
    print(t.to_string(index=False))
    t.to_csv(outdir / "part1_1_age_proxy.tsv", sep="\t", index=False)
    return s


def part1_true_status(study, meno, outdir):
    section("1.2 True status from age_menopause (pre: age at study < menopause age)")
    s = study.merge(meno, on="person_id").dropna(subset=["age_at_study"]).copy()
    s["status"] = (s["age_at_study"] >= s["meno_age"]).map({True: "post", False: "pre"})
    s["years_rel"] = s["age_at_study"] - s["meno_age"]

    def f(sub):
        acc = one_per_accession(sub)
        per = acc.groupby("person_id")["status"].agg(set)
        return {"women with known menopause age": sub["person_id"].nunique(),
                "pre studies": int((acc["status"] == "pre").sum()), "post studies": int((acc["status"] == "post").sum()),
                "pre accession x phase rows": int((sub["status"] == "pre").sum()),
                "post accession x phase rows": int((sub["status"] == "post").sum()),
                "women with >=1 pre": int(per.map(lambda x: "pre" in x).sum()),
                "women with >=1 post": int(per.map(lambda x: "post" in x).sum()),
                "women with both": int(per.map(len).eq(2).sum())}
    t = by_group(s, f)
    print(t.to_string(index=False))
    t.to_csv(outdir / "part1_2_true_status.tsv", sep="\t", index=False)
    return s


def part1_years(s, outdir):
    section("1.3 Years relative to menopause (one value per study)")
    acc = one_per_accession(s)
    rows = []
    for g in GROUPS:
        sub = acc if g == "total" else acc[acc["ancestry"] == g]
        for label, vals in [("years post-menopause", sub.loc[sub["status"] == "post", "years_rel"]),
                            ("years until menopause", -sub.loc[sub["status"] == "pre", "years_rel"])]:
            d = vals.describe()
            rows.append({"group": g, "measure": label, "N studies": int(d["count"]), "mean": d["mean"],
                         "median": vals.median(), "SD": d["std"], "min": d["min"], "Q1": d["25%"],
                         "Q3": d["75%"], "max": d["max"]})
    t = pd.DataFrame(rows).round(2)
    print(t.to_string(index=False))
    t.to_csv(outdir / "part1_3_years_relative.tsv", sep="\t", index=False)
    return t


def pattern(statuses, pre, post):
    has_pre, has_post = pre in statuses, post in statuses
    other = statuses - {pre, post}
    if has_pre and has_post:
        return "mix (pre + post)"
    if has_pre:
        return "all pre" if not other else "pre + 45-54 only"
    if has_post:
        return "all post" if not other else "post + 45-54 only"
    return "all 45-54"


def part1_patterns(proxy_s, true_s, outdir):
    section("1.4 Per-woman pattern: all pre / all post / mix")
    rows = []
    for scope, keep in [("all her studies", lambda d: d), ("studies behind her GWAS value", lambda d: d[d["in_gwas_value"]])]:
        for method, d, col, pre, post in [("true status", true_s, "status", "pre", "post"),
                                          ("age proxy", proxy_s, "proxy", "pre (<45)", "post (>=55)")]:
            d = keep(d)
            for g in GROUPS:
                sub = d if g == "total" else d[d["ancestry"] == g]
                per = one_per_accession(sub).groupby("person_id")[col].agg(lambda x: set(map(str, x)))
                counts = per.map(lambda x: pattern(x, pre, post)).value_counts()
                for pat, n in counts.items():
                    rows.append({"scope": scope, "method": method, "group": g, "pattern": pat, "women": int(n),
                                 "% of women": round(100 * n / len(per), 1)})
    t = pd.DataFrame(rows)
    print(t.to_string(index=False))
    t.to_csv(outdir / "part1_4_patterns_per_woman.tsv", sep="\t", index=False)


def compare_929(women, proxy_s, true_s, years, outdir):
    section("New vs 9/29 (9/29: Release 2024-3.0, old study grouping, no final QC, phases mixed)")
    acc_p = one_per_accession(proxy_s)
    acc_t = one_per_accession(true_s)
    yrs = years[years["group"] == "total"].set_index("measure")["median"]
    new = {
        "women in cohort": len(women),
        "women with >=1 study <45": acc_p.loc[acc_p["proxy"] == "pre (<45)", "person_id"].nunique(),
        "women with >=1 study >=55": acc_p.loc[acc_p["proxy"] == "post (>=55)", "person_id"].nunique(),
        "women with known menopause age": true_s["person_id"].nunique(),
        "women with >=1 pre study (true)": acc_t.loc[acc_t["status"] == "pre", "person_id"].nunique(),
        "women with >=1 post study (true)": acc_t.loc[acc_t["status"] == "post", "person_id"].nunique(),
        "years post-menopause, median": yrs["years post-menopause"],
        "years until menopause, median": yrs["years until menopause"],
    }
    t = pd.DataFrame({"measure": list(OLD_929), "9/29": list(OLD_929.values()),
                      "new (total)": [round(new[k], 2) for k in OLD_929]}, dtype=object)
    print(t.to_string(index=False))
    t.to_csv(outdir / "part1_vs_929.tsv", sep="\t", index=False)


# ============================================================================
# MAIN
# ============================================================================
def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--outdir", default=str(BASE / "analyses" / f"menopause_rerun_{date.today():%Y%m%d}"))
    args = parser.parse_args()
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    women = load_cohort()
    section("Birth dates and menopause age")
    birth = load_birth_dates()
    check_birth_vs_sample_age(birth)
    meno = load_menopause_age()
    study = load_studies(women, birth)
    sanity(study, outdir)

    proxy_s = part1_age_proxy(study, women, outdir)
    true_s = part1_true_status(study, meno, outdir)
    years = part1_years(true_s, outdir)
    part1_patterns(proxy_s, true_s, outdir)
    compare_929(women, proxy_s, true_s, years, outdir)
    print(f"\nTables saved to {outdir}")


if __name__ == "__main__":
    main()
