#!/usr/bin/env python3
"""
Aim 2C sample sizes and power. Rebuilds the Part 1 study table with menopause_rerun.py's own functions (same
definitions; that file is not changed) and reports, by ancestry and total:
  - birth-date check (age at sample_date from birth date vs sample_age) for cohort women;
  - Tier 1, true status from age_menopause, using only the studies behind each woman's GWAS value:
    all pre / all post / mixed (mixed counted, not assigned);
  - Tier 2, age proxy from her median age at those studies: pre < 45, excluded 45-54, post >= 55;
  - mean/SD age at CT and BMI availability per group (BMI only if --bmi_file is given);
  - minimum detectable post - pre difference in SNP effect (SD units) at 80% power;
  - CT phase behind each woman's GWAS value (native / portal venous) by tier and group, with a pre vs post test;
  - Tier 2 age proxy vs Tier 1 true status (Tier 1 women, mixed excluded): accuracy with exact 95% CIs, overall
    and within hepatic fat levels (female SL INT; cut points from all cohort women), high vs low Fisher tests;
  - stricter pre cutoffs (< 45, < 40, < 35; post >= 55): accuracy, women kept by ancestry x phase, detectable difference.
Writes summary tables only (no per-person rows) to --outdir.

Run with (on the cluster):
    python3 2C_numbers.py --part1_dir <Part 1 output folder> [--bmi_file F --bmi_col C [--bmi_date_col D]]
"""
import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

BASE = Path("/project/verma_shared/projects/Liver_IDPs")
GROUPS = ["EUR", "AFR", "total"]
OLD = {"pre": 349, "post": 1015, "N": 1364}       # earlier Tier 1 counts (Release 2024-3.0 checks)
MAFS = [0.05, 0.10, 0.20, 0.40]
N_LOCI = 49
ALPHAS = {"0.05": 0.05, f"0.05/{N_LOCI}": 0.05 / N_LOCI}
POWER = 0.80
# PNPLA3 rs738409 G (fat-raising) in the female GWAS (INT within ancestry x phase x sex), from
# sex_het_within_ancestry_prespecified_chen2025.tsv: (MAF, beta per G allele).
# total = N-weighted MAF of EUR_F (0.2300, N 5,713) and AFR_F (0.1459, N 2,920); beta = female EUR + AFR IVW meta.
PNPLA3 = {"EUR": (0.2300, 0.1443), "total": (0.2016, 0.1649)}

parser = argparse.ArgumentParser()
parser.add_argument("--code_dir", default=BASE / "covariates",
                    help="folder holding menopause_rerun.py and build_hepatic_fat_phenotype.py")
parser.add_argument("--part1_dir", help="Part 1 output folder (menopause_rerun_YYYYMMDD), for the Tier 1 cross-check")
parser.add_argument("--outdir", default=BASE / "phenotyping" / "menopause_2C_numbers")
parser.add_argument("--bmi_file", help="file with BMI (tab-separated unless --bmi_sep)")
parser.add_argument("--bmi_col", default="bmi")
parser.add_argument("--bmi_id_col", default="person_id")
parser.add_argument("--bmi_date_col", help="measurement date; if given, use the BMI nearest her median CT date")
parser.add_argument("--bmi_window_days", type=int, default=365)
parser.add_argument("--bmi_sep", default="\t")
parser.add_argument("--bmi_outlier_col", help="flag column; rows flagged 1/true/yes are dropped")
parser.add_argument("--female_pheno_dir", default=BASE / "covariates",
                    help="holds hepatic_fat_pheno_SL_transformed_{EUR,AFR}_F.csv (female GWAS phenotype)")
args = parser.parse_args()
outdir = Path(args.outdir)
outdir.mkdir(parents=True, exist_ok=True)

sys.path.insert(0, str(args.code_dir))
import menopause_rerun as mr   # noqa: E402


def groups(df):
    for g in GROUPS:
        yield g, (df if g == "total" else df[df["ancestry"] == g])


# ---------------------------------------------------------------- data (Part 1 definitions)
women = mr.load_cohort()
birth = mr.load_birth_dates()
meno = mr.load_menopause_age()
study = mr.load_studies(women, birth)

# birth-date check, cohort women only
c = pd.read_csv(mr.COVARIATE_FILE, sep="\t", usecols=["person_id", "sample_date", "sample_age"], dtype={"person_id": str})
c = women[["person_id", "ancestry"]].merge(c.drop_duplicates("person_id"), on="person_id", how="left").merge(birth, on="person_id", how="left")
c["diff"] = ((pd.to_datetime(c["sample_date"], errors="coerce") - c["birth_date"]).dt.days / 365.25
             - pd.to_numeric(c["sample_age"], errors="coerce"))

# one row per woman, from the studies behind her GWAS value (one phase, so one row per accession)
g = study[study["in_gwas_value"]].dropna(subset=["age_at_study"])
pw = g.groupby("person_id").agg(age_med=("age_at_study", "median"), date_med=("study_date", "median"))
pw = women.set_index("person_id")[["ancestry", "gwas_phase"]].join(pw)
st = g.merge(meno, on="person_id")
st["status"] = np.where(st["age_at_study"] >= st["meno_age"], "post", "pre")   # same rule as Part 1
sets = st.groupby("person_id")["status"].agg(set)
pw["tier1"] = sets.map(lambda x: "mixed" if len(x) == 2 else next(iter(x)))
pw["has_meno"] = pw.index.isin(meno["person_id"])
pw["tier2"] = pd.cut(pw["age_med"], [-np.inf, 45, 55, np.inf], right=False, labels=["pre", "excluded", "post"]).astype(object)


def load_bmi():
    cols = ([args.bmi_id_col, args.bmi_col] + ([args.bmi_date_col] if args.bmi_date_col else [])
            + ([args.bmi_outlier_col] if args.bmi_outlier_col else []))
    b = pd.read_csv(args.bmi_file, sep=args.bmi_sep, usecols=cols, dtype={args.bmi_id_col: str})
    b = b.rename(columns={args.bmi_id_col: "person_id", args.bmi_col: "bmi"})
    print(f"BMI file: {len(b):,} rows")
    if args.bmi_outlier_col:
        flag = b[args.bmi_outlier_col].astype(str).str.strip().str.lower()
        print(f"  {args.bmi_outlier_col} values: {flag.value_counts(dropna=False).to_dict()}")
        b = b[~flag.isin(["1", "1.0", "true", "t", "yes", "y"])]
        print(f"  after dropping flagged rows: {len(b):,}")
    b["bmi"] = pd.to_numeric(b["bmi"], errors="coerce")
    b = b[b["bmi"].between(10, 80) & b["person_id"].isin(pw.index)]
    if not args.bmi_date_col:
        print(f"BMI: no date column; using each woman's median BMI ({b['person_id'].nunique():,} women)")
        return b.groupby("person_id")["bmi"].median()
    b["gap"] = (pd.to_datetime(b[args.bmi_date_col], errors="coerce") - b["person_id"].map(pw["date_med"])).dt.days.abs()
    b = b[b["gap"] <= args.bmi_window_days].sort_values("gap").drop_duplicates("person_id")
    print(f"BMI: nearest to median CT date within {args.bmi_window_days} days ({len(b):,} women)")
    return b.set_index("person_id")["bmi"]


pw["bmi"] = load_bmi() if args.bmi_file else np.nan
bmi_note = "" if args.bmi_file else "BMI not loaded (use --bmi_file)"

# ---------------------------------------------------------------- sample sizes
rows = []


def add(section, grp, cls, sub, n_base=None, extra=None):
    n = len(sub)
    r = {"section": section, "group": grp, "class": cls, "n_women": n,
         "pct": round(100 * n / n_base, 1) if n_base else np.nan,
         "mean_age_at_ct": round(sub["age_med"].mean(), 1) if n else np.nan,
         "sd_age_at_ct": round(sub["age_med"].std(), 1) if n > 1 else np.nan,
         "n_with_bmi": int(sub["bmi"].notna().sum()) if args.bmi_file else np.nan,
         "pct_with_bmi": round(100 * sub["bmi"].notna().mean(), 1) if args.bmi_file and n else np.nan,
         "note": ""}
    r.update(extra or {})
    rows.append(r)


for grp, sub in groups(pw):
    add("cohort", grp, "women in SL INT GWAS", sub)
    add("cohort", grp, "with age at CT", sub[sub["age_med"].notna()], len(sub))
for grp, sub in groups(c):
    ok = sub["diff"].dropna()
    rows.append({"section": "birth-date check", "group": grp, "class": "|computed age - sample_age| <= 1 y",
                 "n_women": len(ok), "pct": round(100 * (ok.abs() <= 1).mean(), 1) if len(ok) else np.nan,
                 "note": f"median diff {ok.median():+.2f} y; {len(sub) - len(ok)} women missing a value"})
for grp, sub in groups(pw):
    m = sub[sub["has_meno"]]
    add("tier 1", grp, "with menopause age", m, len(sub))
    t1 = sub[sub["tier1"].notna()]
    add("tier 1", grp, "with menopause age and age at CT (classified)", t1, len(sub))
    for cls in ("pre", "post", "mixed"):
        add("tier 1", grp, cls, t1[t1["tier1"] == cls], len(t1))
    a = sub[sub["age_med"].notna()]
    for cls in ("pre", "excluded", "post"):
        add("tier 2", grp, cls, a[a["tier2"] == cls], len(a))
size = pd.DataFrame(rows)
size.loc[size["section"].isin(["tier 1", "tier 2", "cohort"]) & (size["note"] == ""), "note"] = bmi_note
size.to_csv(outdir / "2C_sample_sizes.tsv", sep="\t", index=False, na_rep="NA")
with pd.option_context("display.width", 250, "display.max_columns", 20):
    print("\n" + size.drop(columns="note").to_string(index=False))

# cross-check Tier 1 against Part 1's pattern table (studies behind her GWAS value, true status)
if args.part1_dir:
    p1 = pd.read_csv(Path(args.part1_dir) / "part1_4_patterns_per_woman.tsv", sep="\t")
    p1 = p1[(p1["scope"] == "studies behind her GWAS value") & (p1["method"] == "true status")]
    name = {"all pre": "pre", "all post": "post", "mix (pre + post)": "mixed"}
    for grp in GROUPS:
        a = p1[p1["group"] == grp].assign(cls=lambda d: d["pattern"].map(name)).set_index("cls")["women"]
        b = size[(size["section"] == "tier 1") & (size["group"] == grp)].set_index("class")["n_women"]
        bad = [k for k in name.values() if int(a.get(k, 0)) != int(b.get(k, 0))]
        print(f"Tier 1 vs Part 1 ({grp}): {'match' if not bad else 'MISMATCH in ' + ', '.join(bad)}")


# CT phase behind the GWAS value, by tier: counts, % native, pre vs post test (Pearson chi-square, no continuity
# correction; Fisher's exact alongside for small Tier 1 cells)
phase_rows = []
for tier, col, classes in (("Tier 1", "tier1", ("pre", "post", "mixed")), ("Tier 2", "tier2", ("pre", "post", "excluded"))):
    for grp, sub in groups(pw):
        for cls in classes:
            s = sub[sub[col] == cls]
            nat, pv = int((s["gwas_phase"] == "native").sum()), int((s["gwas_phase"] == "portal_venous").sum())
            phase_rows.append({"tier": tier, "group": grp, "class": cls if cls != "excluded" else "45-54 (excluded)",
                               "n_women": len(s), "n_native": nat, "n_portal_venous": pv,
                               "pct_native": round(100 * nat / len(s), 1) if len(s) else np.nan})
        tab = [[int(((sub[col] == c) & (sub["gwas_phase"] == ph)).sum()) for ph in ("native", "portal_venous")]
               for c in ("pre", "post")]
        if min(sum(r) for r in tab) > 0 and min(sum(c) for c in zip(*tab)) > 0:
            chi2, p, _, exp = stats.chi2_contingency(tab, correction=False)
            phase_rows.append({"tier": tier, "group": grp, "class": "pre vs post test", "chi2_1df": chi2, "p_chi2": p,
                               "p_fisher": stats.fisher_exact(tab)[1], "min_expected_count": exp.min()})
phase = pd.DataFrame(phase_rows)
phase.to_csv(outdir / "2C_phase_by_tier.tsv", sep="\t", index=False, float_format="%.4g", na_rep="NA")
with pd.option_context("display.width", 250, "display.max_columns", 20):
    print("\n" + phase.to_string(index=False, float_format=lambda x: f"{x:.3g}"))


# Tier 2 age proxy vs Tier 1 true status, overall and within hepatic fat levels
def exact_ci(k, n):
    if n == 0:
        return np.nan, np.nan
    lo = stats.beta.ppf(0.025, k, n - k + 1) if k > 0 else 0.0
    hi = stats.beta.ppf(0.975, k + 1, n - k) if k < n else 1.0
    return lo, hi


fat = pd.concat([pd.read_csv(Path(args.female_pheno_dir) / f"hepatic_fat_pheno_SL_transformed_{a}_F.csv",
                             usecols=["person_id", "hepatic_fat"], dtype={"person_id": str}) for a in ("EUR", "AFR")])
pw["fat"] = fat.set_index("person_id")["hepatic_fat"]
q = pw["fat"].quantile([0.05, 0.10, 0.25, 0.50, 0.75, 0.90, 0.95])   # cut points from all cohort women
v = pw[pw["tier1"].isin(["pre", "post"])].copy()
v["5%"] = np.select([v["fat"] <= q[0.05], v["fat"] >= q[0.95]], ["bottom 5%", "top 5%"], "middle 90%")
v["10%"] = np.select([v["fat"] <= q[0.10], v["fat"] >= q[0.90]], ["bottom 10%", "top 10%"], "middle 80%")
v["quartiles"] = pd.cut(v["fat"], [-np.inf, q[0.25], q[0.50], q[0.75], np.inf],
                        labels=["Q1 (lowest)", "Q2", "Q3", "Q4 (highest)"]).astype(str)
v["all"] = "all"
PROXY = {"pre": ("< 45", "pre"), "post": (">= 55", "post")}
vrows = []
for grp, sub in groups(v):
    for lab, cls in (("< 45", "pre"), ("45-54", "excluded"), (">= 55", "post")):   # cross-tab
        s = sub[sub["tier2"] == cls]
        n_pre, n_post = int((s["tier1"] == "pre").sum()), int((s["tier1"] == "post").sum())
        vrows.append({"section": "cross-tab", "scheme": "all", "bin": "all", "group": grp, "proxy": lab, "n": len(s),
                      "n_true_pre": n_pre, "n_true_post": n_post, "small_cell_lt_11": min(len(s), n_pre, n_post) < 11})
    for scheme in ("all", "5%", "10%", "quartiles"):
        for b in sorted(sub[scheme].unique()):
            for cls, (lab, truth) in PROXY.items():
                s = sub[(sub[scheme] == b) & (sub["tier2"] == cls)]
                n, k = len(s), int((s["tier1"] == truth).sum())
                lo, hi = exact_ci(k, n)
                vrows.append({"section": "accuracy", "scheme": scheme, "bin": b, "group": grp, "proxy": lab,
                              "truth_expected": truth, "n": n, "n_correct": k,
                              "pct_correct": round(100 * k / n, 1) if n else np.nan,
                              "ci95_low": round(100 * lo, 1), "ci95_high": round(100 * hi, 1),
                              "small_cell_lt_11": min(n, k, n - k) < 11})
    for scheme, hi_b, lo_b in (("5%", "top 5%", "bottom 5%"), ("10%", "top 10%", "bottom 10%"),
                               ("quartiles", "Q4 (highest)", "Q1 (lowest)")):
        for cls, (lab, truth) in PROXY.items():
            cell = [[int(((sub[scheme] == b) & (sub["tier2"] == cls) & (sub["tier1"] == truth)).sum()),
                     int(((sub[scheme] == b) & (sub["tier2"] == cls) & (sub["tier1"] != truth)).sum())] for b in (hi_b, lo_b)]
            ok = all(sum(r) > 0 for r in cell)
            vrows.append({"section": "high vs low (Fisher)", "scheme": scheme, "bin": f"{hi_b} vs {lo_b}", "group": grp,
                          "proxy": lab, "truth_expected": truth,
                          "n": sum(map(sum, cell)), "n_correct": cell[0][0] + cell[1][0],
                          "pct_correct_high": round(100 * cell[0][0] / sum(cell[0]), 1) if sum(cell[0]) else np.nan,
                          "pct_correct_low": round(100 * cell[1][0] / sum(cell[1]), 1) if sum(cell[1]) else np.nan,
                          "p_fisher": stats.fisher_exact(cell)[1] if ok else np.nan,
                          "small_cell_lt_11": min(min(r) for r in cell) < 11})
val = pd.DataFrame(vrows)
val.to_csv(outdir / "2C_proxy_validation.tsv", sep="\t", index=False, float_format="%.4g", na_rep="NA")
with pd.option_context("display.width", 250, "display.max_columns", 25, "display.max_rows", 500):
    print("\nTier 2 proxy vs Tier 1 true status (Tier 1 women, mixed excluded):")
    print(val.to_string(index=False, float_format=lambda x: f"{x:.3g}"))


# Stricter pre cutoffs (< 45, < 40, < 35; post stays >= 55): proxy accuracy in Tier 1 women, Tier 2 women kept by
# ancestry x phase, and the minimum detectable difference. Groups with n < 11 show "<11" and no % or CI.
def n_show(n):
    return str(int(n)) if n >= 11 else "<11"


def mde_cells(cells, f=0.20, alpha=0.05, power=POWER):
    """cells: list of (n_pre, n_post); IVW of per-cell differences -> minimum detectable difference."""
    v2 = 2 * f * (1 - f)
    w = sum(1 / (1 / (v2 * a) + 1 / (v2 * b)) for a, b in cells if a > 0 and b > 0)
    return (stats.norm.isf(alpha / 2) + stats.norm.ppf(power)) / np.sqrt(w) if w else np.nan


crows = []
post_all = pw[pw["age_med"] >= 55]
for cut in (45, 40, 35):
    lab = f"< {cut}"
    for grp, sub in groups(v):   # accuracy, Tier 1 women (mixed excluded)
        for b in ["all", "Q1 (lowest)", "Q2", "Q3", "Q4 (highest)"]:
            s = sub[(sub["age_med"] < cut) & (sub["quartiles"] == b if b != "all" else True)]
            n, k = len(s), int((s["tier1"] == "pre").sum())
            lo, hi = exact_ci(k, n)
            big = n >= 11   # % and exact CI together reveal counts, so both are masked when n < 11
            crows.append({"section": "accuracy (% truly pre)", "cutoff": lab, "group": grp, "bin": b, "n": n_show(n),
                          "pct_correct": round(100 * k / n, 1) if big else np.nan,
                          "ci95_low": round(100 * lo, 1) if big else np.nan,
                          "ci95_high": round(100 * hi, 1) if big else np.nan})
        cell = [[int(((sub["quartiles"] == b) & (sub["age_med"] < cut) & (sub["tier1"] == t)).sum()) for t in ("pre", "post")]
                for b in ("Q4 (highest)", "Q1 (lowest)")]
        crows.append({"section": "Q4 vs Q1 (Fisher)", "cutoff": lab, "group": grp, "bin": "Q4 (highest) vs Q1 (lowest)",
                      "pct_correct_Q4": round(100 * cell[0][0] / sum(cell[0]), 1) if sum(cell[0]) >= 11 else np.nan,
                      "pct_correct_Q1": round(100 * cell[1][0] / sum(cell[1]), 1) if sum(cell[1]) >= 11 else np.nan,
                      "p_fisher": stats.fisher_exact(cell)[1] if all(sum(r) for r in cell) else np.nan})
    cells = {}
    for grp, sub in groups(pw):   # Tier 2 women kept, all cohort women
        pre = sub[sub["age_med"] < cut]
        for ph in ("native", "portal_venous", "all phases"):
            p_ = pre if ph == "all phases" else pre[pre["gwas_phase"] == ph]
            crows.append({"section": "Tier 2 pre women kept", "cutoff": lab, "group": grp, "bin": ph, "n": n_show(len(p_)),
                          "pct_of_cutoff45": round(100 * len(p_) / max(1, len(sub[(sub["age_med"] < 45) &
                                               ((sub["gwas_phase"] == ph) if ph != "all phases" else True)])), 1)})
        if grp != "total":
            cells[grp] = [(int((pre["gwas_phase"] == ph).sum()),
                           int(((post_all["ancestry"] == grp) & (post_all["gwas_phase"] == ph)).sum()))
                          for ph in ("native", "portal_venous")]
    for pop, cl in (("EUR", cells["EUR"]), ("EUR + AFR", cells["EUR"] + cells["AFR"])):
        n_pre, n_post = sum(a for a, _ in cl), sum(b for _, b in cl)
        crows.append({"section": "minimum detectable difference (SD; MAF 0.20, alpha 0.05, 80% power)", "cutoff": lab,
                      "group": pop, "bin": "post >= 55", "n": n_show(n_pre),
                      "mde_unstratified": mde_cells([(n_pre, n_post)]), "mde_within_phase": mde_cells(cl)})
cut_t = pd.DataFrame(crows)
cut_t.to_csv(outdir / "2C_proxy_cutoffs.tsv", sep="\t", index=False, float_format="%.4g", na_rep="NA")
with pd.option_context("display.width", 250, "display.max_columns", 25, "display.max_rows", 500):
    print("\nStricter pre cutoffs (post >= 55):")
    print(cut_t.to_string(index=False, float_format=lambda x: f"{x:.3g}"))


def n_of(section, grp, cls):
    return int(size.loc[(size["section"] == section) & (size["group"] == grp) & (size["class"] == cls), "n_women"].iloc[0])


# ---------------------------------------------------------------- power
def se_delta(f, n_pre, n_post):
    v = 2 * f * (1 - f)
    return np.sqrt(1 / (v * n_pre) + 1 / (v * n_post))


def power_at(delta, se, alpha):
    z = stats.norm.isf(alpha / 2)
    return stats.norm.cdf(delta / se - z) + stats.norm.cdf(-delta / se - z)


prow = []
for tier, sec in (("Tier 1", "tier 1"), ("Tier 2", "tier 2")):
    for pop in ("EUR", "total"):
        n_pre, n_post = n_of(sec, pop, "pre"), n_of(sec, pop, "post")
        for a_lab, alpha in ALPHAS.items():
            k = stats.norm.isf(alpha / 2) + stats.norm.ppf(POWER)
            for f, label in [(m, f"MAF {m:.2f}") for m in MAFS] + [(PNPLA3[pop][0], "PNPLA3 rs738409")]:
                se = se_delta(f, n_pre, n_post) if min(n_pre, n_post) > 0 else np.nan
                r = {"tier": tier, "population": "EUR" if pop == "EUR" else "EUR + AFR", "alpha": a_lab, "snp": label,
                     "maf": round(f, 4), "n_pre": n_pre, "n_post": n_post, "se_delta": se, "mde_delta_sd": k * se}
                if label.startswith("PNPLA3"):
                    b = PNPLA3[pop][1]
                    r.update(female_beta=b, mde_over_beta=k * se / b, power_delta_eq_beta=power_at(b, se, alpha),
                             power_delta_eq_half_beta=power_at(b / 2, se, alpha))
                prow.append(r)
power = pd.DataFrame(prow)
power.to_csv(outdir / "2C_power.tsv", sep="\t", index=False, float_format="%.4g", na_rep="NA")
with pd.option_context("display.width", 250, "display.max_columns", 20):
    print("\n" + power.to_string(index=False, float_format=lambda x: f"{x:.3g}"))

# ---------------------------------------------------------------- slide summary
def mde(tier, pop, alpha, snp):
    r = power[(power["tier"] == tier) & (power["population"] == pop) & (power["alpha"] == alpha) & (power["snp"] == snp)]
    return r.iloc[0]


t1 = {k: n_of("tier 1", "total", k) for k in ("pre", "post", "mixed")}
t1e = {k: n_of("tier 1", "EUR", k) for k in ("pre", "post", "mixed")}
t2 = {k: n_of("tier 2", "total", k) for k in ("pre", "excluded", "post")}
t2e = {k: n_of("tier 2", "EUR", k) for k in ("pre", "excluded", "post")}
nm = n_of("tier 1", "total", "with menopause age")
nw = n_of("cohort", "total", "women in SL INT GWAS")
bd = size[(size["section"] == "birth-date check") & (size["group"] == "total")].iloc[0]
lines = [
    f"Cohort: {nw:,} women in the SL INT GWAS (EUR {n_of('cohort', 'EUR', 'women in SL INT GWAS'):,}, "
    f"AFR {n_of('cohort', 'AFR', 'women in SL INT GWAS'):,}). Age at CT = (study date - birth date) / 365.25; "
    f"it agrees with the release's sample_age within 1 year for {bd['pct']}% of them.",
    "",
    f"Tier 1 (reported menopause age): {nm:,} women ({100 * nm / nw:.0f}%) have a menopause age. Using the CT studies "
    f"behind each woman's GWAS value, {t1['pre']:,} were premenopausal and {t1['post']:,} postmenopausal at every study "
    f"(EUR {t1e['pre']:,} / {t1e['post']:,}); {t1['mixed']:,} have studies on both sides and are not assigned. "
    f"Earlier counts were {OLD['pre']:,} pre / {OLD['post']:,} post (N = {OLD['N']:,}); they used Release 2024-3.0, "
    "the old study grouping, no final QC, both phases and genotyped women outside the final GWAS cohort, and assigned "
    "every woman, so they are not directly comparable.",
    "",
    f"Tier 2 (age proxy, median age at those studies): {t2['pre']:,} women under 45 and {t2['post']:,} aged 55 or older "
    f"(EUR {t2e['pre']:,} / {t2e['post']:,}); {t2['excluded']:,} aged 45-54 are excluded. Tier 2 is larger but misclassifies "
    "some women, which biases interaction effects toward zero.",
    "",
]
for tier in ("Tier 1", "Tier 2"):
    a, b = mde(tier, "EUR + AFR", "0.05", "MAF 0.20"), mde(tier, "EUR + AFR", f"0.05/{N_LOCI}", "MAF 0.20")
    p = mde(tier, "EUR + AFR", "0.05", "PNPLA3 rs738409")
    lines.append(f"Power, {tier} (EUR + AFR, 80% power, MAF 0.20): the smallest detectable post - pre difference in "
                 f"SNP effect is {a['mde_delta_sd']:.2f} SD at alpha 0.05 and {b['mde_delta_sd']:.2f} SD at 0.05/{N_LOCI}. "
                 f"For PNPLA3 rs738409 (female beta {p['female_beta']:.2f} SD) the difference would need to be "
                 f"{p['mde_over_beta']:.1f} times its whole effect at alpha 0.05.")
lines.append("")
lines.append("Assumptions: INT phenotype with variance 1 in each group, additive SNP, no covariate gain; "
             "the EUR + AFR rows pool ancestries with one MAF. " + (bmi_note or ""))
(outdir / "2C_summary.txt").write_text("\n".join(lines) + "\n")
print("\n" + "\n".join(lines))
print(f"\nSaved {outdir / '2C_sample_sizes.tsv'}\nSaved {outdir / '2C_power.tsv'}\nSaved {outdir / '2C_summary.txt'}"
      f"\nSaved {outdir / '2C_phase_by_tier.tsv'}\nSaved {outdir / '2C_proxy_validation.tsv'}"
      f"\nSaved {outdir / '2C_proxy_cutoffs.tsv'}")