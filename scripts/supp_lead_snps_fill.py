#!/usr/bin/env python3
"""
Step 2 of the lead-SNP supplementary table (run on the cluster). Reads supp_lead_snps_annot.tsv (step 1) and adds
beta, SE, p, PMBB effect-allele frequency, MAF and N for each lead SNP from the R² >= 0.7 SAIGE summary statistics
(or the GWAMA fixed-effects output for the meta-analysis). Writes supp_lead_snps.tsv (summary statistics only).

Run with:
    python3 supp_lead_snps_fill.py --annot supp_lead_snps_annot.tsv --out supp_lead_snps.tsv
"""
import argparse
import subprocess
from pathlib import Path

import pandas as pd

RUNS = Path("/project/verma_shared/projects/Liver_IDPs/analyses/hepatic_fat_gwas_oct2026")
META = "SL_transformed/Meta/PMBB_META_EUR_AFR_hepatic_fat_FE.out.gz"

parser = argparse.ArgumentParser()
parser.add_argument("--annot", required=True)
parser.add_argument("--out", required=True)
parser.add_argument("--runs", default=str(RUNS), help="folder holding the run folders")
args = parser.parse_args()
RUNS = Path(args.runs)

a = pd.read_csv(args.annot, sep="\t", dtype={"dist_to_gene": str})


def grep_rows(path, keys, key_cols):
    """Rows of a gzipped TSV whose joined key columns (1-based) are in keys, via zcat + awk."""
    want = " ".join(keys)
    key = ' "_" '.join(f"${c}" for c in key_cols)
    awk = f'BEGIN{{n=split("{want}",k," "); for(i=1;i<=n;i++) w[k[i]]=1}} NR==1 || (({key}) in w)'
    txt = subprocess.run(f"zcat {path} | awk -F'\\t' '{awk}'", shell=True, capture_output=True, text=True, check=True).stdout
    lines = [ln.split("\t") for ln in txt.rstrip("\n").split("\n")]
    return pd.DataFrame(lines[1:], columns=lines[0])


rows = []
for (run, anc), g in a.groupby(["run", "ancestry"], sort=False):
    if anc.startswith("EUR + AFR"):
        path = RUNS / META
        ids = [f"chr{r.chr}_{r.pos_GRCh38}_{r.other_allele}_{r.effect_allele}" for r in g.itertuples()]
        ids += [f"chr{r.chr}_{r.pos_GRCh38}_{r.effect_allele}_{r.other_allele}" for r in g.itertuples()]
        d = grep_rows(path, ids, [1])
        d = d.rename(columns={"reference_allele": "EA", "other_allele": "OA", "eaf": "EAF", "se": "SE",
                              "p-value": "P", "n_samples": "N"})
        d["pos"] = d["rs_number"].str.split("_").str[1]
    else:
        path = RUNS / run / f"PMBB_{anc}" / "Sumstats" / f"PMBB_{anc}.hepatic_fat.gwas.saige.r2_0.7.gz"
        keys = [f"{r.chr}_{r.pos_GRCh38}" for r in g.itertuples()] + [f"chr{r.chr}_{r.pos_GRCh38}" for r in g.itertuples()]
        d = grep_rows(path, keys, [2, 3])
        d = d.rename(columns={"effect_allele": "EA", "other_allele": "OA", "effect_allele_frequency": "EAF",
                              "standard_error": "SE", "p_value": "P", "base_pair_location": "pos"})
    print(f"{run} {anc}: {path}")
    for r in g.itertuples():
        m = d[(d["pos"] == str(r.pos_GRCh38)) & (d["EA"] == r.effect_allele) & (d["OA"] == r.other_allele)]
        if len(m) != 1:
            raise SystemExit(f"  {r.rsID}: {len(m)} rows with {r.effect_allele}/{r.other_allele} at {r.pos_GRCh38}")
        m = m.iloc[0]
        eaf = float(m["EAF"])
        out = r._asdict()
        out.pop("Index")
        out.update({"beta": float(m["beta"]), "se": float(m["SE"]), "p": float(m["P"]), "EAF_PMBB": eaf,
                    "MAF_PMBB": min(eaf, 1 - eaf), "N": int(float(m["N"])),
                    "imputation_r2": float(m["imputation_r2"]) if "imputation_r2" in m else float("nan"),
                    "units": "HU per allele" if "untransformed" in run else "SD per allele"})
        print(f"  {r.rsID}: beta {out['beta']:.4g} SE {out['se']:.3g} p {out['p']:.3g} (FUMA p {r.fuma_p:.3g}) "
              f"EAF {eaf:.3f} N {out['N']}")
        rows.append(out)

res = pd.DataFrame(rows).drop(columns=["fuma_beta"])
res.to_csv(args.out, sep="\t", index=False, float_format="%.6g")
print(f"\nSaved {args.out} ({len(res)} lead SNPs)")

