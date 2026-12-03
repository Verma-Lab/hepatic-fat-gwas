#!/usr/bin/env python3
"""
Does a SNP's effect differ between native and portal venous (PV) women? For a few leads, extracts women's dosages
from the GWAS PGEN chunks (plink2), fits SL INT ~ dosage + Sample_age + PC1-5 + batch within ancestry x phase
(OLS; same covariates as the female GWAS), and tests beta_native - beta_PV per SNP and pooled across SNPs.
Effects are per fat-raising allele. Writes summary tables only to --outdir.

Run with (on the cluster):
    python3 phase_beta_check.py [--plink2 plink2]
"""
import argparse
import shlex
import subprocess
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

PCS = [f"PC{i}" for i in range(1, 6)]
# gene, rsID, chr, GRCh38 pos, fat-raising allele, other allele, female GWAS beta EUR / AFR (combined-meta lead table)
SNPS = [
    ("PNPLA3", "rs738409", "22", 43928847, "G", "C", 0.1443, 0.2182),
    ("TM6SF2", "rs58542926", "19", 19268740, "T", "C", 0.1948, 0.1156),
    ("RP11-115J16.1", "rs7008413", "8", 9370893, "A", "C", 0.1278, 0.0400),
    ("CALML5", "rs10904519", "10", 5506501, "C", "G", 0.0414, 0.1117),
    ("PEPD", "rs8104606", "19", 33397554, "G", "A", 0.0339, 0.0955),
    ("SCARNA16", "rs72804796", "2", 53408673, "G", "T", 0.1634, 0.1314),
    ("MYO16", "rs7986780", "13", 108928385, "A", "C", 0.0325, 0.1056),
]

parser = argparse.ArgumentParser()
parser.add_argument("--plink2", default="plink2", help='plink2 command, e.g. "apptainer exec saige.sif plink2"')
parser.add_argument("--base", default="/project/verma_shared/projects/Liver_IDPs")
parser.add_argument("--outdir", help="default <base>/phenotyping/menopause_2C_numbers/phase_beta_check")
args = parser.parse_args()
BASE = Path(args.base)
PHENO = {a: BASE / "covariates" / f"hepatic_fat_pheno_SL_transformed_{a}_F.csv" for a in ("EUR", "AFR")}
MANIFEST = BASE / "analyses/hepatic_fat_gwas_oct2026/pgen_chunks_autosomes.tsv"
outdir = Path(args.outdir or BASE / "phenotyping" / "menopause_2C_numbers" / "phase_beta_check")
outdir.mkdir(parents=True, exist_ok=True)


def p2(z):
    return 2 * stats.norm.sf(np.abs(z))


# ---- phenotype + covariates (women), ancestry from the file
ph = []
for anc, path in PHENO.items():
    d = pd.read_csv(path, dtype={"person_id": str})
    d["ancestry"] = anc
    ph.append(d)
    print(f"{path.name}: {len(d):,} women; native {(d['phase_pv'] == 0).sum():,}, PV {(d['phase_pv'] == 1).sum():,}")
ph = pd.concat(ph, ignore_index=True).set_index("person_id")

# ---- dosages from the PGEN chunk that holds each SNP
man = pd.read_csv(MANIFEST, sep="\t", header=None, names=["chr", "stem"], dtype=str)
man["chr"] = man["chr"].str.replace("chr", "", regex=False)
tmp = Path(tempfile.mkdtemp())   # IDs and per-person dosages stay out of the output folder
keep = tmp / "keep.txt"
keep.write_text("\n".join(ph.index) + "\n")
dos = {}
for gene, rs, c, pos, fat, oth, *_ in SNPS:
    found, last_err = False, "no chunks for this chromosome in the manifest"
    for stem in man.loc[man["chr"] == c, "stem"]:
        out = tmp / rs
        r = subprocess.run(shlex.split(args.plink2) + ["--pfile", stem, "--chr", c, "--from-bp", str(pos), "--to-bp", str(pos),
                            "--keep", str(keep), "--export", "A", "--make-just-pvar", "--out", str(out)],
                           capture_output=True, text=True)
        if r.returncode != 0:
            last_err = (r.stderr or r.stdout).strip().splitlines()[-1:] or ["(no message)"]
            continue
        lines = [ln for ln in Path(f"{out}.pvar").read_text().splitlines() if not ln.startswith("##")]   # skip VCF-style meta lines
        pvar = pd.DataFrame([ln.split("\t") for ln in lines[1:]], columns=[x.lstrip("#") for x in lines[0].split("\t")])
        raw = pd.read_csv(f"{out}.raw", sep="\t", dtype={"IID": str}).set_index("IID")
        for _, v in pvar.iterrows():
            if {v["REF"], v["ALT"]} != {fat, oth}:
                continue
            col = next(x for x in raw.columns if x.startswith(v["ID"] + "_"))
            counted = col[len(v["ID"]) + 1:]
            dos[rs] = raw[col] if counted == fat else 2 - raw[col]
            print(f"{gene} {rs}: {Path(stem).name}, ID {v['ID']}, counted {counted} -> per {fat} allele; "
                  f"{raw[col].notna().sum():,} women")
            found = True
        if found:
            break
    if not found:
        print(f"{gene} {rs}: NOT FOUND (chr{c}:{pos} {fat}/{oth}); last plink2 message: {last_err}")
if not dos:
    raise SystemExit("No SNP extracted; check plink2 (--plink2) and the chunk manifest")


# ---- OLS within ancestry x phase
def ols(y, g, cov):
    X = pd.concat([pd.Series(1.0, index=y.index, name="const"), g.rename("g"), cov], axis=1).astype(float)
    X = X[[k for k in X.columns if k == "const" or X[k].std() > 0]]   # drop constant covariates (e.g. one batch)
    b, *_ = np.linalg.lstsq(X.values, y.values, rcond=None)
    resid = y.values - X.values @ b
    s2 = resid @ resid / (len(y) - X.shape[1])
    cov_b = s2 * np.linalg.inv(X.values.T @ X.values)
    i = list(X.columns).index("g")
    return b[i], np.sqrt(cov_b[i, i])


rows = []
for gene, rs, c, pos, fat, oth, gw_eur, gw_afr in SNPS:
    if rs not in dos:
        continue
    d = ph.join(dos[rs].rename("g"), how="inner").dropna(subset=["g", "hepatic_fat", "Sample_age", "batch"] + PCS)
    for anc in ("EUR", "AFR"):
        for phase, sel in (("all", None), ("native", 0), ("PV", 1)):
            s = d[d["ancestry"] == anc] if sel is None else d[(d["ancestry"] == anc) & (d["phase_pv"] == sel)]
            cov = pd.concat([s[["Sample_age"] + PCS], pd.get_dummies(s["batch"].astype(str), prefix="batch", drop_first=True)]
                            + ([s[["phase_pv"]]] if sel is None else []), axis=1)
            b, se = ols(s["hepatic_fat"], s["g"], cov)
            rows.append({"gene": gene, "rsID": rs, "fat_allele": fat, "ancestry": anc, "phase": phase, "n": len(s),
                         "fat_allele_freq": s["g"].mean() / 2, "beta": b, "se": se, "p": p2(b / se),
                         "female_gwas_beta": gw_eur if anc == "EUR" else gw_afr})
res = pd.DataFrame(rows)

# ---- native - PV difference per SNP x ancestry, IVW across ancestries, and pooled across SNPs
diff = []
for (gene, rs, anc), g in res[res["phase"] != "all"].groupby(["gene", "rsID", "ancestry"], sort=False):
    n_, p_ = g.set_index("phase").loc["native"], g.set_index("phase").loc["PV"]
    dlt, sd = n_["beta"] - p_["beta"], np.hypot(n_["se"], p_["se"])
    diff.append({"gene": gene, "rsID": rs, "ancestry": anc, "beta_native": n_["beta"], "beta_PV": p_["beta"],
                 "diff_native_minus_PV": dlt, "se_diff": sd, "z": dlt / sd, "p": p2(dlt / sd)})
diff = pd.DataFrame(diff)


def ivw(sub, label_gene, label_rs, label_anc):
    w = 1 / sub["se_diff"] ** 2
    m, s = (w * sub["diff_native_minus_PV"]).sum() / w.sum(), np.sqrt(1 / w.sum())
    return {"gene": label_gene, "rsID": label_rs, "ancestry": label_anc, "diff_native_minus_PV": m, "se_diff": s,
            "z": m / s, "p": p2(m / s)}


extra = [ivw(g, gene, rs, "EUR + AFR (IVW)") for (gene, rs), g in diff.groupby(["gene", "rsID"], sort=False)]
extra.append(ivw(diff, "ALL SNPs", "pooled", "EUR + AFR (IVW)"))
diff = pd.concat([diff, pd.DataFrame(extra)], ignore_index=True)

res.to_csv(outdir / "phase_beta_by_snp.tsv", sep="\t", index=False, float_format="%.4g")
diff.to_csv(outdir / "phase_beta_difference.tsv", sep="\t", index=False, float_format="%.4g", na_rep="NA")
with pd.option_context("display.width", 250, "display.max_columns", 20):
    print("\nBeta by ancestry x phase ('all' should be close to the female GWAS beta):")
    print(res.to_string(index=False, float_format=lambda x: f"{x:.3g}"))
    print("\nNative - PV difference (positive = smaller effect in PV):")
    print(diff.to_string(index=False, float_format=lambda x: f"{x:.3g}"))
for f in tmp.iterdir():
    f.unlink()
tmp.rmdir()
print(f"\nSaved {outdir / 'phase_beta_by_snp.tsv'}\nSaved {outdir / 'phase_beta_difference.tsv'}")
