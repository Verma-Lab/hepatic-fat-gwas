#!/usr/bin/env bash
# LDSC h² of UK Biobank MRI-PDFF (Jamialahmadi et al. 2026, GCST90994130) and genetic correlation with
# the PMBB EUR SL INT GWAS (R² >= 0.7), using the same HapMap3 list, munge settings, relabel step and
# EUR 1000G LD scores as run_ldsc_h2_eur_oct2026.sh. PDFF is BMI-adjusted; the PMBB GWAS is not.
#
# Run with (from this folder on the cluster):
#   bsub -q epistasis_normal -M 16000 -R "rusage[mem=16000]" -J ldsc_rg_pdff \
#        -o ldsc_rg_pdff.%J.out -e ldsc_rg_pdff.%J.err ./run_ldsc_rg_pdff.sh
set -euo pipefail

PDFF_RAW="${PDFF_RAW:-/project/verma_shared/projects/Liver_IDPs/genetic_correlation/GCST90994130.tsv.gz}"
PDFF_N=71488
PMBB_CLEAN="/home/agaro/ldsc_heritability_outputs/oct2026_EUR/clean/SL_transformed_EUR_r2_0.7.clean.sumstats.gz"
WORK_DIR="/home/agaro/ldsc_heritability_outputs/genetic_correlation_pdff"
OUT_TSV="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/rg_pdff_results.tsv"

LDSC_TOOLS="/home/agaro/ldsc39"
LDSC39_PYTHON="/home/agaro/mambaforge/envs/ldsc39/bin/python"
HM3_SNPLIST="/home/agaro/ldsc_reference/w_hm3.snplist"
LD_PANEL="/project/verma_shared/projects/LDSC/AOU_Genetic_Corr_Files/1KG_LD/EUR/ldscore_gz_L2/subset."
RELABEL="/project/verma_shared/projects/Liver_IDPs/scripts/ldsc/relabel_and_clean_oct2026.py"

for f in "${PDFF_RAW}" "${PMBB_CLEAN}" "${HM3_SNPLIST}" "${RELABEL}"; do
  [[ -f "${f}" ]] || { echo "[ERROR] Missing: ${f}"; exit 1; }
done
mkdir -p "${WORK_DIR}"/{pre_munge,munged,clean,output}
echo "md5 of PDFF input (expected b4ad6968baad102e66c5ec18acdc85a9):"; md5sum "${PDFF_RAW}"

# 1. pre-munge: rsID rows only -> SNP A1 A2 BETA P N (per-SNP n column)
pre="${WORK_DIR}/pre_munge/PDFF.pre_munge.tsv.gz"
zcat "${PDFF_RAW}" | awk -F'\t' 'BEGIN{OFS="\t"}
  NR==1 {for (i=1;i<=NF;i++) c[$i]=i; print "SNP","A1","A2","BETA","P","N"; next}
  $c["ID"] ~ /^rs/ {print $c["ID"], $c["effect_allele"], $c["other_allele"], $c["beta"], $c["p_value"], $c["n"]}' \
  | gzip > "${pre}"
echo "pre-munge rows: $(zcat "${pre}" | tail -n +2 | wc -l)"

# 2. munge (same settings as the PMBB h² runs)
"${LDSC39_PYTHON}" "${LDSC_TOOLS}/munge_sumstats.py" \
  --sumstats "${pre}" --out "${WORK_DIR}/munged/PDFF" \
  --merge-alleles "${HM3_SNPLIST}" \
  --snp SNP --a1 A1 --a2 A2 --p P --signed-sumstats BETA,0 --N-col N

# 3. relabel rsIDs to the LD panel's GRCh38 chr:pos:a1:a2 IDs
pdff_clean="${WORK_DIR}/clean/PDFF.clean.sumstats.gz"
python3 "${RELABEL}" "${WORK_DIR}/munged/PDFF.sumstats.gz" "${pdff_clean}" "${LD_PANEL}"
[[ -s "${pdff_clean}" ]] || { echo "[ERROR] relabel step wrote no output"; exit 1; }

# 4. h² of PDFF (sanity check; published ~25%)
"${LDSC39_PYTHON}" "${LDSC_TOOLS}/ldsc.py" --h2 "${pdff_clean}" \
  --ref-ld-chr "${LD_PANEL}" --w-ld-chr "${LD_PANEL}" --not-M-5-50 \
  --out "${WORK_DIR}/output/h2_PDFF"

# 5. rg: PMBB EUR SL INT vs PDFF
"${LDSC39_PYTHON}" "${LDSC_TOOLS}/ldsc.py" --rg "${PMBB_CLEAN},${pdff_clean}" \
  --ref-ld-chr "${LD_PANEL}" --w-ld-chr "${LD_PANEL}" --not-M-5-50 \
  --out "${WORK_DIR}/output/rg_SL_INT_EUR_vs_PDFF"

# 6. results table (from the rg log's summary table and the PDFF h² log)
python3 - "${WORK_DIR}/output/rg_SL_INT_EUR_vs_PDFF.log" "${WORK_DIR}/output/h2_PDFF.log" "${OUT_TSV}" <<'EOF'
import re, sys
from statistics import NormalDist
rg_log, h2_log, out = sys.argv[1:]
txt = open(rg_log).read()
lines = txt.split("Summary of Genetic Correlation Results")[1].strip().splitlines()
hdr, val = lines[0].split(), lines[1].split()
r = dict(zip(hdr, val))
h2s = re.findall(r"Total Observed scale h2: (\S+) \((\S+)\)", txt)   # trait 1, trait 2
num = lambda x: float(x) if x not in ("NA", "nan") else float("nan")
rg, se = num(r["rg"]), num(r["se"])
(h1, h1se), (h2, h2se) = [(float(a), float(b)) for a, b in h2s[:2]]
z1, z2 = h1 / h1se, h2 / h2se
flag = "; ".join(f"{n} h2 z = {z:.2f} < 2: rg unreliable" for n, z in (("PMBB SL INT", z1), ("PDFF", z2)) if z < 2)
pdff_h2 = re.search(r"Total Observed scale h2: (\S+) \((\S+)\)", open(h2_log).read())
cols = ["trait1", "trait2", "rg", "se", "ci95_low", "ci95_high", "p", "h2_trait1", "h2_se_trait1", "h2_z_trait1",
        "h2_trait2", "h2_se_trait2", "h2_z_trait2", "gcov_int", "gcov_int_se", "pdff_h2_single_trait", "flag", "note"]
row = ["PMBB_EUR_SL_INT_r2_0.7", "UKB_MRI_PDFF_GCST90994130", rg, se, rg - 1.96 * se, rg + 1.96 * se, num(r["p"]),
       h1, h1se, z1, h2, h2se, z2, num(r["gcov_int"]), num(r["gcov_int_se"]),
       f"{pdff_h2.group(1)} ({pdff_h2.group(2)})", flag or "none",
       "PDFF GWAS is BMI-adjusted; PMBB GWAS is not"]
with open(out, "w") as f:
    f.write("\t".join(cols) + "\n" + "\t".join(str(x) for x in row) + "\n")
for c, x in zip(cols, row):
    print(f"  {c}: {x}")
print(f"Saved {out}")
EOF
echo "=== done: logs in ${WORK_DIR}/output/ ==="
