#!/usr/bin/env bash
# GWAMA meta-analysis of SL INT (is_noadjCov=FALSE, R² >= 0.7) EUR + AFR. The GWAMA call matches the
# Aug 2026 sex-stratified run (feb2026_sex_stratified/Meta): v2.2.2, -qt, --indel_alleles, --name_*
# column mapping, on the SAIGE sumstats directly. Runs random effects (-r, as in Aug) and fixed effects.
# FUMA input is written in the GRCh38 layout (as prepare_fuma_input.py); Aug's hg19 liftover and
# MAF-filter steps are not needed. Prints λ and PNPLA3/TM6SF2 per model.
#
# Submit (from analyses/hepatic_fat_gwas_oct2026/, where this script lives on the cluster):
#   bsub -q epistasis_normal -M 16000 -o gwama_sl_int.%J.out -e gwama_sl_int.%J.err \
#        bash run_gwama_sl_int_oct2026.sh
set -euo pipefail

GWAMA="${GWAMA:-/project/verma_shared/projects/Liver_IDPs/tools/gwama/GWAMA}"   # v2.2.2, used for the Aug run
[[ -x "${GWAMA}" ]] || { echo "[ERROR] GWAMA binary not found; set GWAMA=/path/to/GWAMA"; exit 1; }

RUN_DIR="/project/verma_shared/projects/Liver_IDPs/analyses/hepatic_fat_gwas_oct2026/SL_transformed"
META_DIR="${RUN_DIR}/Meta"
PREFIX="PMBB_META_EUR_AFR_hepatic_fat"
mkdir -p "${META_DIR}" && cd "${META_DIR}"

# 1. Input list: R²-filtered SAIGE sumstats (original columns + imputation_r2, which GWAMA ignores)
for anc in EUR AFR; do
  f="${RUN_DIR}/PMBB_${anc}/Sumstats/PMBB_${anc}.hepatic_fat.gwas.saige.r2_0.7.gz"
  [[ -s "$f" ]] || { echo "[ERROR] missing $f"; exit 1; }
  echo "$f"
done > meta_SL_INT.in

# 2. GWAMA, quantitative trait, no GC, column mapping as in Aug (+ N, which Aug left out: n_samples was -9)
GWAMA_OPTS=(-i meta_SL_INT.in -qt --indel_alleles
  --name_marker variant_id --name_ea effect_allele --name_nea other_allele
  --name_eaf effect_allele_frequency --name_beta beta --name_se standard_error --name_n N)
for model in RE FE; do
  pre="${PREFIX}_${model}"
  if [[ "$model" == RE ]]; then "${GWAMA}" "${GWAMA_OPTS[@]}" -r -o "${pre}"; else "${GWAMA}" "${GWAMA_OPTS[@]}" -o "${pre}"; fi
  gzip -f "${pre}.out" "${pre}.err.out"
  echo "== ${model} header: $(zcat "${pre}.out.gz" | head -1)"

  # 3. FUMA input (GRCh38 layout b); columns found by name; GWAMA reference_allele = effect allele
  zcat "${pre}.out.gz" | awk -F'\t' 'BEGIN{OFS="\t"; print "chromosome","base_pair_location","effect_allele","other_allele","beta","p_value"}
    NR==1 { for(i=1;i<=NF;i++) c[$i]=i; next }
    { p=$c["p-value"]; if (p=="" || p ~ /nan/) next; split($1,v,"_"); ch=v[1]; sub(/^chr/,"",ch)
      print ch, v[2], $c["reference_allele"], $c["other_allele"], $c["beta"], p }' \
    | gzip > "${pre}_fuma_GRCh38.txt.gz"
done

# 4. Quick checks per model: counts, λ (all / both studies), PNPLA3 rs738409, TM6SF2 rs58542926
for model in RE FE; do
echo "===== ${model}"
python3 - "${PREFIX}_${model}.out.gz" <<'EOF'
import sys, gzip
import numpy as np
from scipy.stats import chi2
z, zboth, gws, n2 = [], [], 0, 0
keep = {"chr22_43928847_C_G": "PNPLA3 rs738409", "chr19_19268740_C_T": "TM6SF2 rs58542926"}
with gzip.open(sys.argv[1], "rt") as f:
    h = f.readline().rstrip("\n").split("\t"); ix = {k: i for i, k in enumerate(h)}
    for line in f:
        x = line.rstrip("\n").split("\t")
        try: zz = float(x[ix["z"]]); p = float(x[ix["p-value"]])
        except ValueError: continue
        z.append(zz); gws += p < 5e-8
        if x[ix["n_studies"]] == "2": zboth.append(zz); n2 += 1
        if x[0] in keep:
            print(keep[x[0]], {k: x[ix[k]] for k in ["reference_allele","other_allele","eaf","beta","se","p-value","q_p-value","i2","effects"]})
lam = lambda a: np.median(np.square(a)) / chi2.ppf(0.5, 1)
print(f"variants {len(z):,}; in both EUR+AFR {n2:,}; p<5e-8: {gws}")
print(f"lambda all {lam(np.array(z)):.3f}; lambda both studies {lam(np.array(zboth)):.3f}")
EOF
done
echo "Done: ${META_DIR}"