#!/usr/bin/env bash
# GWAMA meta-analysis of the sex-stratified SL INT GWAS (R² >= 0.7): EUR_F + AFR_F and EUR_M + AFR_M,
# random and fixed effects. Same GWAMA call, FUMA input and checks as run_gwama_sl_int.sh.
#
# Submit (from analyses/hepatic_fat_gwas_sex_stratified_nov2026/):
#   bsub -q epistasis_normal -M 16000 -o gwama_sl_int_by_sex.%J.out -e gwama_sl_int_by_sex.%J.err \
#        bash run_gwama_sl_int_by_sex.sh
set -euo pipefail

GWAMA="${GWAMA:-/project/verma_shared/projects/Liver_IDPs/tools/gwama/GWAMA}"   # v2.2.2
[[ -x "${GWAMA}" ]] || { echo "[ERROR] GWAMA binary not found; set GWAMA=/path/to/GWAMA"; exit 1; }

RUN_DIR="/project/verma_shared/projects/Liver_IDPs/analyses/hepatic_fat_gwas_sex_stratified_nov2026"
META_DIR="${RUN_DIR}/Meta"
mkdir -p "${META_DIR}" && cd "${META_DIR}"

for sex in F M; do
  PREFIX="PMBB_META_EUR_AFR_${sex}_hepatic_fat"
  echo "################ ${sex}"

  # 1. Input list
  for anc in EUR AFR; do
    f="${RUN_DIR}/PMBB_${anc}_${sex}/Sumstats/PMBB_${anc}_${sex}.hepatic_fat.gwas.saige.r2_0.7.gz"
    [[ -s "$f" ]] || { echo "[ERROR] missing $f"; exit 1; }
    echo "$f"
  done > "meta_SL_INT_${sex}.in"

  # 2. GWAMA
  GWAMA_OPTS=(-i "meta_SL_INT_${sex}.in" -qt --indel_alleles
    --name_marker variant_id --name_ea effect_allele --name_nea other_allele
    --name_eaf effect_allele_frequency --name_beta beta --name_se standard_error --name_n N)
  for model in RE FE; do
    pre="${PREFIX}_${model}"
    if [[ "$model" == RE ]]; then "${GWAMA}" "${GWAMA_OPTS[@]}" -r -o "${pre}"; else "${GWAMA}" "${GWAMA_OPTS[@]}" -o "${pre}"; fi
    gzip -f "${pre}.out" "${pre}.err.out"
    echo "== ${model} header: $(zcat "${pre}.out.gz" | head -1)"

    # 3. FUMA input (GRCh38 layout b); GWAMA reference_allele = effect allele
    zcat "${pre}.out.gz" | awk -F'\t' 'BEGIN{OFS="\t"; print "chromosome","base_pair_location","effect_allele","other_allele","beta","p_value"}
      NR==1 { for(i=1;i<=NF;i++) c[$i]=i; next }
      { p=$c["p-value"]; if (p=="" || p ~ /nan/) next; split($1,v,"_"); ch=v[1]; sub(/^chr/,"",ch)
        print ch, v[2], $c["reference_allele"], $c["other_allele"], $c["beta"], p }' \
      | gzip > "${pre}_fuma_GRCh38.txt.gz"
  done

  # 4. Quick checks: counts, λ, PNPLA3 rs738409, TM6SF2 rs58542926
  for model in RE FE; do
  echo "===== ${sex} ${model}"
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
done
echo "Done: ${META_DIR}"
