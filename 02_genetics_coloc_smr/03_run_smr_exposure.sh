#!/bin/bash
###############################################################################
# Run SMR + HEIDI for ONE exposure across all its coloc-positive loci.
#
# Designed as an LSF job array (one array index = one exposure), but also runs
# standalone. Provide the exposure either via the array index or as $1.
#
#   LSF:        bsub -J "smr[1-<N>]" < 03_run_smr_exposure.sh
#   standalone: EXPOSURE=XL_HDL_CE bash 03_run_smr_exposure.sh
#
# Requires config/config.sh to be sourced (or edit the CONFIG block below).
###############################################################################
#BSUB -o logs/smr_%I.out
#BSUB -e logs/smr_%I.err
#BSUB -n 1
#BSUB -M 16000
#BSUB -R "rusage[mem=16000]"
#BSUB -W 4:00
set -euo pipefail

# ---- CONFIG (sourced or inline) ----------------------------------------------
: "${WORKDIR:?source config/config.sh first}"
${MODULE_LOAD:-true}

TRAIT="${TRAIT_NAME}"
TRAIT_GWAS="${WORKDIR}/formatted_gwas/${TRAIT}_smr.txt"
EXP_LIST="${WORKDIR}/pairs/${TRAIT}_exposures.txt"

# Pick exposure: explicit arg > env var > LSF array index
if [ "${1:-}" ]; then
  EXPOSURE="$1"
elif [ "${EXPOSURE:-}" ]; then
  : # already set
elif [ "${LSB_JOBINDEX:-}" ]; then
  EXPOSURE=$(sed -n "${LSB_JOBINDEX}p" "${EXP_LIST}")
else
  echo "ERROR: no exposure given (arg / EXPOSURE env / LSB_JOBINDEX)"; exit 1
fi

echo "=== SMR: ${EXPOSURE} -> ${TRAIT} ($(date)) ==="

PAIR_FILE="${WORKDIR}/pairs/${TRAIT}/${EXPOSURE}.txt"
EXP_QTL="${EXPOSURE_DIR}/${EXPOSURE}${EXPOSURE_SUFFIX}"
RESULTS="${WORKDIR}/results/smr_${EXPOSURE}_${TRAIT}.txt"

HDR="Exposure\tTrait\tChr\tPos\tColoc_Lead_SNP\tPP.H4\tprobeID\ttopSNP\tA1\tA2\tFreq"
HDR="${HDR}\tb_GWAS\tse_GWAS\tp_GWAS\tb_eQTL\tse_eQTL\tp_eQTL\tb_SMR\tse_SMR\tp_SMR\tp_HEIDI\tnsnp_HEIDI\tStatus"
echo -e "${HDR}" > "${RESULTS}"

fail_row() { # $1=cols... $2=status
  echo -e "$1\t${TRAIT}\t$2\t$3\t$4\t$5\t-\t-\t-\t-\t-\t-\t-\t-\t-\t-\t-\t-\t-\t-\t-\t-\t$6" >> "${RESULTS}"
}

if [ ! -f "${EXP_QTL}" ]; then
  echo "  exposure QTL file missing: ${EXP_QTL}"
  while IFS=$'\t' read -r e chr pos rsid pph4; do
    fail_row "${e}" "${chr}" "${pos}" "${rsid}" "${pph4}" "SKIP_NO_EXPOSURE"
  done < "${PAIR_FILE}"
  exit 0
fi

while IFS=$'\t' read -r e chr pos rsid pph4; do
  echo "  locus chr${chr}:${pos} (${rsid})"
  DIR="${WORKDIR}/work/${TRAIT}/${EXPOSURE}_chr${chr}_${pos}"
  mkdir -p "${DIR}"; cd "${DIR}"

  START=$((pos - WINDOW)); [ ${START} -lt 0 ] && START=0
  END=$((pos + WINDOW))
  MAP="${WORKDIR}/rsid_maps/chr${chr}_pos_to_rsid.txt"
  [ -f "${MAP}" ] || { fail_row "${e}" "${chr}" "${pos}" "${rsid}" "${pph4}" "SKIP_NO_RSID_MAP"; continue; }

  # Build .esd (cis window, map chr:pos -> rsID, dedupe)
  # Exposure QTL columns: 3=EA 4=OA 5=beta 6=se 7=EAF 8=p 9=chr 10=pos
  echo -e "Chr\tSNP\tBp\tA1\tA2\tFreq\tBeta\tse\tp" > "${e}.esd"
  awk -F'\t' -v chr="${chr}" -v s="${START}" -v en="${END}" '
    NR==FNR{ map[$1]=$2; next }
    FNR>1 && $9==chr && $10>=s && $10<=en {
      k=$9":"$10
      if(k in map){ r=map[k]; if(r in seen) next; seen[r]=1
        print $9"\t"r"\t"$10"\t"toupper($3)"\t"toupper($4)"\t"$7"\t"$5"\t"$6"\t"$8 }
    }' "${MAP}" "${EXP_QTL}" >> "${e}.esd"

  NSNP=$(($(wc -l < "${e}.esd") - 1))
  [ ${NSNP} -lt 10 ] && { fail_row "${e}" "${chr}" "${pos}" "${rsid}" "${pph4}" "FAIL_FEW_SNP"; continue; }

  LEAD_POS=$(tail -n +2 "${e}.esd" | sort -t$'\t' -k9,9g | head -1 | cut -f3)

  # .flist -> BESD (single-probe: the exposure at its lead position)
  echo -e "Chr\tProbeID\tGeneticDistance\tProbeBp\tGene\tOrientation\tPathOfEsd" > "${e}.flist"
  echo -e "${chr}\t${e}\t0\t${LEAD_POS}\t${e}\t+\t$(pwd)/${e}.esd" >> "${e}.flist"
  "${SMR_BIN}" --eqtl-flist "${e}.flist" --make-besd --out "${e}_besd" >/dev/null 2>&1 \
    || { fail_row "${e}" "${chr}" "${pos}" "${rsid}" "${pph4}" "FAIL_BESD"; continue; }

  # SMR + HEIDI  (parameters identical to the original analysis)
  "${SMR_BIN}" \
      --bfile "${REF_BFILE}" \
      --gwas-summary "${TRAIT_GWAS}" \
      --beqtl-summary "${e}_besd" \
      --out "smr_${e}_${TRAIT}" \
      --thread-num 1 \
      --peqtl-smr "${PEQTL_SMR}" \
      --maf "${SMR_MAF}" \
      --diff-freq "${DIFF_FREQ}" \
      --smr-wind "${SMR_WIND}" >/dev/null 2>&1 \
    || { fail_row "${e}" "${chr}" "${pos}" "${rsid}" "${pph4}" "FAIL_SMR"; continue; }

  if [ -f "smr_${e}_${TRAIT}.smr" ]; then
    ROW=$(tail -n +2 "smr_${e}_${TRAIT}.smr" | head -1)
    if [ -n "${ROW}" ]; then
      echo -e "${e}\t${TRAIT}\t${chr}\t${pos}\t${rsid}\t${pph4}\t${ROW}\tSUCCESS" >> "${RESULTS}"
    else
      fail_row "${e}" "${chr}" "${pos}" "${rsid}" "${pph4}" "NO_RESULT"
    fi
  else
    fail_row "${e}" "${chr}" "${pos}" "${rsid}" "${pph4}" "NO_OUTPUT"
  fi
done < "${PAIR_FILE}"

echo "=== done: ${RESULTS} ($(date)) ==="
