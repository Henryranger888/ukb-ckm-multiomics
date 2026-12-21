#!/bin/bash
###############################################################################
# Run SMR + HEIDI for ONE exposure across all its coloc-positive loci.
#
# Designed as an LSF job array (one array index = one exposure), but also runs
# standalone. Provide the exposure either via the array index or as $1.
#
#   LSF:        bsub -J "smr[1-<N>]" < 03_run_smr_exposure.sh
#   standalone: bash 03_run_smr_exposure.sh INHBC
#
# Source config/config.sh before running. See config/config.example.sh.
###############################################################################
#BSUB -o logs/smr_%I.out
#BSUB -e logs/smr_%I.err
#BSUB -n 1
#BSUB -M 16000
#BSUB -R "rusage[mem=16000]"
#BSUB -W 4:00
set -euo pipefail

# ---- Configuration ---------------------------------------------------------
: "${WORKDIR:?source config/config.sh first}"
: "${OMIC_TYPE:?set OMIC_TYPE in config/config.sh}"
: "${TRAIT_NAME:?set TRAIT_NAME in config/config.sh}"
${MODULE_LOAD:-true}
command -v "${SMR_BIN}" >/dev/null || { echo "SMR executable not found" >&2; exit 1; }
for suffix in bed bim fam; do
  [ -s "${REF_BFILE}.${suffix}" ] || { echo "Missing reference .${suffix} file" >&2; exit 1; }
done
mkdir -p "${WORKDIR}/results"

TRAIT="${TRAIT_NAME}"
TRAIT_GWAS="${WORKDIR}/formatted_gwas/${TRAIT}_smr.txt"
if [[ "${OMIC_TYPE}" == proteomics && ( "${TRAIT}" == BMI || "${TRAIT}" == CAD ) ]]; then
  TRAIT_GWAS="${WORKDIR}/formatted_gwas/${TRAIT}_smr_filtered.txt"
fi
[ -s "${TRAIT_GWAS}" ] || { echo "Missing trait GWAS: ${TRAIT_GWAS}" >&2; exit 1; }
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
[ -s "${PAIR_FILE}" ] || { echo "Missing or empty pair file" >&2; exit 1; }
echo -e "${HDR}" > "${RESULTS}"

fail_row() {
  printf '%s\t%s\t%s\t%s\t%s\t%s' "$1" "${TRAIT}" "$2" "$3" "$4" "$5" >> "${RESULTS}"
  printf '\t-%.0s' {1..16} >> "${RESULTS}"
  printf '\t%s\n' "$6" >> "${RESULTS}"
}

read_exposure() {
  case "${EXP_QTL}" in
    *.gz) gzip -dc "${EXP_QTL}" ;;
    *) cat "${EXP_QTL}" ;;
  esac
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
  mkdir -p "${DIR}"
  # Isolate reruns so an empty result cannot pick up a previous SMR file.
  RUN_DIR=$(mktemp -d "${DIR}/run.XXXXXX")
  cd "${RUN_DIR}"

  START=$((pos - WINDOW)); [ ${START} -lt 0 ] && START=0
  END=$((pos + WINDOW))
  MAP="${WORKDIR}/rsid_maps/chr${chr}_pos_to_rsid.txt"
  [ -s "${MAP}" ] || { fail_row "${e}" "${chr}" "${pos}" "${rsid}" "${pph4}" "SKIP_NO_RSID_MAP"; continue; }

  # Both exposure formats use GRCh37 coordinates. Keep one record per rsID.
  echo -e "Chr\tSNP\tBp\tA1\tA2\tFreq\tBeta\tse\tp" > "${e}.esd"
  read_exposure | awk -F'\t' -v chr="${chr}" -v s="${START}" -v en="${END}" -v omic="${OMIC_TYPE}" '
    BEGIN { OFS="\t" }
    NR==FNR { map[$1]=$2; next }
    FNR==1 { next }
    omic=="proteomics" && $1==chr && $2>=s && $2<=en {
      r=($4 ~ /^rs[0-9]+$/ ? $4 : map[$1":"$2])
      if (r!="" && !seen[r]++) print $1,r,$2,toupper($6),toupper($5),$7,$11,$12,10^(-$14)
    }
    omic=="metabolomics" && $9==chr && $10>=s && $10<=en {
      r=map[$9":"$10]
      if (r!="" && !seen[r]++) print $9,r,$10,toupper($3),toupper($4),$7,$5,$6,$8
    }' "${MAP}" - >> "${e}.esd"

  NSNP=$(($(wc -l < "${e}.esd") - 1))
  [ ${NSNP} -lt 10 ] && { fail_row "${e}" "${chr}" "${pos}" "${rsid}" "${pph4}" "FAIL_FEW_SNP"; continue; }

  # Protein probes use the locus position. NMR probes use the top mQTL position.
  LEAD_POS="${pos}"
  if [ "${OMIC_TYPE}" = "metabolomics" ]; then
    LEAD_POS=$(awk 'NR==2 || (NR>2 && $9+0<p) {p=$9+0; bp=$3} END {print bp}' "${e}.esd")
  fi

  echo -e "Chr\tProbeID\tGeneticDistance\tProbeBp\tGene\tOrientation\tPathOfEsd" > "${e}.flist"
  echo -e "${chr}\t${e}\t0\t${LEAD_POS}\t${e}\t+\t$(pwd)/${e}.esd" >> "${e}.flist"
  "${SMR_BIN}" --eqtl-flist "${e}.flist" --make-besd --out "${e}_besd" >build.log 2>&1 \
    || { fail_row "${e}" "${chr}" "${pos}" "${rsid}" "${pph4}" "FAIL_BESD"; continue; }

  # SMR + HEIDI
  "${SMR_BIN}" \
      --bfile "${REF_BFILE}" \
      --gwas-summary "${TRAIT_GWAS}" \
      --beqtl-summary "${e}_besd" \
      --out "smr_${e}_${TRAIT}" \
      --thread-num 1 \
      --peqtl-smr "${PEQTL_SMR}" \
      --maf "${SMR_MAF}" \
      --diff-freq "${DIFF_FREQ}" \
      --smr-wind "${SMR_WIND}" >analysis.log 2>&1 \
    || { fail_row "${e}" "${chr}" "${pos}" "${rsid}" "${pph4}" "FAIL_SMR"; continue; }

  if [ -f "smr_${e}_${TRAIT}.smr" ]; then
    # Select columns by name across SMR output formats, including probe metadata.
    ROW=$(awk 'BEGIN {OFS="\t"}
      NR==1 {
        for (i=1;i<=NF;i++) col[tolower($i)]=i
        n=split("probeID topSNP A1 A2 Freq b_GWAS se_GWAS p_GWAS b_eQTL se_eQTL p_eQTL b_SMR se_SMR p_SMR p_HEIDI nsnp_HEIDI", fields, " ")
        for (i=1;i<=n;i++) if (!(tolower(fields[i]) in col)) exit 1
        next
      }
      NR==2 {
        for (i=1;i<=n;i++) printf "%s%s", (i==1 ? "" : OFS), $(col[tolower(fields[i])])
        exit
      }' "smr_${e}_${TRAIT}.smr") || { echo "Unexpected SMR header" >&2; exit 1; }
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
