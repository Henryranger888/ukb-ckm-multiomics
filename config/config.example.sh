# Copy to config/config.sh, set local paths and source before running SMR.
# Use a separate working directory for each omics layer.
export OMIC_TYPE="${OMIC_TYPE:-proteomics}"
export TRAIT_NAME="${TRAIT_NAME:-BMI}"
export WORKDIR="/path/to/data/smr/${OMIC_TYPE}"
export EXPOSURE_DIR="/path/to/data/qtl/${OMIC_TYPE}"
export REF_BFILE="/path/to/data/1000G_EUR/eur"
export SMR_BIN="smr"
export MODULE_LOAD="true"

# Extraction around the colocalization lead (bp) and SMR probe window (kb)
export WINDOW=500000
export SMR_WIND=500
export SMR_MAF=0.01
export DIFF_FREQ=0.2

case "$OMIC_TYPE" in
  proteomics)
    export EXPOSURE_SUFFIX="_cis_trunk.txt.gz"
    export PEQTL_SMR=5e-8
    ;;
  metabolomics)
    export EXPOSURE_SUFFIX="_hg19.tsv"
    export PEQTL_SMR=1e-5
    ;;
  *)
    echo "Set OMIC_TYPE to proteomics or metabolomics" >&2
    return 1
    ;;
esac
