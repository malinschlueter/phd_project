# ==============================================================================
# Variables & Directory Setup
# ==============================================================================

# >>>  Adjust ALL of the following paths to your environment <<<
# ==============================================================================
# Path to CONDA Install
CONDA_PATH="/home/nwz.wwu.de/mschlue2/miniforge3/bin/activate"

# Output directory (must be full path)
OUTPUT_DIR="/home/nwz.wwu.de/mschlue2/phd_project/src/mds1/reprediction/output"

# Input directory containing PDB files
# INPUT_PDBS="./example_input/input_pdbs"

# Path to input csv file
INPUT_CSV="input/bbf14.csv"

# Path to this repository 
SCRIPT_DIR="src/mds1/external/de_novo_binder_scoring"
# ==============================================================================

# Log directory setup
LOG_DIR="${OUTPUT_DIR}/log"
mkdir -p "${LOG_DIR}"
OVERALL_START_TIME=$(date +%s)

# Count number of input PDB files 
count=$(ls -1 "${INPUT_PDBS}"/*.pdb | wc -l)
echo "Running ${count} structures..." > "${LOG_DIR}/log.txt"

# ==============================================================================
# 1. Pre-process input CSV and PDB Files
# ==============================================================================
# Activate the Python environment and run the meta_analysis script to convert PDB files to a CSV.
cd $SCRIPT_DIR

source "$CONDA_PATH"
conda activate binder_scoring_env

#python ./scripts/process_inputs.py \
#  --mode seq_only_csv \
#  --input_csv "${INPUT_CSV}" \
#  --output_dir "${OUTPUT_DIR}"

#mkdir -p "${OUTPUT_DIR}/unique_msa/msa"


#export PATH="/home/nwz.wwu.de/mschlue2/phd_project/src/mds1/external/localcolabfold/.pixi/envs/default/bin:${PATH}"

#colabfold_batch \
#  "${OUTPUT_DIR}/unique_msa" \
#  "${OUTPUT_DIR}/unique_msa/msa" \
#  --msa-only


python ./scripts/generate_model_inputs.py \
  --run-csv "${OUTPUT_DIR}/run.csv" \
  --out-dir "${OUTPUT_DIR}"