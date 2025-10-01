#!/usr/bin/env bash
#SBATCH --job-name=gef_analysis
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --partition=short
#SBATCH --output=gef_analysis_%j.out
#SBATCH --error=gef_analysis_%j.err

set -euo pipefail

# --- Argument validation ---
if [[ $# -lt 1 ]]; then
    echo "Usage: sbatch $0 <path_to_output_aligned.pdb> [system_type]"
    echo ""
    echo "Arguments:"
    echo "  path_to_output_aligned.pdb: Path to the aligned PDB file (required)"
    echo "  system_type: trimer, dimer, monomer, or auto (optional, default: auto)"
    echo ""
    echo "Example:"
    echo "  sbatch $0 /scratch/user/outputs/test-user/spikeD/output_aligned.pdb trimer"
    exit 1
fi

INPUT_PDB="$1"
SYSTEM_TYPE="${2:-auto}"

# --- Validate input file ---
if [[ ! -f "$INPUT_PDB" ]]; then
    echo "ERROR: Input PDB file not found: $INPUT_PDB"
    exit 1
fi

# --- Get script directory (robust for SLURM) ---
# First try to use the directory where this script is located
if [[ -n "${BASH_SOURCE[0]:-}" ]]; then
    SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
else
    # Fallback for SLURM execution - use absolute path
    SCRIPT_DIR="/scratch/rajagopalmohanraj.n/allosmod_inputs/GEF"
fi

# Ensure we found the right directory by checking for main_script.py
if [[ ! -f "$SCRIPT_DIR/main_script.py" ]]; then
    # If not found, use hardcoded absolute path as final fallback
    SCRIPT_DIR="/scratch/rajagopalmohanraj.n/allosmod_inputs/GEF"
fi

GEF_SCRIPT="$SCRIPT_DIR/main_script.py"
GEF_TCL="$SCRIPT_DIR/GEF_probe.tcl"

# Validate GEF scripts exist
if [[ ! -f "$GEF_SCRIPT" ]]; then
    echo "ERROR: main_script.py not found at: $GEF_SCRIPT"
    echo "SCRIPT_DIR resolved to: $SCRIPT_DIR"
    echo "Current directory: $(pwd)"
    echo "BASH_SOURCE: ${BASH_SOURCE[0]:-not set}"
    exit 1
fi

if [[ ! -f "$GEF_TCL" ]]; then
    echo "ERROR: GEF_probe.tcl not found at: $GEF_TCL"
    exit 1
fi

# --- Setup environment ---
echo "=== GEF Analysis Job Information ==="
echo "Job ID: ${SLURM_JOB_ID:-N/A}"
echo "Node: ${SLURMD_NODENAME:-localhost}"
echo "Start time: $(date)"
echo "Input PDB: $INPUT_PDB"
echo "System type: $SYSTEM_TYPE"
echo "Script directory: $SCRIPT_DIR"
echo "Working directory: $(pwd)"
echo ""

# Load required modules
echo "=== Loading modules ==="
module purge || true
module use /projects/SimBioSys/share/software/modulefiles
module load VMD/1.9.4a55
module load miniconda3/24.11.1

# Avoid reading site/user startup files in VMD
export VMDNOSTARTUP=1

# Activate conda environment
CONDA_ENV="${GEF_CONDA_ENV:-/projects/SimBioSys/share/software/allosmod-env}"
echo "Using conda environment: $CONDA_ENV"

# Initialize conda for bash
if command -v conda >/dev/null 2>&1; then
    CONDA_BASE="$(conda info --base 2>/dev/null || echo "/shared/centos7/anaconda3/3.7")"
    if [[ -f "$CONDA_BASE/etc/profile.d/conda.sh" ]]; then
        source "$CONDA_BASE/etc/profile.d/conda.sh"
        echo "Conda initialized from: $CONDA_BASE"
    fi
    
    # Try to activate the environment
    if conda activate "$CONDA_ENV" 2>/dev/null; then
        echo "Successfully activated conda environment: $CONDA_ENV"
    else
        echo "Warning: Could not activate conda environment, using PATH"
        export PATH="$CONDA_ENV/bin:$PATH"
    fi
else
    echo "Warning: conda command not found, using PATH"
    export PATH="$CONDA_ENV/bin:$PATH"
fi

# Show which Python is being used
echo "Python executable: $(which python3)"
echo "Python path: $("$CONDA_ENV/bin/python3" -c "import sys; print(sys.executable)")"

# Verify Python and required packages
echo ""
echo "=== Verifying Python environment ==="
"$CONDA_ENV/bin/python3" --version
"$CONDA_ENV/bin/python3" -c "import pandas, numpy, matplotlib; print('Required packages available')" || {
    echo "ERROR: Missing required Python packages (pandas, numpy, matplotlib)"
    exit 1
}

# Try importing mdtraj, but don't fail if missing (script might work without it)
"$CONDA_ENV/bin/python3" -c "import mdtraj; print('mdtraj available')" 2>/dev/null || echo "Warning: mdtraj not available"

# Verify VMD
echo ""
echo "=== Verifying VMD ==="
command -v vmd >/dev/null || { echo "ERROR: VMD not found"; exit 1; }
echo "VMD available at: $(command -v vmd)"

# --- Determine output directory (same as input PDB directory) ---
INPUT_DIR="$(dirname "$INPUT_PDB")"
OUTPUT_DIR="$INPUT_DIR"

echo ""
echo "=== Output directory ==="
echo "Results will be saved to: $OUTPUT_DIR"

# --- Run analysis in output directory ---
cd "$OUTPUT_DIR"

# Create symbolic link to input PDB for easier reference
ln -sf "$INPUT_PDB" traj.pdb

echo ""
echo "=== Starting GEF Analysis Pipeline ==="
echo "Running: $CONDA_ENV/bin/python3 $GEF_SCRIPT --pdb traj.pdb --system-type $SYSTEM_TYPE --debug"
echo ""

# Run the GEF analysis
if "$CONDA_ENV/bin/python3" "$GEF_SCRIPT" --pdb traj.pdb --system-type "$SYSTEM_TYPE" --debug; then
    echo ""
    echo "=== GEF Analysis Completed Successfully ==="
    echo ""
    echo "Output files generated:"
    ls -lh GEF_CHA_*.dat processed_GEF_output.csv ___output.pdb *.png 2>/dev/null || echo "Some output files may be missing"
    
    echo ""
    echo "=== Summary Statistics ==="
    if [[ -f "processed_GEF_output.csv" ]]; then
        echo "Processed GEF data:"
        head -5 processed_GEF_output.csv
        echo "..."
        echo "Total residues analyzed: $(tail -n +2 processed_GEF_output.csv | wc -l)"
    fi
else
    echo ""
    echo "=== GEF Analysis Failed ==="
    exit 1
fi

echo ""
echo "=== Job Complete ==="
echo "End time: $(date)"
echo "Results location: $OUTPUT_DIR (same directory as input PDB)"
echo ""
echo "To view results:"
echo "  cd $OUTPUT_DIR"
echo "  ls -lh GEF_*.dat processed_GEF_output.csv"

# Cleanup symbolic link
rm -f traj.pdb
