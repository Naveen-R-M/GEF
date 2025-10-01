# GEF Analysis Pipeline

## Quick Start

### Submit GEF Analysis Job

```bash
# For 3-chain systems (like spikeD)
sbatch run_gef_analysis.sh /path/to/output_aligned.pdb trimer

# For 6-chain systems (like bg505)
sbatch run_gef_analysis.sh /path/to/output_aligned.pdb dimer

# Auto-detect system type
sbatch run_gef_analysis.sh /path/to/output_aligned.pdb auto
```

### Example with Your Data

```bash
# Analyze spikeD ensemble output
cd /scratch/rajagopalmohanraj.n/allosmod_inputs/GEF
sbatch run_gef_analysis.sh \
    /scratch/rajagopalmohanraj.n/outputs/test-user/spikeD/output_aligned.pdb \
    trimer
```

## Output Location

Results are saved in: `<input_pdb_directory>/` (same folder as input PDB)

Example: If input is `/path/to/spikeD/output_aligned.pdb`  
Results go to: `/path/to/spikeD/` (same directory)

## Output Files

| File | Description |
|------|-------------|
| `GEF_CHA_X.dat` | Raw X-direction exposure data |
| `GEF_CHA_Y.dat` | Raw Y-direction exposure data |
| `GEF_CHA_Z.dat` | Raw Z-direction exposure data |
| `processed_GEF_output.csv` | Combined, normalized GEF data |
| `___output.pdb` | PDB with GEF values in B-factor column |
| `*.png` | Visualization plots |

## System Types

- `trimer`: 3 independent protomers (CHA, CHB, CHC)
- `dimer`: 3 dimeric protomers (CHA+CHB, CHC+CHD, CHE+CHF)
- `monomer`: Single large complex (all chains together)
- `auto`: Automatically detect from PDB structure

## Manual Execution (without SLURM)

```bash
cd /scratch/rajagopalmohanraj.n/allosmod_inputs/GEF

# Load modules
module purge
module use /projects/SimBioSys/share/software/modulefiles
module load VMD/1.9.4a55
module load miniconda3/24.11.1
export VMDNOSTARTUP=1

# Run analysis
python3 main_script.py \
    --pdb /path/to/output_aligned.pdb \
    --system-type trimer \
    --debug
```

## Checking Job Status

```bash
# Check job status
squeue -u $USER

# View output log (while running)
tail -f gef_analysis_<JOB_ID>.out

# View error log (if issues)
tail -f gef_analysis_<JOB_ID>.err
```

## Interpreting Results

### GEF Values
- **High (>50)**: Residue highly exposed to glycans
- **Low (<20)**: Residue buried or shielded
- **Medium (20-50)**: Partially exposed

### Visualization
Open the generated PNG plots to see:
- X/Y/Z directional exposure profiles
- Combined GEF score across all residues
- Hotspots and buried regions

### PDB Visualization
Load `___output.pdb` in VMD/PyMOL/ChimeraX:
- Color by B-factor to see GEF values
- High B-factor (bright) = high exposure
- Low B-factor (dim) = buried/shielded

## Troubleshooting

### Error: "PDB file not found"
- Check the path to output_aligned.pdb is correct
- Use absolute paths to avoid confusion

### Error: "Missing required Python packages"
- Ensure conda environment has: pandas, numpy, mdtraj, matplotlib
- Contact admin if packages need installation

### Error: "VMD not found"
- Module may not be loaded correctly
- Try: `module load VMD/1.9.4a55`

## Advanced Usage

### Custom Protomer Grouping

Edit `main_script.py` and modify the manual_grouping parameter in `protomer_residues()`:

```python
# Example: Force specific grouping
protomers, residues = protomer_residues(
    "temp.pdb", 
    manual_grouping=[['CHA'], ['CHB'], ['CHC']],  # 3 trimers
    debug=True
)
```

### Adjust Cylinder Geometry

Edit `GEF_probe.tcl` to change probe geometry:
```tcl
# Current: 3Å radius, 25Å length
# Change radius: (y**2 + z**2 < 9) → 9 = radius²
# Change length: x>0 and x<25 → 25 = length
```

## Integration with Ensemble Pipeline

```bash
# Step 1: Run ensemble modeling
./Ensemble-Modelling/get_pdb.sh /path/to/inputs/ user-id

# Step 2: Run GEF analysis on output
sbatch GEF/run_gef_analysis.sh \
    /path/to/outputs/user-id/model/output_aligned.pdb \
    trimer
```

## Support

For issues or questions:
- Check logs: `gef_analysis_<JOB_ID>.out` and `.err` files
- Review GEF code analysis document for detailed explanations
- Verify input PDB has multiple frames (13 frames for spikeD)

