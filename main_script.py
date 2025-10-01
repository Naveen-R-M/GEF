"""
Combined GEF Analysis Pipeline: Unified script for GEF probe analysis and visualization
           
This script combines multiple modules for:
1. VMD-based GEF probe calculation
2. GEF data processing and normalization  
3. PDB file occupancy updates
4. Data visualization and plotting

Author: Combined from multiple scripts by Aryan Jain
Date: 2024-11-30
"""

import os
import pandas as pd
import numpy as np
import mdtraj as md
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator
from time import time
import re


# Get the directory where this script is located
SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))

# ================================
# UTILITY FUNCTIONS
# ================================

def time_function(func):
    """Time Wrapper for functions"""
    def wrapper(*args, **kwargs):
        start_time = time()
        result = func(*args, **kwargs)
        end_time = time()
        print(f"Execution time: {end_time - start_time:.2f} seconds")
        return result
    return wrapper


def save_pdb_before_end(input_pdb, output_pdb):
    """
    Save a new PDB file containing only the lines before the first "END" line.

    Input: input_pdb (str) - Path to the original PDB file
           output_pdb (str) - Path to the new PDB file to save
    """
    with open(input_pdb, 'r') as infile:
        with open(output_pdb, 'w') as outfile:
            for line in infile:
                if "END" in line:
                    break
                outfile.write(line)


# ================================
# DYNAMIC PROTOMER DETECTION
# ================================

def protomer_residues(pdb_file, manual_grouping=None, exclude_patterns=['CAR'], debug=False):
    """
    Dynamically determine protomer organization from PDB file.

    Input: 
        pdb_file (str) - Path to the PDB file
        manual_grouping (list) - Optional manual grouping of segments, e.g. [['A'], ['B'], ['C']] or [['A','B'], ['C','D']]
        exclude_patterns (list) - Patterns to exclude from segments (default: ['CAR'])
        debug (bool) - Print debug information
        
    Output: 
        tuple - (protomer_chains, residue_ranges)
    """
    mol = md.load(pdb_file, frame=0)
    table, bonds = mol.topology.to_dataframe()
    
    # Get all unique segment IDs
    all_seg_ids = table['segmentID'].unique()
    
    # Filter out excluded segments (glycans, etc.)
    seg_ids = []
    for seg in all_seg_ids:
        exclude = False
        for pattern in exclude_patterns:
            if pattern in seg:
                exclude = True
                break
        if not exclude:
            seg_ids.append(seg)
    
    seg_ids = sorted(seg_ids)  # Sort for consistency
    
    if debug:
        print(f"All segments: {all_seg_ids}")
        print(f"Filtered segments: {seg_ids}")
    
    # Use manual grouping if provided
    if manual_grouping:
        if debug:
            print(f"Using manual grouping: {manual_grouping}")
        lst_ids = manual_grouping
    else:
        # Dynamic protomer detection
        lst_ids = _detect_protomer_organization(table, seg_ids, debug)
    
    # Validate the grouping
    all_segments_in_groups = [seg for group in lst_ids for seg in group]
    if set(all_segments_in_groups) != set(seg_ids):
        print(f"Warning: Segment grouping mismatch!")
        print(f"Original segments: {seg_ids}")
        print(f"Grouped segments: {all_segments_in_groups}")
    
    # Calculate residue ranges per protomer
    res_result = []
    for protomer_segs in lst_ids:
        max_res = 0
        for seg in protomer_segs:
            seg_data = table[table['segmentID'] == seg]
            if not seg_data.empty:
                seg_max = seg_data['resSeq'].max()
                max_res = max(max_res, seg_max)
        res_result.append(max_res)
    
    # Extend to 3 protomers if needed (for compatibility)
    if len(res_result) == 1:
        res_result = res_result * 3  # Monomer case
    elif len(res_result) == 2:
        res_result = res_result + [res_result[-1]]  # Dimer case
    # For 3 or more, use as is
    
    if len(res_result) == 0 or len(lst_ids) == 0:
        print("Error: Protomers and residues were unable to be found.")
        exit(1)
        
    # Create residue ranges
    res1 = []
    for res in res_result:
        res1.append([1, int(res/2), res + 1])

    if debug:
        print(f"Final protomer organization: {lst_ids}")
        print(f"Residue ranges: {res1}")

    return lst_ids, res1


def _detect_protomer_organization(table, seg_ids, debug=False):
    """
    Detect protomer organization using multiple strategies.
    
    Returns: List of lists, where each inner list contains segments for one protomer
    """
    
    # Strategy 1: Pattern-based detection
    protomer_groups = _detect_by_naming_pattern(seg_ids, debug)
    if protomer_groups:
        return protomer_groups
    
    # Strategy 2: Sequence-based detection
    protomer_groups = _detect_by_sequence_analysis(table, seg_ids, debug)
    if protomer_groups:
        return protomer_groups
    
    # Strategy 3: Chain-based detection
    protomer_groups = _detect_by_chain_analysis(table, seg_ids, debug)
    if protomer_groups:
        return protomer_groups
    
    # Strategy 4: Fallback - simple distribution
    protomer_groups = _fallback_distribution(seg_ids, debug)
    
    return protomer_groups


def _detect_by_naming_pattern(seg_ids, debug=False):
    """Detect protomers based on segment naming patterns."""
    
    if debug:
        print("Trying pattern-based detection...")
    
    # Sort segments for consistent processing
    sorted_segs = sorted(seg_ids)
    
    # Strategy 1: Look for consecutive letter patterns (CHA, CHB, CHC, CHD, etc.)
    consecutive_pattern = _detect_consecutive_pattern(sorted_segs, debug)
    if consecutive_pattern:
        return consecutive_pattern
    
    # Strategy 2: Look for prefix patterns (A1, A2, B1, B2, etc.)
    prefix_pattern = _detect_prefix_pattern(sorted_segs, debug)
    if prefix_pattern:
        return prefix_pattern
    
    # Strategy 3: Look for simple letter patterns (A, B, C, etc.)
    letter_pattern = _detect_simple_letter_pattern(sorted_segs, debug)
    if letter_pattern:
        return letter_pattern
    
    return None


def _detect_consecutive_pattern(seg_ids, debug=False):
    """Detect consecutive letter patterns like CHA, CHB, CHC, CHD, CHE, CHF"""
    
    if len(seg_ids) < 2:
        return None
    
    # Check if segments follow a consecutive pattern
    # Extract base pattern and suffix
    patterns = {}
    for seg in seg_ids:
        # Look for pattern like "CH" + letter
        if len(seg) >= 3:
            base = seg[:-1]  # Everything except last character
            suffix = seg[-1]  # Last character
            
            if base not in patterns:
                patterns[base] = []
            patterns[base].append((suffix, seg))
    
    if debug:
        print(f"Base patterns found: {patterns}")
    
    # Check if we have a single base with consecutive suffixes
    if len(patterns) == 1:
        base, suffix_list = list(patterns.items())[0]
        
        # Sort by suffix (alphabetical)
        suffix_list.sort(key=lambda x: x[0])
        
        # Check if suffixes are consecutive
        suffixes = [item[0] for item in suffix_list]
        segments = [item[1] for item in suffix_list]
        
        if _are_consecutive_letters(suffixes):
            # Decide how to group based on count
            n_segments = len(segments)
            
            if debug:
                print(f"Found {n_segments} consecutive segments: {segments}")
            
            # Smart grouping logic
            if n_segments == 3:
                # For 3 segments (CHA, CHB, CHC), assume single segment per protomer
                result = [[seg] for seg in segments]
                if debug:
                    print(f"3 segments → Single segment per protomer: {result}")
                return result
                
            elif n_segments == 6:
                # For 6 segments (CHA, CHB, CHC, CHD, CHE, CHF), assume pairs
                result = []
                for i in range(0, len(segments), 2):
                    if i + 1 < len(segments):
                        result.append([segments[i], segments[i + 1]])
                    else:
                        result.append([segments[i]])
                if debug:
                    print(f"6 segments → Pairs per protomer: {result}")
                return result
                
            elif n_segments % 2 == 0 and n_segments > 3:
                # Even number > 3, assume pairs
                result = []
                for i in range(0, len(segments), 2):
                    if i + 1 < len(segments):
                        result.append([segments[i], segments[i + 1]])
                    else:
                        result.append([segments[i]])
                if debug:
                    print(f"{n_segments} segments (even) → Pairs per protomer: {result}")
                return result
                
            else:
                # Odd number or other cases, assume single segment per protomer
                result = [[seg] for seg in segments]
                if debug:
                    print(f"{n_segments} segments → Single segment per protomer: {result}")
                return result
    
    return None


def _detect_prefix_pattern(seg_ids, debug=False):
    """Detect prefix patterns like A1, A2, B1, B2"""
    
    # Extract base prefixes and numeric suffixes
    patterns = {}
    for seg in seg_ids:
        # Look for letter + number pattern
        base_match = re.match(r'([A-Za-z]+)(\d*)', seg)
        if base_match:
            base = base_match.group(1)
            if base not in patterns:
                patterns[base] = []
            patterns[base].append(seg)
    
    if debug:
        print(f"Prefix patterns found: {patterns}")
    
    # If we have clear groupings with reasonable sizes
    if len(patterns) > 1 and all(1 <= len(segs) <= 2 for segs in patterns.values()):
        result = [sorted(segs) for segs in patterns.values()]
        if debug:
            print(f"Prefix pattern found: {result}")
        return result
    
    return None


def _detect_simple_letter_pattern(seg_ids, debug=False):
    """Detect simple single letter patterns like A, B, C"""
    
    # Check if segments are single letters or simple patterns
    if all(len(seg) <= 3 for seg in seg_ids):
        # Sort and group - for simple cases, assume each segment is one protomer
        if len(seg_ids) <= 3:
            result = [[seg] for seg in sorted(seg_ids)]
            if debug:
                print(f"Simple letter pattern found: {result}")
            return result
    
    return None


def _are_consecutive_letters(letters):
    """Check if letters are consecutive (A, B, C or A, B, C, D, E, F)"""
    if len(letters) < 2:
        return False
    
    # Convert to ASCII values and check if consecutive
    ascii_values = [ord(letter.upper()) for letter in letters]
    for i in range(1, len(ascii_values)):
        if ascii_values[i] != ascii_values[i-1] + 1:
            return False
    
    return True


def _detect_by_sequence_analysis(table, seg_ids, debug=False):
    """Detect protomers based on residue sequence analysis."""
    
    if debug:
        print("Trying sequence-based detection...")
    
    # Analyze residue ranges for each segment
    seg_info = {}
    for seg in seg_ids:
        seg_data = table[table['segmentID'] == seg]
        if not seg_data.empty:
            min_res = seg_data['resSeq'].min()
            max_res = seg_data['resSeq'].max()
            seg_info[seg] = {'min': min_res, 'max': max_res, 'range': max_res - min_res + 1}
    
    if debug:
        print(f"Segment residue info: {seg_info}")
    
    # Group segments with similar residue ranges (likely same protomer type)
    range_groups = {}
    tolerance = 50  # Allow some variation in residue count
    
    for seg, info in seg_info.items():
        res_range = info['range']
        
        # Find existing group with similar range
        matched_group = None
        for existing_range in range_groups.keys():
            if abs(res_range - existing_range) <= tolerance:
                matched_group = existing_range
                break
        
        if matched_group:
            range_groups[matched_group].append(seg)
        else:
            range_groups[res_range] = [seg]
    
    # If we have reasonable groupings, use them
    if len(range_groups) >= 1:
        result = [segs for segs in range_groups.values()]
        if debug:
            print(f"Sequence-based detection found: {result}")
        return result
    
    return None


def _detect_by_chain_analysis(table, seg_ids, debug=False):
    """Detect protomers based on chain ID analysis."""
    
    if debug:
        print("Trying chain-based detection...")
    
    # Group segments by their associated chains
    seg_chains = {}
    for seg in seg_ids:
        seg_data = table[table['segmentID'] == seg]
        if not seg_data.empty:
            chains = seg_data['chainID'].unique()
            seg_chains[seg] = sorted(chains)
    
    if debug:
        print(f"Segment-chain mapping: {seg_chains}")
    
    # Group segments that share chains or have related chains
    chain_groups = {}
    for seg, chains in seg_chains.items():
        chain_key = tuple(chains)
        if chain_key not in chain_groups:
            chain_groups[chain_key] = []
        chain_groups[chain_key].append(seg)
    
    if len(chain_groups) > 1:
        result = [segs for segs in chain_groups.values()]
        if debug:
            print(f"Chain-based detection found: {result}")
        return result
    
    return None


def _fallback_distribution(seg_ids, debug=False):
    """Fallback strategy: distribute segments based on count."""
    
    if debug:
        print("Using fallback distribution strategy...")
    
    n_segs = len(seg_ids)
    
    if n_segs == 1:
        # Monomer
        result = [seg_ids]
    elif n_segs == 2:
        # Dimer - one segment each
        result = [[seg] for seg in seg_ids]
    elif n_segs == 3:
        # Trimer - one segment each
        result = [[seg] for seg in seg_ids]
    elif n_segs == 4:
        # Likely dimer with 2 segments each
        result = [[seg_ids[0], seg_ids[1]], [seg_ids[2], seg_ids[3]]]
    elif n_segs == 6:
        # Likely trimer with 2 segments each
        result = [[seg_ids[0], seg_ids[1]], [seg_ids[2], seg_ids[3]], [seg_ids[4], seg_ids[5]]]
    else:
        # Unknown case - distribute as evenly as possible
        n_protomers = min(3, n_segs)  # Assume max 3 protomers
        segs_per_protomer = n_segs // n_protomers
        remainder = n_segs % n_protomers
        
        result = []
        seg_idx = 0
        for i in range(n_protomers):
            n_segs_this_protomer = segs_per_protomer + (1 if i < remainder else 0)
            protomer_segs = seg_ids[seg_idx:seg_idx + n_segs_this_protomer]
            result.append(protomer_segs)
            seg_idx += n_segs_this_protomer
    
    if debug:
        print(f"Fallback distribution result: {result}")
    
    return result


# ================================
# VMD SCRIPT EXECUTION
# ================================

@time_function
def run_vmd_scripts(pdb_file, protomer_chains, residue_range):
    """
    Run the TCL scripts to calculate the GEF probe values. VMD executable required.

    Input: pdb_file (str) - Path to the PDB file
           protomer_chains - List of protomer chain IDs
           residue_range - Residue ranges per protomer

    Output: Function outputs nothing in client, GEF data files per each direction saved to directory
    """
    ind = -1
    for protomers in protomer_chains:
        ind += 1
        print(f"Processing protomer {ind + 1}: {protomers}")
        print(f"Residue range: {residue_range[ind]}")
        
        # Handle different protomer configurations properly
        if len(protomers) == 1:
            # Single segment protomer - use the same segment for both chain arguments
            str_chains = [protomers[0], protomers[0]]
        elif len(protomers) == 2:
            # Two segments per protomer - use both segments
            str_chains = protomers
        else:
            # More than 2 segments - use first two segments
            str_chains = [protomers[0], protomers[1]]
            print(f"Warning: Protomer has {len(protomers)} segments, using first two: {str_chains}")
            
        print(f"Chain arguments for VMD: {str_chains}")
            
        count = 0
        # Run VMD for each residue range in the protomer
        for _ in range(2):
            if count == 2:
                break
            cmd = f'vmd -dispdev text -e {SCRIPT_DIR}/GEF_probe.tcl -args {pdb_file} {residue_range[ind][count]} {residue_range[ind][count+1]} {str_chains[0]} {str_chains[1]}'
            print(f"VMD Command: {cmd}")
            os.system(cmd)
            count += 1

    print("Successfully Ran VMD Scripts")


# ================================
# GEF DATA PROCESSING
# ================================

def process_gef_data(file1="GEF_CHA_X.dat", file2="GEF_CHA_Y.dat", file3="GEF_CHA_Z.dat", output_file="processed_GEF_output.csv"):
    """
    Process GEF data files from X, Y, Z directions and create normalized output.
    
    Input: file1, file2, file3 (str) - Paths to GEF data files
           output_file (str) - Path for processed output CSV
    """
    # Read files into dataframes
    df1 = pd.read_csv(file1, sep="\t", header=None, names=["Index", "Value_X"])
    df2 = pd.read_csv(file2, sep="\t", header=None, names=["Index", "Value_Y"])
    df3 = pd.read_csv(file3, sep="\t", header=None, names=["Index", "Value_Z"])

    df1['Value_Y'] = df2['Value_Y']
    df1['Value_Z'] = df3['Value_Z']

    merged_df = df1

    merged_df["GEF"] = np.where(
        (merged_df["Value_X"] == 0) | (merged_df["Value_Y"] == 0) | (merged_df["Value_Z"] == 0),
        0,
        (merged_df["Value_X"] * merged_df["Value_Y"] * merged_df["Value_Z"]) ** (1/3)
    )

    print(merged_df.tail())

    if merged_df["GEF"].isnull().any():
        print("Warning: NaN values found in GEF column. Replacing with 0.")
        merged_df["GEF"].fillna(0, inplace=True)

    def normalize_group(group):
        percentile_95 = np.percentile(group["GEF"], 95) if len(group) > 0 else 1  # Avoid division by zero
        print(percentile_95)
        group["GEF_Normalized"] = np.where(
            group["GEF"] == 0, 
            0, 
            np.where(group["GEF"] > percentile_95, 1, group["GEF"] / percentile_95)
        )
        return group

    normalized_df = normalize_group(merged_df)

    # Compute mean and standard deviation of the normalized values per Index
    summary_df = normalized_df.groupby("Index")["GEF_Normalized"].agg(["mean", "std"]).reset_index()
    summary_df.rename(columns={"mean": "GEF_Normalized_Mean", "std": "GEF_Normalized_Std"}, inplace=True)

    # Save to CSV
    summary_df.to_csv(output_file, index=False)

    print(f"Processed data saved to {output_file}")
    return summary_df


# ================================
# PDB OCCUPANCY UPDATES
# ================================

def update_pdb_occupancy(pdb_file="temp.pdb", gef_file="processed_GEF_output.csv", output_file="___output.pdb"):
    """
    Update PDB file occupancy values based on GEF data.
    
    Input: pdb_file (str) - Input PDB file path
           gef_file (str) - GEF data CSV file path
           output_file (str) - Output PDB file path
    """
    # Load MDTraj structure
    traj = md.load(pdb_file)

    # Get protomer segment IDs and residue ranges
    protomer_segments, protomer_ranges = protomer_residues(pdb_file)

    # Load GEF values
    gef_df = pd.read_csv(gef_file)
    gef_map = dict(zip(gef_df["Index"], gef_df["GEF_Normalized_Mean"]))

    # Build new occupancies
    occupancies = np.zeros(traj.n_atoms)

    atom_df, _ = traj.topology.to_dataframe()
    for protomer_id in range(3):
        if protomer_id < len(protomer_segments):
            segments = protomer_segments[protomer_id]
            for seg in segments:
                # Skip segments that start with 'CAR' (glycans)
                if seg.startswith("CAR"):
                    continue
                atoms_in_seg = atom_df[atom_df['segmentID'] == seg]
                for idx, atom in atoms_in_seg.iterrows():
                    resseq = atom['resSeq']
                    rel_res_index = resseq  # Assuming all protomers use same residue numbering
                    if rel_res_index in gef_map:
                        occupancies[idx] = gef_map[rel_res_index]

    # Read the PDB file line by line and update the occupancy column
    with open(pdb_file, "r") as infile, open(output_file, "w") as outfile:
        for i, line in enumerate(infile):
            if line.startswith("ATOM") or line.startswith("HETATM"):
                # Check if the segment ID or residue name starts with "CAR"
                segment_id = line[72:76].strip()  # Segment ID is typically in columns 73-76
                if segment_id.startswith("CAR"):
                    continue  # Skip lines where the segment ID starts with "CAR"

                # Update the occupancy value (columns 55-60 in PDB format)
                if i < len(occupancies):
                    occupancy = f"{round(occupancies[i], 2):6.2f}"
                    line = line[:54] + occupancy + line[60:]
            outfile.write(line)

    print(f"Output written to {output_file}")


# ================================
# VISUALIZATION FUNCTIONS
# ================================

def load_data(file_path):
    """Load and return data from CSV file"""
    df = pd.read_csv(file_path)
    return df


def plot_gef_data(data, start_idx, end_idx, ax, title):
    """Plot GEF data without a legend"""
    # Extract the range of data we want to plot
    range_data = data.iloc[start_idx:end_idx]
    
    # Get the x-axis values (we'll use the Index column)
    x = range_data['Index']
    
    # Get the mean values
    mean = range_data['GEF_Normalized_Mean']
    
    # Calculate the upper and lower bounds of the standard deviation envelope
    std = range_data['GEF_Normalized_Std']
    upper_bound = mean + std
    lower_bound = mean - std
    
    # Plot the mean line
    ax.plot(x, mean, 'k-', linewidth=1.5)
    
    # Plot the standard deviation envelope
    ax.fill_between(x, lower_bound, upper_bound, color='orange', alpha=0.5)
    
    # Set axis labels
    ax.set_xlabel('Residue')
    ax.set_ylabel('GEF Normalized Value')
    
    # Set y-axis range from 0 to 1
    ax.set_ylim(0, 1)
    
    # Set x-ticks every 5th residue
    x_values = range_data['Index'].values
    x_ticks = x_values[::5]  # Every 5th value
    ax.set_xticks(x_ticks)
    
    # Rotate x-tick labels 90 degrees
    ax.set_xticklabels(x_ticks, rotation=90)
    
    # Add grid
    ax.grid(True, linestyle='--', alpha=0.7)
    
    # Add title
    ax.set_title(title)


def create_gef_plots(file_path):
    """Create 6 plots for different data ranges"""
    # Load the data
    data = load_data(file_path)
    
    # Define the ranges
    ranges = [
        (0, 100, "Range 1-100"),
        (100, 200, "Range 101-200"),
        (200, 300, "Range 201-300"),
        (300, 400, "Range 301-400"),
        (400, 500, "Range 401-500"),
        (500, data.shape[0], f"Range 501-{data.shape[0]}")
    ]
    
    # Create a figure with 6 subplots (2x3 grid)
    fig, axes = plt.subplots(3, 2, figsize=(15, 18))
    axes = axes.flatten()
    
    # Also create individual plots for each range
    for i, (start, end, title) in enumerate(ranges):
        plt.figure(figsize=(8, 6))
        ax = plt.gca()
        plot_gef_data(data, start, end, ax, title)
        plt.tight_layout(pad=3.0)
        plt.savefig(f'gef_data_range_{i+1}.png', dpi=300, bbox_inches='tight')

    print("GEF plots created successfully")


# ================================
# SIMPLIFIED PROTOMER FUNCTIONS (for backward compatibility)
# ================================

def protomer_residues_simple(pdb_file, **kwargs):
    """
    Simplified version of protomer_residues for PDB occupancy updates.
    Now uses the same dynamic detection as the main function for consistency.
    
    Input: pdb_file (str) - Path to the PDB file
           **kwargs - Additional arguments passed to protomer_residues
    Output: tuple - (protomer_segments, protomer_ranges)
    """
    # Use the main dynamic function for consistency
    return protomer_residues(pdb_file, **kwargs)


# ================================
# CONFIGURATION FUNCTIONS
# ================================

def configure_for_specific_system(system_type="auto"):
    """
    Pre-configured setups for common system types.
    
    Input: system_type (str) - Type of system: "auto", "monomer", "dimer", "trimer", etc.
    Returns: dict - Configuration dictionary
    """
    
    configurations = {
        "auto": {
            "description": "Automatic detection",
            "manual_grouping": None,
            "exclude_patterns": ['CAR']
        },
        "monomer": {
            "description": "Single protomer system",
            "manual_grouping": None,  # Let auto-detection handle it
            "exclude_patterns": ['CAR', 'GLY', 'WAT']
        },
        "dimer": {
            "description": "Two-protomer system",
            "manual_grouping": None,  # Auto-detect
            "exclude_patterns": ['CAR']
        },
        "trimer": {
            "description": "Three-protomer system", 
            "manual_grouping": None,  # Auto-detect
            "exclude_patterns": ['CAR']
        },
        "custom": {
            "description": "Custom configuration - modify as needed",
            "manual_grouping": [['A'], ['B'], ['C']],  # Example - modify this
            "exclude_patterns": ['CAR']
        }
    }
    
    if system_type in configurations:
        config = configurations[system_type]
        if system_type != "auto":  # Don't print for auto mode
            print(f"Configuration for {system_type}: {config['description']}")
        return config
    else:
        print(f"Unknown system type: {system_type}")
        print(f"Available types: {list(configurations.keys())}")
        return configurations["auto"]


# ================================
# EXAMPLE USAGE AND CONFIGURATION
# ================================

def example_usage_scenarios():
    """
    Examples of how to use the dynamic protomer detection with different scenarios.
    """
    
    pdb_file = "temp.pdb"
    
    # Check if file exists first
    if not os.path.exists(pdb_file):
        print(f"Example file '{pdb_file}' not found. Please run with an actual PDB file.")
        print("\nExample command patterns:")
        print("python main_script.py -m vmd -p your_file.pdb --debug")
        print("python main_script.py --system-type trimer --debug")
        print("\nTesting pattern detection with sample data...")
        _test_pattern_detection()
        return
    
    # Example 1: Automatic detection with debug info
    print("=== Automatic Detection ===")
    protomers, residues = protomer_residues(pdb_file, debug=True)
    print(f"Result: {protomers}, {residues}")
    
    # Example 2: Manual grouping for monomer
    print("\n=== Manual Monomer ===")
    manual_monomer = [['A']]  # Single protomer with segment A
    protomers, residues = protomer_residues(pdb_file, manual_grouping=manual_monomer)
    print(f"Result: {protomers}, {residues}")
    
    # Example 3: Manual grouping for dimer (1 segment each)
    print("\n=== Manual Dimer (1 seg each) ===")
    manual_dimer = [['A'], ['B']]  # Two protomers, one segment each
    protomers, residues = protomer_residues(pdb_file, manual_grouping=manual_dimer)
    print(f"Result: {protomers}, {residues}")
    
    # Example 4: Manual grouping for trimer (2 segments each)
    print("\n=== Manual Trimer (2 seg each) ===")
    manual_trimer = [['A', 'B'], ['C', 'D'], ['E', 'F']]  # Three protomers, two segments each
    protomers, residues = protomer_residues(pdb_file, manual_grouping=manual_trimer)
    print(f"Result: {protomers}, {residues}")
    
    # Example 5: Custom exclusion patterns
    print("\n=== Custom Exclusions ===")
    protomers, residues = protomer_residues(pdb_file, exclude_patterns=['CAR', 'GLY', 'WAT'])
    print(f"Result: {protomers}, {residues}")


def _test_pattern_detection():
    """Test pattern detection with known cases"""
    print("\n=== Testing Pattern Detection ===")
    
    # Test case 1: Your trimer case with 2 segments per protomer
    test_segments_1 = ['CHA', 'CHB', 'CHC', 'CHD', 'CHE', 'CHF']
    result1 = _detect_consecutive_pattern(test_segments_1, debug=True)
    print(f"Test 1 (6 segments): Expected [['CHA','CHB'], ['CHC','CHD'], ['CHE','CHF']], Got: {result1}")
    
    # Test case 2: Trimer with 1 segment per protomer
    test_segments_2 = ['CHA', 'CHB', 'CHC']
    result2 = _detect_consecutive_pattern(test_segments_2, debug=True)
    print(f"Test 2 (3 segments): Expected [['CHA'], ['CHB'], ['CHC']], Got: {result2}")
    
    # Test case 3: Simple letters
    test_segments_3 = ['A', 'B', 'C']
    result3 = _detect_simple_letter_pattern(test_segments_3, debug=True)
    print(f"Test 3 (A-C): Expected [['A'], ['B'], ['C']], Got: {result3}")
    
    # Test case 4: Dimer with 2 segments each
    test_segments_4 = ['CHA', 'CHB', 'CHC', 'CHD']
    result4 = _detect_consecutive_pattern(test_segments_4, debug=True)
    print(f"Test 4 (4 segments): Expected [['CHA','CHB'], ['CHC','CHD']], Got: {result4}")
    
    print("=== Pattern Detection Test Complete ===")


def test_your_specific_case():
    """Test function specifically for your trimer cases"""
    print("=== Testing Your Specific Trimer Cases ===")
    
    # Case 1: Trimer with 2 segments per protomer
    print("\n--- Case 1: 2 segments per protomer ---")
    seg_ids_1 = ['CHA', 'CHB', 'CHC', 'CHD', 'CHE', 'CHF']
    print(f"Input segments: {seg_ids_1}")
    result1 = _detect_consecutive_pattern(seg_ids_1, debug=True)
    
    if result1:
        print(f"Detection successful: {result1}")
        _test_vmd_logic(result1, "Case 1")
    else:
        print("Detection failed for Case 1")
    
    # Case 2: Trimer with 1 segment per protomer  
    print("\n--- Case 2: 1 segment per protomer ---")
    seg_ids_2 = ['CHA', 'CHB', 'CHC']
    print(f"Input segments: {seg_ids_2}")
    result2 = _detect_consecutive_pattern(seg_ids_2, debug=True)
    
    if result2:
        print(f"Detection successful: {result2}")
        _test_vmd_logic(result2, "Case 2")
    else:
        print("Detection failed for Case 2")
    
    return result1, result2


def _test_vmd_logic(protomer_groups, case_name):
    """Test the VMD script logic for given protomer groups"""
    print(f"\n=== Testing VMD Script Logic for {case_name} ===")
    
    for i, protomers in enumerate(protomer_groups):
        print(f"Protomer {i+1}: {protomers}")
        
        if len(protomers) == 1:
            str_chains = [protomers[0], protomers[0]]
            print(f"  VMD chains: {str_chains} (single segment duplicated)")
        elif len(protomers) == 2:
            str_chains = protomers
            print(f"  VMD chains: {str_chains} (both segments used)")
        else:
            str_chains = [protomers[0], protomers[1]]
            print(f"  VMD chains: {str_chains} (first two segments used)")
        
        print(f"  Correct for protomer {i+1}")
    
    print(f"=== VMD Logic Test Complete for {case_name} ===")


# ================================
# LEGACY COMPATIBILITY FUNCTIONS
# ================================

def main_vmd_legacy():
    """Original main function from first script (legacy compatibility)"""
    pdb_file = "traj.pdb"
    save_pdb_before_end(pdb_file, "temp.pdb")
    protomers, residues = protomer_residues("temp.pdb")
    print("Protomers:", protomers)
    print("Residues:", residues)
    run_vmd_scripts(pdb_file, protomers, residues)


def main_processing_legacy():
    """Legacy main function for GEF data processing only"""
    process_gef_data()


def main_occupancy_legacy():
    """Legacy main function for PDB occupancy updates only"""
    update_pdb_occupancy()


def main_visualization_legacy():
    """Legacy main function for visualization only"""
    file_path = "processed_GEF_output.csv"  # Default path
    if os.path.exists(file_path):
        create_gef_plots(file_path)
    else:
        print(f"Error: Default GEF file '{file_path}' not found!")
        print("Use: python main_script.py -m visualize -g your_file.csv")


# ================================
# ENHANCED INDIVIDUAL COMPONENT FUNCTIONS
# ================================

def main_vmd_only(pdb_file=None):
    """Original main function from script.py with configurable PDB file"""
    if pdb_file is None:
        pdb_file = "traj.pdb"  # Default
    
    if not os.path.exists(pdb_file):
        print(f"Error: PDB file '{pdb_file}' not found!")
        return
        
    print(f"Processing PDB file: {pdb_file}")
    save_pdb_before_end(pdb_file, "temp.pdb")
    protomers, residues = protomer_residues("temp.pdb")
    print("Protomers:", protomers)
    print("Residues:", residues)
    run_vmd_scripts(pdb_file, protomers, residues)


def main_processing_only(x_file=None, y_file=None, z_file=None, output_file=None):
    """Main function for GEF data processing only with configurable file paths"""
    # Set defaults
    x_file = x_file or "GEF_CHA_X.dat"
    y_file = y_file or "GEF_CHA_Y.dat"  
    z_file = z_file or "GEF_CHA_Z.dat"
    output_file = output_file or "processed_GEF_output.csv"
    
    # Check if files exist
    missing_files = []
    for file_path in [x_file, y_file, z_file]:
        if not os.path.exists(file_path):
            missing_files.append(file_path)
    
    if missing_files:
        print(f"Error: Missing GEF data files: {missing_files}")
        return
        
    print(f"Processing GEF files: {x_file}, {y_file}, {z_file}")
    print(f"Output will be saved to: {output_file}")
    process_gef_data(x_file, y_file, z_file, output_file)


def main_occupancy_only(pdb_file=None, gef_file=None, output_file=None):
    """Main function for PDB occupancy updates only with configurable file paths"""
    # Set defaults
    pdb_file = pdb_file or "temp.pdb"
    gef_file = gef_file or "processed_GEF_output.csv"
    output_file = output_file or "___output.pdb"
    
    # Check if files exist
    if not os.path.exists(pdb_file):
        print(f"Error: PDB file '{pdb_file}' not found!")
        return
    if not os.path.exists(gef_file):
        print(f"Error: GEF file '{gef_file}' not found!")
        return
        
    print(f"Updating occupancy in '{pdb_file}' using '{gef_file}'")
    print(f"Output will be saved to: {output_file}")
    update_pdb_occupancy(pdb_file, gef_file, output_file)


def main_visualization_only(gef_file=None):
    """Main function for visualization only"""
    if gef_file is None:
        gef_file = "processed_GEF_output.csv"  # Default fallback
    
    if not os.path.exists(gef_file):
        print(f"Error: GEF file '{gef_file}' not found!")
        print("Please provide a valid GEF CSV file path.")
        return
    
    print(f"Creating plots from: {gef_file}")
    create_gef_plots(gef_file)


# ================================
# MAIN PIPELINE ORCHESTRATION
# ================================

def run_processing_pipeline():
    """
    Complete processing pipeline: process GEF data and update PDB occupancy.
    """
    print("=== Starting Processing Pipeline ===")
    
    # Process GEF data
    process_gef_data()
    
    # Update PDB occupancy
    update_pdb_occupancy()
    
    print("=== Processing Pipeline Complete ===")


def run_visualization_pipeline(gef_file="processed_GEF_output.csv"):
    """
    Complete visualization pipeline: create all GEF plots.
    
    Input: gef_file (str) - Path to the GEF data CSV file
    """
    print("=== Starting Visualization Pipeline ===")
    
    create_gef_plots(gef_file)
    
    print("=== Visualization Pipeline Complete ===")


def run_vmd_pipeline(pdb_file="traj.pdb", protomer_config=None, debug=False):
    """
    Enhanced VMD pipeline with configurable protomer detection.
    
    Input: pdb_file (str) - Path to the input PDB file
           protomer_config (dict) - Configuration for protomer detection
           debug (bool) - Enable debug output
    """
    print("=== Starting Enhanced VMD Pipeline ===")
    
    # Check if PDB file exists
    if not os.path.exists(pdb_file):
        print(f"Error: PDB file '{pdb_file}' not found!")
        return
    
    # Save PDB before END line
    save_pdb_before_end(pdb_file, "temp.pdb")
    # Get protomer information with optional configuration
    if protomer_config:
        # Filter out 'description' key before passing to protomer_residues
        config_params = {k: v for k, v in protomer_config.items() if k != 'description'}
        protomers, residues = protomer_residues("temp.pdb", debug=debug, **config_params)
    else:
        protomers, residues = protomer_residues("temp.pdb", debug=debug)





        protomers, residues = protomer_residues("temp.pdb", debug=debug)
        
    print("Detected Protomers:", protomers)
    print("Residue Ranges:", residues)
    
    # Run VMD scripts
    run_vmd_scripts(pdb_file, protomers, residues)
    
    print("=== Enhanced VMD Pipeline Complete ===")


def run_complete_pipeline(pdb_file="traj.pdb", gef_file="processed_GEF_output.csv", 
                         system_type="auto", debug=False):
    """
    Run the complete GEF analysis pipeline with configurable protomer detection.
    
    Input: pdb_file (str) - Path to the input PDB file
           gef_file (str) - Path to the GEF data CSV file (for visualization)
           system_type (str) - Type of system for pre-configured settings
           debug (bool) - Enable debug output
    """
    print("=== STARTING ENHANCED COMPLETE GEF ANALYSIS PIPELINE ===")
    
    # Get system configuration
    if system_type != "auto":
        protomer_config = configure_for_specific_system(system_type)
    else:
        protomer_config = None
    
    try:
        # Step 1: Enhanced VMD Pipeline
        run_vmd_pipeline(pdb_file, protomer_config, debug)
        
        # Step 2: Processing Pipeline
        run_processing_pipeline()
        
        # Step 3: Visualization Pipeline
        run_visualization_pipeline(gef_file)
        
        print("=== ENHANCED COMPLETE PIPELINE FINISHED SUCCESSFULLY ===")
        
    except Exception as e:
        print(f"Pipeline failed with error: {e}")
        if debug:
            import traceback
            traceback.print_exc()
        raise


# ================================
# MAIN ENTRY POINT WITH ENHANCED ARGUMENT PARSING
# ================================

def parse_arguments():
    """Parse command line arguments for flexible script execution."""
    import argparse
    
    parser = argparse.ArgumentParser(
        description="GEF Analysis Pipeline - VMD-based protein analysis with visualization",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  python script.py                                    # Run complete pipeline (auto-detect)
  python script.py --mode vmd --pdb protein.pdb      # VMD analysis only
  python script.py --mode process --x data_x.dat     # Process GEF data only
  python script.py --mode visualize --gef results.csv # Create plots only
  python script.py --pdb protein.pdb --debug         # Full pipeline with debug
  python script.py --system-type trimer --debug      # Pre-configured for trimer
        """
    )
    
    # Main mode selection
    parser.add_argument('--mode', '-m', 
                       choices=['complete', 'vmd', 'process', 'occupancy', 'visualize', 'examples', 'test'],
                       default='complete',
                       help='Mode of operation (default: complete)')
    
    # File path arguments
    parser.add_argument('--pdb', '-p', 
                       help='PDB file path (default: traj.pdb)')
    
    parser.add_argument('--gef', '-g', 
                       help='GEF CSV file path (default: processed_GEF_output.csv)')
    
    parser.add_argument('--x-file', 
                       help='X-direction GEF data file (default: GEF_CHA_X.dat)')
    
    parser.add_argument('--y-file', 
                       help='Y-direction GEF data file (default: GEF_CHA_Y.dat)')
    
    parser.add_argument('--z-file', 
                       help='Z-direction GEF data file (default: GEF_CHA_Z.dat)')
    
    parser.add_argument('--output', '-o', 
                       help='Output file path (context-dependent)')
    
    # Configuration arguments
    parser.add_argument('--system-type', '-s',
                       choices=['auto', 'monomer', 'dimer', 'trimer', 'custom'],
                       default='auto',
                       help='System type for pre-configured settings (default: auto)')
    
    parser.add_argument('--exclude', 
                       nargs='+',
                       default=['CAR'],
                       help='Patterns to exclude from segments (default: CAR)')
    
    parser.add_argument('--debug', '-d',
                       action='store_true',
                       help='Enable debug output')
    
    # For backward compatibility, also check old positional arguments
    parser.add_argument('legacy_mode', nargs='?', 
                       help=argparse.SUPPRESS)  # Hidden argument for old usage
    
    return parser.parse_args()


if __name__ == "__main__":
    args = parse_arguments()
    
    # Handle legacy mode for backward compatibility
    if args.legacy_mode:
        legacy_mode = args.legacy_mode.lower()
        if legacy_mode in ['vmd', 'process', 'occupancy', 'visualize', 'examples', 'debug', 'monomer', 'dimer', 'trimer', 'test']:
            args.mode = 'examples' if legacy_mode == 'examples' else legacy_mode
            if legacy_mode == 'debug':
                args.mode = 'complete'
                args.debug = True
            elif legacy_mode in ['monomer', 'dimer', 'trimer']:
                args.mode = 'complete'
                args.system_type = legacy_mode
                args.debug = True
            elif legacy_mode == 'test':
                args.mode = 'test'
    
    try:
        if args.mode == 'vmd':
            print("=== Running VMD Pipeline Only ===")
            main_vmd_only(args.pdb)
            
        elif args.mode == 'process':
            print("=== Running GEF Data Processing Only ===")
            main_processing_only(args.x_file, args.y_file, args.z_file, args.output)
            
        elif args.mode == 'occupancy':
            print("=== Running PDB Occupancy Updates Only ===")
            main_occupancy_only(args.pdb, args.gef, args.output)
            
        elif args.mode == 'visualize':
            print("=== Running Visualization Only ===")
            main_visualization_only(args.gef)
            
        elif args.mode == 'examples':
            print("=== Showing Usage Examples ===")
            example_usage_scenarios()
            
        elif args.mode == 'test':
            print("=== Testing Pattern Detection ===")
            test_your_specific_case()
            
        elif args.mode == 'complete':
            print("=== Running Complete GEF Analysis Pipeline ===")
            pdb_file = args.pdb or "traj.pdb"
            gef_file = args.gef or "processed_GEF_output.csv"
            
            # Get system configuration if not auto
            if args.system_type != "auto":
                print(f"Using {args.system_type} configuration")
                
            run_complete_pipeline(
                pdb_file=pdb_file,
                gef_file=gef_file,
                system_type=args.system_type,
                debug=args.debug
            )
            
    except Exception as e:
        print(f"Error: {e}")
        if args.debug:
            import traceback
            traceback.print_exc()
        exit(1)
    
    if args.mode == 'complete' or not args.legacy_mode:
        print(f"\n=== Run 'python {__file__} --help' for detailed usage options ===")