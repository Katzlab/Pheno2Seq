#!/usr/bin/env python3

"""
Author: Laura, Giulia, and AI
Date: December 20 2025
Motivation: Identify paralogs vs alleles/recent duplicates in ciliate genome assemblies
Intent: Filter sequences by length, iteratively identify paralogs using divergence analysis,
        group paralogs into families, and visualize relationships
Dependencies: Python3, biopython, matplotlib, numpy, mafft (must be installed and in PATH)
Inputs: Folder containing FASTA files with sequences named with coverage (Cv) and length (Lt) info
Outputs: Filtered FASTA files, paralog families, divergence plots, and chromosome visualization
Example: python3 paralog_analysis.py -i path/to/fasta/folder

OPTIMIZATIONS:
- Cached alignment results to avoid redundant MAFFT calls
- Precompute fit scores once
- Batch file I/O operations
- Optimize NumPy operations
- Reduce redundant sequence parsing
"""

import os
import argparse
import subprocess
import tempfile
from Bio import SeqIO, AlignIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.Align import MultipleSeqAlignment
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.backends.backend_pdf import PdfPages
import re
from collections import defaultdict
import csv
from pathlib import Path

# Global cache for alignment results
_alignment_cache = {}

def parse_arguments():
    """Parse command line arguments"""
    parser = argparse.ArgumentParser(
        description='Analyze sequences to identify paralogs vs alleles/recent duplicates'
    )
    parser.add_argument('-i', '--input', required=True, 
                       help='Input folder containing FASTA files')
    return parser.parse_args()

def extract_og_name(filename):
    """Extract OG name (first 10 characters starting with OG) from filename"""
    basename = os.path.basename(filename)
    match = re.search(r'(OG.{8})', basename)
    if match:
        return match.group(1)
    return basename[:10].replace('.', '_')

def extract_coverage_and_length(seq_id):
    """Extract coverage (Cv) and length (L or Lt) from sequence ID"""
    cv_match = re.search(r'Cv(\d+\.?\d*)', seq_id)
    # Try both 'Lt' and 'L' patterns (L followed by digits but not 'Lt')
    lt_match = re.search(r'Lt(\d+)', seq_id)
    if not lt_match:
        lt_match = re.search(r'_L(\d+)_', seq_id)
    
    coverage = float(cv_match.group(1)) if cv_match else 1.0
    length = int(lt_match.group(1)) if lt_match else 0
    
    return coverage, length

def calculate_fit_score(seq_record, cache=None):
    """Calculate fit score = coverage * length with caching"""
    if cache is not None and seq_record.id in cache:
        return cache[seq_record.id]
    
    coverage, length = extract_coverage_and_length(seq_record.id)
    score = coverage * length
    
    if cache is not None:
        cache[seq_record.id] = score
    
    return score

def filter_by_length_iterative(sequences, output_dir, prefix):
    """Filter sequences iteratively: remove extreme outliers first, then apply normal filtering"""
    if len(sequences) < 2:
        return sequences
    
    working_sequences = list(sequences)
    all_bad_sequences = []
    
    print(f"  Starting with {len(working_sequences)} sequences")
    
    # ROUND 1: Remove extreme short outliers (< 67% of median)
    print(f"  Round 1: Checking for extremely short sequences...")
    lengths = np.array([len(seq.seq) for seq in working_sequences])
    median_length = np.median(lengths)  # Use median instead of mean (more robust to outliers)
    
    print(f"    Median length: {median_length:.1f} bp")
    extreme_short_threshold = median_length * 0.67
    
    extreme_short_mask = lengths < extreme_short_threshold
    if np.any(extreme_short_mask):
        extreme_short = [seq for seq, is_short in zip(working_sequences, extreme_short_mask) if is_short]
        working_sequences = [seq for seq, is_short in zip(working_sequences, extreme_short_mask) if not is_short]
        
        print(f"    Removed {len(extreme_short)} extremely short sequences (< {extreme_short_threshold:.1f} bp):")
        for seq in extreme_short:
            print(f"      - {seq.id[:50]} ({len(seq.seq)} bp)")
        all_bad_sequences.extend(extreme_short)
    else:
        print(f"    No extremely short sequences found")
    
    if len(working_sequences) < 2:
        print(f"  Warning: Only {len(working_sequences)} sequences remaining after extreme short filtering")
        if all_bad_sequences:
            badlength_file = os.path.join(output_dir, f"{prefix}_badlength.fasta")
            SeqIO.write(all_bad_sequences, badlength_file, "fasta")
        return working_sequences
    
    # Recalculate with remaining sequences
    lengths = np.array([len(seq.seq) for seq in working_sequences])
    avg_length = np.mean(lengths)
    print(f"    New average after removing extreme shorts: {avg_length:.1f} bp")
    
    # ROUND 2: Remove extreme long outliers (> 150% of average)
    print(f"  Round 2: Checking for extremely long sequences...")
    extreme_long_threshold = avg_length * 1.50
    
    extreme_long_mask = lengths > extreme_long_threshold
    if np.any(extreme_long_mask):
        extreme_long = [seq for seq, is_long in zip(working_sequences, extreme_long_mask) if is_long]
        working_sequences = [seq for seq, is_long in zip(working_sequences, extreme_long_mask) if not is_long]
        
        print(f"    Removed {len(extreme_long)} extremely long sequences (> {extreme_long_threshold:.1f} bp):")
        for seq in extreme_long:
            print(f"      - {seq.id[:50]} ({len(seq.seq)} bp)")
        all_bad_sequences.extend(extreme_long)
    else:
        print(f"    No extremely long sequences found")
    
    if len(working_sequences) < 2:
        print(f"  Warning: Only {len(working_sequences)} sequences remaining")
        if all_bad_sequences:
            badlength_file = os.path.join(output_dir, f"{prefix}_badlength.fasta")
            SeqIO.write(all_bad_sequences, badlength_file, "fasta")
        return working_sequences
    
    # Recalculate with remaining sequences
    lengths = np.array([len(seq.seq) for seq in working_sequences])
    avg_length = np.mean(lengths)
    print(f"    New average after removing extremes: {avg_length:.1f} bp")
    
    # ROUND 3: Normal filtering (60%-150% of recalculated verage)
    print(f"  Round 3: Applying normal length filter (75%-125% of average)...")
    min_length = avg_length * 0.75
    max_length = avg_length * 1.25
    
    normal_mask = (lengths >= min_length) & (lengths <= max_length)
    normal_bad = [seq for seq, keep in zip(working_sequences, normal_mask) if not keep]
    good_sequences = [seq for seq, keep in zip(working_sequences, normal_mask) if keep]
    
    if normal_bad:
        print(f"    Removed {len(normal_bad)} sequences outside normal range ({min_length:.1f}-{max_length:.1f} bp):")
        for seq in normal_bad:
            print(f"      - {seq.id[:50]} ({len(seq.seq)} bp)")
        all_bad_sequences.extend(normal_bad)
    
    # Write all bad sequences
    if all_bad_sequences:
        badlength_file = os.path.join(output_dir, f"{prefix}_badlength.fasta")
        SeqIO.write(all_bad_sequences, badlength_file, "fasta")
        print(f"\n  Total: Wrote {len(all_bad_sequences)} bad length sequences to {badlength_file}")
    
    print(f"  Final: Kept {len(good_sequences)} good length sequences")
    if good_sequences:
        final_lengths = [len(seq.seq) for seq in good_sequences]
        print(f"    Length range: {min(final_lengths)}-{max(final_lengths)} bp")
    
    return good_sequences

def get_alignment_cache_key(seq1_id, seq2_id):
    """Generate cache key for alignment (order-independent)"""
    return tuple(sorted([seq1_id, seq2_id]))

def align_with_mafft(seq1, seq2):
    """Align two sequences using MAFFT with caching"""
    cache_key = get_alignment_cache_key(seq1.id, seq2.id)
    
    if cache_key in _alignment_cache:
        return _alignment_cache[cache_key]
    
    with tempfile.NamedTemporaryFile(mode='w', suffix='.fasta', delete=False) as temp_in:
        temp_input = temp_in.name
        SeqIO.write([seq1, seq2], temp_in, "fasta")
    
    with tempfile.NamedTemporaryFile(mode='w', suffix='.fasta', delete=False) as temp_out:
        temp_output = temp_out.name
    
    try:
        subprocess.run(
            ['mafft', '--auto', '--quiet', temp_input],
            stdout=open(temp_output, 'w'),
            stderr=subprocess.DEVNULL,
            check=True
        )
        
        alignment = AlignIO.read(temp_output, "fasta")
        _alignment_cache[cache_key] = alignment
        
    finally:
        if os.path.exists(temp_input):
            os.remove(temp_input)
        if os.path.exists(temp_output):
            os.remove(temp_output)
    
    return alignment

def calculate_divergence_sliding_window(alignment, window_size=75, step=1):
    """Calculate divergence in sliding windows with vectorized operations
    Returns None for windows with 10+ gaps"""
    if len(alignment) < 2:
        return [], []
    
    seq1 = np.array(list(str(alignment[0].seq)))
    seq2 = np.array(list(str(alignment[1].seq)))
    align_length = len(seq1)
    
    # Precompute valid positions (non-gap)
    valid_mask = (seq1 != '-') & (seq2 != '-')
    mismatch_mask = valid_mask & (seq1 != seq2)
    
    divergences = []
    positions = []
    
    # Use sliding window more efficiently
    for i in range(0, align_length - window_size + 1, step):
        window_valid = valid_mask[i:i+window_size]
        window_mismatch = mismatch_mask[i:i+window_size]
        
        # Count gaps in window
        window_seq1 = seq1[i:i+window_size]
        window_seq2 = seq2[i:i+window_size]
        gap_count = np.sum((window_seq1 == '-') | (window_seq2 == '-'))
        
        if gap_count >= 10:
            # Window has too many gaps - mark as None
            divergences.append(None)
            positions.append(i)
        else:
            valid_pos = np.sum(window_valid)
            
            if valid_pos > 0:
                diffs = np.sum(window_mismatch)
                divergence = (diffs / valid_pos) * 100
                divergences.append(divergence)
                positions.append(i)
    
    return positions, divergences

def is_paralog(alignment, mean_threshold=4.0, max_threshold=20.0, window_size=75):
    """Determine if a pair is paralog based on new divergence criteria
    
    Sequences are alleles+ if:
    - Mean divergence < 2% across entire alignment
    - No window > 5% divergence EXCEPT in first/last 10% of alignment
    
    Sequences are paralogs otherwise
    """
    positions, divergences = calculate_divergence_sliding_window(alignment, window_size, step=1)
    
    if not divergences:
        return False, 0, 0
    
    # Filter out None values (gapped windows) for statistics
    valid_divergences = [d for d in divergences if d is not None]
    
    if not valid_divergences:
        return False, 0, 0
    
    # Calculate statistics only on valid windows
    divergences_array = np.array(valid_divergences)
    mean_div = np.mean(divergences_array)
    max_div = np.max(divergences_array)
    
    # Check if mean divergence is below threshold
    if mean_div >= mean_threshold:
        return True, mean_div, max_div
    
    # Mean is low, now check for high-divergence windows
    # Determine alignment boundaries (first and last 10%)
    total_windows = len(divergences)
    boundary_size = int(total_windows * 0.10)
    
    # Check middle 80% of alignment for high divergence
    middle_start = boundary_size
    middle_end = total_windows - boundary_size
    
    for i in range(middle_start, middle_end):
        if divergences[i] is not None and divergences[i] > max_threshold:
            # Found high divergence in middle region - this is a paralog
            return True, mean_div, max_div
    
    # Low mean divergence and no high-divergence windows in middle
    return False, mean_div, max_div

def process_iteration(sequences, intermediate_dir, prefix, iteration, allelesplus_file, fit_cache):
    """Process one iteration to find master sequence and classify sequences"""
    if not sequences:
        return None, [], [], []
    
    # Sort using cached fit scores
    sequences.sort(key=lambda s: calculate_fit_score(s, fit_cache), reverse=True)
    master = sequences[0]
    
    print(f"\n  Iteration {iteration}: Master sequence = {master.id}")
    print(f"    Fit score: {calculate_fit_score(master, fit_cache):.1f}")
    
    paralogs = [master]
    allelesplus = []
    
    # Compare master to all other sequences
    for seq in sequences[1:]:
        print(f"    Comparing to {seq.id}...", end=' ')
        
        alignment = align_with_mafft(master, seq)
        is_para, mean_div, max_div = is_paralog(alignment)
        
        if is_para:
            print(f"PARALOG (mean={mean_div:.2f}%, max={max_div:.2f}%)")
            paralogs.append(seq)
        else:
            print(f"allele+ (mean={mean_div:.2f}%, max={max_div:.2f}%)")
            allelesplus.append(seq)
    
    # Batch write allelesplus
    if allelesplus:
        with open(allelesplus_file, 'a') as f:
            SeqIO.write(allelesplus, f, "fasta")
        print(f"  Appended {len(allelesplus)} allelesplus sequences to {allelesplus_file}")
    
    # Remaining sequences are only the paralogs (excluding master which stays forward)
    remaining_sequences = paralogs[1:]  # Keep all paralogs except master for next iteration
    
    return master, paralogs, allelesplus, remaining_sequences

def run_iterative_analysis(sequences, output_dir, prefix):
    """Run iterative analysis to identify all paralogs
    Each iteration: highest fit score becomes master, compared to all remaining sequences"""
    # Precompute fit scores
    fit_cache = {}
    for seq in sequences:
        calculate_fit_score(seq, fit_cache)
    
    all_paralogs = []
    remaining_sequences = sequences
    iteration = 0
    
    intermediate_dir = os.path.join(output_dir, "intermediate_files")
    os.makedirs(intermediate_dir, exist_ok=True)
    
    allelesplus_file = os.path.join(output_dir, f"{prefix}_allelesplus.fasta")
    if os.path.exists(allelesplus_file):
        os.remove(allelesplus_file)
    
    while remaining_sequences:
        iteration += 1
        print(f"\n=== Iteration {iteration} ===")
        print(f"  Sequences remaining: {len(remaining_sequences)}")
        
        if len(remaining_sequences) == 1:
            print("Only one sequence remaining. Adding as paralog and ending iterations.")
            all_paralogs.append(remaining_sequences[0])
            break
        
        master, paralogs, allelesplus, remaining_sequences = process_iteration(
            remaining_sequences, intermediate_dir, prefix, iteration, allelesplus_file, fit_cache
        )
        
        if master is None:
            break
        
        if iteration == 1:
            goodlength_file = os.path.join(output_dir, f"{prefix}_goodlength.fasta")
            SeqIO.write(sequences, goodlength_file, "fasta")
        
        paralog_file = os.path.join(intermediate_dir, f"{prefix}_paralogs_{iteration}.fasta")
        SeqIO.write(paralogs, paralog_file, "fasta")
        print(f"  Wrote {len(paralogs)} paralogs to {paralog_file}")
        
        # Add all paralogs from this iteration (including master)
        all_paralogs.append(master)
        
        if len(paralogs) == 1:
            print("No new paralogs found beyond master. Ending iterations.")
            break
    
    if all_paralogs:
        temp_paralog_file = os.path.join(intermediate_dir, f"{prefix}_paralogs_temp.fasta")
        SeqIO.write(all_paralogs, temp_paralog_file, "fasta")
        print(f"\n=== Initial Paralog Results ===")
        print(f"  Total paralogs identified: {len(all_paralogs)}")
        print(f"  Wrote temporary paralogs to {temp_paralog_file}")
    
    return all_paralogs

def find_longest_identical_stretch(alignment):
    """Find the longest stretch of consecutive identical base pairs in an alignment"""
    if len(alignment) < 2:
        return 0
    
    seq1 = np.array(list(str(alignment[0].seq)))
    seq2 = np.array(list(str(alignment[1].seq)))
    
    # Vectorized comparison
    is_gap = (seq1 == '-') | (seq2 == '-')
    is_identical = (seq1 == seq2) & ~is_gap
    
    # Find consecutive stretches
    max_stretch = 0
    current_stretch = 0
    
    for match in is_identical:
        if match:
            current_stretch += 1
            max_stretch = max(max_stretch, current_stretch)
        else:
            current_stretch = 0
    
    return max_stretch

def group_paralogs_into_families(paralogs, output_dir, prefix, min_identity_stretch=75):
    """Group paralogs into families based on shared consecutive identical base pairs"""
    if len(paralogs) < 2:
        print("\n=== Paralog Family Grouping ===")
        print("  Not enough paralogs for family grouping")
        family_file = os.path.join(output_dir, f"{prefix}_final_paralogs_family1.fasta")
        SeqIO.write(paralogs, family_file, "fasta")
        return {1: paralogs}
    
    print("\n=== Paralog Family Grouping ===")
    print(f"  Grouping {len(paralogs)} paralogs into families (min {min_identity_stretch} consecutive identical bp)...")
    
    n = len(paralogs)
    shares_identity = np.zeros((n, n), dtype=bool)
    np.fill_diagonal(shares_identity, True)
    
    # Check all pairs for identity stretches
    for i in range(n):
        for j in range(i + 1, n):
            seq1 = paralogs[i]
            seq2 = paralogs[j]
            
            print(f"  Checking pair: {seq1.id[:30]} vs {seq2.id[:30]}...", end=' ')
            
            alignment = align_with_mafft(seq1, seq2)
            longest_stretch = find_longest_identical_stretch(alignment)
            
            print(f"longest identical stretch = {longest_stretch} bp", end='')
            
            if longest_stretch >= min_identity_stretch:
                print(f" -> PASS")
                shares_identity[i, j] = True
                shares_identity[j, i] = True
            else:
                print(f" -> fail")
    
    # Find maximal cliques
    assigned = np.zeros(n, dtype=bool)
    families = []
    
    connection_counts = np.sum(shares_identity, axis=1) - 1
    sorted_indices = np.argsort(-connection_counts)
    
    for start_idx in sorted_indices:
        if assigned[start_idx]:
            continue
        
        candidate_family = [start_idx]
        
        for other_idx in range(n):
            if assigned[other_idx] or other_idx == start_idx:
                continue
            
            if np.all(shares_identity[other_idx, candidate_family]):
                candidate_family.append(other_idx)
        
        if candidate_family:
            families.append([paralogs[i] for i in candidate_family])
            assigned[candidate_family] = True
    
    families.sort(key=len, reverse=True)
    final_families = {}
    
    print(f"\n  Found {len(families)} paralog families:")
    for family_num, family_members in enumerate(families, 1):
        final_families[family_num] = family_members
        print(f"    Family {family_num}: {len(family_members)} members")
        for member in family_members:
            print(f"      - {member.id[:40]}")
        
        family_file = os.path.join(output_dir, f"{prefix}_final_paralogs_family{family_num}.fasta")
        SeqIO.write(family_members, family_file, "fasta")
        print(f"      Wrote to {family_file}")
    
    final_paralog_file = os.path.join(output_dir, f"{prefix}_final_paralogs.fasta")
    SeqIO.write(paralogs, final_paralog_file, "fasta")
    print(f"\n  Wrote {len(paralogs)} total paralogs to {final_paralog_file}")
    
    return final_families

def align_multiple_sequences(sequences):
    """Align multiple sequences using MAFFT"""
    with tempfile.NamedTemporaryFile(mode='w', suffix='.fasta', delete=False) as temp_in:
        temp_input = temp_in.name
        SeqIO.write(sequences, temp_in, "fasta")
    
    with tempfile.NamedTemporaryFile(mode='w', suffix='.fasta', delete=False) as temp_out:
        temp_output = temp_out.name
    
    try:
        subprocess.run(
            ['mafft', '--auto', '--quiet', temp_input],
            stdout=open(temp_output, 'w'),
            stderr=subprocess.DEVNULL,
            check=True
        )
        
        alignment = AlignIO.read(temp_output, "fasta")
        
    finally:
        if os.path.exists(temp_input):
            os.remove(temp_input)
        if os.path.exists(temp_output):
            os.remove(temp_output)
    
    return alignment

def plot_pairwise_divergence(paralogs, output_dir, prefix, family_num=None):
    """Plot sliding window divergence for all pairs of paralogs
    Shows gapped windows (10+ gaps) as thick black lines below zero"""
    n_seqs = len(paralogs)
    
    if n_seqs < 2:
        print("  Not enough paralogs for pairwise comparison")
        return
    
    print(f"\n=== Generating divergence plots ===")
    print(f"  Aligning {n_seqs} paralog sequences...")
    
    if family_num is None:
        sw_dir = os.path.join(output_dir, "sliding_window_results")
    else:
        sw_dir = os.path.join(output_dir, f"sliding_window_family{family_num}")
    
    os.makedirs(sw_dir, exist_ok=True)
    
    alignment = align_multiple_sequences(paralogs)
    
    all_divergences = []
    pair_info = []
    
    for i in range(n_seqs):
        for j in range(i+1, n_seqs):
            pair_seqs = [alignment[i], alignment[j]]
            pair_alignment = MultipleSeqAlignment(pair_seqs)
            
            positions, divergences = calculate_divergence_sliding_window(
                pair_alignment, window_size=75, step=1
            )
            
            if divergences:
                all_divergences.append(divergences)
                pair_info.append((i, j, paralogs[i].id[:20], paralogs[j].id[:20]))
    
    if not all_divergences:
        print("  No divergence data to plot")
        return
    
    # Get global max from valid (non-None) divergences only
    all_divs_flat = [d for divs in all_divergences for d in divs if d is not None]
    global_min = -2  # Space for gap indicator line
    global_max = max(all_divs_flat) * 1.1 if all_divs_flat else 10
    
    print(f"  Creating {len(all_divergences)} pairwise divergence plots...")
    
    if family_num is None:
        pdf_file = os.path.join(sw_dir, f"{prefix}_divergence_plots.pdf")
    else:
        pdf_file = os.path.join(sw_dir, f"{prefix}_divergence_plots_family{family_num}.pdf")
    
    with PdfPages(pdf_file) as pdf:
        for idx, (divergences, (i, j, id1, id2)) in enumerate(zip(all_divergences, pair_info)):
            fig, ax = plt.subplots(figsize=(12, 6))
            
            positions = range(len(divergences))
            
            # Plot valid divergences and gap indicators
            for pos, div in zip(positions, divergences):
                if div is None:
                    # Gapped window - draw thick black line below zero
                    ax.plot([pos, pos+1], [-1, -1], 'k-', linewidth=2.5, solid_capstyle='butt')
                else:
                    # Valid divergence point
                    if pos > 0 and divergences[pos-1] is not None:
                        ax.plot([pos-1, pos], [divergences[pos-1], div], 'b-', linewidth=0.5)

            ax.set_xlabel('Position (bp)', fontname='Arial')
            ax.set_ylabel('Divergence (%)', fontname='Arial')
            ax.set_title(f'{prefix} - {id1} vs {id2}', fontname='Arial')
            ax.set_ylim(global_min, global_max)

            # Add horizontal line at y=0 for reference
            ax.axhline(y=0, color='gray', linestyle='--', linewidth=0.5, alpha=0.5)
            
            ax.spines['bottom'].set_position(('outward', 10))
            ax.grid(True, alpha=0.3)
            
            # Add legend
            from matplotlib.lines import Line2D
            legend_elements = [
                Line2D([0], [0], color='b', linewidth=1, label='Divergence'),
                Line2D([0], [0], color='k', linewidth=2.5, label='Gapped window (≥10 gaps)')
            ]
            ax.legend(handles=legend_elements, loc='upper right', fontsize=9)
            
            plt.tight_layout()
            pdf.savefig(fig)
            
            if family_num is None:
                png_file = os.path.join(sw_dir, f"{prefix}_divergence_{i+1}_vs_{j+1}.png")
            else:
                png_file = os.path.join(sw_dir, f"{prefix}_divergence_family{family_num}_{i+1}_vs_{j+1}.png")
            
            plt.savefig(png_file, format='png', dpi=300, bbox_inches='tight')
            plt.close()
    
    print(f"  Saved divergence plots to {pdf_file}")

def get_identity_color(identity, gap_count):
    """Get color based on identity percentage with simple blue->green->orange->red gradient
    70-79%: blue (cold to warm)
    80-89%: green (cold to warm)
    90-99%: orange (cold to warm)
    100%: red
    """
    if gap_count >= 10:  # Changed from 12 to 10
        return '#000000'
    
    if identity < 70:
        return None
    
    if identity < 80:
        # 70-79%: Blue gradient (dark blue to bright blue)
        t = (identity - 70) / 10  # 0.0 to 1.0
        r = 0
        g = int(100 + 155 * t)  # 100 to 255
        b = 255
        return f'#{r:02x}{g:02x}{b:02x}'
    
    elif identity < 90:
        # 80-89%: Green gradient (dark green to bright green)
        t = (identity - 80) / 10  # 0.0 to 1.0
        r = 0
        g = 255
        b = int(200 * (1 - t))  # 200 to 0
        return f'#{r:02x}{g:02x}{b:02x}'
    
    elif identity < 100:
        # 90-99%: Orange gradient (yellow-orange to red-orange)
        t = (identity - 90) / 10  # 0.0 to 1.0
        r = 255
        g = int(200 - 100 * t)  # 200 to 100
        b = 0
        return f'#{r:02x}{g:02x}{b:02x}'
    
    else:
        # 100%: Pure red
        return '#FF0000'

def calculate_window_identity_with_positions(alignment, window_size=75, step=1):
    """Calculate identity in sliding windows with vectorized operations"""
    if len(alignment) < 2:
        return [], [], [], []
    
    seq1_aligned = np.array(list(str(alignment[0].seq)))
    seq2_aligned = np.array(list(str(alignment[1].seq)))
    align_length = len(seq1_aligned)
    
    # Build position maps
    seq1_pos_map = np.full(align_length, -1, dtype=int)
    seq2_pos_map = np.full(align_length, -1, dtype=int)
    
    seq1_actual = 0
    seq2_actual = 0
    
    for i in range(align_length):
        if seq1_aligned[i] != '-':
            seq1_pos_map[i] = seq1_actual
            seq1_actual += 1
        if seq2_aligned[i] != '-':
            seq2_pos_map[i] = seq2_actual
            seq2_actual += 1
    
    seq1_positions = []
    seq2_positions = []
    identities = []
    gap_counts = []
    
    for i in range(0, align_length - window_size + 1, step):
        window1 = seq1_aligned[i:i+window_size]
        window2 = seq2_aligned[i:i+window_size]
        
        is_gap = (window1 == '-') | (window2 == '-')
        gaps = np.sum(is_gap)
        
        valid_mask = ~is_gap
        valid_pos = np.sum(valid_mask)
        
        if valid_pos > 0:
            matches = np.sum((window1 == window2) & valid_mask)
            identity = (matches / valid_pos) * 100
            
            center_align_pos = i + window_size // 2
            
            if center_align_pos < align_length:
                seq1_center = seq1_pos_map[center_align_pos]
                seq2_center = seq2_pos_map[center_align_pos]
                
                if seq1_center >= 0 and seq2_center >= 0:
                    seq1_positions.append(seq1_center)
                    seq2_positions.append(seq2_center)
                    identities.append(identity)
                    gap_counts.append(gaps)
    
    return seq1_positions, seq2_positions, identities, gap_counts

def visualize_paralogs_heatmap(paralogs, output_dir, prefix, family_num=None, fit_cache=None):
    """Create chromosome visualization with identity-based heat colors
    Sequences ordered by sliding window similarity starting from master (highest fit score)"""
    n_seqs = len(paralogs)
    
    if n_seqs < 2:
        print("  Not enough paralogs for visualization")
        return
    
    print(f"\n=== Generating chromosome visualization ===")
    print(f"  Ordering by sliding window similarity...")
    
    if family_num is None:
        viz_dir = os.path.join(output_dir, "visualization_results")
    else:
        viz_dir = os.path.join(output_dir, f"visualization_family{family_num}")
    
    os.makedirs(viz_dir, exist_ok=True)
    
    if fit_cache is None:
        fit_cache = {}
        for seq in paralogs:
            calculate_fit_score(seq, fit_cache)
    
# Step 1: Find master (highest fit score)
    master = max(paralogs, key=lambda s: calculate_fit_score(s, fit_cache))
    paralogs_sorted = [master]
    remaining = [seq for seq in paralogs if seq.id != master.id]
    
    print(f"  Master sequence (highest fit): {master.id[:40]}")
    
    # Step 2: Iteratively add sequence with highest similarity to last added sequence
    while remaining:
        last_seq = paralogs_sorted[-1]
        
        # Calculate similarity of all remaining sequences to last added sequence
        similarities = []
        for seq in remaining:
            similarity = calculate_sliding_window_similarity(last_seq, seq)
            similarities.append((seq, similarity))
        
        # Add sequence with highest similarity
        best_match = max(similarities, key=lambda x: x[1])
        best_seq, best_similarity = best_match
        
        print(f"    Adding {best_seq.id[:40]} (similarity to prev: {best_similarity:.2f}%)")
        
        paralogs_sorted.append(best_seq)
        # Remove by comparing IDs instead of objects
        remaining = [seq for seq in remaining if seq.id != best_seq.id]
    
    # Calculate optimal x-offsets for each sequence to maximize vertical alignment
    x_offsets = [0]  # First sequence starts at 0
    
    print(f"  Calculating optimal horizontal offsets for vertical alignment...")
    
    for i in range(n_seqs - 1):
        seq1 = paralogs_sorted[i]
        seq2 = paralogs_sorted[i + 1]
        
        alignment = align_with_mafft(seq1, seq2)
        seq1_positions, seq2_positions, identities, gap_counts = calculate_window_identity_with_positions(
            alignment, window_size=75, step=1
        )
        
        if seq1_positions and seq2_positions:
            # Calculate median offset (seq1_pos - seq2_pos) for windows with high identity
            offsets = []
            for s1_pos, s2_pos, ident in zip(seq1_positions, seq2_positions, identities):
                if ident >= 70:  # Only use high-identity windows
                    offsets.append(s1_pos - s2_pos)
            
            if offsets:
                median_offset = int(np.median(offsets))
                optimal_x_offset = x_offsets[i] + median_offset
                print(f"    Seq {i+1} -> Seq {i+2}: offset = {optimal_x_offset}")
            else:
                optimal_x_offset = x_offsets[i]
                print(f"    Seq {i+1} -> Seq {i+2}: no high-identity windows, offset = {optimal_x_offset}")
        else:
            optimal_x_offset = x_offsets[i]
            print(f"    Seq {i+1} -> Seq {i+2}: no alignment data, offset = {optimal_x_offset}")
        
        x_offsets.append(optimal_x_offset)
    
    fig, ax = plt.subplots(figsize=(14, n_seqs * 2))
    y_positions = np.arange(n_seqs, 0, -1)
    
    max_len = max(len(seq.seq) + abs(offset) for seq, offset in zip(paralogs_sorted, x_offsets))
    
    # Draw sequences with x-offsets
    for i, (seq_record, y_pos, x_offset) in enumerate(zip(paralogs_sorted, y_positions, x_offsets)):
        seq_len = len(seq_record.seq)
        ax.plot([x_offset, x_offset + seq_len], [y_pos, y_pos], 'k-', linewidth=3, zorder=10)
        
        label = seq_record.id[:30]
        if i == 0:
            label += " (MASTER)"
        fit_score = calculate_fit_score(seq_record, fit_cache)
        ax.text(x_offset + seq_len + max_len * 0.02, y_pos, 
                f"{label} ({seq_len} bp, fit={fit_score:.0f})", 
                ha='left', va='center', fontsize=9)
    
    print(f"  Drawing connection lines...")
    
    # Draw connections between adjacent sequences
    for i in range(n_seqs - 1):
        seq1 = paralogs_sorted[i]
        seq2 = paralogs_sorted[i + 1]
        
        print(f"    Comparing paralog {i+1} to paralog {i+2}...")
        
        alignment = align_with_mafft(seq1, seq2)
        
        seq1_positions, seq2_positions, identities, gap_counts = calculate_window_identity_with_positions(
            alignment, window_size=75, step=1
        )
        
        print(f"      Drawing {len(identities)} connection lines...")
        
        # Draw lines with x-offsets applied
        for seq1_pos, seq2_pos, identity, gaps in zip(seq1_positions, seq2_positions, identities, gap_counts):
            color = get_identity_color(identity, gaps)
            if color:
                x1 = x_offsets[i] + seq1_pos
                x2 = x_offsets[i + 1] + seq2_pos
                ax.plot([x1, x2], [y_positions[i], y_positions[i+1]], 
                       color=color, alpha=0.6, linewidth=0.5, zorder=5)
    
    ax.set_xlim(-max_len * 0.05, max_len * 1.35)
    ax.set_ylim(0.5, n_seqs + 0.5)
    
    ax.set_yticks(y_positions)
    y_labels = [f"Paralog {i+1}" for i in range(n_seqs)]
    ax.set_yticklabels(y_labels)
    
    ax.set_xlabel('Position (bp)', fontname='Arial', fontsize=12)
    
    if family_num is None:
        title = f'{prefix} - Paralog Comparison - Identity Heat Map'
    else:
        title = f'{prefix} - Paralog Family {family_num} - Identity Heat Map'
    
    ax.set_title(title, fontname='Arial', fontsize=14, fontweight='bold')
    
    from matplotlib.patches import Patch
    legend_elements = [
        Patch(facecolor='#FF0000', label='100% identity'),
        Patch(facecolor='#FF6400', label='~95% (orange)'),
        Patch(facecolor='#FFC800', label='~90% (orange)'),
        Patch(facecolor='#00FF00', label='~85% (green)'),
        Patch(facecolor='#00FFC8', label='~80% (green)'),
        Patch(facecolor='#00FFFF', label='~75% (blue)'),
        Patch(facecolor='#0064FF', label='70% (blue)'),
        Patch(facecolor='#000000', label='≥10 gaps')
    ]
    ax.legend(handles=legend_elements, loc='upper right', fontsize=9, 
             title='Window Identity', title_fontsize=10)
    
    ax.grid(True, linestyle='--', alpha=0.3, axis='x')
    plt.tight_layout()
    
    if family_num is None:
        pdf_file = os.path.join(viz_dir, f"{prefix}_chromosome_visualization.pdf")
        png_file = os.path.join(viz_dir, f"{prefix}_chromosome_visualization.png")
    else:
        pdf_file = os.path.join(viz_dir, f"{prefix}_chromosome_visualization_family{family_num}.pdf")
        png_file = os.path.join(viz_dir, f"{prefix}_chromosome_visualization_family{family_num}.png")
    
    plt.savefig(pdf_file, format='pdf', dpi=300, bbox_inches='tight')
    plt.savefig(png_file, format='png', dpi=300, bbox_inches='tight')
    plt.close()
    
    print(f"  Saved visualization to {pdf_file} and {png_file}")

# def visualize_paralogs_heatmap_slanted(paralogs, output_dir, prefix, family_num=None, fit_cache=None):
#     """Create chromosome visualization with identity-based heat colors
#     Sequences drawn without horizontal shifting - connections shown as slanted lines"""
#     n_seqs = len(paralogs)
    
#     if n_seqs < 2:
#         print("  Not enough paralogs for visualization")
#         return
    
#     print(f"\n=== Generating slanted chromosome visualization ===")
#     print(f"  Sorting by fit score and aligning sequences...")
    
#     if family_num is None:
#         viz_dir = os.path.join(output_dir, "visualization_slanted")
#     else:
#         viz_dir = os.path.join(output_dir, f"visualization_slanted_family{family_num}")
    
#     os.makedirs(viz_dir, exist_ok=True)
    
#     if fit_cache is None:
#         fit_cache = {}
#         for seq in paralogs:
#             calculate_fit_score(seq, fit_cache)
    
#     paralogs_sorted = sorted(paralogs, key=lambda s: calculate_fit_score(s, fit_cache), reverse=True)
    
#     fig, ax = plt.subplots(figsize=(14, n_seqs * 2))
#     y_positions = np.arange(n_seqs, 0, -1)
    
#     max_len = max(len(seq.seq) for seq in paralogs_sorted)
    
#     # Draw sequences all starting at x=0
#     for i, (seq_record, y_pos) in enumerate(zip(paralogs_sorted, y_positions)):
#         seq_len = len(seq_record.seq)
#         ax.plot([0, seq_len], [y_pos, y_pos], 'k-', linewidth=3, zorder=10)
        
#         label = seq_record.id[:30]
#         if i == 0:
#             label += " (MASTER)"
#         fit_score = calculate_fit_score(seq_record, fit_cache)
#         ax.text(seq_len + max_len * 0.02, y_pos, 
#                 f"{label} ({seq_len} bp, fit={fit_score:.0f})", 
#                 ha='left', va='center', fontsize=9)
    
#     print(f"  Drawing slanted connection lines...")
    
#     # Draw connections between adjacent sequences - slanted lines
#     for i in range(n_seqs - 1):
#         seq1 = paralogs_sorted[i]
#         seq2 = paralogs_sorted[i + 1]
        
#         print(f"    Comparing paralog {i+1} to paralog {i+2}...")
        
#         alignment = align_with_mafft(seq1, seq2)
        
#         seq1_positions, seq2_positions, identities, gap_counts = calculate_window_identity_with_positions(
#             alignment, window_size=75, step=1
#         )
        
#         print(f"      Drawing {len(identities)} connection lines...")
        
#         # Draw slanted lines directly between sequence positions
#         for seq1_pos, seq2_pos, identity, gaps in zip(seq1_positions, seq2_positions, identities, gap_counts):
#             color = get_identity_color(identity, gaps)
#             if color:
#                 ax.plot([seq1_pos, seq2_pos], [y_positions[i], y_positions[i+1]], 
#                        color=color, alpha=0.6, linewidth=0.5, zorder=5)
    
#     ax.set_xlim(-max_len * 0.05, max_len * 1.35)
#     ax.set_ylim(0.5, n_seqs + 0.5)
    
#     ax.set_yticks(y_positions)
#     y_labels = [f"Paralog {i+1}" for i in range(n_seqs)]
#     ax.set_yticklabels(y_labels)
    
#     ax.set_xlabel('Position (bp)', fontname='Arial', fontsize=12)
    
#     if family_num is None:
#         title = f'{prefix} - Paralog Comparison - Identity Heat Map (Slanted)'
#     else:
#         title = f'{prefix} - Paralog Family {family_num} - Identity Heat Map (Slanted)'
    
#     ax.set_title(title, fontname='Arial', fontsize=14, fontweight='bold')
    
#     from matplotlib.patches import Patch
#     legend_elements = [
#         Patch(facecolor='#FF0000', label='100% identity'),
#         Patch(facecolor='#FF6400', label='~95% (orange)'),
#         Patch(facecolor='#FFC800', label='~90% (orange)'),
#         Patch(facecolor='#00FF00', label='~85% (green)'),
#         Patch(facecolor='#00FFC8', label='~80% (green)'),
#         Patch(facecolor='#00FFFF', label='~75% (blue)'),
#         Patch(facecolor='#0064FF', label='70% (blue)'),
#         Patch(facecolor='#000000', label='≥10 gaps')
#     ]
#     ax.legend(handles=legend_elements, loc='upper right', fontsize=9, 
#              title='Window Identity', title_fontsize=10)
    
#     ax.grid(True, linestyle='--', alpha=0.3, axis='x')
#     plt.tight_layout()
    
#     if family_num is None:
#         pdf_file = os.path.join(viz_dir, f"{prefix}_chromosome_visualization_slanted.pdf")
#         png_file = os.path.join(viz_dir, f"{prefix}_chromosome_visualization_slanted.png")
#     else:
#         pdf_file = os.path.join(viz_dir, f"{prefix}_chromosome_visualization_slanted_family{family_num}.pdf")
#         png_file = os.path.join(viz_dir, f"{prefix}_chromosome_visualization_slanted_family{family_num}.png")
    
#     plt.savefig(pdf_file, format='pdf', dpi=300, bbox_inches='tight')
#     plt.savefig(png_file, format='png', dpi=300, bbox_inches='tight')
#     plt.close()
    
#     print(f"  Saved slanted visualization to {pdf_file} and {png_file}")

def check_family_connection(family1_members, family2_members, min_consecutive_windows=10, identity_threshold=70.0):
    """Check if two families should be connected based on shared identity windows
    Returns True if any pair between families has 10+ consecutive windows with ≥70% identity"""
    
    for seq1 in family1_members:
        for seq2 in family2_members:
            alignment = align_with_mafft(seq1, seq2)
            
            seq1_positions, seq2_positions, identities, gap_counts = calculate_window_identity_with_positions(
                alignment, window_size=75, step=1
            )
            
            # Check for consecutive windows meeting threshold
            consecutive_count = 0
            max_consecutive = 0
            
            for identity in identities:
                if identity >= identity_threshold:
                    consecutive_count += 1
                    max_consecutive = max(max_consecutive, consecutive_count)
                else:
                    consecutive_count = 0
            
            if max_consecutive >= min_consecutive_windows:
                return True
    
    return False

def visualize_all_families(families, output_dir, prefix):
    """Create a single visualization showing all families stacked vertically
    Sequences ordered by sliding window similarity within and across families"""
    total_seqs = sum(len(family) for family in families.values())
    
    if total_seqs < 2:
        print("  Not enough paralogs for all-families visualization")
        return
    
    print(f"\n=== Generating All Families Visualization ===")
    print(f"  Total families: {len(families)}")
    print(f"  Total paralogs: {total_seqs}")
    
    viz_dir = os.path.join(output_dir, "visualization_results")
    os.makedirs(viz_dir, exist_ok=True)
    
    # Precompute fit scores
    fit_cache = {}
    all_paralogs_unordered = []
    
    for family_num in sorted(families.keys()):
        family_members = families[family_num]
        for seq in family_members:
            calculate_fit_score(seq, fit_cache)
            all_paralogs_unordered.append(seq)
    
    # Order all paralogs by sliding window similarity
    print(f"  Ordering all paralogs by sliding window similarity...")
    
    # Step 1: Find master (highest fit score across all families)
    master = max(all_paralogs_unordered, key=lambda s: calculate_fit_score(s, fit_cache))
    all_paralogs = [master]
    remaining = [seq for seq in all_paralogs_unordered if seq.id != master.id]
    
    print(f"  Master sequence (highest fit): {master.id[:40]}")
    
    # Step 2: Iteratively add sequence with highest similarity to last added sequence
    while remaining:
        last_seq = all_paralogs[-1]
        
        # Calculate similarity of all remaining sequences to last added sequence
        similarities = []
        for seq in remaining:
            similarity = calculate_sliding_window_similarity(last_seq, seq)
            similarities.append((seq, similarity))
        
        # Add sequence with highest similarity
        best_match = max(similarities, key=lambda x: x[1])
        best_seq, best_similarity = best_match
        
        print(f"    Adding {best_seq.id[:40]} (similarity to prev: {best_similarity:.2f}%)")
        
        all_paralogs.append(best_seq)
        remaining = [seq for seq in remaining if seq.id != best_seq.id]
    
    # Determine family boundaries in new ordering
    family_boundaries = []
    family_labels = {}
    
    for family_num in sorted(families.keys()):
        family_member_ids = {seq.id for seq in families[family_num]}
        for i, seq in enumerate(all_paralogs):
            if seq.id in family_member_ids:
                family_labels[i] = family_num
    
    n_seqs = len(all_paralogs)
    
    # Calculate optimal x-offsets
    x_offsets = [0]
    
    print(f"  Calculating optimal horizontal offsets for vertical alignment...")
    
    for i in range(n_seqs - 1):
        seq1 = all_paralogs[i]
        seq2 = all_paralogs[i + 1]
        
        alignment = align_with_mafft(seq1, seq2)
        seq1_positions, seq2_positions, identities, gap_counts = calculate_window_identity_with_positions(
            alignment, window_size=75, step=1
        )
        
        if seq1_positions and seq2_positions:
            offsets = []
            for s1_pos, s2_pos, ident in zip(seq1_positions, seq2_positions, identities):
                if ident >= 70:
                    offsets.append(s1_pos - s2_pos)
            
            if offsets:
                median_offset = int(np.median(offsets))
                optimal_x_offset = x_offsets[i] + median_offset
            else:
                optimal_x_offset = x_offsets[i]
        else:
            optimal_x_offset = x_offsets[i]
        
        x_offsets.append(optimal_x_offset)
    
    fig, ax = plt.subplots(figsize=(14, max(10, n_seqs * 1.5)))
    y_positions = np.arange(n_seqs, 0, -1)
    
    max_len = max(len(seq.seq) + abs(offset) for seq, offset in zip(all_paralogs, x_offsets))
    
    # Draw sequences with x-offsets
    for i, (seq_record, y_pos, x_offset) in enumerate(zip(all_paralogs, y_positions, x_offsets)):
        seq_len = len(seq_record.seq)
        
        family_num = family_labels.get(i, 0)
        is_master = (i == 0)
        
        ax.plot([x_offset, x_offset + seq_len], [y_pos, y_pos], 'k-', linewidth=3, zorder=10)
        
        label = seq_record.id[:30]
        if is_master:
            label += f" (MASTER, Family {family_num})"
        else:
            label += f" (Family {family_num})"
        
        fit_score = calculate_fit_score(seq_record, fit_cache)
        ax.text(x_offset + seq_len + max_len * 0.02, y_pos, 
                f"{label} ({seq_len} bp, fit={fit_score:.0f})", 
                ha='left', va='center', fontsize=8)
    
    print(f"  Drawing connection lines...")
    
    # Draw connections with x-offsets
    for i in range(n_seqs - 1):
        seq1 = all_paralogs[i]
        seq2 = all_paralogs[i + 1]
        
        alignment = align_with_mafft(seq1, seq2)
        
        seq1_positions, seq2_positions, identities, gap_counts = calculate_window_identity_with_positions(
            alignment, window_size=75, step=1
        )
        
        for seq1_pos, seq2_pos, identity, gaps in zip(seq1_positions, seq2_positions, identities, gap_counts):
            color = get_identity_color(identity, gaps)
            if color:
                x1 = x_offsets[i] + seq1_pos
                x2 = x_offsets[i + 1] + seq2_pos
                ax.plot([x1, x2], [y_positions[i], y_positions[i+1]], 
                       color=color, alpha=0.6, linewidth=0.5, zorder=5)
    
    ax.set_xlim(-max_len * 0.05, max_len * 1.35)
    ax.set_ylim(0.5, n_seqs + 0.5)
    
    ax.set_yticks(y_positions)
    y_labels = [f"Paralog {i+1}" for i in range(n_seqs)]
    ax.set_yticklabels(y_labels)
    
    ax.set_xlabel('Position (bp)', fontname='Arial', fontsize=12)
    ax.set_title(f'{prefix} - All Paralog Families - Complete Comparison', 
                 fontname='Arial', fontsize=14, fontweight='bold')

    from matplotlib.patches import Patch
    legend_elements = [
        Patch(facecolor='#FF0000', label='100% identity'),
        Patch(facecolor='#FFA500', label='~90%'),
        Patch(facecolor='#FFFF00', label='~80%'),
        Patch(facecolor='#00FF00', label='~75%'),
        Patch(facecolor='#0000FF', label='70% identity'),
        Patch(facecolor='#000000', label='≥10 gaps')
    ]
    ax.legend(handles=legend_elements, loc='upper right', fontsize=9, 
             title='Window Identity', title_fontsize=10)
    
    ax.grid(True, linestyle='--', alpha=0.3, axis='x')
    plt.tight_layout()
    
    pdf_file = os.path.join(viz_dir, f"{prefix}_all_families_visualization.pdf")
    png_file = os.path.join(viz_dir, f"{prefix}_all_families_visualization.png")
    
    plt.savefig(pdf_file, format='pdf', dpi=300, bbox_inches='tight')
    plt.savefig(png_file, format='png', dpi=300, bbox_inches='tight')
    plt.close()
    
    print(f"  Saved all-families visualization to {pdf_file} and {png_file}")

    
def process_fasta_file(fasta_file, output_base_dir, og_file_counts, summary_data):
    """Process a single FASTA file and collect statistics"""
    print(f"\n{'='*70}")
    print(f"Processing: {fasta_file}")
    print(f"{'='*70}")
    
    fasta_name = os.path.basename(fasta_file)
    prefix = os.path.splitext(fasta_name)[0]
    og_name = extract_og_name(fasta_name)
    subclade = prefix
    
    # Initialize statistics dictionary
    stats = {
        'OG_name': og_name,
        'OG_subclade': subclade,
        'num_starting_sequences': 0,
        'num_good_length_sequences': 0,
        'num_bad_length_sequences': 0,
        'num_alleles': 0,
        'num_families': 0,
        'num_paralogs_total': 0,
        'num_paralogs_100percent_identity': 0,
        'max_paralog_length_bp': '',
        'min_paralog_length_bp': '',
        'mean_paralog_length_bp': ''
    }
    
    # If multiple files for this OG, create subfolder
    if og_file_counts[og_name] > 1:
        og_output_dir = os.path.join(output_base_dir, og_name, prefix)
    else:
        og_output_dir = os.path.join(output_base_dir, og_name)
    
    os.makedirs(og_output_dir, exist_ok=True)
    print(f"Created output directory: {og_output_dir}")
    
    sequences = list(SeqIO.parse(fasta_file, "fasta"))
    stats['num_starting_sequences'] = len(sequences)
    print(f"Loaded {len(sequences)} sequences")
    
    # Handle single sequence case
    if len(sequences) == 1:
        print("Single sequence file - skipping analysis")
        organize_visualizations(og_output_dir, og_name, subclade, False, 1, output_base_dir)
        summary_data.append(stats)
        return
    
    if len(sequences) < 2:
        print("Error: Need at least 2 sequences")
        summary_data.append(stats)
        return
    
    print("\n=== Step 1: Filtering by length ===")
    good_sequences = filter_by_length_iterative(sequences, og_output_dir, prefix)
    
    stats['num_good_length_sequences'] = len(good_sequences)
    stats['num_bad_length_sequences'] = len(sequences) - len(good_sequences)
    
    if len(good_sequences) < 2:
        print("Error: Not enough good length sequences")
        organize_visualizations(og_output_dir, og_name, subclade, False, len(sequences), output_base_dir)
        summary_data.append(stats)
        return
    
    print("\n=== Steps 2 & 3: Identifying paralogs ===")
    paralogs = run_iterative_analysis(good_sequences, og_output_dir, prefix)
    
    # Count alleles
    allelesplus_file = os.path.join(og_output_dir, f"{prefix}_allelesplus.fasta")
    if os.path.exists(allelesplus_file):
        alleles = list(SeqIO.parse(allelesplus_file, "fasta"))
        stats['num_alleles'] = len(alleles)
    
    if len(paralogs) < 1:
        print("No paralogs found")
        organize_visualizations(og_output_dir, og_name, subclade, False, len(sequences), output_base_dir)
        summary_data.append(stats)
        return
    
    stats['num_paralogs_total'] = len(paralogs)
    
    # Calculate paralog length statistics
    paralog_lengths = [len(p.seq) for p in paralogs]
    stats['max_paralog_length_bp'] = max(paralog_lengths)
    stats['min_paralog_length_bp'] = min(paralog_lengths)
    stats['mean_paralog_length_bp'] = round(np.mean(paralog_lengths), 1)
    
    families = group_paralogs_into_families(paralogs, og_output_dir, prefix)
    stats['num_families'] = len(families)
    
    # Count paralogs with perfect identity windows
    stats['num_paralogs_100percent_identity'] = count_paralogs_with_perfect_windows(families)
    
    # Precompute fit cache for visualization
    fit_cache = {}
    for seq in paralogs:
        calculate_fit_score(seq, fit_cache)

    for family_num, family_members in families.items():
        print(f"\n=== Processing Family {family_num} ({len(family_members)} members) ===")
        if len(family_members) >= 2:
            plot_pairwise_divergence(family_members, og_output_dir, prefix, family_num)
            visualize_paralogs_heatmap(family_members, og_output_dir, prefix, family_num, fit_cache)
        else:
            print(f"  Single-member family - skipping pairwise comparisons")

    print(f"\n=== Checking for all-families visualization ===")
    print(f"  Number of families: {len(families)}")
    total_members = sum(len(members) for members in families.values())
    print(f"  Total members across all families: {total_members}")
    
    if len(families) > 0 and total_members >= 2:
        print(f"  Creating all-families visualization...")
        visualize_all_families(families, og_output_dir, prefix)
    else:
        print(f"  Skipping all-families visualization (need at least 2 total paralogs)")
    
    # Organize visualizations
    has_paralogs = len(paralogs) > 1
    organize_visualizations(og_output_dir, og_name, subclade, has_paralogs, len(sequences), output_base_dir)
    
    summary_data.append(stats)

def create_summary_spreadsheet(summary_data, output_base_dir):
    """Create summary spreadsheet with analysis statistics"""
    csv_file = os.path.join(output_base_dir, "analysis_summary.csv")
    
    fieldnames = [
        'OG_name',
        'OG_subclade',
        'num_starting_sequences',
        'num_good_length_sequences',
        'num_bad_length_sequences',
        'num_alleles',
        'num_families',
        'num_paralogs_total',
        'num_paralogs_100percent_identity',
        'max_paralog_length_bp',
        'min_paralog_length_bp',
        'mean_paralog_length_bp'
    ]
    
    with open(csv_file, 'w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        
        for row in summary_data:
            writer.writerow(row)
    
    print(f"\nCreated summary spreadsheet: {csv_file}")
    return csv_file

def count_paralogs_with_perfect_windows(families, min_consecutive=10):
    """Count paralogs that share at least 10 consecutive windows with 100% identity"""
    if not families or len(families) == 0:
        return 0
    
    perfect_pairs = set()
    
    for family_members in families.values():
        if len(family_members) < 2:
            continue
            
        for i in range(len(family_members)):
            for j in range(i + 1, len(family_members)):
                seq1 = family_members[i]
                seq2 = family_members[j]
                
                alignment = align_with_mafft(seq1, seq2)
                seq1_positions, seq2_positions, identities, gap_counts = calculate_window_identity_with_positions(
                    alignment, window_size=75, step=1
                )
                
                # Check for consecutive 100% identity windows
                consecutive_count = 0
                max_consecutive = 0
                
                for identity in identities:
                    if identity >= 99.99:  # Effectively 100%
                        consecutive_count += 1
                        max_consecutive = max(max_consecutive, consecutive_count)
                    else:
                        consecutive_count = 0
                
                if max_consecutive >= min_consecutive:
                    perfect_pairs.add(seq1.id)
                    perfect_pairs.add(seq2.id)
    
    return len(perfect_pairs)

def organize_visualizations(og_output_dir, og_name, subclade, has_paralogs, num_sequences, output_base_dir):
    """Organize visualizations into singles and paralogs folders"""
    viz_base = os.path.join(output_base_dir, "visualizations")
    singles_dir = os.path.join(viz_base, "singles")
    paralogs_dir = os.path.join(viz_base, "paralogs")
    
    os.makedirs(singles_dir, exist_ok=True)
    os.makedirs(paralogs_dir, exist_ok=True)
    
    if num_sequences == 1 or not has_paralogs:
        # Add to singles list
        singles_list = os.path.join(singles_dir, "single_sequence_references.txt")
        with open(singles_list, 'a') as f:
            f.write(f"{subclade}\n")
    else:
        # Copy all_families visualization if it exists
        all_fam_pdf = os.path.join(og_output_dir, "visualization_results", 
                                    f"{subclade}_all_families_visualization.pdf")
        if os.path.exists(all_fam_pdf):
            import shutil
            dest = os.path.join(paralogs_dir, f"{subclade}_all_families_visualization.pdf")
            shutil.copy2(all_fam_pdf, dest)

def calculate_sliding_window_similarity(seq1, seq2, identity_threshold=70.0):
    """Calculate average identity across windows with ≥70% identity
    Returns the sliding window similarity score"""
    alignment = align_with_mafft(seq1, seq2)
    seq1_positions, seq2_positions, identities, gap_counts = calculate_window_identity_with_positions(
        alignment, window_size=75, step=1
    )
    
    if not identities:
        return 0.0
    
    # Filter windows with ≥70% identity
    high_identity_windows = [ident for ident in identities if ident >= identity_threshold]
    
    if not high_identity_windows:
        return 0.0
    
    # Calculate average
    similarity_score = sum(high_identity_windows) / len(high_identity_windows)
    
    return similarity_score

def main():
    args = parse_arguments()
    
    try:
        subprocess.run(['mafft', '--version'], 
                      stdout=subprocess.DEVNULL, 
                      stderr=subprocess.DEVNULL, 
                      check=True)
    except (subprocess.CalledProcessError, FileNotFoundError):
        print("Error: MAFFT is not installed or not in PATH")
        print("Please install MAFFT: https://mafft.cbrc.jp/alignment/software/")
        return
    
    if not os.path.isdir(args.input):
        print(f"Error: {args.input} is not a directory")
        return
    
    input_dir = os.path.abspath(args.input)
    parent_dir = os.path.dirname(input_dir)
    output_base_dir = os.path.join(parent_dir, 'output')
    
    os.makedirs(output_base_dir, exist_ok=True)
    print(f"\nCreated output directory: {output_base_dir}")
    
    fasta_files = []
    for file in os.listdir(args.input):
        if file.endswith(('.fasta', '.fa', '.fna')):
            fasta_files.append(os.path.join(args.input, file))
    
    if not fasta_files:
        print(f"No FASTA files found in {args.input}")
        return
    
    print(f"\nFound {len(fasta_files)} FASTA file(s) to process")
    
    # Count files per OG
    og_file_counts = defaultdict(int)
    for fasta_file in fasta_files:
        og_name = extract_og_name(fasta_file)
        og_file_counts[og_name] += 1
    
    # Initialize summary data collection
    summary_data = []
    
    # Clear singles list if it exists
    singles_list = os.path.join(output_base_dir, "visualizations", "singles", "single_sequence_references.txt")
    if os.path.exists(singles_list):
        os.remove(singles_list)
    
    for fasta_file in fasta_files:
        try:
            process_fasta_file(fasta_file, output_base_dir, og_file_counts, summary_data)
        except Exception as e:
            print(f"\nError processing {fasta_file}: {e}")
            import traceback
            traceback.print_exc()
    
    # Create summary spreadsheet
    create_summary_spreadsheet(summary_data, output_base_dir)
    
    print(f"\n{'='*70}")
    print("Analysis complete!")
    print(f"{'='*70}")


if __name__ == "__main__":
    main()


