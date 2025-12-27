#!/usr/bin/env python3
"""
UniProt Phylogeny Demo Application
===================================
An educational bioinformatics tool for learning sequence analysis and phylogeny.

This script demonstrates how to:
1. Download protein sequences from UniProt using accession numbers
2. Perform multiple sequence alignment
3. Basic phylogenetic analysis

Perfect for biologists learning Python and bioinformatics!

Author: Educational Demo
Date: 2025
"""

import os
import sys
from Bio import SeqIO, Align, Phylo
from Bio.Align import MultipleSeqAlignment
from Bio.Phylo.TreeConstruction import DistanceCalculator, DistanceTreeConstructor
import urllib.request
import urllib.error
from typing import List, Dict, Tuple
import numpy as np

# ============================================================================
# CONSTANTS AND CONFIGURATION
# ============================================================================

# UniProt API URL for downloading sequences
UNIPROT_API_BASE = "https://rest.uniprot.org/uniprotkb/"

# Directory for storing downloaded sequences
DATA_DIR = "../data"
RESULTS_DIR = "../results"

# Create directories if they don't exist
os.makedirs(DATA_DIR, exist_ok=True)
os.makedirs(RESULTS_DIR, exist_ok=True)


# ============================================================================
# FUNCTION 1: Download sequence from UniProt
# ============================================================================

def download_uniprot_sequence(accession: str) -> dict:
    """
    Download a protein sequence from UniProt using its accession number.

    What is UniProt?
    ----------------
    UniProt (Universal Protein Resource) is a comprehensive database of
    protein sequences and functional information. Each protein has a unique
    accession number (like P12345).

    Parameters:
    -----------
    accession : str
        UniProt accession number (e.g., 'P0C6X7' for Zika virus polyprotein)

    Returns:
    --------
    dict : Dictionary containing sequence information
        - 'id': UniProt accession
        - 'name': Protein name
        - 'sequence': Amino acid sequence
        - 'organism': Source organism
        - 'length': Sequence length

    Example:
    --------
    >>> seq_info = download_uniprot_sequence('P0C6X7')
    >>> print(seq_info['name'])
    """

    print(f"\n[Downloading] {accession} from UniProt...")

    # Construct the URL for downloading FASTA format
    # FASTA is a text-based format for representing nucleotide or amino acid sequences
    url = f"{UNIPROT_API_BASE}{accession}.fasta"

    try:
        # Download the sequence using urllib
        with urllib.request.urlopen(url) as response:
            fasta_data = response.read().decode('utf-8')

        # Parse the FASTA data
        # The first line (header) starts with '>' and contains metadata
        # Subsequent lines contain the sequence
        lines = fasta_data.strip().split('\n')
        header = lines[0]  # First line is the header
        sequence = ''.join(lines[1:])  # Rest is the sequence

        # Parse header information
        # UniProt FASTA headers look like: >sp|P0C6X7|POLG_ZIKV Genome polyprotein
        header_parts = header.split('|')
        if len(header_parts) >= 3:
            db_type = header_parts[0].replace('>', '')  # 'sp' = SwissProt
            acc = header_parts[1]  # Accession number
            description = header_parts[2]  # Protein description
        else:
            acc = accession
            description = header.replace('>', '')

        # Parse organism from description (if available)
        organism = "Unknown"
        if 'OS=' in fasta_data:
            try:
                organism = fasta_data.split('OS=')[1].split('OX=')[0].strip()
            except:
                pass

        seq_info = {
            'id': acc,
            'name': description.split(' ')[0] if description else acc,
            'description': description,
            'sequence': sequence,
            'organism': organism,
            'length': len(sequence)
        }

        print(f"  ✓ Downloaded: {seq_info['description'][:60]}...")
        print(f"  ✓ Length: {seq_info['length']} amino acids")
        print(f"  ✓ First 50 residues: {sequence[:50]}...")

        return seq_info

    except urllib.error.HTTPError as e:
        if e.code == 404:
            print(f"  ✗ ERROR: Accession '{accession}' not found in UniProt")
            print(f"    Make sure the accession number is correct.")
        else:
            print(f"  ✗ HTTP Error {e.code}: {e.reason}")
        return None

    except Exception as e:
        print(f"  ✗ Error downloading {accession}: {e}")
        return None


# ============================================================================
# FUNCTION 1B: Trim sequences at specific motifs
# ============================================================================

def trim_sequence(seq_info: dict, motif: str, keep_motif: bool = True) -> dict:
    """
    Trim a sequence after a specific amino acid motif.

    Why Trim Sequences?
    -------------------
    Sometimes downloaded sequences include extra regions that shouldn't be
    compared (like different protein domains, or concatenated polyproteins).
    Trimming ensures we're comparing equivalent regions.

    Parameters:
    -----------
    seq_info : dict
        Sequence dictionary from download_uniprot_sequence()
    motif : str
        Amino acid sequence to search for (e.g., "GSVGFN")
    keep_motif : bool
        If True, keep the motif; if False, cut before the motif

    Returns:
    --------
    dict : Modified sequence dictionary with trimmed sequence
    """

    sequence = seq_info['sequence']

    # Find the motif
    pos = sequence.find(motif)

    if pos == -1:
        print(f"  ⚠ Warning: Motif '{motif}' not found in {seq_info['id']}")
        return seq_info

    # Trim the sequence
    if keep_motif:
        trimmed_seq = sequence[:pos + len(motif)]
    else:
        trimmed_seq = sequence[:pos]

    original_length = len(sequence)
    new_length = len(trimmed_seq)

    print(f"  ✂ Trimmed {seq_info['id']} at motif '{motif}'")
    print(f"    Original length: {original_length} aa")
    print(f"    Trimmed length: {new_length} aa")
    print(f"    Removed: {original_length - new_length} aa")

    # Update the sequence info
    seq_info['sequence'] = trimmed_seq
    seq_info['length'] = new_length
    seq_info['trimmed'] = True
    seq_info['trim_motif'] = motif

    return seq_info


# ============================================================================
# FUNCTION 2: Align sequences using Biopython's built-in aligner
# ============================================================================

def align_sequences_pairwise(sequences: List[dict]) -> None:
    """
    Perform pairwise sequence alignment to compare sequences.

    What is Sequence Alignment?
    ---------------------------
    Sequence alignment is the process of arranging sequences to identify
    regions of similarity. These similarities may indicate functional,
    structural, or evolutionary relationships.

    Types of alignment:
    - Pairwise: Comparing two sequences
    - Multiple: Comparing three or more sequences

    This function performs simple pairwise alignments for demonstration.
    For production use, you'd want to use MUSCLE, MAFFT, or Clustal Omega.

    Parameters:
    -----------
    sequences : List[dict]
        List of sequence dictionaries from download_uniprot_sequence()
    """

    if len(sequences) < 2:
        print("\n[Alignment] Need at least 2 sequences for alignment")
        return

    print("\n" + "=" * 70)
    print("PAIRWISE SEQUENCE ALIGNMENT")
    print("=" * 70)
    print("\nComparing sequences to find similarities...")

    # Use Biopython's PairwiseAligner
    # This aligner uses dynamic programming (Smith-Waterman or Needleman-Wunsch)
    aligner = Align.PairwiseAligner()

    # Set alignment parameters
    # match_score: reward for matching residues
    # mismatch_score: penalty for mismatches
    # gap penalties: cost of introducing gaps in alignment
    aligner.mode = 'global'  # Global alignment (Needleman-Wunsch)
    aligner.match_score = 2
    aligner.mismatch_score = -1
    aligner.open_gap_score = -2
    aligner.extend_gap_score = -0.5

    print(f"\nAlignment parameters:")
    print(f"  Mode: {aligner.mode}")
    print(f"  Match score: {aligner.match_score}")
    print(f"  Mismatch score: {aligner.mismatch_score}")

    # Compare first sequence with all others
    reference = sequences[0]
    print(f"\nUsing '{reference['id']}' as reference sequence")
    print(f"\nPairwise comparisons:")
    print("-" * 70)

    for i, seq in enumerate(sequences[1:], start=1):
        print(f"\n[{i}] Comparing: {reference['id']} vs {seq['id']}")

        # Perform alignment
        alignments = aligner.align(reference['sequence'], seq['sequence'])

        # Get the best alignment (first one)
        best_alignment = alignments[0]
        score = best_alignment.score

        # Calculate percent identity
        # This is the percentage of identical residues in the alignment
        aligned_ref = str(best_alignment[0])
        aligned_seq = str(best_alignment[1])

        matches = sum(1 for a, b in zip(aligned_ref, aligned_seq) if a == b)
        alignment_length = len(aligned_ref)
        percent_identity = (matches / alignment_length) * 100

        print(f"  Alignment score: {score:.1f}")
        print(f"  Percent identity: {percent_identity:.1f}%")
        print(f"  Alignment length: {alignment_length} positions")
        print(f"  Identical residues: {matches}/{alignment_length}")

        # Show a snippet of the alignment
        print(f"\n  Alignment preview (first 60 positions):")
        print(f"  {reference['id'][:8]:8s} {aligned_ref[:60]}")

        # Create match line showing matches (|) and mismatches (.)
        match_line = ''.join('|' if a == b else '.' for a, b in zip(aligned_ref[:60], aligned_seq[:60]))
        print(f"  {'':8s} {match_line}")
        print(f"  {seq['id'][:8]:8s} {aligned_seq[:60]}")


# ============================================================================
# FUNCTION 2B: Calculate pairwise sequence identity matrix
# ============================================================================

def calculate_identity_matrix(sequences: List[dict], output_file: str = None) -> np.ndarray:
    """
    Calculate pairwise sequence identity scores for all sequences.

    What is Sequence Identity?
    ---------------------------
    Sequence identity is the percentage of identical residues between two
    aligned sequences. It's a simple but useful measure of similarity.

    - 100% identity = sequences are identical
    - 0% identity = no positions match
    - Typical values for related proteins: 30-90%
    - Below 30% = may indicate distant relationship or no relationship

    This function creates an identity matrix showing all pairwise comparisons.

    Parameters:
    -----------
    sequences : List[dict]
        List of sequence dictionaries from download_uniprot_sequence()
    output_file : str, optional
        Path to save identity matrix as CSV

    Returns:
    --------
    np.ndarray : Matrix of pairwise identity scores (0-100%)
    """

    if len(sequences) < 2:
        print("\n[Identity Matrix] Need at least 2 sequences")
        return None

    print("\n" + "=" * 70)
    print("PAIRWISE SEQUENCE IDENTITY MATRIX")
    print("=" * 70)
    print(f"\nCalculating identity scores for {len(sequences)} sequences...")

    n = len(sequences)
    identity_matrix = np.zeros((n, n))
    seq_ids = [seq['id'] for seq in sequences]

    # Use Biopython's PairwiseAligner
    aligner = Align.PairwiseAligner()
    aligner.mode = 'global'
    aligner.match_score = 1
    aligner.mismatch_score = 0
    aligner.open_gap_score = -1
    aligner.extend_gap_score = -0.5

    # Calculate all pairwise identities
    print("\nCalculating pairwise identities...")
    for i in range(n):
        for j in range(i, n):
            if i == j:
                # Identity with itself is 100%
                identity_matrix[i][j] = 100.0
            else:
                # Align the two sequences
                seq1 = sequences[i]['sequence']
                seq2 = sequences[j]['sequence']

                alignments = aligner.align(seq1, seq2)
                best_alignment = alignments[0]

                # Calculate percent identity
                aligned_seq1 = str(best_alignment[0])
                aligned_seq2 = str(best_alignment[1])

                matches = sum(1 for a, b in zip(aligned_seq1, aligned_seq2) if a == b and a != '-')
                alignment_length = len(aligned_seq1)

                # Calculate identity based on alignment length
                percent_identity = (matches / alignment_length) * 100

                identity_matrix[i][j] = percent_identity
                identity_matrix[j][i] = percent_identity  # Matrix is symmetric

                print(f"  ✓ {seq_ids[i]} vs {seq_ids[j]}: {percent_identity:.2f}%")

    # Display the matrix
    print("\n" + "=" * 70)
    print("IDENTITY MATRIX (% Identity)")
    print("=" * 70)
    print("\n" + " " * 12, end='')
    for seq_id in seq_ids:
        print(f"{seq_id[:10]:>10s}", end='  ')
    print()
    print("  " + "-" * (12 * (n + 1)))

    for i, seq_id in enumerate(seq_ids):
        print(f"  {seq_id[:10]:10s}", end='  ')
        for j in range(n):
            print(f"{identity_matrix[i][j]:10.2f}", end='  ')
        print()

    # Save to file if requested
    if output_file:
        # Save as CSV
        with open(output_file, 'w') as f:
            # Header
            f.write('Sequence,' + ','.join(seq_ids) + '\n')
            # Data rows
            for i, seq_id in enumerate(seq_ids):
                f.write(seq_id + ',' + ','.join(f'{identity_matrix[i][j]:.2f}' for j in range(n)) + '\n')

        print(f"\n✓ Identity matrix saved to: {output_file}")

        # Try to create a heatmap visualization
        try:
            import matplotlib
            matplotlib.use('Agg')
            import matplotlib.pyplot as plt

            fig, ax = plt.subplots(figsize=(10, 8))

            # Create heatmap
            im = ax.imshow(identity_matrix, cmap='YlOrRd', aspect='auto', vmin=0, vmax=100)

            # Set ticks and labels
            ax.set_xticks(np.arange(n))
            ax.set_yticks(np.arange(n))
            ax.set_xticklabels(seq_ids)
            ax.set_yticklabels(seq_ids)

            # Rotate x labels
            plt.setp(ax.get_xticklabels(), rotation=45, ha='right', rotation_mode='anchor')

            # Add colorbar
            cbar = plt.colorbar(im, ax=ax)
            cbar.set_label('Sequence Identity (%)', rotation=270, labelpad=20)

            # Add values to cells
            for i in range(n):
                for j in range(n):
                    text = ax.text(j, i, f'{identity_matrix[i][j]:.1f}',
                                   ha='center', va='center', color='black', fontsize=9)

            ax.set_title('Pairwise Sequence Identity Matrix', fontsize=14, fontweight='bold', pad=20)
            plt.tight_layout()

            plot_file = output_file.replace('.csv', '.png')
            plt.savefig(plot_file, dpi=300, bbox_inches='tight')
            plt.close()

            print(f"✓ Identity heatmap saved to: {plot_file}")

        except ImportError:
            print("  (matplotlib not available for heatmap visualization)")

    return identity_matrix


# ============================================================================
# FUNCTION 3: Simple multiple sequence alignment (MSA)
# ============================================================================

def create_multiple_alignment(sequences: List[dict], output_file: str = None) -> MultipleSeqAlignment:
    """
    Create a simple multiple sequence alignment.

    What is Multiple Sequence Alignment (MSA)?
    ------------------------------------------
    MSA is the alignment of three or more biological sequences (DNA, RNA, or protein).
    It's crucial for:
    - Identifying conserved regions (important for function)
    - Detecting variable regions (important for specificity)
    - Building phylogenetic trees
    - Predicting protein structure

    Note: This is a simplified demo. For real research, use:
    - MUSCLE (fast and accurate)
    - MAFFT (very fast, good for large datasets)
    - Clustal Omega (traditional, widely used)

    Parameters:
    -----------
    sequences : List[dict]
        List of sequence dictionaries
    output_file : str, optional
        Path to save alignment in FASTA format

    Returns:
    --------
    MultipleSeqAlignment : Biopython alignment object
    """

    print("\n" + "=" * 70)
    print("MULTIPLE SEQUENCE ALIGNMENT")
    print("=" * 70)

    if len(sequences) < 2:
        print("\n[Error] Need at least 2 sequences for alignment")
        return None

    print(f"\nAligning {len(sequences)} sequences...")
    print("\nNOTE: This demo uses simple pairwise progressive alignment.")
    print("For publication-quality MSA, use MUSCLE, MAFFT, or Clustal Omega.\n")

    # Convert sequences to Biopython SeqRecord objects
    from Bio.Seq import Seq
    from Bio.SeqRecord import SeqRecord

    seq_records = []
    for seq in sequences:
        record = SeqRecord(
            Seq(seq['sequence']),
            id=seq['id'],
            description=seq['description']
        )
        seq_records.append(record)

    # For demonstration, we'll create a simple "alignment"
    # In reality, you'd use external tools like MUSCLE
    print("Creating alignment...")

    # Find the longest sequence to determine alignment length
    max_length = max(len(s['sequence']) for s in sequences)

    # Pad sequences with gaps to make them equal length
    # This is a VERY simplistic approach - real MSA tools use sophisticated algorithms
    aligned_records = []
    for record in seq_records:
        # Add gaps (-) at the end to make all sequences equal length
        padded_seq = str(record.seq).ljust(max_length, '-')
        aligned_record = SeqRecord(
            Seq(padded_seq),
            id=record.id,
            description=record.description
        )
        aligned_records.append(aligned_record)
        print(f"  ✓ {record.id}: {len(record.seq)} → {len(padded_seq)} positions")

    # Create MultipleSeqAlignment object
    alignment = MultipleSeqAlignment(aligned_records)

    # Save alignment if output file specified
    if output_file:
        SeqIO.write(alignment, output_file, "fasta")
        print(f"\n✓ Alignment saved to: {output_file}")

    # Display alignment statistics
    print(f"\nAlignment statistics:")
    print(f"  Number of sequences: {len(alignment)}")
    print(f"  Alignment length: {alignment.get_alignment_length()} positions")

    # Calculate conservation
    # Count how many sequences have the same amino acid at each position
    print(f"\nConservation analysis (first 10 positions):")
    print(f"  Position | Residues | Conservation")
    print(f"  " + "-" * 40)

    for i in range(min(10, alignment.get_alignment_length())):
        column = alignment[:, i]
        most_common = max(set(column), key=column.count)
        conservation = (column.count(most_common) / len(sequences)) * 100
        print(f"  {i+1:8d} | {column:8s} | {conservation:5.1f}%")

    return alignment


# ============================================================================
# FUNCTION 3B: Visualize and export MSA
# ============================================================================

def visualize_msa(alignment: MultipleSeqAlignment, output_prefix: str = None):
    """
    Create visualizations and detailed output for Multiple Sequence Alignment.

    This function generates:
    1. Text-based alignment view with conservation markers
    2. Alignment statistics and conservation plot
    3. Multiple export formats (FASTA, Clustal, text)

    Parameters:
    -----------
    alignment : MultipleSeqAlignment
        The alignment object from create_multiple_alignment()
    output_prefix : str, optional
        Path prefix for output files (without extension)
    """

    if alignment is None or len(alignment) == 0:
        print("\n[Error] No alignment to visualize")
        return

    print("\n" + "=" * 70)
    print("MSA VISUALIZATION AND EXPORT")
    print("=" * 70)

    aln_length = alignment.get_alignment_length()
    num_seqs = len(alignment)

    # Extract sequence IDs
    seq_ids = [record.id for record in alignment]

    print(f"\nGenerating MSA outputs...")
    print(f"  Sequences: {num_seqs}")
    print(f"  Alignment length: {aln_length} positions")

    # ========================================================================
    # 1. Calculate conservation scores for all positions
    # ========================================================================
    print("\n[1] Calculating conservation scores...")

    conservation_scores = []
    for i in range(aln_length):
        column = alignment[:, i]
        # Count non-gap characters
        non_gaps = [c for c in column if c != '-']
        if len(non_gaps) > 0:
            most_common = max(set(non_gaps), key=non_gaps.count)
            conservation = (non_gaps.count(most_common) / len(non_gaps)) * 100
        else:
            conservation = 0
        conservation_scores.append(conservation)

    avg_conservation = np.mean(conservation_scores)
    print(f"  ✓ Average conservation: {avg_conservation:.1f}%")

    # ========================================================================
    # 2. Create text-based alignment view
    # ========================================================================
    print("\n[2] Creating alignment text view...")

    if output_prefix:
        text_file = output_prefix + "_alignment_view.txt"
        with open(text_file, 'w') as f:
            f.write("=" * 80 + "\n")
            f.write("MULTIPLE SEQUENCE ALIGNMENT - Detailed View\n")
            f.write("=" * 80 + "\n\n")

            f.write(f"Number of sequences: {num_seqs}\n")
            f.write(f"Alignment length: {aln_length} positions\n")
            f.write(f"Average conservation: {avg_conservation:.1f}%\n\n")

            # Display alignment in blocks of 60 characters
            block_size = 60
            for start in range(0, aln_length, block_size):
                end = min(start + block_size, aln_length)

                f.write(f"\nPositions {start+1}-{end}\n")
                f.write("-" * 80 + "\n")

                # Show each sequence
                for record in alignment:
                    seq_segment = str(record.seq)[start:end]
                    f.write(f"{record.id[:12]:12s}  {seq_segment}\n")

                # Show conservation line
                conservation_line = ""
                for i in range(start, end):
                    column = alignment[:, i]
                    non_gaps = [c for c in column if c != '-']
                    if len(non_gaps) > 0 and all(c == non_gaps[0] for c in non_gaps):
                        conservation_line += "*"  # Fully conserved
                    elif len(set(non_gaps)) <= 2 and len(non_gaps) > 1:
                        conservation_line += ":"  # Highly similar
                    elif '-' not in column:
                        conservation_line += "."  # Weakly similar
                    else:
                        conservation_line += " "  # Gap or no conservation

                f.write(f"{'Conservation':12s}  {conservation_line}\n")

        print(f"  ✓ Text view saved to: {text_file}")

        # Display a preview
        print(f"\n  Preview (positions 1-60):")
        print(f"  " + "-" * 68)
        for record in alignment:
            seq_segment = str(record.seq)[:60]
            print(f"  {record.id[:10]:10s}  {seq_segment}")

        # Show conservation markers
        conservation_line = ""
        for i in range(min(60, aln_length)):
            column = alignment[:, i]
            non_gaps = [c for c in column if c != '-']
            if len(non_gaps) > 0 and all(c == non_gaps[0] for c in non_gaps):
                conservation_line += "*"
            elif len(set(non_gaps)) <= 2 and len(non_gaps) > 1:
                conservation_line += ":"
            elif '-' not in column:
                conservation_line += "."
            else:
                conservation_line += " "
        print(f"  {'':10s}  {conservation_line}")
        print(f"\n  Legend: * = identical, : = highly similar, . = weakly similar")

    # ========================================================================
    # 3. Export in Clustal format
    # ========================================================================
    print("\n[3] Exporting in Clustal format...")

    if output_prefix:
        clustal_file = output_prefix + "_alignment.clustal"
        with open(clustal_file, 'w') as f:
            f.write("CLUSTAL format alignment\n\n")

            block_size = 60
            for start in range(0, aln_length, block_size):
                end = min(start + block_size, aln_length)

                for record in alignment:
                    seq_segment = str(record.seq)[start:end]
                    f.write(f"{record.id[:15]:15s} {seq_segment}\n")

                # Conservation line
                conservation_line = ""
                for i in range(start, end):
                    column = alignment[:, i]
                    non_gaps = [c for c in column if c != '-']
                    if len(non_gaps) > 0 and all(c == non_gaps[0] for c in non_gaps):
                        conservation_line += "*"
                    elif len(set(non_gaps)) <= 2 and len(non_gaps) > 1:
                        conservation_line += ":"
                    else:
                        conservation_line += " "

                f.write(f"{' ':15s} {conservation_line}\n\n")

        print(f"  ✓ Clustal format saved to: {clustal_file}")

    # ========================================================================
    # 4. Create conservation plot
    # ========================================================================
    print("\n[4] Creating conservation plot...")

    if output_prefix:
        try:
            import matplotlib
            matplotlib.use('Agg')
            import matplotlib.pyplot as plt

            fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(14, 8))

            # Plot 1: Conservation score along the alignment
            positions = np.arange(1, aln_length + 1)
            ax1.plot(positions, conservation_scores, linewidth=0.5, alpha=0.7)
            ax1.fill_between(positions, conservation_scores, alpha=0.3)
            ax1.axhline(y=avg_conservation, color='red', linestyle='--',
                       label=f'Average: {avg_conservation:.1f}%')
            ax1.set_xlabel('Position in Alignment')
            ax1.set_ylabel('Conservation Score (%)')
            ax1.set_title('Sequence Conservation Along Alignment', fontweight='bold')
            ax1.set_ylim(0, 105)
            ax1.grid(True, alpha=0.3)
            ax1.legend()

            # Plot 2: Conservation distribution histogram
            ax2.hist(conservation_scores, bins=50, color='steelblue', edgecolor='black')
            ax2.axvline(x=avg_conservation, color='red', linestyle='--',
                       label=f'Average: {avg_conservation:.1f}%')
            ax2.set_xlabel('Conservation Score (%)')
            ax2.set_ylabel('Number of Positions')
            ax2.set_title('Distribution of Conservation Scores', fontweight='bold')
            ax2.legend()
            ax2.grid(True, alpha=0.3)

            plt.tight_layout()

            plot_file = output_prefix + "_conservation.png"
            plt.savefig(plot_file, dpi=300, bbox_inches='tight')
            plt.close()

            print(f"  ✓ Conservation plot saved to: {plot_file}")

        except ImportError:
            print("  (matplotlib not available for conservation plot)")

    # ========================================================================
    # 5. Generate alignment statistics summary
    # ========================================================================
    print("\n[5] Generating statistics summary...")

    if output_prefix:
        stats_file = output_prefix + "_statistics.txt"
        with open(stats_file, 'w') as f:
            f.write("=" * 70 + "\n")
            f.write("MULTIPLE SEQUENCE ALIGNMENT STATISTICS\n")
            f.write("=" * 70 + "\n\n")

            # Basic stats
            f.write("BASIC STATISTICS\n")
            f.write("-" * 70 + "\n")
            f.write(f"Number of sequences: {num_seqs}\n")
            f.write(f"Alignment length: {aln_length} positions\n\n")

            # Sequence lengths
            f.write("SEQUENCE LENGTHS (before alignment)\n")
            f.write("-" * 70 + "\n")
            for i, record in enumerate(alignment):
                ungapped = str(record.seq).replace('-', '')
                f.write(f"{record.id:15s}: {len(ungapped):5d} residues\n")
            f.write("\n")

            # Conservation statistics
            f.write("CONSERVATION STATISTICS\n")
            f.write("-" * 70 + "\n")
            f.write(f"Average conservation: {avg_conservation:.2f}%\n")
            f.write(f"Maximum conservation: {max(conservation_scores):.2f}%\n")
            f.write(f"Minimum conservation: {min(conservation_scores):.2f}%\n\n")

            # Highly conserved positions (>90%)
            highly_conserved = [i+1 for i, score in enumerate(conservation_scores) if score > 90]
            f.write(f"Highly conserved positions (>90%): {len(highly_conserved)}\n")
            if len(highly_conserved) > 0 and len(highly_conserved) <= 20:
                f.write(f"  Positions: {', '.join(map(str, highly_conserved))}\n")
            f.write("\n")

            # Gap statistics
            f.write("GAP STATISTICS\n")
            f.write("-" * 70 + "\n")
            for record in alignment:
                gap_count = str(record.seq).count('-')
                gap_percent = (gap_count / aln_length) * 100
                f.write(f"{record.id:15s}: {gap_count:5d} gaps ({gap_percent:5.1f}%)\n")

        print(f"  ✓ Statistics saved to: {stats_file}")

    print(f"\n✓ MSA visualization complete!")


# ============================================================================
# FUNCTION 4: Build a simple phylogenetic tree
# ============================================================================

def build_phylogenetic_tree(alignment: MultipleSeqAlignment, output_file: str = None):
    """
    Build a phylogenetic tree from multiple sequence alignment.

    What is a Phylogenetic Tree?
    ----------------------------
    A phylogenetic tree is a diagram showing the evolutionary relationships
    among species or sequences. It's like a family tree for organisms.

    Key concepts:
    - Nodes: Represent species/sequences or their common ancestors
    - Branches: Show evolutionary relationships
    - Branch length: Indicates amount of evolutionary change
    - Clade: A group of organisms with a common ancestor

    This function uses:
    1. Distance matrix: Calculates how different each pair of sequences is
    2. UPGMA algorithm: Builds tree by grouping most similar sequences

    Parameters:
    -----------
    alignment : MultipleSeqAlignment
        Aligned sequences from create_multiple_alignment()
    output_file : str, optional
        Path to save tree visualization
    """

    print("\n" + "=" * 70)
    print("PHYLOGENETIC TREE CONSTRUCTION")
    print("=" * 70)

    if alignment is None or len(alignment) < 2:
        print("\n[Error] Need aligned sequences to build tree")
        return None

    print(f"\nBuilding phylogenetic tree from {len(alignment)} sequences...")

    # STEP 1: Calculate distance matrix
    # ---------------------------------
    # The distance matrix shows how different each pair of sequences is
    # Uses the 'identity' model (counts identical residues)
    print("\n[Step 1] Calculating distance matrix...")

    calculator = DistanceCalculator('identity')
    distance_matrix = calculator.get_distance(alignment)

    print("  ✓ Distance matrix calculated")
    print(f"\n  Distance matrix (showing evolutionary distances):")
    print(f"  " + "-" * 50)

    # Display the distance matrix
    seq_names = [record.id for record in alignment]
    print(f"  {'':10s}", end='')
    for name in seq_names:
        print(f"{name[:8]:8s}", end=' ')
    print()

    for i, name in enumerate(seq_names):
        print(f"  {name[:10]:10s}", end='')
        for j in range(len(seq_names)):
            if j <= i:
                dist = distance_matrix[i, j]
                print(f"{dist:8.3f}", end=' ')
            else:
                print(f"{'':8s}", end=' ')
        print()

    # STEP 2: Build tree using UPGMA
    # -------------------------------
    # UPGMA (Unweighted Pair Group Method with Arithmetic Mean)
    # is a simple clustering method for building trees
    print("\n[Step 2] Building tree using UPGMA algorithm...")

    constructor = DistanceTreeConstructor(calculator)
    tree = constructor.upgma(distance_matrix)

    print("  ✓ Tree constructed")

    # STEP 3: Display tree
    # --------------------
    print("\n[Step 3] Tree structure (ASCII format):")
    print("  " + "-" * 50)
    Phylo.draw_ascii(tree)

    # Save tree to file
    if output_file:
        # Save as Newick format (standard phylogenetic tree format)
        Phylo.write(tree, output_file, 'newick')
        print(f"\n✓ Tree saved to: {output_file}")

        # Try to create a visual plot
        try:
            import matplotlib
            matplotlib.use('Agg')  # Use non-interactive backend
            import matplotlib.pyplot as plt

            fig = plt.figure(figsize=(10, 8))
            Phylo.draw(tree, do_show=False)
            plt.title('Phylogenetic Tree (UPGMA)', fontsize=14, fontweight='bold')
            plt.tight_layout()

            plot_file = output_file.replace('.nwk', '.png')
            plt.savefig(plot_file, dpi=300, bbox_inches='tight')
            plt.close()

            print(f"✓ Tree visualization saved to: {plot_file}")

        except ImportError:
            print("  (matplotlib not available for visualization)")

    return tree


# ============================================================================
# FUNCTION 5: Main interactive interface
# ============================================================================

def main():
    """
    Main function that runs the interactive phylogeny demo.
    """

    print("=" * 70)
    print("       UNIPROT PHYLOGENY DEMO - Educational Tool")
    print("=" * 70)
    print("\nWelcome! This tool demonstrates bioinformatics workflows:")
    print("  1. Download protein sequences from UniProt")
    print("  2. Align sequences to find similarities")
    print("  3. Build phylogenetic trees to show relationships")
    print("\n" + "=" * 70)

    # Step 1: Get UniProt accession numbers from user
    print("\n[STEP 1] Enter UniProt Accession Numbers")
    print("-" * 70)
    print("\nExamples of Flavivirus polyproteins in UniProt:")
    print("  P0C6X7 - Zika virus (2015-2016 epidemic strain)")
    print("  P17763 - Dengue virus type 1")
    print("  P29991 - Dengue virus type 2")
    print("  P27909 - Dengue virus type 3")
    print("  P09866 - Dengue virus type 4")
    print("  Q9YRR4 - West Nile virus")
    print("  P03314 - Yellow fever virus")
    print("\nTip: You can search UniProt at https://www.uniprot.org/")

    print("\nEnter UniProt accession numbers (one per line).")
    print("Press Enter twice when done, or type 'demo' for a quick demo:\n")

    accessions = []
    while True:
        acc = input("  Accession: ").strip()

        if acc.lower() == 'demo':
            # Use pre-defined demo accessions
            print("\n[Demo Mode] Using example Flavivirus sequences...")
            accessions = ['P0C6X7', 'P17763', 'P29991', 'P27909', 'P09866']
            break

        if acc == '':
            if len(accessions) == 0:
                print("  → Please enter at least one accession number")
                continue
            else:
                break

        accessions.append(acc.upper())
        print(f"  → Added: {acc}")

        if len(accessions) >= 1:
            print(f"  (Press Enter again to finish, or add more accessions)")

    print(f"\n✓ Will analyze {len(accessions)} sequence(s)")

    # Step 2: Download sequences
    print("\n" + "=" * 70)
    print("[STEP 2] Downloading Sequences from UniProt")
    print("=" * 70)

    sequences = []
    for acc in accessions:
        seq_info = download_uniprot_sequence(acc)
        if seq_info:
            sequences.append(seq_info)

    if len(sequences) == 0:
        print("\n✗ Error: No sequences were downloaded successfully")
        print("  Please check your accession numbers and internet connection")
        return

    print(f"\n✓ Successfully downloaded {len(sequences)}/{len(accessions)} sequences")

    # Step 2B: Trim sequences if needed
    print("\n" + "=" * 70)
    print("[STEP 2B] Trimming Sequences (if needed)")
    print("=" * 70)

    # Trim P0C6X7 after "GSVGFN" motif
    for i, seq in enumerate(sequences):
        if seq['id'] == 'P0C6X7':
            print(f"\nTrimming {seq['id']} after 'GSVGFN' motif...")
            sequences[i] = trim_sequence(seq, 'GSVGFN', keep_motif=True)

    # Show updated lengths
    print(f"\nFinal sequence lengths:")
    for seq in sequences:
        trimmed_marker = " (trimmed)" if seq.get('trimmed', False) else ""
        print(f"  {seq['id']:10s}: {seq['length']:5d} aa{trimmed_marker}")

    # Save downloaded sequences
    fasta_file = os.path.join(DATA_DIR, "uniprot_sequences.fasta")
    with open(fasta_file, 'w') as f:
        for seq in sequences:
            f.write(f">{seq['id']} {seq['description']}\n")
            # Write sequence in lines of 60 characters (FASTA convention)
            sequence = seq['sequence']
            for i in range(0, len(sequence), 60):
                f.write(sequence[i:i+60] + '\n')

    print(f"✓ Sequences saved to: {fasta_file}")

    # Step 3: Sequence alignment and identity analysis
    if len(sequences) >= 2:
        # Perform pairwise alignment
        align_sequences_pairwise(sequences)

        # Calculate pairwise identity matrix
        identity_file = os.path.join(RESULTS_DIR, "identity_matrix.csv")
        identity_matrix = calculate_identity_matrix(sequences, identity_file)

        # Create multiple alignment
        alignment_file = os.path.join(DATA_DIR, "aligned_sequences.fasta")
        alignment = create_multiple_alignment(sequences, alignment_file)

        # Visualize and export MSA in multiple formats
        if alignment:
            msa_prefix = os.path.join(RESULTS_DIR, "msa")
            visualize_msa(alignment, msa_prefix)

        # Step 4: Build phylogenetic tree
        if alignment:
            tree_file = os.path.join(RESULTS_DIR, "phylogenetic_tree.nwk")
            tree = build_phylogenetic_tree(alignment, tree_file)

    else:
        print("\n[Info] Only one sequence downloaded - skipping alignment and tree building")
        print("  (Need at least 2 sequences for comparison)")

    # Final summary
    print("\n" + "=" * 70)
    print("ANALYSIS COMPLETE!")
    print("=" * 70)
    print("\n📁 Generated files:")
    print(f"  • {fasta_file}")
    if len(sequences) >= 2:
        print(f"  • {alignment_file}")
        print(f"  • {identity_file}")
        print(f"  • {identity_file.replace('.csv', '.png')} (identity heatmap)")
        print(f"\n  MSA outputs:")
        print(f"  • {os.path.join(RESULTS_DIR, 'msa_alignment_view.txt')} (detailed alignment)")
        print(f"  • {os.path.join(RESULTS_DIR, 'msa_alignment.clustal')} (Clustal format)")
        print(f"  • {os.path.join(RESULTS_DIR, 'msa_conservation.png')} (conservation plot)")
        print(f"  • {os.path.join(RESULTS_DIR, 'msa_statistics.txt')} (alignment statistics)")
        print(f"\n  Phylogenetic tree:")
        print(f"  • {tree_file}")
        print(f"  • {tree_file.replace('.nwk', '.png')} (tree visualization)")

    print("\n📚 Learning points:")
    print("  1. UniProt accessions uniquely identify protein sequences")
    print("  2. Sequence alignment reveals evolutionary relationships")
    print("  3. Phylogenetic trees visualize these relationships")
    print("  4. Similar sequences cluster together in the tree")

    print("\n🔬 Next steps to explore:")
    print("  • Try different sets of related proteins")
    print("  • Compare proteins from different species")
    print("  • Learn about MUSCLE, MAFFT for better alignments")
    print("  • Explore Neighbor-Joining, Maximum Likelihood trees")

    print("\n" + "=" * 70)
    print("Thank you for using the UniProt Phylogeny Demo!")
    print("=" * 70 + "\n")


# ============================================================================
# ENTRY POINT
# ============================================================================

if __name__ == "__main__":
    """
    This block runs when the script is executed directly.
    It won't run if the script is imported as a module.
    """
    try:
        main()
    except KeyboardInterrupt:
        print("\n\n[Interrupted] Analysis stopped by user")
        print("Goodbye!")
        sys.exit(0)
    except Exception as e:
        print(f"\n✗ An unexpected error occurred: {e}")
        print("\nIf you need help, check:")
        print("  • Your internet connection")
        print("  • UniProt accession numbers are correct")
        print("  • Python packages are installed (biopython, matplotlib)")
        sys.exit(1)
