#!/usr/bin/env python3
"""
Flavivirus Sequence Download Script
====================================
This script downloads polyprotein sequences from major Flavivirus species.
We'll get sequences from NCBI GenBank for phylogenetic analysis.

For beginners: This script uses Biopython's Entrez module to access NCBI databases.
"""

from Bio import Entrez, SeqIO
import os
import time

# ============================================================================
# STEP 1: Configure NCBI Entrez
# ============================================================================
# IMPORTANT: Always provide your email when using NCBI's services
# This allows NCBI to contact you if there are problems
Entrez.email = "your.email@example.com"  # Replace with your email

print("=" * 70)
print("FLAVIVIRUS SEQUENCE DOWNLOAD")
print("=" * 70)
print("\nThis script downloads polyprotein sequences from major flaviviruses")
print("for phylogenetic analysis.\n")

# ============================================================================
# STEP 2: Define the viruses and their GenBank accession numbers
# ============================================================================
# Accession numbers are unique identifiers for sequences in NCBI GenBank
# These are complete polyprotein sequences for each virus

virus_sequences = {
    # Dengue virus - All 4 serotypes
    "DENV-1": {
        "accession": "NP_059433.1",
        "name": "Dengue virus type 1",
        "description": "Mosquito-borne, causes dengue fever"
    },
    "DENV-2": {
        "accession": "NP_056776.2",
        "name": "Dengue virus type 2",
        "description": "Most severe dengue serotype"
    },
    "DENV-3": {
        "accession": "YP_001621843.1",
        "name": "Dengue virus type 3",
        "description": "Common in Southeast Asia"
    },
    "DENV-4": {
        "accession": "NP_073286.1",
        "name": "Dengue virus type 4",
        "description": "Least common serotype"
    },

    # Other major flaviviruses
    "ZIKV": {
        "accession": "YP_009227202.1",
        "name": "Zika virus",
        "description": "2015-2016 epidemic strain, causes birth defects"
    },
    "YFV": {
        "accession": "NP_041726.1",
        "name": "Yellow fever virus",
        "description": "Vaccine strain 17D, causes hemorrhagic fever"
    },
    "WNV": {
        "accession": "YP_001527877.1",
        "name": "West Nile virus",
        "description": "Causes encephalitis, found in North America"
    },
    "JEV": {
        "accession": "NP_059434.1",
        "name": "Japanese encephalitis virus",
        "description": "Leading cause of viral encephalitis in Asia"
    },

    # Outgroup - distantly related for rooting the tree
    "TBEV": {
        "accession": "NP_044677.1",
        "name": "Tick-borne encephalitis virus",
        "description": "Tick-borne (not mosquito), used as outgroup"
    }
}

print(f"Will download {len(virus_sequences)} viral polyprotein sequences:")
for virus_id, info in virus_sequences.items():
    print(f"  • {virus_id:8s} - {info['name']}")

# ============================================================================
# STEP 3: Download sequences from NCBI
# ============================================================================
print("\n" + "=" * 70)
print("Downloading sequences from NCBI GenBank...")
print("=" * 70)

downloaded_sequences = []

for virus_id, info in virus_sequences.items():
    accession = info['accession']

    print(f"\n[{virus_id}] Downloading {info['name']}...")
    print(f"  Accession: {accession}")

    try:
        # Fetch the sequence from NCBI
        # efetch = Electronic fetch, retrieves records from NCBI databases
        # db="protein" means we're accessing the protein database
        # rettype="fasta" means return in FASTA format
        # retmode="text" means return as plain text
        handle = Entrez.efetch(
            db="protein",
            id=accession,
            rettype="fasta",
            retmode="text"
        )

        # Parse the FASTA record using SeqIO
        record = SeqIO.read(handle, "fasta")
        handle.close()

        # Modify the record ID to be cleaner and more informative
        # Instead of long GenBank ID, use our virus abbreviation
        record.id = virus_id
        record.description = info['name']

        # Store the record
        downloaded_sequences.append(record)

        # Display information
        seq_length = len(record.seq)
        print(f"  ✓ Downloaded successfully")
        print(f"  Length: {seq_length} amino acids")
        print(f"  First 50 aa: {str(record.seq)[:50]}...")

        # Be polite to NCBI servers - wait between requests
        time.sleep(0.5)

    except Exception as e:
        print(f"  ✗ Error downloading {virus_id}: {e}")
        continue

# ============================================================================
# STEP 4: Validate downloaded sequences
# ============================================================================
print("\n" + "=" * 70)
print("Validating sequences...")
print("=" * 70)

if len(downloaded_sequences) == 0:
    print("✗ ERROR: No sequences were downloaded!")
    print("  Check your internet connection and NCBI access.")
    exit(1)

print(f"\nSuccessfully downloaded: {len(downloaded_sequences)}/{len(virus_sequences)} sequences")

# Check sequence properties
print("\nSequence validation:")
for record in downloaded_sequences:
    length = len(record.seq)
    start_aa = str(record.seq)[0]

    # Flavivirus polyproteins typically start with Methionine (M)
    # and are around 3000-3400 amino acids long
    is_valid = (2500 < length < 4000) and (start_aa == 'M')

    status = "✓" if is_valid else "⚠"
    print(f"  {status} {record.id:8s}: {length:4d} aa, starts with '{start_aa}'")

    if not is_valid:
        print(f"      WARNING: Unusual length or start codon")

# ============================================================================
# STEP 5: Save sequences to FASTA file
# ============================================================================
output_dir = "../data"
output_file = os.path.join(output_dir, "flavivirus_sequences.fasta")

print("\n" + "=" * 70)
print("Saving sequences...")
print("=" * 70)

# Create data directory if it doesn't exist
os.makedirs(output_dir, exist_ok=True)

# Write all sequences to a single FASTA file
# This file will be used for alignment in the next step
SeqIO.write(downloaded_sequences, output_file, "fasta")

print(f"\n✓ Sequences saved to: {output_file}")
print(f"  Total sequences: {len(downloaded_sequences)}")

# Calculate some basic statistics
total_length = sum(len(rec.seq) for rec in downloaded_sequences)
avg_length = total_length / len(downloaded_sequences)
min_length = min(len(rec.seq) for rec in downloaded_sequences)
max_length = max(len(rec.seq) for rec in downloaded_sequences)

print(f"\nSequence statistics:")
print(f"  Average length: {avg_length:.0f} amino acids")
print(f"  Range: {min_length} - {max_length} amino acids")

# ============================================================================
# STEP 6: Create a summary file
# ============================================================================
summary_file = os.path.join(output_dir, "sequence_info.txt")

with open(summary_file, 'w') as f:
    f.write("FLAVIVIRUS SEQUENCE INFORMATION\n")
    f.write("=" * 70 + "\n\n")

    for record in downloaded_sequences:
        f.write(f"ID: {record.id}\n")
        f.write(f"Name: {record.description}\n")
        f.write(f"Accession: {virus_sequences[record.id]['accession']}\n")
        f.write(f"Length: {len(record.seq)} amino acids\n")
        f.write(f"Description: {virus_sequences[record.id]['description']}\n")
        f.write(f"\n")

print(f"\n✓ Summary saved to: {summary_file}")

# ============================================================================
# STEP 7: Final summary
# ============================================================================
print("\n" + "=" * 70)
print("DOWNLOAD COMPLETE!")
print("=" * 70)
print("\nNext steps:")
print("  1. Run: python 2_align_sequences.py")
print("     This will create a multiple sequence alignment")
print("\nGenerated files:")
print(f"  • {output_file}")
print(f"  • {summary_file}")
print("\n" + "=" * 70)
