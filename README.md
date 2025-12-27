# Flavivirus Phylogenetic Analysis

A comprehensive phylogenetic analysis project examining the evolutionary relationships among major Flavivirus species including Dengue, Zika, Yellow Fever, West Nile, and Japanese Encephalitis viruses.

## 🧬 Project Overview

This project uses Python and Biopython to:
- Download viral polyprotein sequences from NCBI
- Perform multiple sequence alignment
- Construct phylogenetic trees using multiple methods
- Visualize evolutionary relationships
- Analyze genetic distances and divergence times

## 🦠 Viruses Analyzed

**Flavivirus family members:**
- **Dengue virus (DENV)** - All 4 serotypes (DENV-1, DENV-2, DENV-3, DENV-4)
- **Zika virus (ZIKV)** - Recent epidemic strain
- **Yellow Fever virus (YFV)** - Vaccine and wild-type strains
- **West Nile virus (WNV)** - North American and Old World strains
- **Japanese Encephalitis virus (JEV)** - Asian epidemic strain
- **Tick-borne Encephalitis virus (TBEV)** - European strain (outgroup)

## 📋 Requirements

```bash
# Python packages
biopython>=1.80
matplotlib>=3.5.0
numpy>=1.20.0
scipy>=1.7.0

# System tools
muscle or mafft  # Multiple sequence alignment
```

## 🚀 Quick Start

### Installation

```bash
# Install Python dependencies
pip install -r requirements.txt

# Install MUSCLE (Ubuntu/Debian)
sudo apt-get install muscle

# Or install MAFFT
sudo apt-get install mafft
```

### Running the Analysis

```bash
# Step 1: Download viral sequences from NCBI
python scripts/1_download_sequences.py

# Step 2: Perform multiple sequence alignment
python scripts/2_align_sequences.py

# Step 3: Build phylogenetic trees
python scripts/3_build_tree.py

# Step 4: Visualize and analyze results
python scripts/4_visualize_tree.py
```

## 📁 Project Structure

```
flavivirus-phylogeny/
├── README.md                    # This file
├── requirements.txt             # Python dependencies
├── data/                        # Downloaded sequences
│   ├── flavivirus_sequences.fasta
│   └── flavivirus_aligned.aln
├── results/                     # Analysis outputs
│   ├── phylogenetic_tree.png
│   ├── circular_tree.png
│   ├── distance_matrix.png
│   └── bootstrap_tree.png
└── scripts/                     # Analysis scripts
    ├── 1_download_sequences.py
    ├── 2_align_sequences.py
    ├── 3_build_tree.py
    └── 4_visualize_tree.py
```

## 🔬 Methods

### Sequence Alignment
- **Tool:** MUSCLE (Multiple Sequence Comparison by Log-Expectation)
- **Algorithm:** Progressive alignment with refinement
- **Gap penalties:** Default MUSCLE parameters optimized for proteins

### Phylogenetic Tree Construction
- **Method 1:** Neighbor-Joining (NJ) - Fast distance-based method
- **Method 2:** UPGMA - Unweighted Pair Group Method with Arithmetic Mean
- **Distance metric:** Protein sequence identity/similarity matrices

### Tree Validation
- **Bootstrap analysis:** 1000 replicates to assess node confidence
- **Branch support:** Values indicate reliability of tree topology

## 📊 Expected Results

1. **Phylogenetic Tree:** Clear separation of different Flavivirus species
2. **Dengue Clade:** Four serotypes clustering together
3. **Mosquito-borne vs Tick-borne:** Clear evolutionary split
4. **Genetic Distances:** Quantitative measure of evolutionary divergence

## 🎓 Learning Objectives

- Understanding phylogenetic analysis workflow
- Multiple sequence alignment interpretation
- Tree construction algorithms (distance-based methods)
- Bootstrap statistical validation
- Evolutionary relationship interpretation
- Python scientific programming with Biopython

## 📖 Key Concepts

### Phylogenetic Tree
A branching diagram showing evolutionary relationships among species or sequences. Branch lengths represent genetic distance.

### Bootstrap Value
Statistical measure (0-100%) indicating confidence in a tree branch. Higher values mean more reliable groupings.

### Clade
A group of organisms with a common ancestor. In our tree, each virus species forms its own clade.

### Outgroup
A distantly related sequence used to root the tree. We use Tick-borne Encephalitis virus as it's evolutionarily distinct from mosquito-borne flaviviruses.

## 🔗 References

- **NCBI GenBank:** Source of viral sequences
- **Biopython:** http://biopython.org/
- **MUSCLE:** Edgar, R.C. (2004) NAR 32(5):1792-1797
- **Phylogenetics:** Felsenstein, J. (2004) Inferring Phylogenies

## 📝 Notes for Beginners

- All scripts include detailed comments explaining each step
- The analysis uses well-established algorithms in phylogenetics
- Results can be reproduced by running scripts in order
- Visualizations use color coding for easy interpretation

## 👨‍💻 Author

Created as a learning project for bioinformatics education.

## 📄 License

Educational use - feel free to modify and extend!

---

**Next Project Ideas:**
- Add more Flavivirus species
- Compare structural vs non-structural proteins
- Analyze specific functional domains
- Include geographic strain variants
- Calculate divergence time estimates
