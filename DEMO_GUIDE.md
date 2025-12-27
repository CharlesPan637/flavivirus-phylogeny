# UniProt Phylogeny Demo - Quick Start Guide

## 🎓 For Biology Students Learning Python

This demo application teaches you the fundamentals of computational phylogenetics using real protein sequences from UniProt.

---

## 📖 What You'll Learn

1. **Downloading sequences from UniProt** - Using APIs to access biological databases
2. **Sequence alignment** - Finding similarities between protein sequences
3. **Phylogenetic analysis** - Understanding evolutionary relationships
4. **Python bioinformatics** - Using Biopython library for sequence analysis

---

## 🚀 Quick Start

### Step 1: Install Requirements

```bash
# Make sure you're in the project directory
cd /root/flavivirus-phylogeny

# Install Python packages
pip install -r requirements.txt
```

### Step 2: Run the Demo

```bash
cd scripts
python uniprot_phylogeny_demo.py
```

### Step 3: Follow the Interactive Prompts

The program will ask you to enter UniProt accession numbers. You can:

- **Option A:** Type `demo` for a quick demonstration with pre-loaded sequences
- **Option B:** Enter your own UniProt accession numbers (one per line)

---

## 🧬 Example UniProt Accessions (Flaviviruses)

Try these protein sequences:

| Virus | Accession | Description |
|-------|-----------|-------------|
| Zika virus | `P0C6X7` | 2015-2016 epidemic strain |
| Dengue virus type 1 | `P17763` | Causes dengue fever |
| Dengue virus type 2 | `P29991` | Most severe dengue serotype |
| Dengue virus type 3 | `P27909` | Common in Southeast Asia |
| Dengue virus type 4 | `P09866` | Least common serotype |
| West Nile virus | `Q9YRR4` | Causes encephalitis |
| Yellow fever virus | `P03314` | Vaccine strain |
| Japanese encephalitis | `P27395` | Asian epidemic strain |

---

## 📝 Example Session

```
======================================================================
       UNIPROT PHYLOGENY DEMO - Educational Tool
======================================================================

[STEP 1] Enter UniProt Accession Numbers

Enter UniProt accession numbers (one per line).
Press Enter twice when done, or type 'demo' for a quick demo:

  Accession: P0C6X7
  → Added: P0C6X7
  Accession: P17763
  → Added: P17763
  Accession:

✓ Will analyze 2 sequence(s)

[STEP 2] Downloading Sequences from UniProt
...
```

---

## 📁 Output Files

After running the demo, you'll find:

```
flavivirus-phylogeny/
├── data/
│   ├── uniprot_sequences.fasta        # Downloaded sequences
│   └── aligned_sequences.fasta        # Aligned sequences
└── results/
    ├── phylogenetic_tree.nwk          # Tree in Newick format
    └── phylogenetic_tree.png          # Tree visualization
```

---

## 🔬 Understanding the Output

### 1. FASTA Files (.fasta)

Text format for representing sequences:
```
>P0C6X7 Zika virus polyprotein
MKNPKKKSGGFRIVNMLKRGVARVSPFGGLKRLPAGLLLGHGPIRMVL
AILAFLRFTAIKPSLGLINRWGSVGKKEAMEIIKKFKKDLAAMLRIINA
...
```

- First line starts with `>` (header with ID and description)
- Following lines contain the amino acid sequence

### 2. Alignment Files

Shows sequences lined up to identify similarities:
```
>P0C6X7
MKNPKKKSGGFRIVNMLKRGVARVSPFGGLKRLPAGLLLGHGPIRM---
>P17763
MNNQRKKAR-GFRIVNMLKRGIARVNPFGGLKRLPAG-LLGHGPIRMVL
         ↑                              ↑
       gaps inserted to align sequences
```

### 3. Phylogenetic Trees (.nwk, .png)

Tree showing evolutionary relationships:
- **Branches:** Show relationships between sequences
- **Branch length:** Indicates evolutionary distance
- **Nodes:** Represent common ancestors

---

## 💡 Key Concepts Explained

### What is UniProt?

UniProt (Universal Protein Resource) is the world's most comprehensive catalog of protein sequences and functions. Each protein has a unique **accession number** (like P0C6X7).

🔗 Search UniProt: https://www.uniprot.org/

### What is Sequence Alignment?

Aligning sequences means arranging them to identify regions of similarity. Similar sequences often mean:
- Related function
- Related structure
- Common evolutionary origin

### What is a Phylogenetic Tree?

A diagram showing evolutionary relationships, like a family tree for organisms or genes.

```
          Common Ancestor
                |
        ________|________
       |                |
    Virus A          Virus B
       |
    ______
   |      |
Strain 1  Strain 2
```

---

## 🎯 Learning Exercises

### Beginner Level

1. **Run the demo mode** - Type `demo` to see the workflow
2. **Try 2-3 different viruses** - Compare Zika, Dengue, and Yellow Fever
3. **Examine the output files** - Open FASTA files in a text editor
4. **Look at the tree** - Which viruses are most closely related?

### Intermediate Level

1. **Compare different protein families** - Try insulin proteins from different species
2. **Modify alignment parameters** - Change match/mismatch scores in the code
3. **Add more sequences** - Test with 5-10 proteins
4. **Read the source code** - Understand each function

### Advanced Level

1. **Install and use MUSCLE** - Replace the simple alignment with MUSCLE
2. **Try different tree methods** - Implement Neighbor-Joining
3. **Add bootstrap analysis** - Assess statistical confidence
4. **Visualize with matplotlib** - Create custom tree visualizations

---

## 🐛 Troubleshooting

### Problem: "ModuleNotFoundError: No module named 'Bio'"

**Solution:** Install Biopython
```bash
pip install biopython
```

### Problem: "Accession not found in UniProt"

**Solution:**
- Check the accession number is correct
- Some old accessions may have been superseded
- Search UniProt to verify the accession exists

### Problem: "No module named 'matplotlib'"

**Solution:**
```bash
pip install matplotlib
```

Tree will still be generated as text and .nwk file; only the .png visualization requires matplotlib.

### Problem: "URLError" or network issues

**Solution:**
- Check your internet connection
- Verify you can access https://www.uniprot.org/
- UniProt might be temporarily down (rare)

---

## 📚 Further Reading

### Bioinformatics Resources

- **Biopython Tutorial:** http://biopython.org/DIST/docs/tutorial/Tutorial.html
- **UniProt Help:** https://www.uniprot.org/help
- **NCBI Bioinformatics:** https://www.ncbi.nlm.nih.gov/guide/all/

### Phylogenetics

- **Understanding Phylogenies:** https://evolution.berkeley.edu/evo-101/
- **Tree Thinking:** Article by Baum & Smith

### Python for Biologists

- **Python for Biologists:** https://pythonforbiologists.com/
- **Rosalind Problems:** http://rosalind.info/ (practice problems)

---

## 🎓 Assignment Ideas for Instructors

1. **Compare insulin sequences** from human, mouse, and chicken - What's the percent identity?

2. **Analyze hemoglobin** from different vertebrates - Create a phylogenetic tree

3. **Study viral evolution** - Compare different strains of the same virus

4. **Protein families** - Choose a protein family and analyze its diversity

5. **Code modification** - Add new features to the demo script

---

## ⚙️ Technical Details

### Dependencies

- **Python:** 3.7 or higher
- **Biopython:** Sequence analysis library
- **matplotlib:** For tree visualization (optional)
- **numpy, scipy:** Numerical operations

### Algorithm Details

#### Pairwise Alignment
- **Method:** Global alignment (Needleman-Wunsch)
- **Scoring:** Match=+2, Mismatch=-1, Gap open=-2, Gap extend=-0.5

#### Distance Calculation
- **Method:** Identity matrix
- **Formula:** distance = 1 - (identical residues / alignment length)

#### Tree Construction
- **Method:** UPGMA (Unweighted Pair Group Method with Arithmetic Mean)
- **Note:** Simple clustering method for educational purposes

### Production Recommendations

For research-quality analysis, use:

- **Alignment:** MUSCLE, MAFFT, or Clustal Omega
- **Tree building:** RAxML, IQ-TREE, or MrBayes
- **Visualization:** iTOL, FigTree, or ETE Toolkit

---

## 👥 Contributing

This is an educational demo. Feel free to:
- Modify the code for your teaching needs
- Add new features
- Create exercises for students
- Share improvements

---

## 📧 Questions?

This demo was created for educational purposes. For issues or questions:

1. Read the code comments (heavily documented!)
2. Check the troubleshooting section above
3. Search Biopython documentation
4. Ask your instructor or peers

---

## ✨ Have Fun Learning!

Bioinformatics combines biology, computer science, and statistics. This demo gives you a taste of real computational biology workflows. Keep exploring!

---

**Version:** 1.0
**Last Updated:** December 2025
**License:** Educational use - modify freely!
