# Bristol Bacteria Meat Mystery

This project analyses 100 bacterial DNA sequences from eight food outlets in Bristol. The analysis groups similar DNA sequences, selects one representative per group and uses BLASTP and an RpoB phylogenetic tree to investigate their identities.

## Requirements

- Bash
- R and RStudio, with the `rmarkdown`, `ape`, `ggplot2`, `cluster` and `phangorn` packages
- Python 3 with Biopython
- NCBI BLASTP and EMBL-EBI Clustal Omega for the manual protein comparison and alignment steps

## How to run the analysis

Run the commands from the main project folder. Keep the FASTA inputs in the same folder as the scripts and R Markdown files.

### 1. Prepare the DNA sequences

Place the original FASTA files in `outlet_01` to `outlet_08`. Run:

```bash
bash prepare_fasta.sh
```

The script adds the outlet ID to each FASTA header and writes `all_sequences.fasta`. It should print `100`.

### 2. Group the DNA sequences in R

Open `MeatRrport.Rmd` in RStudio and click **Knit**. This file reads `all_sequences.fasta` and the saved DNA alignment, `aligned_sequences.fasta.txt`.

The analysis calculates raw DNA distances using pairwise deletion and compares k-means clustering on two and five PCoA axes. It tests 2–10 clusters using mean silhouette width, with `set.seed(42)` and `nstart = 25`. The five-axis analysis selected five groups. The two PCoA plots display the first two axes.

The analysis selects the sequence with the lowest mean DNA distance to the other members of each group and saves the five original DNA sequences in `representative_sequences_final.fasta`.

### 3. Translate the representative sequences

```bash
python3 orfs_check.py
```

The script checks all six reading frames for each representative. Frame `+1` gave the longest uninterrupted segment in all five sequences. The script validates and translates this frame using bacterial genetic code 11 and writes five proteins to `predicted_proteins_final.fasta`.

### 4. Compare and align the proteins

Search the predicted proteins using NCBI BLASTP against `nr`. An additional search against `ClusteredNR` was used for `outlet_01_seq068` to help select references.

Four references per representative were selected based on sequence similarity and taxonomic breadth. They are stored in `group1_references.fasta` through `group5_references.fasta`. The *Escherichia coli* K-12 RpoB sequence (`NP_418414.1`) is stored in `outgroup_rpoB.fasta` and was used to root the tree.

Use Clustal Omega to align the five predicted proteins, the 20 references and the outgroup together. The saved protein alignment is `rpoB_aligned.fasta`.

### 5. Build the RpoB tree

Open `phylogenetic_tree.Rmd` in RStudio and click **Knit**. The code calculates JTT protein distances, builds a neighbour-joining tree and roots it using `NP_418414.1`. The output should show a rooted tree with 26 labelled tips.
