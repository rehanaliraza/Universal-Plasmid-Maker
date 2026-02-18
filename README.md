# Universal Plasmid Maker

A bioinformatics CLI tool that automates the construction of plasmid vectors
tailored for specific organisms.

## Overview

Given a DNA sequence (genome or plasmid) and a user-defined design
specification, the tool:

1. **Identifies the Origin of Replication (ORI)** using cumulative GC-skew
   analysis, DnaA-box scanning, and AT-richness profiling.
2. **Parses the design file** for desired restriction sites (Multiple Cloning
   Site) and selectable markers.
3. **Modifies or assembles** a plasmid according to the design — removing
   unwanted restriction sites and verifying that all requested features are
   present.
4. **Outputs** the resulting plasmid as a FASTA file.

The algorithm is informed by the review *"Broad host range plasmids"* (Jain &
Srivastava, FEMS Microbiology Letters, 2013), which describes how replication
origins, DnaA boxes, and host-specific elements govern plasmid maintenance
across bacterial species.

## Requirements

- Python 3.8+
- No external dependencies (uses only the Python standard library)

## Quick Start

```bash
# Run the tool on the pUC19 test case
python plasmid_maker.py -i pUC19.fa -d Design_pUC19.txt -m markers.tab -o Output.fa

# Run the test suite
python -m pytest test_plasmid_maker.py -v
# or
python test_plasmid_maker.py -v
```

## Usage

```
python plasmid_maker.py -i <input.fa> -d <design.txt> [-m <markers.tab>] [-o <output.fa>] [--mode auto|modify|build]
```

| Flag | Description | Default |
|------|-------------|---------|
| `-i` / `--input` | Input FASTA file (genome or plasmid) | *required* |
| `-d` / `--design` | Design specification file | *required* |
| `-m` / `--markers` | Markers database file | `markers.tab` |
| `-o` / `--output` | Output FASTA file | `Output.fa` |
| `--mode` | `auto`, `modify`, or `build` | `auto` |

### Operation Modes

| Mode | When Used | What It Does |
|------|-----------|--------------|
| **modify** | Input is a plasmid (< 20 kb) | Removes restriction sites not in the design; preserves everything else |
| **build** | Input is a genome (≥ 20 kb) | Extracts the ORI, builds an MCS, adds marker genes, assembles a new plasmid |
| **auto** | Default | Chooses *modify* or *build* based on sequence length |

## File Formats

### Design File (`Design.txt`)

Comma-separated, one feature per line:

```
Multiple_Cloning_Site1, RestrictionEnzyme1
Multiple_Cloning_Site2, RestrictionEnzyme2
Antibiotic_marker1, Antibiotic_Name
```

Example (`Design_pUC19.txt`):

```
BamHI_site, BamHI
HindIII_site, HindIII
AmpR_gene, Ampicillin
```

### Markers Database (`markers.tab`)

Pipe-delimited table with columns: Category | Name | Recognition/Role | Use.

### Input / Output FASTA

Standard single-record FASTA files.

## Algorithm Details

### ORI Prediction

The ORI is predicted by combining three signals:

1. **Cumulative GC skew** — the global minimum of ∑(G−C)/(G+C) along the
   sequence marks the replication origin.
2. **DnaA-box clustering** — the 9-mer consensus `TTATCCACA` (allowing up to
   2 mismatches) is scanned on both strands; the densest cluster is
   identified.
3. **AT richness** — origins tend to be AT-rich to facilitate strand
   separation during replication initiation.

### Restriction Site Removal

Unwanted sites are disrupted by a single **transition mutation** at the middle
base of the recognition sequence (A↔G, T↔C). This preserves sequence length
and minimises biological impact while eliminating enzyme recognition.

## Test Case: pUC19

The provided test case demonstrates the "modify" workflow:

- **Input:** `pUC19.fa` — the 2686 bp pUC19 cloning vector
- **Design:** `Design_pUC19.txt` — requests 9 restriction sites (BamHI,
  HindIII, PstI, SphI, SalI, XbaI, KpnI, SacI, SmaI) plus AmpR, lacZα,
  and the pMB1 origin. Notably **EcoRI is excluded**.
- **Expected output:** a modified pUC19 sequence where the EcoRI recognition
  site (`GAATTC`) has been disrupted by a point mutation, while all other
  features remain intact.

## Project Structure

```
Universal-Plasmid-Maker/
├── plasmid_maker.py       # Main CLI tool
├── test_plasmid_maker.py  # Test suite
├── pUC19.fa               # Test input: pUC19 plasmid sequence
├── Design_pUC19.txt       # Test design file
├── markers.tab            # Marker / enzyme database
├── FEMS_Final_2013.pdf    # Reference paper
├── README.md
└── requirements.txt
```

## References

Jain, A. & Srivastava, P. (2013). Broad host range plasmids. *FEMS
Microbiology Letters*, 348(1), 1–10. doi:10.1111/1574-6968.12241
