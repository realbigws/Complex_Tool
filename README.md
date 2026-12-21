# Complex_Tool

[![Version](https://img.shields.io/badge/version-1.06-blue.svg)](#version--changelog)
[![Language](https://img.shields.io/badge/language-C%2B%2B-informational.svg)](#build-from-source)

**`Complex_Tool`** is a fast C++ utility for decomposing macromolecular complex PDB structures into monomer chains and computing ground-truth **intra-chain** and **inter-chain** contact lists, distance matrices, and per-chain local structural features—supporting **protein–protein**, **protein–DNA**, **protein–RNA**, and **nucleic-acid** complexes (v1.06).

---

## Key Features

- **Intra- and inter-chain contact extraction**: Computes all intra-chain and inter-chain residue contacts across multi-chain complexes using configurable contact definitions: Cα–Cα (`-c 1`), Cβ–Cβ (`-c 0`, default), side-chain heavy atoms (`-c -1`), or all atoms (`-c -2`, optionally including hydrogens via `-h 1`).
- **Protein–DNA and Protein–RNA complex support (v1.06)**: Automatically detects DNA, RNA, and modified nucleotide chains (by residue name plus `C1'`/`P`/`O4'`/`O2'` atom-signature fallback), appends `type=protein|dna|rna` to chain headers without breaking legacy column parsers, and scores every chain pair involving DNA/RNA by minimum all-heavy-atom distance.
- **`SEQRES`-aware protein numbering & `MISS` tracking**: Aligns protein chains to `SEQRES` records so contact indices match full-length polymer sequences even across unobserved loops.
- **Flexible output modes (`-m`)**: Outputs contact lists only (`-m -1`), per-chain monomer PDBs (`-m 0`), full intra/inter `.con` distance matrices (`-m 1`), or all outputs (`-m 2`).
- **Local structural property calculation (`-F`)**: Optionally generates per-chain `.ami`, `.sse`, `.cle`, `.acc`, `.acc_value`, `.feature`, and `.miss` files for protein chains.
- **Matrix post-processing utilities (`util/`)**: Ships `MAT_To_Column`, `DistMat_To_ContMat`, and `PDB_To_SEQ_miss` to convert `.con` distance matrices into thresholded contact lists or binary contact maps.

---

## Build from Source

Requires `g++` and `make`.

```bash
git clone https://github.com/realbigws/Complex_Tool.git
cd Complex_Tool

# Compile ./Complex_Tool and helper utilities in ./util/
cd source_code
make
cd ..
```

This builds `./Complex_Tool` plus three utilities in `./util/`:
- `util/PDB_To_SEQ_miss`
- `util/MAT_To_Column`
- `util/DistMat_To_ContMat`

---

## Quickstart & Usage Examples

```bash
# 1. Protein–protein complex: Cβ–Cβ < 8.0 Å (min sequence separation 6), output all PDBs & .con matrices
./Complex_Tool -i example/1col.pdb -o 1col.contact -m 2 -c 0 -r 8 -R 6

# 2. All-atom contacts including hydrogens < 5.0 Å (contact list only, no auxiliary files)
./Complex_Tool -i example/2rex_AddH.pdb -o 2rex.contact -m -1 -c -2 -r 5 -h 1

# 3. Protein–DNA complex (v1.06): automatic DNA chain detection & all-heavy-atom inter-chain contacts
./Complex_Tool -i example/1aay.pdb -o 1aay.contact -m -1

# 4. Generate per-chain local structural properties (.miss, .ami, .sse, .cle, .acc, .acc_value, .feature)
./Complex_Tool -i example/1col.pdb -o 1col.contact -F 7

# 5. Convert a distance matrix (.con) to sorted residue-pair columns or a binary contact matrix
util/MAT_To_Column example/1col_A_B.con raw_column 1
grep -v "\-1\.0" raw_column | awk '{if($NF<8.0){print $0}}' > contact_column
util/DistMat_To_ContMat example/1col_A_B.con 8 > 1col_A_B.contact_matrix
```

---

## Command-Line Reference

```text
Usage: ./Complex_Tool -i <complex_pdb> -o <contact_out>
                      [-m mode] [-c atom_mode] [-r radius] [-R resi_thres]
                      [-h hydro] [-F feature]
```

| Option | Default | Values & Description |
|---|---|---|
| `-i <file>` | *(required)* | Input complex PDB file. |
| `-o <file>` | *(required)* | Output file path for intra-/inter-chain contact pairs. Auxiliary files inherit its basename/directory. |
| `-m <mode>` | `0` | Auxiliary file output mode: `-1` = contact file only, `0` = per-chain `.pdb` files, `1` = intra/inter `.con` distance matrices, `2` = both `.pdb` and `.con` files. |
| `-c <int>` | `0` | Contact atom definition for protein–protein / intra-chain pairs: `1` = `CA–CA`, `0` = `CB–CB` (glycine uses `CA`), `-1` = side-chain atoms, `-2` = all atoms. *(Pairs involving DNA/RNA always use all-heavy-atom minimum distance.)* |
| `-r <float>` | `8.0` | Distance threshold (Å) defining a residue–residue contact. |
| `-R <int>` | `6` | Minimum sequence separation `|i − j|` for intra-chain contacts. |
| `-h <0\|1>` | `0` | Hydrogen atom handling: `0` = ignore hydrogens (heavy atoms only), `1` = include hydrogen atoms. |
| `-F <mask>` | `0` | Per-chain protein structural features (bitmask, combinable): `1` = `.ami`/`.cle`/`.sse`, `2` = `.acc`/`.acc_value`, `4` = `.feature` (e.g., `7` = all). |

---

## Output Format & Protein–Nucleic Acid Behavior (v1.06)

### Contact File Format (`.contact`)

Each intra-chain or inter-chain block begins with a `#` header reporting the chain ID, observed `ATOM` residue count, `SEQRES` length, and chain type (`type=protein|dna|rna`), followed by 1-based contacting residue index pairs:

```text
# 1aayA   85   90 : intra chain contact type=protein
   7  104
   8   49
...
# 1aayA   85   90 <-> 1aayB   11   11 : inter chain contact type=protein-dna
  18    5
  21    6
...
```

### Nucleic Acid Rules & Limitations (v1.06)

- **Polymer detection**: Residues are classified as `protein`, `dna`, or `rna` by residue name (`DA/DC/DG/DT/DU`, `A/C/G/U`, modified nucleotides such as `PSU`, `5MU`, `H2U`, `4SU`, `5MC`, `OMC`, etc.) with an atom-signature fallback (`C1'` together with `P` or `O4'`; `O2'` present implies `rna`).
- **Minimum chain size**: A chain must contain `≥ 2` nucleotide residues to be treated as a nucleic-acid chain (single-nucleotide ligands such as `ATP` are excluded).
- **Pseudo-atoms (no fake `CB` reconstruction)**: For intra-chain Cα/Cβ modes on nucleotides, `CA` maps to `P` (fallback `C4'`) and `CB` maps to `C1'` (fallback `P`).
- **Inter-chain nucleic contacts**: Any chain pair involving DNA or RNA uses the **minimum all-heavy-atom distance** (`-c -2` behavior), regardless of `-c`; protein–protein and intra-chain protein contacts retain the selected `-c` mode.
- **Numbering & models**: Protein chains use 1-based `SEQRES` numbering with `MISS` tracking; nucleic-acid chains use 1-based `ATOM`/`HETATM` appearance order (no `SEQRES` gap padding). Only Model 1 is read in multi-model NMR files.
- **Auxiliary `.pdb` / `.feature` files**: `-m 0/2` `.pdb` and `-F` feature outputs apply to protein chains only; `.contact` and `.con` matrices include both protein and nucleic chains.

---

## Repository Layout

```text
Complex_Tool/
├── Complex_Tool                  # Compiled Linux executable
├── README.md                     # Documentation (this file)
├── UPDATE                        # Historical release notes (v1.00 -> v1.06)
├── UPGRADE_NUC.md                # v1.06 nucleic-acid upgrade design & validation notes
├── example/                      # Example complexes and reference outputs (1col, 2rex_AddH, 1aay)
├── util/                         # Matrix/sequence helper binaries (MAT_To_Column, DistMat_To_ContMat, PDB_To_SEQ_miss)
└── source_code/
    ├── Makefile
    ├── Complex_Tool_src/         # Active v1.06 C++ source (Complex_Tool.cpp, Nucleic_Support.{h,cpp}, Mol_Type.h)
    ├── DeepOpen_source/          # Shared structural biology library
    ├── DistMat_To_ContMat.cpp    # Distance-matrix to binary contact-matrix converter
    ├── MAT_To_Column.cpp         # Contact matrix to sorted residue-pair list converter
    └── PDB_To_SEQ_miss.cpp       # Sequence extractor preserving MISS residues
```

---

## Version & Changelog

- **v1.06 (2026-10-23)**: Added full protein–DNA / protein–RNA complex support (`Nucleic_Support.{h,cpp}`), `type=protein|dna|rna` header tagging, and all-heavy-atom nucleic inter-chain contact scoring; verified byte-identical on protein-only outputs.
- **v1.05 (2017-12-09)**: Added `SEQRES`-aligned numbering and `MISS` residue handling.
- See [`UPDATE`](UPDATE) and [`UPGRADE_NUC.md`](UPGRADE_NUC.md) for full details.

---

## Related Projects

- [Canonical_PDB_Corpus](https://github.com/realbigws/Canonical_PDB_Corpus) — Preserve-first canonical corpus of 247,160 experimental PDB structures (Zenodo DOI `10.5281/zenodo.25159427`)
- [PDB_Load](https://github.com/realbigws/PDB_Load) — Fast protein/DNA/RNA PDB normalization utility
- [PDB_Tool](https://github.com/realbigws/PDB_Tool) — Protein PDB slicing, reconstruction, and structural feature extraction
- [LIG_Tool](https://github.com/realbigws/LIG_Tool) — Small-molecule ligand extraction and CCD classification

---

## Author & Funding

- **Author**: Sheng Wang, Shanghai Zelixir Biotech, Shanghai, China (`wangsheng@zelixir.com`)
- **Funding**: National Key R&D Program of China (`2023YFA0915500` to S.W.)
