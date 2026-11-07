# PSP: Protein Structure Prediction

## Layout

```
├── scripts/
│   ├── prepare_splits.py       # cluster filtering, sampling, train/eval/test split
│   ├── download_structures.sh  # download mmCIF files from RCSB / AFDB
│   ├── extract_chain.py        # cut out the chains of one entity (gemmi)
│   ├── run_extract.sh          # run extract_chain.py for all splits in parallel
│   ├── make_fasta.py           # chain mmCIF -> FASTA (SEQRES or observed residues)
│   └── predict.py              # dummy predictor: FASTA -> CA-only PDB + PNG
├── splits/                     # protein IDs per split (tracked in git)
│   ├── {train,eval,test}_pdb.txt
│   └── excluded.txt            # IDs removed after sampling (no atomic coordinates)
└── data/                       # large files, not tracked (see .gitignore)
    ├── clusters-by-entity-50.txt
    ├── structures/<split>/pdb/ # full PDB entries (~26 GB)
    └── chains/<split>/         # one mmCIF per protein (~2.7 GB)
```

## Dataset

| Split | Clusters | Proteins |
|-------|----------|----------|
| train | 400      | 4000     |
| eval  | 50       | 500      |
| test  | 50       | 500      |

Clusters come from RCSB at 50% sequence identity. Whole clusters are assigned to one split, so no test protein has a homolog above 50% identity in the training set.

Protein IDs have the form `<PDB_ID>_<entity_id>`, e.g. `1QM5_1` is entity 1 of PDB entry 1QM5.

## Setup

Requires [uv](https://docs.astral.sh/uv/) and `wget`. Works on Linux and macOS.

```bash
uv sync --extra cpu     # or --extra cu128 for NVIDIA GPU; on macOS both give CPU + MPS
```

## Pipeline

### Stage 1: data preparation

**0. Cluster list**

```bash
mkdir -p data
wget -P data https://cdn.rcsb.org/resources/sequence/clusters/clusters-by-entity-50.txt
```

One line per cluster of polymer entities with ≥50% sequence identity, e.g. `1ABC_1 2XYZ_3 ...`.

**1. Splits: `prepare_splits.py`**

```bash
uv run scripts/prepare_splits.py --team pdb    # --seed 42 by default
```

- Keeps only PDB entries in each cluster (drops `AF_` and `MA_`) and keeps clusters with ≥10 such members.
- Shuffles clusters, takes 500 and samples 10 members from each: 400 clusters to train, 50 to eval, 50 to test.
- Removes IDs listed in `splits/excluded.txt` (integrative/IHM models without atomic coordinates) after sampling, so the rest of the selection does not change.
- **Output:** `splits/{train,eval,test}_pdb.txt`, one ID per line.

**2. Download: `download_structures.sh`**

```bash
for s in train eval test; do scripts/download_structures.sh $s pdb; done
```

- Takes the PDB code from each ID and downloads the full mmCIF entry from `files.rcsb.org` with `wget -nc` (existing files are skipped). The `af` mode downloads AlphaFold DB models.
- **Output:** `data/structures/<split>/pdb/<PDB_ID>.cif`, ~26 GB in total.

**3. Chain extraction: `run_extract.sh` → `extract_chain.py`**

```bash
scripts/run_extract.sh
```

- `extract_chain.py <id> <in_dir> <out_dir>` reads `_pdbx_poly_seq_scheme` to find the chains (`auth_asym_id`) of the given entity and removes all other chains from every model. It uses gemmi so that very large assemblies (ribosomes, capsids; up to ~500 MB) fit in memory.
- `run_extract.sh` runs it for all splits: 8 parallel workers for regular files, then 2 for files >100 MB. Existing outputs are skipped; failed IDs go to `data/extract_errors.log`.
- **Output:** `data/chains/<split>/<id>.cif`, one small mmCIF per protein (~2.7 GB in total).

### Stage 2: prediction

**4. Sequences: `make_fasta.py`**

```bash
uv run scripts/make_fasta.py data/chains/test/*.cif --out-dir data/fasta/test
```

- By default writes the full SEQRES sequence of the entity. `--observed` keeps only residues with coordinates in the first chain, which matches the ground-truth CA set.
- **Output:** `data/fasta/<split>/<id>.fasta`.

**5. Structure: `predict.py`**

```bash
uv run scripts/predict.py data/fasta/test/10ZN_3.fasta --out-dir predictions/
```

- Reads one sequence from a FASTA file (gaps `-`, `.` and stops `*` are removed) and one-hot encodes it (see below).
- The model is a placeholder (`DummyStructureModel`): it ignores the sequence and returns a centered random walk with 3.8 Å steps (CA–CA distance), one point per residue.
- `--device auto` uses CUDA, then MPS, then CPU. 
- `--seed` makes the output reproducible.
- **Output:** `predictions/<id>.pdb` (one CA `ATOM` record per residue) and `predictions/<id>.png` (3D CA trace colored by residue index).

#### Sequence encoding

The sequence is encoded into a one-hot tensor `(D, N)` and a boolean mask `(D,)`:

- `N = 22` tokens: 20 standard amino acids in alphabetical order (`A=0, C=1, ..., Y=19`), `X=20` for any other letter (`B`, `U`, `Z`, ...), `PAD=21`.
- `D = --max-len` (default 1024). Longer sequences are truncated, shorter ones are padded with `PAD`.
- The mask is `True` for real residues and `False` for padding; the model returns coordinates only for masked-in positions.

Example: `MKTBW` with `D = 8` (`B` becomes `X`):

```
pos   tok  mask | A C D E F G H I K L M N P Q R S T V W Y X P
  0     M  True | 0 0 0 0 0 0 0 0 0 0 1 0 0 0 0 0 0 0 0 0 0 0
  1     K  True | 0 0 0 0 0 0 0 0 1 0 0 0 0 0 0 0 0 0 0 0 0 0
  2     T  True | 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 1 0 0 0 0 0
  3     X  True | 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 1 0
  4     W  True | 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 1 0 0 0
  5 <PAD> False | 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 1
  6 <PAD> False | 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 1
  7 <PAD> False | 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 1
```
