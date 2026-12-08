# PSP: Protein Structure Prediction

## Layout

```
├── scripts/
│   ├── prepare_splits.py       # cluster filtering, sampling, train/eval/test split
│   ├── download_structures.sh  # download mmCIF files from RCSB / AFDB
│   ├── extract_chain.py        # cut out the chains of one entity (gemmi)
│   ├── run_extract.sh          # run extract_chain.py for all splits in parallel
│   ├── make_fasta.py           # chain mmCIF -> FASTA (SEQRES or observed residues)
│   ├── predict.py              # dummy predictor: FASTA -> CA-only PDB + PNG
│   ├── install_tools.sh        # TM-score + OpenStructure into tools/
│   ├── metrics.py              # RMSD, TM-score, GDT_TS (TMscore), lDDT (OpenStructure)
│   ├── ost_lddt.py             # CA-only lDDT, run with tools/ost/bin/ost
│   ├── evaluate.py             # predictions vs reference -> CSV + plots
│   └── color_lddt.pml          # PyMOL: color a prediction by per-residue lDDT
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

## Run

```bash
uv sync --extra cpu
mkdir -p data
wget -P data https://cdn.rcsb.org/resources/sequence/clusters/clusters-by-entity-50.txt
scripts/download_structures.sh test pdb   
scripts/run_extract.sh
uv run scripts/make_fasta.py data/chains/test/*.cif --out-dir data/fasta/test

# Prediction for 1 protein
uv run scripts/predict.py data/fasta/test/10ZN_3.fasta --out-dir predictions/
# Prediction for all test proteins
for f in data/fasta/test/*.fasta; do
  uv run scripts/predict.py "$f" --out-dir predictions/test --seed 42
done

# Evaluation
scripts/install_tools.sh
uv run scripts/evaluate.py --pred-dir predictions/test --ref-dir data/chains/test --out-dir results/test --workers 8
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

### Stage 3: evaluation

**6. Tools: `install_tools.sh`**

```bash
scripts/install_tools.sh
```

- Compiles [TM-score](https://zhanggroup.org/TM-score/) from source into `tools/TMscore` and installs [OpenStructure](https://openstructure.org) from bioconda into `tools/ost` (needs `g++` and `conda`).

**7. Metrics: `evaluate.py` → `metrics.py`**

```bash
uv run scripts/evaluate.py --pred-dir predictions/test --ref-dir data/chains/test --out-dir results/test
```

- `metrics.write_reference_ca` takes the first model and first chain of the reference, keeps one CA per residue and numbers it by `label_seq_id` (SEQRES position). Predictions are numbered 1..L along SEQRES, so both tools can pair residues by number.
- `metrics.tm_score` runs `TMscore model ref`: **RMSD** (Å, over common residues), **TM-score** and **GDT_TS** (0–1, normalized by reference length).
- `metrics.lddt` runs `scripts/ost_lddt.py` in OpenStructure: global **lDDT** on CA atoms (`lDDTScorer(bb_only=True)`). `ost compare-structures --bb-lddt` gives 0 for CA-only models, because its chain mapper drops residues without a full backbone.
- **Output:** `results/<split>/metrics.csv` (`proteinID,RMSD,TM_score,GDT_TS,lDDT`), `distributions.png`, `vs_length.png`, `correlations.png`.
- `--save-pdb` also keeps `results/<split>/pdb/<id>_ref_ca.pdb` (CA reference) and `<id>_pred_lddt.pdb` (prediction with per-residue lDDT in the B-factor column, `-1` = residue not in the reference). Not tracked in git (~25 MB for test).

**8. Visualization: per-residue lDDT in PyMOL**

```bash
uv run scripts/evaluate.py --save-pdb
pymol results/test/pdb/10ZN_3_pred_lddt.pdb -d "set_name 10ZN_3_pred_lddt, pred" scripts/color_lddt.pml
```

- Colors the prediction from red (lDDT 0) through yellow to green (lDDT 1) with a fixed 0–1 scale, so colors are comparable between proteins; grey residues were not scored.
___
### Sequence encoding example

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
___
### Evaluation metrics

All metrics compare CA atoms of the prediction and the reference, paired by residue number (SEQRES position). `L` is the number of reference residues with a CA.

| Metric | Range | Better | What it measures |
|--------|-------|--------|------------------|
| RMSD | 0-inf Å | lower | Root-mean-square distance between paired CA atoms after optimal superposition. Dominated by the worst parts and grows with length. |
| TM-score | 0–1 | higher | Measures the global structural similarity between two 3D structures. < 0.17 is the level of unrelated structures; > 0.5 means the same fold. |
| GDT_TS | 0–1 | higher | Mean fraction of residues within 1, 2, 4 and 8 Å of the reference, each after its own best superposition. Fixed cutoffs make it easier to score high on short chains. |
| lDDT (CA) | 0–1 | higher | Superposition-free: for every pair of reference CA atoms closer than 15 Å, checks whether the predicted distance stays within 0.5, 1, 2 and 4 Å of the reference distance, and averages the fraction kept. Measures local accuracy; a random chain still gets ~0.2 from the fixed 3.8 Å distance between neighbours. |
