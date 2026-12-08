#!/usr/bin/env ost
# Usage (runs in the OpenStructure interpreter, not the uv venv):
#   tools/ost/bin/ost scripts/ost_lddt.py <model.pdb> <reference.pdb> [<out.pdb>]
#
# Prints the global CA-only lDDT (0-1). Called by metrics.lddt().
# With <out.pdb>, also saves the model with per-residue lDDT in the B-factor column
# (-1 for residues missing from the reference), e.g. for `spectrum b` in PyMOL.
# `ost compare-structures --bb-lddt` cannot be used for CA-only files: its chain
# mapper drops residues without a full backbone (N, CA, C, CB), so nothing is scored.
# This calls the same lDDTScorer directly with bb_only=True (CA atoms only).
# Residues are paired by residue number in chain "A" of both files.
import sys

from ost import io
from ost.mol.alg.lddt import lDDTScorer

model_path, reference_path = sys.argv[1:3]
out_path = sys.argv[3] if len(sys.argv) > 3 else None
model = io.LoadPDB(model_path)
reference = io.LoadPDB(reference_path)

scorer = lDDTScorer(reference, bb_only=True)
# Names can differ for the same position (MSE in reference vs MET in model, UNK)
score, local = scorer.lDDT(model, chain_mapping={"A": "A"}, check_resnames=False)

if out_path:
    # local has one value per model residue, None if not scored
    for res, value in zip(model.residues, local):
        for atom in res.atoms:
            atom.b_factor = -1.0 if value is None else value
    io.SavePDB(model, out_path)
print(score)
