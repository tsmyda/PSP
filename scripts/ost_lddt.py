#!/usr/bin/env ost
# Usage (runs in the OpenStructure interpreter, not the uv venv):
#   tools/ost/bin/ost scripts/ost_lddt.py <model.pdb> <reference.pdb>
#
# Prints the global CA-only lDDT (0-1). Called by metrics.lddt().
# `ost compare-structures --bb-lddt` cannot be used for CA-only files: its chain
# mapper drops residues without a full backbone (N, CA, C, CB), so nothing is scored.
# This calls the same lDDTScorer directly with bb_only=True (CA atoms only).
# Residues are paired by residue number in chain "A" of both files.
import sys

from ost import io
from ost.mol.alg.lddt import lDDTScorer

model_path, reference_path = sys.argv[1:3]
model = io.LoadPDB(model_path)
reference = io.LoadPDB(reference_path)

scorer = lDDTScorer(reference, bb_only=True)
# Names can differ for the same position (MSE in reference vs MET in model, UNK)
score, _ = scorer.lDDT(model, chain_mapping={"A": "A"}, check_resnames=False)
print(score)
