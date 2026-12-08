#!/usr/bin/env python3
# Wrappers around community-standard structure comparison tools.
# Install them first with scripts/install_tools.sh.
#
#   tm_score(model, reference) -> {"RMSD", "TM_score", "GDT_TS"}   TM-score program (Zhang lab)
#   lddt(model, reference)     -> CA-only lDDT                     OpenStructure (ost_lddt.py)
#
# Both tools pair residues by residue number. Predictions are numbered 1..L along the
# SEQRES sequence, so write_reference_ca() renumbers the reference by label_seq_id
# (its SEQRES position) to give both files the same numbering.
import re
import subprocess
from pathlib import Path

import gemmi

ROOT = Path(__file__).resolve().parent.parent
TMSCORE = ROOT / "tools" / "TMscore"
OST = ROOT / "tools" / "ost" / "bin" / "ost"
OST_LDDT = Path(__file__).resolve().parent / "ost_lddt.py"

TMSCORE_PATTERNS = {
    "RMSD": r"RMSD of\s+the common residues=\s*([\d.]+)",
    "TM_score": r"TM-score\s*=\s*([\d.]+)",
    "GDT_TS": r"GDT-TS-score\s*=\s*([\d.]+)",
}


def write_reference_ca(cif_path, pdb_path, chain_id="A"):
    """First model, first chain: one CA ATOM record per residue, numbered by label_seq_id.
    Returns the number of residues written."""
    st = gemmi.read_structure(str(cif_path))
    st.remove_alternative_conformations()
    chain = st[0][0]
    lines = []
    for res in chain.get_polymer():
        ca = res.find_atom("CA", "*")
        if ca is None or res.label_seq is None:
            continue
        x, y, z = ca.pos.tolist()
        lines.append(
            f"{'ATOM':<6}{len(lines) + 1:>5} {' CA ':<4}{'':1}{res.name:>3} {chain_id:1}{res.label_seq:>4}{'':1}   "
            f"{x:8.3f}{y:8.3f}{z:8.3f}{1.0:6.2f}{0.0:6.2f}          {'C':>2}{'':2}"
        )
    if not lines:
        raise ValueError(f"{cif_path}: no CA atoms in chain {chain.name}")
    n_residues = len(lines)
    lines.append("END")
    Path(pdb_path).write_text("\n".join(lines) + "\n")
    return n_residues


def tm_score(model_pdb, reference_pdb):
    """RMSD [Å] over common residues, TM-score and GDT_TS (0-1), normalized by reference length."""
    out = subprocess.run(
        [str(TMSCORE), str(model_pdb), str(reference_pdb)], capture_output=True, text=True, check=True
    ).stdout
    scores = {}
    for name, pattern in TMSCORE_PATTERNS.items():
        match = re.search(pattern, out)
        if match is None:
            raise RuntimeError(f"TMscore {model_pdb}: no {name} in output\n{out}")
        scores[name] = float(match.group(1))
    return scores


def lddt(model_pdb, reference_pdb, out_pdb=None):
    """Global lDDT on CA atoms only (OpenStructure lDDTScorer, bb_only=True), 0-1.
    With out_pdb, also writes the model with per-residue lDDT as B-factor."""
    extra = [str(out_pdb)] if out_pdb else []
    out = subprocess.run(
        [str(OST), str(OST_LDDT), str(model_pdb), str(reference_pdb), *extra],
        capture_output=True, text=True, check=True,
    ).stdout
    # ost prints progress lines first; the score is the last line
    return float(out.strip().splitlines()[-1])
