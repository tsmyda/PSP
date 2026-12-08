# Usage (in PyMOL, from the project root):
#   load results/test/pdb/<id>_pred_lddt.pdb, pred
#   @scripts/color_lddt.pml
#
# Colors object "pred" by per-residue CA lDDT stored in the B-factor column
# (written by `evaluate.py --save-pdb`): red = 0, yellow, green = 1;
# grey = -1, residues missing from the reference (not scored).
hide everything, pred
# CA-only file: draw the cartoon through CA atoms
set cartoon_trace_atoms, 1
show cartoon, pred
show spheres, pred
set sphere_scale, 0.4
spectrum b, red_yellow_green, pred and b > -0.5, minimum=0, maximum=1
color grey70, pred and b < -0.5
orient pred
