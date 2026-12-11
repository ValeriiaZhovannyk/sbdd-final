# TSSK6, the top-ranked target: apo receptor, the co-folded ATP that defines the
# docking box, and the hinge pair. Run from this folder:
#   pymol -cq tssk6_pocket.pml
reinitialize
load ../../../data/prepared/TSSK6_apo.pdb, tssk6
load ../../../data/prepared/TSSK6_ATP_ref.sdf, atp

hide everything
show cartoon, tssk6
color grey80, tssk6
show sticks, atp
color marine, atp

# hinge: Ala93 donates to ATP N1, Glu91 C=O accepts from N6 (measured, af3_qc.py)
select hinge, tssk6 and resi 91+93
show sticks, hinge
color orange, hinge
# catalytic machinery: beta3 Lys, HRD135, DFG154
select cat, tssk6 and resi 135+154
show sticks, cat
color salmon, cat

select pocket, byres (tssk6 within 4.5 of atp)
show surface, pocket
set transparency, 0.6
color palecyan, pocket

orient atp
set ray_opaque_background, 0
png tssk6_pocket.png, width=2000, height=1500, dpi=300, ray=1
