# CDK2: the four ATP poses that make the headline point. Run from this folder:
#   pymol -cq cdk2_atp_overlay.pml
# The crystal is already in the model frame (atp_redock_control.py put it there),
# so NOTHING is superposed here - moving a docked pose would hide the error the
# figure exists to show.
reinitialize
load ../../../data/structures/pdb/1hck.cif, xtal
load ../../../data/prepared/CDK2_apo.pdb, model
load ../../../data/prepared/prodigy/crystal.pdb, c_xtal
load ../../../data/prepared/prodigy/cofold.pdb, c_cofold
load ../../../data/prepared/prodigy/vina_top.pdb, c_vina_top
load ../../../data/prepared/prodigy/vina_best.pdb, c_vina_best

hide everything
show cartoon, model
color grey80, model
set cartoon_transparency, 0.55

# each ATP copy, coloured as in the poster figures
select atp_xtal,  c_xtal and resn ATP
select atp_cof,   c_cofold and resn ATP
select atp_top,   c_vina_top and resn ATP
select atp_best,  c_vina_best and resn ATP
show sticks, atp_xtal or atp_cof or atp_top or atp_best
color black,   atp_xtal
color marine,  atp_cof
color red,     atp_top
color green,   atp_best

# the hinge pair every model reproduces: N1 to Leu83 N, N6 to Glu81 O
show sticks, model and resi 81+83+33+145
color grey40, model and resi 81+83+33+145
distance hinge1, atp_cof and name N1, model and resi 83 and name N
distance hinge2, atp_cof and name N6, model and resi 81 and name O
color grey30, hinge1 or hinge2

orient atp_xtal
turn x, -15
set ray_opaque_background, 0
png cdk2_atp_overlay.png, width=2000, height=1500, dpi=300, ray=1
# black = 1HCK crystal | marine = AF3 co-fold (0.39 A)
# red = Vina top-SCORED (2.42 A) | green = Vina closest, rank 7 of 9 (0.42 A)
