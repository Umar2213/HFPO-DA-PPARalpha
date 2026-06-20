bg_color white
set ray_shadows, 0
set antialias, 2
set ray_opaque_background, 0
set surface_quality, 1
set two_sided_lighting, 1
set ray_interior_color, grey80
set ambient, 0.55
set transparency, 0.5
set transparency_mode, 1

load /home/umar/hfpo_da_project/04_md/data/HFPO-DA_human_6LX4/analysis/representative/protein_rep.pqr, prot
load /home/umar/hfpo_da_project/04_md/data/HFPO-DA_human_6LX4/analysis/representative/protein_rep.pqr.dx, emap
load /home/umar/hfpo_da_project/04_md/data/HFPO-DA_human_6LX4/analysis/representative/complex_rep.pdb, cpx
create lig, cpx and resn UNL
delete cpx
remove lig and hydro

ramp_new ele, emap, [-5, 0, 5], [red, white, blue]
hide everything
show surface, prot
set surface_color, ele, prot
set surface_ramp_above_mode, 1
show sticks, lig
color teal, lig
util.cnc("lig")
set stick_radius, 0.25, lig

orient lig
zoom lig, 11
ray 2400, 1800
png /home/umar/hfpo_da_project/05_figures/phaseD_structure/fig_supp_apbs_human.png, dpi=600
