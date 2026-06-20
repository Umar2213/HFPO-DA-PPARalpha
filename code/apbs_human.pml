reinitialize
bg_color white
set ray_shadows, 0
set antialias, 2
set ray_opaque_background, 0
set surface_quality, 1

# protein (carries radii) + the APBS potential map
load /home/umar/hfpo_da_project/04_md/data/HFPO-DA_human_6LX4/analysis/representative/protein_rep.pqr, prot
load /home/umar/hfpo_da_project/04_md/data/HFPO-DA_human_6LX4/analysis/representative/protein_rep.pqr.dx, apbs_map

# ligand from the complex (pqr is protein-only; coords match)
load /home/umar/hfpo_da_project/04_md/data/HFPO-DA_human_6LX4/analysis/representative/complex_rep.pdb, cpx
create lig, cpx and resn UNL
delete cpx

# electrostatic ramp in kT/e (red = negative, blue = positive)
ramp_new ele, apbs_map, [-5, 0, 5], [red, white, blue]

hide everything
show surface, prot
set surface_color, ele, prot
set surface_ramp_above_mode, 1
set transparency, 0.25

show sticks, lig
color teal, lig
util.cnc("lig")
remove hydrogens
set stick_radius, 0.2, lig

orient lig
zoom lig, 9

ray 2400, 1800
png /home/umar/hfpo_da_project/05_figures/phaseD_structure/fig_phaseD_apbs_human.png, dpi=600
