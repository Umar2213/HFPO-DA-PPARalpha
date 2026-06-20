reinitialize
bg_color white
set ray_shadows, 0
set ambient, 0.45
set specular, 0.25
set ray_trace_mode, 1
set ray_trace_color, gray20
set antialias, 2
set cartoon_transparency, 0.35
set cartoon_side_chain_helper, 1
set ray_opaque_background, 0

load /home/umar/hfpo_da_project/04_md/data/HFPO-DA_human_6LX4/analysis/representative/complex_rep.pdb, human
load /home/umar/hfpo_da_project/04_md/data/HFPO-DA_goat_AF/analysis/representative/complex_rep.pdb, goat
load /home/umar/hfpo_da_project/04_md/data/Fenofibric_acid_human_6LX4/analysis/representative/complex_rep.pdb, feno

cealign human, goat
cealign human, feno

# HUMAN (human numbering)
hide everything, human
show cartoon, human
color grey80, human
select pock_h, human and resi 273+276+277+280+314+317+318+321+354+355+440+444+460+464
show sticks, pock_h
color orange, pock_h
show sticks, human and resn UNL
color teal, human and resn UNL
util.cnc("human and resn UNL")
set stick_radius, 0.18, human and resn UNL
set stick_radius, 0.13, pock_h

# GOAT (human numbering + 2)
hide everything, goat
show cartoon, goat
color grey80, goat
select pock_g, goat and resi 275+278+279+282+316+319+320+323+356+357+442+446+462+466
show sticks, pock_g
color orange, pock_g
show sticks, goat and resn UNL
color teal, goat and resn UNL
util.cnc("goat and resn UNL")
set stick_radius, 0.18, goat and resn UNL
set stick_radius, 0.13, pock_g

# FENO (human numbering)
hide everything, feno
show cartoon, feno
color grey80, feno
select pock_f, feno and resi 273+276+277+280+314+317+318+321+354+355+440+444+460+464
show sticks, pock_f
color orange, pock_f
show sticks, feno and resn UNL
color teal, feno and resn UNL
util.cnc("feno and resn UNL")
set stick_radius, 0.18, feno and resn UNL
set stick_radius, 0.13, pock_f

hide (hydro)

# one camera, locked off the human ligand
disable goat
disable feno
enable human
orient human and resn UNL
zoom human and resn UNL, 6
turn y, 25
turn x, -8

ray 2400, 1800
png /home/umar/hfpo_da_project/05_figures/phaseD_structure/fig_phaseD_overview_human.png, dpi=600

disable human
enable goat
ray 2400, 1800
png /home/umar/hfpo_da_project/05_figures/phaseD_structure/fig_phaseD_overview_goat.png, dpi=600

disable goat
enable feno
ray 2400, 1800
png /home/umar/hfpo_da_project/05_figures/phaseD_structure/fig_phaseD_overview_feno.png, dpi=600
