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

load /home/umar/hfpo_da_project/04_md/data/Fenofibric_acid_human_6LX4/analysis/representative/complex_rep.pdb, feno

select lig, resn UNL
select pocket, feno and resi 273+276+277+280+314+317+318+321+354+355+440+444+460+464

hide everything
show cartoon, feno
color grey80, feno
show sticks, pocket
color orange, pocket
show sticks, lig
color teal, lig
util.cnc("lig")
set stick_radius, 0.18, lig
set stick_radius, 0.13, pocket

remove hydrogens

orient lig
zoom lig, 4
turn y, 20
turn x, -10

ray 2400, 1800
png /home/umar/hfpo_da_project/05_figures/phaseD_structure/fig_phaseD_overview_feno.png, dpi=600
