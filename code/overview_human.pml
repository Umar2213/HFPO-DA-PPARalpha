# overview_human.pml  -- run headless: pymol -cq overview_human.pml
reinitialize

load /home/umar/hfpo_da_project/04_md/data/HFPO-DA_human_6LX4/analysis/representative/complex_rep.pdb, cpx

select lig, resn UNL
select pocket, cpx and resi 273+276+277+280+314+317+318+321+354+355+440+444+460+464

hide everything
show cartoon, cpx
color grey80, cpx
show sticks, pocket
color orange, pocket
show sticks, lig
color teal, lig
util.cnc("lig")

# remove H clutter
hide (hydro)

# reveal pocket through backbone
set cartoon_transparency, 0.35
set cartoon_side_chain_helper, 1

# lighting
bg_color white
set ray_shadows, 0
set ambient, 0.45
set specular, 0.25
set ray_trace_mode, 1
set ray_trace_color, gray20
set antialias, 2

# stick weights
set stick_radius, 0.18, lig
set stick_radius, 0.13, pocket

# framing
orient lig
zoom lig, 6
turn y, 25
turn x, -8

# render (transparent bg; change 0 to 1 for white)
set ray_opaque_background, 0
ray 2400, 1800
png /home/umar/hfpo_da_project/05_figures/phaseD_structure/fig_phaseD_overview_human.png, dpi=600
