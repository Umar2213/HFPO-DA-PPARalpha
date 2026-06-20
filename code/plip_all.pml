bg_color white
set ray_shadows, 0
set antialias, 2
set ray_opaque_background, 0
set ray_trace_mode, 1
set ray_trace_color, gray20
set ambient, 0.5
set cartoon_transparency, 0.6
set cartoon_side_chain_helper, 1
set dash_color, yellow
set dash_width, 3.5
set label_size, 16
set label_color, black

python
systems = [
    ("HFPO-DA_human_6LX4",         "human", "273+280+314+440"),
    ("HFPO-DA_goat_AF",            "goat",  "275+282+316+466"),
    ("Fenofibric_acid_human_6LX4", "feno",  "273+277+321+354+358+440+444+456+464"),
]
base = "/home/umar/hfpo_da_project/04_md/data"
out  = "/home/umar/hfpo_da_project/05_figures/phaseD_structure"
for d, tag, res in systems:
    cmd.delete("all")
    rep = f"{base}/{d}/analysis/representative"
    cmd.load(f"{rep}/complex_rep.pdb", "cpx")
    cmd.remove("resn UNL and hydro")
    cmd.select("lig", "cpx and resn UNL")
    cmd.select("key", f"cpx and resi {res}")
    cmd.hide("everything")
    cmd.show("cartoon", "cpx")
    cmd.color("grey80", "cpx")
    cmd.show("sticks", "key")
    cmd.color("orange", "key")
    cmd.show("sticks", "lig")
    cmd.color("teal", "lig")
    cmd.util.cnc("lig")
    cmd.set("stick_radius", 0.2, "lig")
    cmd.set("stick_radius", 0.15, "key")
    # polar contacts (H-bonds) between ligand and key residues
    cmd.distance("hb", "lig", "key and (elem N+O)", 3.6, mode=2)
    cmd.hide("labels", "hb")
    # residue labels at CA
    cmd.label("key and name CA", '"%s%s" % (resn, resi)')
    cmd.orient("lig")
    cmd.zoom("lig", 5)
    cmd.ray(2400, 1800)
    cmd.png(f"{out}/fig_phaseD_plip_{tag}.png", dpi=600)
python end
