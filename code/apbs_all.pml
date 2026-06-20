bg_color white
set ray_shadows, 0
set antialias, 2
set ray_opaque_background, 0
set surface_quality, 1
set two_sided_lighting, 1
set ray_interior_color, grey70
set ambient, 0.55
set transparency, 0.25

python
systems = [
    ("HFPO-DA_human_6LX4",        "human"),
    ("HFPO-DA_goat_AF",           "goat"),
    ("Fenofibric_acid_human_6LX4","feno"),
]
base = "/home/umar/hfpo_da_project/04_md/data"
out  = "/home/umar/hfpo_da_project/05_figures/phaseD_structure"
for d, tag in systems:
    cmd.delete("all")
    rep = f"{base}/{d}/analysis/representative"
    cmd.load(f"{rep}/protein_rep.pqr", "prot")
    cmd.load(f"{rep}/protein_rep.pqr.dx", "emap")
    cmd.load(f"{rep}/complex_rep.pdb", "cpx")
    cmd.create("lig", "cpx and resn UNL")
    cmd.delete("cpx")
    cmd.remove("lig and hydro")
    cmd.ramp_new("ele", "emap", [-5, 0, 5], ["red", "white", "blue"])
    cmd.hide("everything")
    cmd.show("surface", "prot")
    cmd.set("surface_color", "ele", "prot")
    cmd.set("surface_ramp_above_mode", 1)
    cmd.show("sticks", "lig")
    cmd.color("teal", "lig")
    cmd.util.cnc("lig")
    cmd.set("stick_radius", 0.2, "lig")
    cmd.orient("lig")
    cmd.zoom("lig", 8)
    cmd.ray(2400, 1800)
    cmd.png(f"{out}/fig_phaseD_apbs_{tag}.png", dpi=600)
python end
