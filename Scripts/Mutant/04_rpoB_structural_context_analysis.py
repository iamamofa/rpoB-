from pymol import cmd
import csv
import os
import numpy as np

# =====================================
# INIT (CLEAN + BEAUTIFUL DEFAULTS)
# =====================================

cmd.reinitialize()
cmd.bg_color("white")

cmd.set("antialias", 2)
cmd.set("ray_opaque_background", 0)
cmd.set("depth_cue", 0)
cmd.set("cartoon_fancy_helices", 1)
cmd.set("cartoon_smooth_loops", 1)
cmd.set("cartoon_highlight_color", "white")
cmd.set("specular", 0.25)
cmd.set("shininess", 20)
cmd.set("ambient", 0.25)
cmd.set("direct", 0.85)

os.makedirs("outputs/tables", exist_ok=True)
os.makedirs("outputs/figures", exist_ok=True)

# =====================================
# LOAD STRUCTURE
# =====================================

cmd.load("5UHB.pdb", "rnap")
cmd.create("rpoB", "chain D")
cmd.hide("everything", "all")

# =====================================
# PROTEIN BEAUTY COLORING
# =====================================

cmd.show("cartoon", "rpoB")
cmd.spectrum("count", "rainbow", "rpoB")

# soft surface depth layer
cmd.show("surface", "rpoB")
cmd.color("lightblue", "rpoB")
cmd.set("transparency", 0.45)

# =====================================
# RRDR (HOTSPOT)
# =====================================

RRDR_START = 426
RRDR_END = 452

cmd.select("RRDR", f"rpoB and resi {RRDR_START}-{RRDR_END}")

cmd.show("sticks", "RRDR")
cmd.color("gold", "RRDR")
cmd.set("stick_radius", 0.35, "RRDR")

# =====================================
# LIGAND (AUTO DETECTION)
# =====================================

cmd.select("rif", "hetatm and not resn HOH")
cmd.show("sticks", "rif")
cmd.color("forest", "rif")
cmd.set("stick_radius", 0.35, "rif")
cmd.set("stick_ball", 1, "rif")

# =====================================
# LIGAND CENTROID (ROBUST)
# =====================================

lig_model = cmd.get_model("rif")

if len(lig_model.atom) == 0:
    raise ValueError("Ligand not found in structure!")

coords = np.array([a.coord for a in lig_model.atom])
centroid = coords.mean(axis=0)

cmd.pseudoatom("rif_centroid", pos=list(centroid))
cmd.show("spheres", "rif_centroid")
cmd.color("yellow", "rif_centroid")
cmd.set("sphere_scale", 0.8, "rif_centroid")
cmd.set("sphere_transparency", 0.15, "rif_centroid")

# =====================================
# MUTATIONS (CLEAN + SAFE)
# =====================================

mutations = {
    "V170": 170,
    "I491": 491
}

results = []

for mut, resi in mutations.items():

    sel = f"rpoB and resi {resi} and name CA"

    if cmd.count_atoms(sel) == 0:
        print(f"Warning: residue {resi} not found")
        continue

    cmd.show("spheres", sel)
    cmd.set("sphere_scale", 0.6, sel)

    if mut == "V170":
        cmd.color("orange", sel)
    else:
        cmd.color("cyan", sel)

    # distance to centroid
    dist = cmd.get_distance(sel, "rif_centroid")

    if RRDR_START <= resi <= RRDR_END:
        classification = "RRDR mutation"
    elif dist <= 20:
        classification = "Near active site"
    else:
        classification = "Distal"

    results.append([mut, resi, dist, classification])

    cmd.label(sel, f'"{mut}"')

# =====================================
# LABEL STYLE (PUBLICATION)
# =====================================

cmd.set("label_color", "white")
cmd.set("label_outline_color", "black")
cmd.set("label_size", 22)
cmd.set("label_font_id", 7)
cmd.set("float_labels", 1)

# =====================================
# CAMERA SETUP
# =====================================

cmd.zoom("rpoB or rif", 15)
cmd.set("orthoscopic", 1)

# =====================================
# OUTPUT DATA
# =====================================

with open("outputs/tables/rrdr_classification.csv", "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["Mutation", "Residue", "Distance_to_Centroid", "Classification"])
    w.writerows(results)

# =====================================
# FINAL RENDER (HIGH QUALITY)
# =====================================

cmd.set("ray_trace_mode", 1)
cmd.set("specular", 0.3)
cmd.set("shininess", 25)

cmd.png(
    "outputs/figures/beautiful_rpoB_rrdr.png",
    width=3200,
    height=2400,
    dpi=300,
    ray=1
)

cmd.save("outputs/figures/beautiful_rpoB_scene.pse")

print("DONE: BEAUTIFUL STRUCTURE GENERATED ✨")