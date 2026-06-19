from pymol import cmd
import csv
import os
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns

# =====================================
# INIT
# =====================================

cmd.reinitialize()
cmd.bg_color("white")
cmd.set("antialias", 2)

os.makedirs("outputs/figures", exist_ok=True)
os.makedirs("outputs/tables", exist_ok=True)
os.makedirs("outputs/models", exist_ok=True)

# =====================================
# LOAD STRUCTURE
# =====================================

cmd.load("5UHB.pdb", "complex")

# =====================================
# DETECT MAIN PROTEIN CHAIN
# =====================================

model = cmd.get_model("complex")

chain_counts = {}
for a in model.atom:
    chain_counts[a.chain] = chain_counts.get(a.chain, 0) + 1

rpoB_chain = max(chain_counts, key=chain_counts.get)
print("Detected rpoB chain:", rpoB_chain)

cmd.create("rpoB", f"chain {rpoB_chain}")

# =====================================
# LIGAND DETECTION
# =====================================

cmd.select("ligand", "hetatm and not resn HOH")
cmd.show("sticks", "ligand")
cmd.color("green", "ligand")

lig_model = cmd.get_model("ligand")
lig_resname = lig_model.atom[0].resn if lig_model.atom else "UNKNOWN"
print("Detected ligand:", lig_resname)

# =====================================
# LIGAND CENTROID (NO ATOM GUESSING)
# =====================================

lig_coords = np.array([atom.coord for atom in lig_model.atom])
lig_centroid = lig_coords.mean(axis=0)

print("Ligand centroid:", lig_centroid)

# create pseudoatom at centroid
cmd.pseudoatom("lig_centroid", pos=list(lig_centroid))
cmd.hide("everything", "lig_centroid")
cmd.show("spheres", "lig_centroid")
cmd.color("yellow", "lig_centroid")
cmd.set("sphere_scale", 0.6, "lig_centroid")

# =====================================
# VISUALIZATION BASE
# =====================================

cmd.hide("everything", "all")
cmd.show("cartoon", "rpoB")
cmd.spectrum("count", "rainbow", "rpoB")

# =====================================
# MUTATION PANEL
# =====================================

mutations = {
    "V170": 170,
    "I491": 491
}

csv_data = []
distance_matrix = {}

for name, resi in mutations.items():

    sel = f"rpoB and resi {resi} and name CA"

    cmd.show("spheres", sel)

    cmd.color("red" if name == "V170" else "blue", sel)

    # distance to ligand centroid
    dist = None
    if cmd.count_atoms(sel) > 0:
        dist = cmd.get_distance(sel, "lig_centroid")

    # store matrix
    distance_matrix[name] = dist

    # neighborhood
    neigh = f"{name}_neighbors"
    cmd.select(neigh, f"byres (rpoB and resi {resi} around 5)")
    cmd.show("sticks", neigh)

    csv_data.append([name, resi, lig_resname, dist])

# =====================================
# INTERACTION MAPPING
# =====================================

# H-bonds
cmd.distance("HBonds",
             "rpoB and (donor or acceptor)",
             "ligand",
             cutoff=3.5,
             mode=2)

cmd.set("dash_color", "cyan")

# Hydrophobic contacts (approximation)
cmd.select("hydrophobic_res",
           "rpoB within 4.0 of ligand and resn ALA+VAL+LEU+ILE+MET+PHE+TRP+PRO")

cmd.show("sticks", "hydrophobic_res")
cmd.color("orange", "hydrophobic_res")

# =====================================
# RMSD (basic mutant simulation)
# =====================================

cmd.create("WT", "rpoB")
cmd.create("MUT", "rpoB")

cmd.alter("MUT and resi 170", "resn='PHE'")
cmd.alter("MUT and resi 491", "resn='PHE'")
cmd.rebuild()

rmsd = cmd.align("MUT", "WT")[0]
print("RMSD WT vs MUT:", rmsd)

# =====================================
# SURFACE VIEW
# =====================================

cmd.show("surface", "rpoB")
cmd.color("gray70", "rpoB")
cmd.set("transparency", 0.4)

# =====================================
# LABELS
# =====================================

cmd.label("rpoB and resi 170 and name CA", '"V170"')
cmd.label("rpoB and resi 491 and name CA", '"I491"')

cmd.set("label_color", "white")
cmd.set("label_outline_color", "black")

# =====================================
# SAVE STRUCTURE + SESSION
# =====================================

cmd.save("outputs/models/rpoB_session.pse")

# =====================================
# EXPORT CSV
# =====================================

with open("outputs/tables/mutation_distances.csv", "w", newline="") as f:
    writer = csv.writer(f)
    writer.writerow(["Mutation", "Residue", "Ligand", "Distance_to_Centroid"])
    writer.writerows(csv_data)

# =====================================
# HEATMAP (PUBLICATION-READY)
# =====================================

labels = list(distance_matrix.keys())
values = np.array([distance_matrix[k] for k in labels]).reshape(-1, 1)

plt.figure(figsize=(5, 3))
sns.heatmap(values,
            annot=True,
            xticklabels=["Ligand"],
            yticklabels=labels,
            cmap="coolwarm",
            linewidths=0.5)

plt.title("Mutation–Ligand Distance Heatmap")
plt.tight_layout()
plt.savefig("outputs/figures/mutation_heatmap.png", dpi=300)
plt.close()

# =====================================
# FINAL OUTPUT
# =====================================

print("DONE: Full structural + interaction + scoring pipeline complete")