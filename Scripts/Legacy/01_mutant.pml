# Load structure

load 5UHB.pdb, complex

# Keep full complex copy

create full_complex, complex

# rpoB is chain C in 5UHB

create rpoB_chainC, chain C

# =====================================

# BEAUTIFUL VISUALIZATION SETTINGS

# =====================================

bg_color white
hide everything, all

# Show protein cartoon

show cartoon, rpoB_chainC

# Rainbow coloring

spectrum count, rainbow, rpoB_chainC

# Smooth rendering

set cartoon_fancy_helices, 1
set cartoon_highlight_color, grey50
set antialias, 2
set ray_shadows, off

# =====================================

# Highlight mutation sites

# =====================================

show sticks, rpoB_chainC and resi 170+491

# V170 site

color brightorange, rpoB_chainC and resi 170

# I491 site

color tv_red, rpoB_chainC and resi 491

# Better stick appearance

set stick_radius, 0.28
set sphere_scale, 0.32

# =====================================

# BEAUTIFUL WHITE LABELS

# =====================================

# Apply labels

label rpoB_chainC and resi 170 and name CA, "V170F mutation site"
label rpoB_chainC and resi 491 and name CA, "I491F mutation site"

# White label styling

set label_color, white
set label_size, 28
set label_font_id, 7

# Black outline improves visibility

set label_outline_color, black

# Floating labels

set float_labels, on

# Adjust label position

set label_position, (2,2,2)

# =====================================

# Add hydrogens

# =====================================

h_add rpoB_chainC

# =====================================

# Create output directories

# =====================================

system mkdir -p ../models
system mkdir -p ../mutants
system mkdir -p ../figures

# =====================================

# Save WT structure

# =====================================

save ../models/WT_rpoB_chainC.pdb, rpoB_chainC

# =====================================

# Create I491F mutant

# =====================================

create I491F_rpoB, rpoB_chainC

alter /I491F_rpoB//C/491/, resn='PHE'
rebuild

show sticks, I491F_rpoB and resi 491
color hotpink, I491F_rpoB and resi 491

save ../mutants/I491F_rpoB_chainC.pdb, I491F_rpoB

# =====================================

# Create V170F mutant

# =====================================

create V170F_rpoB, rpoB_chainC

alter /V170F_rpoB//C/170/, resn='PHE'
rebuild

show sticks, V170F_rpoB and resi 170
color marine, V170F_rpoB and resi 170

save ../mutants/V170F_rpoB_chainC.pdb, V170F_rpoB

# =====================================

# FINAL FIGURE SETTINGS

# =====================================

hide everything, all

show cartoon, rpoB_chainC
spectrum count, rainbow, rpoB_chainC

show sticks, rpoB_chainC and resi 170+491

# Mutation colors

color brightorange, rpoB_chainC and resi 170
color tv_red, rpoB_chainC and resi 491

# Re-apply labels

label rpoB_chainC and resi 170 and name CA, "V170F mutation site"
label rpoB_chainC and resi 491 and name CA, "I491F mutation site"

# White label settings

set label_color, white
set label_outline_color, black

# Nice orientation

orient rpoB_chainC and resi 170+491
zoom rpoB_chainC and resi 170+491, 15

# Rendering quality

set ray_trace_mode, 1
set specular, 0.3
set ambient, 0.5
set direct, 0.8

# Save PyMOL session

save ../models/rpoB_mutants_session.pse

# Export publication-quality figure

png ../figures/rpoB_labeled_mutation_sites.png, width=3200, height=2400, dpi=300, ray=1

quit
