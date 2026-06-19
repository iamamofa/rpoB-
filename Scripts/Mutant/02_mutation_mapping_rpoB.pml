# =====================================
# BEAUTIFUL MUTATION + RIFAMPICIN MAP (5UHB)
# =====================================

load 5UHB.pdb, complex

hide everything, all
bg_color black
set ray_opaque_background, off

# =====================================
# GLOBAL RENDER STYLE (IMPORTANT)
# =====================================

set antialias, 3
set ray_shadows, off
set ambient, 0.25
set specular, 0.6
set shininess, 80
set cartoon_fancy_helices, on
set cartoon_smooth_loops, on
set cartoon_highlight_color, white

# =====================================
# EXTRACT rpoB (CHAIN D)
# =====================================

create rpoB, complex and chain D
show cartoon, rpoB

# BEAUTIFUL MODERN RAINBOW
spectrum count, rainbow_rev, rpoB
set cartoon_transparency, 0.05

# =====================================
# LIGAND (FIXED: REAL SELECTION)
# Rifampicin is HETATM in 5UHB → select by organic
# =====================================

select rif, organic
show sticks, rif
color hotpink, rif

set stick_radius, 0.45
set stick_ball, on
set stick_ball_ratio, 2.0

# glow effect for ligand
create rif_glow, rif
show spheres, rif_glow
set sphere_scale, 1.5
color magenta, rif_glow
set transparency, 0.7, rif_glow

# =====================================
# MUTATION SITES (HIGH VISUAL IMPACT)
# =====================================

select V170, rpoB and resi 170 and name CA
select I491, rpoB and resi 491 and name CA

show spheres, V170
show spheres, I491
set sphere_scale, 1.0

color yellow, V170
color cyan, I491

# glow rings
create V170_glow, V170
create I491_glow, I491

show spheres, V170_glow
show spheres, I491_glow
set sphere_scale, 1.8

color red, V170_glow
color blue, I491_glow
set transparency, 0.65, V170_glow
set transparency, 0.65, I491_glow

# =====================================
# NEIGHBORHOOD (COLORFUL CONTEXT)
# =====================================

select V170_neighbors, byres (rpoB and resi 170 around 5)
select I491_neighbors, byres (rpoB and resi 491 around 5)

show sticks, V170_neighbors
show sticks, I491_neighbors

set stick_radius, 0.25
set stick_transparency, 0.2

color orange, V170_neighbors
color marine, I491_neighbors

# extra vibrancy layering
util.cnc V170_neighbors
util.cnc I491_neighbors

# =====================================
# DISTANCE LINES (NOW FIXED)
# =====================================

distance V170_to_rif, V170, rif
distance I491_to_rif, I491, rif

set dash_color, yellow
set dash_width, 5
set dash_gap, 0.3

# =====================================
# SURFACE (COVER FIGURE LOOK)
# =====================================

show surface, rpoB
set transparency, 0.75, rpoB
color grey80, rpoB

# pocket enhancement coloring
color wheat, V170_neighbors
color skyblue, I491_neighbors

# =====================================
# LABELS (MODERN STYLE)
# =====================================

label V170 and name CA, "V170"
label I491 and name CA, "I491"

set label_color, white
set label_outline_color, black
set label_size, 36
set label_font_id, 7

# =====================================
# CAMERA + DEPTH (IMPORTANT FOR BEAUTY)
# =====================================

orient rpoB
zoom (V170 or I491 or rif), 8

set depth_cue, 1
set fog, 0.2

# =====================================
# FINAL RENDER
# =====================================

system mkdir -p ../figures

ray 3200, 2200
png ../figures/rpoB_MUTATION_RIFAMPICIN_BEAUTY.png, dpi=300

save ../figures/rpoB_BEAUTY.pse

quit