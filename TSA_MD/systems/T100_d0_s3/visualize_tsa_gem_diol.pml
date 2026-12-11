# PyMOL visualization script: TSA gem-diol (C10, O11, O12)
# Usage:  pymol visualize_tsa_gem_diol.pml
#    or:  load this file from File > Run Script inside PyMOL
#
# Color scheme
#   C10  — yellow sphere   (gem-diol carbon, site of water attack)
#   O11  — cyan sphere     (gem-diol OH1, on C09 adjacent to C10)
#   O12  — magenta sphere  (gem-diol OH2, directly on C10; TSA-only)
#   O05  — orange sphere   (α-keto, Zn-coord in bidentate mode)
#   O07  — lime sphere     (carboxylate, primary Zn anchor in TSA)
#   O08  — salmon sphere   (carboxylate, Zn anchor in HVS monodentate)
#   all other C — slate

# ── Load ──────────────────────────────────────────────────────────────────
load /global/home/hpc4763/RFdiffusion2/TSA_MD/systems/T100_d0_s3/chain_B_tsa.pdb, TSA

# ── Base representation ───────────────────────────────────────────────────
hide everything, TSA
show sticks, TSA
set stick_radius, 0.14

# default element coloring first
color slate,   TSA and elem C
color red,     TSA and elem O
color white,   TSA and elem H

# ── Highlight key atoms as spheres ────────────────────────────────────────
# gem-diol carbon C10
select C10_sel,  TSA and name C10
color yellow,   C10_sel
show spheres,   C10_sel
set sphere_scale, 0.35, C10_sel

# gem-diol O11 (on C09, adjacent to C10)
select O11_sel,  TSA and name O11
color cyan,     O11_sel
show spheres,   O11_sel
set sphere_scale, 0.30, O11_sel

# gem-diol O12 (directly on C10; TSA extra atom)
select O12_sel,  TSA and name O12
color magenta,  O12_sel
show spheres,   O12_sel
set sphere_scale, 0.30, O12_sel

# alpha-keto O05 (Zn coord in native bidentate)
select O05_sel,  TSA and name O05
color orange,   O05_sel
show spheres,   O05_sel
set sphere_scale, 0.27, O05_sel

# carboxylate O07 (primary Zn anchor in TSA — 2.01 Å)
select O07_sel,  TSA and name O07
color limegreen, O07_sel
show spheres,   O07_sel
set sphere_scale, 0.27, O07_sel

# carboxylate O08 (Zn anchor in HVS monodentate — 1.99 Å)
select O08_sel,  TSA and name O08
color salmon,   O08_sel
show spheres,   O08_sel
set sphere_scale, 0.27, O08_sel

# ── Atom labels ───────────────────────────────────────────────────────────
set label_size,      20
set label_font_id,   7
set label_color,     white

label C10_sel, "C10\n(gem-diol C)"
label O11_sel, "O11\n(gem-OH 1)"
label O12_sel, "O12\n(gem-OH 2)"
label O05_sel, "O05\n(α-keto)"
label O07_sel, "O07\n(COO⁻, Zn TSA)"
label O08_sel, "O08\n(COO⁻, Zn HVS)"

# ── Distance measurements (gem-diol C-O bonds) ────────────────────────────
distance d_C10_O11, TSA and name C10, TSA and name O11
distance d_C10_O12, TSA and name C10, TSA and name O12
distance d_C09_O11, TSA and name C09, TSA and name O11   # confirm O11 is on C09

set dash_color, cyan,    d_C10_O11
set dash_color, magenta, d_C10_O12
set dash_color, cyan,    d_C09_O11
set dash_gap,   0.0
set dash_width, 2.5

# ── Display settings ──────────────────────────────────────────────────────
bg_color black
set antialias,           2
set depth_cue,           0
set ray_shadows,         0
set ray_opaque_background, 0

# ── Orient on the gem-diol region ────────────────────────────────────────
orient TSA and (name C10 or name O11 or name O12 or name C09)
zoom   TSA and (name C10 or name O11 or name O12 or name C09), 5

print ""
print "=== TSA gem-diol visualization ==="
print "  C10   yellow  — gem-diol carbon (water attack site; C6 in Liu 2026)"
print "  O11   cyan    — gem-diol OH1 (on C09 adjacent to C10)"
print "  O12   magenta — gem-diol OH2 (on C10, TSA-only extra atom)"
print "  O05   orange  — alpha-keto O (Zn coord in native bidentate, 2.33 A avg)"
print "  O07   lime    — carboxylate O (primary Zn anchor in TSA, 2.01 A avg)"
print "  O08   salmon  — carboxylate O (Zn anchor in HVS monodentate, 1.99 A avg)"
print ""
print "Distances shown: C10-O11, C10-O12 (gem-diol bonds), C09-O11 (C09-OH)"
print ""
print "To load full protein + Zn context, run:"
print "  load /global/home/hpc4763/RFdiffusion2/TSA_MD/systems/T100_d0_s3/ionized.pdb"
