# analyze_rmsd_rmsf.tcl
# Computes backbone RMSD over time and per-residue Cα RMSF
# for a NAMD production trajectory loaded as PSF + DCD.
#
# Usage (batch mode):
#   vmd_LINUXAMD64 -dispdev text -e analyze_rmsd_rmsf.tcl \
#       -args <psf> <dcd> <out_dir> <dcd_step_ps>
#
# Outputs (in out_dir):
#   rmsd.csv  — frame, time_ns, rmsd_A
#   rmsf.csv  — resid, resname, rmsf_A

# ---- parse arguments -------------------------------------------------------
set psf_file    [lindex $argv 0]
set dcd_file    [lindex $argv 1]
set out_dir     [lindex $argv 2]
set step_ps     [lindex $argv 3]   ;# ps per saved frame (50 in our runs)

if {$psf_file eq "" || $dcd_file eq ""} {
    puts "Usage: vmd -dispdev text -e analyze_rmsd_rmsf.tcl -args <psf> <dcd> <out_dir> <step_ps>"
    quit
}
if {$out_dir eq ""}  { set out_dir "." }
if {$step_ps eq ""}  { set step_ps 50  }

file mkdir $out_dir

# ---- load structure --------------------------------------------------------
puts "Loading $psf_file ..."
mol new $psf_file type psf waitfor all

puts "Loading $dcd_file (this may take a moment) ..."
mol addfile $dcd_file type dcd waitfor all

set molid 0
set nframes [molinfo $molid get numframes]
puts "Loaded $nframes frames."

# ---- define selections -----------------------------------------------------
# Backbone = protein N, CA, C, O  (used for alignment and RMSD)
# Cα only  = protein CA           (used for per-residue RMSF)

set bb_ref [atomselect $molid "protein and backbone" frame 0]
set bb_sel [atomselect $molid "protein and backbone"]
set ca_sel [atomselect $molid "protein and name CA"]

# ---- RMSD over time --------------------------------------------------------
puts "Computing backbone RMSD ..."
set rmsd_out [open "$out_dir/rmsd.csv" w]
puts $rmsd_out "frame,time_ns,rmsd_A"

for {set i 0} {$i < $nframes} {incr i} {
    $bb_sel frame $i
    set fit_mat [measure fit $bb_sel $bb_ref]
    $bb_sel move $fit_mat

    # apply the same transform to the whole molecule so Cα coords
    # are also aligned (needed for RMSF below)
    set all [atomselect $molid "all" frame $i]
    $all move $fit_mat
    $all delete

    set rmsd [measure rmsd $bb_sel $bb_ref]
    set time_ns [expr {$i * $step_ps / 1000.0}]
    puts $rmsd_out "$i,$time_ns,$rmsd"
}
close $rmsd_out
puts "  -> $out_dir/rmsd.csv written"

# ---- per-residue Cα RMSF ---------------------------------------------------
# measure rmsf averages fluctuations across ALL loaded frames;
# frames have already been aligned in-place above.
puts "Computing per-residue Cα RMSF ..."
set rmsf_vals [measure rmsf $ca_sel]

set resids   [$ca_sel get resid]
set resnames [$ca_sel get resname]
set segnames [$ca_sel get segname]

set rmsf_out [open "$out_dir/rmsf.csv" w]
puts $rmsf_out "resid,resname,segname,rmsf_A"

foreach rmsf $rmsf_vals resid $resids resname $resnames segname $segnames {
    puts $rmsf_out "$resid,$resname,$segname,$rmsf"
}
close $rmsf_out
puts "  -> $out_dir/rmsf.csv written"

# ---- summary ---------------------------------------------------------------
puts ""
puts "=== Summary ==="
puts "Frames analysed : $nframes"
puts "Simulation time : [expr {($nframes-1)*$step_ps/1000.0}] ns"

# quick stats on RMSD (re-read csv)
set f [open "$out_dir/rmsd.csv" r]
gets $f   ;# skip header
set rmsd_list {}
while {[gets $f line] >= 0} {
    lappend rmsd_list [lindex [split $line ","] 2]
}
close $f

set rmsd_min [lindex [lsort -real $rmsd_list] 0]
set rmsd_max [lindex [lsort -real $rmsd_list] end]
set rmsd_last [lindex $rmsd_list end]
puts "Backbone RMSD   : min=[format %.3f $rmsd_min] Å  max=[format %.3f $rmsd_max] Å  final=[format %.3f $rmsd_last] Å"

# quick stats on RMSF
set rmsf_sorted [lsort -real $rmsf_vals]
set rmsf_min [lindex $rmsf_sorted 0]
set rmsf_max [lindex $rmsf_sorted end]
puts "Cα RMSF         : min=[format %.3f $rmsf_min] Å  max=[format %.3f $rmsf_max] Å"

# identify top-5 most flexible residues
puts ""
puts "Top 5 most flexible residues (Cα RMSF):"
set pairs {}
foreach rmsf $rmsf_vals resid $resids resname $resnames {
    lappend pairs [list $rmsf $resid $resname]
}
set sorted_pairs [lsort -decreasing -index 0 -real $pairs]
foreach p [lrange $sorted_pairs 0 4] {
    puts "  [lindex $p 2][lindex $p 1]  [format %.3f [lindex $p 0]] Å"
}

puts ""
puts "Done."
quit
