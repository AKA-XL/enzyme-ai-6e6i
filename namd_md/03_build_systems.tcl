# 03_build_systems.tcl
# VMD/psfgen batch script to build solvated + ionized NAMD systems for all 32 designs.
#
# For each design in structures/*/input.pdb:
#   1. Split input.pdb by chain (A=protein, B=HVS, C=ZN) using VMD atomselect
#   2. Build PSF using psfgen (CHARMM36 protein + GAFF2 HVS + ZN2+)
#   3. Solvate in TIP3P water box (12 A padding)
#   4. Ionize to 150 mM NaCl (neutralize first)
#   5. Write final PSF + PDB to systems/{design}/
#
# Run: vmd -dispdev text -e 03_build_systems.tcl

package require psfgen
package require solvate
package require autoionize

set NAMD_DIR   /global/home/hpc4763/RFdiffusion2/namd_md
set TOPPAR     $NAMD_DIR/toppar
set STRUCT_DIR $NAMD_DIR/structures
set SYS_DIR    $NAMD_DIR/systems

# Load CHARMM topology files
topology $TOPPAR/top_all36_prot.rtf
topology $TOPPAR/toppar_water_ions.str
topology $TOPPAR/hvs_top.rtf

proc parse_zn_info {zn_info_file} {
    set coord_his {}
    set f [open $zn_info_file r]
    while {[gets $f line] >= 0} {
        if {[regexp {resnum=(\d+)} $line -> resnum]} {
            lappend coord_his $resnum
        }
    }
    close $f
    return $coord_his
}

set design_dirs [glob -nocomplain -type d $STRUCT_DIR/*]
if {[llength $design_dirs] == 0} {
    puts "ERROR: No design directories found in $STRUCT_DIR"
    exit 1
}

puts "Found [llength $design_dirs] designs to build."
puts ""

foreach design_dir $design_dirs {
    set design_name [file tail $design_dir]
    set input_pdb   $design_dir/input.pdb
    set zn_info     $design_dir/zn_info.txt

    if {![file exists $input_pdb]} {
        puts "\[SKIP\] $design_name: input.pdb not found"
        continue
    }

    puts "==========================================="
    puts "Building: $design_name"
    puts "==========================================="

    set out_dir $SYS_DIR/$design_name
    file mkdir $out_dir

    set coord_his_list {}
    if {[file exists $zn_info]} {
        set coord_his_list [parse_zn_info $zn_info]
        puts "  Zn-coordinating His resnums: $coord_his_list"
    }

    # -------------------------------------------------------
    # Step 1: Split input.pdb by chain and rename HVS atoms.
    # Chai-1 uses C1_1/C2_1/O1_1... naming; hvs.str uses C01/C02/O05...
    # split_pdb_chains.py handles both the split and renaming.
    # -------------------------------------------------------
    set split_py $NAMD_DIR/split_pdb_chains.py
    exec python3 $split_py $input_pdb $out_dir

    # Read ZN coordinates written by the Python script
    set zn_coord_file $out_dir/zn_coord.txt
    set f [open $zn_coord_file r]
    set zn_pos [gets $f]
    close $f
    puts "  ZN position: $zn_pos"

    # -------------------------------------------------------
    # Step 2: Build PSF
    # -------------------------------------------------------
    resetpsf

    # Map HIS -> HSD (CHARMM36 defines HSD/HSE/HSP, not HIS)
    pdbalias residue HIS HSD
    # Chai-1 uses CD for ILE delta carbon; CHARMM36 expects CD1
    pdbalias atom ILE CD  CD1

    # Protein segment (chain A) — all HIS → HSD for Zn coordination screen
    segment PROT {
        pdb $out_dir/chain_A.pdb
        first ACE
        last CT3
    }
    coordpdb $out_dir/chain_A.pdb PROT

    # HVS substrate (chain B)
    segment HVS {
        pdb $out_dir/chain_B.pdb
        first NONE
        last NONE
    }
    coordpdb $out_dir/chain_B.pdb HVS

    # ZN ion — toppar_water_ions.str defines zinc as residue ZN2
    segment ZNS {
        residue 1 ZN2
    }
    coord ZNS 1 ZN $zn_pos

    guesscoord

    writepsf $out_dir/unsolvated.psf
    writepdb $out_dir/unsolvated.pdb

    # -------------------------------------------------------
    # Step 3: Solvate (12 A TIP3P padding)
    # -------------------------------------------------------
    solvate $out_dir/unsolvated.psf $out_dir/unsolvated.pdb \
            -t 12 -o $out_dir/solvated

    # -------------------------------------------------------
    # Step 4: Neutralize + 150 mM NaCl
    # -------------------------------------------------------
    autoionize -psf $out_dir/solvated.psf \
               -pdb $out_dir/solvated.pdb \
               -sc 0.15 \
               -o $out_dir/ionized

    # Report and write ionized.xsc for NAMD
    set mol2 [mol new $out_dir/ionized.psf]
    mol addfile $out_dir/ionized.pdb
    set allsel [atomselect $mol2 all]
    set minmax [measure minmax $allsel]
    set boxsize [vecsub [lindex $minmax 1] [lindex $minmax 0]]
    puts "  Box size: $boxsize"
    puts "  Total atoms: [$allsel num]"

    set Lx [lindex $boxsize 0]
    set Ly [lindex $boxsize 1]
    set Lz [lindex $boxsize 2]
    set mn [lindex $minmax 0]
    set mx [lindex $minmax 1]
    set ox [expr {([lindex $mn 0] + [lindex $mx 0]) / 2.0}]
    set oy [expr {([lindex $mn 1] + [lindex $mx 1]) / 2.0}]
    set oz [expr {([lindex $mn 2] + [lindex $mx 2]) / 2.0}]
    set xscfile [open $out_dir/ionized.xsc w]
    puts $xscfile "# NAMD extended system configuration output file"
    puts $xscfile "#\$LABELS step a_x a_y a_z b_x b_y b_z c_x c_y c_z o_x o_y o_z s_x s_y s_z s_u s_v s_w"
    puts $xscfile "0 $Lx 0 0 0 $Ly 0 0 0 $Lz $ox $oy $oz 0 0 0 0 0 0"
    close $xscfile
    puts "  ionized.xsc written"

    $allsel delete
    mol delete $mol2

    puts "  Done: $out_dir/ionized.psf"
    puts ""
}

puts "All systems built. Next: run 04_submit_md_array.sh."
quit
