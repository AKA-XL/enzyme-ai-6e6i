#!/bin/bash
#SBATCH --job-name=namd_test1
#SBATCH --output=/global/home/hpc4763/RFdiffusion2/namd_md/logs/test1_%j.out
#SBATCH --error=/global/home/hpc4763/RFdiffusion2/namd_md/logs/test1_%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --account=def-hpcg1830
#SBATCH --time=06:00:00
# Test run: one design, full pipeline (min -> heat -> equil -> 5ns prod).
# If successful, scale to all 32 via 04_submit_md_array.sh.

TEST_DESIGN="6E6I_T100_d0_s0"   # best His triad: His36+His141+His188

NAMD_MD=/global/home/hpc4763/RFdiffusion2/namd_md
TOPPAR=$NAMD_MD/toppar
STRUCT=$NAMD_MD/structures/$TEST_DESIGN
SYSDIR=$NAMD_MD/systems/$TEST_DESIGN
CONF_DIR=$NAMD_MD/namd_configs

echo "Job started: $(date)"
echo "Test design: $TEST_DESIGN"
echo "Node: $(hostname)"
echo "CUDA_VISIBLE_DEVICES: $CUDA_VISIBLE_DEVICES"

mkdir -p "$SYSDIR" "$NAMD_MD/logs"

# ---------------------------------------------------------------
# Step A: psfgen + solvation + ionization (via VMD batch)
# ---------------------------------------------------------------
echo ""
echo "=== Step A: Building solvated system with VMD psfgen ==="

module purge
module load StdEnv/2023 gcc/12.3
# Load VMD module to set library paths, but call vmd_LINUXAMD64 directly
# to bypass the csh wrapper (csh not available on compute nodes).
module load vmd/1.9.4a57 2>/dev/null || true
VMDLIBDIR=/cvmfs/restricted.computecanada.ca/easybuild/software/2023/x86-64-v3/Compiler/gcc12/vmd/1.9.4a57/lib
export VMDDIR=$VMDLIBDIR
export TCL_LIBRARY=$VMDLIBDIR/scripts/tcl
export PYTHONPATH=$VMDLIBDIR/scripts/python${PYTHONPATH:+:$PYTHONPATH}
export LD_LIBRARY_PATH=$VMDLIBDIR${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}
export STRIDE_BIN=$VMDLIBDIR/stride_LINUXAMD64
export SURF_BIN=$VMDLIBDIR/surf_LINUXAMD64
export VMDNOMPI=1
VMD_BIN=$VMDLIBDIR/vmd_LINUXAMD64
echo "VMD binary: $VMD_BIN"

INPUT_PDB=$STRUCT/input.pdb

# Split input.pdb by chain + rename HVS atoms from Chai-1 to 6E6I/mol2 naming.
# Writes chain_A.pdb (protein), chain_B.pdb (HVS), chain_C.pdb (ZN), zn_coord.txt
python3 "$NAMD_MD/split_pdb_chains.py" "$INPUT_PDB" "$SYSDIR"

ZN_COORD=$(cat "$SYSDIR/zn_coord.txt")
ZN_X=$(echo "$ZN_COORD" | awk '{print $1}')
ZN_Y=$(echo "$ZN_COORD" | awk '{print $2}')
ZN_Z=$(echo "$ZN_COORD" | awk '{print $3}')
echo "ZN coordinates: $ZN_X $ZN_Y $ZN_Z"

$VMD_BIN -dispdev text << VMDEOF
package require psfgen
package require solvate
package require autoionize

set TOPPAR  $TOPPAR
set SYSDIR  $SYSDIR

topology \$TOPPAR/top_all36_prot.rtf
topology \$TOPPAR/toppar_water_ions.str
topology \$TOPPAR/hvs_top.rtf

resetpsf

# Map PDB residue name HIS -> HSD before reading any PDB
# (CHARMM36 top file defines HSD/HSE/HSP, not HIS)
pdbalias residue HIS HSD
# Chai-1 uses CD for ILE delta carbon; CHARMM36 expects CD1
pdbalias atom ILE CD  CD1

# ---- Protein segment (chain A only) — all HIS → HSD ----
segment PROT {
    pdb \$SYSDIR/chain_A.pdb
    first ACE
    last CT3
}
coordpdb \$SYSDIR/chain_A.pdb PROT

# ---- HVS substrate (chain B only) ----
segment HVS {
    pdb \$SYSDIR/chain_B.pdb
    first NONE
    last NONE
}
coordpdb \$SYSDIR/chain_B.pdb HVS

# ---- ZN ion — toppar_water_ions.str defines zinc as residue ZN2 ----
segment ZNS {
    residue 1 ZN2
}
coord ZNS 1 ZN {$ZN_X $ZN_Y $ZN_Z}

guesscoord

writepsf \$SYSDIR/unsolvated.psf
writepdb \$SYSDIR/unsolvated.pdb
puts "PSF written to \$SYSDIR/unsolvated.psf"

# ---- Solvate with 12 A TIP3P padding ----
solvate \$SYSDIR/unsolvated.psf \$SYSDIR/unsolvated.pdb -t 12 -o \$SYSDIR/solvated
puts "Solvation done"

# ---- Neutralize + 150 mM NaCl ----
autoionize -psf \$SYSDIR/solvated.psf -pdb \$SYSDIR/solvated.pdb \
           -sc 0.15 -o \$SYSDIR/ionized
puts "Ionization done"

# Report box size and write ionized.xsc for NAMD
set mol [mol new \$SYSDIR/ionized.psf]
mol addfile \$SYSDIR/ionized.pdb
set sel [atomselect \$mol all]
set minmax [measure minmax \$sel]
set boxsize [vecsub [lindex \$minmax 1] [lindex \$minmax 0]]
puts "Box minmax: \$minmax"
puts "Box size: \$boxsize"
puts "Total atoms: [\$sel num]"

# Write NAMD .xsc (extended system context) with box dimensions
set Lx [lindex \$boxsize 0]
set Ly [lindex \$boxsize 1]
set Lz [lindex \$boxsize 2]
set mn [lindex \$minmax 0]
set mx [lindex \$minmax 1]
set ox [expr {([lindex \$mn 0] + [lindex \$mx 0]) / 2.0}]
set oy [expr {([lindex \$mn 1] + [lindex \$mx 1]) / 2.0}]
set oz [expr {([lindex \$mn 2] + [lindex \$mx 2]) / 2.0}]
set xscfile [open \$SYSDIR/ionized.xsc w]
puts \$xscfile "# NAMD extended system configuration output file"
puts \$xscfile "#\$LABELS step a_x a_y a_z b_x b_y b_z c_x c_y c_z o_x o_y o_z s_x s_y s_z s_u s_v s_w"
puts \$xscfile "0 \$Lx 0 0 0 \$Ly 0 0 0 \$Lz \$ox \$oy \$oz 0 0 0 0 0 0"
close \$xscfile
puts "ionized.xsc written"

quit
VMDEOF

if [[ ! -f "$SYSDIR/ionized.psf" ]]; then
    echo "ERROR: ionized.psf not created — psfgen/solvation failed"
    exit 1
fi

echo "System built: $SYSDIR/ionized.psf"

# ---------------------------------------------------------------
# Step B: Generate Zn-His colvars restraints from zn_info.txt
# ---------------------------------------------------------------
echo ""
echo "=== Step B: Generating Zn-His colvars restraints ==="

ZN_INFO=$STRUCT/zn_info.txt
ZN_CV=$SYSDIR/zn_colvars.conf

python3 - "$ZN_INFO" "$SYSDIR/ionized.pdb" "$ZN_CV" << 'PYEOF'
import sys, re

zn_info_file = sys.argv[1]
ionized_pdb  = sys.argv[2]
output_file  = sys.argv[3]

coord_resnums = []
with open(zn_info_file) as f:
    for line in f:
        m = re.search(r'resnum=(\d+)', line)
        if m:
            coord_resnums.append(int(m.group(1)))

zn_serial = None
ne2_serials = {}

with open(ionized_pdb) as f:
    for line in f:
        rec = line[:6].strip()
        if rec not in ("ATOM", "HETATM"):
            continue
        try:
            serial  = int(line[6:11])
            name    = line[12:16].strip()
            resname = line[17:20].strip()
            resnum  = int(line[22:26])
        except:
            continue
        if resname in ("ZN", "ZN2") and name == "ZN":
            zn_serial = serial
        if resname in ("HSD", "HSE", "HSP") and name == "NE2" and resnum in coord_resnums:
            ne2_serials[resnum] = serial

if not zn_serial or not ne2_serials:
    print(f"  WARNING: ZN serial={zn_serial}, NE2 found={len(ne2_serials)}; writing empty colvars")
    open(output_file, 'w').close()
    sys.exit(0)

lines = ["# Zn-His colvars restraints: k=20 kcal/mol/A^2, r0=2.1 A"]
cv_names = []
for rn, ser in ne2_serials.items():
    name = f"Zn_HSD{rn}_NE2"
    cv_names.append(name)
    lines.append(f"\ncolvar {{\n  name {name}")
    lines.append(f"  distance {{\n    group1 {{ atomNumbers {zn_serial} }}")
    lines.append(f"    group2 {{ atomNumbers {ser} }}")
    lines.append("  }\n}")

centers = " ".join(["2.1"] * len(cv_names))
lines.append(f"\nharmonic {{")
lines.append(f"  colvars {' '.join(cv_names)}")
lines.append(f"  forceConstant 20.0")
lines.append(f"  centers {centers}")
lines.append("}")

with open(output_file, 'w') as f:
    f.write('\n'.join(lines) + '\n')
print(f"  {len(ne2_serials)} Zn-His colvars restraints written to {output_file}")
PYEOF

# ---------------------------------------------------------------
# Step C: Constraints PDB (B-col = 1.0 for protein heavy atoms)
# ---------------------------------------------------------------
echo ""
echo "=== Step C: Generating constraints PDB ==="

python3 - "$SYSDIR/ionized.pdb" "$SYSDIR/constraints.pdb" << 'PYEOF'
import sys

in_pdb  = sys.argv[1]
out_pdb = sys.argv[2]
lines_out = []

with open(in_pdb) as f:
    for line in f:
        rec = line[:6].strip()
        if rec in ("ATOM", "HETATM"):
            elem    = line[76:78].strip() if len(line) >= 78 else ""
            name    = line[12:16].strip()
            resname = line[17:20].strip()
            is_heavy = elem not in ("H", "") and not name.startswith("H")
            is_water = resname in ("TIP3", "HOH", "WAT")
            is_ion   = resname in ("NA", "CL", "ZN", "K", "MG")
            kval = "1.00" if (is_heavy and not is_water and not is_ion) else "0.00"
            line = line[:60] + f"{float(kval):6.2f}" + line[66:]
        lines_out.append(line)

with open(out_pdb, 'w') as f:
    f.writelines(lines_out)
print(f"constraints.pdb written")
PYEOF

# ---------------------------------------------------------------
# Step D: Instantiate NAMD config files from templates
# ---------------------------------------------------------------
echo ""
echo "=== Step D: Instantiating NAMD configs ==="

for stage in min heat equil prod; do
    sed "s|SYSTEM_DIR_PLACEHOLDER|$SYSDIR|g; s|DESIGN_NAME_PLACEHOLDER|$TEST_DESIGN|g" \
        "$CONF_DIR/${stage}.conf" > "$SYSDIR/${stage}.conf"
    # Point constraints to constraints.pdb
    sed -i "s|consref.*ionized.pdb|consref $SYSDIR/constraints.pdb|" "$SYSDIR/${stage}.conf"
    sed -i "s|conskfile.*ionized.pdb|conskfile $SYSDIR/constraints.pdb|" "$SYSDIR/${stage}.conf"
done

# For test: shorten production to 5 ns (2,500,000 steps) instead of 50 ns
sed -i 's/^numsteps *25000000/numsteps 2500000  ;# TEST: 5 ns/' "$SYSDIR/prod.conf"
echo "  Production shortened to 5 ns for test run"

# ---------------------------------------------------------------
# Step E: Load NAMD (try CUDA, fall back to CPU)
# ---------------------------------------------------------------
echo ""
echo "=== Step E: Loading NAMD ==="

module purge
module load StdEnv/2023 gcc/12.3

# namd-multicore on this cluster is CPU-only (no CUDA build available for NAMD 3.x)
module load namd-multicore/3.0.2
NAMD_BIN=/cvmfs/soft.computecanada.ca/easybuild/software/2023/x86-64-v3/Compiler/gcc12/namd-multicore/3.0.2/namd3
NAMD_OPTS="+p ${SLURM_CPUS_PER_TASK:-8}"
echo "  NAMD: $NAMD_BIN $NAMD_OPTS"

# ---------------------------------------------------------------
# Step F: Run NAMD pipeline
# ---------------------------------------------------------------
echo ""
echo "=== Minimization (5000 steps) ==="
$NAMD_BIN $NAMD_OPTS "$SYSDIR/min.conf" 2>&1 | tee "$SYSDIR/min.log"
grep -E "ENERGY:|Error|error" "$SYSDIR/min.log" | tail -5

echo ""
echo "=== Heating (0->298K, 500 ps) ==="
$NAMD_BIN $NAMD_OPTS "$SYSDIR/heat.conf" 2>&1 | tee "$SYSDIR/heat.log"

echo ""
echo "=== Equilibration (NPT 298K 1atm, 2 ns) ==="
$NAMD_BIN $NAMD_OPTS "$SYSDIR/equil.conf" 2>&1 | tee "$SYSDIR/equil.log"

echo ""
echo "=== Production (NPT 298K 1atm, 5 ns TEST) ==="
$NAMD_BIN $NAMD_OPTS "$SYSDIR/prod.conf" 2>&1 | tee "$SYSDIR/prod.log"

echo ""
echo "=== TEST COMPLETE: $(date) ==="
echo "Check $SYSDIR/prod.log for ENERGY lines — look for stable total energy"
echo "Check $SYSDIR/prod.dcd for trajectory"
