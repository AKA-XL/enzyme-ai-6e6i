#!/bin/bash
# 04_submit_md_array.sh
# Submits one SLURM job per design (SLURM array).
# Each job runs: min -> heat -> equil -> prod (50 ns total)
#
# PREREQUISITES:
#   - Step 01: structures/*/input.pdb (run submit_01_prep.sh)
#   - Step 02/03: systems/*/ionized.psf + ionized.pdb (run VMD with 03_build_systems.tcl)
#   - toppar/ contains: top_all36_prot.rtf, par_all36_prot.prm,
#                        toppar_water_ions.str, hvs.str
#
# USAGE: bash 04_submit_md_array.sh
#
# GPU NOTE: GPU-enabled NAMD (namd-ofi-smp, namd-ucx-smp) fails with networking
# errors on single-node allocations on this cluster. Using CPU-only namd-multicore.
# At ~6 ns/day on 8 CPUs, 50 ns takes ~8.5 days; jobs land in cpubase_14days.

set -e

NAMD_MD=/global/home/hpc4763/RFdiffusion2/namd_md
SYS_DIR=$NAMD_MD/systems
CONF_DIR=$NAMD_MD/namd_configs
LOG_DIR=$NAMD_MD/logs

# Collect designs that have completed system build
DESIGNS=()
for d in "$SYS_DIR"/*/; do
    name=$(basename "$d")
    if [[ -f "$d/ionized.psf" && -f "$d/ionized.pdb" ]]; then
        DESIGNS+=("$name")
    fi
done

if [[ ${#DESIGNS[@]} -eq 0 ]]; then
    echo "ERROR: No ionized.psf found in $SYS_DIR"
    echo "       Run VMD with 03_build_systems.tcl first."
    exit 1
fi

echo "Found ${#DESIGNS[@]} designs ready for MD:"
printf '  %s\n' "${DESIGNS[@]}"
echo ""

# Write the per-design job script
JOB_SCRIPT=$NAMD_MD/run_one_md.sh
cat > "$JOB_SCRIPT" << 'JOBEOF'
#!/bin/bash
#SBATCH --job-name=namd_md
#SBATCH --output=/global/home/hpc4763/RFdiffusion2/namd_md/logs/md_%A_%a.out
#SBATCH --error=/global/home/hpc4763/RFdiffusion2/namd_md/logs/md_%A_%a.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --account=def-hpcg1830
#SBATCH --time=10-00:00:00
# 50 ns on 8 CPUs at ~6 ns/day: ~8.5 days. 10-day limit lands in cpubase_14days partition.

DESIGN_NAME=$1
NAMD_MD=/global/home/hpc4763/RFdiffusion2/namd_md
SYSDIR=$NAMD_MD/systems/$DESIGN_NAME
CONF_DIR=$NAMD_MD/namd_configs

echo "Job started: $(date)"
echo "Design: $DESIGN_NAME"
echo "Running on: $(hostname)"
echo "CUDA_VISIBLE_DEVICES: $CUDA_VISIBLE_DEVICES"

# namd-multicore on this cluster is CPU-only (no CUDA NAMD 3.x available)
module purge
module load StdEnv/2023 gcc/12.3 namd-multicore/3.0.2
NAMD_BIN=/cvmfs/soft.computecanada.ca/easybuild/software/2023/x86-64-v3/Compiler/gcc12/namd-multicore/3.0.2/namd3
echo "NAMD binary: $NAMD_BIN"

# Generate per-design NAMD configs from templates
for stage in min heat equil prod; do
    sed "s|SYSTEM_DIR_PLACEHOLDER|$SYSDIR|g; s|DESIGN_NAME_PLACEHOLDER|$DESIGN_NAME|g" \
        "$CONF_DIR/${stage}.conf" > "$SYSDIR/${stage}.conf"
done

# Generate Zn-His colvars restraints file if zn_info.txt exists
ZN_INFO=$NAMD_MD/structures/$DESIGN_NAME/zn_info.txt
ZN_CV=$SYSDIR/zn_colvars.conf
if [[ -f "$ZN_INFO" ]]; then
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

if not coord_resnums:
    open(output_file, 'w').close()
    print("  No coordinating His found; empty zn_colvars.conf written")
    sys.exit(0)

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
        if resname in ("HSD", "HSE", "HSP", "HIS") and name == "NE2" and resnum in coord_resnums:
            ne2_serials[resnum] = serial

if zn_serial is None or not ne2_serials:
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
print(f"  Written {len(ne2_serials)} Zn-His colvars restraints to {output_file}")
PYEOF
else
    echo "  WARNING: zn_info.txt not found; writing empty zn_colvars.conf"
    echo "# No Zn-His restraints" > "$ZN_CV"
fi

# Set B-column to 1.0 for protein heavy atoms (for constraints during min/heat/equil)
python3 - "$SYSDIR/ionized.pdb" "$SYSDIR/constraints.pdb" << 'PYEOF'
import sys

in_pdb  = sys.argv[1]
out_pdb = sys.argv[2]
lines_out = []

with open(in_pdb) as f:
    for line in f:
        rec = line[:6].strip()
        if rec in ("ATOM", "HETATM"):
            segname = line[72:76].strip() if len(line) >= 76 else ""
            elem    = line[76:78].strip() if len(line) >= 78 else ""
            name    = line[12:16].strip()
            resname = line[17:20].strip()
            # Constrain protein heavy atoms (non-H, non-water)
            is_heavy = (elem != "H" and not name.startswith("H"))
            is_water = resname in ("TIP3", "HOH", "WAT", "TP3")
            is_ion   = resname in ("NA", "CL", "ZN", "MG", "K")
            kval = "1.00" if (is_heavy and not is_water and not is_ion) else "0.00"
            line = line[:60] + f"{kval:6s}" + line[66:]
        lines_out.append(line)

with open(out_pdb, 'w') as f:
    f.writelines(lines_out)
print(f"Written constraints PDB to {out_pdb}")
PYEOF

# Update conf files to use constraints.pdb for constraint reference
for stage in min heat equil; do
    sed -i "s|consref.*ionized.pdb|consref $SYSDIR/constraints.pdb|g" "$SYSDIR/${stage}.conf"
    sed -i "s|conskfile.*ionized.pdb|conskfile $SYSDIR/constraints.pdb|g" "$SYSDIR/${stage}.conf"
done

# --- Run MD pipeline ---
NAMD_OPTS="+p ${SLURM_CPUS_PER_TASK:-8}"

echo ""
echo "=== Minimization ==="
$NAMD_BIN $NAMD_OPTS "$SYSDIR/min.conf"   2>&1 | tee "$SYSDIR/min.log"

echo ""
echo "=== Heating (0->298K, 500 ps) ==="
$NAMD_BIN $NAMD_OPTS "$SYSDIR/heat.conf"  2>&1 | tee "$SYSDIR/heat.log"

echo ""
echo "=== Equilibration (NPT 298K 1atm, 2 ns) ==="
$NAMD_BIN $NAMD_OPTS "$SYSDIR/equil.conf" 2>&1 | tee "$SYSDIR/equil.log"

echo ""
echo "=== Production (NPT 298K 1atm, 50 ns) ==="
$NAMD_BIN $NAMD_OPTS "$SYSDIR/prod.conf"  2>&1 | tee "$SYSDIR/prod.log"

echo ""
echo "Job finished: $(date)"
JOBEOF

chmod +x "$JOB_SCRIPT"

# Submit one job per design
echo "Submitting ${#DESIGNS[@]} SLURM jobs..."
for design in "${DESIGNS[@]}"; do
    job_id=$(sbatch --parsable "$JOB_SCRIPT" "$design")
    echo "  Submitted $design -> job $job_id"
done

echo ""
echo "All jobs submitted. Monitor with: squeue -u $USER"
echo "Logs in: $LOG_DIR/"
