#!/bin/bash
#SBATCH --job-name=namd_md
#SBATCH --output=/global/home/hpc4763/RFdiffusion2/namd_md/logs/md_%j.out
#SBATCH --error=/global/home/hpc4763/RFdiffusion2/namd_md/logs/md_%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --account=def-hpcg1830
#SBATCH --time=10-00:00:00
# min+heat+equil+50 ns at ~6 ns/day: ~8.6 days total. 10-day limit fits cpubase_14days.

DESIGN_NAME=$1
NAMD_MD=/global/home/hpc4763/RFdiffusion2/namd_md
SYSDIR=$NAMD_MD/systems/$DESIGN_NAME
CONF_DIR=$NAMD_MD/namd_configs

echo "Job started: $(date)"
echo "Design: $DESIGN_NAME"
echo "Node: $(hostname)"

module purge
module load StdEnv/2023 gcc/12.3 namd-multicore/3.0.2
NAMD_BIN=/cvmfs/soft.computecanada.ca/easybuild/software/2023/x86-64-v3/Compiler/gcc12/namd-multicore/3.0.2/namd3
NAMD_OPTS="+p ${SLURM_CPUS_PER_TASK:-8}"

# Generate per-design NAMD configs from templates
for stage in min heat equil prod; do
    sed "s|SYSTEM_DIR_PLACEHOLDER|$SYSDIR|g; s|DESIGN_NAME_PLACEHOLDER|$DESIGN_NAME|g" \
        "$CONF_DIR/${stage}.conf" > "$SYSDIR/${stage}.conf"
done

# Generate Zn-His colvars restraints from zn_info.txt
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
print(f"  {len(ne2_serials)} Zn-His colvars restraints written to {output_file}")
PYEOF
else
    echo "  WARNING: zn_info.txt not found; writing empty zn_colvars.conf"
    echo "# No Zn-His restraints" > "$ZN_CV"
fi

# Constraints PDB: B-col = 1.0 for protein heavy atoms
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

for stage in min heat equil; do
    sed -i "s|consref.*ionized.pdb|consref $SYSDIR/constraints.pdb|" "$SYSDIR/${stage}.conf"
    sed -i "s|conskfile.*ionized.pdb|conskfile $SYSDIR/constraints.pdb|" "$SYSDIR/${stage}.conf"
done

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
grep "^PERFORMANCE:" "$SYSDIR/prod.log" | tail -1
