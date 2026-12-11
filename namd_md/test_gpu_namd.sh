#!/bin/bash
#SBATCH --job-name=gpu_namd_test
#SBATCH --output=/global/home/hpc4763/RFdiffusion2/namd_md/logs/gpu_test_%j.out
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --gres=gpu:a100:1
#SBATCH --account=def-hpcg1830
#SBATCH --time=00:20:00

SYSDIR=/global/home/hpc4763/RFdiffusion2/namd_md/systems/6E6I_cp_d0_s3

echo "Node: $(hostname)"
nvidia-smi --query-gpu=name --format=csv,noheader 2>/dev/null

# Quick 100-step min as probe
cat > /tmp/probe.conf << EOF
structure   $SYSDIR/ionized.psf
coordinates $SYSDIR/ionized.pdb
extendedSystem $SYSDIR/ionized.xsc
paraTypeCharmm on
parameters /global/home/hpc4763/RFdiffusion2/namd_md/toppar/par_all36_prot.prm
parameters /global/home/hpc4763/RFdiffusion2/namd_md/toppar/par_water_ions.prm
parameters /global/home/hpc4763/RFdiffusion2/namd_md/toppar/par_hvs.prm
exclude scaled1-4
oneFourScaling 1.0
cutoff 12.0
switching on
switchdist 10.0
pairlistdist 14.0
PME yes
PMEGridSpacing 1.0
wrapAll on
rigidBonds all
outputName /tmp/probe_out
numsteps 100
minimize 100
EOF

module purge
module load StdEnv/2020 intel/2020.1.217 cuda/11.0

echo ""
echo "=== Test 1: UCX-SMP + UCX_TLS=tcp ==="
module load namd-ucx-smp/2.14
NAMD2=/cvmfs/soft.computecanada.ca/easybuild/software/2020/avx2/CUDA/intel2020/cuda11.0/namd-ucx-smp/2.14/namd2
UCX_TLS=tcp UCX_NET_DEVICES=lo $NAMD2 +p8 +devices 0 /tmp/probe.conf 2>&1 | grep -E "ENERGY:|UCX|OFI|CUDA|GPU|FATAL|Error|ns/day|WallClock|runtime_init"
echo "Exit: $?"

echo ""
echo "=== Test 2: OFI-SMP + FI_PROVIDER=sockets ==="
module purge
module load StdEnv/2020 intel/2020.1.217 cuda/11.0 namd-ofi-smp/2.14
NAMD2_OFI=/cvmfs/soft.computecanada.ca/easybuild/software/2020/avx2/CUDA/intel2020/cuda11.0/namd-ofi-smp/2.14/namd2
FI_PROVIDER=sockets $NAMD2_OFI +p8 +devices 0 /tmp/probe.conf 2>&1 | grep -E "ENERGY:|UCX|OFI|CUDA|GPU|FATAL|Error|ns/day|WallClock|runtime_init"
echo "Exit: $?"

echo ""
echo "=== Test 3: UCX-SMP cuda/11.4 ==="
module purge
module load StdEnv/2020 intel/2020.1.217 cuda/11.4 namd-ucx-smp/2.14
NAMD2_114=/cvmfs/soft.computecanada.ca/easybuild/software/2020/avx2/CUDA/intel2020/cuda11.4/namd-ucx-smp/2.14/namd2
UCX_TLS=tcp UCX_NET_DEVICES=lo $NAMD2_114 +p8 +devices 0 /tmp/probe.conf 2>&1 | grep -E "ENERGY:|UCX|OFI|CUDA|GPU|FATAL|Error|ns/day|WallClock|runtime_init"
echo "Exit: $?"
