#!/bin/bash
#SBATCH --job-name=nat_noak_rep2
#SBATCH --output=/global/home/hpc4763/RFdiffusion2/TSA_GAFF2_MD/logs/nat_noak_rep2_%j.out
#SBATCH --error=/global/home/hpc4763/RFdiffusion2/TSA_GAFF2_MD/logs/nat_noak_rep2_%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --gres=gpu:1
#SBATCH --account=def-hpcg1830
#SBATCH --time=36:00:00

# CONTROL EXPERIMENT: native 6E6I, Zn-alpha-keto restraint REMOVED.
# Tests whether the native f_NAC = 2.8% benchmark is produced by the
# zn_tsa_aketo (k=50, r0=2.5 A) restraint rather than by the Zn site itself.
# If native also curls (Zn-O2 drifting to ~5 A, O2 entering the C6 attack cone)
# and f_NAC collapses toward ~1%, then the native-vs-design comparison is a
# restraint artifact and every f_NAC in this project needs reinterpreting.
#
# ONLY difference from the original native run: one colvarsConfig line
# (native_noaketo_colvars.conf). Same prmtop/inpcrd, same protocol, no seed set
# (replicate divergence comes from NAMD's default time-based seed, as before).
# 36 h because the original 24 h was marginal on slow nodes; Frontenac routes
# the partition automatically from --time (an explicit --partition is rejected).

set -euo pipefail
module purge
module load cuda/12.2 2>/dev/null || module load cuda/11.0
NAMD=/global/home/hpc4763/software/NAMD_3.0.2_Linux-x86_64-multicore-CUDA/namd3
SYSNAMD=/global/home/hpc4763/RFdiffusion2/TSA_GAFF2_MD/systems/6E6I_native_noaketo
REPDIR=$SYSNAMD/rep2

for STAGE in min heat equil prod; do
    cat > $REPDIR/${STAGE}.conf << CONF
set REPDIR $REPDIR
source $SYSNAMD/${STAGE}.conf
CONF
done

echo "noaketo rep 2 started: $(date)"
echo "Node: $(hostname)"
echo "GPU:  $(nvidia-smi --query-gpu=name --format=csv,noheader 2>/dev/null)"

echo "--- Minimization ---"
$NAMD +p8 +setcpuaffinity +devices 0 $REPDIR/min.conf   > $REPDIR/min.log   2>&1
echo "--- Heating ---"
$NAMD +p8 +setcpuaffinity +devices 0 $REPDIR/heat.conf  > $REPDIR/heat.log  2>&1
echo "--- Equilibration ---"
$NAMD +p8 +setcpuaffinity +devices 0 $REPDIR/equil.conf > $REPDIR/equil.log 2>&1
echo "--- Production (50 ns) ---"
$NAMD +p8 +setcpuaffinity +devices 0 $REPDIR/prod.conf  > $REPDIR/prod.log  2>&1

echo "noaketo rep 2 finished: $(date)"
grep "TIMING:" $REPDIR/prod.log | tail -1
echo "--- unbiased Zn-O2(alpha-keto) mean over production ---"
awk '!/^#/{s+=$6;n++} END{if(n) printf "  zn_tsa_aketo_MONITOR mean = %.2f A over %d samples\n", s/n, n}' $REPDIR/prod.colvars.traj
