#!/usr/bin/env bash
set -e
NPROC=${1:-4}
NTHR=${2:-2}
YAML="ltsm_dbi_M_planck_desi_sn_v11_cmd.yaml"

echo "================================================================"
echo " Running V11 Exact Kinetic DBI Tension Scale (M_DBI free) MCMC"
echo " MPI processes: $NPROC | OMP_NUM_THREADS: $NTHR"
echo " Started: $(date)"
echo "================================================================"

echo ">>> [MCMC] Starting: $YAML ($(date)) <<<"
OMP_NUM_THREADS=$NTHR mpirun -np $NPROC cobaya-run "$YAML"
echo ">>> [MCMC] Finished: $YAML ($(date)) <<<"

echo ">>> [MAP --minimize] Starting: $YAML ($(date)) <<<"
OMP_NUM_THREADS=$((NPROC * NTHR)) cobaya-run "$YAML" --minimize
echo ">>> [MAP --minimize] Finished: $YAML ($(date)) <<<"

echo "ALL V11 DBI M_meV MCMC + MAP MINIMIZATION COMPLETE! ($(date))"
