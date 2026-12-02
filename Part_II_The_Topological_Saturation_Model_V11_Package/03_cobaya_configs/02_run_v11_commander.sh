#!/usr/bin/env bash
set -e
NPROCS=${1:-4}
export OMP_NUM_THREADS=${2:-2}

echo "================================================================"
echo " Running V11 Full Planck (+lowl.TT Commander) Cobaya Suite"
echo " MPI processes: ${NPROCS} | OMP_NUM_THREADS: ${OMP_NUM_THREADS}"
echo " Output folder: chains_v11_cmd/"
echo "================================================================"

run_one() {
  local yfile="$1"
  echo ""
  echo ">>> [MCMC] Starting: ${yfile} ($(date)) <<<"
  mpirun -n "${NPROCS}" cobaya-run "${yfile}"
  echo ">>> [MAP --minimize] Starting: ${yfile} ($(date)) <<<"
  cobaya-run --minimize "${yfile}"
  echo ">>> Finished: ${yfile} ($(date)) <<<"
}

run_one ltsm_planck_only_v11_cmd.yaml
run_one lcdm_planck_only_v11_cmd.yaml
run_one ltsm_planck_desi_sn_v11_cmd.yaml
run_one lcdm_planck_desi_sn_v11_cmd.yaml

echo "================================================================"
echo " ALL 4 V11 COMMANDER RUNS + MAP MINIMIZATIONS COMPLETE! ($(date))"
echo "================================================================"
