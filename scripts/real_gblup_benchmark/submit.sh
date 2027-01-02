#!/bin/bash
set -euo pipefail
mkdir -p logs
test ! -e jobs.tsv
submit() {
  local name=$1
  shift
  local id
  id=$(sbatch --parsable -J "$name" "$@")
  printf '%s\t%s\n' "$name" "$id" >> jobs.tsv
  printf '%s\n' "$id"
}
within=$(submit gblupWithinPilot --array=0 job.sh within)
transfer=$(submit gblupTransferPilot --array=0,231-234 job.sh transfer)
first=$(submit gblupWithin --array=1-999%100 --dependency="afterok:$within" --kill-on-invalid-dep=yes job.sh within)
second=$(submit gblupWithin --array=0-764%100 --dependency="afterok:$within" --kill-on-invalid-dep=yes job.sh within 1000)
third=$(submit gblupTransfer --array=1-230,235-248%100 --dependency="afterok:$transfer" --kill-on-invalid-dep=yes job.sh transfer)
submit gblupReport --dependency="afterany:$first:$second:$third" job.sh report
cat jobs.tsv
