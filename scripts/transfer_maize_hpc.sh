#!/bin/bash
# Copy and byte-check the maize workspace. Never deletes local or remote files.
set -euo pipefail
REPO=/Users/nirwantandukar/Documents/Github/Phentype-Prediction-using-ML-DL
SOURCE=/Users/nirwantandukar/Documents/Research/data/Maize/Ames_Goodman/
DEST=ntanduk@login.hpc.ncsu.edu:/share/maize/ntanduk/imputation
SSH='ssh -S /private/tmp/predictotype-hpc.sock -o BatchMode=yes -o ForwardAgent=no'
LOGDIR="$REPO/transfer-logs"
mkdir -p "$LOGDIR"
# Optional PIDs allow this script to finish/verify an already active transfer.
for pid in "$@"; do
  while kill -0 "$pid" 2>/dev/null; do sleep 15; done
done
trap 'printf "Transfer or verification failed at %s; see transfer.log\n" "$(date)" > "$LOGDIR/status.txt"' ERR
printf 'Copying/resuming at %s\n' "$(date)" > "$LOGDIR/status.txt"
rsync -a --partial --stats --exclude=.DS_Store -e "$SSH" "$SOURCE" "$DEST/Ames_Goodman/"
cd "$REPO"
rsync -a --partial --exclude=.DS_Store --exclude=__pycache__ -e "$SSH" scripts R examples environments docs tests DESCRIPTION NAMESPACE README.md "$DEST/Predictotype/"
rsync -a --partial -e "$SSH" /Users/nirwantandukar/Documents/software/beagle/beagle.27Feb25.75f.jar "$DEST/software/"
rsync -a --partial -e "$SSH" /Users/nirwantandukar/Documents/Research/data/Maize/Zm-B73-REFERENCE-GRAMENE-4.0_Zm00001d.1.gff3.gz /Users/nirwantandukar/Downloads/B73v4_to_B73v5.tsv "$DEST/annotation/"
printf 'Verifying checksums at %s\n' "$(date)" > "$LOGDIR/status.txt"
rsync -anci --exclude=.DS_Store -e "$SSH" "$SOURCE" "$DEST/Ames_Goodman/" > "$LOGDIR/data-verification.txt"
rsync -anci --exclude=.DS_Store --exclude=__pycache__ -e "$SSH" scripts R examples environments docs tests DESCRIPTION NAMESPACE README.md "$DEST/Predictotype/" > "$LOGDIR/code-verification.txt"
rsync -anci -e "$SSH" /Users/nirwantandukar/Documents/software/beagle/beagle.27Feb25.75f.jar "$DEST/software/" > "$LOGDIR/software-verification.txt"
rsync -anci -e "$SSH" /Users/nirwantandukar/Documents/Research/data/Maize/Zm-B73-REFERENCE-GRAMENE-4.0_Zm00001d.1.gff3.gz /Users/nirwantandukar/Downloads/B73v4_to_B73v5.tsv "$DEST/annotation/" > "$LOGDIR/annotation-verification.txt"
for report in "$LOGDIR/"*-verification.txt; do
  if [ -s "$report" ]; then
    printf 'Verification found differences: %s\n' "$report" > "$LOGDIR/status.txt"
    exit 1
  fi
done
printf 'Copy completed and checksum-verified at %s. No jobs submitted.\n' "$(date)" > "$LOGDIR/status.txt"
