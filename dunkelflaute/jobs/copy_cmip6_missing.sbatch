#!/bin/bash
# Follow-up to copy_cmip6_used.sbatch (job 29242711), which left 3320 files of ALL.txt uncopied because the pool
# returned "Too many levels of symbolic links (40)" for them at the time (all MPI-ESM1-2-LR LUMIP-analysis files).
# On 2026-11-28 the same source paths were regular, readable files. This job recomputes the list of files missing at
# the destination or differing in size from the source, copies them with rsync -L (content, never a symlink), then
# repeats the size check over the whole of ALL.txt and writes results/cmip6/used_files/missing_after_copy.txt
# (path, tab, reason). Nothing is deleted. Safe to resubmit.
#SBATCH --job-name=copy_cmip6_missing
#SBATCH --partition=shared
#SBATCH --account=ab0246
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=8G
#SBATCH --time=08:00:00
#SBATCH --output=/work/ab0246/a270092/software/dark-doldrums-project/dunkelflaute/logs/copy_cmip6_missing_%j.log
set -uo pipefail
R=/work/ab0246/a270092/software/dark-doldrums-project/dunkelflaute
SRC=/work/ik1017/CMIP6/data/CMIP6/
DST=/work/ab0246/cmip6/data/
LIST=$R/results/cmip6/used_files/ALL.txt
OUT=$R/results/cmip6/used_files/missing_after_copy.txt
TMP=$(mktemp -d)

check() {  # $1 = output file of "path<TAB>reason" for every listed file not present at DST with the source size
python3 -I - "$LIST" "$SRC" "$DST" "$1" <<'EOF'
import os, sys, errno
L, S, D, O = sys.argv[1:]
bad = []
for p in (l.strip() for l in open(L)):
    if not p:
        continue
    try:
        ss = os.stat(S + p).st_size
    except OSError as e:
        reason = "source unreadable: " + os.strerror(e.errno)
        if os.path.lexists(D + p):
            reason += " (destination copy exists, size not verifiable)"
        bad.append((p, reason)); continue
    try:
        ds = os.path.getsize(D + p)
    except OSError:
        bad.append((p, "not at destination (source readable, %d bytes)" % ss)); continue
    if ds != ss:
        bad.append((p, "size mismatch: destination %d, source %d bytes" % (ds, ss)))
with open(O, "w") as f:
    for p, r in bad:
        f.write(p + "\t" + r + "\n")
print("missing or size mismatch:", len(bad))
for p, r in bad[:20]:
    print("  ", p, "|", r)
EOF
}

echo "=== $(date) start, $(wc -l < "$LIST") files listed"
check "$TMP/before.tsv"
cut -f1 "$TMP/before.tsv" > "$TMP/todo.txt"
n=$(wc -l < "$TMP/todo.txt")
echo "=== to copy: $n files"
if [ "$n" -gt 0 ]; then
    split -n l/8 "$TMP/todo.txt" "$TMP/chunk_"
    ls "$TMP"/chunk_* | xargs -P 8 -I{} rsync -aL --files-from={} "$SRC" "$DST"
    echo "=== $(date) rsync done, exit $?"
fi
echo "=== verification over all of ALL.txt"
check "$OUT"
echo "list written to $OUT"
rm -rf "$TMP"
echo "=== $(date) DONE"
