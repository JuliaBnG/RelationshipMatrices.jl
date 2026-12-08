#!/usr/bin/env bash
# Head-to-head: RelationshipMatrices against inbupgf90 (BLUPF90), visPedigree
# and nadiv (R) on one pedigree file: F of all animals, A-inverse, and A22 of
# the youngest N2 animals. Every run gets its own memory cap (systemd scope),
# so a program that runs out of memory is killed alone; runs are sequential.
#
#   bench/head-to-head/run.sh PEDFILE OUTDIR [N2=5000] [MEMCAP=20G]
#
# PEDFILE: `id sire dam`, ids 1:N in row order, parents first, 0 unknown.
# Needs: inbupgf90 on PATH (or INBUPGF90=/path), R with visPedigree, nadiv,
# data.table; Julia with the bench environment (julia --project=bench).
# Then compare: julia --project=bench bench/head-to-head/compare.jl PEDFILE OUTDIR N2
set -u
ped=$(realpath "$1"); out=$(realpath -m "$2"); n2=${3:-5000}; cap=${4:-20G}
here=$(cd "$(dirname "$0")" && pwd); root=$(dirname "$(dirname "$here")")
inb=${INBUPGF90:-inbupgf90}
mkdir -p "$out"/{inb3,inb2,inbl,r}
N=$(grep -c . "$ped")
seq $((N - n2 + 1)) "$N" > "$out/list"
run() { # label, dir, timeout (s), command...
    local lab=$1 dir=$2 to=$3; shift 3
    (cd "$dir" && systemd-run --user --scope -q -p MemoryMax="$cap" -p MemorySwapMax=0 \
        /usr/bin/time -f "$lab: wall %e s, peak RSS %M KB" timeout "$to" "$@" > "$lab.log" 2>&1)
    echo "$lab exit $? | $(tail -1 "$dir/$lab.log")"
}
for d in inb3 inb2 inbl; do ln -sf "$ped" "$out/$d/ped"; done
cp "$out/list" "$out/inbl/list"
run inb-ml "$out/inb3" 1800 "$inb" --pedfile ped --method 3
run inb-rec-mem "$out/inb2" 1800 "$inb" --pedfile ped --method 2
run inb-nrmcoeff "$out/inbl" 2700 "$inb" --pedfile ped --method 2 --nrmcoeff_list list
run visPedigree "$out/r" 1800 Rscript "$here/vispedigree.R" "$ped" "$n2" 500
run nadiv "$out/r" 3600 Rscript "$here/nadiv.R" "$ped"
for t in 1 8; do
    run rm-t$t "$out" 1800 julia --startup-file=no --project="$root/bench" -t $t "$here/rm.jl" "$ped" "$n2"
done
