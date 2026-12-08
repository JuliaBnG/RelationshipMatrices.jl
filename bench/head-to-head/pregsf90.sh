#!/usr/bin/env bash
# preGSf90 (BLUPF90) A22 for the youngest N2 animals of a pedigree file, with
# 500 random dummy SNPs (G is built but not used; quality control and G
# tuning off). Times are in the log line "Calculating A22 Matrix by Colleau
# OpenMP". With SAVE=1 it also writes A22 as text (i j value; big).
#
#   PREGSF90=/path/preGSf90 MKLLIB=/path/to/mkl2/lib:/path/to/iomp5/lib \
#     bench/head-to-head/pregsf90.sh PEDFILE OUTDIR [N2=5000] [THREADS=8] [MEMCAP=20G]
#
# preGSf90 builds of 2026 need MKL 2 (libmkl_*.so.2, e.g. from Julia's
# MKL_jll artifact) and libiomp5, and a large stack.
set -u
ped=$(realpath "$1"); out=$(realpath -m "$2"); n2=${3:-5000}; t=${4:-8}; cap=${5:-20G}
mkdir -p "$out" && cd "$out"
julia --startup-file=no -e '
using Random
rows = [parse.(Int, split(l)) for l in eachline(ARGS[1]) if !isempty(strip(l))]; N = length(rows)
open("ped.txt", "w") do io; for r in rows; println(io, r[1], " ", r[2], " ", r[3]); end; end
n2 = parse(Int, ARGS[2]); ids = N-n2+1:N; rng = Xoshiro(1)
open("data.txt", "w") do io; for i in ids; println(io, i, " ", round(randn(rng), digits = 3)); end; end
open("snp.txt", "w") do io; for i in ids; println(io, rpad(string(i), 10), String(rand(rng, [0x30, 0x31, 0x32], 500))); end; end
open("snp.txt_XrefID", "w") do io; for i in ids; println(io, i, " ", i); end; end' "$ped" "$n2"
N=$(grep -c . "$ped")
cat > par.txt <<PAR
DATAFILE
data.txt
NUMBER_OF_TRAITS
1
NUMBER_OF_EFFECTS
1
OBSERVATION(S)
2
WEIGHT(S)

EFFECTS: POSITIONS_IN_DATAFILE NUMBER_OF_LEVELS TYPE_OF_EFFECT[EFFECT NESTED]
1 $N cross
RANDOM_RESIDUAL VALUES
1.0
RANDOM_GROUP
1
RANDOM_TYPE
add_animal
FILE
ped.txt
(CO)VARIANCES
1.0
OPTION SNP_file snp.txt
OPTION no_quality_control
OPTION tunedG 0
PAR
[ "${SAVE:-0}" = 1 ] && printf 'OPTION saveA22\nOPTION saveAscii\n' >> par.txt
systemd-run --user --scope -q -p MemoryMax="$cap" -p MemorySwapMax=0 /usr/bin/env \
    LD_LIBRARY_PATH="${MKLLIB:-}" OMP_NUM_THREADS=$t MKL_NUM_THREADS=$t OMP_STACKSIZE=1G \
    bash -c 'ulimit -s unlimited; exec /usr/bin/time -f "wall %e s, peak RSS %M KB" timeout 3600 "$0" par.txt' \
    "${PREGSF90:-preGSf90}" > run-t$t.log 2>&1
echo "preGSf90 n2=$n2 threads=$t exit $? | $(grep 'Colleau OpenMP' run-t$t.log | tr -s ' ') | $(tail -1 run-t$t.log)"
