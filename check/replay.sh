#!/bin/sh
# Offline replay of the certificates. Usage: sh replay.sh [rank|audit|powers|full]
#   rank   (default) lower bounds, local bounds, and Jain's rankbound checker on both witnesses
#   audit  the independent class-group verifier (explicit formula, relations, binary ranks)
#   powers unramified characters, pairing, fourth and eighth powers, real signs
#   full   all of the above
# Needs Python >= 3.10, PARI/GP >= 2.17 as `gp` on PATH, xz, gzip, shasum, a C++17 compiler,
# and for `rank` Jain's rankbound at commit 7783c50625594480a52da54528a619d6bb09b4a7
# (pip install, or RANKBOUND_DIR=/path/to/checkout).
set -eu
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export TMPDIR="$PWD" CHECK_RANK_MEM_MB="${CHECK_RANK_MEM_MB:-2200}"
unset PYTHONOPTIMIZE
command -v gp >/dev/null || { echo 'PARI/GP (gp) must be on PATH' >&2; exit 1; }
case "${1-rank}" in
    rank|full|audit|powers) mode=${1-rank};;
    *) echo 'Usage: sh replay.sh [rank|audit|powers|full]' >&2; exit 2;;
esac
shasum -a 256 -c SHA256SUMS
# The rank witnesses ship as xz. Unpack them to the gzip files the checkers read,
# after checking the digest of the JSON itself (the same digests as in the two verdicts).
unpack() {
    xz -dc "$1.xz" > "$1.tmp"
    [ "$(shasum -a 256 "$1.tmp" | cut -c1-64)" = "$2" ] || { echo "digest mismatch: $1" >&2; exit 1; }
    gzip -1 -c "$1.tmp" > "$1.gz"; rm -f "$1.tmp"
    echo "$1: JSON digest OK"
}
unpack upper/icarm9196.witness.json 2d4a839213697ae9c00a96dafd7481775f04408b27f93aadf45ddc40fa44efc3
unpack descent/icarm9197.witness.json 7bae3d382bfbc8656d20366d2541c241445fee8164c6e860c43160cf50f985ca
python3 check.py
(cd descent && python3 local_caps.py)
if [ "$mode" = rank ] || [ "$mode" = full ]; then
    (cd upper && python3 ../descent/verify.py 9196 3)
    (cd descent && python3 verify.py 9197 2)
fi
if [ "$mode" = audit ] || [ "$mode" = full ]; then
    (cd upper
     "${CXX:-c++}" -std=c++17 -O3 rank.cpp -o rank
     python3 test_rank.py
     python3 audit.py 9196 gp
     python3 audit.py 9197 gp)
fi
if [ "$mode" = powers ] || [ "$mode" = full ]; then
    (cd certificates && python3 unramified.py --gp gp)
    (cd upper
     python3 artin.py
     python3 powers.py 9196 gp
     python3 powers.py 9197 gp)
    (cd certificates && python3 higher_review.py gp)
    (cd points && python3 checkpowers.py gp)
fi
echo "Passed $mode checks."
