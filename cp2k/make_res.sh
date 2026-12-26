#!/bin/sh
src="${1:?用法: sh make_res.sh <ham_ry 目录>}"
src=$(cd "$src" && pwd) || exit 1
[ -e res ] && { echo "✗ 当前目录已有 res/, 请先改名或删掉(免得两套 NAC 混在一起)"; exit 1; }
mkdir -p res out macro
i=0; prev=""
for k in $(ls "$src" | sed -n 's/^0_Ham_\([0-9]*\)_re$/\1/p' | sort -n); do
    [ -n "$prev" ] && [ "$k" -ne $((prev+1)) ] && { echo "✗ 编号不连续: $prev 之后是 $k, 中间有缺失的对"; exit 1; }
    [ -s "$src/0_Ham_${k}_im" ] || { echo "✗ 缺 0_Ham_${k}_im"; exit 1; }
    ln -s "$src/0_Ham_${k}_re" "res/0_Ham_${i}_re"; ln -s "$src/0_Ham_${k}_im" "res/0_Ham_${i}_im"
    [ "$i" -eq 0 ] && first=$k
    prev=$k; i=$((i+1))
done
[ "$i" -gt 0 ] || { echo "✗ $src 里没有 0_Ham_*_re"; exit 1; }
echo "res/ 已建好: 0_Ham_0..$((i-1))  (对应全局 pair $first..$prev)"
echo "namd.py 里 Ham_size 最大可设 $i"
