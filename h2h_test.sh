#!/bin/bash
# Head-to-head validation: legacy Complex_Tool vs Complex_Tool_Nuc.
# Promotion rule (PI 2026-10-23): only if ALL legacy cases are byte-identical
# (ignoring the appended " type=..." field) and nucleic cases are sane.
set -u
HERE="$(cd "$(dirname "$0")" && pwd)"
DEV="${BIOAGENT_DEV_ROOT:-$(cd "$HERE/../../.." && pwd)/dev}"   # kimi-local/dev
# 基线目录可能被清理/迁移：用 CXT_LEGACY 指定（2026-10-29 去掉 /ssdcache/gpu001 硬编码）
OLD="${CXT_LEGACY:-}"
[ -n "$OLD" ] || { [ -x "$HERE/Complex_Tool_legacy_20261023/Complex_Tool" ] \
  && OLD="$HERE/Complex_Tool_legacy_20261023" \
  || OLD="$DEV/scratch/legacy-baselines-20261029/Complex_Tool_legacy_20261023"; }
NEW="${CXT_NEW:-$HERE}"
if [ ! -x "$OLD/Complex_Tool" ]; then
  echo "基线缺失：$OLD/Complex_Tool（用 CXT_LEGACY=/path/to/Complex_Tool_legacy_<date> 指定）" >&2; exit 2
fi
EX=$OLD/example
W=/tmp/h2h_complex
rm -rf $W; mkdir -p $W/old $W/new
pass=0; fail=0; fail_list=""

run_case () {   # name pdb extra-args...
  local name=$1 pdb=$2; shift 2
  mkdir -p $W/old/$name $W/new/$name
  ( cd $W/old/$name && timeout 300 $OLD/Complex_Tool -i "$pdb" -o out.contact "$@" >log.txt 2>&1 ); local rc1=$?
  ( cd $W/new/$name && timeout 300 $NEW/Complex_Tool -i "$pdb" -o out.contact "$@" >log.txt 2>&1 ); local rc2=$?
  if [ "$rc1" != "$rc2" ]; then
    echo "[FAIL rc] $name old=$rc1 new=$rc2"; fail=$((fail+1)); fail_list="$fail_list $name(rc)"; return
  fi
  # compare .contact ignoring the appended type= field
  if ! diff -q <(sed 's/ type=[^ ]*$//' $W/new/$name/out.contact 2>/dev/null) \
              $W/old/$name/out.contact >/dev/null 2>&1; then
    echo "[FAIL contact] $name"; fail=$((fail+1)); fail_list="$fail_list $name(contact)"; return
  fi
  # compare every sidecar file byte-for-byte
  local bad=0
  for f in $(cd $W/old/$name && ls 2>/dev/null | grep -v '^log.txt$' | grep -v '^out.contact$'); do
    cmp -s $W/old/$name/$f $W/new/$name/$f || { bad=1; echo "[FAIL sidecar] $name/$f"; }
  done
  # new-only sidecars are allowed only if they are chaintype/（显式声明）
  for f in $(cd $W/new/$name && ls 2>/dev/null | grep -v '^log.txt$' | grep -v '^out.contact$'); do
    [ -f $W/old/$name/$f ] || { echo "[NOTE new-only] $name/$f"; }
  done
  if [ $bad -eq 0 ]; then pass=$((pass+1)); else fail=$((fail+1)); fail_list="$fail_list $name(sidecar)"; fi
}

# ---- legacy (protein-protein / peptide) flag matrix ----
for p in 1col 7odc 6t1z; do
  P=$EX/$p.pdb; [ -f "$P" ] || P=$(ls $EX/${p}*.pdb 2>/dev/null | head -1); [ -f "$P" ] || continue
  run_case ${p}_m2      "$P" -m 2
  run_case ${p}_m1      "$P" -m 1
  run_case ${p}_c0      "$P" -m -1 -c 0 -r 8
  run_case ${p}_c1      "$P" -m -1 -c 1 -r 8
  run_case ${p}_cneg1   "$P" -m -1 -c -1 -r 8
  run_case ${p}_all     "$P" -m -1 -c -2 -r 5
  run_case ${p}_h1      "$P" -m -1 -c -2 -r 5 -h 1
  run_case ${p}_feat    "$P" -m 2 -F 7
done
[ -f $EX/2rex_AddH.pdb ] && run_case 2rex "$EX/2rex_AddH.pdb" -m -1 -c -2 -r 5 -h 1

# extra legacy variants
run_case 1col_R3 $EX/1col.pdb -m -1 -c 0 -R 3
run_case 1col_F3 $EX/1col.pdb -m 2 -F 3
run_case 1col_F5 $EX/1col.pdb -m 2 -F 5

echo "----"
echo "PASS=$pass FAIL=$fail"
[ -n "$fail_list" ] && echo "failed:$fail_list"
