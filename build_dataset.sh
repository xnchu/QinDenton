#!/bin/bash
# Build Qin-Denton daily files (with header) for a range of years.
#   build_dataset.sh CADENCE START_YEAR N_YEARS [OUT_DIR]
# CADENCE is 60, 5 or 1. Years run in order, because each year takes its initial
# W values from the previous year's Dec 31 file in OUT_DIR. Build the hourly set
# first: 1995 at 5 min and 1 min starts from the hourly 1994-12-31 file.
#
# INIT_DIR (optional): directory holding [START_YEAR-1]/ to initialise the first
# year from, so that a long range can be split into independent chunks.
#
# Code.f rereads its whole input file for every year, so only the years it uses
# are given to it: the year itself and 30 days on each side at 5 min and 1 min
# (npad in Code.f), for gaps that touch a year boundary.
#
# The current year is skipped, with a message, while OMNI has no data for it.
set -euo pipefail
cad=$1 y0=$2 n=$3
repo=$(cd "$(dirname "$0")" && pwd)
omni=$(cd "${DATA_DIR_RAW%/}/omni" && pwd)
out=${4:-${DATA_DIR_PROCESSED%/}/qindenton}
# absolute paths, because the work is done in a temporary directory
mkdir -p "$out"
out=$(cd "$out" && pwd)
if [ -n "${INIT_DIR:-}" ]; then INIT_DIR=$(cd "$INIT_DIR" && pwd); fi
low=$omni/low_res_omni/omni2_all_years.dat
high=$omni/high_res_omni
case $cad in 60) sfx=hour;; 5) sfx=5min;; 1) sfx=1min;; *) echo "bad cadence $cad" >&2; exit 1;; esac

work=$(mktemp -d "${TMPDIR:-/tmp}/qd_${sfx}_${y0}_XXXX")
work=$(cd "$work" && pwd)
trap 'rm -rf "$work"' EXIT
mkdir "$work"/{hour,5min,1min}
cd "$work"
ln -s "$low" hour/omni2_hour.dat
if [ "$cad" != 60 ]; then
  # hourly Kp and Dst, from one year early for the 5-day Kp history
  awk -v y=$((y0 - 1)) 'substr($0, 1, 4) + 0 >= y' "$low" | cut -c 1-11,219-221,226-231 > $sfx/kpdst.lst
fi
lastyear=$(tail -n 1 "$low" | cut -c 1-4)        # last year in the hourly file

has_data() {
  [ "$lastyear" -ge "$1" ] || return 1
  case $cad in 5) [ -f "$high/omni_5min$1.asc" ];; 1) [ -f "$high/omni_min$1.asc" ];; esac
}

# year $2 of high-resolution files $1, with $3 lines of the years before and after
pad_year() {
  if [ -f "$high/$1$(($2 - 1)).asc" ]; then tail -n $3 "$high/$1$(($2 - 1)).asc"; fi
  cat "$high/$1$2.asc"
  if [ -f "$high/$1$(($2 + 1)).asc" ]; then head -n $3 "$high/$1$(($2 + 1)).asc"; fi
}

for ((y = y0; y < y0 + n; y++)); do
  if ! has_data $y; then
    if [ $y -lt "$(date +%Y)" ]; then echo "no $sfx OMNI data for $y in $omni" >&2; exit 1; fi
    echo "$sfx $y: no OMNI data yet, skipped"
    break
  fi
  p=$((y - 1))
  mkdir -p "$out/$y"
  ln -sfn "$out/$y" $y
  if [ $y = "$y0" ] && [ -n "${INIT_DIR:-}" ]; then ln -sfn "$INIT_DIR/$p" $p
  elif [ -d "$out/$p" ]; then ln -sfn "$out/$p" $p; fi

  rm -f 5min/omni_5min.asc 1min/omni_min.asc
  if [ "$cad" = 1 ]; then pad_year omni_min $y $((30 * 1440)) > 1min/omni_min.asc; fi
  if [ "$cad" = 5 ]; then pad_year omni_5min $y $((30 * 288)) > 5min/omni_5min.asc; fi

  echo "$cad $y 1" | "$repo/runQD" > run.log 2>&1 || { cat run.log >&2; exit 1; }
  grep -q 'ALL DONE' run.log || { cat run.log >&2; exit 1; }
  init=$(grep -A1 -B1 'initial Ws' run.log | tr -s ' \n' ' ')

  c=0
  for f in $y/QinDenton_*_$sfx; do
    cat "$repo/QDheader.txt" "$f" > "$f.txt"; rm "$f"; c=$((c + 1))
  done
  echo "$sfx $y: $c files;$init"
done
