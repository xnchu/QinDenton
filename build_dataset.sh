#!/bin/bash
# Build Qin-Denton daily files (with header) for a range of years.
#   build_dataset.sh CADENCE START_YEAR N_YEARS [OUT_DIR]
# CADENCE is 60, 5 or 1. Years run in order, because each year takes its initial
# W values from the files of the previous Dec 31 in OUT_DIR: the restart file, which
# has the full precision, or else the daily file. Build the hourly set first: 1995 at
# 5 min and 1 min starts from the hourly 1994-12-31 file.
#
# INIT_DIR (optional): directory holding [START_YEAR-1]/ to initialise the first
# year from, so that a long range can be split into independent chunks.
#
# A year is made in a temporary directory. check_daily.py moves it to OUT_DIR only if
# every record of the year is there; otherwise the build stops with exit code 1 and
# the files in OUT_DIR stay as they were.
#
# OMNI fills the rest of the current year with fill values up to Dec 31, and runQD makes
# records from them too. The year in which the OMNI data end (check_daily.py data-end:
# solar wind, Kp and Dst) is therefore installed up to that time only, without a restart
# file, also in January, when it is no longer the current year. The OMNI records of a past
# year must still go on to Dec 31: a file that stops before is a damaged download.
#
# Code.f rereads its whole input file for every year, so only the years it uses
# are given to it: the year itself and 30 days on each side at 5 min and 1 min
# (npad in Code.f), for gaps that touch a year boundary.
#
# The current year is skipped, with a message, while OMNI has no data for it (no files,
# or only fill values). For a past year this is an error.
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
lasthour=$(tail -n 1 "$low" | cut -c 1-11)       # year, day and hour of the last hourly record
lastyear=${lasthour%% *}
[[ $lasthour =~ ^[0-9]{4}\ [\ 0-9]{3}\ [\ 0-9]{2}$ ]] || {
  echo "ERROR: bad last record in $low" >&2; exit 1; }

dataend=$(python3 "$repo/check_daily.py" data-end "$omni" "$cad") || {
  echo "ERROR: cannot find the end of the $sfx OMNI data; $out was not changed" >&2; exit 1; }
endyear=${dataend%% *}

has_file() {
  case $cad in 5) [ -f "$high/omni_5min$1.asc" ];; 1) [ -f "$high/omni_min$1.asc" ];; esac
}

# year $2 of high-resolution files $1, with $3 lines of the years before and after
pad_year() {
  if [ -f "$high/$1$(($2 - 1)).asc" ]; then tail -n $3 "$high/$1$(($2 - 1)).asc"; fi
  cat "$high/$1$2.asc"
  if [ -f "$high/$1$(($2 + 1)).asc" ]; then head -n $3 "$high/$1$(($2 + 1)).asc"; fi
}

for ((y = y0; y < y0 + n; y++)); do
  if [ $y -gt "$endyear" ] || ! has_file $y; then
    if [ $y -lt "$(date +%Y)" ]; then
      echo "ERROR: no $sfx OMNI data for $y in $omni; $out/$y was not changed" >&2
      exit 1
    fi
    echo "$sfx $y: no OMNI data yet, skipped"
    break
  fi
  p=$((y - 1))
  mkdir $y
  if [ $y = "$y0" ] && [ -n "${INIT_DIR:-}" ]; then ln -sfn "$INIT_DIR/$p" $p
  elif [ -d "$out/$p" ]; then ln -sfn "$out/$p" $p; fi

  if [ "$cad" != 60 ]; then
    for q in $p $((y + 1)); do
      if [ $q -ge 1981 ] && [ $q -le "$lastyear" ] && ! has_file $q; then
        echo "WARNING: no $sfx OMNI data for $q, gaps in $y that touch that year are filled from $y only" >&2
      fi
    done
  fi
  rm -f 5min/omni_5min.asc 1min/omni_min.asc
  if [ "$cad" = 1 ]; then pad_year omni_min $y $((30 * 1440)) > 1min/omni_min.asc; fi
  if [ "$cad" = 5 ]; then pad_year omni_5min $y $((30 * 288)) > 5min/omni_5min.asc; fi

  if ! echo "$cad $y 1" | "$repo/runQD" > run.log 2>&1 || ! grep -q 'ALL DONE' run.log; then
    cat run.log >&2
    echo "ERROR: runQD failed for $sfx $y; $out/$y was not changed" >&2
    exit 1
  fi
  init=$(sed -n 's/^ *initial state: //p' run.log | tr -s ' ')
  # the year before was made by this run, so its restart file must be good
  if [ $y -gt "$y0" ] && [ "${init#restart file}" = "$init" ]; then
    cat run.log >&2
    echo "ERROR: $sfx $y did not start from the restart file of $p" >&2
    exit 1
  fi

  end=()
  if [ $y = "$endyear" ]; then
    end=(--input-end "$dataend")
    if [ $y -lt "$(date +%Y)" ]; then end+=(--full-year); fi
  fi
  if ! msg=$(python3 "$repo/check_daily.py" install "$work" "$out" "$cad" $y ${end[@]+"${end[@]}"} 2>&1); then
    grep -E 'WARNING|last output' run.log >&2 || true
    echo "$msg" >&2
    echo "ERROR: $sfx $y is incomplete; $out/$y was not changed" >&2
    exit 1
  fi
  rm -rf "${work:?}/$y"                          # the next year links to it in OUT_DIR
  echo "$msg; initial state: $init"
done
