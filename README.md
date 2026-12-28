# Qin-Denton Data Files for Magnetic Field Modeling
This code is modified from Richard Denton's original code
(described in [Qin et al., 2007](https://doi.org/10.1029/2006SW000296)),
as the original required all input data
to be read at-once and processed from the start date to
present in a single block.

This modified version:
- Processes the data in yearly blocks
  - This will try to read the initial coefficients from the previously processed year. If those do not exist, default parameters will be used and it may take a few weeks to obtain exact results, while the time-weighted parameters evolve to the correct solution.
  - One run over several years and one run per year give the same files (see [Restart files](#restart-files)).
- Writes the output to daily files with a JSON header, as used by [LANLGeoMag](https://github.com/drsteve/LANLGeoMag) and [SpacePy](https://github.com/spacepy/spacepy)

Using the code has several steps as described below. The
brief description is that the Qin-Denton files perform
post-processing on the NASA OMNI data set. `make all` downloads OMNI and builds the
hourly, 5-minute, and 1-minute files. (`scriptQD.sh` is the older script used at LANL;
its paths only exist there.)

## Download the data
The finished files are in the [data releases](https://github.com/xnchu/QinDenton/releases), so there is no need to run the code.
Data up to 2026-12-06 ([release notes](https://github.com/xnchu/QinDenton/releases/tag/data-2026-12-06)):

| Cadence | Period | Download | Unpacked |
|---|---|---|---|
| 1 hour | 1963-2026 | [QinDenton_hourly_1963-2026.tar.gz](https://github.com/xnchu/QinDenton/releases/download/data-2026-12-06/QinDenton_hourly_1963-2026.tar.gz) (30 MB) | 0.35 GB |
| 5 min | 1995-2026 | [QinDenton_5min_1995-2026.tar.gz](https://github.com/xnchu/QinDenton/releases/download/data-2026-12-06/QinDenton_5min_1995-2026.tar.gz) (172 MB) | 0.92 GB |
| 1 min | 1995-2026 | [QinDenton_1min_1995-2026.tar.gz](https://github.com/xnchu/QinDenton/releases/download/data-2026-12-06/QinDenton_1min_1995-2026.tar.gz) (676 MB) | 4.15 GB |

They unpack to one file per day, `qindenton/[year]/QinDenton_[yyyymmdd]_[hour,5min,1min].txt`. Gaps are filled: the
status flags are 2 for observed, 1 for interpolated and 0 for average values. The last weeks of the hourly files are filled values
(see the release notes).

Please cite [Qin et al., 2007](https://doi.org/10.1029/2006SW000296) and acknowledge NASA/GSFC's Space Physics
Data Facility's OMNIWeb service and OMNI data.

## Quick start (NCAR paths)
Set `DATA_DIR_RAW` and `DATA_DIR_PROCESSED`, then run `make all`, or its steps one by one:

| Step | What it does |
|---|---|
| `make omniupdate` | downloads OMNI from SPDF to `$DATA_DIR_RAW/omni/{low,high}_res_omni` (only files that changed) |
| `make build` | compiles `runQD` |
| `make dataset` | writes `$DATA_DIR_PROCESSED/qindenton/[year]/QinDenton_[yyyymmdd]_[hour,5min,1min].txt`: hourly from 1963, 5 min and 1 min from 1995 |
| `make trim` | removes days after the end of the OMNI IMF and plasma data, as given on the OMNI web page |
| `make test` | runs the [regression tests](#tests) |

`make all` runs the first four steps in this order, also with `make -j`, and stops at the first one that fails.

`build_dataset.sh [cadence] [starting year] [no of years]` rebuilds part of the range, for example
`./build_dataset.sh 5 2026 1`. It runs one year at a time, adds the headers, and takes the initial W values from the
files of the previous December 31. It needs `python3` (3.6 or later).

A year is made in a temporary directory and checked by `check_daily.py`: every day of the year must have a file with
one record per time step, in order, with finite values and without fill values in Kp, akp3 and Dst, and the year must have
observed solar wind data. Only then are the files moved to the output directory. If the
input cannot be read, or records are missing, the build stops with a message and exit code 1, and the existing files
are not changed. If a build is interrupted while it moves the files, each file is still complete, but the year can be a mix
of old and new files: run it again.

OMNI pads the current year with fill values up to December 31. The files stop where the data end: at the last record with an
observed By, Bz, V, N or P at that cadence, or at the last Kp and Dst if that is earlier. The last day can be incomplete, and
the year gets no restart file. In January this also applies to the previous year. A new year is skipped while OMNI has only fill
values, or no file, for it. For a past year it is an error if there are no data, or if the OMNI records do not reach December 31.
A build also stops if the output directory has files of days after the end of the data: remove them first if the input is right.
`./check_daily.py check DIR CADENCE YEAR [N_YEARS] [--until YYYY-MM-DD[THH:MM]]` checks existing files; `--until` is the last
day, or the time of the last record if the last day is incomplete.
The sections below describe the same steps by hand.

### Fixes to Code.f (December 2026)
- Hourly `akp3` averaged 8 hours instead of 3 days when compiled without optimization: an implied-DO in a
  `WRITE` reset the hour counter. Hourly files built that way have wrong `akp3` values.
- Hourly runs read past the end of an array, and could crash, when a long data gap fell in the first or last
  10 days of a year.
- 5-min runs gave the January 1 daily average negative weights from December 30-31, which changed the values
  filled into long gaps in early January and put NaN in Bz1-Bz6 on 2013-01-01 and 2021-01-01.
- 5-min runs could also read past array ends, and used an unset variable for quality flags in year-end gaps.
- Hourly and 5-min W columns ran together for W >= 100; they are now 8 characters wide, as at 1 min.
- Each run treated its first and last year as the edge of the data. Runs now also read data on both sides
  (30 days at 5 min and 1 min, one year at hourly) and write only the requested years. Before this:
  - `akp3` restarted every January 1 and was wrong until January 5;
  - gaps touching a year boundary, even of one sample, were filled from the daily average;
  - the hour averages in G, and Kp and Dst at 5 min and 1 min, stopped at the boundary.
- The W status flags restarted at 0 every year. They are now read from the previous file, as W is.
- Hourly values in gaps of more than about two months depended on the requested years, because the annual averages
  used only these years. They now use the whole hourly file. For example, the density at 1983-01-01 00:00 was
  7.89 cm⁻³ or 8.12 cm⁻³, and is now always 8.09 cm⁻³. Before the first and after the last mid-year of the file the
  annual average is held constant.
- W and its status depended on where a run started, because the state was read from rounded values (see
  [Restart files](#restart-files)).
- Single precision gave the averages used in long gaps wrong times, by up to about an hour, and errors in the weights
  that depended on the position in the input. At 5 min in 2020-2021 the correct values differ in 2 % of the records, by up to
  1.5 km/s in V and 0.09 cm⁻³ in density.
- In gaps of some lengths one sample near the start got the value from the end of the gap: 31 samples of Bz,
  143 of density and 259 of V at 1 min, 11 of By and 27 of pressure at 5 min, and 3 of the 20-day averages of V
  and pressure that are used at 1 hour. It now gets the value from the start.
- The last hours of a gap at the end of the hourly file were filled from an average up to a year later.
- Records that could not be read were skipped or ended the input without a message. They now stop the run, as do
  missing or repeated records, and a last record that is cut short.
- Long runs went past fixed array sizes, or stopped reading there. The arrays now have the size that is needed.
- `build_dataset.sh` installed the days for which OMNI has only fill values, with Kp 99.00 and Dst 99999, until `make trim`
  removed them. They are no longer installed. `removeQDAfterDate.py` deleted everything after the date it found on the OMNI
  web page, without a check of that date; it now has a limit (see [below](#to-remove-daily-files-for-which-there-are-no-omni-data)).

## Download the OMNI data
Two options:
1. Run `make omniupdate`, which writes to `$DATA_DIR_RAW/omni/{low,high}_res_omni`.
2. The method employed at LANL is to use the update script `updateOMNI.sh` on the `space_data` volume. This script is run automatically once per week.

The 1963 - present hourly data are downloaded from 
https://spdf.gsfc.nasa.gov/pub/data/omni/low_res_omni/omni2_all_years.dat
and the KpDst data with 1h cadence are extracted from that download.

The 1981-todate 1 min and 5 min data are downloaded from
https://spdf.gsfc.nasa.gov/pub/data/omni/high_res_omni/

`runQD` reads its input from fixed names in the directory it is run in. `build_dataset.sh` prepares
them; to run `runQD` by hand, create them first:

| File | Content |
|---|---|
| `hour/omni2_hour.dat` | `omni2_all_years.dat` |
| `5min/omni_5min.asc` | `omni_5min[year].asc` files, concatenated in time order |
| `1min/omni_min.asc` | `omni_min[year].asc` files, concatenated in time order |
| `5min/kpdst.lst`, `1min/kpdst.lst` | `cut -c 1-11,219-221,226-231 hour/omni2_hour.dat` |

Include the years before and after the ones to be calculated: they are used at the year boundaries.
Give the whole hourly file: the annual averages are taken from all of it. The records must be consecutive.
 
## Compilation
The code requires a Fortran compiler, and the code itself is F77.
The makefile contains a `build` command.
`make build` will compile the code only (no data download, no running code)
Alternatively, use `gfortran -std=legacy -Werror=line-truncation -o runQD Code.f` (not `g77`: the arrays are
allocated at run time).

## Calculate the "Qin-Denton" parameters
The runQD executable will calculate/make the Qin-Denton data files, but it
requires three inputs from the standard input device. To run this on the
command line without interactive input,

```echo [cadence] [starting year] [no of years] | ./runQD```

setting the OMNI data cadence to be used, 
a starting year (not before 1963 at hourly cadence, or 1995 at 5 min and 1 min),
and a number of years. The output directories, one per year, must exist.
Output files are in yearly directories: year/QinDenton_[year][mo(nth)][da(y)]_[cade(nce)]

The code calculates averages of Kp, interpolates hourly Kp/Dst data, 
 calculates the 1 day average of all parameters, interpolates across data gaps, 
 and outputs the W, Bz, and G parameters for Tsyganenko B-field models in daily files,
 labeled by date and input cadence.
The W parameters, calculated recursively, are initialized at the values preceding the 
starting epoch. 
The exit code is 1 if the input cannot be used. If the input ends before the requested years do, `runQD` writes a
warning and the files up to there.

### Restart files
W depends on all earlier times, and its status is the average status of the data that contribute to it. After the last
record of each year `runQD` writes this state in full precision to
`year/QinDenton_[year]1231_[cade(nce)].restart`, a small text file. The next year starts from the first of these that
is usable; the run prints which one (`initial state`):

1. The restart file of the previous December 31 at the same cadence. The results are then the same as those of one
   run over both years with the same `runQD`, to the last digit. It is only used if its cadence and time are right, its values are possible,
   and W and the status agree with the last record of the daily `.txt` file of that day. So it is not used if the
   daily file was removed by `make trim`, or made again by an older version.
2. The daily `.txt` file of that day (*legacy restart*, for files without a restart file). It has W to 3 decimals and the status rounded to
   0, 1 or 2. W then differs by up to 0.001, and some status flags by 1. In 2021 this affected 83 records at 5 min and 271 at 1 min,
   the last on January 6; 12 and 6 of them had other flags. G, Bz1-Bz6 and the solar wind are not affected.
3. The daily file at a coarser cadence. 1995 at 5 min and 1 min starts from the hourly file of 1994-12-31.
4. Average values with status 0, with a message.

To calculate years separately, or in parallel, keep the `.restart` file with the daily files, also in `INIT_DIR`.
A dataset without restart files stays usable; to get the exact state everywhere, build it again from its first year.

### To add header to mag field pars files 
type `bash add_header`
Output files are in yearly directories as above and with suffix .txt
 
### To remove daily files for which there are no OMNI data
`./removeQDAfterDate.py -a`, or `-d YYYY-MM-DD` to give the last day to keep, in the directory with the yearly directories.
`-a` takes the date from the OMNI web page. `-n` (`--dry-run`) only lists the files. If more than 60 days (`--max-days`) would
be removed, the script stops with exit code 1 and deletes nothing; `--force` overrides this.

### To calculate mag field parameters AND add header
Use `build_dataset.sh` or `make dataset`, as described in the quick start.
Output files are in yearly directories: year/QinDenton_[year][mo(nth)][da(y)]_[cade(nce)].txt

## Tests
`make test`, or `python3 tests/test_qd.py [class ...]` for some of the classes `Hourly`, `FiveMin`, `OneMin`, `Restart`, `Build`
and `Make`, which can run at the same time. They need Python 3.7 or later, `gfortran`, `numpy` and the OMNI files in `$DATA_DIR_RAW/omni`. They only read
these files, do not use `$DATA_DIR_PROCESSED`, and write to a temporary directory in `$TMPDIR`. All classes together take
about 10 minutes on one core.

The tests compare one run over several years with one run per year at all three cadences, compare the filled gaps with a separate
double-precision calculation (`tests/reference.py`), and check restart files, damaged and incomplete input, and the order of
`make -j`. The same separate calculation checks Kp, akp3 and Dst against the hourly OMNI file, and G1-G3 and W1-W6 against the solar
wind columns of the output, to the precision of the output. `runQD` is compiled with all run-time checks for them.
