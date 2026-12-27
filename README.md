# Qin-Denton Data Files for Magnetic Field Modeling
This code is modified from Richard Denton's original code
(described in [Qin et al., 2007](https://doi.org/10.1029/2006SW000296)),
as the original required all input data
to be read at-once and processed from the start date to
present in a single block.

This modified version:
- Processes the data in yearly blocks
  - This will try to read the initial coefficients from the previously processed year. If those do not exist, default parameters will be used and it may take a few weeks to obtain exact results, while the time-weighted parameters evolve to the correct solution.
- Writes the output to daily files with a JSON header, as used by [LANLGeoMag](https://github.com/drsteve/LANLGeoMag) and [SpacePy](https://github.com/spacepy/spacepy)

Using the code has several steps as described below. The
brief description is that the Qin-Denton files perform
post-processing on the NASA OMNI data set. `make all` downloads OMNI and builds the
hourly, 5-minute, and 1-minute files. (`scriptQD.sh` is the older script used at LANL;
its paths only exist there.)

## Quick start (NCAR paths)
Set `DATA_DIR_RAW` and `DATA_DIR_PROCESSED`, then run `make all`, or its steps one by one:

| Step | What it does |
|---|---|
| `make omniupdate` | downloads OMNI from SPDF to `$DATA_DIR_RAW/omni/{low,high}_res_omni` (only files that changed) |
| `make build` | compiles `runQD` |
| `make dataset` | writes `$DATA_DIR_PROCESSED/qindenton/[year]/QinDenton_[yyyymmdd]_[hour,5min,1min].txt`: hourly from 1963, 5 min and 1 min from 1995 |
| `make trim` | removes days after the end of the OMNI IMF and plasma data |

`build_dataset.sh [cadence] [starting year] [no of years]` rebuilds part of the range, for example
`./build_dataset.sh 5 2026 1`. It runs one year at a time, adds the headers, and takes the initial W values from the
previous year's December 31 file. The current year is skipped while OMNI has no data for it.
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
 
## Compilation
The code requires a Fortran compiler, and the code itself is F77.
The makefile contains a `build` command.
`make build` will compile the code only (no data download, no running code)
Alternatively, use either `g77 -o runQD Code.f` or `gfortran -std=legacy -o runQD Code.f`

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

### To add header to mag field pars files 
type `bash add_header`
Output files are in yearly directories as above and with suffix .txt
 
### To remove daily files for which there are no OMNI data
`./removeQDAfterDate.py -a`

### To calculate mag field parameters AND add header
Use `build_dataset.sh` or `make dataset`, as described in the quick start.
Output files are in yearly directories: year/QinDenton_[year][mo(nth)][da(y)]_[cade(nce)].txt
