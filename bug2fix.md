# Fix QinDenton year boundaries and dataset build failures

Work in the current QinDenton checkout. Implement and test the fixes below. Start with the two numerical issues. The goal is to obtain consistent scientific results whether we process consecutive years in one run or one year at a time.

The review covered [PR #1](https://github.com/xnchu/QinDenton/pull/1), merged as `8f2fb3d`. Its tree matches `6ad34bc`. Check the current files and reproduce the failures before editing. Line numbers below refer to that merge.

## 1. Make hourly gap filling independent of the requested years

Compare `60 1982 2` passed to `runQD` with `./build_dataset.sh 60 1982 2 OUT_DIR`, which runs each year separately. Use the same OMNI input, adjacent years and 1981 December 31 initial state. There is a long plasma gap from October 1982 into February 1983. The review found 3,269 different hourly density values. At 1983-01-01 00:00 UTC the split run gave 7.89 cm⁻³ and the continuous run gave 8.12 cm⁻³.

Trace `kp3bsgamma → av1year → av20days → inter20days → interhour → WGhour` in `Code.f`. The hourly reader includes surrounding years, but `av1year` at line 2010 discards them. Its annual grid also covers only the requested years. During long gaps, `inter20days` falls back to different annual estimates depending on the requested interval.

Compute the annual estimates with enough observations on both sides for the entire weighting window. Check grid offsets, fractional weights, bounds and genuine ends of the archive. An experimental run with two years of raw context on each side, one extra annual grid point on each side and `floor` for the lower index eliminated all 3,269 density differences. Verify the mathematics independently. Neither original run is a reference for the correct absolute values. Preserve observed samples and write only the requested years.

## 2. Preserve W and W quality history across restarts

Compare a five-minute `5 2020 2` run with two yearly runs initialized from the same 2019 December 31 file. The review found 12 rows with different W flags on January 1, 2021. At 01:55 UTC the continuous run gave W4 status 1 and the split run gave 2.

Inspect initialization and updates in `WG_min`, `WG_5min` and `WGhour`. The previous daily file stores rounded W values and integer flags. Reconstructing `Wf = flag * W` loses the fractional accumulator used by `nint(Wf/W)`. Preserve the full recursive state across consecutive yearly runs, for example with a separate restart file. Ensure the state matches the cadence and preceding timestamp. Handle missing, stale or invalid state safely. Keep the existing daily text format, legacy initialization, `INIT_DIR` and the 1994 hourly fallback for 1995 high-resolution runs usable. Document any precision limitations of legacy restarts.

Keep the previous-hour solar wind input for the hourly interpolation. At 1981-01-01 00:00 UTC all six W values already matched the expected decay from the previous hour. Adding only 30 minutes of history would not resolve the annual averaging issue.

## 3. Reject incomplete dataset builds

In `build_dataset.sh`, `ALL DONE` alone does not establish completeness. In a scratch copy of hourly input starting in 1981, replacing row 101 with a malformed record produced five daily files and a successful exit. Distinguish read errors from normal EOF, check expected dates and time steps for each cadence including leap years, and fail clearly on incomplete historical output. Validate fresh output before replacing existing good data. Preserve legitimate current-year skipping and trimming.

## 4. Order the parallel build

The independent prerequisites of `all` in `Makefile` allow `make -j4 all` to generate data before downloading finishes and to trim before generation finishes. Enforce the required ordering while keeping the individual targets usable independently. Test with local stand-ins for downloads and trimming.

## 5. Account for padding in array capacity

With bounds checking, `echo '60 1963 62' | ./runQD` and the full hourly input reached index 550001 in `akp` at line 2361. Size all related arrays for the actual padded interval or process bounded chunks. Check the input loops for silent truncation and out-of-bounds reads, including at EOF. Verify this invocation completes and emits only 1963–2024.

## Verification and handoff

- Use the existing OMNI archive under `$DATA_DIR_RAW/omni` and, where needed, read previous December 31 files from `$DATA_DIR_PROCESSED/qindenton`. Treat those directories as read-only. Use isolated scratch directories for builds, outputs and malformed fixtures. Preserve existing local changes and the untracked `runQD` binary.
- Add repeatable regression tests covering the failures. Include checks at all three cadences, leap years and true archive boundaries. Compare timestamps, row counts, flags and numerical columns. Require matching flags with full restart state and quantify any remaining numerical differences against output precision. Check for NaNs and missing records. Use bounds checking.
- Update the README with restart behavior and test commands. Report changed files, commands run, before/after differences and anything unverified. Leave changes in the working tree for review. Do not push, open a PR or overwrite the production dataset.
