#!/usr/bin/env python3
"""Check Qin-Denton daily files, and install new ones only if they are complete.

check_daily.py check OUT_DIR CADENCE START_YEAR [N_YEARS] [--until YYYY-MM-DD[THH:MM]]
    Check the .txt files of whole years. --until: the files end on this day (after
    `make trim`), or with the record of this time (after a build: the last day of the
    year in which the OMNI data end can be incomplete).

check_daily.py data-end OMNI_DIR CADENCE
    Used by build_dataset.sh. Print the time ("Y DOY H M") at which the OMNI data end for
    this cadence: the last time with an observed By, Bz, V, N or P, or the last one with
    Kp and Dst if that is earlier. OMNI_DIR has the files after it, up to the end of the
    year, but only with fill values.

check_daily.py install WORK_DIR OUT_DIR CADENCE YEAR [--input-end "Y DOY H M"] [--full-year]
    Used by build_dataset.sh. Check the output of runQD for one year in WORK_DIR/YEAR,
    add the header, and move the files to OUT_DIR/YEAR. Nothing in OUT_DIR changes
    unless all files are good. --input-end: the time at which the OMNI data end (see
    data-end). Later output is made from fill values and is not installed. --full-year:
    it must still be there up to the end of the year (for a past year, whose OMNI files
    are cut short otherwise).

Every day must have a file with one record per time step, in order, with 44 finite
values, status flags 0, 1 or 2, and no fill values in Kp, akp3 and Dst. A year must have
an observed value (status 2) of By, Bz, V, N or P. The exit code is 1 at the first error.
"""
import argparse
import datetime as dt
import glob
import math
import os
import shutil
import sys

SUFFIX = {60: 'hour', 5: '5min', 1: '1min'}
NCOL = 44                                       # columns of a record
OBSERVED = range(15, 20)                        # status of By, Bz, V, N, P
KP, AKP3, DST = 23, 24, 25
FLAGS = list(range(15, 23)) + list(range(38, 44))
# first column, width and fill value of By, Bz, V, N, P in the OMNI files
HOURLY = ((72, 6, 999.9), (78, 6, 999.9), (129, 6, 9999.), (123, 6, 999.9), (153, 6, 99.99))
HIGH_RES = ((91, 8, 9999.99), (99, 8, 9999.99), (123, 8, 99999.9), (155, 7, 999.99), (171, 6, 99.99))
OMNI_KP, OMNI_DST = (218, 3, 99), (225, 6, 99999)
NO_DATA = 'no observed value of By, Bz, V, N or P in the whole year'
REPO = os.path.dirname(os.path.abspath(__file__))


class Bad(Exception):
    pass


def days(first, last):
    while first <= last:
        yield first
        first += dt.timedelta(days=1)


def name(day, cad, ext=''):
    return f'QinDenton_{day:%Y%m%d}_{SUFFIX[cad]}{ext}'


def steps(day, cad, end):
    """times of the records of a day, up to end"""
    times = [dt.datetime(day.year, day.month, day.day) + dt.timedelta(minutes=m)
             for m in range(0, 1440, cad)]
    return [t for t in times if t <= end]


def check_records(path, text, day, cad, end, data_end=None):
    """text: records of one day without header; end: time of the last one expected.
    Kp, akp3 and Dst may be fill after data_end. Returns whether a record up to data_end
    has an observed value."""
    data_end = data_end or end
    observed = False
    times = steps(day, cad, end)
    lines = text.splitlines()
    if len(lines) != len(times):
        raise Bad(f'{path}: {len(lines)} records, expected {len(times)}')
    for t, line in zip(times, lines):
        v = line.split()
        if len(v) != NCOL:
            raise Bad(f'{path}: {len(v)} columns, expected {NCOL}: {line}')
        if v[0] != t.isoformat() or \
           [int(x) for x in v[1:7]] != [t.year, t.month, t.day, t.hour, t.minute, 0]:
            raise Bad(f'{path}: time is {" ".join(v[:7])}, expected {t.isoformat()}')
        try:
            good = all(math.isfinite(float(x)) for x in v[7:])
        except ValueError:
            good = False
        if not good:
            raise Bad(f'{path}: not a finite number: {line}')
        if not all(v[i] in ('0', '1', '2') for i in FLAGS):
            raise Bad(f'{path}: status is not 0, 1 or 2: {line}')
        if t <= data_end:
            if float(v[KP]) >= 99 or float(v[AKP3]) >= 99 or float(v[DST]) == 99999:
                raise Bad(f'{path}: fill value in Kp, akp3 or Dst: {line}')
            observed = observed or any(v[i] == '2' for i in OBSERVED)
    return observed


def read(path):
    try:
        with open(path) as f:
            return f.read()
    except FileNotFoundError:
        raise Bad(f'{path}: missing')


def year_end(year, cad):
    return dt.datetime(year + 1, 1, 1) - dt.timedelta(minutes=cad)


def lines_from_end(path):
    """the lines of an OMNI file, the last one first"""
    with open(path, 'rb') as f:
        pos = f.seek(0, os.SEEK_END)
        if not pos:
            return
        pos -= 1
        f.seek(pos)
        if f.read(1) != b'\n':
            raise Bad(f'{path}: the last record is cut short')
        tail = b''
        while pos:
            n = min(pos, 1 << 20)
            pos -= n
            f.seek(pos)
            lines = (f.read(n) + tail).split(b'\n')
            tail = lines.pop(0)
            yield from reversed(lines)
        yield tail


def last_record(path, columns, minutes=False):
    """time of the last record with a value that is not fill in one of the columns, or None"""
    for line in lines_from_end(path):
        try:
            if any(float(line[c:c + w]) != fill for c, w, fill in columns):
                return dt.datetime(int(line[:4]), 1, 1) + dt.timedelta(
                    days=int(line[4:8]) - 1, hours=int(line[8:11]), minutes=int(line[11:14]) if minutes else 0)
        except ValueError:
            raise Bad(f'{path}: a record cannot be read: {line.decode("latin1")}')
    return None


def data_end(args):
    cad = args.cadence
    low = os.path.join(args.omni, 'low_res_omni', 'omni2_all_years.dat')
    kp, dst = last_record(low, [OMNI_KP]), last_record(low, [OMNI_DST])
    if cad == 60:
        wind = last_record(low, HOURLY)
    else:
        files = os.path.join(args.omni, 'high_res_omni', f'omni_{SUFFIX[cad].replace("1min", "min")}[0-9][0-9][0-9][0-9].asc')
        wind = None
        for path in sorted(glob.glob(files), reverse=True):
            wind = last_record(path, HIGH_RES, minutes=True)
            if wind:
                break
    if not (kp and dst and wind):
        raise Bad(f'{args.omni}: no {SUFFIX[cad]} data')
    hour = min(kp, dst)
    if cad != 60:
        # From minute 30 on, Kp and Dst are interpolated to the next hour (kpdst_min and
        # kpdst_5min in Code.f). The last hour of the file has no next one and is repeated.
        last = last_record(low, [(0, 4, None)])
        hour += dt.timedelta(minutes=(30 if hour < last else 60) - cad)
    t = min(wind, hour)
    print(t.year, t.timetuple().tm_yday, t.hour, t.minute)


def check(args):
    if args.n_years < 1:
        raise Bad('no years to check')
    header = read(os.path.join(REPO, 'QDheader.txt'))
    for year in range(args.year, args.year + args.n_years):
        end = year_end(year, args.cadence)
        if args.until:
            try:
                until = dt.datetime.strptime(args.until, '%Y-%m-%dT%H:%M')
            except ValueError:
                until = dt.datetime.strptime(args.until, '%Y-%m-%d') + \
                    dt.timedelta(days=1, minutes=-args.cadence)
            end = min(end, until)
        n, observed = 0, False
        for day in days(dt.date(year, 1, 1), end.date()):
            path = os.path.join(args.out, str(year), name(day, args.cadence, '.txt'))
            text = read(path)
            if not text.startswith(header):
                raise Bad(f'{path}: header differs from QDheader.txt')
            observed |= check_records(path, text[len(header):], day, args.cadence, end)
            n += 1
        if not n:
            raise Bad(f'{SUFFIX[args.cadence]} {year}: no days to check')
        if not observed:
            raise Bad(f'{args.out}/{year}: {NO_DATA}')
        print(f'{SUFFIX[args.cadence]} {year}: {n} files are complete')


def install(args):
    cad, year = args.cadence, args.year
    end = last = year_end(year, cad)
    if args.input_end:
        y, doy, h, m = (int(x) for x in args.input_end.split())
        t = dt.datetime(y, 1, 1) + dt.timedelta(days=doy - 1, hours=h, minutes=m)
        end = min(end, t)
    header = read(os.path.join(REPO, 'QDheader.txt'))
    work = os.path.join(args.work, str(year))
    texts, observed = {}, False
    checked = last if args.full_year else end
    for day in days(dt.date(year, 1, 1), checked.date()):
        path = os.path.join(work, name(day, cad))
        lines = read(path).splitlines(keepends=True)
        kept = lines
        if day >= end.date() and end < last:            # drop what was made from fill values
            kept = lines[:len(steps(day, cad, end))]
        observed |= check_records(path, ''.join(lines if args.full_year else kept), day, cad, checked, end)
        if day <= end.date():
            texts[name(day, cad, '.txt')] = ''.join(kept)
    if not texts:
        raise Bad(f'{work}: no days before the end of the input')
    if not observed:
        raise Bad(f'{work}: {NO_DATA}')
    extra = {f for f in os.listdir(work) if f.endswith('_' + SUFFIX[cad])} - \
            {name(day, cad) for day in days(dt.date(year, 1, 1), last.date())}
    if extra:
        raise Bad(f'{work}: unexpected files {sorted(extra)}')
    restart = name(dt.date(year, 12, 31), cad, '.restart')
    whole = end == last
    if whole and read(os.path.join(work, restart)).splitlines()[-1:] != ['end']:
        raise Bad(f'{work}/{restart}: incomplete')

    out = os.path.join(args.out, str(year))
    later = [day for day in days(end.date() + dt.timedelta(days=1), dt.date(year, 12, 31))
             if os.path.exists(os.path.join(out, name(day, cad, '.txt')))]
    if later:
        raise Bad(f'the input ends at {end:%Y-%m-%d %H:%M}, but {out} has files from {later[0]} on. '
                  'Remove them if the input is right')

    # All files are good. Write them next to their destination first, so that a full
    # disk or an interruption cannot leave a file that is cut short.
    for old in glob.glob(os.path.join(out, f'.new_{SUFFIX[cad]}_*')):
        shutil.rmtree(old)                              # of a build that was killed
    new = os.path.join(out, f'.new_{SUFFIX[cad]}_{os.getpid()}')
    os.makedirs(new)
    try:
        for f, text in texts.items():
            with open(os.path.join(new, f), 'w') as g:
                g.write(header + text)
        if whole:
            shutil.copyfile(os.path.join(work, restart), os.path.join(new, restart))
        elif os.path.exists(os.path.join(out, restart)):
            os.unlink(os.path.join(out, restart))
        # The restart file is the last to be moved. It is only used with the Dec 31
        # file that it belongs to.
        for f in sorted(texts) + [restart] * whole:
            os.replace(os.path.join(new, f), os.path.join(out, f))
    finally:
        shutil.rmtree(new)
    print(f'{SUFFIX[cad]} {year}: {len(texts)} files' +
          ('' if whole else f', the input ends at {end:%Y-%m-%d %H:%M}'))


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest='command')
    sub.required = True                         # an argument only from Python 3.7
    c = sub.add_parser('check')
    c.add_argument('out')
    c.add_argument('cadence', type=int, choices=SUFFIX)
    c.add_argument('year', type=int)
    c.add_argument('n_years', type=int, nargs='?', default=1)
    c.add_argument('--until')
    c.set_defaults(func=check)
    d = sub.add_parser('data-end')
    d.add_argument('omni')
    d.add_argument('cadence', type=int, choices=SUFFIX)
    d.set_defaults(func=data_end)
    i = sub.add_parser('install')
    i.add_argument('work')
    i.add_argument('out')
    i.add_argument('cadence', type=int, choices=SUFFIX)
    i.add_argument('year', type=int)
    i.add_argument('--input-end')
    i.add_argument('--full-year', action='store_true')
    i.set_defaults(func=install)
    args = p.parse_args()
    try:
        args.func(args)
    except Bad as e:
        sys.exit(f'ERROR: {e}')


if __name__ == '__main__':
    main()
