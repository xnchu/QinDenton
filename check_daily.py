#!/usr/bin/env python3
"""Check Qin-Denton daily files, and install new ones only if they are complete.

check_daily.py check OUT_DIR CADENCE START_YEAR [N_YEARS] [--until YYYY-MM-DD]
    Check the .txt files of whole years. --until: the files end on this day (after
    `make trim`).

check_daily.py install WORK_DIR OUT_DIR CADENCE YEAR [--input-end "Y DOY H M"]
    Used by build_dataset.sh. Check the output of runQD for one year in WORK_DIR/YEAR,
    add the header, and move the files to OUT_DIR/YEAR. Nothing in OUT_DIR changes
    unless all files are good. --input-end: accept a year that ends with the last
    record of the input (for the current year).

Every day must have a file with one record per time step, in order, with 44 finite
values and status flags 0, 1 or 2. The exit code is 1 at the first error.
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
FLAGS = list(range(15, 23)) + list(range(38, 44))
REPO = os.path.dirname(os.path.abspath(__file__))


class Bad(Exception):
    pass


def days(first, last):
    while first <= last:
        yield first
        first += dt.timedelta(days=1)


def name(day, cad, ext=''):
    return f'QinDenton_{day:%Y%m%d}_{SUFFIX[cad]}{ext}'


def check_records(path, text, day, cad, end):
    """text: records of one day without header; end: time of the last one expected"""
    times = [dt.datetime(day.year, day.month, day.day) + dt.timedelta(minutes=m)
             for m in range(0, 1440, cad)]
    times = [t for t in times if t <= end]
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


def read(path):
    try:
        with open(path) as f:
            return f.read()
    except FileNotFoundError:
        raise Bad(f'{path}: missing')


def year_end(year, cad):
    return dt.datetime(year + 1, 1, 1) - dt.timedelta(minutes=cad)


def check(args):
    header = read(os.path.join(REPO, 'QDheader.txt'))
    for year in range(args.year, args.year + args.n_years):
        end = year_end(year, args.cadence)
        if args.until:
            end = min(end, dt.datetime.strptime(args.until, '%Y-%m-%d') +
                      dt.timedelta(days=1, minutes=-args.cadence))
        n = 0
        for day in days(dt.date(year, 1, 1), end.date()):
            path = os.path.join(args.out, str(year), name(day, args.cadence, '.txt'))
            text = read(path)
            if not text.startswith(header):
                raise Bad(f'{path}: header differs from QDheader.txt')
            check_records(path, text[len(header):], day, args.cadence, end)
            n += 1
        print(f'{SUFFIX[args.cadence]} {year}: {n} files are complete')


def install(args):
    cad, year = args.cadence, args.year
    end = year_end(year, cad)
    if args.input_end:
        y, doy, h, m = (int(x) for x in args.input_end.split())
        t = dt.datetime(y, 1, 1) + dt.timedelta(days=doy - 1, hours=h, minutes=m)
        end = min(end, t)
    header = read(os.path.join(REPO, 'QDheader.txt'))
    work = os.path.join(args.work, str(year))
    texts = {}
    for day in days(dt.date(year, 1, 1), end.date()):
        path = os.path.join(work, name(day, cad))
        texts[name(day, cad, '.txt')] = text = read(path)
        check_records(path, text, day, cad, end)
    if not texts:
        raise Bad(f'{work}: no days before the end of the input')
    extra = {f for f in os.listdir(work) if f.endswith('_' + SUFFIX[cad])} - \
            {f[:-4] for f in texts}
    if extra:
        raise Bad(f'{work}: unexpected files {sorted(extra)}')
    restart = name(dt.date(year, 12, 31), cad, '.restart')
    whole = end == year_end(year, cad)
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
    i = sub.add_parser('install')
    i.add_argument('work')
    i.add_argument('out')
    i.add_argument('cadence', type=int, choices=SUFFIX)
    i.add_argument('year', type=int)
    i.add_argument('--input-end')
    i.set_defaults(func=install)
    args = p.parse_args()
    try:
        args.func(args)
    except Bad as e:
        sys.exit(f'ERROR: {e}')


if __name__ == '__main__':
    main()
