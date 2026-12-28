#!/usr/bin/env python3
"""Regression tests of the Qin-Denton build.

    python3 tests/test_qd.py                  all tests
    python3 tests/test_qd.py Hourly Build     some classes (or Class.test_name)

Classes: Hourly, FiveMin, OneMin, Restart, Build, Make. They are independent and can run at
the same time. Needs gfortran, numpy and the OMNI files in $DATA_DIR_RAW/omni, which are
only read. Everything is written to a new directory in $TMPDIR, removed at the end (kept if
KEEP=1). runQD is compiled with all run-time checks, traps for invalid floating point
operations, and signalling NaN in variables that are not set (-O1, because the vector
instructions of -O2 also touch array elements that are not used).
"""
import contextlib
import datetime as dt
import glob
import io
import os
import re
import runpy
import shutil
import subprocess
import sys
import tempfile
import unittest
from unittest import mock

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
sys.path.insert(0, HERE)
import reference                                                    # noqa: E402

OMNI = os.path.join(os.environ.get('DATA_DIR_RAW', ''), 'omni')
LOW = os.path.join(OMNI, 'low_res_omni', 'omni2_all_years.dat')
HIGH = os.path.join(OMNI, 'high_res_omni')
SFX = {60: 'hour', 5: '5min', 1: '1min'}
HRO = {5: 'omni_5min', 1: 'omni_min'}
FLAGS = ['-std=legacy', '-Werror=line-truncation', '-O1', '-g', '-fcheck=all',
         '-ffpe-trap=invalid,zero,overflow', '-finit-real=snan', '-finit-integer=-999999']
NAMES = ('By Bz V N P G1 G2 G3 sBy sBz sV sN sP sG1 sG2 sG3 Kp akp3 Dst Bz1 Bz2 Bz3 Bz4 Bz5 Bz6 '
         'W1 W2 W3 W4 W5 W6 sW1 sW2 sW3 sW4 sW5 sW6').split()
# half of the last digit of the output, and the averages are kept with 4 decimals
HALF_DIGIT = np.array([.005, .005, .05, .005, .005]) + 2e-4
ROOT = CODE = None


def setUpModule():
    global ROOT, CODE
    ROOT = tempfile.mkdtemp(prefix='qd_test_')
    CODE = os.path.join(ROOT, 'code')
    os.mkdir(CODE)
    for f in ('Code.f', 'Makefile', 'build_dataset.sh', 'check_daily.py', 'QDheader.txt', 'removeQDAfterDate.py'):
        shutil.copy(os.path.join(REPO, f), CODE)
    subprocess.run(['gfortran', *FLAGS, '-o', 'runQD', 'Code.f'], cwd=CODE, check=True, stderr=subprocess.DEVNULL)


def tearDownModule():
    if os.environ.get('KEEP'):
        print('kept', ROOT)
    else:
        shutil.rmtree(ROOT)


def new_dir(name):
    return tempfile.mkdtemp(prefix=name + '_', dir=ROOT)


def link_init(run, init, year):
    if init and os.path.isdir(f'{init}/{year}'):
        os.symlink(f'{init}/{year}', f'{run}/{year}')


def continuous(cad, year0, nyrs, init=None):
    """runQD by hand for nyrs years at once; returns the directory and the log"""
    run = new_dir(f'run{cad}')
    for d in ('hour', '5min', '1min', *map(str, range(year0, year0 + nyrs))):
        os.mkdir(f'{run}/{d}')
    link_init(run, init, year0 - 1)
    os.symlink(LOW, f'{run}/hour/omni2_hour.dat')
    if cad != 60:
        with open(LOW) as f, open(f'{run}/{SFX[cad]}/kpdst.lst', 'w') as g:
            g.writelines(x[:11] + x[218:221] + x[225:231] + '\n' for x in f if int(x[:4]) >= year0 - 1)
        with open(f'{run}/{SFX[cad]}/{HRO[cad]}.asc', 'w') as g:
            for y in range(year0 - 1, year0 + nyrs + 1):
                if os.path.exists(f'{HIGH}/{HRO[cad]}{y}.asc'):
                    with open(f'{HIGH}/{HRO[cad]}{y}.asc') as f:
                        shutil.copyfileobj(f, g)
    r = subprocess.run([f'{CODE}/runQD'], cwd=run, input=f'{cad} {year0} {nyrs}', text=True, capture_output=True)
    if r.returncode or 'ALL DONE' not in r.stdout:
        raise AssertionError(f'runQD exit code {r.returncode}\n{r.stdout[-2000:]}{r.stderr[-2000:]}')
    return run, r.stdout


def build(cad, year0, nyrs, out=None, init=None, raw=None, this_year=None):
    """build_dataset.sh; returns the output directory and the finished process"""
    out = out or new_dir(f'out{cad}')
    env = dict(os.environ)
    env.pop('INIT_DIR', None)
    if init:
        env['INIT_DIR'] = init
    if raw:
        env['DATA_DIR_RAW'] = raw
    if this_year:                                                   # stand-in for date
        b = new_dir('bin')
        with open(f'{b}/date', 'w') as f:
            f.write(f'#!/bin/sh\necho {this_year}\n')
        os.chmod(f'{b}/date', 0o755)
        env['PATH'] = b + ':' + env['PATH']
    r = subprocess.run([f'{CODE}/build_dataset.sh', *map(str, (cad, year0, nyrs)), out], env=env, text=True,
                       capture_output=True)
    return out, r


def hourly_raw(edit=None, first=1981, last=1984):
    """raw data directory with an edited copy of some years of the hourly file"""
    raw = new_dir('raw')
    os.makedirs(f'{raw}/omni/low_res_omni')
    os.mkdir(f'{raw}/omni/high_res_omni')
    with open(LOW) as f:
        rows = [x for x in f if first <= int(x[:4]) <= last]
    if edit:
        edit(rows)
    with open(f'{raw}/omni/low_res_omni/omni2_all_years.dat', 'w') as f:
        f.writelines(rows)
    return raw


def records(directory, cad, year0, nyrs):
    res = []
    for y in range(year0, year0 + nyrs):
        for ext in ('', '.txt'):
            for path in sorted(glob.glob(f'{directory}/{y}/QinDenton_*_{SFX[cad]}{ext}')):
                with open(path) as f:
                    res += [x for x in f if x[0] != '#']
    return res


def numbers(rows):
    return np.array([x.split()[7:] for x in rows], float)


def read(path):
    with open(path) as f:
        return f.read()


def snapshot(directory):
    return {p: (os.stat(p).st_mtime_ns, read(p))
            for p in glob.glob(f'{directory}/**', recursive=True) if os.path.isfile(p)}


class Case(unittest.TestCase):
    longMessage = True

    def same(self, a, b, cad, year0, nyrs):
        """the same number of complete records, and the same text in every column"""
        ra, rb = records(a, cad, year0, nyrs), records(b, cad, year0, nyrs)
        days = sum(366 if y % 4 == 0 else 365 for y in range(year0, year0 + nyrs))
        self.assertEqual(len(ra), days * 1440 // cad)
        self.assertEqual([x[:19] for x in ra], [x[:19] for x in rb])
        if ra != rb:
            na, nb = numbers(ra), numbers(rb)
            d = abs(na - nb)
            self.fail('\n' + '\n'.join(f'{NAMES[k]}: {np.count_nonzero(d[:, k])} differ, max {np.nanmax(d[:, k])}'
                                       for k in range(len(NAMES)) if d[:, k].any()))
        self.assertTrue(np.isfinite(numbers(ra)).all())

    def matches_reference(self, directory, cad, year0, nyrs):
        if cad == 60:
            t, v, s = reference.fill_hourly(*archive(), year0, nyrs)
        else:
            parts = [reference.read_omni(f'{HIGH}/{HRO[cad]}{y}.asc', cad)
                     for y in range(year0 - 1, year0 + nyrs + 1) if os.path.exists(f'{HIGH}/{HRO[cad]}{y}.asc')]
            t, v, s = reference.fill_high_res(*(np.concatenate(x) for x in zip(*parts)), year0, nyrs, cad)
        out = numbers(records(directory, cad, year0, nyrs))
        self.assertEqual(len(out), len(v))
        self.assertTrue((abs(out[:, :5] - v) <= HALF_DIGIT).all(), abs(out[:, :5] - v).max(axis=0))
        np.testing.assert_array_equal(out[:, 8:13], s)
        self.assertTrue((s < 2).any())                              # there were gaps to fill
        self.matches_definitions(out, t, cad, year0)

    def matches_definitions(self, out, t, cad, year0):
        """Kp, akp3, Dst, G1-G3 and W1-W6; the message has all columns that are wrong"""
        wrong = []
        for name, (x, expected, tol) in reference.derived(out, t, kp_dst(), year0, cad).items():
            self.assertEqual(len(x), len(expected))
            d = abs(x - expected)
            bad = np.count_nonzero(~(d <= tol))                     # also NaN
            if bad:
                wrong.append(f'{name}: {bad} of {len(d)} differ from the definition, max {d.max():.4g}')
        if wrong:
            self.fail('\n' + '\n'.join(wrong))

    def ok(self, r):
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)

    def fails(self, r, message):
        self.assertNotEqual(r.returncode, 0, r.stdout)
        self.assertRegex(r.stderr, message)


_archive = []
_kp_dst = []


def archive():
    if not _archive:
        _archive.extend(reference.read_omni(LOW, 60))
    return _archive


def kp_dst():
    if not _kp_dst:
        _kp_dst.extend(reference.read_kp_dst(LOW))
    return _kp_dst


# ------------------------------------------------------------------ numerical consistency

class Hourly(Case):
    def test_long_gap_over_new_year(self):
        """October 1982 to February 1983: one run, two runs and the definition agree"""
        init = continuous(60, 1981, 1)[0]
        with_header(init, 60, 1981)
        a, _ = continuous(60, 1982, 2, init)
        b, r = build(60, 1982, 2, init=init)
        self.ok(r)
        self.assertRegex(r.stdout, 'hour 1983: 365 files; initial state: restart file')
        self.same(a, b, 60, 1982, 2)
        self.matches_reference(a, 60, 1982, 2)

    def test_start_of_archive(self):
        """1963-1965: no data before November 1963, 1964 is a leap year"""
        a, log = continuous(60, 1963, 3)
        self.assertIn('initial state: averages', log)
        b, r = build(60, 1963, 3)
        self.ok(r)
        self.same(a, b, 60, 1963, 3)
        self.matches_reference(a, 60, 1963, 3)

    def test_end_of_archive(self):
        """the last year has the same records as runQD, but ends with the OMNI data"""
        t, v = archive()
        with open(LOW) as f:
            kp, dst = np.array([(int(x[218:221]), int(x[225:231])) for x in f]).T
        end = min(np.flatnonzero(x)[-1] for x in ((~np.isnan(v)).any(axis=1), kp != 99, dst != 99999))
        last, day, hour, _ = map(int, t[end])
        end = dt.datetime(last, 1, 1) + dt.timedelta(days=day, hours=hour)
        a, _ = continuous(60, last - 2, 3)
        b, r = build(60, last - 2, 3)
        self.ok(r)
        self.same(a, b, 60, last - 2, 2)
        ra, rb = records(a, 60, last, 1), records(b, 60, last, 1)
        self.assertEqual(rb[-1][:19], end.isoformat())
        self.assertEqual(rb, ra[:day * 24 + hour + 1])
        self.matches_reference(a, 60, last - 2, 3)

    def test_62_years(self):
        """more than 550000 records with the years on each side"""
        a, log = continuous(60, 1963, 62)
        self.assertNotIn('WARNING', log)
        self.assertEqual(sorted(x for x in os.listdir(a) if x.isdigit()), [str(y) for y in range(1963, 2025)])
        self.matches_reference(a, 60, 1963, 62)
        self.assertEqual(len(glob.glob(f'{a}/*/QinDenton_*_hour')), 22646)

    def test_first_hour_uses_previous_hour(self):
        """W at 1981-01-01 00:00 from the state and the solar wind one hour before"""
        a, _ = continuous(60, 1980, 1)
        with_header(a, 60, 1980)
        b, _ = continuous(60, 1981, 1, a)
        before, after = numbers(records(a, 60, 1980, 1)[-1:])[0], numbers(records(b, 60, 1981, 1)[:1])[0]
        w, f = read_restart(f'{a}/1980/QinDenton_19801231_hour.restart')[:, [0, 2]].T
        r = np.array([.39, .7, .031, .58, 1.15, .88])
        beta, lam = np.array([.8, .18, 2.32, 1.25, 1.6, 2.4]), np.array([.39, .46, .39, .42, .41, 1.29])
        new = w * np.exp(-r)
        for q in range(4):                                          # quarters of an hour back
            v, n = (after[k] + (before[k] - after[k]) * q / 4 for k in (2, 3))
            bs = np.maximum(0, -(after[19:25] + (before[19:25] - after[19:25]) * q / 4))
            new += r / 4 * np.exp(-r * q / 4) * (n / 5)**lam * (v / 400)**beta * (bs / 5)**np.array(reference.GAMMA)
        np.testing.assert_allclose(after[25:31], new * f, atol=6e-4)


class FiveMin(Case):
    def test_year_boundary(self):
        """leap year 2020 and 2021, started from the hourly state of 2019"""
        init = continuous(60, 2019, 1)[0]
        with_header(init, 60, 2019)
        a, _ = continuous(5, 2020, 2, init)
        b, r = build(5, 2020, 2, init=init)
        self.ok(r)
        self.assertRegex(r.stdout, '5min 2021: 365 files; initial state: restart file')
        self.same(a, b, 5, 2020, 2)
        self.matches_reference(a, 5, 2020, 2)

    def test_gap_is_filled_in_order(self):
        """gaps of 11 samples of By and 27 of pressure: from the first value to the last"""
        raw = hourly_raw(first=2020, last=2022)
        rows = read(f'{HIGH}/omni_5min2021.asc').splitlines(keepends=True)
        gaps = ((0, 11, 1.0, 9.0), (4, 27, 2.0, 6.0))
        for k, n, first, last in gaps:
            col, width, fill = reference.COLUMNS[5][k]
            for i in range(n + 2):
                x = first if i == 0 else last if i == n + 1 else fill
                rows[1000 + i] = rows[1000 + i][:col] + f'{x:{width}.2f}' + rows[1000 + i][col + width:]
        with open(f'{raw}/omni/high_res_omni/omni_5min2021.asc', 'w') as f:
            f.writelines(rows)
        out, r = build(5, 2021, 1, raw=raw)
        self.ok(r)
        v = numbers(records(out, 5, 2021, 1))
        for k, n, first, last in gaps:
            x = v[1000:1002 + n, k]
            self.assertTrue((np.diff(x) >= 0).all(), x)
            np.testing.assert_allclose(x + x[::-1], first + last, atol=0.011)       # symmetric
            self.assertEqual((x[0], x[-1]), (first, last))

    def test_1995_starts_from_hourly_1994(self):
        out, r = build(60, 1994, 1)
        self.ok(r)
        _, r = build(5, 1995, 1, out=out)
        self.ok(r)
        self.assertIn('5min 1995: 365 files; initial state: daily file 1994/QinDenton_19941231_hour.txt', r.stdout)


class OneMin(Case):
    def test_year_boundary(self):
        a, _ = continuous(1, 2020, 2)
        b, r = build(1, 2020, 2)
        self.ok(r)
        self.assertRegex(r.stdout, '1min 2021: 365 files; initial state: restart file')
        self.same(a, b, 1, 2020, 2)
        self.matches_reference(a, 1, 2020, 2)


# ------------------------------------------------------------------ restart files

def with_header(directory, cad, year):
    header = read(f'{CODE}/QDheader.txt')
    for p in glob.glob(f'{directory}/{year}/QinDenton_*_{SFX[cad]}'):
        with open(p + '.txt', 'w') as f:
            f.write(header + read(p))
        os.unlink(p)


def read_restart(path):
    rows = [x.split() for x in read(path).splitlines() if re.match(r' \d ', x)]
    return np.array(rows, float)[:, 1:]


class Restart(Case):
    daily, state = '1982/QinDenton_19821231_hour.txt', '1982/QinDenton_19821231_hour.restart'

    @classmethod
    def setUpClass(cls):
        cls.good, _ = continuous(60, 1982, 2)
        with_header(cls.good, 60, 1982)

    def start(self, edit_state=None, edit_daily=None):
        """run 1983 after an edit of the files of 1982-12-31; an edit to None removes one"""
        init = new_dir('init')
        os.mkdir(f'{init}/1982')
        for name, edit in ((self.state, edit_state), (self.daily, edit_daily)):
            text = read(f'{self.good}/{name}')
            text = edit(text) if edit else text
            if text is not None:
                with open(f'{init}/{name}', 'w') as f:
                    f.write(text)
        return continuous(60, 1983, 1, init)

    def test_good_state_is_exact(self):
        run, log = self.start()
        self.assertIn('initial state: restart file', log)
        self.same(run, self.good, 60, 1983, 1)
        a, b = (read_restart(f'{d}/1983/QinDenton_19831231_hour.restart') for d in (run, self.good))
        np.testing.assert_array_equal(a, b)

    def test_unusable_state(self):
        """a missing, stale or damaged restart file is not used; the daily file is"""
        w1 = re.search(r'\n 1  (\S+)', read(f'{self.good}/{self.state}')).group(1)
        legacy = None
        for why, edit in {
                'does not exist': lambda s: None,
                'cannot be read': lambda s: s[:300],
                ' cannot be read': lambda s: '',
                '  cannot be read': lambda s: s.replace(w1, 'x' * len(w1)),
                '   cannot be read': lambda s: s.replace('restart 1', 'restart 2'),
                'other cadence or time': lambda s: s.replace('cadence  60', 'cadence   5'),
                ' other cadence or time': lambda s: s.replace('1982 12 31', '1981 12 31'),
                '  other cadence or time': lambda s: s.replace('31 23  0', '31 22  0'),
                'W or Wf is out of range': lambda s: s.replace(w1, 'NaN'.rjust(len(w1))),
                ' W or Wf is out of range': lambda s: s.replace(w1, '-' + w1[1:]),
                'does not match the daily file': lambda s: s.replace(w1, f'{float(w1) + 0.002:.8E}'.replace('E-', 'E-0'))
        }.items():
            with self.subTest(why=why):
                run, log = self.start(edit)
                self.assertIn(f'restart file not used: {why.strip()}', log)
                self.assertIn(f'initial state: daily file {self.daily}', log)
                rows = records(run, 60, 1983, 1)
                legacy = legacy or rows
                self.assertEqual(rows, legacy)

    def test_unusable_daily_file(self):
        """without the daily file, e.g. after trimming, the restart file is stale"""
        for why, edit in {'does not exist': lambda s: None,
                          'does not end with the last record': lambda s: s[:-1000],
                          'last record cannot be read': lambda s: s[:-20] + '\n'}.items():
            with self.subTest(why=why):
                _, log = self.start(None, edit)
                self.assertIn(f'not used: {why}', log)
                self.assertIn('initial state: averages', log)

    def test_legacy_precision(self):
        """from the daily file alone: W within 0.001, status differs for some hours"""
        run, _ = self.start(lambda s: None)
        a, b = numbers(records(run, 60, 1983, 1)), numbers(records(self.good, 60, 1983, 1))
        self.assertTrue((abs(a - b)[:, 25:31] <= 0.00101).all())
        np.testing.assert_array_equal(a[:, :25], b[:, :25])
        self.assertLess((a != b).any(axis=1).nonzero()[0].max(), 24 * 60)


# ------------------------------------------------------------------ incomplete builds

def set_fill(rows, cad, start, stop=None, wind=True, indices=True):
    """fill values in rows[start:stop], as OMNI has them after the end of the data"""
    columns = list(reference.COLUMNS[cad]) if wind else []
    if indices and cad == 60:
        columns += [(218, 3, 99), (225, 6, 99999)]                  # Kp, Dst
    for i in range(*slice(start, stop).indices(len(rows))):
        for col, width, fill in columns:
            rows[i] = rows[i][:col] + str(fill).rjust(width) + rows[i][col + width:]


def add_high_res(raw, cad, year, edit=None):
    """a copy of a high-resolution file, edited, in a raw data directory"""
    rows = read(f'{HIGH}/{HRO[cad]}{year}.asc').splitlines(keepends=True)
    if edit:
        edit(rows)
    with open(f'{raw}/omni/high_res_omni/{HRO[cad]}{year}.asc', 'w') as f:
        f.writelines(rows)


class Build(Case):
    def test_bad_hourly_input(self):
        """read errors and incomplete input stop the build; existing files stay"""
        def cut(rows):
            del rows[8760 - 24 * 40:]

        def set_row(i, text):
            def edit(rows):
                rows[i] = text(rows[i])
            return edit

        raw = hourly_raw()
        out, r = build(60, 1981, 1, raw=raw)
        self.ok(r)
        good = snapshot(out)
        for name, edit, message in (
                ('malformed', set_row(100, lambda x: 'THIS IS A MALFORMED RECORD\n'), r'record +101 *: cannot be read'),
                ('bad number', set_row(100, lambda x: x[:80] + 'x' + x[81:]), r'record +101 *: cannot be read'),
                ('blank', set_row(100, lambda x: '\n'), r'record +101 *: cannot be read'),
                ('cut short', set_row(8759, lambda x: x[:100] + '\n'), 'cannot be read'),
                ('cut short at the end', set_row(-1, lambda x: x[:100]), 'last record is cut short'),
                ('missing', set_row(100, lambda x: ''), 'missing, repeated or misplaced record'),
                ('repeated', set_row(100, lambda x: x + x), 'missing, repeated or misplaced record'),
                ('bad year after', set_row(9000, lambda x: 'x' + x[1:]), r'record +9001 *: cannot be read'),
                ('early end', cut, 'expected 24|missing')):
            with self.subTest(name):
                last = 1981 if name in ('early end', 'cut short') else 1982
                _, r = build(60, 1981, 1, out=out, raw=hourly_raw(edit, last=last))
                self.fails(r, message)
                self.assertIn('was not changed', r.stderr)
                self.assertEqual(snapshot(out), good)

    def test_bad_high_res_input(self):
        raw = hourly_raw(first=2020, last=2022)
        src = f'{HIGH}/omni_5min2021.asc'
        for name, edit, message in (('malformed', lambda x: ['garbage\n'], 'cannot be read'),
                                    ('missing', lambda x: [], 'misplaced record')):
            with self.subTest(name):
                rows = read(src).splitlines(keepends=True)
                rows[500:501] = edit(rows[500])
                with open(f'{raw}/omni/high_res_omni/omni_5min2021.asc', 'w') as f:
                    f.writelines(rows)
                out, r = build(5, 2021, 1, raw=raw)
                self.fails(r, message)
                self.assertEqual(snapshot(out), {})

    def test_current_year(self):
        """it may end with the input, and is skipped without data; a past year may not"""
        def cut(rows):
            del rows[8760 + 24 * 300 + 13:]

        raw = hourly_raw(cut, last=1982)
        out, r = build(60, 1981, 3, raw=raw, this_year=1982)
        self.ok(r)
        self.assertRegex(r.stdout, r'hour 1982: 301 files, the input ends at 1982-10-28 12:00')
        self.assertIn('hour 1983: no OMNI data yet, skipped', r.stdout)
        _, r = build(60, 1982, 1, out=out, raw=hourly_raw(lambda x: x.__delitem__(slice(8760 + 24 * 200, None)), last=1982),
                     this_year=1982)
        # OMNI has no solar wind at 22:00 and 23:00
        self.fails(r, 'the input ends at 1982-07-19 21:00, but .* has files from 1982-07-20 on')
        out, r = build(60, 1982, 1, raw=raw, this_year=1983)
        self.fails(r, 'QinDenton_19821028_hour: 13 records, expected 24')
        _, r = build(60, 1983, 1, raw=raw, this_year=1983)
        self.ok(r)
        self.assertIn('hour 1983: no OMNI data yet, skipped', r.stdout)
        _, r = build(60, 1983, 1, raw=raw, this_year=1984)
        self.fails(r, 'no hour OMNI data for 1983')

    def test_current_year_high_res(self):
        """5 min ends with the hourly or with the 5-min input"""
        for hours, rows5, end in ((24 * 40 + 5, 288 * 60, '2021-02-10 04:55'), (24 * 60, 288 * 40 + 7, '2021-02-10 00:30')):
            with self.subTest(end):
                raw = hourly_raw(lambda x: x.__delitem__(slice(8784 + hours, None)), first=2020, last=2021)
                with open(f'{raw}/omni/high_res_omni/omni_5min2021.asc', 'w') as f:
                    f.writelines(read(f'{HIGH}/omni_5min2021.asc').splitlines(keepends=True)[:rows5])
                _, r = build(5, 2021, 1, raw=raw, this_year=2021)
                self.ok(r)
                self.assertIn(f'41 files, the input ends at {end}', r.stdout)
                self.assertIn('WARNING: no 5min OMNI data for 2020', r.stderr)

    def ends_at(self, out, cad, year, end):
        """the files of a year stop at end, without fill values and without a restart file"""
        rows = records(out, cad, year, 1)
        self.assertEqual(rows[-1][:19], end)
        self.assertEqual(len(rows), (dt.datetime.fromisoformat(end) - dt.datetime(year, 1, 1)).total_seconds()
                         // (60 * cad) + 1)
        v = numbers(rows)
        self.assertTrue((v[:, 16:18] < 99).all() and (v[:, 18] != 99999).all())
        self.assertEqual(glob.glob(f'{out}/{year}/*.restart'), [])

    def test_padded_year(self):
        """OMNI pads 2021 and 2022 with fill: 2021 ends with the data, 2022 has none"""
        n = 8784 + 24 * 200                                         # 2021-07-20 00:00
        for wind, indices, end in ((n + 5, n + 9, '2021-07-20T04:00:00'), (n + 9, n + 3, '2021-07-20T02:00:00')):
            def edit(rows):
                set_fill(rows, 60, wind, indices=False)
                set_fill(rows, 60, indices, wind=False)
            raw = hourly_raw(edit, first=2020, last=2022)
            for this_year in (2021, 2022):                          # 2022: a build in January
                with self.subTest(end=end, this_year=this_year):
                    out, r = build(60, 2021, 2, raw=raw, this_year=this_year)
                    self.ok(r)
                    self.assertIn(f'hour 2021: 201 files, the input ends at {end[:16].replace("T", " ")}', r.stdout)
                    self.assertIn('hour 2022: no OMNI data yet, skipped', r.stdout)
                    self.ends_at(out, 60, 2021, end)
                    self.assertEqual(os.listdir(out), ['2021'])
        with self.subTest('a restart file of an older build is removed'):
            old = f'{out}/2021/QinDenton_20211231_hour.restart'
            open(old, 'w').close()
            _, r = build(60, 2021, 1, out=out, raw=raw, this_year=2021)
            self.ok(r)
            self.assertFalse(os.path.exists(old))
        with self.subTest('cut short in the fill values'):
            def cut(rows):
                edit(rows)
                del rows[8784 + 24 * 300 + 7:]
            good = snapshot(out)
            _, r = build(60, 2021, 1, out=out, raw=hourly_raw(cut, first=2020, last=2021), this_year=2022)
            self.fails(r, 'QinDenton_20211028_hour: 7 records, expected 24')
            self.assertIn('was not changed', r.stderr)
            self.assertEqual(snapshot(out), good)

    def test_padded_year_high_res(self):
        """5 min ends with the solar wind, or half an hour after the last Kp and Dst"""
        hour = 24 * 40 + 4                                          # 2021-02-10 04:00
        for hours, rows5, end in ((hour + 24, 12 * hour + 3, '2021-02-10T04:10:00'),
                                  (hour + 1, 12 * hour + 99, '2021-02-10T04:25:00')):
            raw = hourly_raw(lambda x: set_fill(x, 60, 8784 + hours), first=2020, last=2022)
            add_high_res(raw, 5, 2021, lambda x: set_fill(x, 5, rows5))
            add_high_res(raw, 5, 2022, lambda x: set_fill(x, 5, 0))
            for this_year in (2021, 2022):
                with self.subTest(end=end, this_year=this_year):
                    out, r = build(5, 2021, 2, raw=raw, this_year=this_year)
                    self.ok(r)
                    self.assertIn('5min 2022: no OMNI data yet, skipped', r.stdout)
                    self.ends_at(out, 5, 2021, end)
        with self.subTest('cut short'):
            add_high_res(raw, 5, 2021, lambda x: (set_fill(x, 5, rows5), x.__delitem__(slice(288 * 300 + 7, None))))
            os.unlink(f'{raw}/omni/high_res_omni/omni_5min2022.asc')
            out, r = build(5, 2021, 1, raw=raw, this_year=2022)
            self.fails(r, 'QinDenton_20211028_5min: 7 records, expected 288')
            self.assertEqual(snapshot(out), {})

    def test_past_year_of_fill(self):
        """it is an error, at the end of the archive and before it; existing files stay"""
        out, r = build(60, 2021, 1, raw=hourly_raw(first=2020, last=2022))
        self.ok(r)
        good = snapshot(out)
        for name, edit, message in (
                ('at the end', lambda x: set_fill(x, 60, 8784), 'no hour OMNI data for 2021'),
                ('all', lambda x: set_fill(x, 60, 8784, 8784 + 8760), 'fill value in Kp, akp3 or Dst'),
                ('solar wind', lambda x: set_fill(x, 60, 8784, 8784 + 8760, indices=False), 'no observed value')):
            with self.subTest(name):
                _, r = build(60, 2021, 1, out=out, raw=hourly_raw(edit, first=2020, last=2022), this_year=2022)
                self.fails(r, message)
                self.assertIn('was not changed', r.stderr)
                self.assertEqual(snapshot(out), good)

    def test_data_end_1min(self):
        """with and without an hourly record after the last Kp and Dst"""
        raw = hourly_raw(lambda x: set_fill(x, 60, 8784 + 5), first=2020, last=2021)
        add_high_res(raw, 1, 2021)
        self.assertEqual(self.data_end(raw, 1), '2021 1 4 29\n')
        raw = hourly_raw(lambda x: x.__delitem__(slice(8784 + 5, None)), first=2020, last=2021)
        add_high_res(raw, 1, 2021)
        self.assertEqual(self.data_end(raw, 1), '2021 1 4 59\n')
        add_high_res(raw, 1, 2021, lambda x: set_fill(x, 1, 4 * 60 + 13))
        self.assertEqual(self.data_end(raw, 1), '2021 1 4 12\n')

    def data_end(self, raw, cad):
        return subprocess.run([sys.executable, f'{CODE}/check_daily.py', 'data-end', f'{raw}/omni', str(cad)],
                              text=True, capture_output=True, check=True).stdout

    def trim_files(self):
        """empty files of 100 days up to 2024-12-31"""
        out = new_dir('trim')
        os.mkdir(f'{out}/2024')
        for d in range(100):
            for f in ('hour.txt', '5min.txt', '1min.txt') + ('hour.restart',) * (d == 0):
                day = dt.date(2024, 12, 31) - dt.timedelta(days=d)
                open(f'{out}/2024/QinDenton_{day:%Y%m%d}_{f}', 'w').close()
        return out

    def test_trim_limit(self):
        """more than 60 days are only removed with --force, and none with --dry-run"""
        def trim(*args):
            return subprocess.run([sys.executable, f'{CODE}/removeQDAfterDate.py', *args], cwd=out, text=True,
                                  capture_output=True)
        out = self.trim_files()
        everything = snapshot(out)
        r = trim('-d', '2024-10-31')
        self.assertEqual(r.returncode, 1)
        self.assertRegex(r.stderr, '61 days .* Nothing was deleted')
        self.assertEqual(snapshot(out), everything)
        for args in (['-n', '-d', '2024-12-29'], ['--dry-run', '--force', '-d', '2024-12-29']):
            r = trim(*args)
            self.ok(r)
            self.assertEqual(len(re.findall(r'^2024/QinDenton_202412(30|31)_', r.stdout, re.M)), 7)
            self.assertEqual(len(r.stdout.splitlines()), 8)
            self.assertEqual(snapshot(out), everything)
        self.assertEqual(trim('--max-days', '1', '-d', '2024-12-29').returncode, 1)
        self.assertEqual(snapshot(out), everything)
        self.ok(trim('-d', '2024-11-01'))                           # 60 days
        self.assertEqual(len(os.listdir(f'{out}/2024')), 40 * 3)
        self.ok(trim('--force', '-d', '2024-01-01'))
        self.assertEqual(os.listdir(f'{out}/2024'), [])

    def test_trim_date_from_page(self):
        def trim(line, *args):
            page = io.BytesIO(f'<html>\n{line}\n</html>\n'.encode())
            with mock.patch('urllib.request.urlopen', return_value=page), \
                    mock.patch.object(sys, 'argv', ['removeQDAfterDate.py', '-a', *args]), \
                    contextlib.redirect_stdout(io.StringIO()):
                runpy.run_path(f'{CODE}/removeQDAfterDate.py', run_name='__main__')
        out = self.trim_files()
        everything = snapshot(out)
        self.addCleanup(os.chdir, os.getcwd())
        os.chdir(out)
        for line, error, message in (
                ('IMF and Plasma 1981-01-01 1994-12-31 2024-12-29', SystemExit, 'Nothing was deleted'),
                ('IMF and Plasma 2024-12-29 1981-01-01', Exception, "Can't uniquely"),
                ('IMF and Plasma 1981-01-01 2024-13-29', Exception, "Can't uniquely"),
                ('IMF and Plasma 2024-12-29', Exception, "Can't uniquely"),
                ('Plasma 1981-01-01 2024-12-29', Exception, "Can't uniquely")):
            with self.subTest(line):
                with self.assertRaisesRegex(error, message):
                    trim(line)
                self.assertEqual(snapshot(out), everything)
        trim('IMF and Plasma 1981-01-01 - 2024-12-29', '-n')
        self.assertEqual(snapshot(out), everything)
        trim('IMF and Plasma 1981-01-01 - 2024-12-29')
        self.assertEqual(len(os.listdir(f'{out}/2024')), 98 * 3)
        trim('IMF and Plasma 1981-01-01 1994-12-31 2024-12-29', '--force')
        self.assertEqual(os.listdir(f'{out}/2024'), [])

    def test_trim(self):
        """trimming also removes the restart file; the next year does not use fill data"""
        out, r = build(60, 2024, 1)
        self.ok(r)
        self.assertTrue(os.path.exists(f'{out}/2024/QinDenton_20241231_hour.restart'))
        subprocess.run([sys.executable, f'{CODE}/removeQDAfterDate.py', '-d', '2024-12-20'], cwd=out, check=True)
        self.assertEqual(sorted(os.listdir(f'{out}/2024'))[-1], 'QinDenton_20241220_hour.txt')
        self.assertEqual(self.check(out, 60, 2024, '--until', '2024-12-20').returncode, 0)
        self.fails(self.check(out, 60, 2024), '20241221_hour.txt: missing')
        _, r = build(60, 2025, 1, out=out)
        self.ok(r)
        self.assertIn('initial state: averages', r.stdout)

    def check(self, out, cad, year, *more):
        return subprocess.run([sys.executable, f'{CODE}/check_daily.py', 'check', out, str(cad), str(year), *more],
                              text=True, capture_output=True)

    def test_check_daily(self):
        """every kind of damage is found, at all cadences, in a leap year"""
        header = read(f'{CODE}/QDheader.txt')
        values = '  1.00  -1.00  400.0    5.00   2.00    1.00   1.00   1.00  2 2 2 2 2 2 2 2   1.00  1.00   -10 ' \
                 + '  -1.00' * 6 + '    1.000' * 6 + '  2 2 2 2 2 2\n'
        for cad in SFX:
            out = new_dir('chk')
            os.mkdir(f'{out}/2020')
            for d in range(366):
                day = dt.datetime(2020, 1, 1) + dt.timedelta(days=d)
                times = [day + dt.timedelta(minutes=m) for m in range(0, 1440, cad)]
                with open(f'{out}/2020/QinDenton_{day:%Y%m%d}_{SFX[cad]}.txt', 'w') as f:
                    f.write(header + ''.join(f'{t:%Y-%m-%dT%H:%M:%S %Y %m %d %H %M 00} {values}' for t in times))
            self.ok(self.check(out, cad, 2020))
            path = f'{out}/2020/QinDenton_20200229_{SFX[cad]}.txt'
            text = read(path)
            lines = text.splitlines(keepends=True)
            for name, bad, message in (
                    ('no leap day', None, 'missing'),
                    ('no last record', ''.join(lines[:-1]), 'records, expected'),
                    ('repeated record', ''.join(lines[:-1] + lines[-2:-1]), 'time is'),
                    ('NaN', text[:-20].rsplit('1.000', 1)[0] + '  NaN' + text[-20:], 'finite|columns'),
                    ('overflow', text.replace('  400.0', '*******', 1), 'finite|columns'),
                    ('status', text[:-2] + '3\n', 'status'),
                    ('Kp fill', text.replace('2   1.00  1.00   -10', '2  99.00  1.00   -10', 1), 'fill value in Kp'),
                    ('akp3 fill', text.replace('2   1.00  1.00   -10', '2   1.00 99.00   -10', 1), 'fill value in Kp'),
                    ('Dst fill', text.replace('2   1.00  1.00   -10', '2   1.00  1.00 99999', 1), 'fill value in Kp'),
                    ('no header', ''.join(lines[192:]), 'header')):
                with self.subTest(cad=cad, name=name):
                    os.unlink(path)
                    if bad is not None:
                        with open(path, 'w') as f:
                            f.write(bad)
                    self.fails(self.check(out, cad, 2020), message)
                    with open(path, 'w') as f:
                        f.write(text)
        self.fails(self.check(out, cad, 2020, '--until', '2019-12-31'), '1min 2020: no days to check')
        self.fails(self.check(out, cad, 2020, '0'), 'no years to check')
        self.ok(self.check(out, cad, 2020, '--until', '2020-01-01'))
        second = f'{out}/2020/QinDenton_20200102_1min.txt'           # a last day that is incomplete
        text = read(second)
        with open(second, 'w') as f:
            f.write(''.join(text.splitlines(keepends=True)[:-10]))
        self.ok(self.check(out, cad, 2020, '--until', '2020-01-02T23:49'))
        self.fails(self.check(out, cad, 2020, '--until', '2020-01-02T23:50'), '1430 records, expected 1431')
        self.fails(self.check(out, cad, 2020, '--until', '2020-01-02'), '1430 records, expected 1440')
        with open(second, 'w') as f:
            f.write(text)
        first = f'{out}/2020/QinDenton_20200101_1min.txt'
        text = read(first)
        with open(first, 'w') as f:                                 # By Bz V N P filled, G not
            f.write(text.replace('2 2 2 2 2 2 2 2 ', '0 1 0 1 0 2 2 2 '))
        self.fails(self.check(out, cad, 2020, '--until', '2020-01-01'), 'no observed value')
        self.ok(self.check(out, cad, 2020, '--until', '2020-01-02'))


# ------------------------------------------------------------------ order of a parallel make

class Make(Case):
    def setUp(self):
        self.d = new_dir('make')
        shutil.copy(f'{REPO}/Makefile', self.d)
        self.log = f'{self.d}/log'

        def script(name, text):
            with open(f'{self.d}/{name}', 'w') as f:
                f.write(text)
            os.chmod(f'{self.d}/{name}', 0o755)
        step = 'echo "%s start" >> ' + self.log + '; sleep 0.2; echo "%s end" >> ' + self.log + '\n'
        os.mkdir(f'{self.d}/bin')
        script('wget', '#!/bin/sh\n[ -n "$FAIL" ] && exit 4\n' + step % (('download',) * 2))
        script('bin/gfortran', '#!/bin/sh\n' + step % (('compile',) * 2) + 'touch runQD\n')
        script('build_dataset.sh', '#!/bin/sh\n' + step % (('build $1',) * 2))
        script('removeQDAfterDate.py', f'open({self.log!r}, "a").write("trim start\\ntrim end\\n")\n')
        os.symlink(sys.executable, f'{self.d}/bin/python')
        open(f'{self.d}/Code.f', 'w').close()

    def make(self, *args, **env):
        if os.path.exists(self.log):
            os.unlink(self.log)
        os.makedirs(f'{self.d}/out/qindenton', exist_ok=True)
        env = dict(os.environ, DATA_DIR_RAW=f'{self.d}/raw', DATA_DIR_PROCESSED=f'{self.d}/out',
                   PATH=f'{self.d}/bin:' + os.environ['PATH'], **env)
        for k in ('MAKEFLAGS', 'MAKELEVEL', 'MFLAGS'):
            env.pop(k, None)
        r = subprocess.run(['make', *args, f'WGET={self.d}/wget'], cwd=self.d, env=env, text=True, capture_output=True)
        log = read(self.log).splitlines() if os.path.exists(self.log) else []
        return r, log

    ORDER = ['download'] + ['compile', 'build 60', 'build 5', 'build 1', 'trim']

    def in_order(self, log):
        """no step starts before the last end of the step before it"""
        steps = [x.rsplit(' ', 1)[0] for x in log]
        self.assertEqual(steps, sorted(steps, key=self.ORDER.index))
        self.assertEqual(sorted(set(steps), key=self.ORDER.index), self.ORDER)

    def test_parallel_all(self):
        for args in (['-j4', 'all'], ['-j4'], ['-j4', 'omniupdate', 'build', 'dataset', 'trim'], ['all']):
            with self.subTest(args):
                if os.path.exists(f'{self.d}/runQD'):
                    os.unlink(f'{self.d}/runQD')
                r, log = self.make(*args)
                self.ok(r)
                self.in_order(log)

    def test_failed_download_stops(self):
        for k in ([], ['-k']):
            r, log = self.make('-j4', *k, 'all', FAIL='1')
            self.assertNotEqual(r.returncode, 0)
            self.assertEqual(log, [])

    def test_single_targets(self):
        for target, steps in (('trim', {'trim'}), ('build', {'compile'}), ('omniupdate', {'download'}),
                              ('dataset', {'build 60', 'build 5', 'build 1'})):
            with self.subTest(target):
                r, log = self.make('-j4', target)
                self.ok(r)
                self.assertEqual({x.rsplit(' ', 1)[0] for x in log}, steps)


if __name__ == '__main__':
    unittest.main(verbosity=2)
