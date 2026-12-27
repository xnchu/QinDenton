"""Independent calculation of the gap filling of Code.f, in double precision.

It is written from the definitions, not from the Fortran code:
  * an average at a grid centre c is the mean of all samples with weight
    max(0, 1 - |x - c|), where x and c count grid cells: 1 per calendar year for the
    annual, 18 for the "20 day" and 365 for the daily averages;
  * averages of a parameter are linear between centres;
  * gaps are filled from the samples at their edges and the averages (gap_fill).
"""
import numpy as np

GAMMA = (0.87, 0.67, 1.32, 1.29, 0.69, 0.53)
CORR = {60: (1.46, 0.73, 13.50, 2.18, 1.68), 5: (2.76, 2.17, 14.55, 8.37, 6.94),
        1: (10.59, 7.91, 64.87, 35.95, 29.41)}                      # By Bz V N P, in samples
CORR20 = (0.48, 0.32, 0.87, 0.72, 0.77)                             # in 20 day cells
# first column, width and fill value of By Bz V N P
COLUMNS = {60: ((72, 6, 999.9), (78, 6, 999.9), (129, 6, 9999.), (123, 6, 999.9), (153, 6, 99.99)),
           5: ((91, 8, 9999.99), (99, 8, 9999.99), (123, 8, 99999.9), (155, 7, 999.99), (171, 6, 99.99))}
COLUMNS[1] = COLUMNS[5]


def read_omni(path, cad, first=0, last=9999):
    """decimal year of the records and By Bz V N P, NaN in gaps"""
    t, v = [], []
    with open(path) as f:
        for line in f:
            y = int(line[:4])
            if y < first or y > last:
                continue
            h, m = (int(line[8:11]), 0) if cad == 60 else (int(line[8:11]), int(line[11:14]))
            t.append((y, int(line[4:8]) - 1, h, m))
            v.append([float(line[c:c + w]) for c, w, _ in COLUMNS[cad]])
    t, v = np.array(t), np.array(v)
    for k, (_, _, fill) in enumerate(COLUMNS[cad]):
        v[v[:, k] == fill, k] = np.nan
    return t, v


def cells(t, per_year, plus=0.):
    """time in cells since year 0, with calendar years of equal length"""
    ndays = np.where(t[:, 0] % 4 == 0, 366, 365)
    return (t[:, 0] + (t[:, 1] + (t[:, 2] + (t[:, 3] + plus) / 60) / 24) / ndays) * per_year


def averages(x, v, first, n, min_weight):
    """averages at the centres first+0.5, first+1.5, ... (in cells); NaN without data"""
    ok = ~np.isnan(v)
    x, v = x[ok], v[ok]
    total, weight = np.zeros(n), np.zeros(n)
    k = np.floor(x - first - 0.5).astype(int)
    for i in (k, k + 1):
        w = np.maximum(0, 1 - np.abs(x - (first + i + 0.5)))
        use = (i >= 0) & (i < n)
        np.add.at(total, i[use], (w * v)[use])
        np.add.at(weight, i[use], w[use])
    good = (weight > 0) & (weight >= min_weight)
    return np.where(good, total / np.where(good, weight, 1), np.nan)


def gap_fill(v, corr, background):
    """fill the gaps between samples; returns the values and their status (2 sample,
    1 interpolated, 0 background). Beyond the first and last sample the edge is the
    background, with status 0 where it is not close to the sample at the other side."""
    v = v.copy()
    open_start, open_end = np.isnan(v[0]), np.isnan(v[-1])
    if open_start:                                      # no data yet: start of the archive
        v[0] = background[0]
    if open_end:
        v[-1] = background[-1]
    out, status = v.copy(), np.full(len(v), 2)
    good = np.flatnonzero(~np.isnan(v))
    for a, b in zip(good[:-1], good[1:]):
        n = b - a - 1
        if n == 0:
            continue
        j = np.arange(a + 1, b)
        left, right = j - a, b - j                      # distance from the edges
        if n / corr <= 2:
            f = v[a] + (v[b] - v[a]) * left / (b - a)
            s = 1
        elif n / corr <= 4:
            mid = (left - right) / 2
            f = np.where(np.abs(mid) <= corr, (v[a] + v[b]) / 2 + mid * (v[b] - v[a]) / (2 * corr),
                         np.where(mid < 0, v[a], v[b]))
            s = 1
        else:                                           # flat, then down to 0 at 3 corr
            wa, wb = (np.clip(1.5 - d / (2 * corr), 0, 1) for d in (left, right))
            wa[left <= corr], wb[right <= corr] = 1, 1
            f = wa * v[a] + wb * v[b] + (1 - wa - wb) * background[j]
            s = np.where((wa == 0) & (wb == 0), 0, 1)
        out[j], status[j] = f, s
        if open_start and a == 0:
            status[0] = 0
            status[j[right >= 3 * corr]] = 0
        if open_end and b == len(v) - 1:
            status[b] = 0
            status[j[left >= 3 * corr]] = 0
    return out, status


def fill_hourly(t, v, year0, nyrs):
    """t, v: the whole hourly archive"""
    y1, y2 = t[0, 0], t[-1, 0]
    x1, x20, xc = cells(t, 1), cells(t, 18), cells(t, 18, 30)
    f20, n20 = (year0 - 1) * 18, (nyrs + 2) * 18
    use = (t[:, 0] >= year0) & (t[:, 0] < year0 + nyrs)
    centre = f20 + np.arange(n20) + 0.5
    res = []
    for k in range(5):
        # centres only in the years of the archive, constant outside
        a1 = averages(x1, v[:, k], y1, y2 - y1 + 1, 0)
        ok = ~np.isnan(a1)
        a1 = np.interp(centre / 18, (y1 + np.arange(len(a1)) + 0.5)[ok], a1[ok])
        near = np.abs(t[:, 0] - year0) <= nyrs + 2
        a20 = averages(x20[near], v[near, k], f20, n20, 120)
        for e in (0, -1):
            a20[e] = a1[e] if np.isnan(a20[e]) else a20[e]
        a20 = gap_fill(a20, CORR20[k], a1)[0]
        pad = (t[:, 0] >= year0 - 1) & (t[:, 0] <= year0 + nyrs)
        res.append([r[use[pad]] for r in gap_fill(v[pad, k], CORR[60][k], np.interp(xc[pad], centre, a20))])
    return t[use], np.array([r[0] for r in res]).T, np.array([r[1] for r in res]).T


def fill_high_res(t, v, year0, nyrs, cad):
    """t, v: the requested years with 30 days or more on each side"""
    x = cells(t, 365)
    first, n = year0 * 365 - 30, nyrs * 365 + 60
    use = (t[:, 0] >= year0) & (t[:, 0] < year0 + nyrs)
    centre = first + np.arange(n) + 0.5
    res = []
    for k in range(5):
        a = averages(x, v[:, k], first, n, 1440 / cad / 4)
        ok = ~np.isnan(a)
        a = np.interp(centre, centre[ok], a[ok])
        res.append([r[use] for r in gap_fill(v[:, k], CORR[cad][k], np.interp(x, centre, a))])
    return t[use], np.array([r[0] for r in res]).T, np.array([r[1] for r in res]).T
