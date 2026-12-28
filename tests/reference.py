"""Independent calculation of the output of Code.f, in double precision: the gap filling
of the solar wind, and Kp, akp3, Dst, G1-G3 and W1-W6 (second part of the file).

It is written from the definitions, not from the Fortran code. Gap filling:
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


# ------------------------------------------------------------------ Kp, akp3, Dst, G and W

# W of Tsyganenko and Sitnov (2005): S_k = (N/5)^LAMBDA (V/400)^BETA (Bs_k/5)^GAMMA and
# decay rates RATE in 1/hour. Bs_k is the average that belongs to GAMMA_k (Qin et al., 2007).
LAMBDA = (0.39, 0.46, 0.39, 0.42, 0.41, 1.29)
BETA = (0.80, 0.18, 2.32, 1.25, 1.60, 2.40)
RATE = (0.39, 0.70, 0.031, 0.58, 1.15, 0.88)
# the output is W times a factor that depends on the cadence (from the LANL code)
FACTOR = {60: (1.069748, 1.024995, 1.247411, 1.100432, 0.9768723, 1.134791),
          5: (1.049, 1.065, 1.051, 1.061, 1.050, 1.251),
          1: (1.045, 1.078, 1.017, 1.060, 1.081, 1.280)}
KP_FILL, DST_FILL = 99, 99999
# Tolerances. Half of the last digit where only the output is rounded; akp3 is also rounded
# at the hourly step, before the interpolation; W is compared with a value from the rounded
# W before it. SINGLE is for the single precision of runQD, relative to 1 + the value (4e-7 is
# the most that was found, in 62 years of hourly data).
SINGLE = 2e-6
KP_TOL = {60: (0, .005, 0), 5: (.005, .01, .5), 1: (.005, .01, .5)}


def minutes(t):
    """minutes since 1970 of times (year, day of year from 0, hour, minute)"""
    years = (t[:, 0] - 1970).astype('datetime64[Y]').astype('datetime64[m]').astype(int)
    return years + (t[:, 1] * 24 + t[:, 2]) * 60 + t[:, 3]


def read_kp_dst(path):
    """times, 10 Kp and Dst of the whole hourly archive"""
    with open(path) as f:
        x = np.array([(line[:4], line[4:8], line[8:11], 0, line[218:221], line[225:231]) for line in f]).astype(int)
    x[:, 1] -= 1
    return x[:, :4], x[:, 4], x[:, 5]


def kp_akp3_dst(hourly, t, year0, cad):
    """Kp, akp3 and Dst at the times t of a run that starts in year0. hourly: read_kp_dst.
    akp3 is the mean of the last 120 hourly Kp, of fewer in the first 5 days of the
    history, with weights exp(-age / 72 h). The history starts one year before the run.
    On the finer grids they are linear between hourly values at the middle of the hour. The
    weight of the later hour is (m - 30)/60 for 5 min but (m - 29.5)/60 for 1 min, with m
    from the start of the earlier hour: this is what Code.f does, not a definition."""
    th, kp, dst = (x[hourly[0][:, 0] >= year0 - 1] for x in hourly)
    m = minutes(th)
    assert (np.diff(m) == 60).all()
    kp, dst = np.where(kp == KP_FILL, np.nan, kp / 10), np.where(dst == DST_FILL, np.nan, dst)
    ok = ~np.isnan(kp)
    weight = np.exp(-np.arange(120) / 72)
    akp3 = np.full(len(kp), np.nan)
    akp3[ok] = np.convolve(kp[ok], weight)[:ok.sum()] / np.convolve(np.ones(ok.sum()), weight)[:ok.sum()]
    since = minutes(t) - m[0]
    if cad == 60:
        a, f = since // 60, 0
        b = a
    else:
        a, f = (since - 30) // 60, ((since - 30) % 60 + (0.5 if cad == 1 else 0)) / 60
        a, b = np.maximum(a, 0), np.minimum(a + 1, len(m) - 1)      # constant at both ends of the file
    # NaN, a fill value, in one of the two hours gives NaN, also where its weight is 0
    return [np.where(np.isnan(x[a] + x[b]), fill, x[a] * (1 - f) + x[b] * f)
            for x, fill in ((kp, KP_FILL), (akp3, KP_FILL), (dst, DST_FILL))]


def coupling(by, bz, v, n):
    """the functions whose averages are G1, G2 and G3"""
    b = np.hypot(by, bz)
    sin3 = ((1 - bz / np.where(b > 0, b, 1)) / 2)**1.5              # sin^3(theta/2), cos(theta) = Bz/B
    h, bs = (b / 40)**2 / (1 + b / 40), np.maximum(-bz, 0)
    return np.array([v * h * sin3, v * bs / 200, n * v * bs / 2000])


def g_parameters(by, bz, v, n, cad):
    """G1, G2, G3 for all records but the first hour: averages over the last hour, of the
    samples or, for hourly data, of 12 points on the line from the previous record"""
    if cad == 60:
        x = np.array([by, bz, v, n])
        return sum(coupling(*(x[:, :-1] + np.diff(x) * i / 12)) for i in range(1, 13)) / 12
    n_hour = 60 // cad
    return np.array([np.convolve(g, np.ones(n_hour) / n_hour, 'valid') for g in coupling(by, bz, v, n)])


def w_parameters(w, v, n, bz, cad):
    """W1-W6 (columns of w, as in the output) for all records but the first, each from W of
    the record before it: the integral of RATE S exp(-RATE age) as a sum over the time step,
    or over quarters of an hour with linear V, N and Bz for hourly data. bz: Bz1-Bz6"""
    steps = 4 if cad == 60 else 1
    hours = cad / 60
    rate = np.array(RATE)
    new = w[:-1] * np.exp(-rate * hours)
    for q in range(steps):
        vq, nq, bzq = (x[1:] - np.diff(x, axis=0) * q / steps for x in (v[:, None], n[:, None], bz))
        s = (nq / 5)**np.array(LAMBDA) * (vq / 400)**np.array(BETA) * (np.maximum(-bzq, 0) / 5)**np.array(GAMMA)
        age = hours * q / steps
        new += np.array(FACTOR[cad]) * rate * hours / steps * np.exp(-rate * age) * s
    return new


def derived(out, t, hourly, year0, cad):
    """{name: (output, expected, tolerance)} for Kp, akp3, Dst, G1-G3 and W1-W6 of a run that
    starts in year0. out: the columns of the output from By on, t: their times. G and W are
    calculated from the solar wind in the output, so they are not checked in the first
    hour (G) and the first record (W), which depend on the time before the run."""
    res = {}
    for k, x in enumerate(kp_akp3_dst(hourly, t, year0, cad)):
        res[('Kp', 'akp3', 'Dst')[k]] = out[:, 16 + k], x, KP_TOL[cad][k]
    by, bz, v, n = out[:, :4].T
    for k, g in enumerate(g_parameters(by, bz, v, n, cad)):
        res[f'G{k + 1}'] = out[-len(g):, 5 + k], g, .005
    w = out[:, 25:31]
    for k, x in enumerate(w_parameters(w, v, n, out[:, 19:25], cad).T):
        res[f'W{k + 1}'] = w[1:, k], x, .0005 * (1 + np.exp(-RATE[k] * cad / 60))
    return {name: (a, b, tol + SINGLE * (1 + abs(b))) for name, (a, b, tol) in res.items()}
