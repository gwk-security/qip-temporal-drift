#!/usr/bin/env python3
"""E91-type protocol simulation for intra-block drift monitoring.

Python standard library only. Run from the repository root:

    python3 simulation/e91_protocol.py

Part A (protocol level): rounds of an E91-type protocol with random setting
choice, a drifting relative analyzer angle theta(t), a key-basis setting pair
and four CHSH setting pairs. Compares, on the same block, the aggregate
key-basis error test, the aggregate CHSH test, a predeclared split-half test
and the cumulative-sum (CUSUM) test on the ordered disclosed error record.

Part B (scaling): independent Bernoulli records with exactly centered
profiles, as in the theorem; power of the conditionally calibrated CUSUM test
as a function of the rescaled amplitude delta*sqrt(n).

Part C (key-rate benchmark): Jensen gap of r(e) = 1 - 2 h(e) along the
simulated trajectories (deterministic, no sampling).
"""
import csv, math, random, sys
from multiprocessing import Pool
from pathlib import Path

HERE = Path(__file__).resolve().parent
SEED = 20261111
ALPHA = 0.05

# ---------------------------------------------------------------- physics
V = 0.98                      # visibility
E0 = 0.05                     # key-basis error rate at the operating point
THETA0 = math.asin(math.sqrt((E0 - (1 - V) / 2) / V))   # static offset
H = 0.08                      # angular drift amplitude (rad)
CHSH_OFFSETS = (-math.pi / 8, math.pi / 8, math.pi / 8, 3 * math.pi / 8)
CHSH_SIGNS = (1, 1, 1, -1)
P_KEY = 0.5                   # probability of the key setting pair
P_DISCLOSE = 0.5              # fraction of key rounds disclosed
S0 = 2 * math.sqrt(2) * V * math.cos(2 * THETA0)
DELTA1 = V * H * math.sin(2 * THETA0)   # first-order error-rate amplitude


def u_profile(name, t):
    if name == 'null':
        return 0.0
    if name == 'sin':
        return math.sin(2 * math.pi * t)
    if name == 'step':
        return -1.0 if t < 0.5 else 1.0
    if name == 'lin':
        return 2 * t - 1
    if name == 'cos':
        return math.cos(2 * math.pi * t)
    raise ValueError(name)


def key_error(theta):
    return (1 - V * math.cos(2 * theta)) / 2


def h2(p):
    return 0.0 if p <= 0 or p >= 1 else -(p * math.log2(p) + (1 - p) * math.log2(1 - p))


def rate(e):
    return 1 - 2 * h2(e)


# ------------------------------------------------------------- statistics
def cusum_split(pos, n):
    """n*max_k|S_k| and n*|first-half excess| from sorted 1-indexed positions."""
    k = len(pos)
    mx = 0
    half = n // 2
    first = 0
    for j, p in enumerate(pos, 1):
        a = n * j - p * k
        if a > mx:
            mx = a
        b = (p - 1) * k - n * (j - 1)
        if b > mx:
            mx = b
        if p <= half:
            first = j
    return mx, abs(n * first - half * k)


def null_sample(n, k, b, rng):
    cs, sp = [], []
    for _ in range(b):
        pos = sorted(rng.sample(range(1, n + 1), k))
        c, s = cusum_split(pos, n)
        cs.append(c)
        sp.append(s)
    return cs, sp


def perm_pvalue(obs, sample):
    return (1 + sum(1 for x in sample if x >= obs)) / (len(sample) + 1)


def binom_two_sided(k, n, p):
    """Exact two-sided tail: outcomes at least as far from n*p as k."""
    d = abs(k - n * p) - 1e-9
    lp, lq = math.log(p), math.log(1 - p)
    lg = math.lgamma
    tot = 0.0
    for j in range(n + 1):
        if abs(j - n * p) >= d:
            tot += math.exp(lg(n + 1) - lg(j + 1) - lg(n - j + 1) + j * lp + (n - j) * lq)
    return tot


def wilson(c, m, z=1.959964):
    p = c / m
    den = 1 + z * z / m
    mid = (p + z * z / (2 * m)) / den
    half = z * math.sqrt(p * (1 - p) / m + z * z / (4 * m * m)) / den
    return mid - half, mid + half


# ------------------------------------------------------------ part A
def protocol_task(args):
    nrounds, profile, reps, bperm, seed = args
    rng = random.Random(seed)
    rej = dict(qber=0, chsh=0, split=0, cusum=0)
    sum_e = sum_s = sum_n = 0.0
    for _ in range(reps):
        pos = []
        n = 0
        cn = [0, 0, 0, 0]
        cp = [0, 0, 0, 0]
        for j in range(nrounds):
            theta = THETA0 + H * u_profile(profile, (j + 0.5) / nrounds)
            r = rng.random()
            if r < P_KEY:
                err = rng.random() < key_error(theta)
                if rng.random() < P_DISCLOSE:
                    n += 1
                    if err:
                        pos.append(n)
            else:
                i = min(3, int((r - P_KEY) / ((1 - P_KEY) / 4)))
                corr = V * math.cos(2 * (CHSH_OFFSETS[i] + theta))
                cn[i] += 1
                cp[i] += rng.random() < (1 + corr) / 2
        k = len(pos)
        sum_n += n
        sum_e += k / n
        # aggregate key-basis error test, reference value known
        rej['qber'] += binom_two_sided(k, n, E0) <= ALPHA
        # aggregate CHSH test, reference value known
        s_hat = 0.0
        var = 0.0
        for i in range(4):
            e_i = 2 * cp[i] / cn[i] - 1
            s_hat += CHSH_SIGNS[i] * e_i
            var += (1 - e_i * e_i) / cn[i]
        sum_s += s_hat
        rej['chsh'] += abs(s_hat - S0) / math.sqrt(var) > 1.959964
        # ordered-record tests, conditional permutation calibration
        if 0 < k < n:
            oc, osp = cusum_split(pos, n)
            cs, sp = null_sample(n, k, bperm, rng)
            rej['cusum'] += perm_pvalue(oc, cs) <= ALPHA
            rej['split'] += perm_pvalue(osp, sp) <= ALPHA
    return dict(rounds=nrounds, profile=profile, reps=reps, permutations=bperm,
                seed=seed, mean_n=sum_n / reps, mean_qber=sum_e / reps,
                mean_chsh=sum_s / reps, **{f'rej_{m}': c for m, c in rej.items()})


# ------------------------------------------------------------ part B
def scaling_task(args):
    n, profile, xs, reps, bperm, seed = args
    rng = random.Random(seed)
    g = [u_profile(profile, i / n) for i in range(1, n + 1)]
    mean = sum(g) / n
    g = [x - mean for x in g]
    cache = {}
    out = []
    for x in xs:
        delta = x / math.sqrt(n)
        ps = [E0 + delta * gi for gi in g]
        if min(ps) < 0 or max(ps) > 1:
            continue
        rej = 0
        for _ in range(reps):
            pos = [i for i, p in enumerate(ps, 1) if rng.random() < p]
            k = len(pos)
            if k == 0 or k == n:
                continue
            if k not in cache:
                cache[k] = null_sample(n, k, bperm, rng)[0]
            rej += perm_pvalue(cusum_split(pos, n)[0], cache[k]) <= ALPHA
        out.append(dict(n=n, profile=profile, x=x, delta=delta, rejections=rej,
                        reps=reps, permutations=bperm, seed=seed))
    return out


def interp_threshold(points, target=0.8):
    """Smallest x with linearly interpolated power >= target; None if not reached."""
    for (x0, p0), (x1, p1) in zip(points, points[1:]):
        if p0 < target <= p1:
            return x0 + (target - p0) * (x1 - x0) / (p1 - p0)
    return None


# ------------------------------------------------------------ part C
def keyrate_rows(grid=200000):
    rows = []
    for profile in ('sin', 'step'):
        es = [key_error(THETA0 + H * u_profile(profile, (j + 0.5) / grid)) for j in range(grid)]
        ebar = sum(es) / grid
        rbar = sum(rate(e) for e in es) / grid
        var = sum((e - ebar) ** 2 for e in es) / grid
        rows.append(dict(profile=profile, mean_error=ebar, rate_aggregate=rate(ebar),
                         rate_time_resolved=rbar, gap=rbar - rate(ebar),
                         gap_second_order=var / (ebar * (1 - ebar) * math.log(2))))
    return rows


def write_csv(name, rows):
    with (HERE / name).open('w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def main():
    quick = '--quick' in sys.argv
    reps_a = 200 if quick else 2000
    reps_b = 200 if quick else 2000
    b_a = 199
    b_b = 199 if quick else 999
    ns_b = (500, 1000) if quick else (500, 1000, 2000, 4000, 8000)
    xs = [0.0] + [round(0.2 * i, 1) for i in range(1, 11)]

    tasks_a, sid = [], 0
    for nrounds in (2000, 8000):
        for profile in ('null', 'sin', 'step'):
            sid += 1
            tasks_a.append((nrounds, profile, reps_a, b_a, SEED + sid))
    tasks_b = []
    for profile in ('sin', 'lin'):
        for n in ns_b:
            sid += 1
            tasks_b.append((n, profile, xs, reps_b, b_b, SEED + sid))
    # Robustness check, appended last so it does not shift the seed sequence
    # (and hence the reported numbers) of anything above: a profile from the
    # same sinusoidal family, phase-shifted so its sign change does not sit
    # at the predeclared mid-block partition, to show the cumulative-sum
    # test's advantage over the split test is not an artifact of that
    # coincidence.
    for nrounds in (2000, 8000):
        sid += 1
        tasks_a.append((nrounds, 'cos', reps_a, b_a, SEED + sid))

    with Pool() as pool:
        res_a = pool.map_async(protocol_task, tasks_a, chunksize=1)
        res_b = pool.map_async(scaling_task, tasks_b, chunksize=1)
        rows_a = res_a.get()
        rows_b = [r for part in res_b.get() for r in part]

    write_csv('protocol_results.csv', rows_a)
    write_csv('scaling_results.csv', rows_b)
    kr = keyrate_rows()
    write_csv('keyrate_results.csv', kr)

    # ---- LaTeX table for part A
    label = dict(null='stationary', sin='sinusoidal', step='step', cos='shifted sinusoidal')
    lines = []
    for r in rows_a:
        cells = []
        for m in ('qber', 'chsh', 'split', 'cusum'):
            c = r[f'rej_{m}']
            lo, hi = wilson(c, r['reps'])
            cells.append(f"{c / r['reps']:.3f} [{lo:.3f}, {hi:.3f}]")
        lines.append(f"{r['rounds']} & {r['mean_n']:.0f} & {label[r['profile']]} & "
                     f"{r['mean_qber']:.4f} & {r['mean_chsh']:.3f} & " + ' & '.join(cells) + r' \\')
    (HERE / 'protocol_table.tex').write_text('\n'.join(lines) + '\n')

    # ---- thresholds and pgfplots data for part B
    thr_rows = []
    for profile in ('sin', 'lin'):
        dat = []
        for n in ns_b:
            pts = [(r['x'], r['rejections'] / r['reps']) for r in rows_b
                   if r['n'] == n and r['profile'] == profile]
            xt = interp_threshold(pts)
            thr_rows.append(dict(profile=profile, n=n, x_threshold='' if xt is None else f'{xt:.4f}',
                                 delta_min='' if xt is None else f'{xt / math.sqrt(n):.5f}'))
            if xt is not None:
                dat.append((n, xt / math.sqrt(n)))
        (HERE / f'deltamin_{profile}.dat').write_text(
            'n delta\n' + ''.join(f'{n} {d:.6f}\n' for n, d in dat))
        if len(dat) >= 2:
            lx = [math.log(n) for n, _ in dat]
            ly = [math.log(d) for _, d in dat]
            mx, my = sum(lx) / len(lx), sum(ly) / len(ly)
            slope = sum((a - mx) * (b - my) for a, b in zip(lx, ly)) / sum((a - mx) ** 2 for a in lx)
            thr_rows.append(dict(profile=profile, n='loglog_slope', x_threshold='', delta_min=f'{slope:.4f}'))
    write_csv('scaling_thresholds.csv', thr_rows)

    print(f'THETA0={THETA0:.5f} rad  S0={S0:.4f}  DELTA1={DELTA1:.5f}')
    for r in rows_a:
        print(r)
    for r in thr_rows:
        print(r)
    for r in kr:
        print(r)


if __name__ == '__main__':
    main()
