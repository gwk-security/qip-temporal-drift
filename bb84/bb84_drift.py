#!/usr/bin/env python3
"""BB84 temporal-drift diagnostic. Python standard library only.
Run from the repository root: python3 bb84/bb84_drift.py
Default: 200 blocks per case for a shorter run. The paper run uses
--reps 500 --workers 4; --quick uses 30 blocks and two sizes.
Writes CSV and metadata beside this script. No security claim.

Independent uniform Alice/Bob bases, 50% Bernoulli disclosure of sifted
bits, all sent rounds on an equispaced midpoint time grid. R=4*n_target;
realized disclosed n varies (mean n_target). No loss or detector effects.
Misalignment: q(t)=q0+delta*g(t), theta(t)=2*asin(sqrt(q(t))), so
sin(theta(t)/2)**2=q(t) and the sent-grid mean is exactly q0.
Intercept-resend: independent uniform Eve basis and Born-rule resending;
with independent symmetric channel bit flips q_c, total error probability
is q_c+(1-2*q_c)*f(t)/4. This is f/4 when q_c=0.

CUSUM integer arithmetic, permutation ties, alpha, and task seed convention
are copied from simulation/e91_protocol.py (SEED + task index, starting 1).
Every block has 199 fresh independent permutations: no shared null cache.
"""
import argparse
import csv
import json
import math
import random
import time
from functools import lru_cache
from multiprocessing import Pool
from pathlib import Path

HERE = Path(__file__).resolve().parent
SEED = 20261111
ALPHA = 0.05
B = 199
Q0 = 0.05
DISCLOSE = 0.5
NS = (500, 1000, 2000, 4000, 8000)
CASES = [('noise_05', 'noise', .05, 0.),
         ('eve_05', 'eve', .05, 0.),
         *[(f'{p}_{d:.2f}', p, .05, d) for p in ('step', 'sin') for d in (.01, .02, .03)],
         ('burst_05', 'burst', .05, .03),
         ('noise_08', 'noise', .08, 0.),
         ('eve_08', 'eve', .08, 0.)]


def cusum_split(pos, n):
    """Verbatim E91 statistic: integer value n^(3/2)*T_n (split unused)."""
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
    cs = []
    for _ in range(b):
        pos = sorted(rng.sample(range(1, n + 1), k))
        cs.append(cusum_split(pos, n)[0])
    return cs


def perm_pvalue(obs, sample):
    return (1 + sum(1 for x in sample if x >= obs)) / (len(sample) + 1)


def wilson(c, m, z=1.959964):
    p = c / m
    den = 1 + z * z / m
    mid = (p + z * z / (2 * m)) / den
    half = z * math.sqrt(p * (1 - p) / m + z * z / (4 * m * m)) / den
    return mid - half, mid + half


@lru_cache(maxsize=512)
def aggregate_region(n):
    """Same exact distance-tail binomial test as E91, tabulated once per n.

    Group equal distances (1e-9 tolerance in E91) before accumulating tails.
    No normal approximation or probability-ordered alternative definition.
    """
    groups = {}
    lp, lq = math.log(Q0), math.log(1-Q0)
    base = math.lgamma(n+1)
    for j in range(n+1):
        mass = math.exp(base-math.lgamma(j+1)-math.lgamma(n-j+1)+j*lp+(n-j)*lq)
        groups.setdefault(round(abs(j-n*Q0), 8), []).append((j, mass))
    flags = bytearray(n+1)
    tail = 0.
    for distance in sorted(groups, reverse=True):
        items = groups[distance]
        tail += sum(p for _, p in items)
        for j, _ in items:
            flags[j] = tail <= ALPHA
    return flags


def probabilities(kind, mean, delta, rounds):
    if kind in ('step', 'sin'):
        g = [(-1. if j < rounds//2 else 1.) if kind == 'step'
             else math.sin(2*math.pi*(j+.5)/rounds) for j in range(rounds)]
        center = sum(g)/rounds
        qs = [mean+delta*(x-center) for x in g]
        # Explicit physical inverse: unlike theta0+h*g, exactly mean preserving.
        theta = [2*math.asin(math.sqrt(q)) for q in qs]
        qs = [math.sin(t/2)**2 for t in theta]
        return qs, [0.]*rounds
    if kind == 'noise':
        return [mean]*rounds, [0.]*rounds
    qc = .02
    if kind == 'eve':
        fs = [(mean-qc)/(.25*(1-2*qc))]*rounds
    else:
        # Eve in last half only: .02 -> .08; f_active=.25, average f=.125.
        fs = [0. if j < rounds//2 else .25 for j in range(rounds)]
    return [qc]*rounds, fs


def simulate_block(qs, fs, rng):
    """Generate classical BB84 bits with random bases and intercept-resend.

    Discarded outcomes are marginalized out; bases and disclosure are sampled
    for every sent round. Errors on disclosed rounds are generated explicitly.
    """
    pos = []
    n = sifted = 0
    for q, f in zip(qs, fs):
        a_basis = rng.getrandbits(1)
        b_basis = rng.getrandbits(1)
        if a_basis != b_basis:
            continue
        sifted += 1
        if rng.random() >= DISCLOSE:
            continue
        n += 1
        alice = rng.getrandbits(1)
        bob = alice
        if f and rng.random() < f:
            eve_basis = rng.getrandbits(1)
            eve_bit = alice if eve_basis == a_basis else rng.getrandbits(1)
            bob = eve_bit if eve_basis == b_basis else rng.getrandbits(1)
        bob ^= rng.random() < q
        if alice != bob:
            pos.append(n)
    return pos, n, sifted


def task(args):
    sid, target, case, reps = args
    name, kind, mean, delta = case
    seed = SEED+sid
    rng = random.Random(seed)
    rounds = 4*target
    qs, fs = probabilities(kind, mean, delta, rounds)
    physical_mean = sum(q+(.25*(1-2*q)*f) for q, f in zip(qs, fs))/rounds
    assert abs(physical_mean-mean) < 1e-10
    assert all(0 <= q <= 1 and 0 <= f <= 1 for q, f in zip(qs, fs))
    counts = dict(qber=0, cusum=0)
    sum_n = sum_k = sum_sifted = 0
    for _ in range(reps):
        pos, n, sifted = simulate_block(qs, fs, rng)
        k = len(pos)
        sum_n += n
        sum_k += k
        sum_sifted += sifted
        counts['qber'] += aggregate_region(n)[k]
        if 0 < k < n:
            sample = null_sample(n, k, B, rng)
            counts['cusum'] += perm_pvalue(cusum_split(pos, n)[0], sample) <= ALPHA
    row = dict(case=name, kind=kind, target_n=target, sent_rounds=rounds,
               mean_n=sum_n/reps, mean_sifted=sum_sifted/reps,
               expected_qber=physical_mean, observed_qber=sum_k/sum_n,
               delta=delta, nominal_qber=Q0, reps=reps, permutations=B, seed=seed)
    for method, c in counts.items():
        lo, hi = wilson(c, reps)
        row.update({f'{method}_rejections':c, f'{method}_rate':c/reps,
                    f'{method}_lo':lo, f'{method}_hi':hi})
    return row


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--reps', type=int, default=200)
    ap.add_argument('--workers', type=int, default=4)
    ap.add_argument('--quick', action='store_true')
    args = ap.parse_args()
    start = time.perf_counter()
    ns = (500, 1000) if args.quick else NS
    reps = 30 if args.quick else args.reps
    tasks = [(sid, n, c, reps) for sid, (n,c) in
             enumerate(((n,c) for n in ns for c in CASES), 1)]
    rows = []
    with Pool(args.workers) as pool:
        for row in pool.imap(task, tasks, chunksize=1):
            rows.append(row)
            print(f"n~{row['target_n']:4d} {row['case']:12s}: QBER={row['qber_rate']:.3f}, CUSUM={row['cusum_rate']:.3f}", flush=True)
    name = 'bb84_results_quick.csv' if args.quick else 'bb84_results.csv'
    with (HERE/name).open('w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    elapsed = time.perf_counter()-start
    metadata = dict(seed_base=SEED, alpha=ALPHA, permutations=B, reps=reps,
                    sample_fraction_of_sifted=DISCLOSE, target_ns=ns,
                    workers=args.workers, elapsed_seconds=elapsed,
                    seed_rule='SEED + task index starting at 1; n outer, case inner',
                    python_version=__import__('sys').version)
    (HERE/('bb84_run_quick.json' if args.quick else 'bb84_run.json')).write_text(json.dumps(metadata, indent=2)+'\n')
    print(f'Elapsed: {elapsed:.2f} s', flush=True)

if __name__ == '__main__':
    main()
