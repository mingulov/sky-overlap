"""Reproduce the timing examples in Dot-Indirect-Technosignatures.md.

Run with Python 3 and NumPy, e.g. python3 stellar_reply_demo.py
This is a toy experiment. No sky data are read. Times use hours.
GJ 1245 counts and exposure are from Lurie et al., https://arxiv.org/abs/1412.6109
Durations, lags, regular coverage and the injected links are invented for illustration.
"""
import numpy as np

N_TRIALS = 10_000
T, N_A, N_B = 5491.0, 683, 605
Q, TOL = 4.2, 2 / 60   # projected light time and timing window in hours


def expand(left, right):
    """Expand aligned half-open ranges to parallel parent and item indices."""
    lengths = right - left
    parent = np.repeat(np.arange(len(left)), lengths)
    item = np.arange(len(parent)) + (left - np.cumsum(lengths) + lengths)[parent]
    return parent, item


def chains(a_start, b_start, a_end, b_end):
    """Match A -> B -> A by the predicted reverse lag. All inputs are arrays."""
    # For every B start look for A events ending 2 to 9 hours earlier.
    i_a = np.argsort(a_end)
    left, right = np.searchsorted(a_end[i_a], [b_start - 9, b_start - 2])
    j, i = expand(left, right)
    i = i_a[i]
    ab = b_start[j] - a_end[i]
    expected = b_end[j] + Q**2 / ab
    i_next = np.argsort(a_start)
    low, high = np.searchsorted(a_start[i_next], [expected - TOL, expected + TOL])
    hit, last = expand(low, high)
    return ab[hit], a_start[i[hit]], a_end[i_next[last]]


def summary(matches):
    """Second criterion requires matching forward lags in two disjoint halves."""
    lag, start, end = matches
    early, late = lag[end < T/2], lag[start >= T/2]
    repeated = any(np.any(np.abs(late - x) <= TOL) for x in early)
    return len(lag), int(len(lag) > 0), int(repeated)


def point_trial(rng):
    a = np.sort(rng.uniform(0, T, N_A))
    b = np.sort(rng.uniform(0, T, N_B))
    return summary(chains(a, b, a, b))


def marked_trial(rng, mode):
    """Six planted cycles in the two positive controls. Event totals stay fixed.

    Half the cycles occur in each half by construction. The two classifiers
    have identical lag windows. Only the time marking the end of a turn differs.
    """
    a = rng.uniform(0, T, N_A)
    b = rng.uniform(0, T, N_B)
    da = rng.uniform(5/60, 35/60, N_A)
    db = rng.uniform(5/60, 35/60, N_B)
    if mode in ('start', 'end'):
        # Shared propagation geometry for one artificial realization.
        x = rng.uniform(2.5, 8)
        y = Q**2 / x
        anchor = np.repeat([0, T/2], 3) + rng.uniform(0, T/2 - 20, 6)
        a[:6] = anchor
        b[:6] = anchor + x + rng.uniform(-0.5/60, 0.5/60, 6)
        if mode == 'end':
            b[:6] += da[:6]
        a[6:12] = b[:6] + y + rng.uniform(-0.5/60, 0.5/60, 6)
        if mode == 'end':
            a[6:12] += db[:6]
    elif mode != 'null':
        raise ValueError(mode)
    starts = summary(chains(a, b, a, b))[-1]
    ends = summary(chains(a, b, a + da, b + db))[-1]
    return starts, ends


def check():
    a, b = np.array([1., 4.05, 9.87, 9.89, 49.]), np.array([4., 52.])
    lag, first, last = chains(a, b, a, b)
    assert np.allclose(lag, [3, 3]) and np.allclose(first, [1, 1])
    assert np.allclose(last, [9.87, 9.89])
    assert not len(chains(a[:2], b, a[:2], b)[0])
    # Unsorted data containing two genuine end-locked chains.
    a = np.array([3000., 1., 10.38, 3009.38])
    b = np.array([4.25, 3003.25])
    assert summary(chains(a, b, a + 0.25, b + 0.25)) == (2, 1, 1)
    assert summary(chains(a, b, a, b)) == (0, 0, 0)


if __name__ == '__main__':
    check()
    rng = np.random.default_rng(20261220)
    n, any_chain, repeated = np.array([point_trial(rng) for _ in range(N_TRIALS)]).T
    # Analytic expectation for the number of ordered A-B-A triples.
    mean = (N_A * (N_A - 1) * N_B / T**3 * 2 * TOL
            * (7*T - (9**2 - 2**2)/2 - Q**2 * np.log(9/2)))
    print('Point null, trials / mean / theoretical mean / any / repeated')
    print(N_TRIALS, n.mean(), round(mean, 5), any_chain.sum(), repeated.sum())
    print('Duration model, repeated matches out of', N_TRIALS)
    print('injection   start rule   end rule')
    for seed, mode in enumerate(('null', 'start', 'end'), 20261221):
        rng = np.random.default_rng(seed)
        results = np.array([marked_trial(rng, mode) for _ in range(N_TRIALS)])
        print(f'{mode:9s}', *[f'{s:10d}' for s in results.sum(axis=0)])
