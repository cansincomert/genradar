"""Scores, paired tests and intervals. Differences and intervals are in percentage points."""
from math import comb, sqrt

import numpy as np


def hit(r, k=1):
    """True if a rank is within the first k positions."""
    return r is not None and r <= k


def recall(ranks, k=1):
    """Number of cases with the reported gene in the first k positions."""
    return sum(hit(r, k) for r in ranks)


def mrr(ranks):
    """Mean reciprocal rank. An unranked gene counts as zero."""
    return sum(1 / r for r in ranks if r) / len(ranks)


def paired_counts(a, b, k=1):
    """Compare two methods on the same cases at Recall@k.

    a and b are rank lists in the same case order. Returns (losses, gains,
    both, neither): cases only a got right, only b got right, both, neither.
    """
    pairs = [(hit(x, k), hit(y, k)) for x, y in zip(a, b)]
    losses = sum(x and not y for x, y in pairs)
    gains = sum(y and not x for x, y in pairs)
    both = sum(x and y for x, y in pairs)
    return losses, gains, both, len(pairs) - losses - gains - both


def mcnemar_exact(losses, gains):
    """Two-sided exact McNemar p-value from the two discordant counts."""
    n = losses + gains
    tail = sum(comb(n, i) for i in range(min(losses, gains) + 1))
    return min(1.0, 2 * tail / 2 ** n)


def paired_interval(n, losses, gains, level=0.95):
    """Bootstrap interval of a paired recall difference, cases resampled.

    Each resampled case adds -1, 0 or +1, so the bootstrap distribution of the
    sum is known exactly and no simulation is needed.
    """
    p_loss, p_gain = losses / n, gains / n
    dist = [1.0]                                  # dist[i] = P(sum == i - cases drawn so far)
    for _ in range(n):
        new = [0.0] * (len(dist) + 2)
        for i, p in enumerate(dist):
            new[i] += p_loss * p
            new[i + 1] += (1 - p_loss - p_gain) * p
            new[i + 2] += p_gain * p
        dist = new

    def quantile(q):
        """Smallest difference whose cumulative probability reaches q."""
        total = 0.0
        for i, p in enumerate(dist):
            total += p
            if total >= q:
                return (i - n) * 100 / n

    return quantile((1 - level) / 2), quantile((1 + level) / 2)


def gene_interval(genes, a, b, k=1, seed=1, samples=100_000):
    """95% bootstrap interval of a paired recall difference, genes resampled.

    Cases with the same reported gene are drawn together, which allows for
    their dependence. Returns (difference, lower, upper).
    """
    names = sorted(set(genes))
    index = {g: i for i, g in enumerate(names)}
    diff, size = np.zeros(len(names)), np.zeros(len(names))
    for g, x, y in zip(genes, a, b):
        diff[index[g]] += hit(y, k) - hit(x, k)
        size[index[g]] += 1
    rng = np.random.default_rng(seed)
    draws = []
    for _ in range(10):                           # ten blocks keep memory small
        pick = rng.integers(0, len(names), size=(samples // 10, len(names)))
        draws.append(diff[pick].sum(axis=1) / size[pick].sum(axis=1) * 100)
    low, high = np.percentile(np.concatenate(draws), [2.5, 97.5])
    return diff.sum() / size.sum() * 100, float(low), float(high)


def wilson(k, n, z=1.959963984540054):
    """95% Wilson interval of the proportion k / n, in percent."""
    p = k / n
    centre = p + z * z / (2 * n)
    half = z * sqrt((p * (1 - p) + z * z / (4 * n)) / n)
    return tuple(100 * x / (1 + z * z / n) for x in (centre - half, centre + half))
