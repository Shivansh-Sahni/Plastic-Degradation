"""How much of a measured panel can one perfectly consistent order retain?"""

import itertools

import numpy as np
import pandas as pd

from ..pet.inputs import require, save
from .orders import observations


def largest(v):
    """Enumerate fully supported orders, excluding both conflicting and silent pairs.

    Visit each set by increasing source index. Its ordering, if feasible, is unique.
    This allows a strict upper-bound prune without dropping other maximum sets.
    """
    n = len(v)
    require(n > 0 and v.shape == (n, n) and (v >= 0).all() and not v.diagonal().any(), "Bad votes")
    beats = (v > 0) & (v.T == 0)
    compatible = beats | beats.T
    neighbors = [sum(1 << int(j) for j in np.flatnonzero(row)) for row in compatible]
    best = []
    count = 0

    def visit(order, available):
        nonlocal count, best
        if len(order) > len(best):
            best, count = order, 1
        elif len(order) == len(best):
            count += 1
        while available and len(order) + available.bit_count() >= len(best):
            bit = available & -available
            available ^= bit
            i = bit.bit_length() - 1
            # Compatible edges alone need not be transitive with censored data.
            k = sum(bool(beats[j, i]) for j in order)
            if all(beats[j, i] for j in order[:k]):
                visit(order[:k] + [i] + order[k:], available & neighbors[i])

    visit([], (1 << n) - 1)
    require(all(beats[i, j] for i, j in itertools.combinations(best, 2)), "Wrong subset order")
    return best, count


def levels(values):
    """Second certificate for point data, using coordinatewise dominance."""
    depth = np.zeros(len(values), dtype=int)
    for i in sorted(range(len(values)), key=lambda j: tuple(values[j])):
        below = np.all(values[i] >= values, axis=1) & np.any(values[i] > values, axis=1)
        depth[i] = 1 + depth[below].max(initial=0)
    return depth


def run(meta, activity, panel, out):
    rows = []
    for name, view, ids, grid, lo, hi in observations(meta, activity, panel):
        v = (lo[:, None, :] > hi[None, :, :]).sum(2)
        order, count = largest(v)
        pairs = np.triu_indices(len(ids), k=1)
        conflict = ((v > 0) & (v.T > 0))[pairs]
        silent = ((v + v.T) == 0)[pairs]
        sizes = []
        if np.array_equal(lo, hi):
            depth = levels(lo)
            same = (depth[:, None] == depth)[pairs]
            require(np.all(~same | conflict | silent), "Bad partition into incompatible layers")
            require(depth.max() == len(order), "Independent subset limit disagrees")
            sizes = np.bincount(depth)[1:].tolist()
        rows.append(
            {
                "panel": name,
                "view": view,
                "proteins": len(ids),
                "settings": len(grid),
                "pairs": len(conflict),
                "conflicting_pairs": conflict.sum(),
                "silent_pairs": silent.sum(),
                "one_direction_pairs": (~conflict & ~silent).sum(),
                "max_proteins": len(order),
                "maximum_sets": count,
                "order_high_to_low": "|".join(ids[i] for i in order),
                "widths_low_to_high": "|".join(map(str, sizes)),
            }
        )
    save(pd.DataFrame(rows), out, "consistent_subsets")
