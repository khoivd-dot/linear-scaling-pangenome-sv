"""scipy's logsumexp for one row of numbers, about 13 times faster, with the same result to the last bit.

Parascopy adds probabilities with it millions of times, a few numbers at a time, and scipy spends over 90% of each call on checks for
other kinds of input. fast() does the same operations in the same order and hands everything else to scipy.
install() has to run before Parascopy is imported. It first compares both on this machine and stops the program if any result differs.
"""
import numpy as np
import scipy.special

slow = scipy.special.logsumexp


def fast(a, axis=None, b=None, keepdims=False, return_sign=False):
    if type(a) is np.ndarray and a.ndim == 1 and a.dtype == np.float64 and a.size and axis in (None, 0) and b is None and not keepdims and not return_sign:
        top = a.max()
        if -np.inf < top < np.inf:
            first = a == top
            n = np.count_nonzero(first)
            rest = a.copy()
            rest[first] = -np.inf
            s = np.exp(rest - top).sum()
            return np.log1p(s / n if s else s) + np.log(np.float64(n)) + top
    return slow(a, axis=axis, b=b, keepdims=keepdims, return_sign=return_sign)


def differs(rows):
    """The first row for which the two do not give the same bits, or None."""
    return next((a for a in rows if np.float64(slow(a)).tobytes() != np.float64(fast(a)).tobytes()), None)


def rows(n, seed=1):
    """Rows like Parascopy's: 1 to 80 numbers of any size, some equal, some minus infinity."""
    rnd = np.random.default_rng(seed)
    for i in range(n):
        a = rnd.normal(0, 10 ** rnd.uniform(-3, 2.5), int(rnd.integers(1, 41 if i % 3 else 6)))
        if i % 4 == 0:
            a = np.round(a)
        if i % 5 == 0:
            a = np.repeat(a, 2)
        if i % 7 == 0:
            a[rnd.integers(0, a.size)] = -np.inf
        yield a


def install():
    if differs(rows(3_000)) is not None:
        raise SystemExit("FATAL: the faster sum does not give scipy's results on this machine")
    scipy.special.logsumexp = fast
