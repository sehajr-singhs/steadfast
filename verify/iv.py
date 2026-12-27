"""Small vectorized interval arithmetic for verify/vloop2.py.

An interval is a pair (lo, hi) of numpy arrays (or floats). Every operation rounds outward by one ulp on each side
(np.nextafter), which covers the half-ulp error of the IEEE operations +, -, *, /, sqrt; sin and cos get 4 ulps.
numpy's sin/cos are not guaranteed correctly rounded, so the 4 ulps are an allowance, not a proof about libm.
Only what vloop2.py needs: add, sub, mul, div by a sign-definite interval, square, sqrt, sin, cos, hull, scaling.
"""
import numpy as np

_INF = np.inf


def _out(lo, hi, k=1):
    lo = np.asarray(lo, float); hi = np.asarray(hi, float)
    for _ in range(k):
        lo = np.nextafter(lo, -_INF); hi = np.nextafter(hi, _INF)
    return lo, hi


def iv(lo, hi=None):
    if hi is None:
        hi = lo
    return np.asarray(lo, float), np.asarray(hi, float)


def add(a, b):
    return _out(a[0] + b[0], a[1] + b[1])


def sub(a, b):
    return _out(a[0] - b[1], a[1] - b[0])


def neg(a):
    return -a[1], -a[0]


def scale(a, c):
    """c * a for a scalar c (float)."""
    if c >= 0:
        return _out(c * a[0], c * a[1])
    return _out(c * a[1], c * a[0])


def mul(a, b):
    p = (a[0] * b[0], a[0] * b[1], a[1] * b[0], a[1] * b[1])
    return _out(np.minimum.reduce(p), np.maximum.reduce(p))


def div(a, b):
    """a / b with b sign-definite (raises if any b interval contains 0)."""
    if np.any((b[0] <= 0) & (b[1] >= 0)):
        raise ValueError("division by an interval containing 0")
    q = (a[0] / b[0], a[0] / b[1], a[1] / b[0], a[1] / b[1])
    return _out(np.minimum.reduce(q), np.maximum.reduce(q))


def sqr(a):
    lo2, hi2 = a[0] * a[0], a[1] * a[1]
    hi = np.maximum(lo2, hi2)
    lo = np.where((a[0] <= 0) & (a[1] >= 0), 0.0, np.minimum(lo2, hi2))
    lo, hi = _out(lo, hi)
    return np.maximum(lo, 0.0), hi


def sqrt(a):
    """sqrt of an interval; a lower end below 0 is clipped to 0 (caller must know the true value is >= 0)."""
    return _out(np.sqrt(np.maximum(a[0], 0.0)), np.sqrt(np.maximum(a[1], 0.0)))


def _has(a, c):
    """True where some c + 2 pi k lies in [a0, a1]."""
    k = np.ceil((a[0] - c) / (2 * np.pi))
    return c + 2 * np.pi * k <= a[1]


def cos(a):
    ca, cb = np.cos(a[0]), np.cos(a[1])
    lo = np.minimum(ca, cb); hi = np.maximum(ca, cb)
    hi = np.where(_has(a, 0.0), 1.0, hi); lo = np.where(_has(a, np.pi), -1.0, lo)
    lo, hi = _out(lo, hi, 4)
    return np.maximum(lo, -1.0), np.minimum(hi, 1.0)


def sin(a):
    sa, sb = np.sin(a[0]), np.sin(a[1])
    lo = np.minimum(sa, sb); hi = np.maximum(sa, sb)
    hi = np.where(_has(a, np.pi / 2), 1.0, hi); lo = np.where(_has(a, -np.pi / 2), -1.0, lo)
    lo, hi = _out(lo, hi, 4)
    return np.maximum(lo, -1.0), np.minimum(hi, 1.0)


def hull(a, b):
    return np.minimum(a[0], b[0]), np.maximum(a[1], b[1])


def absmax(a):
    return np.maximum(np.abs(a[0]), np.abs(a[1]))
