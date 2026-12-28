from __future__ import annotations

import functools
import time
import numpy as np
from typing import Any, Callable

from entities import Conic, Ellipse

_EPS = np.finfo(float).eps


def extract_conic(obj: Any) -> Conic:
    """Return a Conic from any conic-like object (Conic, Ellipse, tuple, attributes)"""
    if isinstance(obj, Conic):
        return obj
    if isinstance(obj, Ellipse):
        return obj.to_conic()
    if hasattr(obj, "to_conic"):
        return extract_conic(obj.to_conic())

    # attribute-based
    for names in (("a", "b", "c", "d", "e", "f"), ("A", "B", "C", "D", "E", "F")):
        if all(hasattr(obj, n) for n in names):
            return Conic(*(float(getattr(obj, n)) for n in names))

    # tuple-like
    try:
        vals = tuple(float(x) for x in obj)
        if len(vals) == 6:
            return Conic(*vals)
    except TypeError:
        pass

    raise TypeError(f"Cannot extract Conic from {type(obj).__name__}")


def e2c(
    xc: float,
    yc: float,
    major_axis: float,
    minor_axis: float,
    angle_deg: float = 0.0,
) -> Conic:
    """build a Conic from ellipse parameters (full axis lengths, angle in degrees)"""
    return Ellipse(
        xc=xc,
        yc=yc,
        major_axis=major_axis,
        minor_axis=minor_axis,
        angle=angle_deg,
    ).to_conic()


def timer(func: Callable) -> Callable:
    @functools.wraps(func)
    def wrapper(*args, **kwargs):
        t0 = time.perf_counter()
        result = func(*args, **kwargs)
        elapsed = time.perf_counter() - t0
        print(f"{func.__qualname__} took {elapsed:.5f} sec")
        return result

    return wrapper


def real_roots(A: float, B: float, C: float) -> list[float]:
    """Real roots of A x^2 + B x + C = 0"""
    if abs(A) < _EPS:
        return [] if abs(B) < _EPS else [-C / B]
    disc = B * B - 4 * A * C
    if disc < 0:
        return []
    sq = np.sqrt(disc)
    r1, r2 = (-B + sq) / (2 * A), (-B - sq) / (2 * A)
    return [r1] if abs(r1 - r2) <= 1e-10 * max(1.0, abs(r1)) else [r1, r2]


def dedup(values: list[float], tol: float) -> list[float]:
    """Deduplicate floats within relative tolerance"""
    out: list[float] = []
    for v in values:
        if not any(abs(v - w) < tol * max(1.0, abs(v)) for w in out):
            out.append(v)
    return out


def common_roots(r1: list[float], r2: list[float], tol: float) -> list[float]:
    """Pairs of roots matching within tolerance, averaged"""
    out: list[float] = []
    for v in r1:
        for w in r2:
            if abs(v - w) < tol * max(1.0, abs(v), abs(w)):
                avg = 0.5 * (v + w)
                if not any(abs(avg - c) < tol * max(1.0, abs(avg)) for c in out):
                    out.append(avg)
                break
    return out
