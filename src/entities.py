from __future__ import annotations

from dataclasses import dataclass
from typing import Optional

import numpy as np


@dataclass(frozen=True)
class Conic:
    """Conic defined by ax^2 + bxy + cy^2 + dx + ey + f = 0"""

    a: float
    b: float
    c: float
    d: float
    e: float
    f: float

    @property
    def coefs(self) -> tuple[float, float, float, float, float, float]:
        return (self.a, self.b, self.c, self.d, self.e, self.f)

    def __iter__(self):
        return iter(self.coefs)

    def __len__(self) -> int:
        return 6


@dataclass(frozen=True)
class Ellipse:
    """Ellipse defined by center, full axis lengths (diameters), and angle in degrees"""

    xc: float
    yc: float
    major_axis: float
    minor_axis: float
    angle: float = 0.0

    def to_conic(self) -> Conic:
        theta = np.deg2rad(self.angle)
        mja, mna = self.major_axis / 2.0, self.minor_axis / 2.0
        ct, st = np.cos(theta), np.sin(theta)

        a = ct**2 / mja**2 + st**2 / mna**2
        b = 2.0 * ct * st * (1.0 / mja**2 - 1.0 / mna**2)
        c = st**2 / mja**2 + ct**2 / mna**2
        d = -2.0 * a * self.xc - b * self.yc
        e = -b * self.xc - 2.0 * c * self.yc
        f = a * self.xc**2 + b * self.xc * self.yc + c * self.yc**2 - 1.0

        return Conic(float(a), float(b), float(c), float(d), float(e), float(f))


@dataclass(frozen=True)
class Bitangent:
    """A finite-slope bitangent y = ux + v"""

    u: float
    v: float
    residual: float
    type: Optional[str] = None
    tangency_point_1: Optional[tuple[float, float]] = None
    tangency_point_2: Optional[tuple[float, float]] = None

    @property
    def line(self) -> tuple[float, float, float]:
        """(a, b, c) for ax + by + c = 0"""
        return (-self.u, 1.0, -self.v)


@dataclass(frozen=True)
class VerticalBitangent:
    """A vertical bitangent x = const"""

    x: float
    type: str = "vertical"

    @property
    def line(self) -> tuple[float, float, float]:
        return (1.0, 0.0, -self.x)
