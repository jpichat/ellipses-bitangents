from __future__ import annotations

from typing import TYPE_CHECKING, Literal

import numpy as np
from numpy.linalg import svd
from scipy.linalg import eig

from entities import Bitangent, Conic, VerticalBitangent
from utils import extract_conic, timer, real_roots, dedup, common_roots

if TYPE_CHECKING:
    from matplotlib.axes import Axes

Method = Literal["gep", "pep"]


class ConicBitangentSolver:
    """Compute bitangents of two conics

    Usage:
        solver = ConicBitangentSolver(conic1, conic2).run()

        solver.bitangents  # finite slopes
        solver.vertical_bitangents  # x = const

        solver.plot(ax)
    """

    RES_TOL = 1e-7
    EIG_IMAG_TOL = 1e-8
    ROOT_MATCH_TOL = 1e-5

    def __init__(self, e1, e2):
        self.conic1: Conic = extract_conic(e1)
        self.conic2: Conic = extract_conic(e2)
        self._dual1 = self._dual_coefs(self.conic1)
        self._dual2 = self._dual_coefs(self.conic2)
        self._C0, self._C1, self._C2 = self._build_sylvester()
        self._bitangents: tuple[Bitangent, ...] | None = None
        self._vertical: tuple[VerticalBitangent, ...] | None = None

    @timer
    def run(self, method: Method = "gep") -> "ConicBitangentSolver":
        """Compute all bitangents. Returns self for chaining"""
        runners = {"gep": self._run_gep, "pep": self._run_pep}
        if method not in runners:
            raise ValueError(f"Unknown method: {method!r}")
        self._bitangents = tuple(runners[method]())
        self._vertical = tuple(self._compute_vertical())
        return self

    @property
    def bitangents(self) -> tuple[Bitangent, ...]:
        """Finite bitangents

        Raises if run() was not called
        """
        if self._bitangents is None:
            raise RuntimeError("Call run() first")
        return self._bitangents

    @property
    def vertical_bitangents(self) -> tuple[VerticalBitangent, ...]:
        """Vertical bitangents

        Raises if run() was not called
        """
        if self._vertical is None:
            raise RuntimeError("Call run() first")
        return self._vertical

    @property
    def lines(self) -> list[tuple[float, float, float]]:
        """All bitangent lines (finite + vertical) as (a, b, c) triples for ax + by + c = 0"""
        if self._bitangents is None:
            raise RuntimeError("Call run() first")
        return [b.line for b in self._bitangents] + [v.line for v in self._vertical]

    @property
    def count(self) -> int:
        """Total number of bitangents (finite + vertical)"""
        if self._bitangents is None:
            raise RuntimeError("Call run() first")
        return len(self._bitangents) + len(self._vertical)

    def plot(
        self,
        ax: "Axes",
        xlim: tuple[float, float] = (-6.0, 6.0),
        ylim: tuple[float, float] = (-6.0, 6.0),
        n_grid: int = 200,
        line_color: str = "black",
        ellipse_color: str = "blue",
        line_width: float = 2.0,
        ellipse_width: float = 2.0,
    ) -> None:
        """Plot ellipses and bitangents"""
        if self._bitangents is None:
            raise RuntimeError("Call run() first")

        for a, b, c in self.lines:
            if abs(b) < 1e-12:
                ax.axvline(-c / a, color=line_color, lw=line_width)
            else:
                x = np.array(xlim)
                ax.plot(x, (-a * x - c) / b, color=line_color, lw=line_width)

        X, Y = np.meshgrid(
            np.linspace(xlim[0], xlim[1], n_grid),
            np.linspace(ylim[0], ylim[1], n_grid),
        )
        for conic in (self.conic1, self.conic2):
            Z = conic.a * X**2 + conic.b * X * Y + conic.c * Y**2 + conic.d * X + conic.e * Y + conic.f
            ax.contour(X, Y, Z, levels=[0], colors=ellipse_color, linewidths=ellipse_width)

        ax.set_aspect("equal", "box")
        ax.set_xlim(xlim)
        ax.set_ylim(ylim)

    @staticmethod
    def _dual_coefs(conic: Conic) -> tuple[float, ...]:
        a, b, c, d, e, f = conic.coefs
        return (
            e * e - 4 * c * f,  # alpha_1 (u^2)
            b * b - 4 * a * c,  # alpha_2 (v^2)
            4 * c * d - 2 * b * e,  # alpha_3 (uv)
            2 * d * e - 4 * b * f,  # alpha_4 (u)
            2 * b * d - 4 * a * e,  # alpha_5 (v)
            d * d - 4 * a * f,  # alpha_6
        )

    def _build_sylvester(self) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        a11, a12, a13, a14, a15, a16 = self._dual1
        a21, a22, a23, a24, a25, a26 = self._dual2
        C0 = np.array(
            [
                [a12, a15, a16, 0.0],
                [0.0, a12, a15, a16],
                [a22, a25, a26, 0.0],
                [0.0, a22, a25, a26],
            ]
        )
        C1 = np.array(
            [
                [0.0, a13, a14, 0.0],
                [0.0, 0.0, a13, a14],
                [0.0, a23, a24, 0.0],
                [0.0, 0.0, a23, a24],
            ]
        )
        C2 = np.array(
            [
                [0.0, 0.0, a11, 0.0],
                [0.0, 0.0, 0.0, a11],
                [0.0, 0.0, a21, 0.0],
                [0.0, 0.0, 0.0, a21],
            ]
        )
        return C0, C1, C2

    @staticmethod
    def _eval_dual(dual: tuple[float, ...], u: float, v: float) -> float:
        a1, a2, a3, a4, a5, a6 = dual
        return a1 * u * u + a2 * v * v + a3 * u * v + a4 * u + a5 * v + a6

    def _residual(self, u: float, v: float) -> float:
        return max(
            abs(self._eval_dual(self._dual1, u, v)),
            abs(self._eval_dual(self._dual2, u, v)),
        )

    def _common_roots_in_v(self, u: float) -> list[float]:
        """Common v-roots at fixed slope u (parallel-bitangent fallback)"""

        def quad(dual: tuple[float, ...]) -> tuple[float, float, float]:
            a1, a2, a3, a4, a5, a6 = dual
            return (a2, a3 * u + a5, a1 * u * u + a4 * u + a6)

        return common_roots(
            real_roots(*quad(self._dual1)),
            real_roots(*quad(self._dual2)),
            self.ROOT_MATCH_TOL,
        )

    def _compute_vertical(self) -> list[VerticalBitangent]:
        """Vertical bitangents x = \\xi from dual coefficients (alpha_2 \\xi^2 - alpha_3 \\xi + alpha_1 = 0)"""

        def quad(dual: tuple[float, ...]) -> tuple[float, float, float]:
            a1, a2, a3, *_ = dual
            return (a2, -a3, a1)

        xs = common_roots(
            real_roots(*quad(self._dual1)),
            real_roots(*quad(self._dual2)),
            self.ROOT_MATCH_TOL,
        )
        return [VerticalBitangent(x=float(xi)) for xi in xs]

    @staticmethod
    def _tangency_point(conic: Conic, u: float, v: float) -> tuple[float, float] | None:
        A = conic.a + conic.b * u + conic.c * u * u
        if abs(A) < 1e-14:
            return None
        B = conic.b * v + 2 * conic.c * u * v + conic.d + conic.e * u
        x = -B / (2.0 * A)
        return (x, u * x + v)

    @staticmethod
    def _gradient(conic: Conic, p: tuple[float, float]) -> np.ndarray:
        x, y = p
        return np.array(
            [
                2 * conic.a * x + conic.b * y + conic.d,
                conic.b * x + 2 * conic.c * y + conic.e,
            ]
        )

    def _classify(self, p1: tuple[float, float], p2: tuple[float, float], u: float) -> str:
        """Assign LL/LR/RL/RR type from gradient signs at tangency points"""
        n = np.array([-u, 1.0])
        s1 = 1 if np.dot(self._gradient(self.conic1, p1), n) > 0 else -1
        s2 = 1 if np.dot(self._gradient(self.conic2, p2), n) > 0 else -1
        return {(1, 1): "RR", (1, -1): "RL", (-1, 1): "LR", (-1, -1): "LL"}[(s1, s2)]

    def _make_bitangent(self, u: float, v: float, residual: float) -> Bitangent:
        p1 = self._tangency_point(self.conic1, u, v)
        p2 = self._tangency_point(self.conic2, u, v)
        btype = None
        if p1 is not None and p2 is not None:
            try:
                btype = self._classify(p1, p2, u)
            except Exception:
                pass
        return Bitangent(
            u=float(u),
            v=float(v),
            residual=float(residual),
            type=btype,
            tangency_point_1=p1,
            tangency_point_2=p2,
        )

    def _recover(self, u_candidates: list[float]) -> list[Bitangent]:
        """Recover (u, v) for each candidate slope via SVD + common-root fallback"""
        results: list[Bitangent] = []
        for u in u_candidates:
            cand: list[tuple[float, float]] = []

            # SVD null vector of C(u)
            C = self._C0 + u * self._C1 + u * u * self._C2
            try:
                _, _, vh = svd(C)
                w = vh[-1, :].conj()
                if abs(w[3]) > 1e-12:
                    v = float(np.real(w[2] / w[3]))
                    cand.append((u, v))
            except np.linalg.LinAlgError:
                pass

            # fallback for parallel bitangents
            cand.extend((u, v) for v in self._common_roots_in_v(u))

            # filter by residual + dedup per u
            seen: list[float] = []
            for uu, vv in cand:
                res = self._residual(uu, vv)
                if res >= self.RES_TOL * (1.0 + abs(uu) + abs(vv)):
                    continue
                if any(abs(vv - s) < self.ROOT_MATCH_TOL * max(1.0, abs(vv)) for s in seen):
                    continue
                seen.append(vv)
                results.append(self._make_bitangent(uu, vv, res))

        # global dedup on (u, v)
        out: list[Bitangent] = []
        for r in results:
            if not any(
                abs(r.u - d.u) < self.ROOT_MATCH_TOL * max(1.0, abs(r.u))
                and abs(r.v - d.v) < self.ROOT_MATCH_TOL * max(1.0, abs(r.v))
                for d in out
            ):
                out.append(r)
        return out

    def _filter_real(self, vals: np.ndarray) -> list[float]:
        real = [
            float(np.real(val))
            for val in vals
            if np.isfinite(val) and abs(np.imag(val)) <= self.EIG_IMAG_TOL * max(1.0, abs(np.real(val)))
        ]
        return dedup(real, self.ROOT_MATCH_TOL)

    def _run_gep(self) -> list[Bitangent]:
        n = 4
        A = np.block([[np.zeros((n, n)), np.eye(n)], [-self._C0, -self._C1]])
        B = np.block([[np.eye(n), np.zeros((n, n))], [np.zeros((n, n)), self._C2]])
        try:
            vals, _ = eig(A, B)
        except np.linalg.LinAlgError:
            return []
        return self._recover(self._filter_real(vals))

    def _run_pep(self) -> list[Bitangent]:
        us = np.linspace(-2.0, 2.0, 9)
        vals = np.array([np.linalg.det(self._C0 + u * self._C1 + u * u * self._C2) for u in us])
        coeffs = np.polyfit(us, vals, 4)
        while len(coeffs) > 1 and abs(coeffs[0]) < 1e-10 * max(1.0, np.max(np.abs(coeffs))):
            coeffs = coeffs[1:]
        if len(coeffs) <= 1:
            return []
        return self._recover(self._filter_real(np.roots(coeffs)))
