# ellipses-bitangents

Fast computation of the bitangents (common tangents) of two ellipses (or any two conics) via a generalized eigenvalue problem.

<p align="center">
   <img src="img/fig.svg" width="550" />
</p>




## Install

```bash
pip install -r requirements.txt
```

Run the examples:

```bash
python src/example.py    # 4 minimal configurations (0, 2, 3, 4 bitangents)
python src/example2.py   # more examples
```

---

## Quick start

### 1. Define two conics

```python
from src.utils import ellipse

c1 = ellipse(xc=3, yc=2, major_axis=6, minor_axis=3, angle=25)
c2 = ellipse(xc=-3, yc=-2, major_axis=5, minor_axis=2.4, angle=-40)
```

> [!NOTE]
> `major_axis` / `minor_axis` are full lengths (diameters), not semi-axes.

Or from coefficients of $ax^2 + bxy + cy^2 + dx + ey + f = 0$:

```python
from src.entities import Conic

c1 = Conic(a=0.5, b=0, c=2.5, d=-2.0, e=-7.0, f=5)
c2 = Conic(a=4.4, b=0, c=2.4, d=1.0, e=0.5, f=-20.0)
```

### 2. Solve

```python
from src.btan import ConicBitangentSolver

solver = ConicBitangentSolver(c1, c2).run()   # method="gep" (default) or "pep"
```

### 3. Use results

```python
solver.bitangents            # tuple[Bitangent, ...]
solver.vertical_bitangents   # tuple[VerticalBitangent, ...]
solver.lines                 # all bitangents as (a, b, c) triples for ax + by + c = 0
solver.count                 # finite + vertical
```

Each `Bitangent` has:
- `u`, `v` (line is `y = ux + v`)
- `residual`
- `type` (among "LL", "LR", "RL", "RR")
- `tangency_point_1`, `tangency_point_2`
- `.line`

Each `VerticalBitangent` has: 
- `x`
- `.line`


### 4. Plot

```python
import matplotlib.pyplot as plt

fig, ax = plt.subplots()
solver.plot(ax, xlim=(-6, 6), ylim=(-6, 6))
plt.show()
```

---

## How it works

A line $y = ux + v$ is tangent to a conic iff it lies on the dual conic $\Delta(u, v) = 0$. Two ellipses share a bitangent iff $\Delta_1(u, v) = \Delta_2(u, v) = 0$.

Viewing these as two quadratics in $v$ with polynomial coefficients in $u$, their Sylvester matrix is a $4\times4$ matrix polynomial $C(u) = C_0 + uC_1 + u^2C_2$, whose determinant is the resultant $R(u)$ (degree $\leq$ 4). Its roots are the bitangent slopes.

Rather than computing $R(u)$ symbolically and solving a quartic (as in Habert 2005), the code linearizes $C(u)$ into the $8\times8$ generalized eigenvalue problem $A y = u B y$ and solves it with LAPACK. Finite eigenvalues are the slopes; for each, the intercept $v$ is recovered from the null vector of $C(u)$ via SVD. A residual check and a common-root fallback handle numerical edge cases. Vertical bitangents (`x = const`) are computed separately.

The algebraic degree 4 is optimal (Emiris-Tsigaridas-Tzoumas); the type classification follows Habert (2005).

---

## Bitangent counts

| Configuration | Count |
|---|---|
| Disjoint, neither contains the other | 4 |
| Externally tangent at 1 point | 3 |
| Intersecting in 2 real points | 2 |
| Nested | 0 |

---

## References

- Habert, Luc. "Computing bitangents for ellipses." CCCG. 2005.
- Emiris, Ioannis Z., Elias P. Tsigaridas, and George M. Tzoumas. "The predicates for the Voronoi diagram of ellipses." Proceedings of the twenty-second annual symposium on Computational geometry. 2006.
- Pichat, Jonas, et al. "Part-to-whole registration of histology and mri using shape elements." 2017 IEEE International Conference on Computer Vision Workshops (ICCVW). IEEE, 2017.

---

## License

MIT