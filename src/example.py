import numpy as np
import matplotlib.pyplot as plt

from btan import ConicBitangentSolver
from utils import e2c

plt.rcParams.update(
    {
        "axes.spines.top": False,
        "axes.spines.bottom": False,
        "axes.spines.left": False,
        "axes.spines.right": False,
        "xtick.top": False,
        "xtick.bottom": False,
        "ytick.left": False,
        "ytick.right": False,
        "xtick.labelbottom": False,
        "xtick.labeltop": False,
        "ytick.labelleft": False,
        "ytick.labelright": False,
        "axes.grid": False,
    }
)


# (title, conic1, conic2, expected count)
CONFIGS = [
    ("Disjoint", e2c(3, 2, 6, 3, 25), e2c(-3, -2, 5, 2.4, -40), 4),
    ("Tangent", e2c(-np.sqrt(2), -np.sqrt(2), 4, 2, 45), e2c(np.sqrt(2), np.sqrt(2), 4, 2, 45), 3),
    ("Intersecting", e2c(0, 0, 5, 3, 30), e2c(1.5, 0.5, 7, 3.6, -25), 2),
    ("Nested", e2c(0, 0, 10, 6, 20), e2c(0.2, 0.1, 4, 2.4, 75), 0),
]


if __name__ == "__main__":

    _, axes = plt.subplots(2, 2, figsize=(8, 8))

    for ax, (title, c1, c2, expected) in zip(axes.flat, CONFIGS):
        solver = ConicBitangentSolver(c1, c2).run(method="gep")

        if solver.count == expected:
            sym = "OK"
        else:
            raise ValueError(f"Expected {expected}, got {solver.count}")
        
        print(f"[{sym}] config '{title}': expected {expected}, got {solver.count}")
        print(solver.lines, "\n")

        solver.plot(ax, xlim=(-6, 6), ylim=(-6, 6))
        ax.set_title(f"{title}  ({solver.count})", fontsize=11)

    plt.tight_layout()
    plt.show()
