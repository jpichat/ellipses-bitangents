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


CONFIGS = [
    (e2c(3, 2, 6, 3, 25), e2c(-3, -2, 5, 2.4, -40)),
    (e2c(4, -1, 5, 2.4, 60), e2c(-3, 1, 6, 3, -30)),
    (e2c(0, 0, 5, 3, 30), e2c(1.5, 0.5, 7, 3.6, -25)),
    (e2c(0, 0, 8, 4, 45), e2c(2, 1, 6, 3, -30)),
    (e2c(-np.sqrt(2), -np.sqrt(2), 4, 2, 45), e2c(np.sqrt(2), np.sqrt(2), 4, 2, 45)),
    (e2c(0, 0, 10, 6, 20), e2c(0.2, 0.1, 4, 2.4, 75)),
    (e2c(0, -2.5, 8, 3, 15), e2c(0, 2.5, 8, 3, -15)),
    (e2c(-2, -2, 5, 2.4, 60), e2c(2, 2, 5, 2.4, -60)),
    (e2c(-3, 0, 3, 6, 15), e2c(3, 0, 3, 6, -15)),
    (e2c(-4, 1, 5, 2.4, 70), e2c(4, -1, 5, 2.4, -70)),
    (e2c(-4, 3, 3, 1.6, 35), e2c(4, -3, 3, 1.6, -35)),
    (e2c(-1.9, 0, 4, 2.4, 30), e2c(1.9, 0, 4, 2.4, 30)),
]


if __name__ == "__main__":

    n_cases = len(CONFIGS)
    n_cols = 3
    n_rows = (n_cases + n_cols - 1) // n_cols

    _, axes = plt.subplots(n_rows, n_cols, figsize=(4 * n_cols, 4 * n_rows))
    axes = np.atleast_2d(axes)

    for k, (c1, c2) in enumerate(CONFIGS):
        solver = ConicBitangentSolver(c1, c2).run(method="gep")

        if k < axes.size:
            ax = axes.flat[k]
            solver.plot(ax, xlim=(-7, 7), ylim=(-7, 7))

    for k in range(n_cases, axes.size):
        axes.flat[k].set_visible(False)

    plt.tight_layout()
    plt.show()
