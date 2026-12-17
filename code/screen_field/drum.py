"""The declared screen field on refined icosahedral screens.

Runs the step of the screen paper (Theorem "The field step") on the complete
screens of levels 0 to 6, checks its exact identities, prints the lowest
modal frequencies next to their fine-screen limit, and draws the figure
``paper/figures/screen_field_drum.pdf``.

    python code/screen_field/drum.py            # print the checks and the table
    python code/screen_field/drum.py --figure   # also draw the figure

Values sit on the faces of the screen, the rings of five or six cells around
one corner. A face is therefore a vertex of the triangulation whose triangles
are the cells, and a seam is an edge of it. The edge of the icosahedron has
length one and the wave speed is one.
"""

from __future__ import annotations

import argparse
from itertools import combinations
from pathlib import Path

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import eigsh

GAIN = 1 / 3
SPEED = np.sqrt(1.5)
FIGURE = Path(__file__).resolve().parents[2] / "paper/figures/screen_field_drum.pdf"


def icosahedron() -> tuple[np.ndarray, np.ndarray]:
    g = (1 + np.sqrt(5)) / 2
    corners = [(0, a, b * g) for a in (-1, 1) for b in (-1, 1)]
    corners = [tuple(np.roll(c, k)) for k in range(3) for c in corners]
    points = np.array(corners, dtype=float) / 2  # edge length one
    close = np.linalg.norm(points[:, None] - points[None], axis=2)
    cells = [
        t for t in combinations(range(12), 3)
        if all(abs(close[i, j] - 1) < 1e-9 for i, j in combinations(t, 2))
    ]
    cells = [
        t if np.linalg.det(points[list(t)]) > 0 else (t[0], t[2], t[1]) for t in cells
    ]
    return points, np.array(cells)


def refine(points: np.ndarray, cells: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Split every flat cell into four equal flat cells."""
    sides = np.sort(np.vstack([cells[:, [0, 1]], cells[:, [1, 2]], cells[:, [2, 0]]]), axis=1)
    edges, where = np.unique(sides, axis=0, return_inverse=True)
    middle = len(points) + where.reshape(3, -1)
    ab, bc, ca = middle
    a, b, c = cells.T
    finer = np.vstack([
        np.column_stack(t) for t in ((a, ab, ca), (b, bc, ab), (c, ca, bc), (ab, bc, ca))
    ])
    return np.vstack([points, points[edges].mean(axis=1)]), finer


class Screen:
    def __init__(self, level: int):
        self.points, self.cells = icosahedron()
        for _ in range(level):
            self.points, self.cells = refine(self.points, self.cells)
        self.level, self.edge = level, 2.0**-level
        c = self.cells
        sides = np.sort(np.vstack([c[:, [0, 1]], c[:, [1, 2]], c[:, [2, 0]]]), axis=1)
        self.seams = np.unique(sides, axis=0)
        n, m = len(self.points), len(self.seams)
        rows = np.repeat(np.arange(m), 2)
        signs = np.tile([1, -1], m)
        self.C = sp.csr_matrix((signs, (rows, self.seams.ravel())), shape=(m, n))
        self.corners = np.bincount(c.ravel(), minlength=n)
        self.T = sp.csr_matrix(
            (np.ones(c.size, int), (np.repeat(np.arange(len(c)), 3), c.ravel())),
            shape=(len(c), n),
        )
        self.A = self.corners / 6

    def corner_identity(self) -> bool:
        """18 A - 2 C^T C = T^T T, in whole numbers."""
        left = sp.diags(3 * self.corners, format="csr", dtype=int) - 2 * (self.C.T @ self.C)
        return abs(left - self.T.T @ self.T).sum() == 0

    def step(self, b: np.ndarray, e: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        b = b - GAIN * (self.C.T @ e) / self.A
        return b, e + GAIN * (self.C @ b)

    def form(self, b: np.ndarray, e: np.ndarray) -> float:
        return float(e @ e + b @ (self.A * b) - GAIN * (b @ (self.C.T @ e)))

    def frequencies(self, count: int) -> np.ndarray:
        """Step angle of the lowest modes divided by the time of one step."""
        root = sp.diags(self.A**-0.5)
        shape = root @ (self.C.T @ self.C) @ root
        if shape.shape[0] < 200:
            w = np.linalg.eigvalsh(shape.toarray())[:count]
        else:
            w = np.sort(eigsh(shape.tocsc(), k=count, sigma=-1e-4, return_eigenvectors=False))
        angle = 2 * np.arcsin(GAIN * np.sqrt(np.clip(w, 0, None)) / 2)
        return angle / (GAIN * SPEED * self.edge)


def table(count: int = 12) -> np.ndarray:
    return np.array([Screen(level).frequencies(count) for level in range(7)])


def checks() -> None:
    rng = np.random.default_rng(1)
    for level in range(5):
        screen = Screen(level)
        assert screen.corner_identity()
        b, e = rng.normal(size=len(screen.A)), rng.normal(size=len(screen.seams))
        start, flux = screen.form(b, e), screen.A @ b
        for _ in range(300):
            b, e = screen.step(b, e)
        assert abs(screen.form(b, e) - start) < 1e-9 * start
        assert abs(screen.A @ b - flux) < 1e-9 * len(b)
    print("corner identity, conserved form and total flux: exact on levels 0 to 4")


def pulse(screen: Screen) -> np.ndarray:
    centre = screen.points[screen.cells[np.argmax(screen.points[screen.cells].mean(axis=1) @ VIEW[2])]].mean(axis=0)
    return np.clip(1 - np.linalg.norm(screen.points - centre, axis=1) / 0.3, 0, None)


def view() -> np.ndarray:
    up = np.array([0.22, 0.31, 1.0])
    up /= np.linalg.norm(up)
    right = np.cross([0, 1, 0], up)
    right /= np.linalg.norm(right)
    return np.array([right, np.cross(up, right), up])


VIEW = view()


def figure(frequencies: np.ndarray) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm

    plt.rcParams.update({"font.size": 9, "font.family": "cmr10", "mathtext.fontset": "cm",
                         "axes.formatter.use_mathtext": True, "pdf.fonttype": 42})
    blue, orange, grey = "#1f5ea3", "#c46c12", "#6e6e6e"
    colours = LinearSegmentedColormap.from_list("field", [orange, "#f7f7f5", blue])
    fig = plt.figure(figsize=(6.5, 1.75))
    screen = Screen(6)
    flat = screen.points @ VIEW.T
    front = np.cross(flat[screen.cells[:, 1]] - flat[screen.cells[:, 0]],
                     flat[screen.cells[:, 2]] - flat[screen.cells[:, 0]])[:, 2] > 0
    base, faces = icosahedron()
    base = base @ VIEW.T
    b, e, at = pulse(screen), np.zeros(len(screen.seams)), 0
    tick = GAIN * SPEED * screen.edge
    for panel, moment in enumerate((0.0, 0.5, 1.0)):
        while at < round(moment / tick):
            b, e = screen.step(b, e)
            at += 1
        ax = fig.add_axes([0.003 + 0.234 * panel, 0.12, 0.232, 0.88])
        top = np.abs(b).max()
        ax.tripcolor(flat[:, 0], flat[:, 1], screen.cells[front], b, cmap=colours,
                     norm=TwoSlopeNorm(0, -top, top), shading="gouraud", rasterized=True)
        for t in faces:
            p = base[t]
            if np.cross(p[1] - p[0], p[2] - p[0])[2] > 0:
                ax.plot(*p[[0, 1, 2, 0], :2].T, color=grey, lw=0.5, solid_joinstyle="round")
        ax.set_aspect("equal")
        ax.axis("off")
        ax.set_title(f"({'abc'[panel]}) {at} steps", fontsize=9, y=-0.13, color="#333333")
    ax = fig.add_axes([0.745, 0.235, 0.185, 0.64])
    levels = np.arange(1, len(frequencies))
    shown = [1, 4, 9]
    for j in shown:
        ax.axhline(frequencies[-1, j], color=grey, lw=0.6, ls=(0, (4, 3)))
        ax.plot(levels, frequencies[1:, j], "-o", color=blue, lw=1.4, ms=4, mec="white", mew=0.7)
        ax.text(6.35, frequencies[-1, j], f"{frequencies[-1, j]:.2f}", va="center", color="#333333")
    ax.set_xticks(levels)
    ax.set_xlabel("level $L$ of the screen", labelpad=1, color="#333333")
    ax.set_title("(d) three frequencies", fontsize=9, color="#333333", pad=4)
    ax.set_ylim(0, None)
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["left", "bottom"]].set_color(grey)
    ax.tick_params(colors=grey, labelcolor="#333333", length=2)
    fig.savefig(FIGURE, dpi=300)
    print("wrote", FIGURE)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--figure", action="store_true")
    options = parser.parse_args()
    checks()
    values = table()
    print("frequencies of modes 1 to 11, one row per level")
    for level, row in enumerate(values):
        print(level, " ".join(f"{x:.4f}" for x in row[1:]))
    if options.figure:
        figure(values)
