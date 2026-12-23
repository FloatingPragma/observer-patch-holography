"""Frequencies of the packet wave on a settled screen.

The means of a settled screen obey m(t+1) - m(t-1) = (2/3) A m(t), where
A[j, i] is the sign home i reads on its side toward j. A is real and
antisymmetric, so iA has real eigenvalues that come in pairs +x, -x, and a
mode with eigenvalue x turns by the angle arcsin(x/3) a round.

    python -m model.candidate_laws.hinge.spectrum LEVEL --rule hinge --out runs

Small levels are solved in full. Larger ones give the modes nearest zero.

A floating-point calculation on the settled signs. It is no record of an
observer, and its output goes to the `analysis` folder beside the run.
"""

import argparse
import json
import time
from pathlib import Path

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spl

from . import law
from .analysis import hops
from .run import targets
from .screen import Screen


def operator(screen, signs):
    rows = screen.across.ravel()
    cols = np.repeat(np.arange(screen.n_homes), 3)
    return sp.csr_matrix((signs.ravel().astype(np.float64), (rows, cols)), shape=(screen.n_homes,) * 2)


def levels(values, tol):
    """Group sorted values into levels: (value, how many)."""
    out = []
    for v in values:
        if out and abs(v - out[-1][0]) < tol * max(1.0, abs(v)):
            out[-1][1] += 1
        else:
            out.append([float(v), 1])
    return out


def analyse(level, seed, rule, out, full_up_to=4, nearest=160):
    clock = time.time()
    screen = Screen(level)
    signs, _, deposits = law.settle(screen, law.opening(screen, seed), targets(screen, rule))
    A = operator(screen, signs)
    assert abs(A + A.T).max() == 0
    # The recurrence of the means, checked on the run itself.
    w0 = law.start(screen, deposits).astype(float)
    w1 = law.step(screen, signs, w0, exact=False)
    w2 = law.step(screen, signs, w1, exact=False)
    assert np.allclose(law.means(w2) - law.means(w0), (2 / 3) * (A @ law.means(w1)))
    H = (1j * A).tocsc()
    result = dict(law="hinge", rule=rule, level=level, seed=seed, homes=screen.n_homes)
    far = hops(screen, np.nonzero(np.isin(screen.homes, np.arange(12)).any(axis=1))[0])
    if level <= full_up_to:
        values, vectors = np.linalg.eigh(H.toarray())
        result["solved"] = "all"
    else:
        values, vectors = spl.eigsh(H, k=nearest, sigma=1e-7, which="LM")
        keep = np.argsort(values)
        values, vectors = values[keep], vectors[:, keep]
        result["solved"] = f"{nearest} nearest zero"
    weight = np.abs(vectors) ** 2
    share = (weight**2).sum(axis=0)  # 1 on one home, 1/homes when spread evenly
    centre = (weight * far[:, None]).sum(axis=0)
    positive = values > 1e-9
    pos = values[positive]
    result.update(
        seconds=round(time.time() - clock, 1),
        zero_modes=int(np.count_nonzero(np.abs(values) < 1e-9)),
        smallest_positive=float(pos.min()),
        largest=float(np.abs(values).max()),
        lowest_levels=levels(np.sort(pos)[:400], 1e-7)[:40],
        homes_times_share_lowest=[float(x) for x in (share[positive] * screen.n_homes)[np.argsort(pos)][:40]],
        most_local_modes=[
            dict(value=float(values[i]), homes_spanned=float(1 / share[i]), mean_hops_from_five_home_corner=float(centre[i]))
            for i in np.argsort(-share)[:12]
        ],
        mean_hops_from_five_home_corner_if_even=float(far.mean()),
    )
    if result["solved"] == "all":
        hist, edges = np.histogram(pos, bins=90, range=(0, 3))
        result["all_levels"] = len(levels(np.sort(pos), 1e-7))
        result["histogram_0_to_3_in_90_bins"] = hist.tolist()
        result["values_squared_integer"] = bool(np.allclose(pos**2, np.round(pos**2), atol=1e-7))
    folder = Path(out) / f"level-{level:02d}" / f"{rule}-{seed}" / "analysis"
    folder.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(folder / "spectrum.npz", values=values, share=share, centre=centre)
    (folder / "spectrum.json").write_text(json.dumps(result, indent=1))
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("level", type=int)
    p.add_argument("--seed", type=int, default=321)
    p.add_argument("--rule", default="hinge", choices=("hinge", "flat"))
    p.add_argument("--out", default="runs")
    p.add_argument("--full", type=int, default=4)
    a = p.parse_args()
    r = analyse(a.level, a.seed, a.rule, a.out, a.full)
    print(json.dumps({k: v for k, v in r.items() if k != "histogram_0_to_3_in_90_bins"}, indent=1))
