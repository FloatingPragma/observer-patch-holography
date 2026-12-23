"""The highest frequencies of a settled screen and where their modes sit.

    python -m model.candidate_laws.hinge.edge LEVEL --rule hinge --out runs

A regular honeycomb of cells has no mode above a fixed band top. A mode above
it has to hold on to something. This lists the top modes, how many homes each
spans and how far it sits from the twelve five-home corners.

A floating-point calculation on the settled signs. It is no record of an
observer, and its output goes to the `analysis` folder beside the run.
"""

import argparse
import json
import time
from pathlib import Path

import numpy as np
import scipy.sparse.linalg as spl

from . import law
from .analysis import hops
from .run import targets
from .screen import Screen
from .spectrum import levels, operator


def analyse(level, seed, rule, out, count=96):
    clock = time.time()
    screen = Screen(level)
    signs, _, _ = law.settle(screen, law.opening(screen, seed), targets(screen, rule))
    H = (1j * operator(screen, signs)).tocsc()
    count = min(count, screen.n_homes // 2 - 1)
    values, vectors = spl.eigsh(H, k=count, which="LA", tol=1e-10)
    keep = np.argsort(-values)
    values, vectors = values[keep], vectors[:, keep]
    weight = np.abs(vectors) ** 2
    five = np.nonzero(np.isin(screen.homes, np.arange(12)).any(axis=1))[0]
    far = hops(screen, five)
    spanned = 1 / (weight**2).sum(axis=0)
    centre = (weight * far[:, None]).sum(axis=0)
    within = np.array([weight[far <= r].sum(axis=0) for r in (0, 2, 4, 8, 16)])
    result = dict(
        law="hinge", rule=rule, level=level, seed=seed, homes=screen.n_homes,
        top_levels=levels(values, 1e-7)[:24],
        modes=[
            dict(value=float(values[i]), turn_degrees=float(np.degrees(np.arcsin(min(1.0, values[i] / 3)))),
                 homes_spanned=float(spanned[i]), mean_hops_from_five_home_corner=float(centre[i]),
                 share_within_hops={str(r): float(within[j, i]) for j, r in enumerate((0, 2, 4, 8, 16))})
            for i in range(min(count, 40))
        ],
        mean_hops_from_five_home_corner_if_even=float(far.mean()),
        homes_within_hops_of_a_five_home_corner={str(r): int((far <= r).sum()) for r in (0, 2, 4, 8, 16)},
        seconds=round(time.time() - clock, 1),
    )
    folder = Path(out) / f"level-{level:02d}" / f"{rule}-{seed}" / "analysis"
    folder.mkdir(parents=True, exist_ok=True)
    (folder / "edge.json").write_text(json.dumps(result, indent=1))
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("level", type=int)
    p.add_argument("--seed", type=int, default=321)
    p.add_argument("--rule", default="hinge", choices=("hinge", "flat"))
    p.add_argument("--out", default="runs")
    a = p.parse_args()
    print(json.dumps(analyse(a.level, a.seed, a.rule, a.out), indent=1))
