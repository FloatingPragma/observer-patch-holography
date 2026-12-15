"""Joint frequencies for complete lower histories and a single terminal odd answer."""

import json
from pathlib import Path

import numpy as np

from . import return_gain as g

r = g.r
OUT = Path(__file__).with_suffix(".json")
HOME = 50
WORDS = {"a": (50,), "b": (13, 50), "aab": (50, 50, 13, 50)}
V = np.array([-3 * np.sqrt(3), -np.sqrt(3), 1])


def launch(m, xyz):
    block = np.einsum("i,ijk->jk", np.r_[m, xyz], r.PAULI) / 2
    return r.Q @ block @ r.Q.T + (1 - m) * r.pure(r.S)


ARMS = [launch(1 / 2, -V / 16), launch(5 / 8, V / 16)]


def block(u, flags, start, history):
    x = start
    for mask in history:
        x = (u @ x) * (flags[:, None] == mask)
    return start.T @ x


def reading(w, arms):
    v = w.conj().T @ r.Q[:, 0]
    return np.array([(v.conj() @ rho @ v).real for rho in arms])


def panel(key, f):
    u, lower, start, _ = g.rf.apparatus(key, f)
    flags = g.rf.labels(lower, "full")
    masks = np.unique(flags)
    paths = {k: block(u, flags, start, h) for k, h in WORDS.items()}
    changes = {}
    for n in (1, 2, 3):
        rates = []
        for indices in np.ndindex(*(len(masks),) * (n - 1)):
            h = tuple(masks[list(indices)]) + (HOME,)
            w = block(u, flags, start, h)
            if np.linalg.norm(w) > 1e-12:
                before, after = reading(w, ARMS)
                rates.append(after - before)
        changes[n] = [len(rates), float(min(rates))]
    return dict(
        by_sweep=changes,
        events={
            word: dict(
                probability=float(np.trace(w.conj().T @ w).real / 3),
                odd_per_launch=reading(w, ARMS).tolist(),
                mixed_per_launch=reading(
                    w,
                    [
                        launch(m, np.zeros(3))
                        for m in ((0, 1) if f == 0 else (1023 / 1024, 0))
                    ],
                ).tolist(),
            )
            for word, w in paths.items()
        },
    )


def report():
    key, homes = r.v.find(r.md.GROUP)
    cases = {str(f): panel(key, f) for f in (0, -1)}
    mixed = {
        w: np.mean(
            [c["events"][w]["mixed_per_launch"] for c in cases.values()], axis=0
        ).tolist()
        for w in ("a", "b")
    }
    return dict(
        group=r.md.GROUP,
        homes=homes.tolist(),
        manifest_sha256=r.v.o.ci.g.PIN,
        histories=WORDS,
        panels=cases,
        hidden_equal_prior=mixed,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
