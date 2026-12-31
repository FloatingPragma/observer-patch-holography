"""Two-way local calls across a branching set of stations and three short baselines."""

from itertools import combinations
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
B = run_path(str(HERE / "balance.py"))
A = B["A"]
STAR = (492, 368, 826, 2174)
SHORT = ((368, 334), (826, 814), (2174, 2146))
STATIONS = STAR + tuple(h for _, h in SHORT)
PAIRS = tuple(combinations(STAR, 2)) + SHORT


def capture():
    for seed, flip, at, balanced in (
        (1477, False, 15, False), (1477, False, 15, True), (31091, True, 87, True),
    ):
        a = A["prepare"](level=3, placement=1, seed=seed, stock=4, reverse_priority=flip)
        if balanced:
            a, turns, rest = B["provision"](a)
            assert (turns, rest) == (128, 0)
        control = A["experiment"](a, 492, 368, False, ())
        base = control.tape & 7
        monitors = sorted(set(STATIONS).union(*(a.near[h].tolist() for h in STATIONS)))
        active = np.flatnonzero(a.active).tolist()
        assert set(monitors) <= set(active)
        contacts = {h: [a.near[h].tolist(), a.priority[h].tolist(),
                        bytes(control.words(h)[:480] & 7).hex()] for h in active}
        arms = {}
        for u, v in PAIRS:
            for caller, responder in ((u, v), (v, u)):
                def run(reverse):
                    return A["experiment"](a, caller, responder, reverse, A["WAITS"], at)
                bank = run(False)
                assert bank.fingerprint() == run(True).fingerprint()
                assert np.array_equal(bank.start, control.start)
                assert np.array_equal(bank.tape & 7, base)
                arms[f"{caller}/{responder}"] = dict(
                    fingerprint=bank.fingerprint(),
                    words={h: bytes(bank.words(h)[:480]).hex() for h in monitors},
                )
        print(seed, flip, at, balanced, len(arms), flush=True)
        yield dict(seed=seed, reverse=flip, at=at, balanced=balanced, arms=arms, contacts=contacts)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        sys.exit("Enable assertions. Use --record only for a new archive.")
    A["save"](HERE / "radar.json.gz", list(capture()), bool(sys.argv[1:]))
