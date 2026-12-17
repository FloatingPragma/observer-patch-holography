"""Simulated local histories. Only the generator opens the launch or mouth names."""

import argparse
import json
from functools import cache
from itertools import combinations_with_replacement

import numpy as np
from scipy.linalg import expm

from . import axis_words as w
from . import rim_budget, turn_records

PATH = w.HERE / "axis_tapes.json"
EDGES = ((0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (2, 6))
PAIRS = list(combinations_with_replacement(range(6), 2))
N = 2**51
ANGLE_N = 2**27
UNIT = 10**14


def launches():
    """Calibration checks and a new, time-dependent coherent preparation."""
    neutral = rim_budget.launches()
    ident = np.eye(20) / 20
    # A supplied coherent preparation on enumerated swaps. Keep its trace
    # fixed and give weight to all 20 possible neutral words.
    psi = np.zeros(20, dtype=complex)
    psi[[1, 3, 6, 12, 15]] = (3, 2j, -1, 2 - 1j, 1j)
    mix = 0.8 * np.outer(psi, psi.conj()) / np.vdot(psi, psi) + 0.2 * ident
    assert np.linalg.norm(rim_budget.n.F @ mix - mix @ rim_budget.n.F) > 0.1
    slots = rim_budget.n.WORDS
    u = np.eye(20)[slots.index((0, 4, 0, 4, 4, 0))]
    v = np.eye(20)[slots.index((0, 4, 4, 0, 4, 0))]
    arms = {}
    for title, direction in (("ash", 1), ("oak", -1)):
        ray = u + direction * 1j * v
        pure = np.outer(ray, ray.conj()) / 2
        arms[title] = pure
        arms[title + "_pooled"] = (pure + pure[::-1, ::-1]) / 2
    return {
        **arms,
        "alder": mix,
        "larch": ident,
        "beech": ident + neutral["plus_F"] / rim_budget.SCALE,
        "elm": ident + neutral["matched_control"] / rim_budget.SCALE,
    }


@cache
def native():
    """Compare to the actual layer generators, separately from the inversion."""
    _, s, _, _ = w.apparatus()
    return [expm(-1j * s._generator(active)) for active in s.layers]


def native_period():
    a, b, c = native()
    return c @ b @ a


def angle_settings():
    src = w.apparatus()[0]
    raw = json.loads(w.guide.guide.OUT.read_bytes())["rows"][w.ENTRY]
    data = {r[1]: r for r in raw}
    rows = [data[x] for x in src["holders"]]

    def mouth(i, j):
        slot = rows[i][6:9].index(rows[j][0])
        assert rows[i][12 + slot] != -128
        return rows[i][3 + slot]

    return [(mouth(i, j), mouth(j, i)) for i, j in EDGES]


def trits(team, rng):
    # The first survey uses the 1,3,5 ends and the second uses their peers.
    # A known minus sign is applied whenever the port points against the arc.
    ports = angle_settings()
    slot = [((i % 2) ^ team) for i, _ in EDGES]
    bank = turn_records.kernel(reverse=bool(team))
    result = []
    for a, b in PAIRS:
        y = bank[ports[a][slot[a]], ports[b][slot[b]]]
        if slot[a] != slot[b]:
            y = y[::-1]
        result.append(rng.multinomial(ANGLE_N, y).tolist())
    return result


def responses(home):
    _, _, start, seat = w.apparatus()
    a = start[None]
    step = np.linalg.matrix_power(native_period(), w.GAP)
    for _ in range(6):
        b = step @ a
        a = np.stack(
            [b * (seat[:, home] == h)[None, :, None] for h in w.LETTERS], axis=1
        )
        a = a.reshape(-1, 140, 20)
    return a.conj().transpose(0, 2, 1) @ a


def sample(mounted=False):
    source, *_ = w.apparatus(mounted)
    panels = []
    for team, home in enumerate(w.HOMES):
        rng = np.random.default_rng(4129680 + team)
        row = responses(home)
        tapes = {}
        for key, x in launches().items():
            p = np.einsum("aij,ji->a", row, x).real
            assert min(p) >= 0 and abs(sum(p) - 1) < 1e-12
            tapes[key] = {
                "rate_units": np.rint(p * UNIT).astype(np.int64).tolist(),
                "counts": rng.multinomial(N, p / p.sum()).tolist(),
            }
        panels.append(
            {
                "observer": source["holders"][home],
                "signed_pairs": trits(team, rng),
                "local_words": tapes,
            }
        )
    return {
        "scope": "Simulated probabilities and separate multinomial samples on the mounted registration. Detector, repeated launches, local appointments and booked angular apparatus supplied. No terminal positions or source parameters in any panel.",
        "source": source,
        "angle_trials": ANGLE_N,
        "ordered_edges_zero_based": EDGES,
        "angle_questions": PAIRS,
        "alphabet": w.LETTERS,
        "word_trials": N,
        "rate_scale": UNIT,
        "writes": [3 * w.GAP * i for i in range(1, 7)],
        "panels": panels,
    }


if __name__ == "__main__":
    arg = argparse.ArgumentParser()
    arg.add_argument("--mounted", action="store_true")
    print(json.dumps(sample(arg.parse_args().mounted), indent=1, allow_nan=False))
