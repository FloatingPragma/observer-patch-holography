"""One early location question and the first source-return appointment on fork 204."""

import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from . import bearing_candidates as b

OUT = Path(__file__).with_suffix(".json")
SEED = 202612171331
N = 2**18
END = 64


def setup():
    panel = b.sector(b.panel()[0])
    homes = [panel.owners[w.index(4)] for w in panel.words]
    steps = [expm(-1j * panel._generator(group)) for group in panel.layers]
    launch = np.zeros(len(homes), dtype=complex)
    launch[homes.index(729)], launch[homes.index(731)] = 2, 1j
    alpha = abs((steps[1] @ launch)[homes.index(731)]) ** 2 / 5
    return homes, steps, alpha


def read(homes, steps, question):
    """Conditional on departure. Keep unnormalized no-hit amplitudes."""
    c = homes.index(731)
    psi = steps[2][:, c].copy()
    if question == "H":
        psi[np.arange(len(homes)) != homes.index(728)] = 0
    elif question == "no":
        psi[homes.index(728)] = 0
    elif question != "silent":
        raise ValueError(question)
    p = []
    for n in range(1, END + 1):
        psi = steps[0] @ steps[3] @ psi
        assert abs(psi[homes.index(729)]) < 1e-14
        p.append(abs(psi[c]) ** 2)
        psi[c] = 0
        if n < END:
            psi = steps[2] @ steps[1] @ psi
    return np.array([*p, np.vdot(psi, psi).real])


def report():
    homes, steps, alpha = setup()
    rates = {key: read(homes, steps, key) for key in ("H", "no", "silent")}
    rng = np.random.default_rng(SEED)

    def sample(frac):
        # Allocate each copy independently before launch. Retain the setting.
        covered = int(rng.binomial(N, frac))
        out = {}
        for count, labels in ((covered, ["H", "no"]), (N - covered, ["silent"])):
            if not count:
                continue
            p = np.concatenate([rates[k] for k in labels])
            assert abs(sum(p) - 1) < 1e-13
            draws = rng.multinomial(count, [*list(alpha * p), 1 - alpha])
            out["refusals_" + labels[0]] = int(draws[-1])
            for label, h in zip(
                labels, draws[:-1].reshape(len(labels), -1), strict=True
            ):
                out[label] = {
                    "departures": int(h.sum()),
                    "first_four": h[:4].tolist(),
                    "still_away": int(h[-1]),
                    "total_capped_visits": int(
                        h[:-1] @ np.arange(1, END + 1) + END * h[-1]
                    ),
                }
        return out

    return {
        "manifest": b.survey.stream.PIN,
        "extension": b.survey.PIN,
        "attempts_per_bank": N,
        "seed": SEED,
        "cap": END,
        "ask": sample(1),
        "omit": sample(0),
        "fair": sample(0.5),
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
