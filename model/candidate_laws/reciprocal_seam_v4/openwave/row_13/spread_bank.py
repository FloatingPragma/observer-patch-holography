"""A common four-level preparation for the supplier during the right triple's flight."""

import json
from pathlib import Path

import numpy as np

from . import return_gap as r

OUT = Path(__file__).with_suffix(".json")
LEVELS = (0, 3, 7, 8)
CLICK = {"N": -24, "P": 14}


def flight(side, slots):
    data = r.panel(side, slots, 351, 357)
    w, x, price, _ = data
    launch = np.all(x == [353, 354, 355], axis=1)
    v = np.zeros((len(w), 3), complex)
    v[launch] = np.eye(3)
    r.sweep(v, data, slots, 351)
    return w, price[launch], price, v


def read(side, slots):
    """Operators on the three weak locations. The safety offset cancels out."""
    w, old, new, v = flight(side, slots)
    target = (w[:, 0] == 1) & (w[:, 3] == 1) & (w[:, 6] == 2)
    raw = v.conj().T @ (new[:, None] * v) - np.diag(old)
    q = np.array([0, 1, -3 if side == "N" else 0])[w]
    rev = (np.cumsum(q, axis=1)[:, :-1] ** 2).sum(axis=1)
    paired = (rev + new) / 2
    initial = paired[np.count_nonzero(w[:, 2:5], axis=1) == 3]
    internal = v.conj().T @ (paired[:, None] * v) - np.diag(initial)
    answer = dict(bare_loss=raw, bare_spread=r.gram(v[target]), bare_relative=internal)
    for name, coherent in (("pure", True), ("mixed", False)):
        norm, debit, spread = [np.zeros_like(raw) for _ in range(3)]
        relative = -np.diag(initial).astype(complex)
        for b in range(min(LEVELS) + min(old) - max(new), max(LEVELS) + max(old) + 1):
            # Given the output b, only one input bank level can pay for
            # each word/launch pair. Keep the alternatives coherent or flag them.
            needed = b + new[:, None] - old
            maps = [v * (needed == j) / 2 for j in LEVELS]
            maps = [sum(maps)] if coherent else maps
            effect = sum(r.gram(z) for z in maps)
            joint = sum(r.gram(z[target]) for z in maps)
            relative += sum(z.conj().T @ (paired[:, None] * z) for z in maps)
            norm += effect
            debit += (np.mean(LEVELS) - b) * effect
            spread += joint
            if b == CLICK[side]:
                answer[name + "_click"] = effect
                answer[name + "_joint"] = joint
        np.testing.assert_allclose(norm, np.eye(3), atol=1e-13, rtol=0)
        answer[name + "_loss"] = debit
        answer[name + "_relative"] = relative
        answer[name + "_spread"] = spread
    return answer


def run(side, slots):
    a = r.g.tagged(side, slots)

    def pilot(effect):
        b = a.reshape(-1, 2)
        applied = np.einsum("ij,jkl->ikl", effect, a).reshape(-1, 2)
        return r.g.m.d.t.facts(b.conj().T @ applied)

    forms = read(side, slots)
    return dict(
        per_attempt={k: pilot(z) for k, z in forms.items()},
        arbitrary_weak_spectra={
            k: np.linalg.eigvalsh(z).round(9).tolist()
            for k, z in forms.items()
            if k.endswith(("_loss", "_relative"))
        },
    )


def report():
    homes, slots = r.g.m.d.launch.n.chart()
    return dict(
        manifest=json.loads(r.g.OUT.read_bytes())["manifest"],
        holders=homes[351:358],
        stops=[14, 21],
        level_offsets=LEVELS,
        click_offsets=CLICK,
        scale=r.g.SCALE,
        **{side: run(side, slots) for side in "NP"},
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
