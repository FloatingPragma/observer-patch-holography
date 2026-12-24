"""An outside measurement using only the supplied matching and partners' reports."""

from concurrent.futures import ProcessPoolExecutor
from itertools import product
import json
from pathlib import Path

import numpy as np

from ..reunion_stock import read as source

HERE = Path(__file__).parent
C = float(2 * np.arcsin(1 / np.sqrt(3)) / np.pi)
WORDS = np.array(list(product((-1, 1), repeat=4)))
CUT = float(np.log(200 * 32 / 0.01))


def packet(info, tape):
    """Select by transactions. Keep the answer key separate from the outer meters."""
    mesh, _, _, rows = source.collect(info, tape)
    t, e = rows["t"], rows["e"]
    log = source.sphere._codes(info).reshape(mesh.n, -1, 3)
    index = np.empty((mesh.n, 3), int)
    index[mesh.pair, mesh.slot] = np.arange(len(mesh.pair))[:, None]
    home = mesh.pair[e, :, None]
    step = mesh.slot[e, :, None] + [1, 2]
    at = t[:, None, None] + step // 3
    slot = step % 3
    edge = index[home, slot]
    outer = np.asarray(info["partners"])[home, slot]
    side = (mesh.pair[edge, 1] == outer).astype(int)
    assert np.array_equal(mesh.pair[edge, side], outer)
    local = mesh.slot[edge, side]
    digit = log[outer, at, local].astype(int)
    own = digit // 27
    # Direct read of the agreement with the inner partner for validation only.
    assert np.all(own == digit // 3 % 3)
    count = (own == digit // 9 % 3).sum((1, 2))
    assert len(np.unique(at * len(mesh.pair) + edge)) == 4 * len(t)
    np.testing.assert_array_equal(count, 2 + rows["g"] * (2 * rows["bit"] - 1))
    key = np.where(rows["g"] < 0, ~rows["bit"], rows["bit"])
    low, high = tape["lo"][at, edge], tape["hi"][at, edge]
    opening = np.where(side, high, low)
    h = np.where(side, low, high)
    previous = tape["close"][at - 1, edge]
    fields = (rows["q"].copy(), own)
    return fields, opening - previous, h - previous, key, count


def design(q, own):
    """At fixed outside loads order the four contacts by the larger-count route."""
    like = own == 1 + q[:, None, None]
    assert np.all(like | (own == 1))
    # Free on the lower route at left if the outer partner is like.
    # At right this condition is reversed.
    free = like.copy()
    free[:, 1] = ~free[:, 1]
    free = free.reshape(-1, 4)
    flip = free.sum(1) < 2
    first = free ^ flip[:, None]
    g = first.sum(1) - 2
    order = np.argsort(~first, axis=1, kind="stable")
    return g, order, (2 * like.astype(int) - 1) * q[:, None, None]


def observe(fields, difference):
    """The input is a single difference per outside appointment."""
    g, order, direction = design(*fields)
    values = np.sign(difference * direction).reshape(-1, 4)
    if np.any(values == 0):
        raise ArithmeticError("unresolved comparison")
    bits = np.take_along_axis(values, order, axis=1) > 0
    return g, bits @ np.array([8, 4, 2, 1])


def conditional(g, c):
    """P(word | route), ordered by smaller then larger count, with ties by address."""
    free = np.arange(4) < 2 + g
    return np.array(
        [np.prod(1 + c * WORDS * mask, axis=1) / 16 for mask in (free, ~free)]
    )


def score(hist, c):
    # Axis order: gap, realized route, four reported signs.
    result = dict(
        n=int(hist.sum()),
        actual=0,
        estimate=0.0,
        variance=0.0,
        fair=0.0,
        reverse=0.0,
        blank=0.0,
        separate=0.0,
        hidden=0.0,
        better=0,
        tied=0,
        worse=0,
        impossible=0,
    )
    for g, cells in enumerate(hist):
        n = cells.sum(0)
        law = conditional(g, c)
        p = 4**g / (1 + 4**g)
        mixed = np.array([1 - p, p]) @ law
        separate = np.prod(1 + WORDS * (mixed @ WORDS), axis=1) / 16
        alt = dict(
            fair=law.mean(0),
            reverse=np.array([p, 1 - p]) @ law,
            blank=np.ones(16) / 16,
            separate=separate,
        )
        use = n > 0
        if np.any(mixed[use] == 0):
            raise ArithmeticError("observed word ruled out")
        for name, model in alt.items():
            result[name] += float(n[use] @ np.log(mixed[use] / model[use]))
        # Separate check with the word and route both visible to the scorer.
        # The likelihood ratio is to the law with the right marginals but
        # no dependence between the outside reports and the intermediate side.
        result["impossible"] += int(cells[law == 0].sum())
        ok = (cells > 0) & (law > 0)
        result["hidden"] += float(
            cells[ok] @ np.log(law[ok] / np.broadcast_to(mixed, cells.shape)[ok])
        )
        if g:
            advantage = law - law[::-1]
            for name, cond in (
                ("better", advantage > 0),
                ("tied", advantage == 0),
                ("worse", advantage < 0),
            ):
                result[name] += int(cells[cond].sum())
        j = int(cells.sum(1) @ [2 - g, 2 + g])
        result["actual"] += j
        result["estimate"] += float(n @ (4 - WORDS.sum(1) / c))
        result["variance"] += float(j + 4 * n.sum() * (1 / c**2 - 1))
    return result


def histograms(info, tape):
    fields, outside, inside, key, count = packet(info, tape)
    answers = {}
    for name, reading in (
        ("outside", outside),
        ("contrast", outside - inside),
        ("blank", outside + inside),
    ):
        g, word = observe(fields, reading)
        np.testing.assert_array_equal(count, 2 + (2 * key.astype(int) - 1) * g)
        hist = np.zeros((3, 2, 16), int)
        np.add.at(hist, (g, key.astype(int), word), 1)
        answers[name] = hist
    return answers


def summary(hist):
    data = {k: score(h, 1.0 if k == "contrast" else C) for k, h in hist.items()}
    assert data["contrast"]["impossible"] == 0
    return dict(data=data, hist={k: h.tolist() for k, h in hist.items()})


def one(job):
    pin, info, tape = source.extract(job)
    return job[1], pin, histograms(info, tape)


def run(data, extra, large):
    prior = json.loads((source.HERE / "read.json").read_bytes())["cases"]
    cases, pins = {}, {}
    with ProcessPoolExecutor(max_workers=3) as pool:
        for key, pin, hist in pool.map(one, source.jobs(data, extra, large)):
            if key in cases:
                raise ValueError("duplicate settlement")
            if pin is not None:
                pins[key] = pin, None
            row = summary(hist)
            assert row["data"]["outside"]["n"] == prior[key]["motion"]["after"]["n"]
            cases[key] = row
            print(key, row["data"]["outside"]["n"], flush=True)
    source.replication.combine(pins, lambda z: len(z))
    if cases.keys() != prior.keys() or len(cases) != 180:
        raise ValueError("missing history")
    panels = {}
    for level in ("L2", "L3"):
        selected = [v["hist"] for k, v in cases.items() if k.startswith(level)]
        panels[level] = summary(
            {name: sum(np.asarray(z[name]) for z in selected) for name in selected[0]}
        )
    return dict(threshold=CUT, response=C, panels=panels, cases=cases)


if __name__ == "__main__":
    report = run(**vars(source.parser().parse_args()))
    (HERE / "read.json").write_text(
        json.dumps(report, indent=1, allow_nan=False) + "\n"
    )
