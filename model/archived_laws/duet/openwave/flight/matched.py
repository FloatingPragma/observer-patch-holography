"""A travelling phase from two endpoint prices, the number of moves and one optional credit."""

from collections import Counter
from itertools import pairwise, product
import json
from math import prod, sqrt
from pathlib import Path
import sys

import numpy as np

from ... import candidate as law
from ...quantum.instrument import Branch, event
from ...receipts import same
from .. import work_phase
from ..energy_clock import prepare
from ..face_signal.rates import settings
from ..radar import release
from ..radar.power import replies

OUT = Path(__file__).with_suffix(".json")
SLOTS = Counter(settings())
E = np.eye(5, dtype=complex)
MODES = ("direct", "wait", "pay")
INPUTS = (1, 1j, -1, -1j)


def close(a, b):
    np.testing.assert_allclose(a, b, atol=3e-12, rtol=0)


def prediction(index, k, angle):
    """Ground overlap, doublet amplitude, and visibility after the summed work meter."""
    chi = 12 * (1 - sqrt(3) / 2) / 25
    a = law.BETA * (0.5 - 1j)
    ground = 1 - chi + chi * np.exp(a * (3 + k))
    upper = np.exp(a * law.GAMMA * (4 + k))
    norm = 1 - chi + chi * np.exp(law.BETA * (3 + k)) + abs(upper) ** 2
    eta = (2 + 2 * sqrt(22)) / 15
    return -2 * eta * ground.conjugate() * upper * np.exp(1j * angle * index) / norm


def trial(e, t, u, mode):
    # Same balances as the funded release at r=10. Add the opposite at 2.
    r = 10
    labels = np.full(20, 7)
    labels[[0, 1, 6, 16]] = [r - 1, r - 1, r + 1, 13]
    loads = np.ones(20, int)
    writer = prepare.A if e else prepare.B
    loads[list(writer)] = [2, 0] if e < 0 else [0, 2]
    loads[6] += t
    loads[2] -= t
    sim = release.opening(labels, loads)
    sim.hands[6] = (E[0] + u * E[3]) / sqrt(2)
    assert sim.total() == 162
    rates = []
    prices = []
    word = 1.0

    def ask(a, b, bit, key, expected, kind="load"):
        nonlocal word
        op = event(sim, sorted((a, b)), bit, kind)
        row, ans = sim.compare(op, Branch(key))
        assert row["outcome"] == expected
        rates.extend(x["probabilities"][0] for x in ans[:2])
        prices.extend(row[k]["reserve2"] for k in ("before", "after"))
        word *= (
            SLOTS[op]
            / 1200
            * prod(x["probabilities"][i] for x, i in zip(ans, key, strict=True))
        )
        return row

    ask(*writer, 0, (0, 0, 2, 2, 4, 4), "strict")
    ask(*(prepare.B if e else prepare.A), 0, (0, 0), "quiet")
    for path in prepare.PATHS:
        for a, b in pairwise(path if e else path[::-1]):
            for key in ((0, 1), (1, 0)) if e else ((0, 0), (1, 1)):
                ask(
                    a,
                    b,
                    int(a > b),
                    key,
                    "transferred" if key == (0, 0) else "waiting",
                    "reserve",
                )
    assert sim.electric[event(sim, prepare.A, 0).index] == e
    opening = int(sim.reserve2[6])
    first = ask(6, 0, int(t > 0), (0, 0, 2, 4), "odd")
    assert sim.load[0] == 1 + t and list(sim.reserve2[:2]) == [r, r]
    ask(0, 1, int(t > 0), (0, 0), "odd")
    assert sim.load[0] == 1 + t
    second = ask(0, 1, int(t < 0), (0, 0, 2, 4), "odd")
    assert sim.load[1] == 1 + t and sim.load[2] == 1 - t
    bills = [
        (sum(x["before"]["reserve2"]) - sum(x["after"]["reserve2"])) // 2
        for x in (first, second)
    ]
    assert bills == [1, 1 - 2 * t * e] and word > 0
    before = int(sim.reserve2[1])
    prefix = 1.0
    if mode != "direct":
        op = event(sim, (1, 2), 0, "reserve")
        key = (0, int(mode == "wait"))
        row, ans = sim.compare(op, Branch(key))
        assert row["outcome"] == ("waiting" if mode == "wait" else "transferred")
        rates.extend(x["probabilities"][0] for x in ans)
        prices.extend(row[k]["reserve2"] for k in ("before", "after"))
        prefix = SLOTS[op] * prod(
            x["probabilities"][i] for x, i in zip(ans, key, strict=True)
        )
    credit = int(sim.reserve2[1]) - before
    assert credit == -int(mode == "pay")
    op = event(sim, (1, 2), int(t > 0))
    union = sum(n for q, n in SLOTS.items() if {1, 2}.intersection(sim.actors(q)))
    assert union == 250 and SLOTS[op] == 13
    if mode != "direct":
        prefix /= union
    table = np.zeros((3, 3, 5, 5))
    masks = np.zeros((2, 2))
    for seq, row, p, after in replies(sim, op):
        masks[seq[:2]] += p
        if seq[:2] == (0, 0):
            assert row["outcome"] == "strict" and np.all(after.load == 1)
            table[seq[2:]] += p
            terminal = row
    close(masks.sum(), 1)
    close(table.sum(), masks[0, 0])
    table /= masks[0, 0]
    rates.extend((masks[0, :].sum(), masks[:, 0].sum()))
    prices.extend(terminal[k]["reserve2"] for k in ("before", "after"))
    final = terminal["after"]["reserve2"][1]
    # Only the two endpoint labels, nonmoving credit and odd move count enter.
    twice = t * (opening - final + credit + 1 - len(bills))
    assert twice == -2 * e
    return (
        dict(
            index=twice // 2,
            bills=bills,
            credit=credit,
            final=final,
            word=float(word),
            both=float(masks[0, 0]),
            admission=float(prefix * 13 / union * masks[0, 0]),
        ),
        table,
        rates,
        prices,
    )


def merged(table):
    return np.stack(
        [table[..., 0] + table[..., 3], table[..., 1], table[..., 2], table[..., 4]],
        axis=-1,
    )


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    angle = work_phase.verify()["unit_angle"]
    panels = []
    reference = {}
    mirror = {}
    residual = []
    for mode, t, e in product(MODES, (1, -1), (0, 1, -1)):
        rows = [trial(e, t, u, mode) for u in INPUTS]
        base, table, rates, prices = rows[0]
        tags = []
        for desc, joint, clocks, balances in rows:
            assert same(base, desc) and prices == balances
            close(desc["word"] / base["word"], 1)
            close(clocks, rates)
            close(merged(table), merged(joint))
            tags.append(joint.sum(axis=(0, 1, 2)))
        C = np.array(tags)[:, 0] - np.array(tags)[:, 3]
        z = C[0] - 1j * C[1]
        assert abs(z) > 0.69
        close(C[:2], -C[2:])
        close(z, prediction(base["index"], int(mode != "direct"), angle))
        key = mode, t
        if not e:
            reference[key] = z
        ratio = z / reference[key]
        close(ratio, np.exp(1j * angle * base["index"]))
        if t == 1:
            mirror[mode, e] = rows
        elif e:
            for (s1, a, r1, b1), (s2, b, r2, b2) in zip(
                rows, mirror[mode, -e], strict=True
            ):
                assert b1 == b2 and s1["bills"] == s2["bills"]
                close(r1, r2)
                close([s1[k] / s2[k] for k in ("word", "both", "admission")], 1)
                close(merged(a), merged(b))
                residual.append(float(np.max(abs(merged(a) - merged(b)))))
        panels.append(
            dict(
                mode=mode,
                t=t,
                e=e,
                **base,
                contrast=C[:2].tolist(),
                angle=float(np.angle(ratio)),
            )
        )
    return dict(
        unit_angle=angle,
        launches=4 * len(panels),
        matched_pairs=len(residual),
        max_pooled_difference=max(residual),
        panels=panels,
    )


def verify():
    result = collect()
    if not same(result, json.loads(OUT.read_text())):
        raise ValueError("Matched travelling phase changed")
    return result


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        OUT.write_text(json.dumps(collect(), indent=2) + "\n")
    else:
        print(json.dumps(verify(), indent=2))
