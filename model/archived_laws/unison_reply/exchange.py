"""One supplied offer exchange, and the conditional reading of an untreated split."""

import json
from pathlib import Path
import sys

import numpy as np

from . import forecast, packet, turn

BOOK = packet.HERE / "exchange_receipts.json"
DATA = packet.HERE / "exchange.npz"
EXCHANGE = (3, 9)
SETTINGS = {"zero": None, "pi": (10, np.pi)}


def pins():
    return dict(
        **packet.pin(),
        source=packet.digest(turn.BOOK),
        design=packet.digest(packet.HERE / "EXCHANGE_PLAN.md"),
        exchange=list(EXCHANGE),
        settings={k: list(v) if v else None for k, v in SETTINGS.items()},
        seed=int(turn.TARGET[0]),
    )


def generate(repo):
    rows, arrays = {}, {}
    with packet.collider(repo) as base:
        for key, phase in SETTINGS.items():
            rows[key], x = packet.settle(
                base, int(turn.TARGET[0]), phase=phase, exchange=EXCHANGE
            )
            arrays.update({key + "_" + name: v for name, v in x.items()})
    packet.save(BOOK, DATA, dict(**pins(), cases=rows), arrays)


def load():
    meta = json.loads(BOOK.read_bytes())
    cases = meta.pop("cases")
    if meta != dict(**pins(), file=packet.digest(DATA)) or set(cases) != set(SETTINGS):
        raise ValueError("changed exchange controls")
    with np.load(DATA, allow_pickle=False) as f:
        for key in SETTINGS:
            info, tape, hand = packet.unpack(f, key)
            row = cases[key]
            if row["writes"] != info["passes"] or [
                s["receiver"] for s in row["seals"]
            ] != [0, 19]:
                raise ValueError("wrong delivery")
            yield key, (info, tape, hand)


def conditional(info, readings):
    """Before the third opening, prove which contacts can affect 16."""
    edge = forecast.edges(info)
    if edge[11, 12] != 9 or edge[11, 16] != 10:
        raise ValueError("wrong physical edges")
    q = readings["loads"][1]
    curves = forecast.coefficients(edge, q, readings["sign"][1], readings["close"][1])
    order, lab, mu = forecast.predict(curves, q, "reply")
    sites, past = {16}, []
    for i, j in reversed(order):
        if i in sites or j in sites:
            sites.update((i, j))
            past.append((i, j))
    past.reverse()
    # All other contacts in this past must be single-single under every split.
    table = []
    for first in (False, True):
        for second in (False, True):
            x = list(map(int, q))
            for i, j in past:
                if (i, j) not in ((11, 12), (11, 16)) and (x[i], x[j]) != (1, 1):
                    raise ValueError("another split in the past")
                lower_wins = first if j == 12 else second
                total = x[i] + x[j]
                x[i] = (total + int(lower_wins)) // 2
                x[j] = total - x[i]
            table.append(x[16])
    if sum(table) / 4 != mu[16]:
        raise ValueError("split enumeration disagrees with the conditional mean")
    return dict(past=[list(p) for p in past], loads=table, mean=float(mu[16])), lab


def report():
    ordinary = dict(turn.load())
    controls = dict(load())
    summary, pair = {}, {}
    for key in SETTINGS:
        info, tape, h = controls[key]
        x = turn.readings(info, tape, h)
        pair[key] = x
        base = turn.readings(*ordinary[key])
        for name in ("ballots", "initial_loads", "neighbors", "faces", "partners"):
            if info[name] != ordinary[key][0][name]:
                raise ValueError("different opening")
        for name in x:
            np.testing.assert_array_equal(x[name][:2], base[name][:2])
        for name, other in (("lo", "hi"), ("hi", "lo")):
            wanted = base[name][2].copy()
            wanted[9] = base[other][2, 9]
            np.testing.assert_array_equal(x[name][2], wanted)
        expected, lab = conditional(info, x)
        np.testing.assert_array_equal(lab, x["lab"][2])
        np.testing.assert_array_equal(lab, base["lab"][2])
        slot = lab[11].tolist().index(16)
        word = int(x["words"][2, 11, slot])
        summary[key] = dict(
            writes=len(h),
            sign=int(h[1, 11]),
            priority=lab[11].tolist(),
            conditional=expected,
            ordinary16=base["words"][2, 16].tolist(),
            exchanged16=x["words"][2, 16].tolist(),
            peer_word=word,
            gain11=word // 3 % 3 - word // 27,
            reset=turn.phase.reset(x["words"].astype(int), h),
        )
    a, b = pair["zero"], pair["pi"]
    for key in ("lo", "hi", "rate"):
        np.testing.assert_array_equal(a[key][:3], b[key][:3])
    delta = summary["pi"]["gain11"] - summary["zero"]["gain11"]
    # Matched link histories through the second close and equal opening draws.
    # The step uses the loop gradient before the kick. Check its cancellation.
    effects = {}
    for name, t in (("close", 2), ("lo", 3), ("hi", 3)):
        difference = b[name][t] - a[name][t]
        np.testing.assert_allclose(
            difference, np.eye(len(difference))[10] * delta, rtol=0, atol=1e-11
        )
        effects[name] = round(float(difference[10]), 10)
    return dict(
        arms=summary,
        pi_minus_zero=effects,
        mask_changes=turn.first(abs(a["sign"]), abs(b["sign"])),
    )


if __name__ == "__main__":
    if len(sys.argv) > 1:
        generate(Path(sys.argv[1]))
    else:
        print(json.dumps(report(), indent=1))
