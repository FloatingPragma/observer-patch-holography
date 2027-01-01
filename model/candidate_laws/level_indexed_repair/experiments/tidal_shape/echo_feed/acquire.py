"""Vary one hand and the third stock on the original collar. No later spending."""

from dataclasses import replace
from gzip import compress, decompress
from pathlib import Path
from runpy import run_path
import json
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
LAB = (
    HERE.parents[2]
    / "experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/two_returns"
)
T = run_path(str(LAB / "acquire.py"))
F = T["F"]


def trial(a, ids, sites, funds, rotation, reverse, leaf):
    p, h, d, _, _, f, y = sites
    stock = np.zeros_like(a.stock)
    for v in sites:
        stock[ids[v]] = 321 if v in (p, h) else funds if v == d else 1
    hand = np.zeros_like(a.hand)
    hand[ids[f]] = rotation
    hand[ids[y]] = leaf
    b = F["Settlement"](
        replace(a, stock=stock, hand=hand, mask=np.zeros_like(a.mask), sources=[])
    )
    b.advance(reverse=reverse)
    assert b.settled
    for actual, expected in zip((b.stock, b.hand, b.sent), b.expected, strict=True):
        assert np.array_equal(actual, expected)
    chart = {}
    words, _, loss = F["capture"](b, chart)
    marks = [b.front[k, : b.credit[i]].tolist() for k, i in enumerate((0, b.a.bea))]
    return chart, dict(words=words, loss=loss, marks=marks)


def acquire(reserve):
    base, names, _ = F["OPT"]["DRIVE"]["mount"](5, 1, "flight", "V-first")
    data = []
    for sites in T["SITES"]:
        a, ids = F["REG"]["register"](base, names, readers=(sites[6], sites[1]))
        result = dict(sites=sites, chart={}, runs={})
        for leaf in (1, 2) if reserve else (0,):
            for funds in (17, 83) if reserve else (321, 49, 1):
                for rotation in range(3):
                    tag = f"{funds}/{rotation}" + (f"/{leaf}" if reserve else "")
                    for reverse in (False, True):
                        chart, run = trial(
                            a, ids, sites, funds, rotation, reverse, leaf
                        )
                        for k, v in chart.items():
                            assert result["chart"].setdefault(k, v) == v
                        assert result["runs"].setdefault(tag, run) == run
                    print(sites[0], tag, len(run["words"]), flush=True)
        data.append(result)
    return data


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a new archive.")
    for reserve in (True, False):
        raw = json.dumps(
            acquire(reserve), sort_keys=True, separators=(",", ":")
        ).encode()
        path = HERE / ("reserve.json.gz" if reserve else "books.json.gz")
        if sys.argv[1:] and not path.exists():
            with path.open("xb") as out:
                out.write(compress(raw, mtime=0))
        assert decompress(path.read_bytes()) == raw
