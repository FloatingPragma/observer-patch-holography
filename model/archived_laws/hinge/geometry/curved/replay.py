"""Portable, read-only geometry audit. Input is the original archived signed release."""

import argparse
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path

from ..causal.books import SHA
from ..packets import load
from .inverse import setup
from .field import collect, tensors

CHART = Path(__file__).resolve().parents[1] / "causal/H321_3.txt"
CHART_SHA = "1168df4eecfe5ae8dfee7c6b11b069741ea840e4bfbb35efd8a623e462f39ca0"
RESULT_SHA = "c3f909247e904949d490a066061f7ce2ac704a9a9387383d806343016bc6365e"


def read():
    data, tab = load()
    assert sha256(CHART.read_bytes()).hexdigest() == CHART_SHA
    coords = [tuple(map(int, row.split())) for row in CHART.read_text().splitlines()]
    desk = {}
    for entry, (ab, _) in zip(data["entries"], tab, strict=True):
        assert desk.setdefault(tuple(entry[0]), ab) == ab
    assert len(tab) == 1207
    return data, tab, coords, setup(desk)


def clocks(journals):
    def visits(h, j):
        return [w for w, (edge, _) in enumerate(journals[h], 1) if j in edge]

    zero, six = visits(0, 6)[102:104], visits(6, 0)[102:104]
    assert zero == [323, 336] and six == [214, 299]
    assert all(
        journals[0][p - 1] == journals[6][q - 1] for p, q in zip(zero, six, strict=True)
    )
    return dict(
        occurrences=[103, 104],
        home0=zero,
        home6=six,
        ticks0=zero[1] - zero[0],
        ticks6=six[1] - six[0],
    )


def deficit(model):
    anchors = {(i, t): (w, F(m)) for i, t, w, _, _, m in model["anchors"]}
    out = []
    for h, cut in enumerate(model["local_cuts"]):
        assert cut["home"] == h
        pages, m = zip(*(anchors[h, t] for t in (6, 7, 8)), strict=True)
        assert cut["write"] < pages[0] < pages[1] < pages[2]
        changes = [abs(m[1] - m[0]), abs(m[2] - m[1])]
        variation = sum(changes)
        assert variation > 0
        bound = F(8, 15) * variation**2
        if_equal = (
            F(8, 15)
            * (pages[2] - pages[0])
            * sum(
                v * v / (b - a)
                for v, a, b in zip(changes, pages[:-1], pages[1:], strict=True)
            )
        )
        assert if_equal >= bound
        out.append(
            dict(
                home=h,
                forecast_by=cut["write"],
                read_at=list(pages),
                means=list(map(str, m)),
                total_variation=str(variation),
                lower_per_pi_G_gain_squared=str(bound),
                if_equal_ticks=str(if_equal),
            )
        )
    return out


def audit():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    data, tab, coords, public = read()
    out = {}
    for key in ("321/signed", "881/signed"):
        case = data["cases"][key]
        assert case["prefix"] == 4061
        ids = [[] for _ in range(20)]
        early = [[] for _ in range(20)]
        for k, ix in enumerate(case["pages"]):
            for h in tab[ix][0]:
                ids[h].append(ix)
                if k < case["prefix"]:
                    early[h].append(tab[ix])
        model = collect(early, public, data["entries"], ids, coords)
        model["volume"] = deficit(model)
        model["clock_test"] = clocks(early)
        out[key] = model
    assert [r[:-1] for r in out["321/signed"]["anchors"]] == [
        r[:-1] for r in out["881/signed"]["anchors"]
    ]
    return dict(
        decompressed_archive_sha256=SHA,
        coordinates_sha256=CHART_SHA,
        entry_count=len(tab),
        tensors=tensors(),
        runs=out,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="Check the report digest.")
    args = parser.parse_args()
    report = audit()
    if args.check:
        assert sha256(json.dumps(report, sort_keys=True).encode()).hexdigest() == RESULT_SHA
        for key, readings in report["runs"].items():
            print(key, readings["verified"]["events"], "events,", len(readings["anchors"]),
                  "anchors,", len(readings["volume"]), "volume bounds")
            print("Clocks", readings["clock_test"])
            print("Home 0", readings["volume"][0])
    else:
        print(json.dumps(report, indent=2))
