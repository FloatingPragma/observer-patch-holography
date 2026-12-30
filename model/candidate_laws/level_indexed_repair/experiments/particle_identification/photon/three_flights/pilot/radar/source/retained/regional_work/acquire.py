"""Survey separately bought localized source currents and held work geometry."""

import ctypes
from collections import Counter
from dataclasses import replace
import argparse
import gzip
import json
from pathlib import Path
from runpy import run_path
from unittest.mock import patch

import numpy as np

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE.parent / "acquire.py"))
BUYERS = (160, 167, 164, 162)
SOURCES = (1603, 189)
DOSES = (24, 48, 96, 192)


def study(width, stage):
    original = R["acquire"].__globals__
    source_run = R["run"]
    answer = {}
    geom = run_path(str(HERE / "geometry.py"))
    paid = (
        json.load(gzip.open(HERE / "source-last.json.gz"))[str(width)]
        if stage == "rim"
        else None
    )

    def survey(base, loc, turn):
        assert turn == 1940 and base.settled
        initial = {str(h): R["assay"](base, loc, h) for h in SOURCES}
        assert (
            initial["1603"][:2] == [{}, {}]
            and initial["189"][0] == {}
            and initial["189"][1]
        )
        answer["originalBids"] = initial
        assert not base.debit.any() and not base.credit.any()
        stock = base.stock.copy()
        assert stock[loc[189]] == 1
        stock[loc[189]] -= 1
        stock[base.a.sink] += 1
        base = R["physics"]["Settlement"](replace(base.a, stock=stock)).advance()

        def settle(bank, grants):
            actual = {loc[h]: n for h, n in grants.items() if n}
            result = R["reserve"](bank, actual)
            R["advance"](result, actual)
            assert result.settled
            return result

        used = {
            h for h in (*BUYERS, *SOURCES, 164) for h in (h, *R["physics"]["chart"](h))
        }
        chart = {}
        for h in used:
            ii = loc[h]
            assert list(map(int, base.near[ii])) == [
                loc[v] for v in R["physics"]["chart"](h)
            ]
            inv = {i: v for v, i in loc.items()}
            chart[h] = [
                R["physics"]["chart"](h),
                [inv[int(v)] for v in base.priority[ii]],
            ]

        def words(before, after):
            return {
                h: after.words(loc[h])[len(before.words(loc[h])) :].tobytes().hex()
                for h in used
            }

        def outside(bank, grants):
            funds = {loc[h]: n for h, n in grants.items() if n}
            result = R["reserve"](bank, funds)
            R["advance"](result, funds, limit=0)
            region = np.array([loc[h] for h in sorted(geom["REGION"])])
            view = R["lab"]["View"](
                *(getattr(result, k).ctypes.data for k in R["lab"]["FIELDS"])
            )
            while not result.settled:
                held = np.maximum(result.stock[region] - 1, 0)
                result.stock[region] -= held
                try:
                    err = R["lab"]["native"]().advance(
                        ctypes.byref(view),
                        result.a.sink,
                        result.a.bea,
                        result.front.shape[1],
                        False,
                        1,
                    )
                    assert not err
                finally:
                    result.stock[region] += held
            assert int(result.stock.sum()) == int(bank.stock.sum()) + sum(
                funds.values()
            )
            assert all(
                result.debit[loc[h]] == bank.debit[loc[h]] for h in geom["REGION"]
            )
            return result

        for mask in (0, 1, 2, 3):
            added = {h: 1 for j, h in enumerate(SOURCES) if mask & (1 << j)}
            formed = settle(base, added)
            assert not any(words(base, formed).values()), (
                mask,
                {k: v for k, v in words(base, formed).items() if v},
            )
            if stage == "source-first":
                bids = {str(h): R["assay"](formed, loc, h) for h in SOURCES}
                answer[str(mask)] = {"bid": bids}
            else:
                answer[str(mask)] = {}
            for n in DOSES:
                for buyer in BUYERS:
                    key = f"{n}/{buyer}"
                    if stage == "rim":
                        blank = settle(base, {buyer: n})
                        assert {
                            str(h): p for h, p in words(base, blank).items()
                        } == paid["vacant"][key]
                        flow = geom["charges"](paid[str(mask)][key], paid["chart"])
                        boundary = Counter()
                        for (a, b), jobs in flow.items():
                            if a in geom["REGION"] and b not in geom["REGION"] and jobs:
                                boundary[b] += jobs
                        out = {}
                        for kind, credits in (
                            ("directed", boundary),
                            ("total", {167: sum(boundary.values())}),
                        ):
                            replay = outside(blank, credits)
                            out[kind] = words(blank, replay)
                        answer[str(mask)][key] = out
                    elif stage == "source-first":
                        last = settle(formed, {buyer: n})
                        answer[str(mask)][key] = words(formed, last)
                    else:
                        blank = settle(base, {buyer: n})
                        later = settle(blank, added)
                        answer[str(mask)][key] = words(blank, later)
                        if mask == 0:
                            answer.setdefault("vacant", {})[key] = words(base, blank)
        answer["chart"] = chart
        return None

    def adapter(mesh, loc, science, formation, *args, **kwargs):
        if formation != "vacant" or science != R["design"]["base"][4, 1]:
            return None
        assert not answer
        with patch.dict(source_run.__globals__, assay=survey):
            return source_run(mesh, loc, science, formation, 2, False, survey=True)

    with patch.dict(original, run=adapter):
        R["acquire"](width, survey=True)
    assert answer
    return answer


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("stage", choices=("source-last", "source-first", "rim"))
    cli.add_argument("--record", action="store_true")
    opts = cli.parse_args()
    if not __debug__:
        raise SystemExit("Enable assertions")
    if opts.stage != "source-last":
        assert (HERE / "source-last.json.gz").is_file()
    data = {str(w): study(w, opts.stage) for w in (2, 3)}
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    file = HERE / (opts.stage + ".json.gz")
    if opts.record:
        with file.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(file.read_bytes()) == raw
    print(opts.stage, "reproduced on both collars")
