"""Read both sides of each payment, then apply the held period forecasts."""

import argparse
from collections import defaultdict
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
PARENT = HERE.parent
storage = runpy.run_path(str(PARENT / "check.py"))


def archive(directory):
    return json.loads(gzip.decompress((directory / "books.json.gz").read_bytes()))


def at_delivery(events, roster):
    result = {}
    for k, row in roster.items():
        es = events[int(k)]
        issues = sum(op == "pay" for op, _, _ in es)
        result[int(k)] = ((es[-1][2] if es else row["opening"]), (row["hand"] + issues) % 3)
    return result


def sample(case, roster, cut, stamps):
    assert stamps == case["stamps"]
    if len(stamps) == 1:
        assert not case["suffix"] and case["sample"] is None
        return None
    n = (stamps[1] - stamps[0]) * case["setting"]
    out, incoming = defaultdict(list), defaultdict(list)
    bilateral = [defaultdict(list), defaultdict(list)]
    for k, s in case["suffix"].items():
        u, row = int(k), roster[k]
        balance, hand = cut.get(u, (row["stock"], row["hand"]))
        balance += {5: 42, 12: 1}.get(u, 0)
        for word in bytes.fromhex(s):
            side = word & 7
            if side < 3:
                assert hand == side and balance > 1
                v = row["doors"][side]
                out[u].append((side, v))
                bilateral[0][u, v].append(word >> 3)
                hand = (hand + 1) % 3
                balance -= 1
            else:
                v = row["priority"][side - 3]
                incoming[u].append(v)
                bilateral[1][v, u].append(word >> 3)
                balance += 1
    assert bilateral[0] == bilateral[1]
    assert {u: len(es) for u, es in out.items()} == {5: 41, 12: 14}
    assert out[5][0][1] == 12
    assert incoming[12] == [5] * 14
    assert all((v == 12) == (i % 3 == 2) for i, (_, v) in enumerate(out[5][1:]))
    before = sum(v == 12 for _, v in out[5][1:1 + n])
    pair = [out[5][1 + n][0], out[12][before][0]]
    assert pair == case["sample"]
    # Independent local timing of the probe at 12: one initial alignment
    # receipt plus the carries, with the extra sample before the next carry.
    tape = bytes.fromhex(case["suffix"]["12"])
    expected = ["take"]
    for i, (_, v) in enumerate(out[5][1:]):
        if i == n:
            expected.append("pay")
        if v == 12:
            expected.extend(["take", "pay"])
    assert ["pay" if w & 7 < 3 else "take" for w in tape] == expected
    return pair


def check():
    reports = []
    for panel, extra in zip(archive(PARENT), archive(HERE), strict=True):
        assert panel["reverse"] == extra["reverse"]
        cuts, seen, raw = set(), set(), {}
        blank = 0
        for t in extra["cases"]:
            shot = panel["shots"][t["parent"]]
            data = storage["read_trial"](shot, panel["roster"])
            events = storage["decode"](shot, panel["roster"])
            cut = at_delivery(events, panel["roster"])
            pair = sample(t, extra["roster"], cut, data["reports"])
            if not data["trapTask"]:
                blank += 1
                continue
            assert shot["total"] == 13 and pair is not None
            n = data["enclosed"]
            if not shot["substitute"]:
                cuts.add(tuple(sorted(cut.items())))
                assert data["possibleScientificOccupancies"] == [1]
            else:
                assert data["possibleScientificOccupancies"] == [0, 1] and n == 9
            key = (shot["substitute"], shot["prompt"], n, t["setting"])
            assert key not in seen
            seen.add(key)
            raw[key] = pair
        assert blank == 4 and len(cuts) == 1
        assert seen == {
            (sub, prompt, n, setting) for sub in [False, True] for prompt in [False, True]
            for n in ([9] if sub else range(14)) for setting in [1, 3]
        }
        zero = raw[False, True, 0, 1]
        def index(pair):
            return (pair[0] - zero[0]) % 3 + 3 * ((pair[1] - zero[1]) % 3)
        for (_, prompt, n, gear), pair in raw.items():
            assert index(pair) == (n * gear % 9 if prompt else 0)
        two = [
            [extra["roster"][str(u)]["doors"][side] for u, side in zip((5, 12), raw[False, True, 2, gear])]
            for gear in (1, 3)
        ]
        assert two == [[12, 27], [14, 25]]
        forecasts = {}
        for gear in (1, 3):
            train = [index(raw[False, True, n, gear]) for n in range(9)]
            period = next(p for p in range(1, 10) if all(
                train[i] == train[(i + p) % 9] for i in range(9)))
            held = [index(raw[False, True, n, gear]) for n in range(9, 14)]
            assert held == [train[n % period] for n in range(9, 14)]
            forecasts[str(gear)] = dict(period=period, firstNine=train, held=held)
        positions = set(forecasts["1"]["firstNine"])
        assert len(cuts) == 1 and positions == set(range(9))
        # The finite continuation theorem transports each of these nine
        # sampled scripts to each common mechanical cut. Prompt stamps
        # distinguish all fourteen inputs on which a selector can depend.
        selectable_curves = len(positions) ** len({k[2] for k in seen if not k[0] and k[1]})
        reports.append(dict(
            cases=len(extra["cases"]), blanks=blank, commonMechanicalCuts=len(cuts),
            referenceReceipts=13, observer5Issues=41, observer12Issues=14,
            zeroPaidSides=zero, destinationsAtTwoTicks=two, settings=forecasts,
            selectableNinePositionCurves=selectable_curves,
        ))
    assert len(reports) == 2 and reports[0] == reports[1]
    return reports[0]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions")
    summary = json.dumps(check(), indent=2) + "\n"
    path = HERE / "readings.json"
    if args.record:
        path.write_text(summary)
    assert path.read_text() == summary
    print(summary, end="")
