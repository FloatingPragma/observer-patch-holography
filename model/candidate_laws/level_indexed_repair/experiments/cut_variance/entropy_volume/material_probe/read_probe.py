"""Independent gross-count forecast and actual bilateral reading of every active probe."""

import argparse
from collections import Counter
from fractions import Fraction
import gzip
from itertools import combinations, product
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
BASE = HERE.parents[1]
sys.path.insert(0, str(BASE))
from verify import counts  # noqa: E402

MASKS = (2, 3, 6, 7, 10, 11, 14, 15)
SIGNS = [(-1) ** (m & 13).bit_count() for m in MASKS]


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def book(raw):
    return {int(h): bytes.fromhex(w) for h, w in raw.items()}


def after_source(sites, words):
    state = sites.copy()
    for h, raw in words.items():
        row = sites[h].copy()
        sends = [b & 7 for b in raw if (b & 7) < 3]
        for i, op in enumerate(sends):
            assert (row["hand"] + i) % 3 == op
        row["hand"] = (row["hand"] + len(sends)) % 3
        row["credit"] += len(raw) - len(sends)
        row["debit"] += len(sends)
        row["sent"] = [n + sends.count(k) for k, n in enumerate(row["sent"])]
        state[h] = row
    return state


def route(state, sink, funding, detailed=False):
    """Route one spare unit to termination, retaining the new hands for the next unit."""
    hand = {}
    gross = Counter()
    journal = {}
    for h in funding:
        while h != sink:
            op = hand.get(h, state[h]["hand"])
            hand[h] = (op + 1) % 3
            v = state[h]["near"][op]
            gross[h, op] += 1
            if detailed:
                journal.setdefault(h, bytearray()).append(op)
                if v != sink:
                    journal.setdefault(v, bytearray()).append(
                        3 + state[v]["priority"].index(h)
                    )
            h = v
    return gross, journal


def different(values):
    minus = Counter(v for v, s in zip(values, SIGNS) if s == -1)
    plus = Counter(v for v, s in zip(values, SIGNS) if s == 1)
    return plus != minus


def single_controls(states, sink, rim):
    local = 0
    joint = 0
    for h in rim:
        probes = [route(state, sink, [h], detailed=True)[1] for state in states]
        local += sum(different([bytes(r.get(v, b"")) for r in probes]) for v in rim)
        joint += int(
            different([tuple(bytes(r.get(v, b"")) for v in rim) for r in probes])
        )
    return dict(
        launchHomes=len(rim),
        localOrderedReaders=len(rim) ** 2,
        responsiveLocalReaders=local,
        responsivePooledLaunches=joint,
    )


def read_clock(raw, state, h):
    words = raw.get(h, b"")
    inc = sum((w & 7) >= 3 for w in words)
    return dict(start=state[h]["credit"], end=state[h]["credit"] + inc, elapsed=inc)


def transfers(raw, state, u, v):
    side = state[u]["near"].index(v)
    slot = 3 + state[v]["priority"].index(u)

    def dates(home, code):
        row = state[home]
        start = row["credit"] + row["debit"]
        credit = row["credit"]
        hits = []
        for i, w in enumerate(raw.get(home, b""), start + 1):
            credit += int((w & 7) >= 3)
            if (w & 7) == code:
                hits.append((i, credit, w >> 3))
        return hits

    left, right = dates(u, side), dates(v, slot)
    assert [r[2] for r in left] == [r[2] for r in right]
    return [
        [state[u]["sent"][side] + i, *issued[:2], *received[:2]]
        for i, (issued, received) in enumerate(zip(left, right), 1)
    ]


def compare(seed, tagged):
    parent = BASE if seed == 1500 else BASE / "nested_sources"
    archive = load(parent / f"books-202-{seed}.json.gz")
    sites = {int(h): r for h, r in archive["sites"].items()}
    sink = archive["sink"]
    original = [
        book(archive["modes"]["location"]["runs"][str(m)]["words"]) for m in MASKS
    ]
    states = [after_source(sites, b) for b in original]
    cut = json.loads((BASE / "shared/readings.json").read_bytes())["202/1500"][
        "location"
    ][8]
    rim = cut["insideHomes"] + cut["outsideHomes"]
    prior = {tuple(b.get(h, b"") for h in rim) for b in original}
    changed = [h for h in sites if len({s[h]["hand"] for s in states}) > 1]
    results = {}
    summary = dict(initialPerimeterClasses=len(prior), variableHands=sorted(changed))
    if seed == 1500:
        assert len(prior) == 1 and set(changed) == {0, 4, 6}
        summary["singleReleaseControls"] = single_controls(states, sink, rim)
        assert summary["singleReleaseControls"]["responsiveLocalReaders"] == 0
        assert summary["singleReleaseControls"]["responsivePooledLaunches"] == 0
    for name in ("probes", "paired"):
        data = load(HERE / f"{name}-{seed}.json.gz")
        for key in data[str(MASKS[0])]:
            funding = [26] * 11 + [144] * 10 if name == "paired" else [26] * int(key)
            samples = []
            for m, st in zip(MASKS, states):
                raw = data[str(m)][key]
                observed = counts(dict(words=raw), st, funding, sink)
                forecast, _ = route(st, sink, funding)
                assert observed == forecast
                b = book(raw)
                clocks = {str(h): read_clock(b, st, h) for h in (26, 45, 66)}
                sample = dict(
                    mask=m,
                    clocks=clocks,
                    door26to45=transfers(b, st, 26, 45),
                    door45to66=transfers(b, st, 45, 66),
                )
                if seed == 1500 and name == "paired":
                    # A separate complete history runs the same test with the passive source reporter.
                    for mode, rows in tagged.items():
                        tagged_words = book(rows[str(m)]["words"])
                        assert set(tagged_words) == set(b)
                        assert all(
                            bytes(v & 7 for v in tagged_words[h])
                            == bytes(v & 7 for v in words)
                            for h, words in b.items()
                        )
                        ca, cb = rows[str(m)]["ticket"]
                        assert ca[4] == cb[4] == [26, 0, 630]
                        assert (ca[1], cb[1], ca[5]) == (1886, 1909, cb[5])
                        clicked = bool(cb[5] & 24)
                        assert clicked == (mode == "truthful" and m == 11)
                        assert (clocks["45"]["elapsed"] == 29) == (m == 11)
                        assert (clocks["66"]["elapsed"] == 24) == (m == 11)
                        sample[mode + "TicketMarked"] = clicked
                samples.append(sample)
            series = [s["clocks"]["45"]["elapsed"] for s in samples]
            results[key] = dict(
                samples=samples,
                countsAt45=series,
                meanSlopeAt45=str(
                    Fraction(sum(s * r for s, r in zip(SIGNS, series)), 8)
                ),
            )
    if seed == 1500:
        assert results["11+10"]["countsAt45"] == [26, 26, 26, 27, 26, 29, 27, 30]
        assert results["5"]["countsAt45"] == [8] + [11] * 7
        assert all(not different(results[str(k)]["countsAt45"]) for k in range(1, 5))
    else:
        assert results["11+10"]["countsAt45"] == [27, 27, 30, 30, 27, 27, 30, 30]
        assert results["11+10"]["meanSlopeAt45"] == results["5"]["meanSlopeAt45"] == "0"
    return dict(summary=summary, tests=results)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Verification needs assertions.")
    for a, b in combinations((1, 4, 8), 2):
        for x, y in product((False, True), repeat=2):
            assert (
                sum(
                    s
                    for s, m in zip(SIGNS, MASKS)
                    if bool(m & a) == x and bool(m & b) == y
                )
                == 0
            )
    results = {
        str(seed): compare(
            seed, load(HERE / "tagged-paired.json.gz") if seed == 1500 else {}
        )
        for seed in (1500, 1501)
    }
    path = HERE / "readings.json"
    if args.record:
        path.write_text(json.dumps(results, separators=(",", ":")) + "\n")
    else:
        assert results == json.loads(path.read_text())
    for seed, run in results.items():
        print(seed, run["summary"])
        for key in ("5", "11+10"):
            print(key, run["tests"][key]["countsAt45"])


if __name__ == "__main__":
    main()
