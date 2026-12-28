"""Compare all projected launch bits and read twelve first arrivals in one trial."""

import argparse
import json
from itertools import permutations
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
PULSE = next(p for p in HERE.parents if p.name == "pulse_diamond")
sys.path.insert(0, str(PULSE))
from read import CUT, after_source, book, incidence, load, reachable  # noqa: E402

STATIONS = (312, 444, 564, 724)
ANCHORS = ((259, 1, 679), (381, 1, 683), (491, 2, 652), (641, 1, 633))


def event(row):
    return dict(home=row[0], entry=row[1], credit=row[2], ticket=list(row[4]))


def check_setting(setting, sites, raw, joint, singles):
    state = after_source(
        sites, book(raw["modes"]["location"]["runs"][str(setting)]["words"])
    )
    blank = book(singles[f"{setting}/blank"]["words"])
    rec, _, _, paid, got, actions, _ = incidence(state, blank)
    ind = {}
    for n, row in enumerate(rec):
        ind.setdefault(row[0], []).append(n)
    forecast = {h: bytearray(row) for h, row in blank.items()}
    issued = {}
    controls = {}
    for i, (h, anchor) in enumerate(zip(STATIONS, ANCHORS, strict=True)):
        previous = book(singles[f"{setting}/{h}/together"]["words"])
        assert previous.keys() == blank.keys()
        start = got[anchor]
        assert rec[start][0] == h
        launch = next(n for n in ind[h] if n > start and rec[n][3] < 3)
        issued[h] = event(rec[launch])
        t = rec[launch][4]
        later = reachable(got[t], actions[0])
        for home, old in previous.items():
            for j, (n, w) in enumerate(zip(ind[home], old, strict=True)):
                k = rec[n][4]
                # Derive whether this word carries the source directly from the
                # native forwarding rule, then compare the separate request run.
                carries = k == t or paid[k] in later
                assert (w & 7) == blank[home][j] and bool(w & 8) == carries
                forecast[home][j] |= int(carries) << (3 + i)

    arrivals = {}
    for enabled in (15, 14, 13, 11, 7, 0):
        trial = joint[f"{setting}/{enabled}"]
        words = book(trial["words"])
        assert words.keys() == blank.keys()
        assert trial["stops"] == singles[f"{setting}/blank"]["stops"]
        for h, row in words.items():
            assert row == bytes(w & ((enabled << 3) | 7) for w in forecast[h])
        arrivals[enabled] = {}
        for i, source in enumerate(STATIONS):
            flag = 1 << (i + 3)
            if not enabled & (1 << i):
                continue
            for home in STATIONS:
                if home == source:
                    continue
                row = words[home]
                n = next(
                    j
                    for j, w in zip(ind[home], row, strict=True)
                    if w & 7 >= 3 and w & flag
                )
                arrivals[enabled][source, home] = event(rec[n])
        if enabled != 15:
            assert all(arrivals[15][pair] == v for pair, v in arrivals[enabled].items())
        controls[enabled] = sum(len(row) for row in words.values())

    full = arrivals[15]
    previous = json.loads((HERE.parent / "records.json").read_bytes())
    for source, home in permutations(STATIONS, 2):
        ref = previous[f"{setting}/{source}/{home}"]
        assert all(v == ref["requestIssue"][k] for k, v in issued[source].items())
        assert all(v == ref["requestReceipt"][k] for k, v in full[source, home].items())
    vertices = (312, 444, 564)
    gaps = {}
    for j, h in enumerate(vertices):
        clockwise = full[vertices[j - 1], h]
        reverse = full[vertices[(j + 1) % 3], h]
        gaps[h] = clockwise["credit"] - reverse["credit"]
        if j == 0:
            assert clockwise == reverse
        else:
            assert clockwise["entry"] < reverse["entry"]
    assert gaps == {312: 0, 444: -3, 564: -1}
    # Outside 312 a second triangle has two literal co-arrivals. Its
    # signed difference is measurable entirely on one observer's clock.
    assert full[564, 444] == full[724, 444]
    assert full[444, 724] == full[564, 724]
    first, second = full[724, 564], full[444, 564]
    assert (first["entry"], first["credit"], first["ticket"]) == (
        3976,
        1987,
        [491, 2, 652],
    )
    assert (second["entry"], second["credit"], second["ticket"]) == (
        3978,
        1988,
        [643, 0, 662],
    )
    return dict(
        issues=issued,
        arrivals={f"{a}/{b}": v for (a, b), v in full.items()},
        signedCreditDifferences=gaps,
        secondTriangleCreditDifferences={
            444: 0,
            564: second["credit"] - first["credit"],
            724: 0,
        },
        nativeWordsChecked=controls,
    )


def run():
    raw = load(CUT / "nested_sources/books-202-1501.json.gz")
    sites = {int(h): row for h, row in raw["sites"].items()}
    joint = load(HERE / "signals.json.gz")
    singles = load(HERE.parent / "signals.json.gz")
    result = {m: check_setting(m, sites, raw, joint, singles) for m in (10, 11)}
    for key in ("issues", "arrivals", "signedCreditDifferences"):
        assert result[10][key] == result[11][key]
    return result


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        cli.error("enable assertions")
    data = json.dumps(run(), indent=2, sort_keys=True) + "\n"
    p = HERE / "readings.json"
    if args.record:
        p.write_text(data)
    assert p.read_text() == data
