"""Read every time-matched single emission on three prespecified, incomparable shutters."""

import argparse
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[4]))
from read import CUT, MATERIAL, after_source, book, incidence, load, reachable  # noqa:E402

APERTURES = (312, 444, 724)
CONTROL = (45, 0, 646)


def record():
    source = load(CUT / "nested_sources/books-202-1501.json.gz")
    sites = {int(h): s for h, s in source["sites"].items()}
    singles = load(HERE.parent / "signals.json.gz")
    baseline = load(MATERIAL / "paired-1501.json.gz")
    witness = json.loads((HERE.parents[2] / "records.json").read_text())["10-11"][
        "commonSpatialCuts"
    ]["witnesses"]["balanced"]
    apertures = [tuple(t) for t in witness["cut"]]
    prepared = {}
    dates = {}
    for m in (10, 11):
        state = after_source(
            sites, book(source["modes"]["location"]["runs"][str(m)]["words"])
        )
        plain = book(baseline[str(m)]["11+10"])
        rec, _, _, paid, got, actions, _ = incidence(state, plain)
        dates[m] = {t: [rec[paid[t]][:3], rec[got[t]][:3]] for t in paid if t[0] == 434}
        indices = {}
        for i, r in enumerate(rec):
            if r[0] in APERTURES:
                indices.setdefault(r[0], []).append(i)
        for cut, h, fs in zip(apertures, APERTURES, witness["cutDates"], strict=True):
            assert (
                list(rec[paid[cut]][:3]) == fs[0] and list(rec[got[cut]][:3]) == fs[1]
            )
            assert rec[got[cut]][0] == h
            future = reachable(got[cut], actions[0])
            assert all(got[t] not in future for t in apertures if t != cut)
        prepared[m] = state, plain, rec, paid, got, actions, indices
    assert dates[10].keys() == dates[11].keys()
    rays = [t for t in sorted(dates[10]) if dates[10][t] == dates[11][t]]
    out = {}
    for m in (10, 11):
        state, plain, rec, paid, got, actions, indices = prepared[m]
        for t in [None, *rays]:
            side, ordinal = t[1:] if t else (-1, -1)
            words = book(singles[f"{m}/{side}/{ordinal}"])
            assert plain.keys() == words.keys()
            assert all(
                bytes(w & 7 for w in r) == bytes(w & 7 for w in plain[h])
                for h, r in words.items()
            )
            origin = reachable(got[t], actions[0]) if t else set()

            def payload(n):
                h, e, c, op, key, _ = rec[n]
                flag = words[h][e - state[h]["debit"] - state[h]["credit"] - 1] >> 3
                assert flag == int(key == t or paid[key] in origin)
                return flag

            if t:
                assert payload(paid[t]) == payload(got[t]) == 1
            assert payload(got[CONTROL]) == int(t is not None)
            shutters = {}
            for h, cut in zip(APERTURES, apertures, strict=True):
                node = got[cut]
                cut_hit = payload(node)
                positives = [
                    i for i in indices[h] if i <= node and rec[i][3] >= 3 and payload(i)
                ]
                first = None
                if positives:
                    r = rec[positives[0]]
                    first = [r[1], r[2], list(r[4])]
                later = [
                    i for i in indices[h] if i > node and rec[i][3] >= 3 and payload(i)
                ]
                shutters[h] = dict(
                    shutter=cut_hit,
                    firstByShutter=first,
                    laterMarkedReceipts=len(later),
                )
            out[f"{m}/{side}/{ordinal}"] = shutters
    joint = load(HERE.parent / "pulse_intervals/joint.json.gz")
    selected = [(434, 0, n) for n in (688, 689, 690)] + [
        (434, 1, n) for n in (688, 689)
    ]
    joint_out = {}
    for m in (10, 11):
        state, _, rec, paid, got, _, indices = prepared[m]
        for mode in ("joint", "reverse", "source"):
            rows = book(joint[f"{m}/{mode}"])
            ranks = [2, 1, 0, 4, 3] if mode == "reverse" else list(range(5))
            measured = {}
            for h, cut in zip(APERTURES, apertures, strict=True):
                base = state[h]["credit"] + state[h]["debit"]
                value = rows[h][rec[got[cut]][1] - base - 1] >> 3
                if mode != "source":
                    expected = sum(
                        out[f"{m}/{t[1]}/{t[2]}"][h]["shutter"] << bit
                        for t, bit in zip(selected, ranks, strict=True)
                    )
                    assert value == expected
                else:
                    expected = sum(
                        out[f"{m}/1/{n}"][h]["shutter"] << i
                        for i, n in enumerate((688, 689))
                    )
                    assert value & 3 == expected
                measured[h] = value
            joint_out[f"{m}/{mode}"] = measured
    # The source reporter is home 434's distinct, positively recorded action.
    # Both exact cut receipts at 312 carry it with both same-door marks.
    assert joint_out["10/source"][312] == (8 | 3)
    assert joint_out["11/source"][312] == (16 | 3)
    assert joint_out["10/joint"][444] == 27 and joint_out["11/joint"][444] == 11
    matrices = {}
    for t in rays:
        readings = [out[f"{m}/{t[1]}/{t[2]}"] for m in (10, 11)]
        matrices[str(t)] = dict(
            endpoints=dates[10][t],
            shutter=[[r[h]["shutter"] for h in APERTURES] for r in readings],
            cumulative=[
                [int(r[h]["firstByShutter"] is not None) for h in APERTURES]
                for r in readings
            ],
        )
    changes = [
        (t, h)
        for t in rays
        for j, h in enumerate(APERTURES)
        if matrices[str(t)]["shutter"][0][j] != matrices[str(t)]["shutter"][1][j]
    ]
    assert all(v["shutter"] == v["cumulative"] for v in matrices.values())
    assert changes == [((434, 1, 689), 444)]
    totals = [
        [sum(matrices[str(t)]["shutter"][i][j] for t in rays) for j in range(3)]
        for i in (0, 1)
    ]
    assert totals == [[6, 5, 4], [6, 4, 4]]
    return dict(
        order=list(APERTURES),
        jointPayloads=joint_out,
        perAperture=totals,
        shutters=witness["cutDates"],
        matched=matrices,
        rejected={
            str(t): [dates[10][t], dates[11][t]] for t in dates[10] if t not in rays
        },
        individualReadings=out,
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--record", action="store_true")
    args = ap.parse_args()
    if not __debug__:
        ap.error("run with assertions enabled")
    text = json.dumps(record(), indent=2, sort_keys=True) + "\n"
    p = HERE / "records.json"
    if args.record:
        p.write_text(text)
    else:
        assert p.read_text() == text
