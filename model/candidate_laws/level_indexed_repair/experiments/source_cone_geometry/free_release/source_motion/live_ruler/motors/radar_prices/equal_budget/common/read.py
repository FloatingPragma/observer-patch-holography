"""Read one directly measured bilateral work ruler across all funded timing programmes."""

from collections import Counter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
EQ = run_path(str(HERE.parent / "read.py"))
METER = EQ["METER"]
GET = EQ["GET"]
P = METER["P"]
WORK = EQ["door_work"]


def endpoint_histories(words, chart, tk):
    frames, halves, _ = P["streams"]([{"words": words}], chart, ())
    assert tk in halves
    result = {}
    local = Counter()
    for n, (s, k, incoming, _) in frames.items():
        local[s] += 1
        if k == tk:
            result[incoming] = words[str(s)][: 2 * local[s]]
    return result[False], result[True]


def main():
    data = GET(HERE / "books.json.gz")
    assert data["14"] == data["18"]
    box = data["14"]
    chart = box["roster"]
    members = box["members"]
    c, x, y, alt, z = members
    bank = GET(METER["LEGS"] / "books.json.gz")["14"]
    prior = bank["trials"]["C3"]
    h, case = next((k, v) for k, v in prior["continuation"].items() if int(k) != 12)
    witness = GET(METER["LEGS"] / "witness/books.json.gz")["14"]["trials"]["C3"]
    assert (
        prior["formation"] == witness["formation"]
        and prior["opening_bids"] == witness["opening_bids"]
    )
    assert case["stations"] == [x, y, z] and bank["sources"][1] == c
    assert bank["trials"]["blank"]["continuation"][h]["stations"][2] == alt
    cuts = GET(METER["LEGS"] / "cuts.json.gz")["14"]["C3"][h]
    actual_free = GET(HERE.parents[2] / "books.json.gz")["14"]["prices"]["C3"][h]
    separate = GET(HERE.parents[1] / "books.json.gz")["14"]["experiments"]
    refgross = refmarginal = refds = None
    nframes = 0
    expected = (382, 344, 363, 282, 192, 287, 285, 191, 191, 285)
    for prog, shots in box["prices"].items():
        relay = prog in ("one", "six")
        if prog == "flight":
            stages = ("first", "second")
            tk_list = ((0, x, y, 1), (0, y, z, 1))
            source = case["shots"]["flight"]
        else:
            stages = ("outward", "return")
            edge = (y, z) if relay else tuple((x, y, z)["XYZ".index(v)] for v in prog)
            source = (
                witness["continuation"][h]["observations"][prog]["shot"]
                if relay
                else case["shots"][prog]
            )
            pins = METER["R"]["PULSE"]["echo_tickets"](
                [{"words": source["words"]}], chart, edge
            )
            tk_list = [
                next(t for t in pins if t[1:3] == pair) for pair in (edge, edge[::-1])
            ]
        assert set(shots) == set(stages)
        for stage, tk in zip(stages, tk_list, strict=True):
            snap = shots[stage]
            nframes += 1
            if prog == "flight":
                native = actual_free["1" if stage == "first" else "2"]
                assert all(
                    snap[k] == native[k] for k in ("prefix", "bids", "motor_turns")
                )
            elif not relay and stage == "return":
                native = cuts[prog]
                assert (snap["prefix"], snap["bids"], snap["motor_turns"]) == (
                    native["words"],
                    native["bids"],
                    native["turns"],
                )
            elif not relay and prog in ("XY", "YZ"):
                native = separate[prog][prog]
                assert all(
                    snap[k] == native[k] for k in ("prefix", "bids", "motor_turns")
                )
            if relay:
                stored = witness["continuation"][h]["observations"][prog]["cuts"][stage]
                assert (snap["prefix"], snap["bids"], snap["motor_turns"]) == (
                    stored["words"],
                    stored["bids"],
                    stored["turns"],
                )
            else:
                assert all(
                    source["words"].get(s, "").startswith(raw)
                    for s, raw in snap["prefix"].items()
                )
            assert endpoint_histories(snap["prefix"], chart, tk) == endpoint_histories(
                source["words"], chart, tk
            )
            assert snap["bids"] == prior["opening_bids"] and all(
                str(v) not in snap["prefix"] for v in bank["sources"]
            )
            net = {
                "one": (1, 0, 0),
                "six": (1, 5, 0),
                "flight": (1, 0, 0),
                "XY": (6, 0, 0),
                "YX": (0, 6, 0),
                "YZ": (0, 6, 0),
                "ZY": (0, 0, 6),
            }[prog]
            assert [6 - n for n in net] == snap["pad"]
            for branch in snap["arms"].values():
                METER["retirement"](snap, branch, case, chart)
            prefix = WORK(snap["prefix"])
            gross = {k: prefix + WORK(b["book"]) for k, b in snap["arms"].items()}
            if refgross is None:
                refgross = gross
            assert gross == refgross
            assert [gross[k].total() for k in ("zero", *map(str, members))] == [
                401,
                4285,
                4309,
                4329,
                4462,
                4391,
            ]
            # Whole measured patch’s outgoing-door marginals, then actual bilateral prices.
            zero = WORK(snap["arms"]["zero"]["book"])
            marginal = {
                v: EQ["subtract"](WORK(snap["arms"][str(v)]["book"]), zero)
                for v in members
            }
            survey = METER["price"](snap, members, chart)
            ds = METER["LIVE"]["METER"]["calibration"](survey, members, chart)[96]
            if refmarginal is None:
                refmarginal = marginal
                refds = ds
            assert marginal == refmarginal and ds == refds
            assert (
                tuple(
                    ds[a, b] * 288
                    for i, a in enumerate(members)
                    for b in members[i + 1 :]
                )
                == expected
            )
    assert nframes == 14
    assert refds is not None
    print(
        "14 funded receipts, 5 buyers and zero control: every gross and marginal door count agrees"
    )
    print("Bilateral squared work lengths, in units of 1/288:")
    for i, a in enumerate(members):
        print(a % 1000000, [int(288 * refds[a, b]) for b in members[i + 1 :]])
    bounds = METER["LIVE"]["thresholds"]([refds[c, v] for v in (x, y, z)])
    assert bounds is not None
    print(
        "Equal-mean-inward-speed duration ratio lies in",
        tuple(float(v) for v in bounds),
    )

    return refds[x, y], refds[y, z], refds[c, x], refds[c, y], refds[c, z]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
