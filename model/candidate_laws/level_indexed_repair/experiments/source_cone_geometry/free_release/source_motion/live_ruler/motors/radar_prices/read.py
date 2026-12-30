"""Compare the actual echo's local endpoint histories and contemporaneous bilateral price."""

from collections import defaultdict
from fractions import Fraction as F
from math import sqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
METER = run_path(str(HERE.parent / "read.py"))
LEGS = METER["LEGS"]
P = METER["P"]
GET = METER["GET"]


def endpoints(shot, chart, edge, formation):
    rows = [{"words": shot["words"]}]
    frames, pairs, _ = P["streams"](rows, chart, edge)
    key = (0, *edge, 1)
    result = {}
    local = defaultdict(int)
    for n, (s, tk, inc, _) in frames.items():
        local[s] += 1
        if tk == key:
            result[inc] = (
                formation.get(str(s), ""),
                shot["words"][str(s)][: 2 * local[s]],
            )
            assert pairs[key]["receive" if inc else "send"][0] == n
    return result[False], result[True]


def check():
    data = GET(HERE / "books.json.gz")
    mounted = GET(HERE.parent / "books.json.gz")
    original = GET(LEGS / "books.json.gz")
    replace = GET(LEGS / "witness/books.json.gz")
    assert data["14"] == data["18"]
    box = data["14"]
    chart = box["roster"]
    prior = original["14"]["trials"]["C3"]
    rep = replace["14"]["trials"]["C3"]
    h, case = next((h, c) for h, c in prior["continuation"].items() if int(h) != 12)
    assert (
        prior["formation"] == rep["formation"]
        and prior["opening_bids"] == rep["opening_bids"]
    )
    x, y, z = case["stations"]
    formation = prior["formation"]
    flight = case["shots"]["flight"]
    arms = rep["continuation"][h]["observations"]
    assert {lab for lab, d in arms.items() if "return" in d["cuts"]} == {"one", "six"}
    for relay in ("one", "six"):
        echo = arms[relay]["cuts"]["return"]
        assert echo["bids"] == prior["opening_bids"] and all(
            str(s) not in echo["words"] for s in original["14"]["sources"]
        )
        assert echo["turns"] == ([5, 5, 5] if relay == "six" else [10, 10, 10])
    expected = {
        "flight": {"XY": (232, 139, 137, 236), "YZ": (236, 143, 138, 236)},
        "one": {"XY": (232, 139, 137, 236), "YZ": (236, 143, 138, 236)},
        "six": {"XY": (232, 139, 137, 236), "YZ": (241, 147, 143, 239)},
        "XY": {"XY": (233, 142, 141, 240)},
        "YZ": {"YZ": (243, 149, 143, 241)},
    }
    prices = {}
    for lab, stages in box["experiments"].items():
        assert stages.keys() == expected[lab].keys()
        for label, snap in stages.items():
            edge = (x, y) if label == "XY" else (y, z)
            stage = "1" if label == "XY" else "2"
            if lab in arms:
                target = arms[lab]["cuts"]["receipt" if label == "XY" else "outward"]
                assert (snap["prefix"], snap["motor_turns"], snap["bids"]) == (
                    target["words"],
                    target["turns"],
                    target["bids"],
                )
                oldshot = arms[lab]["shot"]
            else:
                oldshot = case["shots"][lab]
                assert all(
                    oldshot["words"].get(s, "").startswith(raw)
                    for s, raw in snap["prefix"].items()
                )
                tickets = METER["R"]["PULSE"]["echo_tickets"](
                    [{"words": oldshot["words"]}], chart, edge
                )
                assert (0, *edge, 1) in tickets and len(tickets) == 2
            assert snap["bids"] == prior["opening_bids"] and all(
                str(s) not in snap["prefix"] for s in original["14"]["sources"]
            )
            current = endpoints({"words": snap["prefix"]}, chart, edge, formation)
            assert current == endpoints(oldshot, chart, edge, formation)
            equal = tuple(
                a == b
                for a, b in zip(
                    current, endpoints(flight, chart, edge, formation), strict=True
                )
            )
            assert equal == ((False, True) if lab == "YZ" else (True, True))
            for branch in snap["arms"].values():
                METER["retirement"](snap, branch, case, chart)
            if lab == "flight":
                reference = mounted["14"]["prices"]["C3"][h][stage]
                assert all(
                    reference["arms"][name] == value
                    for name, value in snap["arms"].items()
                )
            frame = METER["price"](snap, edge, chart)
            meter = METER["LIVE"]["METER"]

            def counts(book):
                return meter["counts"](book, chart, edge, frame["local"])

            quiet = counts(frame["blank"])
            marginal = []
            for caller in edge:
                paid = counts(frame["columns"]["96"][str(caller)])
                marginal.extend(paid[str(s)] - quiet[str(s)] for s in edge)
            assert tuple(marginal) == expected[lab][label]
            a, b, c, d = marginal
            course = meter["calibration"](frame, edge, chart)[96][edge]
            assert course == F(a - b - c + d, 288)
            prices[lab, label] = course
            print(
                lab,
                label,
                "marginal payments",
                marginal,
                "squared work length",
                str(course * 288) + "/288",
                "matching flight endpoint histories",
                equal,
            )
    for lab, label in (("six", "YZ"), ("XY", "XY")):
        ratio = prices[lab, label] / prices["flight", label]
        assert ratio == (F(190, 191) if label == "YZ" else F(190, 192))
        print(
            label,
            "speed ratio if each copy uses its own work length at the common transit",
            sqrt(ratio),
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
