"""Compare motor/arrival order after exchanging the two outer intake priorities at Z."""

from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PHASE = run_path(str(HERE.parent / "phases.py"))
R = PHASE["R"]


def corrected(panel, arm):
    # The recorded raw slots at Z follow the deliberately reversed lab reader.
    # Formation/preparation and all other receivers retain their original roster.
    h, case = next(iter(panel["trials"][arm]["continuation"].items()))
    z = str(case["stations"][2])
    chart = panel["roster"].copy()
    old = chart[z]
    assert old["incoming"][1] == case["stations"][1]
    chart[z] = {**old, "incoming": old["incoming"][::-1]}
    return {**panel, "roster": chart}, h


def outward(panel, arm, h):
    run = panel["trials"][arm]
    case = run["continuation"][h]
    x, y, z = case["stations"]
    motor = case["motors"][2]
    shot = case["shots"]["YZ"]
    rows = [{"words": shot["words"]}]
    edge = (y, z)
    chart = panel["roster"]
    frames, pairs, _ = R["PREFIX"]["streams"](rows, chart, edge)
    direct = R["PULSE"]["echo_tickets"](rows, chart, edge)
    (out,) = [key for key in direct if key[1:3] == edge]
    issue = pairs[out]["send"][0]
    arrival = pairs[out]["receive"][0]
    prefix = sum(n <= issue and s == y for n, (s, _, _, _) in frames.items())
    local = shot["words"][str(y)][: 2 * prefix]
    previous = sum(
        n < arrival and s == z and received and tk[1] == motor
        for n, (s, tk, received, _) in frames.items()
    )
    following = sum(
        n > arrival and s == z and received and tk[1] == motor
        for n, (s, tk, received, _) in frames.items()
    )
    assert following > 0
    return (run["formation"].get(str(y), ""), local), previous


def separate(panel, oldcuts, adj, arm):
    changed, h = corrected(adj["panel"], arm)
    before, after = outward(panel, arm, h), outward(changed, arm, h)
    assert (
        before[0]
        == after[0]
        == (("0d08", "0c0c0c09") if arm == "C3" else ("", "05050500"))
    )
    assert before[1] == 4 and after[1] == 3
    # Thus Z4 < old arrival and new arrival < Z4. Equal issue phases and an
    # unchanged transit would identify the arrivals, violating strict order.
    ref = panel["trials"][arm]
    now = changed["trials"][arm]
    assert (now["formation"], now["opening_bids"]) == (
        ref["formation"],
        ref["opening_bids"],
    )
    case = now["continuation"][h]
    mot = case["motors"]
    stations = case["stations"]
    assert mot == ref["continuation"][h]["motors"]
    for label, shot in case["shots"].items():
        assert shot["bids"] == now["opening_bids"]
        assert all(not shot["words"].get(str(v)) for v in changed["sources"])
        if label != "idle":
            assert (
                shot["done"]
                and adj["cuts"][arm][h][label]["bids"] == now["opening_bids"]
            )
    initial = adj["cuts"][arm][h]["flight"]
    new_science = R["science"](initial, changed["roster"], mot)
    assert new_science == R["science"](oldcuts[arm][h]["flight"], panel["roster"], mot)
    assert R["M"]["flight"](int(h), new_science, changed["roster"]) == stations
    _, _, bins = R["graph"](
        case["shots"]["flight"], changed["roster"], stations, mot, "flight"
    )
    assert bins["flight"] == [3, 2, 3]
    assert PHASE["tag_matches"](changed, arm, h) == PHASE["tag_matches"](panel, arm, h)
    forms, eq, (top, parents, dates), _ = PHASE["joined"](changed, adj["cuts"], arm, h)
    candidates = (
        [
            "5/32 -43/64 1/8 1/8 193/64 201/64 211/64 201/64 275/64 53/16 265/64 211/64 331/64 203/64 53/16",
            "1/4 -7/16 1/8 1/8 49/16 51/16 55/16 51/16 71/16 7/2 67/16 55/16 85/16 53/16 7/2",
        ]
        if arm == "C3"
        else [
            "5/16 -7/16 1/8 1/8 25/8 13/4 7/2 13/4 97/16 65/16 17/4 7/2 23/4 11/4 7/2"
        ]
    )
    for index, s in enumerate(candidates):
        fit = (F(1), *map(F, s.split()))

        def dot(f):
            return sum(a * b for a, b in zip(f, fit, strict=True))

        assert all(dot(f) > 0 for f in forms) and all(dot(f) == 0 for f in eq)
        R["PREFIX"]["R"]["extend_dates"](
            top, parents, {n: dot(f) for n, f in dates.items()}
        )
        first = fit[6] - fit[5]
        assert first == F(1, 8)
        if arm == "C3":
            assert (fit[7] - fit[6]) / first == (F(5, 4), F(2))[index]
    print(
        arm,
        "same Y radar emission record;",
        before[1],
        "vs",
        after[1],
        "Z motor receipts before its arrival. The unchanged two flight tickets survive.",
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    get = R["M"]["load"]
    old = get(HERE.parent / "books.json.gz")
    cuts = get(HERE.parent / "cuts.json.gz")
    new = get(HERE / "books.json.gz")
    assert old["14"] == old["18"] and new["14"] == new["18"]
    for width, panel in old.items():
        for arm in ("blank", "direct", "C3"):
            separate(panel, cuts[width], new[width], arm)
