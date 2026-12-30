"""How many meetings can the first buyers alone, or a mark-free panel, certify?"""

from collections import Counter, defaultdict
from pathlib import Path
from runpy import run_path
import json
import sys

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "read.py"))
X, D, FEED = R["X"], R["D"], R["RFEED"]
OTHER = R["SITES"][4]
NATIVE = R["load"]("other_openings.json.gz")


def first_two_are_receipts(word):
    tickets = bytes.fromhex(word)
    return len(tickets) >= 2 and all(ticket % 8 >= 3 for ticket in tickets[:2])


def reports(c):
    books = c["final"]["words"]
    pages = c["final"]["pages"]
    return tuple((books.get(str(u), ""), tuple(pages.get(str(u), ()))) for u in (X, D))


def without_ink(width):
    run = run_path(str(HERE / "acquire.py"))["run"]
    count = 0
    for key, reference in NATIVE.items():
        opening, axis = map(int, key.split("/"))
        blank = run(width, opening, axis, held=True, paired_only=True, unlabelled=True)
        blank = json.loads(json.dumps(blank))
        for priority in ("0", "1"):
            assert blank[priority]["chart"] == reference[priority]["chart"]
            for code, c in blank[priority]["cases"].items():
                for cut in ("source", "driven", "final"):
                    labelled = reference[priority]["cases"][code][cut]["words"]
                    assert c[cut]["pages"] == {}
                    assert c[cut]["words"] == R["P"]["bare"](labelled)
                count += 1
    assert count == 696
    print(
        f"Width {width}: all 696 source, driven and final books reproduce with the ink disabled."
    )


def compare(priority, source):
    groups = defaultdict(list)
    controls = Counter()
    signatures = {}
    for key, options in source.items():
        axis = int(key.split("/")[1])
        for mode, code in R["SOURCE_MODES"].items():
            pages = options["4/" + code]
            actual = mode == "recorded" and R["P"]["pair"]["meeting"](pages, axis)
            both_stops = "8" in pages and "9" in pages
            target = actual and both_stops
            bits = tuple(
                first_two_are_receipts(pages.get(str(i), [""])[0]) for i in (3, 4)
            )
            # A ring starts with at least one unit. Two receipts with no payment
            # between them force a three-unit overlap at this observer.
            assert not any(bits) or actual
            controls["exposures"] += 1
            controls["meetings"] += actual
            controls["at our stops"] += target
            controls["right feeder alone"] += bits[0]
            controls["either witness"] += any(bits)

            if key in NATIVE:
                arm = NATIVE[key][str(priority)]
                c = arm["cases"][mode + "/together"]
                panel = reports(c)
                side_received = R["received"](
                    R["P"]["bare"](c["final"]["words"]), arm["chart"], X, 33360921
                )
                assert side_received == both_stops
                for station, bit in zip((FEED, OTHER), bits, strict=True):
                    assert (
                        first_two_are_receipts(
                            c["final"]["words"].get(str(station), "")
                        )
                        == bit
                    )
                if both_stops:
                    groups[panel].append((key, mode, target))
                signatures[key, mode] = panel
                two_dated = panel[0][1] == (R["LFEED"], 2) and panel[1][1] == (FEED, 2)
                labelled = panel[0][1] == (R["LFEED"], 1) and panel[1][1] == (FEED, 2)
                assert (two_dated or (labelled and bits[0])) == target
                controls["right and side"] += bits[0] and side_received
            else:
                # Verified in read.py: a sole redemption follows a frozen route
                # that avoids X. Source chronology has already been examined.
                assert not both_stops
                side_received = False
            assert (side_received and any(bits)) == target

    # A positive selection on either of the following full two-buyer signatures
    # can be consistent for everyone with that signature or for nobody in it.
    positive = {k: v for k, v in groups.items() if any(t for _, _, t in v)}
    assert len(positive) == 2
    good = [v for v in positive.values() if all(t for _, _, t in v)]
    mixed = [v for v in positive.values() if not all(t for _, _, t in v)]
    assert len(good) == len(mixed) == 1
    assert len(good[0]) == 10 and sum(t for _, _, t in mixed[0]) == 10
    assert [(k, m) for k, m, t in mixed[0] if not t] == [("8/2", "staggered_R")]
    assert signatures["17/2", "recorded"] == signatures["8/2", "staggered_R"]
    assert ("17/2", "recorded", True) in mixed[0]
    assert controls == {
        "exposures": 6561,
        "meetings": 210,
        "at our stops": 20,
        "right feeder alone": 54,
        "either witness": 63,
        "right and side": 19,
    }
    # Fresh local grants and a guide can carry positive side reports without
    # a source encounter. The corresponding source witnesses stay silent.
    reference = R["load"]("books.json.gz")[str(priority)]
    for mode in ("recorded", "fresh", "unmarked"):
        c = reference["cases"][mode + "/together"]
        witnesses = [
            first_two_are_receipts(c["final"]["words"].get(str(u), ""))
            for u in (FEED, OTHER)
        ]
        assert any(witnesses) == (mode != "fresh")
        assert R["received"](
            R["P"]["bare"](c["final"]["words"]), reference["chart"], X, 33360921
        )
    print(
        f"Priority {priority}: 20/20 selected meetings, 0/6351 false meeting reports, 0/190 other meetings selected."
    )
    print(
        f"Identical buyer books in genuine 17/2 and successive 8/2: {signatures['17/2', 'recorded']!r}"
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    if (
        len(sys.argv) == 3
        and sys.argv[1] == "--without-ink"
        and sys.argv[2] in ("8", "10")
    ):
        without_ink(int(sys.argv[2]))
    elif len(sys.argv) == 1:
        R["complete"](NATIVE)
        for priority, source in enumerate(R["SOURCES"]):
            compare(priority, source)
    else:
        raise SystemExit("Use no arguments, or --without-ink 8 or 10.")
