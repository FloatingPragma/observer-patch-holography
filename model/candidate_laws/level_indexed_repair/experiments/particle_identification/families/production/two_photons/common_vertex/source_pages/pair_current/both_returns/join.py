"""Join the purchased catcher response, unmarked source and shared-analyzer books."""

from collections import Counter
from itertools import combinations_with_replacement
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "read.py"))


def signed_directions(words, chart):
    result = {}
    for home, raw in words.items():
        doors, payers = chart[home]
        result[home] = tuple(
            doors[b % 8] if b % 8 < 3 else -payers[b % 8 - 3]
            for b in bytes.fromhex(raw)
        )
    return result


def join():
    ring = R["ARCHIVE"]
    sites = R["SITES"]
    vertex = R["G"]["VERTEX"]
    controls = R["G"]["load"](R["BASE"] / "controls.json.gz")
    analyzer = R["G"]["load"](R["BASE"] / "shared_analyzer/releases.json.gz")
    meter = vertex["signed"]["effective_meter"](sites[:12])
    assert (meter[8], meter[9]) == (1, -1)
    assert vertex["assays"](ring["blank"], sites, ring["chart"]) == ()
    held = R["load"]("held.json.gz")
    expected = {key for key, c in analyzer["cases"].items() if c["ends"] == [2, 3]}
    assert len(held) == 20 and set(held) == expected
    counts = Counter()
    pairs = list(combinations_with_replacement(range(6), 2))
    for key in held:
        opening, axis = map(int, key.split("/"))
        old = analyzer["cases"][key]
        source = ring["pairs"][opening][pairs.index((axis, axis + 3))]
        scientific = {str(sites[int(i)]): w for i, w in source.items()}
        assert scientific == old["science"]
        event = controls[key][0]
        assert vertex["assays"](event["assays"], sites, ring["chart"]) == (2, 3)

        # Both signs encounter every drive at one physical inlet. A blank
        # funded at a catcher reproduces the complete downstream response.
        for drive, trial in old["responses"].items():
            shots = trial["shots"]
            for shot, idx in zip(shots, (2, 3), strict=True):
                assert shot["release"] == analyzer["dark"][drive]["two"][idx]
            a = str(R["A"])
            assert shots[0]["release"][a] == shots[1]["release"][a]
        counts["sign-blind drive pairs"] += len(old["responses"])

        for priority in ("0", "1"):
            panel = held[key][priority]
            chart = panel["chart"]
            joined = panel["cases"]["recorded/together"]
            books = signed_directions(joined["source"]["words"], chart)
            standard = signed_directions(scientific, ring["chart"])
            assert (books == standard) == (priority == "0")
            counts["matched source", priority] += books == standard
            paired = R["P"]["difference"](
                joined["final"]["words"], joined["driven"]["words"]
            )
            pair_book = signed_directions(paired, chart)
            trial = old["responses"]["in"]
            drive = R["P"]["difference"](
                joined["driven"]["words"], joined["source"]["words"]
            )
            assert signed_directions(drive, chart) == signed_directions(
                trial["drive"], analyzer["chart"]
            )
            for order, shot in zip(("left", "right"), trial["shots"], strict=True):
                c = panel["cases"]["recorded/" + order]
                one = R["P"]["difference"](c["final"]["words"], c["driven"]["words"])
                one_book = signed_directions(one, chart)
                assert one_book == signed_directions(shot["release"], analyzer["chart"])
                counts["matched single release", priority] += 1
                for u in (R["A"], R["D"]):
                    assert one_book[str(u)] == pair_book[str(u)]
                assert str(R["X"]) in pair_book and str(R["X"]) not in one_book
    assert counts == {
        "sign-blind drive pairs": 60,
        ("matched source", "0"): 20,
        ("matched source", "1"): 0,
        ("matched single release", "0"): 40,
        ("matched single release", "1"): 40,
    }
    print(
        "All 20 original source histories match. All 20 reversed-priority histories differ."
    )
    print(
        "Independent six-catcher probes identify the +1/-1 calibrated pair on all 20 original cuts."
    )
    print(
        "All 40 one-output inward routes match at each priority. All 60 drive/encounter pairs have the same analyzer response for either work sign."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    join()
