"""Compare one-step sign reversal with a held two-step return on archived paid flights."""

import gzip
import json
from math import sqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent
FLIGHTS = (
    HERE.parents[3]
    / "experiments/particle_identification/photon/polarization"
    / "flight_analyser/complementary/oblique"
)
MASKS = (1, 2, 4, 8, 14, 13, 11, 7)
POLES = (3, 12, 5, 10, 9, 6)  # Opposite Z, X and Y filters in order.


def load_archives():
    with gzip.open(FLIGHTS / "books.json.gz", "rt") as handle:
        books = json.load(handle)
    layouts = json.loads((FLIGHTS.parent / "layouts.json").read_text())
    catchers = {key: setup["routes"][0][1][-1] for key, setup in layouts.items()}
    return books, catchers


def read_vote(books, catchers, key, preparation, pole):
    trials = books["flights"][key]
    catcher = str(catchers[key])
    words = bytes.fromhex(trials[f"{preparation}/{pole}/1"]["books"][catcher])
    blank = bytes.fromhex(trials[f"{preparation}/{pole}/0"]["books"][catcher])
    incoming = [word for word in words if word % 8 >= 3]
    assert len(incoming) == 2 and blank == bytes(incoming[:1])
    reference, incident = (word >> 3 for word in incoming)
    assert (reference, incident) == (pole, preparation)
    vote = 2 * (reference & incident).bit_count() > incident.bit_count()
    return vote, incoming[1]


def read_panel(books, catchers, key, other):
    one, two, full = {}, {}, {}
    for source in MASKS:
        for pole in POLES:
            address = f"{source}/{pole}"
            row = books["commands"][key][f"{source}/half/{pole}"]
            _, start_word = read_vote(books, catchers, key, source, 3)
            assert row[:3] == [catchers[key], 2, start_word]
            intermediate = row[3]
            one[source, pole], middle_word = read_vote(
                books, catchers, other, intermediate, pole
            )
            repeat = books["doubled"][key][address]
            assert repeat[:3] == [catchers[other], 2, middle_word]
            assert (
                repeat[3] == books["commands"][other][f"{intermediate}/half/{pole}"][3]
            )
            two[source, pole], _ = read_vote(books, catchers, key, repeat[3], pole)

            # Independently reconstruct a working sign reversal from two complete
            # 'complement' commands, using their separately archived fresh flights.
            first = books["commands"][key][f"{source}/complement/{pole}"]
            assert first[:3] == row[:3] and first[3] == repeat[3]
            second = books["commands"][other][f"{first[3]}/complement/{pole}"]
            assert second[:3] == [
                catchers[other],
                2,
                read_vote(books, catchers, other, first[3], 3)[1],
            ]
            full[source, pole] = second[3]
    flips, changes = [], []
    restored_marks = {s for s in MASKS if all(full[full[s, p], p] == s for p in POLES)}
    for pole in POLES:
        pool = [s for s in MASKS if read_vote(books, catchers, key, s, pole)[0]]
        assert len(pool) == 4
        if pole in (9, 6):
            flips.append(sum(one[s, pole] for s in pool))
        else:
            changes.append(sum(not two[s, pole] for s in pool))
        for source in MASKS:
            # This composition exactly reverses X and Z and preserves Y.
            sign = read_vote(books, catchers, key, source, pole)[0]
            new_sign = read_vote(books, catchers, key, full[source, pole], pole)[0]
            assert new_sign == (sign if pole in (9, 6) else not sign)
    assert flips == [0, 0] and changes == [2, 2, 2, 2] and restored_marks == set(MASKS)
    print(
        f"{key}: one-step Y stay 0/4 on each pole; two-step linear change "
        "2/4 on each pole. Two full commands flip Z and X, preserve Y, "
        "and repeat to identity on all 8 opening marks."
    )
    return flips[0], changes[0], len(pool), len(restored_marks)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Keep assertions enabled.")
    books, catchers = load_archives()
    assert set(catchers) == {
        f"{level}/{flight}" for level in (1, 202) for flight in (22, 152)
    }
    deck = json.loads((HERE / "replay.json").read_text())
    assert (deck["id"], deck["rows"]) == ("weak-flip-repeat", ["OW-01"])
    for panel in sorted(catchers):
        level, flight = panel.split("/")
        other = level + ("/22" if flight == "152" else "/152")
        stays, changes, size, restored = read_panel(books, catchers, panel, other)
        expected = [
            [f"{stays}/{size}", "2"],
            [f"{changes}/{size}", "4"],
            [str(restored), str(len(catchers))],
            ["+1, −1", f"{100 * (5 - sqrt(17)) / 8:.2f}%"],
        ]
        assert [
            [v["value"] for v in frame["values"]] for frame in deck["frames"]
        ] == expected
