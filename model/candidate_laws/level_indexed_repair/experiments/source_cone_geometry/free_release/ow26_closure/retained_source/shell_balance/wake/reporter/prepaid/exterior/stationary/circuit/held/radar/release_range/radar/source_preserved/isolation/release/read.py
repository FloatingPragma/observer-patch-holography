"""Reconstruct the tagged job, its funding and every measured work range."""

from collections import Counter
from fractions import Fraction as F
from itertools import pairwise
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
RADAR = run_path(str(HERE.parents[2] / "read.py"))
RULER = run_path(str(HERE.parents[3] / "read.py"))
DOSE = 96


def counted(marks):
    return Counter((u, v, mark) for (u, v, _), mark in marks.items())


def contacts(words, chart):
    return counted(RADAR["ordered"](words, chart)[2])


def unmark(words):
    return {
        h: bytes(w & ~(8 << 3) for w in bytes.fromhex(t)).hex()
        for h, t in words.items()
    }


def quote(row, home, chart):
    offers = row[str(home)]
    cost = RADAR["parent"]["price"](home, offers, chart)
    confirm = contacts(offers[-1], chart)
    ((payer, receiver, _),) = confirm
    assert payer == home
    return cost, receiver


def trace(key, row, names, chart, calibration):
    n, setting = key.split("/")
    n = int(n)
    enrolled = setting == "enrolled"
    b, c, s, r, y, z = [names[v] for v in ("B", "C", "S", "R", "Y", "Z")]
    prior = calibration[f"restored/{n}"]
    assert row["preparation"] == prior["payments"]
    assert [row["opening_bids"][str(v)] for v in (b, c)] == prior["after"]
    assert row["opening"][str(z)][0] == 1
    assert row["opening"][str(s)] == [0, 0]
    assert row["opening"][str(r)] == [n - 1, n - 1]
    launch_cost, launch_to = quote(row["opening_bids"], s, chart)
    relay_cost, relay_to = quote(row["opening_bids"], r, chart)
    assert launch_cost == relay_cost == 1
    assert relay_to == (c if n == 1 else y)
    assert (launch_to == r) == enrolled

    flight = row["free"]
    assert len(flight["bids"]) == 3
    assert quote(flight["bids"][0], s, chart) == (0, launch_to)
    assert [quote(cut, b, chart)[0] for cut in flight["bids"]] == [2, 2, 2]
    assert [quote(cut, c, chart)[0] for cut in flight["bids"]] == [2 - n, 1, 0]
    legs = []
    tagged = []
    clock = {int(h): dates[0] for h, dates in row["opening"].items()}
    dates = {}
    for words, quiet, plain in zip(
        flight["halves"], row["without_grant"], row["without_mark"], strict=True
    ):
        local, _, marks = RADAR["ordered"](words, chart)
        events = counted(marks)
        for h, journal in local.items():
            if h not in clock:
                continue
            for edge in journal:
                if edge[1] == h:
                    clock[h] += 1
                if marks[edge] & 8:
                    dates[h, edge[0], edge[1]] = clock[h]
        overhead = contacts(quiet, chart)
        # Erasing only the new tracking bit reproduces every entry in every journal.
        assert unmark(words) == plain
        assert all(not mark & 8 for _, _, mark in overhead)
        assert (
            Counter({e: count for e, count in events.items() if not e[2] & 8})
            == overhead
        )
        born = Counter({e: count for e, count in events.items() if e[2] & 8})
        if born:
            assert born.total() == 1
            ((u, v, mark),) = born
            legs.append((u, v))
            tagged.append(born)
    assert len(legs) == 2 and legs[0] == (s, launch_to) and legs[1][0] == launch_to
    if not enrolled:
        assert flight["surveys"] == [] and "selected" not in row
        return legs
    assert legs[1] == (r, relay_to)
    assert dates[s, s, r] == 0 and dates[r, s, r] == dates[r, r, relay_to] == n
    assert dates[relay_to, r, relay_to] == (2 if n == 1 else 1)
    # Once its one-grant bid is measured R has exactly one resident before release.
    # No additional service or incoming unit precedes R's single tagged payout.
    r_tapes = [RADAR["ordered"](w, chart)[0].get(r, []) for w in flight["halves"]]
    assert [t for half in r_tapes for t in half] == [(s, r, 1), (r, relay_to, 1)]
    assert [quote(cut, r, chart)[0] for cut in flight["bids"]] == [1, 0, 1]
    assert [contacts(f, chart) for f in row["selected"]] == tagged
    assert quote(row["selected_bids"], b, chart)[0] == 2
    assert quote(row["selected_bids"], c, chart)[0] == 0

    positions = [s, r, relay_to]
    buyers = [c, s, r, y]
    assert len(flight["surveys"]) == 3
    measured = [RULER["calibration"](a, buyers, chart)[DOSE] for a in flight["surveys"]]
    assert measured[0] == measured[1] == measured[2]
    radial = tuple(D[u, c] for u, D in zip(positions, measured, strict=True))
    expected = (
        (F(143, 144), F(191, 288), F(0))
        if n == 1
        else (F(71, 72), F(21, 32), F(281, 288))
    )
    assert radial == expected
    signs = tuple("outward" if t > a else "inward" for a, t in pairwise(radial))
    print(
        f"{n} at C: S→R→{'C' if n == 1 else 'Y'}; squared work radii {radial}; {signs}."
    )
    return legs


def main():
    data = RADAR["load"](HERE / "books.json.gz")
    archived = RADAR["load"](HERE.parent / "books.json.gz")
    assert set(data) == {"14", "18"} and data["14"] == data["18"]
    for width, sample in data.items():
        names, chart, rows = sample["homes"], sample["roster"], sample["rows"]
        assert all(
            archived["homes"][k] == v
            for k, v in names.items()
            if k in archived["homes"]
        )
        assert set(rows) == {
            f"{n}/{guide}" for guide in ("enrolled", "bypass") for n in (1, 2)
        }
        print("Collar", width)
        paths = {
            k: trace(k, row, names, chart, archived["rows"]) for k, row in rows.items()
        }
        assert paths["1/bypass"] == paths["2/bypass"]
        assert paths["1/enrolled"][1] != paths["2/enrolled"][1]
    print(
        "Both widths, all no-grant, unmarked, bypass, selected-service and bid controls passed."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
