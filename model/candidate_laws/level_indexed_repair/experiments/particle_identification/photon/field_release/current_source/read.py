"""Independently score the two switching circuits, optical receipts and seam instruments."""

from collections import Counter
from itertools import product
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
FIELD = runpy.run_path(str(HERE.parent / "read.py"))
load, tickets, face = [FIELD[k] for k in ("load", "tickets", "face_read")]
SEAM = (2038, 2037)
CENTRAL = ((2040, 2019), (2047, 2044))
ADJACENT = ((2022, 2017), (1992, 1999))


def local_readout(cut, sites, rosters):
    # Each fork pays from a single challenged rim site. Keep the entire new
    # two-ended record, allowing even the outside recipients' new answers.
    for u in sites:
        fresh = tickets(cut["doorReports"][str(u)], rosters)
        assert sum(n for (v, _), n in fresh.items() if v == u) == 2
        assert all(
            sender == u or (sender, receiver) in ((1996, 1619), (1619, 1628))
            for sender, receiver in fresh
        )
    return [(cut["history"].get(str(u), ""), cut["doorReports"][str(u)]) for u in sites]


def main():
    new, old = load(HERE / "books.json.gz"), load(HERE.parent / "books.json.gz")
    r, faces, rows = new["rosters"], new["faces"], new["cases"]
    assert faces == old["faces"] and len(rows) == 12
    zone = sorted({*SEAM, *r[str(SEAM[0])], *r[str(SEAM[1])]})
    assert zone == [1994, 2033, 2035, 2037, 2038, 2042]
    assert not set(zone) & {
        u for edges in (CENTRAL, ADJACENT) for e in edges for u in e
    }
    for source in ("flight", "local", "dark"):
        reference = old["runs"]["1/" + ("blank" if source == "dark" else source)][0][
            "history"
        ]
        expected = [(3, 4), (5, 2), (5, 2)][("flight", "local", "dark").index(source)]
        baseline = rows[f"{source}/0/0"]
        for c, a in product((0, 1), repeat=2):
            cuts = rows[f"{source}/{c}/{a}"]
            assert len(cuts) == 3
            driven = Counter([CENTRAL[c], ADJACENT[a]])
            initial = dict(reference)
            assert not set(reference) & {str(u) for edge in driven for u in edge}
            for u, v in driven:
                initial[str(u)] = bytes([r[str(u)].index(v)]).hex()
                initial[str(v)] = bytes([3 + sorted(r[str(v)]).index(u)]).hex()
            assert cuts[0]["history"] == initial
            active = tickets(initial, r)
            assert active[417, 160] == int(source != "dark")
            assert active[1940, 2035] == int(source == "flight")
            assert active.total() == 2 + {"flight": 16, "local": 1, "dark": 0}[source]
            for credit, cut in enumerate(cuts):
                assert local_readout(cut, zone, r) == local_readout(
                    baseline[credit], zone, r
                )
                assert cut["history"].get("1996", "") == baseline[credit][
                    "history"
                ].get("1996", "")
                if credit:
                    payer = (1619, 2009)[credit - 1]
                    active[payer, 1996] += 1
                    assert (
                        cut["history"]["1996"]
                        == bytes(
                            3 + sorted(r["1996"]).index(u)
                            for u in (1619, 2009)[:credit]
                        ).hex()
                    )
                assert tickets(cut["history"], r) == active
                values = tuple(face(f, cut, r) for f in faces)
                assert values == (expected[0] - c, expected[1] - a)
                # A real seam-transfer challenge is sensitive to the long flight.
                check = tickets(cut["doorReports"]["2038"], r)
                assert check[SEAM] == int(source != "flight")
        print(
            source,
            [(expected[0] - c, expected[1] - a) for c, a in product((0, 1), repeat=2)],
        )
    for c, a, n in product((0, 1), (0, 1), range(3)):
        assert local_readout(rows[f"local/{c}/{a}"][n], zone, r) == local_readout(
            rows[f"dark/{c}/{a}"][n], zone, r
        )
    # The four required curl readings for equal face scales span two units.
    offsets = [a - c for c, a in product((0, 1), repeat=2)]
    assert max(offsets) - min(offsets) == 2
    assert sorted(offsets) == [-1, 0, 0, 1]
    print(
        "36 clock cuts; 360 bilateral face probes; six seam neighbourhood histories and their paid challenges matched."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    main()
