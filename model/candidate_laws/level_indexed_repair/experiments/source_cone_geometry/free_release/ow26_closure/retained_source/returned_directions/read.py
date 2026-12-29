"""Reconstruct the returned directional readings using bilateral, locally dated jobs."""

from collections import Counter
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
REC = HERE.parent / "shell_balance/marker_flights/bearings/detector/reciprocity"
read = run_path(str(REC / "read.py"))
route, ordered = read["route"], read["OLD"]["ordered"]


def home(peer):
    return 2 * int(peer[0]) + peer[1]


def main():
    data = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    roster, rows = data["roster"], data["rows"]
    b, c = data["sources"]
    origins = sorted(map(int, rows["blank"]["tests"]))
    emitter = origins[1]
    assert origins[0] == 0 and set(rows) == {
        "B3",
        "C3",
        "blank",
        "B3 direct",
        "C3 direct",
    }
    charts = {}
    incoming = {}

    def bid(h, quoted):
        n, words = quoted
        _, _, marks = ordered(words, roster)
        ((sender, receiver, ordinal),) = marks
        assert sender == h and ordinal == 1 and n in (0, 1, 2)
        return n, receiver

    def prices(quoted):
        return tuple(bid(h, item)[0] for h, item in zip((b, c), quoted, strict=True))

    for arm, row in rows.items():
        preparation, _, setup = ordered(row["setup"], roster)
        initial = prices(row["prices"])
        assert initial == (
            (1, 2)
            if arm.startswith("B3")
            else (2, 1)
            if arm.startswith("C3")
            else (2, 2)
        )
        if arm in data["placements"]:
            donor, stores = data["placements"][arm]
            balance = Counter({donor: 3})
            for src, dst, _ in setup:
                balance[dst] += 1
                balance[src] -= 1
            assert balance == Counter(stores) and len(set(stores)) == 3
        else:
            assert not setup
        for origin in origins:
            test = row["tests"][str(origin)]
            aperture, pilot = test["aperture"], test["pilot"]
            doors = roster[str(aperture)]["doors"]
            phase = int(arm == ("B3" if origin == 0 else "C3"))
            predicted = doors[phase]
            assert (origin == 0 and aperture == 7 and pilot == 4) or (
                origin == emitter and doors == [pilot, c, origin]
            )
            assert {b, c}.isdisjoint(roster[str(pilot)]["doors"])
            assert bid(aperture, test["forecast"]) == (1, predicted)
            path = route(origin, test["flight"], roster)
            assert path[:21] == charts.setdefault(origin, path[:21])
            circuit = path[:10]
            assert len(set(circuit)) == 10 and path[:21] == [
                *circuit,
                origin,
                *circuit[:0:-1],
                origin,
            ]
            assert {aperture, b, c}.isdisjoint(circuit)
            assert path[20:23] == [origin, aperture, predicted]
            core, _, _ = ordered(test["core"], roster)
            assert aperture not in core
            assert [(a, b) for a, b, _ in core[origin]] == [
                (origin, circuit[1]),
                (circuit[-1], origin),
                (origin, circuit[-1]),
                (circuit[1], origin),
            ]
            before = preparation.get(aperture, [])
            assert sum(t[1] == aperture for t in before) == phase
            assert sum(t[0] == aperture for t in before) == phase
            totals = {}
            for apparatus, scans in (
                ("mount", test["mount"]),
                ("incoming", test["incoming"]),
            ):
                for setting, shot in scans.items():
                    at = (
                        int(setting)
                        if apparatus == "mount"
                        else int(setting == "early")
                    )
                    local, _, marks = ordered(shot["words"], roster)
                    counts = Counter((a, b) for a, b, _ in marks)
                    assert totals.setdefault(apparatus, counts) == counts
                    gate = local[aperture]
                    ray = (origin, aperture, 1)
                    k = gate.index(ray)
                    assert marks[ray] == 16
                    if apparatus == "mount":
                        assert all(e[0] == aperture for e in gate[:k])
                    assert sum(a == aperture for a, _, _ in gate[:k]) == at
                    assert sum(d == aperture for _, d, _ in gate[:k]) == (
                        at if apparatus == "incoming" else 0
                    )
                    turn = gate[k + 1]
                    assert (
                        turn[:2] == (aperture, doors[(phase + at) % 3])
                        and marks[turn] == 16
                    )
                    credit = phase + sum(t[1] == aperture for t in gate[: k + 1])
                    wrapped, emitted = shot["signal"]
                    assert (
                        list(map(int, wrapped[:2])) == [origin, aperture]
                        and wrapped[5] == credit
                    )
                    assert list(map(int, emitted[:2])) == list(turn[:2])
                    arriving, afterward = (
                        prices(shot["at_issue"]),
                        prices(shot["after_detect"]),
                    )
                    expected_shift = int(
                        c in [v for _, v, _ in gate[:k] if v != aperture]
                    )
                    assert arriving == (initial[0], initial[1] - expected_shift)
                    assert afterward == (arriving[0], arriving[1] - int(turn[1] == c))
                    if apparatus == "incoming":
                        assert [t[:2] for t in gate[:k]] == (
                            [(pilot, aperture), (aperture, predicted)] if at else []
                        )
                        book = shot["journal"]
                        assert book[0]["kind"] == "opening" and all(
                            e["owner"] == book[0]["owner"] for e in book
                        )
                        assert home(book[0]["owner"]) == aperture
                        assert [e["kind"] for e in book[1:]] == [
                            "credit",
                            "debit",
                        ] * credit
                        assert [home(e["peer"]) for e in book[-2:]] == [origin, turn[1]]
                        assert [e["packetLabels"] for e in book[-2:]] == [16, 16]
                        assert [e["clock"]["credit"] for e in book] == [
                            0,
                            *[i for i in range(1, credit + 1) for _ in range(2)],
                        ]
                        incoming[arm, origin, setting] = book
            print(
                f"{arm:9} {str(origin)[-8:]:>8} → {str(aperture)[-8:]:>8}   credit {phase + 1}   exit {str(predicted)[-8:]:>8}   opening bids {initial}   settled bids {prices(test['free_final'])}"
            )
    paid = incoming["B3", 0, "late"]
    assert paid == incoming["blank", 0, "early"] == incoming["B3 direct", 0, "early"]
    assert [e["latestForeignCredit"] for e in paid if e["kind"] == "credit"] == [0, 2]
    other, no = incoming["C3", emitter, "late"], incoming["blank", emitter, "early"]
    assert len(other) == len(no) == 5 and [
        i for i in range(5) if other[i] != no[i]
    ] == [1]
    assert (
        home(other[1]["peer"]) == c
        and home(no[1]["peer"]) == rows["blank"]["tests"][str(emitter)]["pilot"]
    )
    print(
        "Full five-entry match at 7. At the other aperture only the first receipt distinguishes the paid source from its blank pilot."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
