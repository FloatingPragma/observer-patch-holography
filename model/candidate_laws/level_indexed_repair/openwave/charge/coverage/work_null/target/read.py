"""Read both halves of every switch payment and independently price the reporter."""

import argparse
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
JOINT = HERE.parents[4] / "experiments/particle_identification/joint"
RELAY = JOINT / "target_sign/transport"
original = runpy.run_path(str(RELAY / "read.py"))
read_books, U, S, T, P = (original[k] for k in ("read_books", "U", "S", "T", "P"))
PARK = 32670723
PROGRAMS = ("--", "S-", "T-", "SS", "ST", "TS", "TT", "SST", "TSS")


def read(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def recipients(frame, roster, payer):
    books, contacts = read_books(frame, roster)
    word = books.get(payer, [])
    assert all(direction == "out" for direction, _, _ in word)
    assert sum(contacts.values()) == len(word)
    return [receiver for _, receiver, _ in word]


def prices(panel, roster):
    out = {}
    for site in (S, T, U):
        pr = panel[str(site)]
        destinations = recipients(pr["words"], roster, site)
        assert pr["cost"] == 1 and len(destinations) == pr["free"] + 1
        doors = roster[str(site)][0]
        start = doors.index(destinations[0])
        assert destinations == [
            doors[(start + i) % 3] for i in range(len(destinations))
        ]
        out[site] = pr["free"]
    return out


def sides(frame, roster, site):
    destinations = recipients(frame, roster, site)
    doors = roster[str(site)][0]
    i = doors.index(U)
    assert destinations == [doors[(i + 1) % 3], doors[(i + 2) % 3]]
    assert not {S, T, U}.intersection(destinations)


def assess(panel, shot, roster, field, change):
    for site, align in zip((S, T), panel["align"], strict=True):
        sides(align, roster, site)
    start = prices(panel["prices"], roster)
    assert start == prices(shot["final"]["work"], roster) and start[U] == 0
    readings, refunds, received = {}, {}, {}
    assert set(panel["cases"]) == set(PROGRAMS) | ({"SSS"} if change == 1 else set())
    for program, arm in panel["cases"].items():
        available = start.copy()
        history = []
        for name, slot in zip(program.ljust(3, "-"), arm["slots"], strict=True):
            site = {"S": S, "T": T}.get(name)
            if site is None:
                assert slot["trial"] is None
            if site is not None and available[site]:
                status, words = slot["trial"]
                assert status == 0 and recipients(words, roster, site) == [U]
                sides(slot["sides"], roster, site)
                assert slot["grant"] == site
                history.append(site)
                available[site] -= 1
                available[U] += 1
            else:
                assert site is None or slot["trial"] == [8, {}]
                assert slot["sides"] == {} and slot["grant"] == PARK
        assert prices(arm["before"], roster) == available
        who = recipients(arm["output"], roster, U)
        expected = ([T, P, S] if field else [S, T, P])[: len(history)]
        assert who == expected and len(who) == available[U] and arm["stop"] == 8
        available[U] = 0
        for site in who:
            if site in (S, T):
                available[site] += 1
        assert prices(arm["final"], roster) == available
        marker = recipients(arm["marker"], roster, P)
        assert (
            len(marker) == 3
            and set(marker) == set(roster[str(P)][0])
            and marker.count(U) == 1
        )
        readings[program] = len(who)
        refunds[program] = who
        received[program] = history
    cases = panel["cases"]
    assert all(cases["ST"][k] == cases["TS"][k] for k in ("before", "output", "final"))
    assert received["ST"] == list(reversed(received["TS"]))
    assert all(
        cases["SST"][k] == cases["TSS"][k] for k in ("before", "output", "final")
    )
    assert received["SST"] == list(reversed(received["TSS"]))
    assert readings["SST"] == start[S] + start[T]
    assert readings["--"] == 0
    mixed = readings["ST"] - readings["S-"] - readings["T-"]
    diag = [readings["SS"] - 2 * readings["S-"], readings["TT"] - 2 * readings["T-"]]
    contrast = readings["SS"] + readings["TT"] - 2 * readings["ST"]
    assert mixed == 0 and contrast == sum(diag)
    return dict(
        freeAtST=[start[S], start[T]],
        atU=readings,
        ownSecond=diag,
        mixedSecond=mixed,
        contrast=contrast,
        fundedSingles=sum(bool(received[k]) for k in ("S-", "T-")),
        sameDonorRefunds=sum(
            bool(received[k]) and received[k] == refunds[k] for k in ("S-", "T-")
        ),
    )


def analyze():
    new = read(HERE / "books.json.gz")
    source = read(RELAY / "books.json.gz")
    old = read(JOINT / "recurring_charge/books.json.gz")
    assert len(new) == 12
    rows = {}
    for priority in (0, 1):
        (roster,) = [
            p["roster"]
            for p in old["panels"]
            if p["priority"] == priority and not p["gap"]
        ]
        for change in (-1, 0, 1):
            for field in (0, 1):
                key = f"{change}/{field}"
                shot = source[f"{priority}/live/{change}"]["shots"][field]
                result = assess(new[f"{priority}/{key}"], shot, roster, field, change)
                if priority:
                    assert result == rows[key]
                else:
                    rows[key] = result
    assert [rows[f"{s}/0"]["contrast"] for s in (-1, 0, 1)] == [0, -1, -2]
    assert [rows[f"{s}/1"]["contrast"] for s in (-1, 0, 1)] == [-1, -2, -1]
    assert [rows[f"{s}/0"]["atU"]["SST"] for s in (-1, 0, 1)] == [0, 1, 2]
    assert [rows[f"{s}/1"]["atU"]["SST"] for s in (-1, 0, 1)] == [1, 2, 3]
    totals = {
        key: sum(row[key] for row in rows.values())
        for key in ("fundedSingles", "sameDonorRefunds")
    }
    assert totals == {"fundedSingles": 8, "sameDonorRefunds": 3}
    # Independent of the numerical values assigned to 0, 1, 2, 3 tasks.
    # Read the coefficients of the quadratic held prediction from the books.
    relation = {"SS": 1, "ST": 2, "S-": -2, "T-": -1, "--": 1, "SST": -1}
    for field, expected in ((0, [1, -2, 1, 0]), (1, [1, -3, 3, -1])):
        counts = rows[f"1/{field}"]["atU"]
        actual = [
            sum(c for word, c in relation.items() if counts[word] == k)
            for k in range(4)
        ]
        assert actual == expected
    parked = rows["1/0"]["atU"]
    assert [parked[key] for key in ("--", "S-", "SS")] == [0, 1, 1]
    assert [parked[key] for key in ("--", "S-", "SS", "SSS")] == [0, 1, 1, 1]
    assert [rows["1/1"]["atU"][key] for key in ("--", "S-", "SS", "SSS")] == [
        0,
        1,
        2,
        2,
    ]
    return dict(
        programs=sum(len(p["cases"]) for p in new.values()), **totals, panels=rows
    )


def card(result):
    rows = result["panels"]

    def series(field, key):
        return ", ".join(
            str(
                rows[f"{x}/{field}"]["atU"]["SST"]
                if key == "held"
                else rows[f"{x}/{field}"][key]
            )
            for x in (-1, 0, 1)
        )

    return dict(
        label="Switch the paying outlet and spend again at the same target",
        substrate="On a Level 202 relay, give 32676884 and 32676880 independently gated returns to 32676887. Double one gate or try both orders. A final pilot pays the target once.",
        observer="32676887 and its two paying neighbours",
        clock="Begin after the target's original payout. Count incoming switch payments and affordable outgoing tasks before the closing receipt from 32676882.",
        reading="Three gate attempts recover the transported sign on both arms. The target can spend every accepted return. Five of six doubled-source comparisons violate the nonnegative contrast required for electric charging work.",
        values=[
            dict(
                label="Affordable tasks, negative / reference / positive, incident grant parked",
                value=series(0, "held"),
            ),
            dict(
                label="Affordable tasks with the extra incident payment",
                value=series(1, "held"),
            ),
            dict(
                label="Three-work contrasts, parked / incident",
                value=series(0, "contrast") + " / " + series(1, "contrast"),
            ),
        ],
        evidence="work_null/target/README.md",
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--record", action="store_true")
    if not __debug__:
        parser.error("Enable assertions")
    result = analyze()
    record = parser.parse_args().record
    for name, data in (("readings.json", result), ("card.json", card(result))):
        raw = json.dumps(data, indent=2) + "\n"
        path = HERE / name
        if record:
            with path.open("x") as stream:
                stream.write(raw)
        assert path.read_text() == raw
    print(
        result["programs"],
        "programs checked. Three of eight funded single gates return to the same donor.",
    )
