"""Audit the common-setting triads and exact cyclic obstruction from receipts."""

import argparse
from collections import Counter, defaultdict
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
CHARGE = HERE.parents[3] / "experiments/particle_identification/charge"
PANEL = runpy.run_path(str(CHARGE / "transfer/check.py"))


def traffic(books, roster):
    paid, heard = Counter(), Counter()
    for name, raw in books.items():
        u = int(name)
        doors, peers = roster[name]
        for word in bytes.fromhex(raw):
            assert word < 6
            if word < 3:
                v = doors[word]
                # In this paid chart the omitted physical collectors retain
                # their debtor's entry and supply no recipient book.
                if v // 2 % 257 != 139:
                    paid[u, v] += 1
            else:
                heard[peers[word - 3], u] += 1
    assert paid == heard
    return paid


def audit():
    cal = PANEL["book"](CHARGE / "books.json.gz")
    q, offsets = PANEL["calibrate"](cal)
    data = PANEL["book"](HERE / "books.json.gz")
    rows = data["rows"]
    results = []
    for priority, roster in enumerate(data["rosters"]):
        catalogue = defaultdict(list)
        doors_at = {}
        donors = sorted(set(offsets) - set(q))
        for u in donors:
            assert roster[str(u)] == cal["rosters"][priority][str(u)]
            doors = roster[str(u)][0]
            assert len(set(doors)) == 3
            grounded = []
            for h, v in enumerate(doors):
                for occ in (0, 1):
                    before, paid, after, end, back = rows[f"{priority}/{u}/{h}/{occ}"]
                    assert paid["grants"] == [u]
                    ledger = traffic(paid["books"], roster)
                    assert ledger == Counter({(u, v): 1}) if occ else not ledger
                    for w, challenge in zip(doors, back, strict=True):
                        # The first funded receipt at U is from this neighbour
                        # even when U can later send it onward.
                        assert challenge["grants"] == [w, w]
                        peerwords = bytes.fromhex(challenge["books"][str(w)])
                        assert peerwords[0] == roster[str(w)][0].index(u)
                        assert traffic(challenge["books"], roster)[w, u] >= 1
                    initial = PANEL["panel"](before, roster, Counter(), Counter())
                    final = PANEL["panel"](after, roster, ledger, Counter({v: occ}))
                    assert initial == {u: (occ, h)}
                    assert final == {u: (1, (h + occ) % 3)}
                    for n, probe in enumerate(end, start=1):
                        assert probe["grants"] == [v] * n
                        sent = traffic(probe["books"], roster)
                        if occ or n == 2:
                            words = bytes.fromhex(probe["books"][str(v)])
                            assert roster[str(v)][0][words[0]] == u and sent[v, u] >= 1
                        else:
                            assert not probe["books"]
                    if not occ:
                        # The quiet blank after one external grant makes no
                        # payment. Its complete local lab reading fixes (1,h).
                        assert paid["books"] == {}
                        grounded.append(final[u])
                assert (offsets[u][h] - offsets[u][(h + 1) % 3]) % 3 == q.get(v, 0)
            assert grounded == [(1, 0), (1, 1), (1, 2)]
            lift = tuple({0: 0, 1: 1, 2: -1}[q.get(v, 0)] for v in doors)
            assert sum(lift) % 3 == 0
            catalogue[tuple(sorted(lift))].append(u)
            doors_at[str(u)] = [doors, list(lift)]
        populations = {str(k): len(v) for k, v in sorted(catalogue.items())}
        assert populations == {"(-1, -1, -1)": 4, "(-1, 0, 1)": 42, "(1, 1, 1)": 3}
        assert len(rows) == 2 * len(donors) * 3 * 2
        results.append(
            dict(
                preparations=len(rows) // 2,
                triads=populations,
                positiveExample=doors_at["32676887"],
                negativeExample=doors_at["32670721"],
                mixedExample=doors_at["32674305"],
            )
        )
    assert results[0] == results[1]
    return results[0]


def replay_card(readings):
    triads = readings["triads"]
    gains = readings["positiveExample"][1]
    return dict(
        label="Check the three doors against one real charge meter",
        substrate="On the Level 202 contact chart, face all three neighbours toward the relay. Compare the same occupied issue to two vacant references differing by one ready door.",
        observer="Relay 32676887 and its three payees. Across the full survey 49 relays have a signed neighbour.",
        clock="Each payer records its own first debit. Each recipient records its first credit and then, on a separate copy, its first purchased return.",
        reading="Every payment from 32676887 gives the same positive ternary increment. Three differences on the same three real reference readings have to add to zero. Even a nonlinear real scale cannot give one nonzero gain to every positive step.",
        values=[
            dict(
                label="Ternary increments around 32676887",
                value=", ".join(f"{v:+}" for v in gains),
            ),
            dict(
                label="Relays with three positive / three negative / mixed increments",
                value=" / ".join(
                    str(triads[k]) for k in ("(1, 1, 1)", "(-1, -1, -1)", "(-1, 0, 1)")
                ),
            ),
            dict(
                label="Preparations per intake priority",
                value=str(readings["preparations"]),
            ),
        ],
        evidence="door_cycle/README.md",
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--record", action="store_true")
    if not __debug__:
        parser.error("Enable assertions.")
    readings = audit()
    record = parser.parse_args().record
    for name, payload in (
        ("readings.json", readings),
        ("card.json", replay_card(readings)),
    ):
        raw = json.dumps(payload, indent=2) + "\n"
        destination = HERE / name
        if record and not destination.exists():
            with destination.open("x") as file:
                file.write(raw)
        assert destination.read_text() == raw
    print(readings)
