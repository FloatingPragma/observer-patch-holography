"""Compare priced native cuts against the independent gravity flight and its clocks."""

from copy import deepcopy
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
FREE = HERE.parents[3] / "transverse_survey/reciprocal_beams/boundary_range/free_return"
LAB = runpy.run_path(str(FREE / "read.py"))
NAMES = {0, 7, 13, 26, 47}
MARKS = {
    (0, 1932),
    (0, 1933),
    (0, 1934),
    (7, 1928),
    (13, 1974),
    (13, 1975),
    (13, 1976),
    (26, 1966),
    (26, 1967),
    (26, 1968),
    (47, 1908),
    (47, 1909),
}
SUB = {(0, 1933), (47, 1908), (13, 1974), (13, 1975), (13, 1976)}


def priced(panel, stations, ready, all_sites, live):
    assert set(map(int, panel)) == set(stations)
    first = {}
    for j in stations:
        row = panel[str(j)]
        local = ready[j]
        assert (row["credit"], row["entry"]) == (
            local["credit"],
            local["credit"] + local["debit"],
        )
        hand = local["hand"]
        prev = all_sites[j]
        attempts = row["attempts"]
        steps = (
            [(0, True), (0, False), (1, True)] if j in live else [(0, False), (1, True)]
        )
        assert [(g, ok) for g, ok, _ in attempts] == steps
        directions = []
        for g, ok, words in attempts:
            if not ok:
                assert words == {}
                continue
            v = prev["near"][hand]
            assert v in all_sites and set(words) == {str(j), str(v)}
            issue, receipt = (bytes.fromhex(words[str(z)]) for z in (j, v))
            assert len(issue) == len(receipt) == 1
            send, recv = issue[0], receipt[0]
            assert (
                (send & 7) == hand
                and (recv & 7) == 3 + all_sites[v]["priority"].index(j)
                and send >> 3 == recv >> 3
            )
            directions.append((v, send >> 3, words))
            hand = (hand + 1) % 3
        first[j] = directions[0]
    return first


def main():
    data = LAB["load"](HERE / "books.json.gz")
    assert (data["seed"], data["placement"], data["grant"]) == (1503, 11, 36)
    flights = LAB["load"](FREE / "held-books.json.gz")["1503/11"]["flights"]
    reader = LAB["Reader"](LAB["site_books"](1503, 11))
    for raw in flights[:35]:
        reader.read(raw, 47)
    start = deepcopy(reader.sites)
    ready = deepcopy(start)
    path, legs = reader.read(flights[35], 47)
    quiet = priced(data["quiet"], NAMES, start, start, set())
    direct = priced(data["direct13"], NAMES, start, start, {13})
    assert direct[13] == quiet[13]
    events = {row["step"]: row for row in data["events"]}
    observations = {}
    source_shadows = {}
    direct_matches = []
    for idx, (ticket, issue, recv) in enumerate(legs, 1):
        j = issue[0]
        hand = ready[j]["hand"]
        v = ready[j]["near"][hand]
        assert path[idx - 1 : idx + 1] == [j, v]
        key = (v, recv[2]) if recv else None
        row = events.get(idx)
        assert bool(row) == (key in MARKS)
        if row:
            assert (row["ticket"], row["issue"], row["receive"]) == (
                list(ticket),
                list(issue),
                list(recv),
            )
            assert (row["shadow"] is not None) == (key in SUB)
            if key in SUB:
                abs0 = priced(row["shadow"]["prior"], (j, v), ready, start, {j})
                abslocal = priced(row["shadow"]["direct"], (j, v), ready, start, {j, v})
                assert abs0[v] == abslocal[v] and abs0[j] == abslocal[j]
        assert ready[j]["hand"] == ticket[1]
        ready[j]["hand"] = (hand + 1) % 3
        ready[j]["debit"] += 1
        assert issue == (j, ready[j]["credit"] + ready[j]["debit"], ready[j]["credit"])
        if recv:
            ready[v]["credit"] += 1
            assert recv == (
                v,
                ready[v]["credit"] + ready[v]["debit"],
                ready[v]["credit"],
            )
        if row:
            fresh = priced(row["panel"], NAMES | {j}, ready, start, {v})
            next_ticket, next_issue, next_recv = legs[idx]
            assert (
                next_issue[0] == v
                and next_issue[2] == recv[2]
                and next_ticket[1] == ready[v]["hand"]
            )
            target = fresh[v]
            assert next_recv and target[0] == next_recv[0]
            observations[key] = (idx, j, target[0])
            if v == 13 and direct[13][0] == target[0]:
                assert (
                    row["panel"]["13"]["attempts"] == data["direct13"]["13"]["attempts"]
                )
                direct_matches.append(key)
            if key in SUB:
                assert abslocal[v] == target
                assert (
                    row["shadow"]["direct"][str(v)]["attempts"]
                    == row["panel"][str(v)]["attempts"]
                )
                source_shadows[key] = (
                    j,
                    target[0],
                    row["panel"][str(v)]["credit"],
                    row["shadow"]["direct"][str(v)]["credit"],
                )
    assert set(observations) == MARKS and set(source_shadows) == SUB
    assert (
        observations[13, 1974][1:] == (26, 4)
        and observations[13, 1975][1:] == (4, 24)
        and observations[13, 1976][1:] == (24, 26)
    )
    assert observations[26, 1967][1] == 13 and observations[0, 1933][1:] == (7, 3)
    assert direct_matches == [(13, 1974)]
    assert start[13]["credit"] == 1967 and observations[13, 1974][0] == 2108
    print(
        f"Pregrant target 13: credit {start[13]['credit']}, next payee {direct[13][0]}, first-task price 1 vs 0 under the local deposit. Same payee on actual receipt {direct_matches[0][1]}."
    )
    for key, (j, target, live, held) in source_shadows.items():
        print(
            f"Receiver {key[0]} on {live}, payer {j}, next task to {target}: price 0 and same two-ended challenge bytes after local substitution at receiver credit {held}."
        )
    print(
        "All twelve original arrivals had one free task at the arriving surplus and a one-grant first-task price at every other tested station. At all five bypasses, the held source retained one free task and the real payer had none."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
