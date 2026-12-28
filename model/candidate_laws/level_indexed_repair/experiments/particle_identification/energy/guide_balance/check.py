"""Pair native tickets and infer each donor's terminal direction from local tapes."""

from collections import Counter, defaultdict
from graphlib import TopologicalSorter
import gzip
from itertools import combinations, product
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
APERTURE = {
    int(h): geometry
    for h, geometry in json.loads((HERE / "aperture.json").read_text()).items()
}


def chart(u):
    return APERTURE[u][0]


def priorities(u):
    return APERTURE[u][1]


def follow(row, receiver):
    """No simulator order, trajectory, source label or terminal assignment is supplied."""
    issues, receipts, times, parents = {}, {}, {}, {}
    rx_count, tx_count = Counter(), Counter()
    for site, raw in row["pages"].items():
        u = int(site)
        credit = 0
        for serial, op in enumerate(bytes.fromhex(raw)):
            assert op < 6
            event = (u, serial)
            parents[event] = [(u, serial - 1)] if serial else []
            if op < 3:
                v = chart(u)[op]
                tx_count[u, v] += 1
                key = (u, v, tx_count[u, v])
                issues[key] = event
                times[key] = credit
            else:
                payer = priorities(u)[op - 3]
                rx_count[payer, u] += 1
                key = (payer, u, rx_count[payer, u])
                receipts[key] = event
                credit += 1
    assert issues.keys() == receipts.keys()
    for k, r in receipts.items():
        parents[r].append(issues[k])
    pay = {v: k for k, v in issues.items()}
    take = {v: k for k, v in receipts.items()}
    holdings = defaultdict(set)
    for block in row["funding"]:
        for donor in block:
            assert (
                row["pages"][str(donor)]
                and bytes.fromhex(row["pages"][str(donor)])[0] < 3
            )
            holdings[donor].add(donor)
    arrivals = []
    for event in TopologicalSorter(parents).static_order():
        u, _ = event
        if event in pay:
            # Unique unit eligible at every issue. The unused serial grant
            # has an empty local book until its own one observed disbursement.
            assert len(holdings[u]) == 1
            holdings[pay[event]] = {holdings[u].pop()}
        else:
            key = take[event]
            (d,) = holdings.pop(key)
            holdings[u].add(d)
            if u == receiver:
                arrivals.append((d, key[0], key[2], times[key]))
    assert holdings[receiver] == {d for block in row["funding"] for d in block}
    assert all(not values for u, values in holdings.items() if u != receiver)
    return arrivals, times


def output_tickets(test, receiver, past):
    """Read new bilateral tasks, with their actual old clocks at both endpoints."""
    pages = test["pages"]
    if not pages:
        assert test["clearance"]
        return []
    for h, row in pages.items():
        prefix = bytes.fromhex(past.get(h, ""))
        assert row["earlierCredit"] == sum(w >= 3 for w in prefix)
        assert row["earlierDebit"] == sum(w < 3 for w in prefix)
    r = str(receiver)
    sends = bytes.fromhex(pages[r]["words"])
    assert set(pages) == {r, *(str(chart(receiver)[w]) for w in sends)}
    tasks = []
    for side in sends:
        payee = chart(receiver)[side]
        out = pages[str(payee)]
        (word,) = bytes.fromhex(out["words"])
        assert word >= 3 and priorities(payee)[word - 3] == receiver
        tasks.append((payee, out["earlierCredit"] + 1))
    return tasks


def run():
    for u, (sides, slots) in APERTURE.items():
        assert len(sides) == len(set(sides)) == 3
        assert slots == sorted((v for v in sides if v // 2 % 257 != 139), reverse=True)
        assert all(u in chart(v) for v in sides if v in APERTURE)
    data = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    expected = {
        "short": {(0, 2): (2, 0), (0, 4): (0, 4), (2, 4): (2, 4)},
        "long": {(0, 2): (0, 2), (0, 4): (0, 4), (2, 4): (4, 2)},
    }
    fork_types = defaultdict(set)
    identifies = defaultdict(set)
    ticket_total = 0
    captured_work, direct_work = 0, 0
    diagnostics = []
    for setting, trial in data.items():
        r = trial["receiver"]
        assert r == 1841
        entrance = {int(i): p[-2] for i, p in trial["leads"].items()}
        assert entrance == {0: 1846, 2: 1888, 4: 328}
        assert set(entrance.values()) == set(chart(r))
        rows = trial["cases"]
        assert not rows["sham"]["funding"] and not rows["sham"]["pages"]
        assert len(rows) == 43
        direct = {}
        for n, control in enumerate(trial["direct"]):
            assert control["deposit"] == n
            tasks = output_tickets(control, r, {})
            direct[n] = [u for u, date in tasks]
            assert direct[n] == list(chart(r)[: max(0, n - 1)])
            direct_work += len(tasks)
        for row in rows.values():
            n = sum(map(len, row["funding"]))
            for b, capture in enumerate(row["work"]):
                assert capture["deposit"] == b
                tasks = output_tickets(capture, r, row["pages"])
                assert [u for u, date in tasks] == direct[n + b]
                captured_work += len(tasks)
        payers = {int(i): p["donors"] for i, p in trial["ports"].items()}
        forks = {int(i): p["ring"] for i, p in trial["ports"].items()}
        for i, ds in payers.items():
            for n, d in enumerate(ds):
                arrivals, stamps = follow(rows[f"solo/{i}/{n}"], r)
                assert arrivals == [(d, entrance[i], 1, 1)]
                ticket_total += len(stamps)
        for i, j in combinations(payers, 2):
            for a, b in product((0, 1), repeat=2):
                head = f"{i},{j}/{a}{b}"
                x, y = payers[i][a], payers[j][b]
                pair = {i: x, j: y}
                joint = rows[f"{head}/joint"]
                arrives, stamps = follow(joint, r)
                ticket_total += len(stamps)
                order = expected[setting][i, j]
                assert arrives == [(pair[i + j - o], entrance[o], 1, 1) for o in order]
                for key, serial in (("ij", (i, j)), ("ji", (j, i))):
                    control = rows[f"{head}/{key}"]
                    received, paid = follow(control, r)
                    ticket_total += len(paid)
                    assert received == [(pair[o], entrance[o], 1, 1) for o in serial]
                    assert paid == stamps
                    first, second = joint["pages"], control["pages"]
                    assert set(first) == set(second)
                    changed = {int(h) for h in first if first[h] != second[h]}
                    later_fork = forks[serial[-1]]
                    assert changed - {r} == {later_fork}
                    h = str(later_fork)
                    fork_types[later_fork].add((first[h], second[h]))
                    if order == serial:
                        assert changed == {later_fork}
                        identifies[i, j].add(serial[-1])
                    else:
                        assert r in changed
            diagnostics.append((setting, (i, j), order, len(stamps)))
    assert dict(fork_types) == {
        2000: {("04000301", "03000401")},
        1896: {("03000501", "05000301")},
        1960: {("04000501", "05000401")},
    }
    assert dict(identifies) == {(0, 2): {0, 2}, (0, 4): {4}, (2, 4): {2, 4}}
    # Nonlocal counterexample: a joint response depending on which TWO
    # inlets were funded and their relative arrival order, zero in serial.
    mass = {0: 1, 2: 2, 4: 4}
    velocity = {0: -1, 2: 0, 4: 1}
    nonlocal_response = {
        (i, j): (mass[i] - mass[j]) * (velocity[j] - velocity[i])
        for i, j in combinations(mass, 2)
    }
    assert list(nonlocal_response.values()) == [-1, -6, -2]
    for (i, j), kick in nonlocal_response.items():
        incoming = mass[i] * velocity[i] + mass[j] * velocity[j]
        assert incoming + kick == mass[i] * velocity[j] + mass[j] * velocity[i]
    print(f"{ticket_total} bilateral tickets checked across 86 acquisitions.")
    print(
        f"{captured_work} captured-work payments and {direct_work} direct-standard payments matched."
    )
    for setting, trial, order, count in diagnostics:
        print(
            setting, trial, "joint entrance order", order, "tickets per pair run", count
        )
    print(
        "Identical receiver books equate pair responses to late-fork responses:",
        dict(identifies),
    )


if __name__ == "__main__":
    run()
