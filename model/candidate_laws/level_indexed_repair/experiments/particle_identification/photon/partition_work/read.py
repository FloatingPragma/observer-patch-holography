"""Reconstruct the three capacities and infer slot work from end-of-run balances."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def issues(frame, payer, roster):
    out, received = [], Counter()
    for site, word in frame.items():
        u = int(site)
        for b in bytes.fromhex(word):
            assert 0 <= b < 6
            if b < 3:
                assert u == payer
                out.append(roster[site][0][b])
            else:
                assert roster[site][1][b - 3] == payer
                received[u] += 1
    assert Counter(out) == received
    return out


def square(ports):
    return sum(x * x for x in ports) - sum(a * b for a, b in combinations(ports, 2))


def project(ports, assignment):
    return F(3 * ports[assignment] - sum(ports), 2)


def response(rows):
    n = len(rows)
    inferred = [
        sum(project(end, schedule[i]) for schedule, end in rows) / n for i in range(6)
    ]
    power = F(sum(square(end) for _, end in rows), n)
    return inferred, power


def main():
    with gzip.open(HERE / "books.json.gz") as source:
        data = json.load(source)
    J, G, pilot, outs, roster = (
        data[k] for k in ("junction", "donor", "pilot", "outputs", "roster")
    )
    assert outs == roster[str(J)][0] and len(set(outs)) == 3 and {pilot, G} <= set(outs)

    def price(panel):
        return [
            len(issues(frame, u, roster)) for u, frame in zip(outs, panel, strict=True)
        ]

    for site, dose, panel in data["standards"]:
        assert price(panel) == [dose * int(u == site) for u in outs]
    observations = {key: [] for key in ("passive", "balanced", "added", "slow")}
    for key, slots in data["trials"].items():
        setting, opening = key.split("/")
        if setting == "passive":
            schedule = [(int(opening) + i) % 3 for i in range(6)]
        else:
            a, b, c = map(int, opening)
            schedule = [a, b, c, (a + b) % 3, (a + c) % 3, (b + c) % 3]
        commission, science = Counter(), Counter()
        for i, (slot, side) in enumerate(zip(slots, schedule, strict=True), 1):
            reference = issues(slot["pilot"], pilot, roster)
            assert reference == (roster[str(pilot)][0] if setting == "slow" else [])
            assert reference.count(J) == int(setting == "slow")
            pilots = issues(slot["reply"], J, roster)
            assert len(pilots) == int(setting == "slow")
            commission.update(pilots)
            steer = issues(slot["steer"], J, roster)
            assert len(steer) <= 2 and (not steer or setting != "passive")
            commission.update(steer)
            drive = issues(slot["drive"], G, roster)
            assert drive == roster[str(G)][0] and drive.count(J) == 1
            assert slot["credit"] == i * (1 + int(setting == "slow"))
            (paid,) = issues(slot["signal"], J, roster)
            assert paid == outs[side]
            assert slot["extra"] == int(setting == "added" and i == 2)
            science[paid] += 1 + slot["extra"]
            work = [
                val - commission[u]
                for u, val in zip(outs, price(slot["capacity"]), strict=True)
            ]
            assert work == [science[u] for u in outs]
            if setting == "passive":
                assert square(work) == int(i % 3 != 0)
        observations[setting].append((schedule, work))

    assert len(observations["passive"]) == 3
    # Every distinct pair of slot labels is crossed on the actual science tickets.
    for key in ("balanced", "slow", "added"):
        rows = observations[key]
        assert len(rows) == 27
        for i, j in combinations(range(6), 2):
            counts = Counter((s[i], s[j]) for s, _ in rows)
            assert counts == {p: 3 for p in product(range(3), repeat=2)}
        recovered, power = response(rows)
        assert recovered == [1, 1 + int(key == "added"), 1, 1, 1, 1]
        assert power == sum(x * x for x in recovered)
        assert power == (9 if key == "added" else 6)
    assert response(observations["passive"]) == ([0] * 6, 0)
    # Six unweighed slot energies can agree on every passive final balance even
    # with the total retained. Their independently steered rows do distinguish them.
    alternative = [F(3, 2), 1, 1, F(1, 2), 1, 1]
    for key in ("passive", "balanced"):
        alternatives = []
        for s, work in observations[key]:
            fresh = [
                sum(x for x, side in zip(alternative, s, strict=True) if side == j)
                for j in range(3)
            ]
            alternatives.append((s, fresh))
            if key == "passive":
                assert fresh == work
        if key == "balanced":
            assert response(alternatives) == (alternative, F(13, 2))
    print(
        "84 six-slot runs. Passive triplets have zero final imbalance for positive doses 3 and 6."
    )
    print(
        "Independent port choices recover slot work 1,1,1,1,1,1 at J-credit intervals 1 and 2."
    )
    print(
        "Held extra deposit is localized to slot 2. End-of-batch imbalance powers: 6 and 9."
    )


if __name__ == "__main__":
    main()
