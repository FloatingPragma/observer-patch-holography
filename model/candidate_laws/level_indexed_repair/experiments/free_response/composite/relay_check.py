"""Test the donor returns against single substitutions and unrestricted pairs."""

from collections import Counter
from itertools import combinations_with_replacement
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
design = runpy.run_path(str(HERE / "relay.py"))
cross = design["cross"]
check = runpy.run_path(str(HERE / "echo_check.py"))
study, contacts, stock = check["study"], check["contacts"], cross["stock"]
trace = check["reader"]["trace"]


def decision(first, payers, ports, credits):
    """Just D's first two entries and the delivered credit on receipt two."""
    if len(first) < 2 or min(first[:2]) < 3 or {payers[k - 3] for k in first[:2]} != ports:
        return None
    return {0: 0, 3: 1, 1: 2}.get(credits[1], "unknown")


def inspect(paths, names, report, label, roster, earlier, prep):
    raw, _, marks = report
    d, k, v = (names[i] for i in (32676953, 32674341, 32674355))
    pairs = design["readers"](names, paths)
    assert len(marks) == len(pairs) == 7
    for i, (pair, observed) in enumerate(zip(pairs, marks, strict=True)):
        logs, expected = trace(raw, roster, pair)
        assert observed == expected
        if i < 6:
            reference, receiver = pair
            value = 0 if not label else (3 if stock[reference] == label else 1)
            assert observed[1][{d: 1, k: 1, v: 2}[receiver]] == value
            # Reconstruct the same comparison on the original straight guide.
            assert not any(trace(earlier, roster, pair)[1][1])
        else:
            assert observed[0][1] == (3 if label else 0)

    assert raw[str(d)] == earlier[str(d)]
    paid = study["past"](logs, roster, d, 2)
    assert sum(paid.values()) == 46 + int(prep == names[32674367])
    junction = paths[2][-2]
    delta = Counter({paths[label + 1][-1]: label})
    for (i, j), n in paid.items():
        delta[i] -= n * stock.get(j, 0)
        delta[j] += n * stock.get(j, 0)
    for sign, path in enumerate(paths[2:], 1):
        donor = path[-1]
        assert paid[donor, junction] == (0 if not label else 1 + int(sign == label))
        assert paid[junction, donor] == int(bool(label))
        assert delta[donor] % 3 == (sign if label else 0)
        for leaf in design["others"](donor, junction):
            assert delta[leaf] % 3 == (-sign if label == sign else 0) % 3
    assert sum(delta.values()) % 3 == label


def survey():
    """Keep the original decision even when it fails with two unknown donors."""
    data = study["book"](design["SURVEY"])
    baseline = study["book"](design["ARCHIVE"])
    assert len(data["rosters"]) == 2
    counts = Counter()
    for pr, roster in enumerate(data["rosters"]):
        for i, (doors, payers) in roster.items():
            assert tuple(doors) == contacts(int(i))
            assert payers == sorted(filter(study["working"], doors), reverse=bool(pr))
        for key, names, old, paths in cross["mounts"]():
            d, p, q, b, u = (names[i] for i in (32676953, 32676930, 32676940, 32674360, 32674367))
            edges = design["stations"](old, paths)
            targets = sorted(set(edges) - {d})
            pair = design["readers"](names, paths)[0]
            fixed, witness = paths[0][-1], paths[0][-2]
            trials = data["data"].pop(f"{key}/{pr}")
            known = baseline["data"].pop(f"{key}/{pr}")
            for prep, cases, control in zip((u, b), trials, known, strict=True):
                caught = {}
                inputs = combinations_with_replacement(targets, 2)
                for donors, row in zip(inputs, cases, strict=True):
                    plan = [([prep], None), (donors, None)]
                    logs = check["check_visits"](row, roster, pair, edges, {b}, plan,
                                                 funding_record=False)
                    a, c = donors
                    other_site = c if a == fixed else a if c == fixed else None
                    if other_site is not None:
                        raw, _, marks = control.pop(str(other_site))
                        assert row == [raw, *marks[0]]
                    counts["trials"] += 1
                    guess = decision(logs.get(d, b""), roster[str(d)][1], {p, q}, row[2])
                    if guess is None:
                        continue
                    truth = sum(stock.get(i, 0) for i in donors) % 3
                    counts[guess, truth] += 1
                    assert guess in (0, truth)
                    # The sign arrives through P, which may be heard second.
                    first = roster[str(d)][1][logs[d][0] - 3]
                    assert row[2][0] == (row[2][1] if first == p else 0)
                    # Additional comparison on the same book, selected after acquisition.
                    receipt = 3 + roster[str(witness)][1].index(fixed)
                    agrees = logs.get(witness, b"")[:1] == bytes([receipt])
                    # Alternative clock assignment reconstructed on a copy.
                    other = trace(row[0], roster, (fixed, d))[1][1][1]
                    assert other == (2 if agrees else 0)
                    if agrees:
                        assert truth == guess and other_site is not None
                        caught[other_site] = guess
                assert not control
                assert caught == {paths[1][-1]: 0, paths[1][-2]: 0,
                                  paths[2][-1]: 1, paths[3][-1]: 2}
                counts["confirmed"] += len(caught)
    assert not data["data"] and not baseline["data"]
    return dict(counts)


def verify():
    data = study["book"](design["ARCHIVE"])
    direct = study["book"](cross["ARCHIVE"])
    assert len(data["rosters"]) == 2
    checks = Counter()
    for pr, roster in enumerate(data["rosters"]):
        for u, (doors, payers) in roster.items():
            assert tuple(doors) == contacts(int(u))
            assert payers == sorted(filter(study["working"], doors), reverse=bool(pr))
        for key, names, old, paths in cross["mounts"]():
            label = f"{key}/{pr}"
            d, p, q, b, u = (names[i] for i in (32676953, 32676930, 32676940, 32674360, 32674367))
            edges = design["stations"](old, paths)
            trials = data["data"].pop(label)
            donors = [path[-1] for path in paths[1:]]
            pair = design["readers"](names, paths)[0]
            for j, (prep, cases) in enumerate(zip((u, b), trials, strict=True)):
                assert set(map(int, cases)) == set(edges) - {d}
                found = {}
                for site, (raw, grants, marks) in cases.items():
                    y = int(site)
                    plan = [([prep], None), ([paths[0][-1], y], None)]
                    logs = check["check_visits"]([raw, *marks[0], grants], roster, pair,
                                                 edges, {b}, plan)
                    guess = decision(logs.get(d, b""), roster[str(d)][1], {p, q}, marks[0][1])
                    if guess is not None:
                        assert guess == stock.get(y, 0)
                        found[y] = guess
                    checks["trials"] += 1
                    if y in donors:
                        sign = donors.index(y)
                        earlier = direct["data"][label][3*j + sign]["none"][0]
                        inspect(paths, names, cases[site], sign, roster, earlier, prep)
                        checks["reference"] += 1
                    else:
                        assert len(marks) == 1
                assert found == {donors[0]: 0, donors[1]: 1, donors[2]: 2, paths[1][-2]: 0}
                checks["accepted"] += len(found)
    assert not data["data"]
    return dict(checks)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(verify())
    print(survey())
