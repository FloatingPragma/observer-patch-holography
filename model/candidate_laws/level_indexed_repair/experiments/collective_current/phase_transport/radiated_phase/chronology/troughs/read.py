"""Certify adjacent troughs are incomparable, including routes outside the journals."""

from collections import deque
from itertools import combinations
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "read.py"))
WAVE = HERE.parents[1]
BUYERS = tuple(BASE["CLOCKS"])


def distance(panel, source, target=None):
    """Contact distance to a named site or to the first unrecorded register."""
    dist = {source: 0}
    pending = deque([source])
    while pending:
        u = pending.popleft()
        for v in panel[u]["issues"]:
            if (target is None and v not in panel) or v == target:
                return dist[u] + 1
            if v in panel and v not in dist:
                dist[v] = dist[u] + 1
                pending.append(v)
    raise AssertionError("No target reached")


def main():
    if not __debug__:
        raise SystemExit("Enable assertions.")
    histories = BASE["load"](HERE.parent / "books.json.gz")
    support = BASE["load"](WAVE / "support/layers.json.gz")
    originals = BASE["load"](WAVE / "wider.json.gz")
    for delay in (0, 1):
        trial = histories[f"{delay}/both"]
        panel = {int(u): record for u, record in trial.items()}
        before, _, ticks, closes, transfers = BASE["build"](panel)
        assert len(panel) == 460 and transfers == (22024 if delay else 20726)
        for u in panel:
            assert set(panel[u]["issues"]) == set(panel[u]["payers"])
        omitted = [distance(panel, u) for u in BUYERS]
        assert omitted == [13, 11, 7]
        source = 65180
        source_distances = [distance(panel, source, u) for u in BUYERS]
        assert source_distances == [5, 7, 11]
        layers = support[f"0/{delay}/both/0"]
        original = originals[f"202/44/0/{delay}"]["both"]
        assert layers["paid"] == original["early"] and layers["gate"] == 4 * delay
        cut = original["cut"][str(source)]
        src_word = bytes.fromhex(panel[source]["book"])
        launch = [x for x in original["early"] if int(x[1]) == source]
        assert len(launch) == 2 and [x[3] for x in launch] == list(
            src_word[cut : cut + 2]
        )
        assert cut == 6 * delay
        assert [panel[source]["payers"][src_word[cut + s] % 8 - 3] for s in (0, 1)] == [
            65157,
            65171,
        ]
        first_crest = BASE["observation"](BUYERS[0], 2 + delay, closes)[0]
        for sign, pos in ((1, 0), (-1, 1)):
            for receipt in (True, False):
                events, ages, histories_before = [], [], []
                for j, u in enumerate(BUYERS):
                    tick = 2 + 2 * j + pos + delay
                    (site, end), measured = BASE["observation"](u, tick, closes)
                    assert site == u and measured == sign
                    i = end - int(receipt)
                    word = bytes.fromhex(panel[u]["book"])
                    assert (word[i] % 8 >= 3) == receipt
                    if receipt and sign == -1:
                        assert panel[u]["payers"][word[i] % 8 - 3] == BASE["CLOCKS"][u]
                    assert (
                        word[: i + 1] == bytes.fromhex(layers["words"][str(u)])[: i + 1]
                    )
                    age = next(
                        a for a, n in enumerate(layers["lengths"][str(u)]) if n > i
                    )
                    # The two acquisitions match the same preparation within 44
                    # contacts. Their event layers transfer by the finite support proof.
                    assert source_distances[j] + age <= 44
                    assert 4 * delay < age
                    ages.append(age)
                    events.append((u, i))
                    past = BASE["reachable"](before, (u, i))
                    assert all((source, cut + s) in past for s in (0, 1))
                    if sign == -1:
                        assert first_crest in past
                    histories_before.append(past)
                expected = (True, True, True) if sign == 1 else (False, True, False)
                relations = []
                for a, b in combinations(range(3), 2):
                    assert ages[a] < ages[b]
                    assert events[b] not in histories_before[a]
                    linked = events[a] in histories_before[b]
                    if not linked:
                        # A chain can use at most one transfer per ordinary
                        # layer, including the two layers naming its endpoints.
                        assert omitted[a] + omitted[b] > ages[b] - ages[a] + 1
                    relations.append(linked)
                assert tuple(relations) == expected
                print(
                    delay,
                    sign,
                    "receipt" if receipt else "closure",
                    [(u, k + 1) for u, k in events],
                    ages,
                    relations,
                )
        # The same numbered receipts, partners and local clock counts in both trials.
        origin, target = (62751, 26), (62737, 38)
        for (u, i), payer, tick in ((origin, 62748, 5), (target, 63112, 7)):
            assert ticks[u][tick - 1] == (u, i)
            token = bytes.fromhex(panel[u]["book"])[i]
            assert token == 5 and panel[u]["payers"][token - 3] == payer
        assert (origin in BASE["reachable"](before, target)) == bool(delay)
        if delay:
            # Ordered page blocks in a particular signed path (pages start at one).
            blocks = (
                (62751, 27, 28),
                (62748, 27, 28),
                (62739, 28, 33),
                (62742, 33, 34),
                (62737, 35, 39),
            )
            path = [
                (u, page - 1)
                for u, first, last in blocks
                for page in range(first, last + 1)
            ]
            assert all(left in before[right] for left, right in zip(path, path[1:]))
        # All three appointments have zero response on the corresponding blank.
        dark = {int(u): v for u, v in histories[f"{delay}/blank"].items()}
        dark_closes = BASE["build"](dark)[3]
        for j, u in enumerate(BUYERS):
            assert all(
                BASE["observation"](u, 2 + 2 * j + k + delay, dark_closes)[1] == 0
                for k in (0, 1)
            )


if __name__ == "__main__":
    main()
