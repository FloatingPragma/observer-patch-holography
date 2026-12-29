"""Read the independent bilateral books, then compare the candidate two-arm analyzer."""

from collections import Counter
from itertools import permutations
from pathlib import Path
from runpy import run_path
import gzip
import json

HERE = Path(__file__).resolve().parent
contacts = run_path(str(HERE.parent / "read.py"))["contacts"]


def books(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def check(case, first_pass):
    target = str(case["target"])
    donors = case["donors"]
    decode = case["priority"][target]
    start, first, ready = (case[k] for k in ("start", "first", "ready"))
    assert start == first_pass["start"]
    assert first == first_pass["trials"]["012"]["prefix"]
    # The original book detects the swapped order in a protected catcher page.
    swapped = first_pass["trials"]["021"]["prefix"]
    assert (
        sum(
            first["pages"][target][k] != swapped["pages"][target][k]
            for k in ("3", "5", "6")
        )
        == 1
    )
    lead = bytes.fromhex(ready["words"][target])
    assert len(lead) == 7 and len(first["words"][target]) == 8
    assert lead[0] >> 3 == 0 and decode[(lead[0] & 7) - 3] == donors[2]
    assert [decode[(b & 7) - 3] for b in lead[1:4]] == donors
    assert list(lead[4:]) == [56, 57, 58]
    assert set(ready["pages"][target]) == {"3", "5", "6"}
    common = {}
    second_orders = set()
    expected_orders = {"".join(map(str, p)) for p in permutations(range(3))}
    assert set(case["trials"]) == expected_orders
    base_payments = contacts(ready, case)
    for name, panels in case["trials"].items():
        paid = [contacts(p, case) for p in panels]
        assert paid[0] - base_payments == {(d, int(target), 7): 1 for d in donors}
        assert paid[1] - paid[0] == {(int(target), d, 7): 1 for d in donors}
        assert base_payments <= paid[0] <= paid[1] <= paid[2]
        assert (paid[2] - paid[1]).total() == 223
        assert panels[-1]["funding"] == panels[0]["funding"]
        previous = ready
        for index, panel in enumerate(panels):
            for home, word in previous["words"].items():
                assert panel["words"][home].startswith(word)
            for home, slots in previous["pages"].items():
                assert all(panel["pages"][home][k] == v for k, v in slots.items())
            previous = panel
            tape = bytes.fromhex(panel["words"][target])
            assert tape.startswith(lead)
            live = tape[len(lead) : len(lead) + 3]
            assert set(live) == {59, 60, 61}
            order = tuple(donors.index(decode[(byte & 7) - 3]) for byte in live)
            assert "".join(map(str, order)) == name
            second_orders.add(order)
            # Remove exactly the three second-pass credits from the catcher's local
            # word. Preserve every other word, every page, the collector and all grants.
            canonical_words = {
                **panel["words"],
                target: (lead + tape[len(lead) + 3 :]).hex(),
            }
            residual = {**panel, "words": canonical_words}
            assert common.setdefault(index, residual) == residual
            assert panel["pages"][target] == first["pages"][target]
    assert len(second_orders) == 6
    for index in range(3):
        target_words = [
            bytes.fromhex(case["trials"][k][index]["words"][target])
            for k in ("012", "021")
        ]
        differing = [
            i + 1
            for i, pair in enumerate(zip(*target_words, strict=True))
            if pair[0] != pair[1]
        ]
        assert differing == [9, 10]


def expected_parity(phase, analyzer_phase):
    # Jointly read the path and the two-order record in complementary bases.
    # On a balanced pure pair the probability-weighted product of their signs
    # is Re(exp(i*(phase-analyzer_phase))). The incoherent mixture returns zero.
    amplitudes = {}
    for path_sign in (1, -1):
        for record_sign in (1, -1):
            amplitudes[path_sign, record_sign] = (
                1 + path_sign * record_sign * phase * analyzer_phase.conjugate()
            )
    weights = {
        outcome: abs(amplitude) ** 2 / 8 for outcome, amplitude in amplitudes.items()
    }
    assert abs(sum(weights.values()) - 1) < 1e-12
    assert all(
        abs(sum(p for (a, _), p in weights.items() if a == z) - 0.5) < 1e-12
        for z in (1, -1)
    )
    return sum(a * b * p for (a, b), p in weights.items())


def reference_check():
    # Include a genuine quadrature signal and a nontrivial fixed apparatus offset.
    for common in (1, 1j, (3 + 4j) / 5):
        gains = [expected_parity(common, angle) for angle in (1, 1j)]
        idle = complex(*gains)
        assert abs(idle - common) < 1e-12
        for command in (1, -1, 1j):
            measured = complex(
                *(expected_parity(common * command, angle) for angle in (1, 1j))
            )
            assert abs(measured / idle - command) < 1e-12
    mixed = Counter({(a, b): 1 for a in (1, -1) for b in (1, -1)})
    assert sum(a * b * n for (a, b), n in mixed.items()) == 0


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    cases = books(HERE / "books.json.gz")
    old = books(HERE.parent / "books.json.gz")
    assert len(cases) == 2 and all(c["target"] == 33363974 for c in cases)
    assert cases[0]["priority"]["33363974"] != cases[1]["priority"]["33363974"]
    for c in cases:
        (partner,) = [
            s
            for s in old
            if s["target"] == c["target"]
            and s["priority"][str(c["target"])] == c["priority"][str(c["target"])]
        ]
        check(c, partner)
    reference_check()
    print(
        "12/12 second-pass orders survive only in credits 5–7, through 223 free payments."
    )
    print(
        "012 versus 021 differs only at local events 9 and 10. The first-pass page distinguishes this pair."
    )
    print(
        "Conditional complementary-parity check distinguishes idle, a minus sign, and a quarter turn."
    )
