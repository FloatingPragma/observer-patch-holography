"""Can L and T distinguish one paid catch from two equal detector responses?"""

from itertools import product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE / "read.py"))
K, J = BASE["PILOT"], 32676979
load, peers, slot, priced, L, T, D, X, B, R, N, U, places = (
    BASE[k]
    for k in (
        "load",
        "peers",
        "slot",
        "priced",
        "L",
        "T",
        "D",
        "X",
        "B",
        "R",
        "N",
        "U",
        "STATIONS",
    )
)
WORK = D, X, B
ALL = *WORK, K, J
CHARGE = run_path(
    str(HERE.parents[5] / "experiments/particle_identification/charge/read.py")
)


def train(word):
    # Position i is reached by i X grants to a resident opening.
    # Use only dated L and T hits *after* setup to decode the test.
    labels = {}
    for i, (t, _) in enumerate(word):
        labels[i] = (i + t) % 2
    return labels


def replay(opening, row, dose, *, held=False):
    workers = (D, X) if held else WORK
    price = priced(opening, ALL)
    count = {u: n for u, (n, _) in price.items()}
    door = {u: k for u, (_, k) in price.items()}
    heard = set(ALL).union(*(peers(u) for u in ALL))
    words = {v: bytearray() for v in heard}

    def issue(u):
        assert count[u] > 1
        k = door[u]
        v = peers(u)[k]
        words[u].append(k)
        words[v].append(slot(u, v))
        count[u] -= 1
        door[u] = (k + 1) % 3
        if v in count:
            count[v] += 1

    for letters in (dose, *("D" * (7 if held else 5))):
        for letter in letters:
            count[places[letter]] += 1
        while max(count[u] for u in workers) > 1:
            for u in workers:
                while count[u] > 1:
                    issue(u)
        for u in (K, J):
            count[u] += 3
            for _ in range(3):
                issue(u)
    assert row["words"] == {str(v): w.hex() for v, w in words.items()}
    assert priced(row["final"], ALL) == {u: (count[u], door[u]) for u in ALL}


def local(row, receiver, payer, closer, *, n=5):
    parts = bytes.fromhex(row["words"][str(receiver)]).split(
        bytes([slot(closer, receiver)])
    )
    assert len(parts) == n + 2 and not parts[-1]
    assert all(set(piece) <= {slot(payer, receiver)} for piece in parts)
    return [len(piece) for piece in parts[:-1]]


def read(row):
    _, *left_hits = local(row, L, X, K)
    setup, *t = local(row, T, B, J)
    assert all(x + y <= 1 for x, y in zip(left_hits, t, strict=True))
    return setup % 2, "".join(
        "L" if x else "T" if y else "-" for x, y in zip(left_hits, t, strict=True)
    )


def fixed_tests(opening, rows):
    # Every possible fixed string of at most four one-grant questions.
    prices = priced(opening, ALL)

    def walk(pos, ch):
        hands = dict(zip(WORK, pos, strict=True))
        u = places[ch]
        while u in hands:
            v = peers(u)[hands[u]]
            hands[u] = (hands[u] + 1) % 3
            u = v
        return tuple(hands.values()), u

    pos = tuple(prices[u][1] for u in WORK)
    states = []
    for _ in range(21):
        states.append(pos)
        pos, _ = walk(pos, "X")
    assert len(set(states)) == 21 and pos == states[0]
    reference = [read(rows["X" * i]) for i in range(21)]
    labels = train(reference)
    for i in range(21):
        bit, pattern = reference[i]
        assert read(rows["X" * (i + 21)]) == (1 - bit, pattern)
    response = {}
    for i, s in enumerate(states):
        for ch in "XDB":
            target, v = walk(s, ch)
            j = states.index(target)
            assert (j - i) % 21 == {"X": 1, "D": 3, "B": 8}[ch]
            # Any further grant changes the recovered bit by this amount.
            assert (labels[j] + int(v == T) - labels[i]) % 2 == int(ch != "B")
            response[i, ch] = j, ("L" if v == L else "T" if v == T else "-")

    def decode(seq):
        names = {}
        for i in range(21):
            pattern = ""
            j = i
            for ch in seq:
                j, ticket = response[j, ch]
                pattern += ticket
            if seq == "DDDDD":
                assert pattern == reference[i][1]
            if names.setdefault(pattern, labels[i]) != labels[i]:
                return None
        return names

    for length in range(5):
        assert all(decode(s) is None for s in product("XDB", repeat=length))
    decoder = decode("DDDDD")
    assert len(decoder) == 21
    return decoder


def third_reader(opening):
    q, offsets = CHARGE["calibrate"](load(CHARGE["HERE"] / "books.json.gz"))
    assert [q.get(u, 0) for u in (X, D, B, L, R, N, T, U)] == [0, 2, 0, 0, 1, 0, 1, 0]
    for u in WORK:
        for k, v in enumerate(peers(u)):
            assert (offsets[u][(k + 1) % 3] - offsets[u][k]) % 3 == (
                q.get(u, 0) - q.get(v, 0)
            ) % 3

    def reading(prices):
        h = priced(prices, ALL)
        return sum(q.get(u, 0) * h[u][0] + offsets[u][h[u][1]] for u in WORK)

    def count(row):
        # Count only B's payments at T. J's pilot is excluded by its ticket.
        out = sum(local(row, T, B, J)) + len(bytes.fromhex(row["words"][str(R)]))
        return (reading(row["final"]) - reading(opening) + out - 5 * q[D]) % 3

    return count


def verify():
    data = load(HERE / "parity.json.gz")
    records = data["records"]
    assert len(records) == 58
    original = load(HERE / "books.json.gz")["1/flight"]["released"]
    assert all(data["opening"][k] == value for k, value in original["opening"].items())
    assert data["opening"][str(K)] == original["pilot"]
    for dose, row in records.items():
        replay(data["opening"], row, dose)
    decoder = fixed_tests(data["opening"], records)
    third = third_reader(data["opening"])

    def six(row):
        t, pattern = read(row)
        return (3 * (decoder[pattern] ^ t) + 4 * third(row)) % 6

    for dose, row in records.items():
        assert third(row) == -dose.count("D") % 3
        assert six(row) == (3 * dose.count("X") - dose.count("D")) % 6
    assert {six(row) for row in records.values()} == set(range(6))
    assert all((2 * j) % 6 != six(records["X"]) for j in range(6))
    for dose, extra in (("X", 0), ("DBDB", 1), ("DBBBBB", 2), ("BBBBBBBB", 3)):
        row = records[dose]
        assert local(row, L, X, K)[0] == 1 and local(row, T, B, J)[0] == extra
        assert read(row)[1] == "--T--"
        print(dose, read(row), third(row), six(row))
    controls = json.loads((HERE / "capture.json").read_text())
    assert controls.keys() == {"matched", "unmatched", "direct"}
    for case, arm in controls.items():
        assert set(arm["records"]) == {"X", "XX"}
        delta = {int(k) for k, v in arm["opening"].items() if data["opening"][k] != v}
        assert delta == {"matched": {X}, "unmatched": {D, X}, "direct": set()}[case]
        for dose, row in arm["records"].items():
            replay(arm["opening"], row, dose)
            if case != "unmatched":
                assert row == records[dose[int(case == "matched") :]]
            print(case, dose, read(row), third(row), six(row))
    assert six(controls["unmatched"]["records"]["X"]) == 5
    print("Five D questions distinguish 21 positions. No fixed four recover parity.")
    return records, controls


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    verify()
