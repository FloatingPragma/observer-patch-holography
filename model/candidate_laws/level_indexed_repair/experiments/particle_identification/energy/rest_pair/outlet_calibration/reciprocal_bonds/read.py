"""Infer source strengths from signed work and surveyed doors."""

from collections import Counter
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
REF = run_path(str(HERE.parent / "read.py"))
CREW, A, B = (REF[k] for k in ("CREW", "A", "B"))
BONDS = ((32674307, 32674310), (32676868, 32676893))
DOSE = 4032


def tickets(roster, raw):
    sent, received = Counter(), Counter()
    for key, words in raw.items():
        u = int(key)
        for op in bytes.fromhex(words):
            assert op in range(6)
            if op < 3:
                assert u in CREW
                sent[u, roster[u][0][op]] += 1
            else:
                received[roster[u][1][op - 3], u] += 1
    assert sent == received
    return sent


def orientation(u, v, bond):
    return int((u, v) == bond) - int((v, u) == bond)


def drive_fields(data, roster, warm, outlets, bonds):
    """Construct fields solely from the independently purchased endpoint drives."""
    assert {int(k) for k in data["drives"]} == {u for bond in bonds for u in bond}
    turns = {}
    for key, trial in data["drives"].items():
        source = int(key)
        assert trial["admissions"] == [[source, len(data["warm"][key]) // 2, DOSE]]
        assert REF["survey"](trial["final"], roster) == warm
        sent = tickets(roster, trial["paid"])
        turns[source] = {}
        for u in CREW:
            doors = roster[u][0]
            triple = [sent[u, v] for v in doors]
            assert len(set(triple)) == 1
            turns[source][u] = triple[0]
            assert sum(triple) - sum(sent[v, u] for v in doors) == DOSE * (u == source)
    fields = []
    for left, right in bonds:
        h = dict.fromkeys(outlets, F(0))
        for u in CREW:
            h[u] = F(turns[left][u] - turns[right][u], DOSE)
        for u in CREW:
            assert 3 * h[u] - sum(h[v] for v in roster[u][0]) == int(u == left) - int(
                u == right
            )
        fields.append(h)
    return fields


def calibration(data, roster, warm, outlets):
    fields = drive_fields(data, roster, warm, outlets, BONDS)
    assert [[DOSE * h[u] for u in (A, B)] for h in fields] == [[84, 70], [-324, 30]]
    return fields


def corrected(bond, h, roster, before, after, net):
    def phase(u, hand):
        return sum(h[u] - h[v] - orientation(u, v, bond) for v in roster[u][0][:hand])

    change = sum(phase(u, after[u]) - phase(u, before[u]) for u in CREW)
    return DOSE * (net + change)


def read_pair(roster, before, after, sent, fields):
    raw = [sent[u, v] - sent[v, u] for u, v in BONDS]
    values = [
        corrected(bond, h, roster, before, after, net)
        for bond, h, net in zip(BONDS, fields, raw, strict=True)
    ]
    return raw, values


def infer_pair(values, fields):
    (p_a, p_b), (q_a, q_b) = [[DOSE * h[u] for u in (A, B)] for h in fields]
    det = p_a * q_b - p_b * q_a
    assert det == 25200
    x, y = values
    return (q_b * x - p_b * y) / det, (p_a * y - q_a * x) / det


def recover(roster, before, after, currents, outlet, count):
    """Recover all loads from internal net transfers and one exterior total."""
    extra = {}
    for u in CREW:
        n = (after[u] - before[u]) % 3
        for i in range(3):
            v = roster[u][0][(before[u] + i) % 3]
            extra[u, v] = int(i < n)
    # Full turns at a worker add one payment to every one of its doors.
    rel = {A: 0}
    todo = [A]
    while todo:
        u = todo.pop()
        for v in roster[u][0]:
            if v not in CREW:
                continue
            diff = currents[u, v] - extra[u, v] + extra[v, u]
            k = rel[u] - diff
            if v in rel:
                assert rel[v] == k
            else:
                rel[v] = k
                todo.append(v)
    assert set(rel) == set(CREW)
    contacts = [u for u in CREW if outlet in roster[u][0]]
    base, remainder = divmod(
        count - sum(rel[u] + extra[u, outlet] for u in contacts), len(contacts)
    )
    assert remainder == 0
    visits = {edge: rel[edge[0]] + base + n for edge, n in extra.items()}
    assert min(visits.values()) >= 0
    return Counter(
        {
            u: sum(visits[u, v] - visits.get((v, u), 0) for v in roster[u][0])
            for u in CREW
        }
    )


def check(data, old, original, show):
    roster = {int(u): faces for u, faces in old["roster"].items()}
    outlets, _ = REF["interfaces"](roster)
    assert data["fill"] == old["fill"] and data["warm"] == old["warm"]
    assert data["start"] == old["warm_survey"]
    warm = REF["survey"](data["start"], roster)
    fields = calibration(data, roster, warm, outlets)
    internal = [(u, v) for u in CREW for v in roster[u][0] if v in CREW]
    assert len(internal) == 24 and all(u in roster[v][0] for u, v in internal)
    boundary = Counter({u: sum(v in outlets for v in roster[u][0]) for u in CREW})
    assert sum(boundary.values()) == 15 and boundary[A] == boundary[B] == 2

    def observe(before, after, sent):
        currents = {(u, v): sent[u, v] - sent[v, u] for u, v in internal}
        counts = {v: sum(sent[u, v] for u in CREW) for v in outlets}
        raw, values = read_pair(roster, before, after, sent, fields)
        recovered = [
            recover(roster, before, after, currents, v, counts[v])
            for v in sorted(outlets)
        ]
        assert all(load == recovered[0] for load in recovered)
        return raw, values, recovered[0], currents, counts

    REF["check"](old, original)
    singles = {}
    for key, trial in old["singles"].items():
        _, arm = key.split("/")
        before = REF["survey"](trial["initial"], roster)
        after = REF["survey"](trial["final"], roster)
        sent = tickets(roster, trial["observations"])
        raw, values, load, _, _ = observe(before, after, sent)
        inferred = infer_pair(values, fields)
        assert inferred == (int("A" in arm), int("B" in arm))
        assert load == Counter(A if c == "A" else B for c in arm)
        singles[key] = raw, values
    assert all(
        singles[f"flight/{arm}"] == singles[f"local/{arm}"]
        for arm in ("", "A", "B", "AB")
    )
    z = 32674332
    assert [u for u in CREW if z in roster[u][0]] == [32674335]
    expected_arms = {"blank", "boundary", "all_at_B"}
    expected_arms.update(
        f"{family}/{n}" for family in ("split", "shift") for n in range(6)
    )
    assert set(data["arms"]) == expected_arms
    results = {}
    for key, trial in data["arms"].items():
        after = REF["survey"](trial["final"], roster)
        sent = tickets(roster, trial["paid"])
        raw, values, load, currents, counts = observe(warm, after, sent)
        two = infer_pair(values, fields)
        selected = Counter({u: amount for u, _, amount in trial["admissions"]})
        assert all(
            cut == len(data["warm"][str(u)]) // 2 for u, cut, _ in trial["admissions"]
        )
        assert load == selected
        if key.startswith(("split/", "shift/")):
            n = int(key.split("/")[1])
            assert two == (n, 5 - n)
            expected = Counter({A: n, B: 5 - n})
            assert load == (
                expected + boundary if key.startswith("shift/") else expected
            )
        elif key == "blank":
            assert two == (0, 0) and not +load
        elif key == "boundary":
            assert two == (0, 0) and load == boundary
        else:
            assert key == "all_at_B" and two == (0, 15) and load == Counter({B: 15})
        results[key] = after, sent, currents, counts, raw, values
    for k in ["blank"] + [f"split/{n}" for n in range(6)]:
        compared = "boundary" if k == "blank" else k.replace("split", "shift")
        doors, sent, currents, counts, raw, values = results[k]
        new_doors, new_sent, new_currents, new_counts, new_raw, new_values = results[
            compared
        ]
        assert new_doors == doors and new_currents == currents
        assert new_raw == raw and new_values == values
        assert all(new_sent[u, v] - sent[u, v] == 1 for u in CREW for v in roster[u][0])
        assert all(
            new_counts[v] - counts[v] == sum(v in roster[u][0] for u in CREW)
            for v in outlets
        )
        assert new_counts[z] - counts[z] == 1
    if show:
        print("Single flights, raw crossings and corrected readings ×4032:")
        for arm in ("", "A", "B", "AB"):
            raw, values = singles["flight/" + arm]
            print(arm or "blank", raw, list(map(int, values)))
        for n in range(6):
            print(n, "at A;", list(map(int, results[f"split/{n}"][-1])))
        print("All internal net currents agree on seven additional 15-unit loads.")
        print(
            "All twelve separate exterior witnesses recover every hidden funding vector."
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    comparisons = REF["load"](HERE / "books.json.gz")
    old = REF["load"](HERE.parent / "books.json.gz")
    original = REF["load"](HERE.parents[1] / "reset.json.gz")
    assert set(comparisons) == set(old) == {"0/0", "0/1", "1/0", "1/1"}
    for k, data in comparisons.items():
        check(data, old[k], original[int(k[0])], k == "0/0")
