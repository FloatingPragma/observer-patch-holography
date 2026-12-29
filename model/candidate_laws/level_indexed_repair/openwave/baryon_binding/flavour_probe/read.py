"""Infer conserved currents from the paid contact survey and locate them from purchases."""

import argparse
from collections import Counter
import gzip
from itertools import product, pairwise
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
RELEASE = runpy.run_path(str(HERE.parent / "release/read.py"))
SITES = range(38)


def compressed(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def basis(chart, p):
    matrix = [
        [(3 * int(u == v) - doors.count(v)) % p for v in SITES]
        for u, doors in enumerate(chart)
    ]
    pivots = []
    for col in SITES:
        r = len(pivots)
        pivot = next((i for i in range(r, len(chart)) if matrix[i][col]), None)
        if pivot is None:
            continue
        matrix[r], matrix[pivot] = matrix[pivot], matrix[r]
        factor = pow(matrix[r][col], -1, p)
        matrix[r] = [x * factor % p for x in matrix[r]]
        for i, row in enumerate(matrix):
            if i != r and row[col]:
                matrix[i] = [
                    (a - row[col] * b) % p for a, b in zip(row, matrix[r], strict=True)
                ]
        pivots.append(col)
    out = []
    for c in SITES:
        if c in pivots:
            continue
        q = [0] * len(chart)
        q[c] = 1
        for i, pivot in enumerate(pivots):
            q[pivot] = -matrix[i][c] % p
        assert all(
            (3 * q[u] - sum(q[v] for v in ns if v is not None)) % p == 0
            for u, ns in enumerate(chart)
        )
        out.append(q)
    return out


def current(chart, positions, q, p):
    result = []
    for u, (units, door) in enumerate(positions):
        rotor = sum(q[u] - (0 if v is None else q[v]) for v in chart[u][:door])
        result.append((q[u] * units + rotor) % p)
    return result


def difference(a, b, p):
    return [(x - y) % p for x, y in zip(a, b, strict=True)]


def analyze_panel(raw, calibration, old):
    chart = RELEASE["SURVEY"]["survey"](calibration)
    priority = calibration["priority"]

    def tickets(frame):
        return RELEASE["tickets"](frame, chart, priority)

    def prices(panel):
        positions = []
        assert len(panel) == len(chart)
        for u, (free, cost, frame) in enumerate(panel):
            ledger = tickets(frame)
            assert free >= 0 and cost in (1, 2) and (not free or cost == 1)
            assert sum(ledger.values()) == free + 1 and all(a == u for a, b in ledger)
            seq = bytes.fromhex(frame[str(u)])
            start = seq[0]
            assert start < 3 and list(seq) == [(start + j) % 3 for j in range(free + 1)]
            positions.append((free + 2 - cost, start))
        return positions

    def verify_payment(before, after, frame, grants):
        ledger = tickets(frame)
        for u in SITES:
            sent = sum(n for (a, b), n in ledger.items() if a == u)
            arrived = sum(n for (a, b), n in ledger.items() if b == u)
            h, k = before[u]
            assert after[u] == (h + grants.get(u, 0) + arrived - sent, (k + sent) % 3)
        return ledger

    def measured(bank, base, q, p):
        return difference(current(chart, bank, q, p), current(chart, base, q, p), p)

    def total(bank, base, q, p):
        return sum(measured(bank, base, q, p)) % p

    ter = basis(chart, 3)
    five = basis(chart, 5)
    family = {
        tuple(sum(c * x for c, x in zip(coeff, local)) % 5 for local in zip(*five))
        for coeff in product(range(5), repeat=len(five))
    }
    assert (len(ter), len(five), len(family)) == (8, 3, 125)
    assert all(q[5] == q[4] and q[0] == 0 for q in family)
    assert all((q[0] + q[16] + q[8]) % 3 == 0 for q in ter)
    modes = []
    for values in ((1, 1), (1, 4)):
        candidates = [q for q in family if (q[16], q[8]) == values]
        assert len(candidates) == 5
        (q,) = [q for q in candidates if q[2] == 0]
        modes.append(q)
    equal, signed = modes
    assert [(equal[u], signed[u]) for u in (0, 16, 8, 5, 4)] == [
        (0, 0),
        (1, 1),
        (1, 4),
        (4, 0),
        (4, 0),
    ]
    opening = prices(raw["opening"])
    assert [h for h, _ in opening] == [1] * len(chart)
    signatures = set()
    ternary = set()
    for label, record in raw["triples"].items():
        n0, n16, n8 = map(int, label)
        state = prices(record)
        verify_payment(opening, state, {}, dict(zip((0, 16, 8), (n0, n16, n8))))
        a, b = (total(state, opening, q, 5) for q in modes)
        assert (3 * (a + b) % 5, 3 * (a - b) % 5) == (n16, n8)
        signatures.add((a, b))
        ternary.add(tuple(total(state, opening, q, 3) for q in ter))
    assert len(raw["triples"]) == len(signatures) == 10 and len(ternary) == 3

    arrivals = {}
    local_capture = {}
    budgets = {}
    for name, row in raw["cases"].items():
        inputs = {"three": [0, 16, 8], "sham": []}.get(name)
        if inputs is None:
            inputs = [int(name)]
        funded, cap = prices(row["before"]), prices(row["capture"])
        verify_payment(opening, funded, {}, Counter(inputs))
        assert verify_payment(funded, cap, row["incoming"], {}) == Counter(
            (u, 5) for u in inputs
        )
        source = [sum(q[u] for u in inputs) % 5 for q in modes]
        assert [total(cap, opening, q, 5) for q in modes] == source
        if name in ("16", "8"):
            donor = int(name)
            b = measured(cap, opening, signed, 5)
            assert {u: v for u, v in enumerate(b) if v} == {donor: signed[donor]}
            a = measured(cap, opening, equal, 5)
            assert {u: v for u, v in enumerate(a) if v} == {donor: 2, 5: 4}
            local_capture[name] = [a[5], b[5]]
        for setting, arm in row["selections"].items():
            load, post = prices(arm["loaded"]), prices(arm["final"])
            grants = {"load": {5: 2}, "park": {4: 2}, "off": {}}[setting]
            verify_payment(cap, load, {}, grants)
            outgoing = verify_payment(load, post, arm["out"], {})
            assert arm["stop"] == 8 and arm["paid"] == outgoing.total() == len(
                inputs
            ) + (2 if setting == "load" else 0)
            assert all(u == 5 for u, v in outgoing)
            assert post[5][0] == 1
            if name in ("16", "8"):
                budgets.setdefault(name, {})[setting] = arm["paid"]
            for i, q in enumerate(modes):
                predicted = (source[i] + sum(n * q[u] for u, n in grants.items())) % 5
                assert (
                    total(load, opening, q, 5)
                    == total(post, opening, q, 5)
                    == predicted
                )
                delta = measured(post, load, q, 5)
                for v in chart[5]:
                    assert delta[v] == outgoing[5, v] * q[v] % 5
        arrived, final = prices(row["at4"]), prices(row["final"])
        flight = verify_payment(cap, arrived, row["flight"], {})
        tail = verify_payment(arrived, final, row["after"], {})
        assert sum(n for (a, v), n in (flight + tail).items() if v is None) == len(
            inputs
        )
        assert [total(final, opening, q, 5) for q in modes] == source
        assert [total(arrived, opening, q, 5) for q in modes] == source
        assert all(x >= 3 for x in bytes.fromhex(row["flight"].get("4", "")))
        arrivals[name] = sorted(
            priority[4][x - 3] for x in bytes.fromhex(row["flight"].get("4", ""))
        )
    assert arrivals == {"0": [9], "16": [1], "8": [17], "three": [1, 9, 17], "sham": []}
    assert budgets["16"] == budgets["8"] == {"load": 3, "park": 1, "off": 1}
    assert raw["cases"]["three"]["flight"] == old["7/three"]["release"]
    assert (
        raw["cases"]["16"]["selections"]["load"]["out"]
        == raw["cases"]["8"]["selections"]["load"]["out"]
    )
    primed = raw["primed"]
    pre, settled = prices(primed["before"]), prices(primed["opening"])
    assert verify_payment(pre, settled, primed["pilot"], {0: 1}) == Counter(
        {(0, 5): 1, (5, 8): 1}
    )
    assert [u for u in SITES if settled[u] != opening[u]] == [0] and settled[0][0] == 1
    for name, row in primed["cases"].items():
        u = int(name)
        cap, at = prices(row["at5"]), prices(row["at4"])
        assert verify_payment(settled, cap, row["capture"], {u: 1}) == Counter(
            {(u, 5): 1}
        )
        paid = verify_payment(cap, at, row["flight"], {})
        assert paid == Counter(pairwise((5, 0, 3, 6, 9, 4)))
        assert cap[5][0] == at[4][0] == 2
        assert [total(at, settled, q, 5) for q in modes] == [1, signed[u]]
    left, right = (primed["cases"][k] for k in ("16", "8"))
    assert left["flight"] == right["flight"] and left["at4"][4] == right["at4"][4]
    one, two = (prices(row["at4"]) for row in (left, right))
    assert [u for u in SITES if one[u] != two[u]] == [8, 16]
    retained = {}
    for u in (16, 8):
        destinations = []
        for row in (left, right):
            free, cost, book = row["at4"][u]
            assert (free, cost) == (0, 1)
            (payee,) = tickets(book).elements()
            sender, destination = payee
            assert sender == u
            destinations.append(destination)
        retained[str(u)] = destinations
    assert retained == {"16": [19, 5], "8": [5, 25]}
    return dict(
        ternaryDimensions=len(ter),
        fiveDimensions=len(five),
        ternaryClasses=len(ternary),
        fiveClasses=len(signatures),
        fiveChoices=len(family),
        localCapture=local_capture,
        outletSigned=[signed[u] for u in (16, 8)],
        workAt5=budgets["16"],
        ordinaryPayers=arrivals,
        matchedPath=[5, 0, 3, 6, 9, 4],
        terminalPrice=left["at4"][4][:2],
        distinguishingHomes=[8, 16],
        paidSourceQuery=retained,
    )


def analyze():
    source = compressed(HERE / "books.json.gz")
    cal = compressed(HERE.parents[1] / "confinement/junction/books.json.gz")
    old = compressed(HERE.parent / "release/books.json.gz")
    result = analyze_panel(source["ordinary"], cal["ordinary"], old["ordinary"])
    assert result == analyze_panel(source["reversed"], cal["reversed"], old["reversed"])
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--record", action="store_true")
    if not __debug__:
        p.error("Enable assertions")
    result = analyze()
    dest = HERE / "readings.json"
    frozen = json.dumps(result, indent=2) + "\n"
    if p.parse_args().record:
        with dest.open("x") as f:
            f.write(frozen)
    assert dest.read_text() == frozen
    print(result)
