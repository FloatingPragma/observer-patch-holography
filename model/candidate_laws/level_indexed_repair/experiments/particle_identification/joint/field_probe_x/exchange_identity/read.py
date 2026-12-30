"""Compare the actual X payments with all one-use assignments of their funding."""

import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PI = HERE.parents[2]
OPTICAL = PI / "energy/rest_pair/optical_x"
PANEL = OPTICAL / "mobile_meter/receipt_phase/panel"
X, J, D = 32676889, 32676876, 32676894


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def check_panel():
    meter = run_path(str(PANEL / "read.py"))
    data = load(PANEL / "receipts.json.gz")
    old = load(PANEL.parent / "counts.json.gz")
    checks = [meter["audit"](record, old[key]) for key, record in data.items()]
    assert len(checks) == 2 and checks[0] == checks[1]
    matrix, measured, _, _ = checks[0]
    counts, determinant = meter["solve"](matrix, measured["mixture"])
    assert determinant == 497664 and counts == (5, 0, 7, 7)
    assert measured["Z"] == measured["empty"] == (0, 0, 0, 0)
    # Even a lossless future routing of the two branches into P and Y would
    # identify these spatial deliveries in either origin assignment.
    split = tuple(p + y for _, p, y, _ in matrix)
    assert split == (29, 11, 88, 79)
    assert meter["solve"](matrix, split)[0] == (0, 1, 1, 0)


def check_ticket(ticket, chart, mask):
    u, v, out, inc, debit, credit = ticket
    assert chart[str(u)][0][out % 8] == v
    assert chart[str(v)][1][inc % 8 - 3] == u
    assert 0 <= out % 8 <= 2 and 3 <= inc % 8 <= 5
    assert out // 8 == inc // 8 == mask
    assert debit >= 1 and credit >= 1


def assigned_payments(origin, row, mask):
    """Predict two measured tickets when a specified conserved unit funds each."""
    at_x = {"optical", "probe"}
    output = []
    hand = 0
    for i, selected in enumerate(origin):
        if i == 1:
            at_x.add("fresh")
        assert selected in at_x and len(at_x) == 2
        at_x.remove(selected)
        payee = row["chart"][str(X)][0][hand]
        slot = row["chart"][str(payee)][1].index(X)
        # Both receivers have one prior credit on this preparation.
        output.append([X, payee, 8 * mask + hand, 8 * mask + 3 + slot, i + 1, 2])
        hand = (hand + 1) % 3
    assert len(at_x) == 1
    return output, at_x.pop()


def check_shot(launch, row, bits):
    chart = row["chart"]
    before = row["target_original"]
    assert before == [1, 0, 0, 1]  # holding, ready door, issues, receipts
    assert launch["last"][-2:] == [D, X]
    first_in = bytes.fromhex(launch["capture"][str(X)])
    first_out = bytes.fromhex(launch["capture"][str(D)])[-1]
    assert len(first_in) == 1 and first_in[0] == 3 + chart[str(X)][1].index(D)
    assert first_out == chart[str(D)][0].index(X)
    assert row["before"][2] == [0, {}]

    funded, incident = row["events"][-1]
    mask = 7 if bits != "000" else 0
    assert funded == 0 and incident == row["vacant_ticket"]
    assert incident[:2] == [J, X] and incident[4:] == [1, 2]
    check_ticket(incident, chart, mask)
    page = row["sample"]
    assert page[0] == mask and bool(page[1]) == bool(mask)
    if mask:
        assert list(page[1].values()) == [[33363969, 1]]

    before_report, second_out, after_report = row["report"]
    assert before_report == [0, {}] and after_report == page
    assert row["returns"] == {
        "dark": None,
        "optical": None,
        "probe": None,
        "joint": row["hit"],
    }
    actual = [row["hit"], second_out]
    for ticket in actual:
        check_ticket(ticket, chart, mask)
    # This bound compares distinct outward events; the second receives only
    # one new external grant at X. No new marked receipt at X intervenes.
    assert [t[1] for t in actual] == [J, D] and [t[4] for t in actual] == [1, 2]
    if mask:
        assert sum(t[2] // 8 == mask for t in actual) == 2
        assert sum(w // 8 == mask for w in (first_in[0], incident[3])) == 1

    labels = ("optical", "probe", "fresh")
    assignments = set()
    for first in labels[:2]:
        for second in labels:
            if second != first:
                prediction, retained = assigned_payments((first, second), row, mask)
                assert prediction == actual
                assignments.add((first, second, retained))
    assert len(assignments) == 4 and {a[0] for a in assignments} == {"optical", "probe"}
    return page


def main():
    check_panel()
    cases, prices = load(HERE.parent / "books.json.gz"), load(OPTICAL / "books.json.gz")
    assert len(cases) == 6
    shots = 0
    for key, case in cases.items():
        sense, bits = key.split("/")
        assert case["launch"] == prices[f"{sense}/flight"]["ref"]
        readings = {}
        for order, row in case["panels"].items():
            readings[order] = check_shot(case["launch"], row, bits)
            shots += 1
        assert set(readings) == {"np", "pn"}
        assert (readings["pn"] != readings["np"]) == (bits != "000")
        if bits != "000":
            other = cases[f"{sense}/{'142' if bits == '124' else '124'}"]
            assert readings["pn"] == other["panels"]["np"]["sample"]
    assert shots == 12
    print(
        "Four source columns resolved. Twelve X encounters; four funding assignments in each."
    )
    print(
        "Eight marked encounters: one marked arrival at X, two separate marked payouts."
    )


if __name__ == "__main__":
    assert __debug__
    main()
