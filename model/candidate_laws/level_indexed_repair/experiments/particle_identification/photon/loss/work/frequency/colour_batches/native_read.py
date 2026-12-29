"""Independently date both ends of each purchase and separate the two-task exposure."""

from collections import defaultdict
import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
RECEIVER = 3432
DONORS = (3249, 3251)
DOSES = (0, 2, 3, 4, 5)


def load(path):
    with gzip.open(path, "rt") as file:
        return json.load(file)


def phase(words, opening, balances, credit, debit):
    sent, received = defaultdict(list), defaultdict(list)
    records = defaultdict(list)
    for subject, raw in words.items():
        u = int(subject)
        page = opening[u]
        for w in bytes.fromhex(raw):
            k, mask = w % 8, w >> 3
            assert k < 6
            if k < 3:
                assert balances[u] > 1
                assert k == (page["hand"] + debit[u] - page["issue"]) % 3
                v = page["doors"][k]
                debit[u] += 1
                balances[u] -= 1
                sent[u, v].append(mask)
                records[u].append(("out", v, debit[u], credit[u]))
            else:
                v = page["priority"][k - 3]
                credit[u] += 1
                balances[u] += 1
                received[v, u].append(mask)
                records[u].append(("in", v, debit[u], credit[u]))
    assert sent == received
    return records


def score():
    data = load(HERE / "books.json.gz")
    opening = {int(u): r for u, r in data["opening"].items()}
    earlier = load(
        HERE.parents[4]
        / "propagation/ordinary_front/single_issue/unprepared/concurrent_clock/books.json.gz"
    )
    # On the earlier clock trial compare the two single-inlet exposures at the
    # same receiver, before the controlled batch funding below.
    for trial, payer in (("stop-science", 3251), ("stop-reference", 3249)):
        single = earlier[f"caught25/{trial}"]["books"][str(RECEIVER)]
        (word,) = bytes.fromhex(single["words"])
        assert single["credit"] + 1 == 1380 and word >> 3 == 31
        assert 3 <= word % 8 < 6 and single["priority"][word % 8 - 3] == payer
    reference = earlier["2410/both"]["books"]
    for u in (1582, 3249, 3251, 3432):
        assert all(
            opening[u][k] == reference[str(u)][k]
            for k in ("address", "issue", "credit", "doors", "priority")
        )
    assert (opening[1582]["credit"], opening[1582]["stock"]) == (803, 2)
    assert all(opening[u]["stock"] == 1 for u in (RECEIVER, *DONORS))
    expected = {f"{u}/{n}" for u in (*DONORS, RECEIVER) for n in DOSES}
    assert set(data["rows"]) == expected
    full = {}
    limited_outputs = {}
    for u in (*DONORS, RECEIVER):
        for n in DOSES:
            row = data["rows"][f"{u}/{n}"]
            balances = {j: p["stock"] for j, p in opening.items()}
            credit = {j: p["credit"] for j, p in opening.items()}
            debit = {j: p["issue"] for j, p in opening.items()}
            assert row["grant"] == (n if u == RECEIVER else 3 * n)
            balances[u] += row["grant"]
            delivery = phase(row["delivery"], opening, balances, credit, debit)
            if u == RECEIVER:
                assert not delivery
            else:
                page = opening[u]
                cycle = page["doors"][page["hand"] :] + page["doors"][: page["hand"]]
                assert cycle[0] == RECEIVER
                assert [r[1] for r in delivery[u]] == cycle * n
                assert all(r[0] == "out" for r in delivery[u])
                assert [r[1] for r in delivery[RECEIVER]] == [u] * n
                assert balances[u] == 1
            assert balances[RECEIVER] == n + 1
            assert row["firstOffers"] == [n > 0, n > 1]
            first = phase(row["limited"], opening, balances, credit, debit)
            later = phase(row["remainder"], opening, balances, credit, debit)
            assert len(first[RECEIVER]) == min(n, 2)
            assert len(later[RECEIVER]) == max(0, n - 2)
            all_issues = first[RECEIVER] + later[RECEIVER]
            assert all(r[0] == "out" for r in all_issues)
            # Independently identify all payees and check that nobody else paid.
            for records in (first, later):
                assert all(
                    r[0] == "in"
                    for j, ev in records.items()
                    if j != RECEIVER
                    for r in ev
                )
            assert balances[RECEIVER] == 1 and row["closedByRefusal"]
            assert (
                credit[1582] == opening[1582]["credit"]
                and debit[1582] == opening[1582]["issue"]
            )
            full[u, n] = [r[1] for r in all_issues]
            limited_outputs[u, n] = [r[1] for r in first[RECEIVER]]
    for n in DOSES:
        assert full[3249, n] == full[3251, n] == full[RECEIVER, n]
        assert len(full[RECEIVER, n]) == n
    for u in (*DONORS, RECEIVER):
        assert all(limited_outputs[u, n] == [3249, 3621] for n in (2, 3, 4, 5))
    return {n: full[RECEIVER, n] for n in DOSES}


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print("Signed payees, both inlets and local standard:", score())
