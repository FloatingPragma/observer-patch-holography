"""Verify admissible local funding, every signed ticket, causal order and final clearance."""

from collections import Counter, defaultdict, deque
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PREP = run_path(str(HERE.parent / "protocol.py"))
ORDER = run_path(str(HERE.parents[1] / "clock_order.py"))["order"]


def tickets(record, stock, roster, sink):
    payments, receipts = {}, {}
    before = Counter()
    after = defaultdict(list)

    def precedes(event, later):
        before[later] += 1
        after[event].append(later)

    for key in record["books"].keys() | record["grants"].keys():
        home = int(key)
        words = bytes.fromhex(record["books"].get(key, ""))
        local = stock[home]
        grants = {cut: sum(batch) for cut, *batch in record["grants"].get(key, [])}
        assert all(0 <= cut <= len(words) for cut in grants)
        issued, taken = Counter(), Counter()
        clock = 0
        for cut in range(len(words) + 1):
            local += grants.get(cut, 0)
            if cut == len(words):
                break
            op = words[cut]
            page = cut + 1
            event = home, page
            before[event] += 0
            if page > 1:
                precedes((home, page - 1), event)
            if 0 <= op < 3:
                assert local >= 2
                dest = roster[home][0][op]
                assert dest != sink
                local -= 1
                issued[dest] += 1
                payments[home, dest, issued[dest]] = page, clock
            else:
                assert 3 <= op < 6
                payer = roster[home][1][op - 3]
                local += 1
                clock += 1
                taken[payer] += 1
                receipts[payer, home, taken[payer]] = page, clock
        assert local in (0, 1)
    assert payments.keys() == receipts.keys()
    for edge, (issue, _) in payments.items():
        u, v, _ = edge
        receipt, _ = receipts[edge]
        precedes((u, issue), (v, receipt))
    # A topological traversal checks consistency across *all* observer books,
    # including events outside the two clock stations. Its step count is no date.
    ready = deque(event for event, n in before.items() if not n)
    visited = 0
    while ready:
        event = ready.popleft()
        visited += 1
        for later in after[event]:
            before[later] -= 1
            if not before[later]:
                ready.append(later)
    assert visited == len(before)
    return payments, receipts


def main():
    if not __debug__:
        raise SystemExit("Enable assertions.")
    cases = PREP["cases"]()
    stock, _, roster, sink, _ = PREP["PREP"]["survey"]()
    records = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    assert records.keys() == cases.keys()
    total = 0
    for name, (home, prefix) in cases.items():
        record = records[name]
        assert record["grants"] == {"9": [[0, 1]], str(home): [[len(prefix), 2]]}
        assert bytes.fromhex(record["books"][str(home)])[:len(prefix)] == bytes(prefix)
        pay, receive = tickets(record, stock, roster, sink)
        links = ORDER(record["books"], pay, receive)
        assert {u for (u, _), _ in links} <= {35, 18}
        total += len(pay)
    print(f"Verified {len(cases)} two-unit purchases and {total} fully paired payments. "
          "Every local book clears, with a joint acyclic record order.")


if __name__ == "__main__":
    main()
