"""Follow both reports through each actual paired ticket and read observer 0."""

from collections import Counter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PEERS = run_path(str(HERE.parent / "peers.py"))
SOURCE = next(p for p in HERE.parents if p.name == "retained_source")
ledger = run_path(str(SOURCE / "shell_balance/wake/reporter/prepaid/exterior/read.py"))
ROUTE = (
    "=1",
    "127919788032",
    "383759364097",
    "511679152128",
    "255839576065",
    "=0",
    "=7",
    "=2",
    "127919788037",
    "127919788060",
)
SENTINEL = "127919788033"


def named(tag, roster):
    if tag.startswith("="):
        return int(tag[1:])
    (home,) = (int(h) for h in roster if h.endswith(tag))
    return home


def one(words, roster, rails, sentinel, launched, split):
    local, _, tickets = ledger["ordered_tickets"](words, roster)
    assert set(t[0] for t in tickets) <= {sentinel, *rails[0], *rails[1]}
    for side, rail in enumerate(rails):
        count = 1 + launched[side]
        for i, (h, dest) in enumerate(zip(rail, rail[1:])):
            entries = local[h]
            if i:
                first_issue = next(j for j, t in enumerate(entries) if t[0] == h)
                prev = rail[i - 1]
                prior = sum(t[:2] == (prev, h) for t in entries[:first_issue])
                if split and side == 0 and i == 1:
                    assert count == 2 and prior == 1
                else:
                    assert prior == count
                count = prior
            delivered = [t for t in entries if t[:2] == (h, dest)]
            assert [t[2] for t in delivered] == list(range(1, count + 1))
            assert all(t in local[dest] for t in delivered)
            assert next(t for t in reversed(entries) if t[0] == h) == delivered[-1]

    # The reader at 0 has only its own opening and incoming doors.
    inbox = [t for t in local[0] if t[1] == 0]
    assert inbox[-1] == (sentinel, 0, 1)
    witnesses = [r[-2] for r in rails]
    assert all(t[0] in witnesses for t in inbox[:-1])
    counts = [sum(t[0] == h for t in inbox[:-1]) for h in witnesses]
    assert all(n in (1, 2) for n in counts)
    request = (0, sentinel, 1)
    assert local[0].index(request) < local[0].index(inbox[-1])
    assert local[sentinel].index(request) < local[sentinel].index(inbox[-1])
    assert all(local[0].index(t) < local[0].index(request) for t in inbox[:-1])
    return tuple(n - 1 for n in counts), len(tickets), len(inbox)


def main():
    load = PEERS["load"]
    books = load(HERE / "books.json.gz")
    survey = load(HERE.parent / "books.json.gz")
    reports = load(HERE.parents[1] / "dates.json.gz")
    for width, collar in books.items():
        roster = collar["roster"]
        path = [named(s, roster) for s in ROUTE]
        sentinel = named(SENTINEL, roster)
        right, left = path[0], path[-1]
        rails = (path[:6], path[5:][::-1])
        (z,) = (h for h in roster if h.endswith("364096"))
        Z = PEERS["target_date"](reports[width]["tests"], z)
        excluded = {
            m[0]
            for trial in reports[width]["tests"].values()
            for report in trial.values()
            for m in report["meters"]
        } | {int(z)}
        assert excluded.isdisjoint({*path, sentinel})
        assert len({*path, sentinel}) == 11
        assert set(roster["0"]["incoming"]) == {r[-2] for r in rails} | {sentinel}
        counters = Counter()
        work, clocks, histogram = [], [], Counter()
        for key, row in collar["rows"].items():
            words = PEERS["survey"](
                survey[width]["runs"][key]["dates/ordinary"]["frames"]
            )
            right_bit = 0 in words[str(right)][:3]
            left_bit = words[str(left)][1] == 1
            assert len(words[str(right)]) >= 3 and len(words[str(left)]) >= 2
            assert (left_bit, right_bit) == tuple(d == "1" for d in Z[key])
            modes = {
                "ordinary": (right_bit, left_bit),
                "other order": (right_bit, left_bit),
                "flip right": (not right_bit, left_bit),
                "flip left": (right_bit, not left_bit),
            }
            if key == "00/00":
                modes.update({"both on": (True, True), "split right": (True, True)})
            assert set(modes) == set(row["shots"])
            for mode, launched in modes.items():
                bits, issued, receipts = one(
                    row["shots"][mode],
                    roster,
                    rails,
                    sentinel,
                    launched,
                    mode == "split right",
                )
                assert bits == ((0, 1) if mode == "split right" else launched)
                counters[mode] += 1
                if mode == "ordinary":
                    histogram[2 ** sum(bits)] += 1
                    work.append(issued)
                    clocks.append(row["opening"]["0"] + receipts)
        assert histogram == {1: 4, 2: 8, 4: 4}
        assert list(counters.values()).count(16) == 4 and sum(counters.values()) == 66
        assert (min(work), max(work)) == ((22, 49) if width == "3" else (20, 53))
        print(
            f"Collar {width}: {sum(counters.values())} matched mounted comparisons. "
            f"Ordinary 0 dates {min(clocks)}–{max(clocks)}, {min(work)}–{max(work)} "
            "actual transfers. Splitting the 2-ticket burst changes (1,1) to (0,1)."
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
