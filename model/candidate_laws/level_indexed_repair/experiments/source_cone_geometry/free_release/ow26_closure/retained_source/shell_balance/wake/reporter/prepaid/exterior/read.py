"""Read the first science signal at 20 and order it against the B/C job readings."""

from collections import Counter, defaultdict
from graphlib import TopologicalSorter
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
COMMON = run_path(str(HERE.parent / "read.py"))
quote = COMMON["BASE"]["quote"]


def ordered_tickets(words, roster):
    """Identify each directed payment by its occurrence on that directed edge."""
    local = {}
    prior = defaultdict(set)
    issued, received = {}, {}
    for name, raw in words.items():
        home = int(name)
        seen = Counter()
        journal = []
        for word in bytes.fromhex(raw):
            port = word % 8
            assert port < 6
            if port < 3:
                pair = (home, roster[name]["doors"][port])
                book = issued
            else:
                pair = (roster[name]["incoming"][port - 3], home)
                book = received
            seen[pair] += 1
            event = (*pair, seen[pair])
            assert event not in book
            book[event] = word >> 3
            if journal:
                prior[event].add(journal[-1])
            else:
                prior[event]
            journal.append(event)
        local[home] = journal
    assert issued == received
    assert len(list(TopologicalSorter(prior).static_order())) == len(issued)
    return local, prior, issued


def first_response(local, marks):
    journal = local[20]
    at = next(i for i, e in enumerate(journal) if e[1] == 20 and marks[e] & 16)
    arrival, issue = journal[at : at + 2]
    assert arrival[:2] == (23, 20) and issue[0] == 20 and marks[issue] == 16
    return issue, sum(e[1] == 20 for e in journal[: at + 1])


def check():
    data = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    original = json.loads(gzip.decompress((HERE.parent / "books.json.gz").read_bytes()))
    roster = data["roster"]
    _, b, c = data["homes"]
    assert data["donors"] == original["donors"] and not data["collectors"]
    for donor, target in zip(data["donors"], (b, c), strict=True):
        row = data["rows"][str(donor)]

        def costs(prices):
            return tuple(quote(prices, h, roster) for h in (b, c))

        for n in range(4):
            shot = row["trials"][str(n)]
            plain = shot["plain"]
            tagged = shot["tagged"]
            assert plain["loss"] == tagged["loss"] == 0
            history, _, tags = ordered_tickets(plain["words"], roster)
            local, prior, marks = ordered_tickets(tagged["words"], roster)
            assert local == history and all(tag == 0 for tag in tags.values())
            before = (2, 2) if not n else ((1, 2) if target == b else (2, 1))
            assert costs(shot["before"]) == before
            contrast = n == 3 and target == b
            assert costs(shot["after"]) == ((1, 1) if contrast else before)
            event, since = first_response(local, marks)
            assert event == (20, 23 if contrast else 115, 1)
            assert shot["start"]["20"] + since == (2 if contrast else 1)
            if contrast:
                # Use actual identity and local succession, independent of the simulator schedule.
                chain = [
                    (20, 23, 1),
                    (23, 20, 2),
                    (20, 27, 1),
                    (27, 30, 1),
                    (30, b, 1),
                    (b, 2, 1),
                    (2, 7, 1),
                    (7, 2, 1),
                    (2, c, 1),
                ]
                assert all(x in prior[y] for x, y in zip(chain, chain[1:]))
                assert local[c] == [chain[-1]]
                assert all(marks[e] == 16 for e in chain)
            elif target == c and n == 3:
                assert not local.get(b) and not local.get(c)
        joint, _, marks = ordered_tickets(row["joint"], roster)
        event, since = first_response(joint, marks)
        assert event[1] == 115 and since == 1
        assert costs(row["prices"]) == ((1, 1) if target == b else (2, 1))
        # Common grant totals give the same directed counts even when the
        # sequence changes which response comes first in the receiver's book.
        pieces = Counter()
        for record, chart in (
            (
                original["rows"][str(donor)]["budgets"]["3"]["shots"]["plain"],
                original["roster"],
            ),
            (row["trials"]["3"]["plain"], roster),
        ):
            pieces.update(
                {
                    (u, v): n
                    for (u, v, _), n in COMMON["audit"](record["words"], chart).items()
                }
            )
        assert pieces == Counter((u, v) for u, v, _ in marks)
    print("20's issue to 23 precedes the first fresh receipt at C on the B arm.")
    print(
        "With C occupied, 20 pays 115 while the two source prices persist throughout."
    )
    print("Both simultaneous source and science budgets give 115 first.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
