"""Recover mixer clock reports from ordered local notebooks and matched payments."""

from collections import Counter
from fractions import Fraction
from graphlib import TopologicalSorter
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
decode = runpy.run_path(str(HERE.parent / "read.py"))["decode"]
OUTPUTS = (1301, 1311)
MIXER = 1676
OPENINGS = ("42", "2", "15", "0")
TIMINGS = ("same", "apart", "clear")


def clock_reports(local):
    dependencies = {}
    issues, receipts = {}, {}
    for u, book in local.items():
        used = Counter()
        for incoming, v, _, _, i in book:
            event = (u, i)
            dependencies[event] = [(u, i - 1)] if i > 1 else []
            used[incoming, v] += 1
            payer, payee = (v, u) if incoming else (u, v)
            ticket = payer, payee, used[incoming, v]
            (receipts if incoming else issues)[ticket] = event
    for ticket, receipt in receipts.items():
        dependencies[receipt].append(issues[ticket])

    latest = {}
    for u, i in TopologicalSorter(dependencies).static_order():
        incoming, _, _, credit, _ = local[u][i - 1]
        inherited = max((latest[v] for v in dependencies[u, i]), default=0)
        latest[u, i] = credit if u == MIXER and incoming else inherited
    return tuple(
        tuple(latest[u, e] for incoming, _, _, _, e in local.get(u, ()) if incoming)
        for u in OUTPUTS
    )


def survey(analyzer):
    fname = "books.json.gz" if analyzer == "primary" else "held-books.json.gz"
    data = json.loads(gzip.decompress((HERE.parent / fname).read_bytes()))
    roster = {int(k): v for k, v in data["doors"].items()}
    rows, predictions = {}, {}
    for key, case in data["shots"].items():
        opening, timing, *tags = key.split("/")
        tag = tags[0] if tags else "different"
        local, collected, _ = decode(case["books"], roster, 653)
        words = tuple(bytes.fromhex(case["books"].get(str(u), "")) for u in OUTPUTS)
        raw = tuple(bytes(v % 8 for v in w) for w in words)
        stamps = tuple(
            tuple(c["credit"] for c in collected if c["gate"] == u) for u in OUTPUTS
        )
        marks = clock_reports(local)
        assert 0 not in local
        first = next(e for e in local[MIXER] if not e[0])
        assert first[3] == (2 if timing == "same" else 1)
        for u, report in zip(OUTPUTS, marks):
            for site, clock in ((MIXER, list(report)), (0, [0] * len(report))):
                label = f"{analyzer}/{opening}/{timing}/{u}/{site}"
                assert predictions.setdefault(label, clock) == clock
        rows[opening, timing, tag] = stamps, raw, words, marks
    return predictions, rows


def verify_counts(analyzer, rows):
    tags = (
        ("blank", "same", "different", "swap")
        if analyzer == "primary"
        else ("different",)
    )
    solo_tag = "blank" if analyzer == "primary" else "different"
    limits = tuple(
        max(n for o in OPENINGS for m in ("A", "B") for n in rows[o, m, solo_tag][0][i])
        for i in range(2)
    )
    assert limits == (1, 1)
    for o in OPENINGS:
        for tag in tags:
            matched = [rows[o, m, tag] for m in TIMINGS]
            assert all(r[:2] == matched[0][:2] for r in matched)
            for stamps, _, _, _ in matched:
                assert not all(
                    any(n <= bound for n in ns) for bound, ns in zip(limits, stamps)
                )
            if tag in ("blank", "same"):
                assert all(r[2] == matched[0][2] for r in matched)
            else:
                assert len({r[2] for r in matched}) == 2


def accuracy(rows, tag, modes, extract):
    # Optimal success for uniformly enrolled openings and timings. Include both
    # reporters only in the explicitly pooled comparisons.
    counts = {}
    for o in OPENINGS:
        for m in modes:
            word = extract(rows[o, m, tag])
            counts.setdefault(word, Counter())[m] += 1
    return Fraction(
        sum(max(c.values()) for c in counts.values()), len(modes) * len(OPENINGS)
    )


def main():
    delivered = json.loads((HERE / "delivered.json").read_text())
    predictions = {}
    for analyzer in ("primary", "held"):
        records, rows = survey(analyzer)
        predictions.update(records)
        verify_counts(analyzer, rows)
        tag = "blank" if analyzer == "primary" else "different"
        # Select the witness by the collecting port in a solo exposure.
        sub = ("42", "0")
        for solo in ("A", "B"):
            standards = [rows[o, solo, tag][0] for o in sub]
            assert standards == [((1,), ()), ((), (1,))]
        for m in TIMINGS:
            splits = []
            for o, port in zip(sub, (0, 1)):
                stamps, _, _, marks = rows[o, m, tag]
                assert stamps[port][0] == 1
                assert marks[port][0] == (2 if m == "same" else 1)
                splits.append(all(stamps))
            assert splits == [False, True]
        for o in OPENINGS:
            print(analyzer, o)
            for m in TIMINGS:
                stamps, _, _, marks = rows[o, m, tag]
                print(f"  {m:>5}: collections {stamps}, mixer clock {marks}")
        for modes in (("same", "clear"), ("same", "apart"), TIMINGS):
            scores = [
                accuracy(rows, tag, modes, f)
                for f in (
                    lambda r: r[1],
                    lambda r: tuple(m[:1] for m in r[3]),
                    lambda r: r[3],
                )
            ]
            print(modes, "unmarked words, first and all mixer reports:", *scores)
            assert scores[0] == Fraction(1, len(modes))
            target = Fraction(7, 12) if len(modes) == 3 else Fraction(7, 8)
            assert scores[1:] == [target, target]
        for mode in ("A", "B"):
            assert rows["2", mode, tag][3][1][0] == 2
    assert predictions == delivered and len(delivered) == 160
    print(
        "Every delivered clock reading agrees with the causal order of the paid tickets."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
