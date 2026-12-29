"""Read the delay from the funded ticket. Compare a separate clock at its recipient."""

from collections import Counter
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
account = runpy.run_path(str(HERE / "accounts.py"))
wire = HERE.parent / "collective_current/flight_clocks/contact_clocks/widths/wire"
ticket = runpy.run_path(str(wire / "tickets.py"))
clock = ticket["clock"]


def issue_checks(books, starts):
    """Check all newly funded issues against each outgoing word and its turn."""
    totals = Counter()
    for h, row in books.items():
        opening, hand = starts[h]
        forecast = list(account["forecasts"](opening, hand, row))
        turn = 0
        received = []
        issued = []
        for outgoing, ports in clock["groups"](row):
            if outgoing:
                # The first three issues are immediate. Additional triples
                # in an uninterrupted run each need one further local turn.
                for i, peer in enumerate(ports):
                    if i % 3 == 0:
                        turn += 1
                    issued.append((turn, peer))
            else:
                received.extend((turn, peer) for peer in ports)
        assert opening >= 1
        assert len(forecast) == len(received)
        assert len(issued) == opening - 1 + len(received)
        for j, p, n, k, _, delay in forecast:
            assert received[j-1][1] == p and issued[n-1][1] == k
            assert issued[n-1][0] == received[j-1][0] + 1 + delay
            totals["collector" if k not in books else "working", delay] += 1
    return totals


def private():
    """Only tickets from 0. No words of 0 are used in the recipient's clock."""
    reads = Counter()
    all_issues = Counter()
    for _, books, starts, _ in account["rows"]("private"):
        all_issues.update(issue_checks(books, starts))
        targets = list(account["forecasts"](*starts[0], books[0]))
        dates = {}
        for h, homes in clock["ZONES"].items():
            assert 0 not in homes
            private_books = clock["subset"](books, homes)
            dates[h] = clock["label"](ticket["network"](private_books))
        for _, _, _, h, last, turns in targets:
            first = last - turns
            assert first >= 1
            base, start = dates[h][0, h, first]
            end, finish = dates[h][0, h, last]
            if base != end:
                reads["disconnected", turns] += 1
                continue
            assert finish - start == 2 * turns
            reads["match", turns] += 1
            if first > 1:
                previous, earlier = dates[h][0, h, first-1]
                if previous == end:
                    assert finish - earlier > 2 * turns
                    reads["moved", turns] += 1
    return all_issues, reads


def incoming(site):
    _, order, words = site
    for word in bytes.fromhex(words):
        if (word & 7) >= 3:
            yield order[(word & 7) - 3], word >> 3


def dates(site):
    """Index the 3 to 0 receipts in units of the separate reference at 5."""
    reference = 0
    for issue, payers in clock["groups"](site):
        if not issue:
            reference += 5 in payers
            if 3 in payers:
                yield reference


def marked():
    readings, control = Counter(), Counter()
    enabled, full = {}, {}
    for (seed, rev, d, mode), books, starts, _ in account["rows"]("marks"):
        issue_checks(books, starts)
        if mode == "on":
            enabled[seed, rev, d] = {h: [w & 7 for w in bytes.fromhex(row[2])]
                                     for h, row in books.items()}
        elif mode == "mute":
            contact_words = {h: [w & 7 for w in bytes.fromhex(row[2])]
                             for h, row in books.items()}
            assert contact_words == enabled[seed, rev, d]
        forecast = next(account["forecasts"](*starts[3], books[3]), None)
        arrivals = [bits for payer, bits in incoming(books[0]) if payer == 3]
        own_dates = list(dates(books[0]))
        assert len(own_dates) == len(arrivals)
        if mode == "mute":
            assert all((bits & 16) == 0 for bits in arrivals)
        observation = (arrivals[d], own_dates[d],
                       [j for j, (p, _) in enumerate(incoming(books[0]), 1) if p == 3][d])
        if mode == "off":
            assert (arrivals[0] & 16) == 0
            assert arrivals[1] & 16
            if d:
                # The mark stays at 6 when its first grant is withheld.
                # 3 pays 6, which then uses the same first door back to 3.
                assert next(incoming(books[6]))[0] == 3
                assert {p for p, _ in list(incoming(books[3]))[:2]} == {0, 6}
                assert observation == full[seed, rev, d]
                assert forecast[-1] == d - 1
                control["replacement"] += 1
            else:
                assert next(incoming(books[3]))[0] == 0
                assert own_dates[0] == 2 and observation != full[seed, rev, d]
                control["late"] += 1
            continue
        assert forecast == (1, 6, 3*d+1, 0, d+1, d)
        assert own_dates[:d+1] == list(range(1, d+2))
        if mode == "on":
            assert arrivals[0] & 16
            full[seed, rev, d] = observation
            readings[d] += 1
    return readings, control


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(private())
    print(marked())
