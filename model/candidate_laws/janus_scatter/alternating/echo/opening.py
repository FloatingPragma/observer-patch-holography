"""Forecast first changes on ordinary Agreement releases from receipt one."""

from hashlib import sha256
import json
from multiprocessing import Pool
from pathlib import Path
import sys

from . import chart, fit, receipt
from ... import law, order, reader


def predict(contacts, wiring, table, first, stop):
    """No pages from the test beyond the decoded first triples."""
    history = [first]
    odd = []
    for r in range(stop):
        for h, row in enumerate(history[r]):
            if sum(x != 0 for x in row) % 2:
                odd.append((r, h))
        outgoing = [x for row in history[r] for x in table[row]]
        # Matching is reciprocal. The peer of a receiving slot sent its report.
        history.append(tuple(tuple(outgoing[j] for j in wiring[i:i+3])
                             for i in range(0, len(wiring), 3)))
    return tuple(history), receipt.nearest(contacts, odd, stop)


def ordinary(kernel, pool, level, first, count, digest):
    near = law.network.levels()[level][0].across.tolist()
    wiring = reader.wiring(near)
    schedule = [(i, None) for i in range(first, first+count)]
    for line, data in order.verified(kernel, "agreement", schedule, pool, level=level):
        if data["near"] != near or len(data["books"][0]) != (7, 13)[level]:
            raise ValueError("Wrong screen")
        digest.update(line)
        yield wiring, data["books"]


def train(kernel, pool, records):
    small, large = sha256(), sha256()
    table = fit.dictionary(
        (chart.inputs(books[0], row[0], r), chart.slots(books[0][r][0]))
        for row, books in ordinary(kernel, pool, 0, 48500000, 128, small)
        for r in range(1, 6))
    near = law.network.levels()[1][0].across.tolist()
    contacts = receipt.calibrate(kernel, pool, near, 1, records[1]["calibration"])
    sent, heard = [], []
    for row, books in ordinary(kernel, pool, 1, 48501000, 128, large):
        sent.append(tuple(x for book in books for x in chart.slots(book[1][0])))
        heard.append(tuple(x for h, book in enumerate(books) for x in chart.inputs(book, row[h], 2)))
    wiring = fit.match(sent, heard)
    if any(sorted(j//3 for j in wiring[3*h:3*h+3]) != peers for h, peers in enumerate(contacts)):
        raise ValueError("Two measurements give different neighbours")
    for record, digest in zip(records, (small, large), strict=True):
        if record["ordinary"]["books"] != digest.hexdigest():
            raise ValueError("Different ordinary releases")
    return contacts, wiring, table


def experiment(kernel):
    records = json.loads(Path(__file__).with_name("receipt.json").read_text())
    digest = sha256()
    errors = [[0, 0], [0, 0]]
    with Pool(8) as pool:
        contacts, wiring, table = train(kernel, pool, records)
        for row, books in ordinary(kernel, pool, 1, 48700000, 256, digest):
            first = tuple(chart.inputs(b, row[h], 1) for h, b in enumerate(books))
            erased = tuple(tuple(abs(x) for x in sites) for sites in first)
            guesses = [predict(contacts, wiring, table, opening, 11) for opening in (first, erased)]
            truth, _ = chart.measure(row, books)
            observed = [receipt.observe(book) for book in books]
            for total, (hist, counts) in zip(errors, guesses, strict=True):
                total[0] += sum(receipt.errors(a, b) for r in range(1, 12)
                                for a, b in zip(hist[r], truth[r], strict=True))
                total[1] += receipt.errors(counts, observed)
    return dict(books=digest.hexdigest(), bookings=256, errors=errors)


if __name__ == "__main__":
    print(json.dumps(experiment(sys.argv[1]), indent=2))
