"""Audit returns using local versions, with every attempt retained by the law."""

from collections import Counter
from dataclasses import dataclass
from hashlib import sha256
import json
from pathlib import Path

from model.executable_model.carrier import federation

from .. import candidate as law, readings

FILE = Path(__file__).with_name("receipts.json")
BASE = 202612220000
NEW = 202612230000
N = 256
START, SINK = 6, 10


def release(board, n, seed, reverse=False):
    balances = [0] * (law.M * board.cells)
    balances[START], balances[SINK] = n, -n
    pages = law.settle(board, balances, seed=seed, reverse=reverse)
    if law.deliver(board, pages, 0) != law.deliver(board, pages, 19):
        raise ValueError("Disputed delivery")
    readings.visits_from_pages(board, pages)
    return pages


def lines(pages):
    """Incident reports. Incoming arrays are grouped by sender, not by receipt."""
    books = [[] for _ in range(law.M * len(pages))]
    for page in pages:
        for r in page["sent"]:
            books[r[0]].append((r[1], r))
        for r in page["received"]:
            books[r[4]].append((r[5], r))
    for home, book in enumerate(books):
        book.sort()
        if any(k != i for i, (k, _) in enumerate(book, 1)):
            raise ValueError("Broken version line")
        books[home] = [r for _, r in book]
    return books


def excursions(pages):
    books = lines(pages)
    cursor = [0] * len(books)
    at = START
    legs = 0
    outside = True
    while at != SINK:
        i = cursor[at]
        row = books[at][i]
        while row[3] != 15:
            i += 1
            row = books[at][i]
        if row[0] != at or row[2] != 1:
            raise ValueError("Trace is not a single surplus")
        if at == START:
            dispatched = row[1]
        elif at < 12:
            outside = False
        cursor[at] = row[1]
        legs += 1
        at = row[4]
        if books[at][cursor[at]] != row:
            raise ValueError("No matching receipt")
        cursor[at] += 1
        if at == START:
            if row[5] != dispatched + 1:
                raise ValueError("Sender moved during the trip")
            yield legs, outside
            legs = 0
            outside = True
    if cursor != list(map(len, books)):
        raise ValueError("Omitted reports")


@dataclass(frozen=True)
class Echo:
    left: int
    outranks: bool
    payments: int
    attempts: int
    ticks: int
    remote: tuple


def direct(pages, reverse):
    """Pair payment numbers from the reports. Never consult the service queue."""
    books = lines(pages)
    number = {}
    for i, book in enumerate(books):
        k = 0
        for row in book:
            if row[0] == i and row[3] == 15:
                number[i, row[1]] = k
                k += 1
    for a, book in enumerate(books):
        if a % 12 in law.MARKS:
            continue
        for row in book:
            if row[0] != a or row[3] != 15 or row[6] != 0:
                continue
            b = row[4]
            if b % 12 in law.MARKS:
                continue
            # At B the entry immediately following receipt is at index row[5].
            end = row[5]
            while books[b][end][0] == b and books[b][end][3] != 15:
                end += 1
            answer = books[b][end]
            if answer[0] != b or answer[4] != a:
                continue
            between = book[row[1] : answer[5] - 1]
            if any(r[0] != a for r in between):
                continue
            left = row[2] - 1
            priority = (a > b) if reverse else (a < b)
            payments = sum(r[3] == 15 for r in between)
            ticks = sum(bool(r[3] & 8) for r in between)
            remote = tuple(r[3] for r in books[b][row[5] : end + 1])
            key = (a, number[a, row[1]], b, number[b, answer[1]])
            yield key, Echo(left, priority, payments, len(between), ticks, remote)


def receipt():
    board = federation(0)
    survey = Counter()
    digests = []
    aggregate = sha256()
    for seed in range(BASE, BASE + N):
        pages = release(board, 1, seed)
        aggregate.update(
            json.dumps(pages, sort_keys=True, separators=(",", ":")).encode()
        )
        trips = list(excursions(pages))
        survey["returning_starts"] += bool(trips)
        for legs, idle in trips:
            survey["returns"] += 1
            survey["two_legs"] += legs == 2
            survey["ten_or_more"] += legs >= 10
            survey["longest"] = max(survey["longest"], legs)
            if idle:
                survey["whole_home_idle"] += 1
                survey["longest_whole_home_idle"] = max(
                    survey["longest_whole_home_idle"], legs
                )
        digests.append(readings.digest(pages))
    counts = [Counter(), Counter()]
    pairs = Counter()
    example = None
    for seed in range(NEW, NEW + N):
        arms = []
        for reverse, total in enumerate(counts):
            pages = release(board, 2, seed, bool(reverse))
            digests.append(readings.digest(pages))
            sample = dict(direct(pages, reverse))
            arms.append(sample)
            for x in sample.values():
                total["eligible"] += 1
                total["funded"] += x.left > 0
                total["funded_first"] += x.left > 0 and x.outranks
                total["clock_advanced"] += x.ticks > 0
                total["remote_wait"] += len(x.remote) > 1
                total["violations"] += x.payments != (x.left if x.outranks else 0)
        normal, reverse = arms
        for key in sorted(normal.keys() & reverse.keys()):
            x, y = normal[key], reverse[key]
            pairs["matched"] += 1
            if x.remote != y.remote:
                raise ValueError("Different reply words on a matched visit")
            pairs["both_funded"] += x.left > 0 and y.left > 0
            pairs["different_ticks"] += x.ticks != y.ticks
            if x.left == y.left and x.ticks != y.ticks:
                pairs["same_funding_different_ticks"] += 1
                if example is None:
                    example = dict(
                        seed=seed,
                        key=list(key),
                        left=x.left,
                        remote=list(x.remote),
                        ticks=[x.ticks, y.ticks],
                    )
    return dict(
        single=dict(survey),
        single_digest=aggregate.hexdigest(),
        normal=dict(counts[0]),
        reverse=dict(counts[1]),
        pairs=dict(pairs),
        example=example,
        pages_sha256=digests,
    )


if __name__ == "__main__":
    result = receipt()
    if result != json.loads(FILE.read_text(encoding="utf-8")):
        raise ValueError("Replay differs")
    result.pop("pages_sha256")
    print(json.dumps(result, indent=2))
