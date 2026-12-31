"""Audit the sealed pulse trials. Only the two input letters enter calibration."""

from collections import Counter
import gzip
from hashlib import sha256
from itertools import groupby
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE / "period.py"))
PIN = "d2333907b6effb2d496c25a5d982016263a8476363477c274fdfaaee79379f51"


def archive():
    raw = (HERE / "pulses.json.gz").read_bytes()
    assert sha256(raw).hexdigest() == PIN
    rows = json.loads(gzip.decompress(raw))
    assert [(r["seed"], r["reverse"]) for r in rows] == [
        (seed, flip) for seed in (1477, 31091) for flip in (False, True)]
    return rows


def letters(word, priority):
    """What remains at the reader after removing all dates, separators and third payers."""
    labels = {520: "L", 524: "R"}
    return "".join(labels.get(priority[op-3], "") for op in (w % 8 for w in word) if op >= 3)


def tickets(row, trial):
    """A ticket is (sender, receiver, directed ordinal). Retain local order and payload."""
    sending, hearing, books = {}, {}, {}
    for key, raw in trial["words"].items():
        u = int(key)
        doors, priority = row["contacts"][key]
        if u in P["DOORS"]:
            assert tuple(doors) == P["DOORS"][u]
        seen = Counter()
        book = []
        for value in bytes.fromhex(raw):
            mask, op = divmod(value, 8)
            edge = (u, doors[op]) if op < 3 else (priority[op-3], u)
            seen[edge] += 1
            ticket = (*edge, seen[edge])
            (sending if op < 3 else hearing)[ticket] = mask
            book.append(ticket)
        books[u] = book
    shared = sending.keys() & hearing.keys()
    assert all(sending[t] == hearing[t] for t in shared)
    return books, shared


def blocks(books, u, powered=False):
    """Return received tickets and the immediately following issues in local order."""
    incoming = {}
    for is_input, stream in groupby(books[u], lambda t: t[1] == u):
        group = list(stream)
        if is_input:
            incoming = {t[0]: t for t in group}
            assert len(incoming) == len(group)
        else:
            # At the funded counters a run of six payments with no intervening
            # receipt is two triples. The first triple serves the preceding intake.
            for i in range(0, len(group), 3):
                issues = group[i:i+3]
                if not powered:
                    assert i == 0
                yield incoming, {t[1]: t for t in issues}
                incoming = {}


def compare(books, shared, long=False):
    """Make two independent maps from matched tickets to each reference count."""
    sensor, reference, limit = (514, 261, 312) if long else (542, 541, 360)

    def joint(u, other):
        return {got[527]: got[other] for got, _ in blocks(books, u)
                if 527 in got and other in got}

    def markers(u, payer, target, pulse):
        stamps, train = {}, []
        n = 0
        for got, sent in blocks(books, u, True):
            if payer in got:
                mark = got[payer]
                assert mark in shared and mark[2] == n+1
                n += 1
                train.append(int(pulse in got))
            elif n or u == 609:
                raise AssertionError("Missing reference")
            assert len(sent) == 3 and sent[target] in shared
            stamps[sent[target]] = n
            if len(stamps) == limit:
                break
        assert len(stamps) == limit
        return stamps, train

    l, first = markers(609, 560, 520, 520)
    r, second = markers(sensor, reference, 537, 537)
    inbound, outbound = {}, {}
    for got, sent in blocks(books, 537):
        if got.get(sensor) in r:
            if 524 in sent:
                inbound[sent[524]] = r[got[sensor]]
            if 524 in got:
                outbound[got[524]] = r[got[sensor]]
    left = {t: l[v] for t, v in joint(520, 609).items() if v in l}
    right = {t: inbound[v] for t, v in joint(524, 537).items() if v in inbound}
    reverse = {got[527]: outbound[sent[537]] for got, sent in blocks(books, 524)
               if 527 in got and sent.get(537) in outbound}
    return left, right, first, second, reverse


def join(right, reverse):
    """Use one common reading to relate the two routes and check all other overlaps."""
    common = right.keys() & reverse.keys()
    anchor = min(common)
    delta = reverse[anchor] - right[anchor]
    assert delta == 1 and len(common) > 100
    assert all(reverse[t]-right[t] == delta for t in common)
    return right | {t: v-delta for t, v in reverse.items()}


def observations(books, shared, left, right, start=126, length=400):
    """The scoring view has the issue tickets. The forecast never receives this view."""
    events = []
    credit = 0
    for got, sent in blocks(books, 527, True):
        for h, ticket in got.items():
            credit += 1
            if h == 522:
                continue
            assert ticket in shared and sent[520] in shared and sent[524] in shared
            events.append(("L" if h == 520 else "R", credit, left[sent[520]], right.get(sent[524])))
            if len(events) == start+length:
                return events[start:]
    raise AssertionError("Incomplete test window")


def shifts(base, trial, period):
    """Infer a displacement only from the outside pulse train, after the transient."""
    assert min(len(base), len(trial)) >= 350
    assert all(base[i] == base[i-period] for i in range(40+period, 350))
    return [d for d in range(period) if all(trial[i] == base[i-d] for i in range(64, 350))]


def audit(row, key, table):
    trial = row["trials"][key]
    word = bytes.fromhex(trial["words"]["527"])
    sample = letters(word, row["contacts"]["527"][1])
    predicted = P["predict"](table, sample[80:126])
    if key == "loss/0":
        assert predicted is None
        return
    assert predicted and "".join(c for c, t in predicted) == sample[126:526]

    books, shared = tickets(row, trial)
    a, b, first, second, _ = compare(books, shared)
    scored = observations(books, shared, a, b)
    assert len(scored) == len(predicted) == 400
    assert all(x[0] == y[0] for x, y in zip(scored, predicted))
    # Compare differences only. A missing match gives no date at that counter.
    for j in (2, 3):
        offsets = {event[j]-t for event, (_, t) in zip(scored, predicted) if event[j] is not None}
        assert len(offsets) == 1
    return scored, first, second


def check():
    assert P["prove"](P["LEFT"], 8) == 9
    assert P["prove"](P["RIGHT"], 21) == 32
    total = Counter()
    for row in archive():
        table = P["calibrate"](row["reverse"])
        audit(row, "loss/0", table)
        total["loss"] += 1
        earlier = {}
        for mode in ("full", "traffic"):
            for extra in (0, *P["LEFT"], *P["RIGHT"]):
                scored, left, right = audit(row, f"{mode}/{extra}", table)
                total["events"] += len(scored)
                total["missing"] += sum(e[3] is None for e in scored)
                total["two"] += sum(e[3] is not None for e in scored)
                total["first_only"] += sum(e[3] is None or f[3] is None
                                           for e, f in zip(scored, scored[1:]))
                total["gaps"] += len(scored)-1
                if not extra:
                    base_l, base_r = left, right
                assert shifts(base_l, left, 8) == [P["WEIGHT"][extra] if extra in P["LEFT"] else 0]
                assert shifts(base_r, right, 21) == [P["WEIGHT"][extra] if extra in P["RIGHT"] else 0]
                if mode == "full":
                    earlier[extra] = scored
                else:
                    ref = earlier[extra]
                    assert [(e[0], e[2:]) for e in scored] == [(e[0], e[2:]) for e in ref]
                    total["changed"] += sum(b[1]-a[1] != d[1]-c[1] for a, b, c, d in
                                             zip(scored, scored[1:], ref, ref[1:]))
                    total["compared"] += len(scored)-1
                    total["span"] += scored[-1][1]-scored[0][1] != ref[-1][1]-ref[0][1]
    return total


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:]:
        sys.exit("Enable assertions and run without arguments.")
    print(dict(check()))
