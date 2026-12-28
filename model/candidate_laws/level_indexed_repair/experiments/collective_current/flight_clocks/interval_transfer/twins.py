"""Native missing-reader twins and a one-bit comparison through an ordinary ticket."""

from hashlib import sha256
from pathlib import Path
from itertools import product
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from enrol import FLIGHT, common_cut, encoded, run, snapshot  # noqa: E402
from predict import Panel, load, store, calibrate, Comparison  # noqa: E402

sys.path.insert(0, str(HERE.parent / "release_window"))
from reporter import BIT, DROP_FIFTH, muted_opening  # noqa: E402

# First six settings explored before the follow-up. Later triggers were
# selected by looking for a schedule reversing the third and fourth arrivals.
TRIGGERS = {
    51: (201, 1),
    103: (205, 2),
    136: (63, 1),
    105: (125, 2),
    74: (90, 3),
    55: (305, 3),
}
ORDERED_TICKET = (34, 2, 646)


class Audit:
    """Compare actual packet fields. No audit value controls a payment."""

    def __init__(self):
        self.payload = {}
        self.batches = 0
        self.tickets = []

    def __call__(self, b, before):
        if before:
            self.prior = int(b.sent[51, 2])
            self.possible = [
                (
                    int(i),
                    int(b.debit[i]),
                    int(b.mask[i]),
                    b.known[i].tobytes(),
                    b.page[i].tobytes(),
                )
                for i in np.flatnonzero(b.stock[: b.a.sink] > 1)
            ]
        else:
            self.batches += 1
            for i, k, labels, marks, pages in self.possible:
                for j in range(k, int(b.debit[i])):
                    self.payload[i, j] = (labels, marks, pages)
            # Independent implementation check only. No counter
            # enters the clock comparison or controls.
            if self.prior < int(b.sent[51, 2]) and 582 <= b.sent[51, 2] <= 584:
                self.tickets.append(self.batches)
            self.bank = b


def compare(opening, start, entry, donor, alternate, second=0):
    left, right = Audit(), Audit()
    a = run(opening, start, entry, donor, *alternate, left)
    b = run(opening, start, entry, donor, second, 1, right)
    assert a["extra"] == b["extra"] and a["extra"] is not None
    assert a["reference"] == b["reference"] and a["reference"] is not None
    assert set(a["words"]) == set(b["words"])
    assert [i for i in a["words"] if a["words"][i] != b["words"][i]] == (
        [] if second else ["34"]
    )
    assert left.payload == right.payload
    x, y = left.bank, right.bank
    assert x.funding_log == y.funding_log
    assert (
        len(left.payload)
        == int((x.debit - start[1]).sum())
        == int((y.debit - start[1]).sum())
    )
    for name in (
        "front",
        "direct",
        "first",
        "ack",
        "offer",
        "page",
        "known",
        "credit",
        "debit",
        "sent",
    ):
        assert np.array_equal(getattr(x, name), getattr(y, name))
    for h in (0, x.a.bea):
        assert list(x.journal(h)) == list(y.journal(h))
    if second:
        assert np.array_equal(x.tape, y.tape)
        assert a["extra"] == [1740, 1743]
        for probe, d in [(left, 146), (right, 144)]:
            t, u, v = probe.tickets
            assert (u - t, v - u) == (30, d)
        return a, b, len(left.payload)
    if donor == 51:
        t, u, v = right.tickets
        assert (u - t, v - u) == (30, 74)
    assert int(x.credit[34]) >= 1936
    reply = [list(x.journal(34))[3872], list(y.journal(34))[3872]]
    assert [e["contact"][1:] for e in reply] == [[1, 642], [1, 645]]
    assert all(e["clock"]["credit"] == 1935 for e in reply)
    assert [e["peer"] for e in reply] == [x.a.address(i) for i in [53, 57]]
    return a, b, len(left.payload)


def check_gap(data, trial, admitted):
    rows = Panel(data["early"], trial["words"], data["sent"])
    clock = Comparison(rows, admitted)
    a, b, c = [rows.receipts[51, 2, n].mark for n in (582, 583, 584)]
    assert [a, b, c] == [(72, 4), (72, 7), (72, 10)]
    assert not rows.issues[51, 2, 582].immediate
    assert rows.issues[51, 2, 582].position == 7
    assert rows.receipts[201, 2, 608].mark == (248, 2)
    assert rows.receipts[248, 2, 606].mark == (207, 1)

    def bounds(start, end):
        span = clock.interval(start, end)
        return span.low, span.high

    assert bounds(a, b) == (30, 30)
    assert bounds(b, c) == (142, 148)
    assert bounds((201, 1), c) == (177, 177)
    assert bounds((207, 1), c) == (175, 175)


def reporter(opening, start, trial, door, data):
    prior = int(start[0][34] + start[1][34])

    def watch(b, before):
        nonlocal prior
        if before:
            return
        book = b.words(34)
        for word in book[prior:]:
            op = int(word) % 8
            if (
                op >= 3
                and door is not None
                and b.priority[34, op - 3] == b.near[34, door]
            ):
                b.mask[34] |= BIT
        prior = len(book)

    tagged = run(opening, start, *trial["control"], watch)
    assert (
        tagged["extra"] == trial["extra"] and tagged["reference"] == trial["reference"]
    )
    assert set(tagged["words"]) == set(trial["words"])
    for i, words in tagged["words"].items():
        assert bytes.fromhex(words).translate(DROP_FIFTH) == bytes.fromhex(
            trial["words"][i]
        ).translate(DROP_FIFTH)
    panel = Panel(data["early"], tagged["words"], data["sent"])
    event = panel.receipts[ORDERED_TICKET]
    assert event.station == 19 and panel.issues[ORDERED_TICKET].payload == event.payload
    return int(bool(event.payload & BIT))


def test_pairs():
    data = load("trials.json.gz")
    trials = data["trials"] + load("followup.json.gz")
    base = common_cut(load(FLIGHT))
    start = snapshot(base)
    muted = muted_opening()
    other = snapshot(muted)
    assert all(np.array_equal(a, b) for a, b in zip(start, other, strict=True))
    admitted, _ = calibrate(data["early"])
    for entry in (3483, 3486):
        a, b, _ = compare(base, start, entry, 51, (201, 1), 207)
        check_gap(data, a, admitted)
    out = []
    for entry, donor in product([3483, 3486], TRIGGERS):
        trigger = TRIGGERS[donor]
        a, b, count = compare(base, start, entry, donor, trigger)
        others = [r for r in trials if r["control"][:3] == [entry, donor, 0]]
        assert len(others) == 3
        assert all(
            r["words"] == b["words"] and r["extra"] == b["extra"] for r in others
        )
        bits = [
            [reporter(muted, other, arm, door, data) for arm in (a, b)]
            for door in (1, 0, None)
        ]
        assert bits == [[0, 1], [1, 1], [0, 0]], (entry, donor, bits)
        record = dict(
            controls=[a["control"], b["control"]],
            payments=count,
            tapes=[r["words"]["34"] for r in (a, b)],
            bits=bits,
            outside=sha256(
                encoded({i: v for i, v in b["words"].items() if i != "34"})
            ).hexdigest(),
        )
        out.append(record)
        print(entry, donor, count, bits, flush=True)
    return out


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions for the replay.")
    store("twins.json", test_pairs())
