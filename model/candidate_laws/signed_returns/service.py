"""Extra signed register. Traffic stays level-indexed repair v0.1 throughout."""

from fractions import Fraction


class Reader:
    """One local comparison. None marks a blank, zero carries a reading."""

    def __init__(self, value=None, *, keep=True):
        self.relay = value is None
        self.keep = keep
        self.inbox = [None] * 3
        self.balance = [0] * 3
        self.value = None if self.relay else Fraction(value)
        self.send = [self.value] * 3
        self.clock = 0

    def pay(self, door):
        value, self.send[door] = self.send[door], None
        return value

    def receive(self, door, report):
        self.clock += 1
        if report is None:
            return
        assert self.inbox[door] is None
        self.inbox[door] = report
        if None in self.inbox:
            return
        assert self.send == [None] * 3
        mean = sum(self.inbox) / 3
        if self.relay:
            self.balance = [
                (old if self.keep else 0) + q - mean
                for old, q in zip(self.balance, self.inbox)
            ]
            self.send = self.balance.copy()
        else:
            self.value -= mean
            self.send = [self.value] * 3
        self.inbox = [None] * 3


def run(bank, opening, *, keep=True):
    """Attach the reports to each payment before the other register can pay.

    Index the sparse two-end record by sender, receiver and directed ordinal.
    Omitted tickets are blank. Use no scheduler label in the readers.
    """
    if bank.progress[0] != 0:
        raise ValueError("Supply a fresh settlement")
    a = bank.a
    if any(
        u % 2 or not (0 <= u < a.sink and a.active[u]) or type(q) is not int
        for u, q in opening.items()
    ):
        raise ValueError("Start with integer readings at working lane-zero registers")
    near = a.near.tolist()
    priorities = a.priority.tolist()
    readers = {
        u: Reader(None if u % 2 else opening.get(u, 0), keep=keep)
        for u in range(a.sink)
        if a.active[u]
    }
    positions = bank.start[:-2].tolist()
    sent, received = {}, {}
    counts = {u: [0] * 3 for u in readers}
    working = 0
    while not bank.settled:
        bank.advance(1)
        ends = (bank.start[:-2] + bank.debit[:-1] + bank.credit[:-1]).tolist()
        packet = {}
        incoming = []
        for u, r in readers.items():
            pos, end = positions[u], ends[u]
            if end == pos:
                continue
            positions[u] = end
            for raw in bank.tape[pos:end].tolist():
                k = raw & 7
                if k >= 3:
                    incoming.append((priorities[u][k - 3], u, raw >> 3))
                    continue
                q = r.pay(k)
                v = near[u][k]
                counts[u][k] += 1
                if v == a.sink:
                    continue
                assert (u, v) not in packet
                n = counts[u][k]
                packet[u, v] = (n, raw >> 3, q)
                if q is not None:
                    sent[u, v, n] = r.clock, q
        for u, v, mask in incoming:
            n, label, q = packet.pop((u, v))
            assert mask == label
            readers[v].receive(near[v].index(u), q)
            if q is not None:
                received[u, v, n] = readers[v].clock, q
            working += 1
        assert not packet
        if not any(any(v is not None for v in r.send) for r in readers.values()):
            # No further triple can complete from blanks.
            break
    assert working == bank.credit.sum() and sent.keys() == received.keys()
    assert all(int(bank.credit[u]) == r.clock for u, r in readers.items())
    bank.advance()
    return {k: (s, received[k][0], v) for k, (s, v) in sent.items()}
