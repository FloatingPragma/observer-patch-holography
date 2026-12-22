"""One differential ping and a conditional reply inside an Arc settlement."""

import json
from pathlib import Path

import numpy as np
from .. import candidate, observer, versions
from . import hand, law

B = 15
EMIT = (77, 83, 89)
OUT = 2**14
BACK = 2**20
TRIGGER = 256
RETURN = 3 * 2**14


class Ping(law.Arc):
    def __init__(self, emit=None, respond=True):
        super().__init__([(1, None, law.PULSE)])
        self.emit = emit
        self.armed = respond
        self.n = 0

    def open(self, log, edges):
        self.b, self.c = log["faces"][B][:2]
        if self.emit is not None:
            a, d = log["faces"][0][1:]
            self.launches += ((self.emit + 1, a, OUT), (self.emit + 1, d, -OUT))
        return super().open(log, edges)

    def commit_rate(self, rate):
        self.n += 1
        if self.armed and abs(rate[self.b] - rate[self.c]) >= TRIGGER:
            self.launches += ((self.n + 1, self.b, BACK), (self.n + 1, self.c, -BACK))
            self.armed = False


def crossing(x, threshold):
    events = np.flatnonzero(np.abs(x) >= threshold)
    return int(events[0]) + 1 if events.size else None


def read(log, tape):
    rate = tape["rate"]
    clock, a, d = log["faces"][0]
    b, c = log["faces"][B][:2]
    x = rate[:, a, 1] - rate[:, d, 1]
    y = rate[:, b, 1] - rate[:, c, 1]
    f = rate[:, clock, 2]
    q, p = hand.quadratures(log, tape)
    drive = rate[:, :, 3]
    i, j = np.nonzero(drive)
    shots = [[int(t + 1), int(s), float(drive[t, s])] for t, s in zip(i, j)]
    launch = np.flatnonzero(drive[:, a])
    emit = int(launch[0]) if launch.size else None
    arrive = crossing(y, TRIGGER)
    reply = np.flatnonzero(drive[:, b])
    turn = int(reply[0]) if reply.size else None
    end = crossing(x, RETURN)
    if turn is not None and turn != arrive:
        raise ValueError("missing local trigger")
    return dict(
        writes=len(f),
        launch=emit,
        receive=arrive,
        turn=turn,
        back=end,
        shots=shots,
        start=1,
        tx=x.tolist(),
        rx=y.tolist(),
        clock=f.tolist(),
        q=q.tolist(),
        p=p.tolist(),
    )


def settle(seed, emit=None, respond=True):
    log, data, book = candidate.simulate(3, seed, meter=Ping(emit, respond))
    versions.audit(log, data, book)
    common, tape, _, home = observer.delivered(log, data, book, 0, corner_bundle=True)
    relay = observer.delivered(log, data, book, B, corner_bundle=True)[3]
    if home["active_sha256"] != relay["active_sha256"]:
        raise ValueError("inconsistent histories")
    row = read(common, tape)
    row.update(
        home=home,
        relay=relay,
        strict=common["strict_repairs"],
        seed=seed,
        request=emit,
        respond=respond,
    )
    print(
        seed,
        emit,
        respond,
        *[row[k] for k in ("writes", "launch", "receive", "turn", "back")],
        flush=True,
    )
    return row


def run():
    saved = []
    qualified = 0
    for seed in (1804, *range(4804, 104805, 1000)):
        silent = settle(seed)
        r = dict(silent=silent)
        if silent["writes"] >= 103:
            r.update(
                mirrors=[settle(seed, e) for e in EMIT],
                disabled=[settle(seed, e, False) for e in EMIT],
            )
            qualified += int(seed != 1804)
        saved.append(r)
        if qualified == 2:
            break
    return saved


if __name__ == "__main__":
    Path(__file__).with_suffix(".json").write_text(
        json.dumps(run(), allow_nan=False, separators=(",", ":")) + "\n"
    )
