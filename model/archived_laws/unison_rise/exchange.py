"""Two observers relay a locally selected new signed pulse on detection."""

import json
from hashlib import sha256
from pathlib import Path

import numpy as np

from ..unison import candidate as base, observer, versions
from ..unison.round_screen import crests, law
from . import panel, receive

HOMES = (0, 15)
PORTS = (crests.A, crests.RELAYS[15])
STRENGTH = 2**18
THRESHOLD = STRENGTH / 16
START = 5
CONFIG = {"pair": (25501, 0, 11), "duplex": (4804, 158, 13)}


def pilot():
    d = json.loads(crests.RESULT.read_text())
    off, ref, live = d["silent"], d["disabled"], d["live"][0]

    def diff(a, b, sites):
        return crests.difference(a, sites) - crests.difference(b, sites)

    markers = [
        min(t for t, i, _ in row["shots"] if i == ports[0]) - 1
        for row, ports in zip((ref, live), PORTS)
    ]
    own = (
        diff(ref, off, PORTS[0])[markers[0] :],
        diff(live, ref, PORTS[1])[markers[1] :] * STRENGTH / crests.BACK,
    )
    incoming = (
        diff(live, ref, PORTS[0])[markers[1] :] * STRENGTH / crests.BACK,
        diff(ref, off, PORTS[1])[markers[0] :],
    )
    tails = []
    for x in incoming:
        hit = np.flatnonzero(abs(x) >= THRESHOLD)[0]
        if x[hit] <= 0:
            raise ValueError("pilot orientation")
        tails.append(x[hit + 1 :])
    return own, tails


class Station:
    def __init__(self, own, tail):
        self.own, self.tail = own, tail
        self.sent = []
        self.received = []
        self.residual = []

    def observe(self, raw):
        n = len(self.residual) + 1
        left = raw
        for records, signal in ((self.sent, self.own), (self.received, self.tail)):
            for origin, sign in records:
                lag = n - origin - 1
                if not 0 <= lag < len(signal):
                    raise ValueError("calibration expired")
                left -= sign * signal[lag]
        self.residual.append(float(left))
        if abs(left) >= THRESHOLD:
            self.received.append((n, 1 if left > 0 else -1))
            return True
        return False


def stations():
    own, tail = pilot()
    return [Station(a, b) for a, b in zip(own, tail, strict=True)]


def bit(row):
    return 2 * (int(row[1]) % 2) - 1


class Local(panel.Panel):
    def measure(self, n):
        theta, rows = super().measure(n)
        self.public = rows
        return theta, rows


class Exchange(law.Arc):
    def __init__(self, lab, limits):
        super().__init__([(97, None, law.PULSE)] if lab.delay else [])
        self.lab = lab
        self.ends = stations()
        self.limit = limits
        self.n = 0

    def commit_rate(self, rate):
        self.n += 1
        for j, meter in enumerate(self.ends):
            u, v = PORTS[j]
            row = self.lab.public[HOMES[j]]
            if row[0] != 1:
                continue
            hit = meter.observe(rate[u] - rate[v])
            opening = j == 0 and len(meter.residual) == START
            if (hit or opening) and len(meter.sent) < self.limit[j]:
                sign = bit(row)
                meter.sent.append((len(meter.residual), sign))
                self.launches += crests.drives(self.n, (u, v), STRENGTH * sign)


def simulate(name, limits=(4, 4)):
    seed, delay, stream = CONFIG[name]
    lab = Local(delay, "vacuum", stream)
    log, data, book = base.simulate(3, seed, meter=Exchange(lab, limits), lab=lab)
    versions.audit(log, data, book)
    return log, data, book


def replay(log, tape, lab):
    _, _, active, _, _ = receive.laboratory(log, lab[:, :, :14])
    out = []
    for j, reader in enumerate(stations()):
        u, v = PORTS[j]
        if not {u, v} <= set(log["faces"][HOMES[j]]):
            raise ValueError("unavailable local instrument")
        raw = tape["rate"][active]
        drive = raw[:, u, 3]
        np.testing.assert_array_equal(drive, -raw[:, v, 3])
        for i, (a, b) in enumerate(zip(raw[:, u, 1], raw[:, v, 1], strict=True)):
            reader.observe(a - b)
            n = i + 1
            if n < len(raw) and drive[n] != 0:
                if not (j == 0 and n == START) and (
                    not reader.received or reader.received[-1][0] != n
                ):
                    raise ValueError("untriggered transmission")
                sign = bit(lab[active][i, HOMES[j]])
                if drive[n] != sign * STRENGTH:
                    raise ValueError("wrong transmitted bit")
                reader.sent.append((n, sign))
        if drive[0]:
            raise ValueError("unexpected first launch")
        out.append(
            dict(
                home=HOMES[j],
                sent=reader.sent,
                received=reader.received,
                residual=reader.residual,
            )
        )
    return out


def run(name, limit, save=False):
    limits = ((limit + 1) // 2, limit // 2)
    log, data, book = simulate(name, limits)
    if save:
        folder = receive.ROOT / name
        folder.mkdir(exist_ok=True)
        (folder / "home.json").write_text(
            json.dumps(log, sort_keys=True, separators=(",", ":")) + "\n"
        )
        np.savez_compressed(
            folder / "field.npz", **{k: v for k, v in data.items() if k != "lab"}
        )
        np.savez_compressed(folder / "lab.npz", lab=data["lab"], **book)
    return report(log, data, book, limit)


def report(log, data, book, limit):
    """Reconstruct both readings and their receipts from one versioned exchange."""
    info, delivered, _, first = observer.delivered(
        log, data, book, 0, corner_bundle=True
    )
    other = observer.delivered(log, data, book, 15, corner_bundle=True)[-1]
    if first["active_sha256"] != other["active_sha256"]:
        raise ValueError("different deliveries")
    lab = delivered.pop("lab")
    readings = replay(info, delivered, lab)
    sent = sorted((n, j, s) for j, d in enumerate(readings) for n, s in d["sent"])
    detected = sorted(
        (n, 1 - j, s) for j, d in enumerate(readings) for n, s in d["received"]
    )
    return dict(
        limit=limit,
        receipts=[first, other],
        passes=info["passes"],
        lab_sha256=sha256(lab.tobytes()).hexdigest(),
        loads=info["records_sha256"],
        stations=readings,
        sent=sent,
        detected=detected,
    )


if __name__ == "__main__":
    rows = {}
    for name in CONFIG:
        row = rows[name] = run(name, 8, True)
        print(name, row["sent"], row["detected"], flush=True)
    rows["controls"] = [run("pair", i) for i in range(8)]
    Path(__file__).with_suffix(".json").write_text(
        json.dumps(rows, indent=2, allow_nan=False) + "\n"
    )
