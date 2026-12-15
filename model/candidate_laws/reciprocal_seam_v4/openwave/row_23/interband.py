"""One calibrated electric pulse and a reciprocal pair on the mobile lower cable."""

import json
from pathlib import Path

import numpy as np

from ...research.native_pairs import cable, clocks, frequency, visit

OUT = Path(__file__).with_suffix(".json")
N = 512
BINS = (1, 2, 3, 6, 7, 8)
TRAVEL = (170, 171, 172)
TIMES = (0, 1, 17, 53, 127, 241, 512)
UNIT = 10**12
FIELDS = ((-1, -2), (0, -2), (1, -4))


def negative_spin(k, m):
    # A supplied launch polarisation, using the separate addition and withdrawal clocks.
    c, s = np.cos(k), np.sin(k)
    a = np.array([[c, s], [-s, c]]) @ np.diag(np.exp([-1j * m, 1j * m]))
    return np.linalg.eigh((a - a.conj().T) / (2j))[1][:, 1]


def traces(f, size, m, field=None, last=N + 1):
    """Direct site steps. Each column is a separate one-stock launch."""
    orbital, _ = visit.prepare(f)
    k = 2 * np.pi * np.arange(size) / size
    waves = np.exp(1j * np.outer(np.arange(size), k)) / np.sqrt(size)
    launch = np.column_stack([negative_spin(p, m) for p in k])
    orth = np.vstack((-launch[1].conj(), launch[0].conj()))
    start = np.column_stack(
        [np.kron(waves[:, j], np.kron(launch[:, j], orbital)) for j in range(size)]
    )
    tick = visit.advance(f, size=size)
    mix = np.kron(np.eye(size), np.kron(visit.neutral(1), cable.I))
    undo = np.kron(np.eye(size), np.kron(visit.neutral(3), cable.I))
    field = clocks.electric() if field is None else field
    plus = undo @ np.kron(np.eye(size), np.kron(field, cable.I)) @ mix
    # Reverse the routes. The second plate can have a common nonzero price.
    minus = undo @ np.kron(np.eye(size), np.kron(field[::-1, ::-1], cable.I)) @ mix
    live = np.column_stack((minus @ start, plus @ start))

    def changed(columns):
        final = columns.reshape(size, 2, 2, size)
        amp = np.einsum("ik,sijk->sjk", orth.conj(), final)
        return np.sum(abs(amp) ** 2, axis=(0, 1))

    initial = [changed(op @ start) for op in (minus, plus, undo @ mix)]
    rays = []
    echo = []
    idle = []
    for _ in range(last + 1):
        # Route meter directly after the neutral mix. Keep every cable position.
        report = (mix @ live).reshape(size, 2, 2, 2, size)
        rays.append(np.sum(abs(report[:, 0]) ** 2, axis=(0, 1)))
        # Separate comparison with the second plate reversed, or no second pulse.
        for bank, op in ((echo, minus), (idle, undo @ mix)):
            bank.append(changed(op @ live[:, size:]))
        live = tick @ live
    return np.array(rays), np.array(echo), np.array(idle), np.array(initial)


def dial(pair, changed=False):
    """All prices above parking, including the dormant route."""
    bills = []
    for f in pair:
        x = cable.arm(5, f)
        b = x.electric
        extra = int(changed) * (int(abs(f + 3) == 4) - int(abs(f) == 4)) / 108
        bills.append([b[0], b[1] + extra])
    base = sum(b[0] for b in bills)
    route = [bills[i][1] + bills[1 - i][0] - base for i in (0, 1)]
    return np.diag(np.exp(-1j * np.array(route)))


def stronger(f, m):
    data = []
    for plate in [dial(pair) for pair in FIELDS] + [dial(FIELDS[-1], changed=True)]:
        rays, _, _, hits = traces(f, 3, m, plate, 53)
        data.append(pack(np.vstack([rays[17, :, :2], rays[53, :, :2], hits[:, :2]])))
    return data


def pack(x):
    assert np.min(x) > -1e-10 and np.max(x) < 1 + 1e-10
    return np.rint(UNIT * np.clip(x, 0, 1)).astype(np.int64).tolist()


def scans(rays, echo, idle, launch, bins):
    t = np.arange(N + 2)
    w = (1 + np.cos(2 * np.pi * t / N)) / 2
    hit = echo[:, launch]
    drift = w * hit + (1 - w) * idle[:, launch]
    columns = np.column_stack(
        (
            rays[1:-1].mean(axis=2),
            rays[1:-1, :, launch],
            hit[2:],
            hit[:-2],
            drift[2:],
            drift[:-2],
        )
    )
    data = []
    for k in bins:
        z = np.exp(2j * np.pi * k * t[1:-1] / N)
        schedules = 1 + np.array([z.real, -z.real, z.imag, -z.imag])
        data.append(pack(schedules @ columns / N))
    return data


def report():
    cal = clocks.sample()
    output = []
    for c, motion in zip(cal["rows"], frequency.sample()["rows"], strict=True):
        f = c["field"]
        assert f == motion["field"]
        omega = np.array(c["addition"]) + c["withdrawal"]
        m = omega.mean() / 2
        a = traces(f, 3, m)
        b = traces(f, 6, m)
        stops = list(TIMES)
        output.append(
            dict(
                field=f,
                addition=pack(c["addition"]),
                withdrawal=pack(c["withdrawal"]),
                motion=[round(w * UNIT) for w in motion["angle"]],
                single=pack(a[2][0, :2]),
                scans=scans(*a[:3], 0, BINS),
                moving=scans(*a[:3], 1, TRAVEL),
                three=pack(a[0][stops].mean(axis=2)),
                six=pack(b[0][stops].mean(axis=2)),
                opposite=pack(b[1][stops][:, [0, 3]]),
                stronger=stronger(f, m),
            )
        )
    return dict(
        scale=UNIT,
        angle=pack(cal["angle"]),
        stops=TIMES,
        delays=N,
        bins=BINS,
        travel=TRAVEL,
        plates=FIELDS,
        rows=output,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
