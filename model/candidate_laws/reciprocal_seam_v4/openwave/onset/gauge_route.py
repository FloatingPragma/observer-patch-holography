"""Can the original transfer and phase checks determine a free contact?"""

from hashlib import sha256
from math import sqrt
from pathlib import Path
import json

import numpy as np

from ... import cell
from ...dynamics import Sector
from ...research.free_records.box import cli
from ...source import check_chart
from ..joint_field.vacuum import modes

PINS = {
    "cell.py": "767046f2a0c7ec8df47ca83c62e65eef2ed09f28cade49e9abf54926f5517d9b",
    "delivery.py": "b85b9b87aebb23895e6b4d78e274e09e13b27ca1619a7092345cc21f910d5dc7",
    "delivery.json": "e119f5a64a7ddc7feac2dd850cca81ce6d15d32845949e14e13c68654060bb82",
}

EDGE = (0, 16)
TAIL = (0, 3, 1, 18, 28)
STOPS = (0, 1, 2, 3, 4, 22, 37, 256, 1024, 4096)


def columns():
    """Two-by-two gate per label, including the same held exterior on both columns."""
    chart = modes()[0]
    assert all(tuple(sorted(pair)) in chart.index for pair in zip(TAIL, TAIL[1:]))
    assert tuple(sorted(EDGE)) in chart.index
    out = []
    for i in cell.LABELS:
        names, hold = cell.reference(i)
        for j, write in enumerate((0, -cell.Q[i - 1])):
            values = np.zeros(len(chart.seams))
            values[chart.index[EDGE]] = write
            for x, y, q in zip(TAIL[:-1], TAIL[1:], hold, strict=True):
                values[chart.index[min(x, y), max(x, y)]] = q if x < y else -q
            expected = dict.fromkeys(chart.owners, 0)
            expected[EDGE[j]] = cell.Q[i - 1]
            for owner, label in zip(TAIL[1:], names, strict=True):
                expected[owner] = cell.Q[label - 1]
            assert chart.divergence(values) == expected
        sector = Sector((EDGE,), {0: i, 16: 0}, (0,))
        gate = np.column_stack([sector.evolve(1, u) for u in np.eye(2)])
        out.append(gate * np.exp(-1j * np.dot(hold, hold) / 108))
    result = np.array(out)
    for t in (1, 2):
        np.testing.assert_allclose(
            np.linalg.matrix_power(result, t)[:, :, 0].T,
            cell.route(t),
            atol=1e-13,
            rtol=0,
        )
    return result


def rival(gates):
    """Keep both arrivals exactly. Rotate first stay to allow loss on B input."""
    ks = np.zeros((2, 5, 2, 2), complex)
    for i, u in enumerate(gates):
        a, b = u[:, 0]
        s = a + u[1, 1]
        phase = s / abs(s)
        v = phase * abs(a)
        d = s - v
        c = -np.conj(b / v) * d
        leak = 1 - (abs(d) / abs(v)) ** 2
        if abs(leak) < 1e-14:
            leak = 0.0
        ks[0, i] = [[v, c], [b, d]]
        ks[1, i, 0, 1] = sqrt(leak)
    np.testing.assert_allclose(
        np.einsum("klji,kljh->lih", ks.conj(), ks),
        np.tile(np.eye(2), (5, 1, 1)),
        atol=1e-13,
        rtol=0,
    )
    return ks


def outputs(ks):
    out = {}
    x = np.zeros((1, 5, 2), complex)
    x[:, :, 0] = 1
    for n in (1, 2):
        x = np.einsum("klij,mlj->kmli", ks, x).reshape((-1, 5, 2))
        out[f"A{n}"], out[f"B{n}"] = x[:, :, 0], x[:, :, 1]
    return out


def panel(ks, gates):
    real = outputs(ks)
    target = outputs(gates[None])
    result = {}
    for arm in ("A1", "B1", "B2"):
        guess = target[arm][0]
        v = real[arm]
        sharp = (abs(v) ** 2).sum(axis=0)
        corrected = v * guess.conj() / abs(guess)
        success = (abs(corrected.mean(axis=1)) ** 2).sum()
        result[arm] = dict(
            sharp=sharp.tolist(),
            delivered=float(np.mean(sharp)),
            plus=float(success),
            shortfall=float(np.mean(np.sqrt(sharp)) ** 2 - success),
        )
    return result


def inverse(a, b, arrive):
    """Recover the B input from the A input and the second arrival column."""
    d = arrive / b - a
    c = -np.conj(b / a) * d
    return np.stack((np.stack((a, c), axis=-1), np.stack((b, d), axis=-1)), axis=1)


def series(ks):
    row = np.diag([1.0, 0.0]).astype(complex)
    ops = ks[:, 1]  # colour 2
    np.testing.assert_allclose(ops, ks[:, 2], atol=1e-13, rtol=0)
    records = []
    least = 1.0
    last = 0.0
    for n in range(max(STOPS) + 1):
        j = float(abs(row[0, 1]))
        if n:
            least = min(least, max(last, j))
        last = j
        if n in STOPS:
            assert abs(row.trace() - 1) < 1e-11
            records.append(
                dict(
                    count=n,
                    arrival=float(row[1, 1].real),
                    contrast=j,
                    equal_age=float((1 - (row @ row).trace().real) / 2),
                )
            )
        row = np.sum(ops @ row @ ops.conj().transpose(0, 2, 1), axis=0)
    return dict(reports=records, adjacent_min=least)


def read(mounted=False):
    info = check_chart(mounted)
    root = Path(cell.__file__).parent
    for filename, pin in PINS.items():
        assert sha256((root / filename).read_bytes()).hexdigest() == pin
    gates = columns()
    source = gates[None]
    arms = outputs(source)
    early = panel(source, gates)
    check = inverse(*(arms[k][0] for k in ("A1", "B1", "B2")))
    np.testing.assert_allclose(check, gates, atol=1e-13, rtol=0)
    for key, n in [("A1", 1), ("B1", 1), ("B2", 2)]:
        r = cell.read(n)
        v = r["stayed" if key == "A1" else "arrived"]
        assert abs(v["pass_joint"] - early[key]["plus"]) < 1e-12
    later = rival(gates)
    other = panel(later, gates)
    for key in ("B1", "B2"):
        y = outputs(later)[key]
        np.testing.assert_allclose(y[0], arms[key][0], atol=1e-13, rtol=0)
        np.testing.assert_allclose(y[1:], 0, atol=1e-13, rtol=0)
    assert other["A1"]["shortfall"] > 0.0001
    booked = json.loads((root / "delivery.json").read_text())
    p = early["B1"]["sharp"][1]
    contrast = sqrt(min(p, 1 - p)) / 2
    return dict(
        manifest=info["manifest_sha256"],
        archive=info["archive_sha256"],
        inputs=PINS,
        edge=list(EDGE),
        reference=list(TAIL),
        registered=early,
        noisy=other,
        booked_ranks=booked["filtered"]["rank"],
        booked_values=booked["checked_probabilities"],
        from_colour=dict(age_score=p / 2, adjacent_bound=contrast),
        noisy_reverse=(abs(later[:, :, 0, 1]) ** 2).sum(axis=0).tolist(),
        noisy_pointer_on_B=(abs(later[1, :, 0, 1]) ** 2).tolist(),
        colour=series(source),
        noisy_colour=series(later),
    )


if __name__ == "__main__":
    cli(read, __file__)
