"""Finite precision checks of the three-station signal, allowing wrong stock counts."""

from itertools import combinations
import numpy as np

from ..row_04 import local
from ...research.free_records.box import cli

BINARY = tuple(2**k for k in range(11))
DECIMAL = tuple(10**j * i for j in range(3) for i in range(1, 10 + int(j == 2)))
STOPS = sorted(set(BINARY) | set(DECIMAL))
DEFICIT = 1e-6
TAGS = (2, 3)


def basis(second):
    site = np.eye(3)
    colour = np.eye(2)
    if second:
        site = np.fft.fft(site, norm="ortho")
        colour = np.array([[1, 1], [1, -1]]) / np.sqrt(2)
    return [(x, c) for x in site for c in colour]


def target(chart, count):
    # Pull every column from the registered holder and signed link comparison.
    outputs = []
    for tag in TAGS:
        outputs.append(
            np.column_stack(
                [
                    local.packet(local.launch(chart, tag, start), count)[:, 0]
                    for start in local.ORDER
                ]
            )
        )
    np.testing.assert_allclose(*outputs, atol=3e-12, rtol=0)
    u = outputs[0]
    np.testing.assert_allclose(u.conj().T @ u, np.eye(3), atol=3e-12, rtol=0)
    return u


def reports(v):
    """Detector columns after local projection, from independent terminal copies.

    Restrict to background and the requested colour first. Every other local
    outcome contributes zero. v has all eight rows in these bases. Columns are
    unresolved environments or classical alternatives. Never renormalize.
    """
    diag = np.sum(abs(v[local.SITES, :]) ** 2, axis=1)
    answers = []
    # Other site must read background. Pair order is 00,01,10,11.
    for i, j in combinations(range(3), 2):
        a, b = local.SITES[i], local.SITES[j]
        pair = v[[0, b, a, a + b], :]
        row = []
        for left, right in ("XX", "XY", "YX", "YY"):
            w = np.kron(local.B[left], local.B[right]) @ pair
            row.append(float(np.array([1, -1, -1, 1]) @ np.sum(abs(w) ** 2, axis=1)))
        answers.append(row)
    return dict(diagonal=diag.tolist(), pairs=answers)


def decode(record):
    r = np.diag(record["diagonal"]).astype(complex)
    for (i, j), (xx, xy, yx, yy) in zip(
        combinations(range(3), 2), record["pairs"], strict=True
    ):
        r[i, j] = (xx + yy + 1j * (yx - xy)) / 4
        r[j, i] = r[i, j].conjugate()
    return r


def score(v, aim):
    return float(np.vdot(aim, decode(reports(v)) @ aim).real)


def specimen(out):
    v = np.zeros((8, 1), complex)
    v[local.SITES, 0] = out
    return v


def trial(u, second):
    ordinary, copied, leaked, parked = [], [], [], []
    for x, c in basis(second):
        aim = u @ x
        # In a copied-colour control discard the pointer in the original basis.
        keep = np.sum(abs(c) ** 4)
        v = specimen(aim)
        ordinary.append(score(v, aim))
        copied.append(score(np.sqrt(keep) * v, aim))
        leaked.append(score(np.sqrt(0.99) * v, aim))
        parked.append(score(specimen(x), aim))
    return {
        k: float(np.mean(values))
        for k, values in zip(
            ("registered", "colour_copy", "one_percent_loss", "parked"),
            (ordinary, copied, leaked, parked),
            strict=True,
        )
    }


def limits(error):
    return dict(
        distance=float(error),
        private=float(1 - error**2),
        contrast=float(1 / np.sqrt(32) - error),
        equal=float((1 - (1 - error**2) ** 2) / 2),
        apart=float(0.25 - error),
    )


def challenge(chart, horizon=1099, deficit=9e-6):
    # All four private answers share this spatial column. Build the target
    # from the sum and difference phases, the actual answers by Sector.evolve.
    source = local.launch(chart, 2, 0)
    aim = np.array([1, 0, 0], complex)
    scores = []
    for n in range(1, horizon + 1):
        i, j = (1, 2) if n % 2 else (0, 1)
        aim[[i, j]] = ((1 - 1j) * aim[[i, j]] + (1 + 1j) * aim[[j, i]]) / 2
        reading = local.packet(source, n)[:, 0]
        scores.append(score(specimen(reading), aim))
    np.testing.assert_allclose(scores, 1, atol=3e-12, rtol=0)
    return dict(
        horizon=horizon,
        deficit=deficit,
        registered=float(np.mean(scores)),
        copied_once=float(np.mean(scores) - 0.5 / horizon),
        **limits(np.sqrt(horizon * deficit)),
    )


def price(stops, deficit):
    # Rationalized to avoid cancellation near a perfect pass.
    per = 24 * deficit / (1 + np.sqrt(1 - 2 * deficit))
    error = stops * np.sqrt(per)
    return dict(blocks=stops, deficit=deficit, **limits(error))


def read(mounted=False):
    chart = local.check_chart(mounted)
    entries = []
    for n in STOPS:
        u = target(chart, n)
        sharp, waves = [trial(u, t) for t in (False, True)]
        for record in (sharp, waves):
            assert abs(record["registered"] - 1) < 3e-12
            assert abs(record["one_percent_loss"] - 0.99) < 3e-12
        assert abs(waves["colour_copy"] - 0.5) < 3e-12
        entries.append(dict(count=n, sharp=sharp, waves=waves))
    assert entries[0]["sharp"]["parked"] < 0.67
    horizon = sum(BINARY)
    assert horizon == 2047
    costs = [n.bit_count() for n in range(horizon + 1)]
    assert max(costs) == len(BINARY)
    for n in range(1100):
        blocks = [100 * (n // 100), 10 * ((n // 10) % 10), n % 10]
        assert n == sum(blocks) and all(t == 0 or t in DECIMAL for t in blocks)
        assert not any(t % 2 for t in blocks[:-1])
    # A controller dephases the private answer only at the eleven-count stop.
    u = target(chart, 11)
    return dict(
        manifest_sha256=chart["manifest_sha256"],
        archive_sha256=chart["archive_sha256"],
        holders=list(local.ORDER),
        counts=entries,
        example_count_11=reports(specimen(u[:, 0])),
        binary=dict(
            lengths=list(BINARY), horizon=horizon, **price(max(costs), DEFICIT)
        ),
        decimal=dict(lengths=list(DECIMAL), horizon=1099, **price(3, 1e-4)),
        copied_at_eleven=trial(u, True)["colour_copy"],
        random_stop=challenge(chart),
    )


if __name__ == "__main__":
    cli(read, __file__)
