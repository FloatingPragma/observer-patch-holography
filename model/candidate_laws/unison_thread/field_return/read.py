"""Predict the original sender's withheld readings from the two possible replies."""

import json
from math import sqrt
import numpy as np
from scipy.stats import chi2
from ...unison_shuttle import response
from ...unison_loom import connection, reader
from ...chime import ports
from . import packet, run

SENDER = 281
RELAY = 53
F = run.FORK
T = run.LAST
OUTLETS = (222, 224)


def source(info, tape):
    # Prefix through write 14; copy only the nonfork entries of that write.
    chart = {k: info[k] for k in ("level", "faces", "neighbors", "ballots", "partners")}
    delta = tape["lo"][0] - tape["hi"][0]
    mesh = reader.layout(chart)
    words = response.sphere._codes(info).reshape(320, -1, 3)[:, :F].astype(int)
    x, y = mesh.pair.T
    slots = (tape["lab"][:F, x] == y[:, None]).argmax(axis=2)
    rows = words[x, np.arange(F)[:, None], slots]
    rows[-1, list(OUTLETS)] = 0
    gain = rows // 3 % 3 - rows // 27
    return chart, delta, gain


def predict(chart, delta, previous, outlet, *, direct=False, wait=0):
    # Decoder does not receive the actual fork choice or the return ledger.
    if (
        outlet not in OUTLETS
        or previous.shape != (F, 480)
        or np.any(previous[-1, list(OUTLETS)])
    ):
        raise ValueError("revealed fork")
    current = np.zeros((T, 480), int)
    current[:F] = previous
    current[F - 1, outlet] = -1
    current[F + wait, outlet] = 1
    mesh = reader.layout(chart)
    z = np.sqrt(reader.S) * delta / 2
    if direct:
        engine = connection.Mesh(chart)
        np.testing.assert_array_equal(mesh.pair, engine.ends)
        w = np.expm1(1j * z)[:, None, None]
        links = np.eye(5) + w * ports.P[mesh.port] + w.conj() * ports.Q[mesh.port]
    else:
        links = reader.pulses(ports.H[mesh.port], z)
    e = np.zeros_like(links)
    loops, meters = [], []
    for g in current:
        if direct:
            rings, gradient = engine.evaluate(links)
            loops.append(connection.channels(rings))
            meters.append(connection.central(e))
            links, e = engine.step(links, e, g, gradient)
        else:
            vals, gradient = reader.loops_and_gradient(mesh, links)
            loops.append(vals)
            meters.append(e[:, :3, :3].trace(axis1=1, axis2=2).imag)
            e = e + g[:, None, None] * reader.Y - reader.H * gradient
            links = links @ reader.drift(e)
    return np.stack(loops), np.stack(meters)


def readings(tape):
    return tape["rate"][:T], (tape["lo"][:T] + tape["hi"][:T]) / 2


def local(info, data, home):
    corners = info["faces"][home]
    edges = np.flatnonzero(np.any(reader.layout(info).pair == home, axis=1))
    return np.column_stack([data[0][:, corners].reshape(T, 12), data[1][:, edges]])


def dimension(x):
    return float(np.linalg.norm(x) / sqrt(3))


def statistic(obs, a, b):
    diff = a - b
    midpoint = (a + b) / 2
    n = np.linalg.norm(diff)
    if n <= 1.0e-12:
        raise ValueError("no contrast")
    return float(np.sum((obs - midpoint) * diff) / (sqrt(3) * n))


def residual(y, m):
    amount = float(np.sum((y - m) ** 2) / 3)
    return dict(
        count=y.size,
        square=amount,
        upper=float(chi2.sf(amount, y.size)),
        lower=float(chi2.cdf(amount, y.size)),
    )


def separate(pred, observed):
    a, b = pred
    shift = a - b
    actual = observed[:2]
    z = [statistic(y, a, b) for y in actual]
    null = (observed[2] - observed[3]) / sqrt(2)
    answer = dict(
        expected=dimension(shift) / 2,
        score=z,
        control=statistic(null, shift / 2, -shift / 2),
    )
    answer["correct_beyond_five"] = z[0] > 5 and z[1] < -5
    return answer


def outside(chart):
    # First visible target by graph support, used only for a timing diagnostic.
    mesh = reader.layout(chart)
    changed = np.unique(
        np.concatenate(
            [
                np.intersect1d(*np.asarray(chart["faces"])[row])
                for row in mesh.pair[list(OUTLETS)]
            ]
        )
    )
    reached = set(changed)
    d = 0
    while reached.isdisjoint(chart["faces"][SENDER]):
        nxt = reached | {
            i for face in chart["faces"] if not reached.isdisjoint(face) for i in face
        }
        if nxt == reached:
            raise ValueError("disconnected")
        d += 1
        reached = nxt
    return F + 1 + d


def report():
    samples = [packet.receive(key) for key in run.KEYS]
    roots = [source(info, tape) for info, tape, _ in samples]
    for i in (0, 2):
        if roots[i][0] != roots[i + 1][0]:
            raise ValueError("changed launch")
        for x, y in zip(roots[i][1:], roots[i + 1][1:], strict=True):
            np.testing.assert_array_equal(x, y)
    chart = roots[0][0]
    a = predict(*roots[0], 222)
    ax = predict(*roots[0], 224)
    b = predict(*roots[2], 224)
    hypotheses = [a, ax, b, b]
    sender = np.stack([local(chart, d, SENDER) for d in hypotheses])
    controls = [
        local(chart, predict(*roots[i], e, direct=True), SENDER)
        for (i, e) in [(0, 222), (0, 224), (2, 224)]
    ]
    gap = np.max(abs(sender[:3] - np.stack(controls)), axis=(0, 2))
    reliable = bool(gap.max() <= 1.0e-6)
    measured = np.stack(
        [local(chart, readings(tape), SENDER) for _, tape, _ in samples]
    )
    relay = np.stack([local(chart, readings(tape), RELAY) for _, tape, _ in samples])
    precursors = np.stack([local(chart, d, RELAY) for d in (a, b)])
    t0 = outside(chart)
    if np.max(abs(sender[0, : t0 - 1] - sender[1, : t0 - 1])) > 1.0e-10:
        raise ValueError("unexpected precursor")
    check = np.max(abs(sender[0, t0 - 1] - sender[1, t0 - 1]))
    end = T if reliable else 52
    select = slice(F, end)

    def measure(ix):
        return separate(sender[:2, select, ix], measured[:, select, ix])

    return dict(
        full=run.digest(packet.ROOT / "manifest.json"),
        packet=run.digest(packet.ROOT / "hashes.json"),
        first=t0,
        first_difference=float(check),
        first_separation=dimension(sender[0, t0 - 1] - sender[1, t0 - 1]) / 2,
        erasure_until=float(np.max(abs(sender[0, : t0 - 1] - sender[1, : t0 - 1]))),
        maximum_reader_difference=float(gap.max()),
        full_precision=reliable,
        through=end,
        prefix_difference=float(gap[:end].max()),
        combined=measure(slice(None)),
        loops=measure(slice(12)),
        electric=measure(slice(12, None)),
        absolute={
            k: residual(y[select], m[select])
            for k, y, m in zip(run.KEYS, measured, sender, strict=True)
        },
        outgoing=dict(
            expected=dimension(precursors[0, 2:F] - precursors[1, 2:F]) / 2,
            scores={
                k: statistic(y[2:F], *precursors[:, 2:F])
                for k, y in zip(run.KEYS, relay, strict=True)
            },
        ),
        earlier=[
            dict(through=j, **separate(sender[:2, F:j], measured[:, F:j]))
            for j in (22, 34, 46, 52, 64)
            if j < end
        ],
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
