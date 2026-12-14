"""Three short transmissions to 291, with exact sweep boundary terms."""

from hashlib import sha256
from itertools import permutations
import json
from pathlib import Path

import numpy as np

from . import contact_clock as clock
from . import live_echo as e
from . import stationary_pair as stationary

OUT = Path(__file__).with_suffix(".json")
BOUNDARY = OUT.with_name("end_boundary.json")
UNIT = 10**10
EYE = np.eye(243)
SWAPS = [EYE[s] for s in e.SWAPS]


def signed(i, start):
    """Negative pulse hit minus positive, multiplied by 12 times 4**(start+i)."""
    out = np.zeros((243, 243), dtype=complex)
    for a, b in np.ndindex(3, 3):
        ray = np.zeros_like(out)
        ray[e.ROWS[0][b], e.ROWS[0][a]] = 1
        back = e.pull(ray, [(start + j) % 2 for j in range(i)])
        out[e.ROWS[i][a]] += back[e.ROWS[i][b]]
    return e.pull(1j * (out - out.conj().T), list(range(start)))


def tag(sender, receiver):
    """3/2 times match minus blank. Here the three-step tag launches on A."""
    diff, blank = e.tag(sender, receiver, e.EYE, [0, 1, 0], with_blank=True)
    out, base = np.zeros((2, 243, 243), complex)
    for ids in e.ROWS[sender]:
        out[np.ix_(ids, ids)] = diff
        base[np.ix_(ids, ids)] = blank
    assert np.array_equal(base, 36 * 64 * EYE / 3)
    return out


def endpoint():
    """All entries are Gaussian integers after clearing the indicated divisors."""
    p, q = signed(1, 0), signed(2, 1)
    g = tag(3, 0)
    # 4 times swap on 290–481 pulled back through A.
    a = e.pull(SWAPS[1], [0])
    s = e.SWAPS[0]
    loop = 24 * a - 12j * (a[:, s] - a[s]) - 32 * EYE
    outer, inner = ((EYE - x) / 2 for x in SWAPS[::2])
    assert np.array_equal(p, 8 * (EYE - 3 * outer))
    first = 288 * (outer + inner) + 192 * EYE - 3 * q - 2 * g
    second = loop + q - 192 * (EYE - outer - 2 * inner)
    return (p / 48, q / 768, g / 1536, loop / 768, outer, inner), (first, second)


def terms():
    """Use both a permutation and its adjoint so the boundary is Hermitian."""
    table = list(permutations(range(5)))
    z = np.zeros((243, 243), complex)
    for k, x, y in json.loads(BOUNDARY.read_bytes()):
        ids = e.WORDS.transpose(table[k]).ravel()
        z[np.arange(243), ids] += x + 1j * y
    a = z + z.conj().T
    b = a - 56 * (4 * SWAPS[0] + 3 * SWAPS[1] + EYE[e.WORDS.swapaxes(0, 2).ravel()])
    return a, b


def certify(residuals):
    """Check all 243×243 entries and bound both end corrections."""
    result = []
    for op, den, r, scale, limit in zip(
        terms(), (112, 224), residuals, (288, 768), (4.1, 1.12), strict=True
    ):
        assert np.array_equal(op, op.round()) and np.array_equal(op, op.conj().T)
        assert np.array_equal(r, r.round())
        change = 16 * op - e.pull(op, [0, 1])
        assert np.array_equal(scale * change, 16 * den * r)
        power = op
        for _ in range(2):
            # Bounds every integer partial sum in the Gaussian matrix product.
            rows = (abs(power.real) + abs(power.imag)).sum(axis=1)
            assert int(rows.max()) ** 2 < 2**53
            power = power @ power
        raw = int((abs(power.real) + abs(power.imag)).sum(axis=1).max())
        assert raw < (limit * den) ** 4
        result.append([den, scale, raw])
    return result


def infer(p, q, g):
    outer = 1 / 3 - 2 * p
    total = 32 * g / 3 + 8 * q - 2 / 3
    inner = total - outer
    loop = (1 - outer - 2 * inner) / 4 - q
    return np.array([outer, inner, loop])


def cases():
    ref, odd, layers, _ = clock.prepare()
    coherent, erased = stationary.launch()
    _, x, y = clock.c.score_clock.launches()
    return layers, dict(
        reference=ref,
        opposite=2 * EYE / 243 - ref,
        flat=EYE / 243,
        high=odd,
        X=np.outer(x, x) / 10,
        Y=np.outer(y, y) / 10,
        coherent=coherent,
        erased=erased,
    )


def read():
    (p, q, g, loop, o, i), residuals = endpoint()
    certificate = certify(residuals)
    layers, inputs = cases()
    cycle = layers[1] @ layers[0]
    chart = clock.c.m.t.src.shared_relays.preparation(4)
    assert chart == json.loads(clock.OUT.read_bytes())["chart"]
    rows = {}
    pack = clock.c.pack
    reverse = tag(0, 3) / 1536
    for name, rho in inputs.items():
        assert abs(cycle @ rho @ cycle.conj().T - rho).max() < 1e-13
        signals = np.array([np.vdot(m, rho).real for m in (p, q, g)])
        decoded = infer(*signals)
        exact = [np.vdot(m, rho).real for m in (o, i, loop)]
        assert abs(decoded - exact).max() < 1e-12
        _, gain = clock.w.interpolate(clock.w.calibration(rho, layers[0]))
        assert abs(gain - decoded[2]) < 1e-13
        rows[name] = dict(
            received=pack(signals),
            reverse=pack(np.vdot(reverse, rho).real),
            inferred=pack(decoded),
        )
    return dict(
        chart=chart,
        unit=UNIT,
        boundary_sha256=sha256(BOUNDARY.read_bytes()).hexdigest(),
        bounds=certificate,
        detector=291,
        senders=[290, 481, 483],
        starting_counts=[0, 1, 0],
        reading_counts=[1, 3, 3],
        cases=rows,
        proper_area=None,
        gravitational_strength=None,
        proper_interval=None,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2, allow_nan=False))
