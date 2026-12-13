"""One contact, four sign comparisons and a phase free of one-body offsets."""

from itertools import pairwise
import json
import numpy as np
from scipy.linalg import expm

from ... import source
from ...dynamics import Sector, RATE
from ....reciprocal_seam.electric import CHARGE_THIRDS
from ...research.free_records.box import cli

CHAIN = (0, 3, 1, 18, 28, 66, 25, 27, 24, 2)
PATH = CHAIN[3:7]
A, B = "0110", "1001"
HOPS = (("1100", "1010"), ("0011", "0101"))
BIAS = (0.73, -0.91, 0.12, 0.34)


def wiring(mounted):
    info = source.check_chart(mounted)
    data = json.loads((source.RUNS / "manifest.json").read_bytes())
    run = next(r for r in data["runs"] if r["archive_sha256"] == info["archive_sha256"])
    with np.load(source.RUNS / run["archive"]) as z:
        raw = z["primary_rows"]
        ports, _ = source.native_inputs(z["neighbors"], z["reverse"], raw)
    rank = np.ascontiguousarray(raw[:, 8:14]).view("<u2")
    marks = {(a, b): int(rank[a, i]) for a, row in enumerate(ports) for i, b in row}
    for a, b in pairwise(CHAIN):
        assert marks[a, b] == marks[b, a] > 0
    return info, [marks[e] for e in pairwise(CHAIN)]


def book(label):
    assert label in (4, 5)
    q = CHARGE_THIRDS[label]
    edges = tuple(pairwise(PATH))
    order = (edges[1], edges[0], edges[2])
    start = dict(zip(PATH, (label, 0, 0, label), strict=True))
    s = Sector(order, start, (0, 0, 0))
    assert s.layers == ((0,), (1, 2))
    names = []
    held = (1, 2, 3) if label == 5 else (0, 0, 0)
    for word, field in zip(s.words, s.fluxes, strict=True):
        local = [word[s.owners.index(i)] for i in PATH]
        names.append("".join("1" if x else "0" for x in local))
        charges = [CHARGE_THIRDS[x] for x in (*held, *local, *held)]
        flow = np.cumsum(charges)
        assert flow[-1] == 0 and flow[2] == -q and flow[6] == q
        assert dict(zip(edges, flow[3:6], strict=True)) == dict(
            zip(order, field, strict=True)
        )
    return s, names


def measure(s, names, u, offset=0):
    """Terminal signs score zero outside the specified two spectator reports."""
    bank = []
    product = 1
    left = -1
    for start, end in HOPS:
        j, k = map(names.index, (start, end))
        hop = abs(u[k, j]) ** 2
        assert hop > 1e-10
        product /= hop
        for arm in (A, B):
            i = names.index(arm)
            edge = next(r for r in (1, 2) if s.swaps[r, i] == k)
            scores = []
            for phase in (1, 1j):
                bias = np.exp(
                    1j
                    * offset
                    * (
                        int(end[0 if edge == 1 else 2])
                        - int(arm[0 if edge == 1 else 2])
                    )
                )
                out = (u[:, i] + bias * phase * u[:, j]) / np.sqrt(2)
                plus, minus = [abs(out[i] + sign * out[k]) ** 2 / 2 for sign in (1, -1)]
                scores.append(float(plus - minus))
            z = scores[0] - 1j * scores[1]
            product *= z
            if edge == 1:
                left *= z / abs(z)
            bank.append(
                dict(
                    arm=arm,
                    source=start,
                    endpoint=end,
                    sign=list(s.edges[edge]),
                    hop=float(hop),
                    means=scores,
                )
            )
    return dict(
        readings=bank,
        left_angle=float(np.angle(left)),
        phase=[float(product.real), float(product.imag)],
    )


def sharp(s, names, extra):
    """Three unobserved visits. Also compare every sharp launch before the last."""
    u = np.eye(6, dtype=complex)
    j = names.index("1100")
    readings = []
    for count in (1, 2, 3):
        layer = s.layers[(count - 1) % len(s.layers)]
        h = s._generator(layer)
        for edge in layer:
            ends = [s.owners.index(i) for i in s.edges[edge]]
            for i, word in enumerate(s.words):
                if all(word[k] for k in ends):
                    h[i, i] += extra
        u = expm(-1j * h) @ u
        if count <= 2 or not extra:
            for k, e in enumerate(np.eye(6)):
                np.testing.assert_allclose(
                    abs(u[:, k]) ** 2, abs(s.evolve(count, e)) ** 2, atol=2e-14, rtol=0
                )
        readings.append(float(abs(u[j, j]) ** 2))
    return readings


def run(label):
    s, names = book(label)
    h = s._generator((0,))
    u = np.column_stack([s.evolve(1, e) for e in np.eye(6)])
    rival = h.copy()
    a = names.index(A)
    rival[a, a] += 2 * RATE
    other = expm(-1j * rival)
    assert np.max(abs(abs(u) ** 2 - abs(other) ** 2)) < 2e-14
    bias = np.array([[int(x) for x in w] for w in names]) @ BIAS
    cases = dict(
        registered=u,
        additive_contact=other,
        site_offsets=expm(-1j * (h + np.diag(bias))),
    )
    result = {k: measure(s, names, v) for k, v in cases.items()}
    phase = np.array(result["registered"]["phase"])
    assert np.linalg.norm(phase + result["additive_contact"]["phase"]) < 1e-13
    assert np.linalg.norm(phase - result["site_offsets"]["phase"]) < 1e-13
    for key, extra in (("registered", 0), ("additive_contact", 2 * RATE)):
        result[key]["return_1100"] = sharp(s, names, extra)
    return result


def forecast(g, s, w):
    omega = np.hypot(g, s / 2)
    f = np.cos(omega) - 1j * (s / 2) * np.sin(omega) / omega
    p = (g * np.sin(omega) / omega) ** 2
    return float(abs(np.exp(-1j * (s + w)) * f**2 - p * abs(f) ** 2) ** 2)


def read(mounted=False):
    chart, marks = wiring(mounted)
    assert marks[3:6] == [5, 4, 8]
    lower, upper = run(5), run(4)
    fits = {}
    for key in ("registered", "additive_contact"):
        g = np.arcsin(np.sqrt(upper[key]["readings"][0]["hop"]))
        w = upper[key]["left_angle"]
        s = w - lower[key]["left_angle"]
        predicted = [forecast(g, x, w) for x in (s, 0)]
        for value, record in zip(predicted, (lower, upper), strict=True):
            assert abs(value - record[key]["return_1100"][-1]) < 2e-14
        fits[key] = dict(g=float(g), w=w, s=s, return_lower_upper=predicted)
    return dict(
        release=chart["release"],
        seed=chart["seed"],
        manifest_sha256=chart["manifest_sha256"],
        archive_sha256=chart["archive_sha256"],
        chain=list(CHAIN),
        priorities=marks,
        offsets=list(BIAS),
        lower=lower,
        upper=upper,
        predictions=fits,
        rest_energy=None,
    )


if __name__ == "__main__":
    cli(read, __file__)
