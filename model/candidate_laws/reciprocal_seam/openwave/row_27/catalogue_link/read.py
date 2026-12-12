"""A tagged return predicted from Level 202 receiver counts and reciprocal taps."""

import argparse
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
import subprocess

import numpy as np

from ....electric import swap_term
from ...row_29 import camera_pulse as cam
from ...row_29.wave_clock import commission_hand, read_hand

HERE = Path(__file__).resolve().parent
CENSUS = HERE.parents[2] / "particles/observer_census"
PHOTON = CENSUS / "free_modes/photon"
LDC = HERE.parents[6] / "large-defect-collider"
RELEASE = "20261203-electric-seams-v1"
RUN = "level202-r7904"
MOUNT = (
    Path("/Volumes/My Passport/OPH Universes/Reciprocal Seam")
    / RELEASE
    / "observations"
)
MANIFEST = "c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac"
PINS = {
    "direction": "8fdcdd0615af791cdb54ef153338a0036a15d1941b3d7b6ae941c49259853ab9",
    "flight": "ef50e35f8819cb788b969211087658ce8fd17b72be8517d81d39ef419077b4f3",
}
SOURCE, PROBE, GATE, LISTEN = 67, 183, 75, 69
HIT, END = 13, 20
REPORT = HERE / "readings.json"


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def inputs(archive=False):
    if archive:
        assert digest(MOUNT / RUN / "manifest.json") == MANIFEST
    records = {}
    for name, pin in PINS.items():
        path = PHOTON / (name + ".json")
        assert digest(path) == pin
        data = json.loads(path.read_bytes())
        assert (data["release"], data["run"]) == (RELEASE, RUN)
        assert data["manifest_sha256"] == MANIFEST
        assert data["camera_sha256"] == cam.APERTURE_SHA256
        records[name] = data
    d = records["direction"]
    assert (d["source"], d["receiver"], d["comparison"]) == (SOURCE, GATE, HIT)
    receivers = {
        x["face"]: x["receiver"]["owner"] for x in records["flight"]["observations"]
    }
    return d, receivers


def winding():
    # Move the lower and vacancy to the first two positions as on the photon meter.
    word = [1, 2, 3, 4, 5, 0]
    start = word.copy()
    prep = [(r, r - 1) for r in range(4, 0, -1)] + [(r, r - 1) for r in range(5, 1, -1)]
    lap = [(i, (i + 1) % 6) for i in range(6)] + [(i, i + 1) for i in range(4, 0, -1)]
    steps = prep + lap + prep[::-1]
    for sequence, expected in [(steps, 3), (steps[::-1], -3)]:
        flux = [0] * 6
        for i, j in sequence:
            term = swap_term(word[i], word[j])
            word[i], word[j] = term.left, term.right
            if j == (i + 1) % 6:
                flux[i] += term.flux
            else:
                assert i == j + 1
                flux[j] -= term.flux
        assert word == start and flux == [expected] * 6
    return len(steps)


def panel():
    """The existing Collider reader checks both ends of every seam at each count."""
    chart, edges, faces, source = cam.load_chart()
    assert source == SOURCE and chart["manifest_sha256"] == MANIFEST
    (birth,) = [g for g in chart["gateways"] if tuple(g[:2]) == cam.SOURCE]
    arms, info = cam.prepare_arms(edges, faces, birth, source)
    groups = [set(faces[f]) for f in [SOURCE, PROBE, LISTEN, GATE]]
    groups.append(set(info["compensators"]))
    assert len(set.union(*groups)) == sum(map(len, groups))
    ids = sorted(cam.first_front(faces, SOURCE))
    inc = cam.signed_incidence(faces)
    contacts = [e for e in edges if any(i in ids for i, _ in inc.get(e, []))]
    C = np.zeros((len(contacts), len(ids)), int)
    for row, contact in enumerate(contacts):
        for n, sign in inc[contact]:
            C[row, ids.index(n)] = sign
    writes = {str(f): (3 * C[:, ids.index(f)]).tolist() for f in [PROBE, GATE, SOURCE]}
    assert writes[str(SOURCE)] == [
        int(arms[1].read(*e) - arms[0].read(*e)) for e in contacts
    ]
    # By linearity these are exact differences to the same parked preparation.
    payload = dict(
        collider=str(LDC),
        edges=contacts,
        faces=[faces[i] for i in ids],
        opening=[0] * len(contacts),
        tests=writes,
        steps=END,
    )
    reader = CENSUS / "field/replay.mjs"
    bank = json.loads(
        subprocess.check_output(["node", reader], input=json.dumps(payload).encode())
    )
    assert bank["sha256"] == inputs()[0]["engine_sha256"]
    eidx = [contacts.index(cam.edge(a, b)) for a, b in cam.sides(faces[LISTEN])]
    data = {}
    for f in [SOURCE, PROBE, GATE]:
        raw = np.array(
            [list(map(int, v)) for v in bank["readings"][str(f)]], dtype=object
        )
        # Unscale only after the exact reciprocal turns have been added.
        turns = raw @ C[:, [ids.index(GATE), ids.index(LISTEN)]]
        B = np.zeros((END + 1, 2), object)
        for t in range(END):
            B[t + 1] = B[t] - turns[t] * Fraction(1, 3 * 9**t)
        E = raw[:, eidx] * C[eidx, ids.index(LISTEN)]
        E = E.astype(float) / np.array([9.0**n for n in range(END + 1)])[:, None]
        data[f] = B[HIT, 0], B[:, 1].astype(float), E
    return faces, C, ids, data, bank["sha256"]


def beams(data):
    _, b, e = data[PROBE]
    _, x, y = data[GATE]

    def echo(m):
        z = np.zeros_like(m)
        z[HIT:] = m[:-HIT] / 3
        return z

    return (b, e), (echo(x), echo(y))


def currents(incident, returned, j, limit):
    B, E = [
        a[: limit + 1] + j * b[: limit + 1]
        for a, b in zip(incident, returned, strict=True)
    ]
    # The opposite face's aligned B follows from the shared electric increment.
    neighbor = B[1:, None] - 3 * np.diff(E, axis=0)
    flow = (E[1:] + E[:-1]) * (B[1:, None] + neighbor) / 12
    slots = np.array([2, 4, 5])
    net = flow.sum(axis=0)[slots]
    vector = net @ np.exp(1j * slots * np.pi / 3)
    return np.array(
        [B @ B, np.arange(limit + 1) @ B**2, vector.real, vector.imag, *net]
    )


def contrast(a, b):
    z, w = complex(*a[2:4]), complex(*b[2:4])
    return np.array([b[1] / b[0] - a[1] / a[0], np.angle(w / z)])


def independent_current(pilot, source, visibility, turn=np.pi / 2):
    """Both recorded exits on every pilot and source sign, integrated over the blank."""
    from science.gateway_clock import gateway as gate

    x, weights = gate.quadrature(48)
    odd = 0.0
    for p in (-1, 1):
        for s in (-1, 1):
            phase = (p * pilot + s * source) / 6 + x * np.sqrt(-2 * np.log(visibility))
            y, dy = gate.exits(phase, 1, hand=turn - np.pi / 2)
            work = 3j * np.sum(y.conj() * dy, axis=1) @ weights
            assert abs(work.imag) < 1e-14
            odd += p * work.real / 4
    return odd


def check_derivatives(evaluate, lo, hi):
    """Certify decreasing centroid and argument from their quadratic coefficients."""
    z, p, m = evaluate(0), evaluate(1), evaluate(-1)
    coeff = np.stack([z, (p - m) / 2, (p + m) / 2 - z])
    bounds = []
    for x, y in [(0, 1), (2, 3)]:
        a, b, c = coeff[:, x]
        d, e, f = coeff[:, y]
        terms = np.array([a * e - d * b, 2 * (a * f - d * c), b * f - e * c])
        top = np.maximum(terms * lo ** np.arange(3), terms * hi ** np.arange(3)).sum()
        assert top < -1e-4
        bounds.append(float(top))
    return bounds


def clocks(owners):
    rng = np.random.default_rng(2026121301)
    result = {}
    for face, name, rate, origin in [
        (SOURCE, "source", 1, 0.2),
        (PROBE, "pilot", 1, 0.7),
        (GATE, "meter", 2, 0.4),
        (LISTEN, "receiver", 2, 0.9),
    ]:
        hand = commission_hand(owners[face], END, rate, origin, rng)
        labels = [
            int(read_hand(hand, i)["reference_intervals"]) for i in range(END + 1)
        ]
        assert labels == list(range(END + 1))
        result[name] = dict(face=face, labels=labels, **hand)
    return result


def run(archive=False):
    ref, owners = inputs(archive)
    gateway_hash = digest(LDC / "science/gateway_clock/gateway.py")
    assert (
        gateway_hash
        == "8fd8455e3c4a682e2cd0141af48d8b3df25f3e94b788883889504456a055ff28"
    )
    faces, C, ids, data, sha = panel()
    assert list(faces[GATE]) == ref["stations"]
    assert str(data[SOURCE][0]) == ref["magnetic_contrast"]
    owners[PROBE] = faces[PROBE][0]
    owners[SOURCE] = cam.SOURCE[0]
    assert all(owners[f] in faces[f] for f in (SOURCE, PROBE, GATE, LISTEN))
    contacts = [
        next(
            (n for n, _ in cam.signed_incidence(faces)[cam.edge(a, b)] if n != LISTEN),
            None,
        )
        for a, b in cam.sides(faces[LISTEN])
    ]
    assert contacts == [None, None, 72, None, 147, 70]
    readings = ref["meters"]["lower"]["readings"]
    counts = np.array([readings[i]["plus"] for i in ("park", "cos")])
    means = 2 * counts / ref["per_setting"] - 1
    k, V = np.linalg.eigh(C.T @ C)
    nu = np.sqrt(k * (1 - k / 36))
    vis = np.exp(-9 * np.sum(V[ids.index(GATE)] ** 2 * k / nu) / (4 * 18))
    source, pilot = [float(data[f][0]) for f in (SOURCE, PROBE)]
    gain = 1.5 * np.sin(pilot / 6)
    j = np.array([independent_current(pilot, x, vis) for x in (0, source)])
    np.testing.assert_allclose(
        j, gain * vis * np.array([1, np.cos(source / 6)]), atol=1e-14, rtol=0.0
    )
    low, high = gain * (means - ref["radius"]), gain * (means + ref["radius"])
    assert low[0] > high[1] > 0 and np.all((low < j) & (j < high))
    direct, echo = beams(data)

    def measure(z):
        return currents(direct, echo, z, END)

    bounds = check_derivatives(measure, low[1], high[0])
    expected = contrast(*map(measure, means * gain))
    minimum = contrast(measure(low[0]), measure(high[1]))
    maximum = contrast(measure(high[0]), measure(low[1]))
    actual = contrast(*map(measure, j))
    assert np.all((0 < minimum) & (minimum < actual) & (actual < maximum))
    controls = {}
    for label, turn in [("off", 0.0), ("inverse", -np.pi / 2)]:
        values = [independent_current(pilot, x, vis, turn) for x in (0, source)]
        controls[label] = contrast(*map(measure, values)).tolist()
    assert max(map(abs, controls["off"])) < 1e-14 and max(controls["inverse"]) < 0
    windows = {}
    for t in range(HIT, END + 1):
        a, b = (currents(direct, echo, c, t) for c in j)
        windows[str(t)] = contrast(a, b).tolist()
    assert windows["16"][1] < 0 < windows["20"][1]
    # Earliest possible determinant coefficient. The pilot and return begin
    # at distinct ports, before any other contribution can enter.
    dp = j[1] - j[0]
    E, R = direct[1], echo[1]
    assert np.flatnonzero(E[:, 4])[0] == 1 and np.flatnonzero(E[:, 2])[0] == 2
    assert np.flatnonzero(R[:, 2])[0] == 14 and np.flatnonzero(R[:, 4])[0] == 15
    det = dp * (np.convolve(E[:, 4], R[:, 2]) - np.convolve(E[:, 2], R[:, 4]))
    assert np.flatnonzero(det)[0] == 15 and abs(det[15] - dp / 27) < 1e-16
    hand = clocks(owners)
    return dict(
        release=RELEASE,
        run=RUN,
        manifest_sha256=MANIFEST,
        camera_sha256=cam.APERTURE_SHA256,
        engine_sha256=sha,
        gateway_sha256=gateway_hash,
        controls=controls,
        inputs_sha256=PINS,
        hand=hand,
        slots=contacts,
        receiver=list(faces[LISTEN]),
        pilot=list(faces[PROBE]),
        winding_steps=winding(),
        source_field=str(data[SOURCE][0]),
        pilot_field=str(data[PROBE][0]),
        cosines=means.tolist(),
        radius=ref["radius"],
        forecast_j=(means * gain).tolist(),
        direct_j=j.tolist(),
        visibility=float(vis),
        determinant=float(det[15]),
        detector_intervals=[
            float((low[1] - high[0]) / 27),
            float((high[1] - low[0]) / 27),
        ],
        derivative_upper=bounds,
        forecast=expected.tolist(),
        minimum=minimum.tolist(),
        maximum=maximum.tolist(),
        windows=windows,
        off=measure(0).tolist(),
        blank=measure(j[0]).tolist(),
        on=measure(j[1]).tolist(),
        pilot_taps=E.tolist(),
        return_taps=R.tolist(),
    )


def check(actual, expected):
    if isinstance(actual, dict):
        assert actual.keys() == expected.keys()
        for k in actual:
            check(actual[k], expected[k])
    elif isinstance(actual, list):
        for x, y in zip(actual, expected, strict=True):
            check(x, y)
    elif isinstance(actual, float):
        np.testing.assert_allclose(actual, expected, atol=2e-12, rtol=1e-11)
    else:
        assert actual == expected


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    actions = cli.add_mutually_exclusive_group(required=True)
    actions.add_argument("--verify", action="store_true")
    actions.add_argument("--write", action="store_true")
    cli.add_argument("--archive", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        raise RuntimeError("Assertions required")
    receipt = run(args.archive)
    if args.write:
        REPORT.write_text(json.dumps(receipt, indent=2, allow_nan=False) + "\n")
    check(receipt, json.loads(REPORT.read_bytes()))
    print(
        "Verified local clocks, detector calibration, flight and the directional test."
    )
