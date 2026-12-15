"""How does a calibrated return change when one station selects another live port?"""

from hashlib import sha256
from itertools import product
import json

import sympy as sp

from ....openwave.row_27 import aperture_clock as clock
from ....openwave.row_27 import fork_light as fork

PINS = ("49bedf60169f18865db25bdab17ecd06cf64db040fa2f2fb92fcfb32adc1c23c",
        "7aabcc0ec116a44b31d847f0293fe277c86e2a80c0d08ec2f7eb06bb1a4303af")
CHANNELS = (0, 2, 3)  # H8, selected P, R10. H2 is the additional analyser.


def setup():
    files = [p.read_bytes().replace(b"\r\n", b"\n") for p in (fork.OUT, clock.OUT)]
    if tuple(sha256(data).hexdigest() for data in files) != PINS:
        raise ValueError("Check the two fork registrations")
    base, extra = map(json.loads, files)
    if extra["manifest_sha256"] != fork.MANIFEST or base["ports"].keys() & extra["extra_ports"].keys():
        raise ValueError("Incompatible registrations")
    read = fork.cached(base["ports"] | extra["extra_ports"])
    bank, d, lap = clock.chart(read)
    # Reconstruct the face order at H and P by actual oriented walks.
    faces = []
    for a, port in clock.PORTS:
        b, live = read(a)[port]
        if not live:
            raise ValueError("Need both live apertures")
        for dart in ((a, port), (b, fork.OTHER[port])):
            if not any(dart in face for face in faces):
                faces.append(fork.cells(read, dart))

    def incidence(port):
        b, live = read(fork.P)[port]
        if not live or read(b)[fork.OTHER[port]] != (fork.P, True):
            raise ValueError("Need a live reciprocal port")
        x = sp.zeros(d.rows, 1)
        for dart, sign in (((fork.P, port), 1), ((b, fork.OTHER[port]), -1)):
            i, = (i for i, face in enumerate(faces) if dart in face)
            x[i] += sign
        return x

    return bank, d, lap, {p: incidence(p) for p in (8, 0, 2)}


def returns(chart, port, source):
    """Impulse at the named sender. First seven local return matrices for every setting."""
    bank, d, lap, ports = chart
    inputs = bank.copy()
    inputs[:, 2] = ports[port]
    sender = inputs[:, :2] if source == 0 else inputs[:, source:source+1]
    peers = [j for j in CHANNELS if j != source]
    x, y = [inputs[:, j] for j in peers]
    records = {}
    for a, b in product((-1, 0, 1), repeat=2):
        kick = a*x*x.T+b*y*y.T
        flux = sender
        q = sp.zeros(*sender.shape)
        result = []
        for _ in range(7):
            flux = flux-lap*q/3
            q = q+d*flux
            result.append(sender.T*q)
            flux = flux+kick*q
        records[a, b] = result
    return peers, records


def contrasts(records):
    odd, even, mixed = [[], []], [[], []], []
    for t, blank in enumerate(records[0, 0]):
        for i, (a, b) in enumerate(((1, 0), (0, 1))):
            plus, minus = records[a, b][t], records[-a, -b][t]
            odd[i].append((plus-minus)/2)
            even[i].append((plus+minus)/2-blank)
        mixed.append(sum((a*b*records[a, b][t] for a, b in product((-1, 1), repeat=2)),
                         blank*0)/4)
    return odd, even, mixed


def first(series):
    for t, matrix in enumerate(series, 1):
        if matrix[0, 0] != 0:
            return t, matrix
    raise ValueError("Unresolved on the primary port")


def resolve(odd, even, mixed):
    """Special equal-rate calibration. Permit a straight triangle at a station."""
    t, u = sp.Matrix(odd), sp.Matrix(mixed)
    if (t.shape != (3, 3) or t != t.T or any(t.diagonal()) or
            sp.Matrix(even)-t != sp.ones(3)-sp.eye(3)):
        raise ValueError("Need reciprocal odd readings and one extra count per turn")
    delay = sum(t)/2-2*u[0]
    legs = [(t[i, j]-delay)/2 for i, j in ((0, 1), (0, 2), (1, 2))]
    if delay < 0 or min(legs) <= 0 or any(v != sum(legs)+delay for v in u):
        raise ValueError("Inconsistent closed tours")
    return delay, legs


def read(panel):
    odd, even, mixed = sp.zeros(3), sp.zeros(3), []
    for i, sender in enumerate(CHANNELS):
        peers, records = panel[sender]
        p, q, m = contrasts(records)
        for j, peer in enumerate(peers):
            k = CHANNELS.index(peer)
            odd[i, k] = first(p[j])[0]
            even[i, k] = first(q[j])[0]
        mixed.append(first(m)[0])
    delay, legs = resolve(odd, even, mixed)
    records = panel[0][1]
    p, _, m = contrasts(records)
    near, far = [first(series)[1] for series in p]
    cross = first(m)[1]
    self_response = records[0, 0][0]
    area, _ = clock.observables(self_response, near, far, cross)
    columns = sp.Matrix.hstack(near[:, 0], far[:, 0])
    hp, hr, pr = legs
    flat = 1-((hp**2+hr**2-pr**2)/(2*hp*hr))**2
    return dict(odd=odd.tolist(), even=even.tolist(), mixed=mixed, delay=delay, legs=legs,
                near=near.tolist(), far=far.tolist(), cross=cross.tolist(),
                determinant=columns.det(), area_squared=area, flat_sine_squared=flat)


def replay():
    chart = setup()
    return {p: read({s: returns(chart, p, s) for s in CHANNELS}) for p in chart[-1]}


if __name__ == "__main__":
    print(json.dumps(replay(), indent=2, default=str))
