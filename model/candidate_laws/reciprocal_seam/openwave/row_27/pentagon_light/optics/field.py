"""Signed marks in the local face records and a separate transfer calculation."""

from hashlib import sha256
import numpy as np
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import splu

from ..atlas import first, neighbours, require, direction, rim
from ..detector import match

LAST = 768
UNIT = 10**12
FREQUENCIES = ((12, 16), (12, 8), (12, 24), (24, 16), (24, 8), (24, 24))


def capture(det, source, faces, *, aperture=None, stepper=None, last=LAST, census=None):
    """Physical trace of one signed launch followed by the opposite circulation."""
    z = det.faces[source]
    ids = [det.faces[v] for v in faces]
    pulse = det.ch.C[:, z].toarray().ravel()
    E = pulse.copy()
    B = np.zeros(det.ch.F)
    counts = np.zeros((last + 1, len(ids)), dtype=np.int64)
    if census is not None:
        ordered = [det.faces[i] for i in range(det.ch.F)]
    stepper = det.step if stepper is None else stepper
    if aperture is not None:
        sides = [det.idx[tuple(sorted(e))] for e in rim(det.s, faces[0])]
        sense = -det.ch.C[sides, ids[0]].toarray().ravel()
    for n in range(1, last + 1):
        if n == 2:
            E -= pulse
        if aperture is not None and n <= 8:
            aperture.append(np.rint(UNIT * sense * E[sides]).astype(np.int64).tolist())
        stepper.step(E, B)
        if census is not None and n < len(census):
            census[n] = np.rint(UNIT * B[ordered]).astype(np.int64)
        counts[n] = np.rint(UNIT * B[ids]).astype(np.int64)
    return counts


def transfer(series, z):
    """Remove the two-mark launch spectrum. Return H and z dH/dz."""
    t = np.arange(len(series))
    drive = z**t
    signal = series / UNIT
    value = drive @ signal / (1 - z)
    slope = ((t * drive) @ signal + z * value) / (1 - z)
    return np.stack((value, slope))


def bounds(z):
    """Truncation and rounding bounds under the conserved quadratic norm."""
    r = abs(z)
    d = 1 - r
    residual = 8 * r ** (LAST + 1)
    h = (residual + 0.5 / UNIT) / d / abs(1 - z)
    slope = (
        residual * ((LAST + 1) / d + r / d**2) + 0.5 * r / (UNIT * d**2) + r * h
    ) / abs(1 - z)
    return h, slope


def current(arrival, guide):
    """Bearing of the phase differences on one receiving hexagon."""
    value, derivative = arrival
    links = np.imag(value[1:] * np.conjugate(value[0]))
    angle = np.arange(6) * np.pi / 3 - np.deg2rad(guide)
    v = np.exp(1j * angle) @ links
    require(abs(v) > 1e-8 and abs(value[0]) > 1e-5, "Null at the detector")
    return dict(
        amplitude=float(abs(value[0])),
        delay=float((derivative[0] / value[0]).real),
        bearing=float(abs(np.angle(v, deg=True))),
        direction_fraction=float(abs(v) / np.sum(abs(links))),
    )


def channels(s, ring):
    a, b = ring[4][2], ring[4][10]
    # Both centers are strictly inside the same three angular sectors.
    core = [k for r in range(1, 9) for k in ring[r][1 : 3 * r]]
    shell = sorted(set().union(*(set(s.dual[i]) for i in core)) - set(core))
    ports = [b, *neighbours(s, b)]
    require(set(ports + [a, *s.dual[a]]) <= set(core), "Source or receiver touches cut")
    return a, b, ports, core, shell


class Region:
    """Restriction of the measured chart operator, keeping the diagonal at a cut."""

    def __init__(self, s, source, ports, nodes, *, shell=None, cut=None):
        idx = {x: i for i, x in enumerate(nodes)}
        self.read = [idx[i] for i in ports]
        self.area = diags([float(s.full.areas[i]) for i in nodes], format="csc")
        j, k, val = [], [], []
        for x, u in idx.items():
            require(s.dual.degree(x) == 6 * s.full.areas[x], "Vertex weights")
            for y in s.dual[x]:
                if y in idx:
                    j.append(u)
                    k.append(idx[y])
                    val.append(-1 if cut and cut(x, y) else 1)
        self.J = coo_matrix((val, (j, k)), shape=self.area.shape).tocsc()
        require((self.J - self.J.T).nnz == 0, "Nonreciprocal incidence")
        self.launch = -(6 * self.area - self.J)[:, idx[source]].toarray().ravel() / 3
        self.escape = None
        if shell:
            self.escape = (
                np.array([[int(i in s.dual[j]) for j in shell] for i in nodes]) / 9
            )

    def solve(self, z, observed=None):
        """K(z) H = −z L e_source /3. Also solve the logarithmic derivative."""
        Qz = (1 - 4 * z / 3 + z * z) * self.area - z * self.J / 9
        dQz = (-4 * z / 3 + 2 * z * z) * self.area - z * self.J / 9
        factor = splu(Qz.tocsc())

        def evaluate(source, dsource):
            h = factor.solve(source)
            m = factor.solve(dsource - dQz @ h)
            return np.stack((h[self.read], m[self.read]))

        direct = evaluate(z * self.launch, z * self.launch)
        if observed is None:
            return direct
        h, m = observed
        added = z * (self.escape @ h)
        return direct, evaluate(added, added + z * (self.escape @ m))


def prepare(det, ring, census=None):
    s = det.s
    a, b, ports, core, shell = channels(s, ring)
    pilot = det.echo(ring[0][0], b, reply=False)[0]
    match(first(s, ring[0][0], ring[0][0], b), pilot, 0)
    guide = direction(pilot["sides"])
    f = len(ring[1])
    x = [(i, n, j) for n, row in enumerate(ring) for j, i in enumerate(row)]
    nodes = [v for v, _, _ in x]
    address = {i: (n, j) for i, n, j in x}

    def crosses(u, v):
        r, i = address[u]
        t, j = address[v]
        return 2 * abs(i * t - j * r) > f * r * t

    # The cut separates sectors f−1 and 0. It is a path label only.
    bank = dict(
        full=Region(s, a, ports, sorted(s.dual)),
        patch=Region(s, a, ports, nodes),
        punctured=Region(s, a, ports, nodes[1:]),
        parity=Region(s, a, ports, nodes[1:], cut=crosses),
        shared=Region(s, a, ports, core, shell=shell),
    )
    aperture = []
    trace = capture(det, a, ports + shell, aperture=aperture, census=census)
    reverse = capture(det, b, [a])
    require(
        np.max(np.abs(trace[:, 0] - reverse[:, 0])) <= 1, "Changed reciprocal signal"
    )

    def digest(x):
        return sha256(x.astype("<i8").tobytes()).hexdigest()

    receipt = dict(
        source=a,
        receiver=b,
        pickups=ports,
        surround=shell,
        sector_ids=[address[i] for i in ports[1:]],
        central_marker=pilot,
        side_samples=aperture,
        history_sha256=digest(trace),
        reverse_sha256=digest(reverse),
        sample={
            str(n): trace[n, :7].tolist()
            for n in (5, 6, 7, 8, 9, 12, 14, 16, 24, 32, 48, 64)
        },
        hand=det.hand(a, b, 0, 12),
        remote_hand=det.hand(b, a, 0, 12),
    )
    return bank, trace, reverse, guide, receipt
