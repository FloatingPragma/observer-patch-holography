"""Read both phase outcomes after each of two productive comparisons."""

from hashlib import sha256
import json
from math import cos, exp, log, sin
from pathlib import Path

import networkx as nx
import numpy as np

from model.candidate_laws.reciprocal_seam import electric
from ......record_ball.recovery.vacuum.ray.recurrence.commits import records
from ......record_ball.recovery.vacuum.ray.transfer.ground import read as ground
from ... import read as pulse

HERE = Path(__file__).resolve().parent
rounded = pulse.frequency
KAPPA = 18
H = 1 / 3
THETA = 1 / 12


def certify(source, edges):
    i = source["edge"]
    x, y = source["owners"]
    assert edges[i] == (x, y)
    left = electric.DOUBLE if source["before"] == -3 else electric.VACANT
    terms = electric.repair_terms(left, 6 - left)
    for coin in (0, 1):
        pair = sorted(
            (t for t in terms if t.collar[0] == coin), key=lambda t: abs(t.flux)
        )
        assert len(pair) == 2 and pair[0].collar == pair[1].collar
        assert [t.flux for t in pair] == [0, source["nonzero"]]
        assert pair[0].amplitude == -pair[1].amplitude
        assert pair[1].amplitude ** 2 * 4 == 1
    assert source["nonzero"] ** 2 * H / (2 * KAPPA) == THETA


def ticks(g, ports, x):
    ball = nx.single_source_shortest_path_length(g, x, cutoff=2)
    assert all(
        a in ball for z, n in ball.items() if n < 2 for a, _, s in ports[z] if s != 3
    )
    counts = [sum(n == k for n in ball.values()) for k in [1, 2]]
    assert min(counts) > 0
    return counts


def moments(c):
    """c5 covariance at the starting electric read and the next quiet one."""
    m = c.T @ c
    assert np.abs(m).sum(axis=1).max() <= 12
    eig, basis = np.linalg.eigh(m)
    assert 0 < eig.min() and eig.max() <= 12
    omega = np.sqrt(eig * (1 - eig / 36))
    per_mode = 9 * (c @ basis) ** 2 / omega
    phase = (2 * 3 / 108) ** 2
    for i in ground.SOURCES:
        v = phase * per_mode[i].sum()
        z = phase * per_mode[i] @ (1 - eig / 18)
        d = int(c[i] @ c[i])
        delta = d / 54
        assert 0 <= v < 16 / 324 and v / 3 <= z <= v and d in (0, 1, 2)
        yield v, z, delta


def probabilities(v, z, delta):
    """Codes S for equal successive phase signs and C for a change."""
    a = exp(-v / 2)
    first = a * cos(THETA)
    second = a * (cos(THETA) + cos(THETA - delta)) / 2
    cross = (
        exp(-v - z) * cos(2 * THETA - delta / 2) + exp(-v + z) * cos(delta / 2)
    ) / 2
    raw = {}
    for i, s in (("S", 1), ("C", -1)):
        for j, t in (("S", 1), ("C", -1)):
            raw[i + j] = (1 + s * first + t * second + s * t * cross) / 4
    r = (1 + first) / 2
    gap = raw["SS"] - r * r
    assert min(raw.values()) > 0 and abs(sum(raw.values()) - 1) < 1e-14
    assert abs(raw["SS"] + raw["SC"] - r) < 1e-14
    if delta == 0:
        assert abs(gap) < 1e-14 and v == z == 0
    else:
        assert gap > 1 / 8000
    return r, raw, gap


def bridge():
    """Start on the phase line. Test either clock orientation and an unread step."""
    rows = []
    initial = np.array([1.0, -1.0]) / np.sqrt(2)
    for sign in (1, -1):
        u = np.diag([1, np.exp(-1j * sign * THETA)])
        test = np.outer(initial, initial)
        quad = np.array([1, 1j]) / np.sqrt(2)
        a = u @ initial
        b = u @ test @ a
        free = u @ a

        def hit(v):
            return abs(initial.conj() @ v) ** 2

        q = abs(quad.conj() @ a) ** 2
        r = hit(a)
        assert abs(q - (1 + sign * sin(THETA)) / 2) < 1e-14
        assert abs(hit(b) - r * r) < 1e-14
        assert abs(hit(free) - cos(THETA) ** 2) < 1e-14
        assert hit(free) < hit(b) - 0.003
        rows.append(
            dict(
                orientation=sign,
                quadrature=rounded(q),
                single=rounded(r),
                repeated=rounded(hit(b)),
                unread_middle=rounded(hit(free)),
            )
        )
    return rows


def home_comparison():
    """Joint same-sign and home transition rates on the common duty."""
    ref = ground.ref
    home = ref.prepare()
    current = home
    source = np.array([1.0, -1.0]) / np.sqrt(2)
    proj = np.outer(source, source)
    tick = np.diag([1, np.exp(-1j * THETA)])
    rows = []
    for n in range(3):
        # No active-colour relay between the cuts at the source.
        joint = np.kron(source, home.ravel()).reshape(2, 3, -1)
        actual = sum(v @ v.conj().T for v in joint)
        p = float(np.vdot(source, source).real)
        np.testing.assert_allclose(actual, p * ref.ID / 3, atol=2e-14, rtol=0)
        np.testing.assert_allclose(
            ref.home(current), np.diag([p, p, 1]) / 3, atol=2e-14, rtol=0
        )
        a, b = ref.read_home(actual), ref.read_home(ref.home(current))
        for key in ("A", "B", "H"):
            assert a[key]["to_reference"] == a[key]["from_reference"]
            assert abs(b[key]["to_reference"] - p * b[key]["from_reference"]) < 1e-10
        rows.append(
            dict(
                commits=n,
                mass=rounded(p),
                common_flag=a["A"],
                active_only_control=b["A"],
            )
        )
        if n < 2:
            source = proj @ tick @ source
            for site in ("b", "j"):
                current = ref.visit(current, site, THETA / 2)[ref.A]
    return rows


def read():
    facts, ports, _, _ = records.geometry()
    g = nx.Graph(
        (i, a) for i, n in ports.items() for a, _, s in n if a in ports and s != 3
    )
    evidence = json.loads((records.HERE / "record.json").read_bytes())
    assert evidence["manifest_sha256"] == facts["manifest_sha256"]
    assert records.digest(records.pilot.mv.r.PORTS) == pulse.ball.path(None)["ports"]
    modes = ground.ray.MODES
    sources = json.loads(modes.read_bytes())["sharp"]["strict_seams"]
    edges, _, c = ground.setup()
    assert (
        records.digest(ground.ray.marker.FIELD / "manifest.json")
        == facts["chart_sha256"]
    )
    rows = c[ground.SOURCES]
    gram = rows @ rows.T
    assert np.array_equal(gram, np.diag(np.diag(gram)))
    out = []
    for source, (v, z, delta) in zip(sources, moments(c), strict=True):
        certify(source, edges)
        i = source["edge"]
        x, y = source["owners"]
        assert g.has_edge(x, y)
        commits = [ticks(g, ports, a) for a in [x, y]]
        if i == 71:
            assert commits[0] == [
                len(row) for row in evidence["journals"][str(x)]["commits"][:2]
            ]
        r, raw, gap = probabilities(v, z, delta)
        out.append(
            dict(
                edge=i,
                owners=[x, y],
                first_two_new_addresses=commits,
                faces=int(c[i] @ c[i]),
                phase_variance=rounded(v),
                adjacent_covariance=rounded(z),
                commutator_over_i=rounded(delta),
                same=rounded(r),
                word={k: rounded(a) for k, a in raw.items()},
                excess_ss=rounded(gap) if delta else 0,
            )
        )
    r = cos(THETA / 2) ** 2
    return dict(
        release=facts["release"],
        run=facts["run"],
        manifest=facts["manifest_sha256"],
        chart_sha256=facts["chart_sha256"],
        ports_sha256=records.digest(records.pilot.mv.r.PORTS),
        modes_sha256=sha256(modes.read_bytes()).hexdigest(),
        strict=out,
        bridge_controls=bridge(),
        home=home_comparison(),
        bridge_conditional=dict(
            log_step=rounded(-log(r)),
            Lambda_in_inverse_squared_light_ticks=rounded(3 * log(r) ** 2),
        ),
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2, allow_nan=False))
