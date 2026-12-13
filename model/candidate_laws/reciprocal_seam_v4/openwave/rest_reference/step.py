"""One live electric cut on an otherwise balanced Level 4 guide."""

import json
from itertools import pairwise

import networkx as nx
import numpy as np

from ... import source as s
from ...dynamics import _layers
from ...research.free_records.box import cli
from ..transfer.calendar import schedule
from ..threshold_readout.induced import calibration

SITES = [
    4174,
    4175,
    4173,
    4165,
    4167,
    4166,
    1673,
    1678,
    1679,
    1677,
    1669,
    1671,
    1668,
    3848,
    3896,
    3899,
    3898,
    3901,
    3893,
    3882,
    3885,
    3887,
    3886,
    3874,
    4065,
    4076,
    4079,
    4078,
    4073,
    4075,
    4072,
    4084,
    4087,
    4086,
    4092,
    4081,
    4058,
    4059,
    4057,
    4062,
    4050,
    4051,
    4048,
    3920,
    3923,
    3922,
    3934,
    3935,
    3933,
    3930,
    3953,
    3964,
    3958,
    3959,
    3957,
    3946,
    3949,
    3951,
    3948,
    3942,
    2649,
    2654,
    2655,
    2652,
    2646,
    2777,
    2779,
    2776,
    2644,
    2676,
    2679,
    2678,
    2684,
    2687,
    2685,
    2682,
    2683,
    2680,
    2660,
    3736,
    3760,
    3763,
    3762,
    3774,
    3769,
    3722,
    3725,
    3727,
    3726,
    3721,
    4870,
    4876,
    4879,
    4878,
    4873,
    4875,
    4874,
    4921,
    4926,
    4927,
    4925,
    4922,
    4901,
    4909,
    4911,
    4908,
    4902,
    1433,
    1438,
    1439,
    1437,
    1429,
    1462,
    1463,
    1460,
    1428,
    1512,
    1524,
    1527,
    1525,
    1514,
    1517,
    1519,
    1518,
    1506,
    1507,
    1505,
    1314,
    1326,
    1327,
    1324,
    1318,
    5017,
    5022,
    5023,
    5021,
    5018,
    5041,
    5043,
    5040,
    5016,
    1316,
    1336,
    1339,
    1338,
    1341,
    1333,
    1335,
    1332,
    1300,
    1303,
    1302,
    1481,
    1486,
    1474,
    1475,
    1472,
    1376,
    1379,
    1377,
    1388,
    1382,
    1383,
    1380,
    1400,
    1352,
    324,
    368,
    371,
    370,
    325,
    333,
    330,
    331,
    329,
    134,
    140,
    143,
    141,
    138,
    185,
    190,
    178,
    179,
    177,
    154,
    157,
    149,
    182,
    183,
    180,
    168,
    212,
    215,
    214,
    220,
    209,
    162,
    174,
    175,
]
N = len(SITES)
R = N // 2
CUT = R - 1
PIN = "c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6"
DIGEST = "bcb6e3a640ca2d4214c754f6d02720a0b0754006203deb0b2831d1982c1e9593"


def wire(mounted=False):
    path = s.RUNS / "level4-seed2026120113.npz"
    runs = json.loads((s.RUNS / "manifest.json").read_bytes())
    assert runs["release"] == s.RELEASE and s.digest(path) == DIGEST
    assert any(
        run.get("archive_sha256") == DIGEST and run["level"] == 4
        for run in runs["runs"]
    )
    if mounted:
        manifest = s.MANIFEST.parent.parent / "level4" / "manifest.json"
        assert s.digest(manifest) == PIN
        src = json.loads(manifest.read_bytes())
        assert src["release"] == s.RELEASE and src["seed"] == s.SEED
        assert (
            src["files"]["level4/" + path.name]["sha256"]
            == s.digest(manifest.parent / path.name)
            == DIGEST
        )
    with np.load(path) as archive:
        raw = archive["primary_rows"]
        ports, _ = s.native_inputs(archive["neighbors"], archive["reverse"], raw)
        ranks = np.ascontiguousarray(raw[:, 8:14]).view("<u2")
    prio = {(i, int(j)): int(ranks[i, k]) for i, p in enumerate(ports) for k, j in p}
    assert all(prio[b, a] == v > 0 for (a, b), v in prio.items())
    edges = list(pairwise(SITES))
    priority = [prio[e] for e in edges]
    assert len(set(SITES)) == N == 200 and all(a != b for a, b in pairwise(priority))
    order = sorted(range(N - 1), key=priority.__getitem__)
    layers = [[order[j] for j in layer] for layer in _layers([edges[j] for j in order])]
    assert len(layers) == 5
    # At offset zero a lower at index 0 gives -2 on all path links.
    external = nx.Graph(sorted(prio))
    external.remove_edges_from(edges)
    return_path = nx.shortest_path(external, SITES[R], SITES[CUT])
    required = dict.fromkeys(external, 0)
    required.update(dict.fromkeys(SITES, 1))
    required[SITES[0]] = required[SITES[-1]] = -1
    held = {}
    field = []
    for component in nx.connected_components(external):
        active = component.intersection(SITES)
        if not active:
            continue
        total = sum(required[i] for i in active)
        outside = sorted(component - active)
        # Complete each component with the fewest held singles compatible
        # with +1 and -3, then use a spanning tree to close the writes.
        lower = (total + 2) // 3
        labels = [5] * lower + [1] * (3 * lower - total)
        assert total >= 0 and len(outside) >= len(labels)
        for x, k in zip(outside, labels):
            held[x] = k
            required[x] = 1 if k == 1 else -3
        for i, j in reversed(
            list(nx.bfs_edges(external, min(active), sort_neighbors=sorted))
        ):
            if required[j]:
                field.append([j, i, required[j]])
                required[i] += required[j]
                required[j] = 0
    assert not any(required.values())
    return dict(
        release=s.RELEASE,
        level=4,
        seed=s.SEED,
        manifest_sha256=PIN,
        archive_sha256=DIGEST,
        holders=SITES,
        priorities=priority,
        layers=layers,
        cut=CUT,
        bypass=return_path,
        held=sorted(map(list, held.items())),
        fixed=field,
    )


def visit(v, active, f, g):
    # The one lower sees a diagonal price jump f at the chosen cut.
    # All other electric terms are common to all positions.
    a = np.array(active, dtype=int)
    b = a + 1
    d = (f / 2) * (a == CUT)
    w = np.hypot(g, d)
    h = np.exp(-1j * (g + f * (a >= R) + d))
    stay = h * (np.cos(w) + 1j * d * np.sin(w) / w)
    other = h * (np.cos(w) - 1j * d * np.sin(w) / w)
    hop = h * 1j * g * np.sin(w) / w
    out = v.copy()
    out[R:] *= np.exp(-1j * f)
    out[a] = stay[:, None] * v[a] + hop[:, None] * v[b]
    out[b] = hop[:, None] * v[a] + other[:, None] * v[b]
    return out


def sweep(layers, f, g, cut=False):
    v = np.eye(N, dtype=complex)
    for layer in layers:
        v = visit(v, [k for k in layer if k != CUT or not cut], f, g)
    return v


def launch(layers, p, g, centre=48, width=8):
    # Cancel only balanced visits when building the initial direction.
    _, _, prefix = schedule(layers, N - 1)
    j = np.arange(N)
    d = np.sin(p) / np.hypot(1 / np.tan(g), np.sin(p))
    v = np.exp(1j * p * j) * np.sqrt(1 + d * (-1) ** j)
    v *= np.exp(-(((j - centre) / width) ** 2) / 4) * (abs(j - centre) <= 4 * width)
    for layer in reversed(prefix):
        v = visit(v[:, None], layer, 0, -g).ravel()
    assert not np.any(v[R:])
    return v / np.linalg.norm(v)


def cone(layers, degree):
    # Sites that could reach a cut visit, computed only from enrolment.
    def predecessors(order):
        touched = np.zeros(N, dtype=bool)
        for _ in range(degree):
            for layer in reversed(order):
                a = np.array(layer)
                touched[a] = touched[a + 1] = touched[a] | touched[a + 1]
                if CUT in layer:
                    touched[CUT : CUT + 2] = True
            yield touched.copy()

    return np.stack([list(predecessors(order)) for order in (layers, layers[::-1])])


def series(n):
    # Factor y^k sin(delta), y=(1-cos(delta))/2.
    sine = np.ones(1)
    weights = np.zeros(n)
    c = 1.0
    for k in range(n):
        weights[: k + 1] += c * sine
        c *= (2 * k + 2) / (2 * k + 3)
        sine = np.convolve(sine, [-0.25, 0.5, -0.25])[1:]
    return weights, c


def resolution(v, z, light, voltage):
    n = light.shape[1]
    weights, c = series(n)
    rho = (1 + np.sin(abs(voltage) / 2)) / 2
    assert abs(voltage) < np.pi
    err = c * rho**n / (1 - rho)

    def tail(state):
        risks = light @ abs(state) ** 2
        return float(abs(weights) @ (2 * np.sqrt(np.prod(risks, axis=0))))

    return dict(
        angle_error=float(err),
        initial=tail(v),
        final=tail(z),
        total=2 * float(err) + tail(v) + tail(z),
    )


G = np.pi / 4
STOPS = (0, 40, 80)
DEGREE = 18
OFFSETS = (0, 1, -1, 2, 3, 16, 17, 34)
SPEEDS = (1.1, 0.81)


def separated(layers):
    # The two one-hundred-holder analysers share the native clock. Leave
    # the cut idle and keep the waits of the full experiment.
    from scipy.linalg import schur

    step = sweep(layers, 0.0, G, cut=True)
    k = np.zeros_like(step)
    for sl in (slice(R), slice(R, N)):
        z, basis = schur(step[sl, sl], output="complex")
        theta = -np.angle(np.diag(z))
        expected = np.pi / 2 - 2 * np.arcsin(
            np.cos(np.arange(R) * np.pi / R) / np.sqrt(2)
        )
        np.testing.assert_allclose(np.sort(theta), expected, atol=3e-13, rtol=0)
        k[sl, sl] = (basis * theta) @ basis.conj().T
    return step, k


def arms(v, step):
    rates = abs(v) ** 2
    masses = np.array([rates[:R].sum(), rates[R:].sum()])
    y = v.copy()
    pairs = []
    for _ in range(DEGREE):
        y = step @ y
        a = y * v.conj()
        row = np.array([a[:R].sum(), a[R:].sum()])
        pairs.append(
            np.stack([(masses + row.real) / 2, (masses + row.imag) / 2], axis=1)
        )
    return dict(
        locations=rates.tolist(), mass=masses.tolist(), ports=np.array(pairs).tolist()
    )


def means(record):
    bins = np.asarray(record["ports"])
    corr = (2 * bins[:, :, 0] - record["mass"]) + 1j * (
        2 * bins[:, :, 1] - record["mass"]
    )
    weights, _ = series(DEGREE)
    phases = 1j ** np.arange(1, DEGREE + 1)
    return (
        np.pi / 2 * np.array(record["mass"]) - weights @ (phases[:, None] * corr).imag
    )


def switching(v, layers, u):
    value = v[:, None]
    f = u * 2 / 27

    def active(x, layer):
        j = np.asarray(layer)
        return float(G * np.linalg.norm(x[j] - x[j + 1]) ** 2)

    samples = []
    for n in range(STOPS[-1] * len(layers)):
        layer = layers[n % len(layers)]
        p = active(value, layer)
        before = p + f * np.linalg.norm(value[R:]) ** 2
        value = visit(value, layer, f, G)
        after = active(value, layer) + f * np.linalg.norm(value[R:]) ** 2
        assert abs(after - before) < 1e-12
        samples.append(p)
    samples.append(active(value, layers[0]))
    return value.ravel(), samples


def read(mounted=False):
    chart = wire(mounted)
    g, chi, sha = calibration()
    assert abs(g - G) < 1e-12 and abs(chi - 1 / 108) < 1e-12
    layers = chart["layers"]
    free, k = separated(layers)
    light = cone(layers, DEGREE)
    trials = []
    for p in SPEEDS:
        v = launch(layers, p, G)
        src = arms(v, free)
        initial = float(np.vdot(v, k @ v).real)
        for u in OFFSETS:
            f = u * 2 / 27
            pay = len(layers) * f
            rem = float(np.angle(np.exp(1j * pay)))
            y, exchange = switching(v, layers, u)
            matrix = sweep(layers, f, G)
            reports = []
            for t in STOPS[1:]:
                z = np.linalg.matrix_power(matrix, t) @ v
                if t == STOPS[-1]:
                    np.testing.assert_allclose(y, z, atol=1e-12, rtol=0)
                end = arms(z, free)
                moved = end["mass"][1]
                gain = float(np.vdot(z, k @ z).real) - initial
                delta = float((means(end) - means(src)).sum())
                b = resolution(v, z, light, rem)
                assert abs(delta - gain) < 3.2e-6
                assert abs(gain + rem * moved) <= b["total"] + 1e-12
                reports.append(
                    dict(
                        sweeps=t,
                        readings=end,
                        kinetic_gain=gain,
                        inferred_gain=delta,
                        electric_gain=pay * moved,
                        mismatch=gain + pay * moved,
                        folded_residual=gain + rem * moved,
                        bound=b,
                        exchange_gain=exchange[t * len(layers)] - exchange[0],
                        net_switch_input=exchange[t * len(layers)]
                        - exchange[0]
                        + f * moved,
                    )
                )
            trials.append(
                dict(
                    phase=p,
                    offset=u,
                    sweep_step=pay,
                    principal_step=rem,
                    initial=src,
                    kinetic_start=initial,
                    stops=reports,
                )
            )
    return dict(
        **chart,
        calibration_sha256=sha,
        exchange=g,
        electric=chi,
        half_width=R,
        sweep_counts=len(layers),
        degree=DEGREE,
        trials=trials,
    )


if __name__ == "__main__":
    cli(read, __file__)
