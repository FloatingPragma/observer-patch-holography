"""Which private answers, contrasts and sharp charges survive a field comparison?"""

import json
from hashlib import sha256
from itertools import pairwise, product
from math import hypot, pi, sin
from pathlib import Path
from struct import Struct

import networkx as nx
import numpy as np
from scipy.linalg import expm

from ...dynamics import Sector
from ...openwave.row_04 import local
from ...source import MANIFEST, RELEASE, check_chart
from ...research.free_records.box import cli
from ...research.repair_geometry.geometry import BASE
from ...research.work.source_check import PINS, balance, sphere


TOL = 2e-12
# Paths in the already checked camera window, including contacts outside the ten.
BYPASS = (
    (47957863, 47957851, 47957852, 47957850, 47957861, 47957864),
    (
        48006045,
        48006048,
        48006047,
        48006053,
        48006056,
        48006054,
        48006046,
        48006091,
        48006092,
        48006089,
    ),
)


def window(mounted, digest):
    path = Path(__file__).with_suffix(".json")
    if not mounted:
        return json.loads(path.read_bytes())["camera"]["receipts"]
    native = json.loads(
        (
            BASE.parents[3]
            / "reciprocal_seam/openwave/row_13/contrast_floor/camera/readings.json"
        ).read_bytes()
    )["native"]
    low, high = native["first_and_last_storage_row"]
    folder = MANIFEST.parent.parent / "level202-r7904"
    assert sha256((folder / "manifest.json").read_bytes()).hexdigest() == digest

    def extract(name, fmt):
        record = Struct(fmt)
        with (folder / "material" / name).open("rb") as f:
            f.seek(low * record.size)
            data = f.read((high - low + 1) * record.size)
        assert sha256(data).hexdigest() == native["native_window_sha256"][name]
        return lambda i: record.unpack_from(data, (i - low) * record.size)

    raw = extract("rows.u8", "48B")
    keys = extract("keys.u64", "<Q")
    back = extract("reverse.u8", "3B")
    peers = extract("neighbors.u32", "<3I")
    core = extract("core-mask.u8", "B")

    def witness(i, j):
        assert low <= i <= high and core(i) == (1,)
        k = peers(i).index(j)
        x = raw(i)
        return [keys(i)[0], k, back(i)[k], x[4 + k], x[8 + 2 * k] + 256 * x[9 + 2 * k]]

    return [
        [[a, b, witness(a, b), witness(b, a)] for a, b in pairwise(chain + chain[:1])]
        for chain in BYPASS
    ]


def camera(mounted):
    saved = json.loads(BASE.read_bytes())
    rows = window(mounted, saved["manifest_sha256"])
    pin = sha256(json.dumps(rows).encode()).hexdigest()
    assert pin == "8f6d57e83097a89c90e10cdfd46acad514be2f2d7884c70ae0afa1bfa5ee8a5a"
    for chain, cycle in zip(BYPASS, rows, strict=True):
        assert len(set(chain)) == len(chain)
        ids = {}
        for (a, b), (i, j, x, y) in zip(
            pairwise(chain + chain[:1]), cycle, strict=True
        ):
            assert (i, j) == (a, b)
            assert x[1:3] == y[2:0:-1] and x[4] == y[4] > 0
            assert x[3] >> 4 == y[3] >> 4 != 3
            assert (x[3] & 3, (x[3] >> 2) & 3) == ((y[3] >> 2) & 3, y[3] & 3)
            assert ids.setdefault(i, x[0]) == x[0] and ids.setdefault(j, y[0]) == y[0]
        assert cycle[-1][2][3] >> 4 == 1
        for row in saved["layouts"]:
            assert [row["sites"].index(k) for k in (chain[0], chain[-1])] in row[
                "strict"
            ]
            for i in chain:
                if i in row["sites"]:
                    assert row["keys"][row["sites"].index(i)] == ids[i]
    # In the first circuit add integer circulation f along 0 -> 9,
    # returning over the other five edges. All owner divergences agree.
    controls = []
    for f in (0, -1, 1, 12, 108):
        loop = BYPASS[0][::-1]  # 9 back to 0 along the five-edge return path
        delta = dict.fromkeys(loop, 0)
        for a, b in pairwise(loop + loop[:1]):
            delta[a] += f
            delta[b] -= f
        assert not any(delta.values())
        s = Sector(((0, 9),), {0: 5, 9: 4}, (f,))
        p = float(abs(s.evolve(1)[1]) ** 2)
        assert abs(p - transfer((f + 3) ** 2 - f * f)) < TOL
        controls.append(dict(circulation=f, changed=p))
    return dict(manifest=saved["manifest_sha256"], receipts=rows, controls=controls)


def transfer(z):
    g = pi / 4
    w = hypot(g, z / 216)
    return (g * sin(w) / w) ** 2


def strict_bridges(level, mounted):
    graph, loads, q, strict = sphere(level, mounted)
    component = max(nx.connected_components(graph), key=len)
    bridges = {frozenset(e) for e in nx.bridges(graph)}
    sides = {}
    for i, j in sorted(strict):
        if frozenset((i, j)) not in bridges:
            continue
        graph.remove_edge(i, j)
        sides[i, j] = min(
            (nx.node_connected_component(graph, k) for k in (i, j)), key=len
        )
        graph.add_edge(i, j)
    protected = set().union(*sides.values())
    rows = []
    for (i, j), side in sides.items():
        singles = sorted(k for k in side if loads[k] == 1)

        def flux(overrides):
            assignment = balance(component, loads, q, protected, overrides)
            return (1 if j in side else -1) * sum(assignment[k] for k in side)

        fields = sorted(
            {
                flux(dict(zip(singles, values, strict=True)))
                for values in product((-3, 0, 1), repeat=len(singles))
            }
        )
        for f in fields:
            # Outward from the vacancy. Its weak upper preserves f.
            s = Sector(((j, i),), {j: 4, i: 5}, (f,))
            assert s.fluxes == ((f,), (f - 3,))
            for k in (0, 1):
                assert (
                    abs(
                        abs(s.evolve(1, np.eye(2)[k])[1 - k]) ** 2 - transfer(9 - 6 * f)
                    )
                    < TOL
                )
        rows.append(
            dict(
                double=i,
                vacant=j,
                side=sorted(side),
                original_tip_f=flux({}),
                settings=[[f, transfer(9 - 6 * f)] for f in fields],
            )
        )
    return dict(level=level, manifest=PINS[level][0], strict=len(strict), bridges=rows)


def contrast(chart):
    # The copied sign instrument has two outcomes. Discarding them gives the
    # random full-swap channel, including the no-swap outcome.
    trial = local.launch(chart)
    assert set(trial.fluxes) == {(-1, -2)}
    model = local.packet(trial, 0)
    rho = model @ model.conj().T
    marked = {0: rho}
    clean = {}
    odd_floor = 1
    for n in range(19):
        a = local.packet(trial, n)
        clean[n] = local.compare(local.terminal(a))
        m = marked[n]
        odd_floor = min(odd_floor, sum(local.odd(m)[:2]))
        assert abs(m.sum() - 1) < TOL
        i, j = trial.edges[n % 2]
        order = list(local.ORDER)
        left, right = order.index(i), order.index(j)
        swap = np.eye(3)
        swap[[left, right]] = swap[[right, left]]
        gate = expm(-1j * pi / 4 * (np.eye(3) - swap))
        post = gate @ m @ gate.conj().T
        sign = [(np.eye(3) + u * swap) / 2 for u in (1, -1)]
        marked[n + 1] = sum(p @ post @ p for p in sign)
        np.testing.assert_allclose(
            marked[n + 1], (m + swap @ m @ swap) / 2, rtol=0, atol=TOL
        )
    assert odd_floor >= 1 / 3 - TOL

    def collect(bank, n):
        return [
            sum(local.odd(bank[n])[:2]),
            local.score(bank[n], bank[n]),
            local.score(bank[n], bank[n + 2]),
        ]

    waits = (0, 2, 3, 4, 16)
    rows = [
        dict(count=n, clean=collect(clean, n), sign_copy=collect(marked, n))
        for n in waits
    ]
    assert abs(rows[1]["sign_copy"][1] - 0.25) < TOL
    return rows


def lower(mu, variance):
    return max(0.0, 0.5 - (pi**2 / 48) * (variance + (mu + 1.5) ** 2) / 36**2)


def field_bound(chart):
    # Check the sharp input only. The full field trial supplies its own local
    # second moment. No coherent launch is assumed to have a hidden class.
    data = json.loads(Path(__file__).with_name("first.json").read_bytes())
    assert (
        data["level1"] == chart and data["increment"] == 3 and data["price"] == 1 / 108
    )
    assert data["exchange"] == pi / 4
    spectral_cap = 18 * 3**0.5
    seam_cap = spectral_cap * (4 / 15) ** 0.5
    variance = data["variance"]
    assert 0 < variance < seam_cap
    checks = []
    for row in data["records"]:
        mu = row["mean"]
        p = row["readings"]["sharp"]["lower_at_11"]
        lo = lower(mu, variance)
        assert lower(mu, seam_cap) <= lo <= p <= 0.5
        assert abs((1 - row["readings"]["other"]["lower_at_11"]) - p) < TOL
        checks.append([mu, lo, p])
    return dict(
        spectral_bound=lower(0, spectral_cap),
        seam_bound=lower(0, seam_cap),
        variance_cap=seam_cap,
        trial_variance=variance,
        link=data["link"],
        checks=checks,
    )


def read(mounted=False):
    chart = check_chart(mounted)
    graph, _, _, _ = sphere(1, False)
    bridges = {frozenset(edge) for edge in nx.bridges(graph)}
    assert all(frozenset(e["edge"]) in bridges for e in chart["contacts"])
    return dict(
        release=RELEASE,
        level1=chart["manifest_sha256"],
        contrast=contrast(chart),
        balanced_leaf_floor=transfer(9),
        field=field_bound(chart),
        spheres=[strict_bridges(n, mounted) for n in PINS],
        camera=camera(mounted),
    )


if __name__ == "__main__":
    cli(read, __file__)
