"""Infer gateway incidence and response, then select all long native material components."""

import hashlib
import math
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components, shortest_path
from apparatus import rotations
from formation import input_file, mv
from wide_board import material, ball


def gateway_survey(ext, nb):
    count = len(nb)
    rng = np.random.default_rng(49210715)
    # At disjoint gateway ends, prepare opposite sectors. A negative native sign
    # is fair whatever the internal material has done before this appointment.
    # The shared word is posted locally at both ends, with no peer name in it.
    kinds, which = np.unique(ext % 12, return_inverse=True, axis=0)
    reg = which.flatten()
    surveys = []
    for cut in (0, 9, 32):
        marks = rng.integers(0, 256, (len(ext), 16), dtype=np.uint8)
        upper = {bytes(v): int(port) for v, port in zip(marks, ext[:, 1], strict=True)}
        pairs = sorted(
            (int(a), upper[bytes(v)]) for a, v in zip(ext[:, 0], marks, strict=True)
        )
        assert len(upper) == len(ext) and pairs == sorted(map(tuple, ext.tolist()))
        surveys.append(
            dict(
                age=cut,
                matched=len(pairs),
                sha256=hashlib.sha256(marks.tobytes()).hexdigest(),
            )
        )
    # Actual four-shot words at each end of the USB links were independently
    # written. Test both successive sweeps, using the recorded local slot maps.
    gates = np.fromfile(input_file("L6.gates"), np.uint8).reshape(count, 3)
    slots = {
        int(12 * c + (int(gates[c, j]) & 15)): 3 * c + j
        for c in range(count)
        for j in range(3)
    }
    ca = np.array([slots[int(x)] for x in ext[:, 0]])
    cb = np.array([slots[int(x)] for x in ext[:, 1]])
    real = []
    for f in ("L6.external", "L6.external2"):
        b = np.fromfile(input_file(f), np.uint8) & 15
        real.append(int(np.sum(b[ca] == b[cb])))
        assert real[-1] == len(ext)
    axes = np.array(
        [[1, 0, 0], [0, 1, 0], [0, 0, 1], [1, 1, 0], [0, 1, 1], [1, 0, 1]], float
    )
    axes /= np.linalg.norm(axes, axis=1)[:, None]
    v0, v1 = mv.port_vectors()
    proof = []
    active = []
    n = 2**18
    eps = math.sqrt(math.log(2 * 8192 / 0.01) / (2 * n))
    for p, q in kinds:
        table = rotations(int(p), int(q))
        anti = np.array_equal(v0[p], -v0[q]) and np.array_equal(v1[p], -v1[q])
        if anti:
            np.testing.assert_allclose(
                table, np.broadcast_to(np.eye(3), table.shape), atol=1e-14
            )
        R = table[8]
        click = np.clip(1 - np.einsum("ai,sij,aj->sa", axes, R, axes) ** 2, 0, 1)
        clicks = rng.binomial(n, click)
        detected = bool(np.max(clicks / n) > 2 * eps)
        assert detected != anti
        proof.append(
            dict(
                ports=[int(p), int(q)], antipodal=anti, terminal_counts=clicks.tolist()
            )
        )
        active.append(detected)
    active = np.array(active)[reg]
    return active, dict(
        reciprocal_old_marks=real,
        discovery=surveys,
        orientation_calibration=proof,
        trials_per_axis=n,
        simultaneous_count_halfwidth=eps,
    )


def survey(all_rooms=False):
    sector, _, nb, ext = material()
    c = len(nb)
    active, report = gateway_survey(ext, nb)
    x, y = (ext[active] // 12).T
    _, labels = connected_components(
        coo_matrix((np.ones(len(x)), (x, y)), shape=(c, c)).tocsr(), directed=False
    )
    order = np.argsort(labels, kind="stable")
    cuts = np.r_[0, np.cumsum(np.bincount(labels))]
    rooms = []
    largest = 0
    for lab in np.flatnonzero(np.diff(cuts) >= 13):
        members = order[cuts[lab] : cuts[lab + 1]]
        metric = np.array(
            [
                [dd[int(v)] for v in members]
                for dd in (ball(nb, u, len(members) - 1) for u in members)
            ]
        )
        largest = max(largest, int(metric.max()))
        choice = np.argwhere(metric == 12)
        if not len(choice):
            continue
        src, dst = choice[0]
        local = {int(cell): i for i, cell in enumerate(members)}
        chosen = np.flatnonzero((labels[ext[:, 0] // 12] == lab) & active)
        live = ext[chosen]
        edges = np.array(
            [
                [12 * local[int(a // 12)] + a % 12, 12 * local[int(b // 12)] + b % 12]
                for a, b in live
            ],
            np.int32,
        )
        a, b = (edges // 12).T
        road = shortest_path(
            coo_matrix(
                (np.ones(len(a)), (a, b)), shape=(len(members), len(members))
            ).tocsr(),
            directed=False,
            unweighted=True,
        ).astype(int)
        incumbent = int(np.argmax(np.minimum(metric[src], metric[dst])))
        rooms.append(
            dict(
                source=int(src),
                receiver=int(dst),
                incumbent=incumbent,
                cell_ids=members.tolist(),
                geometry=metric.tolist(),
                live_length=road.tolist(),
                local_edges=edges.tolist(),
            )
        )
    rooms.sort(key=lambda z: z["cell_ids"][z["source"]])
    report.update(
        total_gateways=len(ext),
        transmitting_gateways=int(active.sum()),
        largest_material_component=int(max(np.bincount(labels))),
        max_ambient_separation_in_13cell_components=largest,
        eligible_components=len(rooms),
        selected_by_global_address=[
            [a["cell_ids"][a["source"]], a["cell_ids"][a["receiver"]]] for a in rooms
        ],
    )
    return sector, report, rooms if all_rooms else rooms[:3]
