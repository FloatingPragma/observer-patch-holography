"""Home masks, absolute balance and changes on the four complete small releases."""

import argparse
import json
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from pathlib import Path
from struct import iter_unpack

from model.candidate_laws.reciprocal_seam.openwave.row_01.port_reference import chart
from model.candidate_laws.reciprocal_seam.openwave.row_12.closed_components.measure import (
    ABSENT,
    MANIFESTS,
    RELEASE,
    components,
    fetch_inputs,
    require,
    sharp_basis,
)

HERE = Path(__file__).resolve().parent
SPLITS = (F(0), F(1), F(1, 3), F(2, 3), F(1, 2), F(1, 4), F(-1))


def charges(t):
    return (0, 1, 1, 1, -3 * t, -3 * (1 - t), -3)


def feasible(singles, doubles, t, centre=False):
    """A witness or None. Eliminate the colour and lower counts exactly."""
    u, v = charges(F(t))[4:6]
    slack = singles - 3 * doubles
    for a in range(singles + 1):
        need = slack - a * (1 - u)
        if v == 1:
            if need:
                continue
            candidates = range(singles - a + 1)
        else:
            value = need / (1 - v)
            if value.denominator != 1 or not 0 <= value <= singles - a:
                continue
            candidates = (int(value),)
        for b in candidates:
            c = singles - a - b
            if not centre or (c % 3 == 0 and (a + b) % 2 == 0):
                return c, a, b
    return None


def read_graph(data):
    rows = list(iter_unpack("48B", data["rows.u8"]))
    peers = list(iter_unpack("<3I", data["neighbors.u32"]))
    back = list(iter_unpack("3B", data["reverse.u8"]))
    require(len(peers) == len(rows) == len(back), "Incomplete geometry")
    adj = [[] for _ in rows]
    strict = []
    for i, row in enumerate(rows):
        require(row[0] in (0, 1, 2), "Home load")
        for s, j in enumerate(peers[i]):
            z = back[i][s]
            require(peers[j][z] == i and back[j][z] == s, "Reciprocity")
            live = bool(row[7] & (1 << s) and rows[j][7] & (1 << z))
            status = row[4 + s] >> 4
            require(status in (0, 1, 3) and live == (status != 3), "Enrollment")
            require(rows[j][4 + z] >> 4 == status, "Service")
            if live:
                adj[i].append(j)
            if status == 1 and i < j:
                require({row[0], rows[j][0]} == {0, 2}, "Strict loads")
                strict.append((i, j))
    require(
        len({x for edge in strict for x in edge}) == 2 * len(strict), "Strict reuse"
    )
    return rows, peers, adj, strict


def check_witness(adj, strict, group, rows, witness, t):
    """Calibrate on a spanning tree, then apply both strict orders locally."""
    colours, a, b = witness
    labels = iter([1] * colours + [4] * a + [5] * b)
    q = charges(t)
    rho = {i: q[next(labels) if rows[i][0] == 1 else 3 * rows[i][0]] for i in group}
    require(next(labels, None) is None, "Spare single")
    root = group[0]
    queue = [root]
    parent = {root: None}
    for i in queue:
        for j in adj[i]:
            if j not in parent:
                parent[j] = i
                queue.append(j)
    require(set(parent) == set(group), "Boundary opened")
    sums = rho.copy()
    field = {(i, j): 0 for i in group for j in adj[i]}
    for i in reversed(queue[1:]):
        j = parent[i]
        field[i, j] = sums[i]
        field[j, i] = -sums[i]
        sums[j] += sums[i]
    require(sums[root] == 0, "Outside source needed")
    for i in group:
        require(sum(field[i, j] for j in adj[i]) == rho[i], "Gauss")
        require(all(field[i, j] == -field[j, i] for j in adj[i]), "Opposite readings")
    # The strict edges have disjoint endpoints. Quiet services change nothing.
    tested = 0
    for i, j in strict:
        if i not in rho:
            continue
        for left, right in ((4, 5), (5, 4)):
            new = field[i, j] + q[left] - rho[i]
            facing = field[j, i] + q[right] - rho[j]
            require(new == -facing, "Charge not conserved")
            for x, y, f, k in ((i, j, new, left), (j, i, facing, right)):
                other = sum(field[x, h] for h in adj[x] if h != y)
                require(other + f == q[k], "After repair")
            tested += 1
    return tested


def family(label):
    return "C" if label < 4 else "U" if label == 4 else "L"


def small_pair(seed):
    """Synthetic repetitions on the fixed two leaves. No term selected by charge."""
    shots = {k: [] for k in ("CC", "CU", "CL", "UC", "UU", "UL", "LC", "LU", "LL")}
    for shot in range(64):
        key = "".join(family(sharp_basis(1, i, seed, shot)) for i in (112, 113))
        shots[key].append(shot)
    accepted = {}
    for t in SPLITS:
        q = charges(t)
        counts = Counter()
        for x, y in product(range(1, 6), repeat=2):
            if q[x] + q[y] == 0:
                counts[family(x) + family(y)] += 1
        accepted[str(t)] = dict(counts)
    return {"replayed_shots": shots, "balanced_pairs_of_25": accepted}


def compare_turns():
    """Compose the actual signed pulses, keeping both pointer outcomes."""
    import numpy as np
    from model.experiments.joined_seam.current_epoch import oriented_cell_frames

    cert = json.loads(chart.CERT.read_text())
    row = next(x for x in cert[chart.WORDS] if x["map"] == list(range(12)))
    idle, word = row["vertex_generator_words"]
    words = cert[chart.WORDS][19]["vertex_generator_words"]
    forward = min(words, key=lambda x: (len(x), x))
    require(forward * 2 == word, "Chart 38 squared")
    turns = chart.frames()
    require(
        not idle and chart.rotate(turns, word) == tuple(-x for x in chart.IDENTITY),
        "Lift",
    )
    p, w = (np.array(frame.evalf(), dtype=float).T for frame in oriented_cell_frames())
    p /= np.linalg.norm(p, axis=1)[:, None]
    w /= np.linalg.norm(w, axis=1)[:, None]
    sigma = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])

    def pulse(i, angle):
        x, y, z = p[i]
        cross = np.array([[0, -z, y], [z, 0, -x], [-y, x, 0]])
        colour = (np.eye(3) - np.outer(p[i], p[i]) - 1j * cross) / 2
        weak = (np.eye(2) + np.einsum("a,aij->ij", w[i], sigma)) / 2
        result = np.eye(5, dtype=complex)
        result[:3, :3] += np.expm1(1j * angle) * colour
        result[3:, 3:] += np.expm1(-1j * angle) * weak
        return result

    opposite = dict(cert["two_pulse_vertex_generators"])
    angle = 2 * np.pi / 5
    turn = np.eye(5)
    for i in word:
        turn = pulse(opposite[i], -angle) @ pulse(i, angle) @ turn
    require(np.max(abs(turn - np.diag([1, 1, 1, -1, -1]))) < 1e-12, "Compiled turn")
    # On the controlled path each full swap is reversed. The returned
    # pair carries the product of the two turns. The other path is idle.
    signals = {}
    for k in range(3):
        single = np.linalg.matrix_power(turn, k)
        pair = np.kron(single, single)
        result = []
        for sign in (1, -1):
            prob = np.sum(abs((np.eye(25) + sign * pair) / 2) ** 2, axis=0)
            require(np.max(abs(prob - np.rint(prob))) < 1e-12, "Ambiguous output")
            result.append(np.rint(prob).astype(int).reshape(5, 5).tolist())
        signals[str(k)] = {"plus": result[0], "minus": result[1]}
    return {
        "certificate_sha256": sha256(chart.CERT.read_bytes()).hexdigest(),
        "word": word,
        "by_repetitions": signals,
    }


def inspect(archive, run):
    manifest, data = fetch_inputs(archive, run)
    rows, peers, adj, strict = read_graph(data)
    seed = manifest["seed"]
    cohorts = components(adj)
    result = {
        "manifest_sha256": MANIFESTS[run],
        "seed": seed,
        "input_sha256": {k: sha256(v).hexdigest() for k, v in data.items()},
        "strict_edges": len(strict),
        "components": [],
    }
    for group in cohorts:
        h = Counter(rows[i][0] for i in group)
        witnesses = {}
        for t in SPLITS:
            w = feasible(h[1], h[2], t)
            if w is not None:
                orders = check_witness(adj, strict, group, rows, w, t)
                witnesses[str(t)] = {"C_U_L": w, "strict_orders_checked": orders}
                centered = feasible(h[1], h[2], t, centre=True)
                if centered is not None:
                    check_witness(adj, strict, group, rows, centered, t)
                witnesses[str(t)]["centre_zero_C_U_L"] = centered
        result["components"].append(
            {
                "first": group[0],
                "owners": len(group),
                "seams": sum(len(adj[i]) for i in group) // 2,
                "vacant_single_double": [h[j] for j in range(3)],
                "feasible": witnesses,
            }
        )

    # Only now compare sharp shot zero with the inferred label support.
    saved = list(iter_unpack("8b", data["electric.i8"]))
    require(json.loads(data["electric-summary.json"])["shot"] == 0, "Shot")
    require(len(saved) == len(rows) == manifest["owners"], "Size")
    labels = [sharp_basis(row[0], i, seed, 0) for i, row in enumerate(rows)]
    for i, lab in enumerate(labels):
        record = saved[i]
        require(record[5] == charges(0)[lab], "Sharp label")
        for s, j in enumerate(peers[i]):
            require((record[s] != ABSENT) == (j in adj[i]), "Enrolled")
            if j in adj[i]:
                require(record[s] == -saved[j][peers[j].index(i)], "Facing")
        require(
            record[6] - record[5] == sum(x for x in record[:3] if x != ABSENT), "Change"
        )
    for group, entry in zip(cohorts, result["components"], strict=True):
        c = Counter(labels[i] for i in group)
        n = c[1] + c[2] + c[3]
        offset, slope = n - 3 * (c[5] + c[6]), 3 * (c[5] - c[4])
        require(
            sum(saved[i][5] for i in group)
            == sum(saved[i][6] for i in group)
            == offset,
            "Total",
        )
        entry["shot0"] = {
            "C_U_L": [n, c[4], c[5]],
            "intercept": offset,
            "slope": slope,
            "zero_at_t": str(F(-offset, slope))
            if slope
            else ("none" if offset else "all"),
        }
    if run == "level2":
        ids = (112, 113, 115)
        require(sorted(cohorts[1]) == list(ids), "Three owners")
        require([sorted(adj[i]) for i in ids] == [[115], [115], [112, 113]], "Path")
        require([rows[i][0] for i in ids] == [1, 1, 0], "Occupancy")
        require(all(rows[i][22] != 1 for i in ids), "Unexpected booking")
        result["path"] = small_pair(seed)
        result["path"]["pointer"] = compare_turns()
        result["path"]["home_records"] = {
            str(i): {
                "mask": rows[i][7],
                "peers": peers[i],
                "receipts": rows[i][4:7],
                "sharp0": saved[i],
            }
            for i in ids
        }
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path, help="release observations directory")
    args = parser.parse_args()
    output = {
        "release": RELEASE,
        "runs": {k: inspect(args.archive, k) for k in MANIFESTS},
    }
    print(json.dumps(output, indent=2))


if __name__ == "__main__":
    main()
