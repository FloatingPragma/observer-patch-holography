"""One nonconstant mode at observer 0, with explicit finite messages."""

from collections import deque
import hashlib
import numpy as np

from . import conditioning, memory


def _tree(log):
    parent = [-1] * len(log["faces"])
    depth = [0] * len(parent)
    parent[0] = 0
    order = [0]
    queue = deque([0])
    while queue:
        i = queue.popleft()
        for j in log["neighbors"][i]:
            if parent[j] < 0:
                parent[j] = i
                depth[j] = depth[i] + 1
                order.append(j)
                queue.append(j)
    if len(order) != len(parent):
        raise ValueError("incomplete contact tree")
    return parent, order, max(depth)


def _owners(log, edges):
    corners, sides = {}, {}
    for i, face in enumerate(log["faces"]):
        for j, a in enumerate(face):
            corners.setdefault(a, i)
            sides.setdefault(tuple(sorted((a, face[j - 1]))), i)
    return [corners[j] for j in range(len(corners))], [sides[tuple(e)] for e in edges]


def _send(local, parent, order, bits):
    values = local.copy()
    clipped = 0
    for i in reversed(order[1:]):
        packet = values[i]
        if bits:
            bound = 1 << (bits - 1)
            step = 32.0 / bound
            code = np.rint(packet / step)
            clipped += int(np.count_nonzero((code < -bound) | (code >= bound)))
            packet = np.clip(code, -bound, bound - 1) * step
        values[parent[i]] += packet
    return values[0], clipped


def _filter(triples, k, s, impulse, lag):
    """Generic single-mode Gaussian update on three scalar reports per round."""
    x = np.array([0.0, impulse])
    cov = np.eye(2) / 2
    J = np.array([[0.0, 1.0], [-1.0, 0.0]])
    for triple in triples:
        for j, y in enumerate(triple):
            f = 1.0 if j == 1 else 0.5
            a = np.array([0.0, 1.0]) if j == 1 else np.array([np.sqrt(k), 0.0])
            c, u = cov @ a, J @ a
            w = a @ c + 1 / (2 * f * s)
            x += c * ((y - a @ x) / w)
            cov += (f * s / 2) * np.outer(u, u) - np.outer(c, c) / w
            shear = np.eye(2) + (f * memory.H) * np.outer(u, a)
            x, cov = shear @ x, shear @ cov @ shear.T
    return x, conditioning.release(*x, k, lag)


def audit(log, tape, basis):
    k, V, B = basis
    # Project corner 0 onto the entire first multiplet to avoid eigensolver choices.
    band = V[:, k < k[0] * (1 + 1e-7)]
    v = band @ band[0]
    v /= np.linalg.norm(v)
    value = float(k[0])
    weights = B @ v / np.sqrt(value)
    parent, order, depth = _tree(log)
    corners, sides = _owners(log, memory.chart(log)[0])
    strength, rounds = memory.settings(log["level"])
    local = np.zeros((len(order), rounds, 3))
    edge, rate = tape["edge"], tape["rate"]
    for j in range(2):
        np.add.at(local[:, :, 2 * j], sides, edge[:, j].T * weights[:, None])
    np.add.at(local[:, :, 1], corners, rate.T * v[:, None])
    lag = int(tape["lag"])
    impulse = memory.impulse(log) @ v
    direct = conditioning.condition(log, tape, (k[:1], v[:, None], B))[0]
    reference = np.asarray(direct).ravel()
    prediction = float(conditioning.release(*reference, value, lag))
    result = {}
    for bits in (None, 12, 4):
        reports, clipped = _send(local, parent, order, bits)
        means, late = _filter(reports, value, strength, impulse, lag)
        result[str(bits) if bits else "unrounded"] = {
            "clipped": clipped,
            "mean_x_p": means.tolist(),
            "max_mean_error": float(np.max(np.abs(means - reference))),
            "late_mean": float(late),
            "late_mean_error": float(late - prediction),
        }
    if result["unrounded"]["max_mean_error"] > 1e-7:
        raise ArithmeticError("tree and direct projection disagree")
    return dict(
        receiver=0,
        level=log["level"],
        anchor_corner=0,
        lowest_multiplicity=band.shape[1],
        eigenvalue=value,
        raw_preparation_readings=edge.size + rate.size,
        reduced_readings=3 * rounds,
        depth=depth,
        links=len(order) - 1,
        scalars_sent=3 * rounds * (len(order) - 1),
        direct_mean_x_p=reference.tolist(),
        direct_late_mean=prediction,
        lag=lag,
        report_sha256=hashlib.sha256(edge.tobytes() + rate.tobytes()).hexdigest(),
        tree=result,
    )


if __name__ == "__main__":
    from pathlib import Path
    import json

    for level in range(4):
        folder = Path(__file__).parent / "records" / str(level)
        home = json.loads((folder / "home.json").read_text())
        with np.load(folder / "monitor.npz") as stored:
            print(
                json.dumps(
                    audit(home, stored, conditioning.modes(home)), allow_nan=False
                )
            )
