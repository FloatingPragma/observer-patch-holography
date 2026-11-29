"""Native cross-polarization/relay instruments, complete source and observer counts."""

import math

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.executable_model import cell

from ..row_02.acquisition import histogram, projector

SHOTS = 2**26
LOG = math.log(2 * 8192 / 0.01)
BASIS = np.eye(3)
SIGNS = ("positive", "negative")


def bounds(count, total):
    """Conditional on actual enrollments; all refusals remain in the raw table."""
    if not total:
        raise ValueError("empty admitted sample")
    p = count / total
    e = math.sqrt(LOG / (2 * total))
    return [max(0, p - e), min(1, p + e)]


def counts(rng, keep, accepted):
    return histogram(rng, [*(keep * np.array(accepted)), 1 - keep], SHOTS)["draws"]


def active_probability(left, right):
    """Three independent one-shot SWAP pairs, clipped to the registered range."""
    p_minus = [
        (1 - np.trace(a @ b).real) / 2
        for a, b in ((left, left), (right, right), (left, right))
    ]
    p = 0.0
    for aa in (0, 1):
        for bb in (0, 1):
            for ab in (0, 1):
                # Signs are 1 - 2 * indicator_minus. A positive booking clips to 2.
                if 4 * ab - 2 * aa - 2 * bb > 0:
                    p += np.prod(
                        [
                            m if minus else (1 - m)
                            for minus, m in zip((aa, bb, ab), p_minus, strict=True)
                        ]
                    )
    return float(p)


def turn(edge):
    return law.seam_kraus(edge, math.sqrt(2))[1][3:, 3:]


def near(rng, u, emitter, probe, keep):
    active = active_probability(projector(emitter), projector(probe))
    moved = 1 - abs(np.vdot(probe, u @ probe)) ** 2
    return counts(rng, keep, [1 - active, active * (1 - moved), active * moved])


def remote(rng, path, emitter, sign, keep):
    """Read Y of a real receiver referred to its publicly booked local turn."""
    _, middle, far = path
    mix = np.eye(3) / 3
    probe = (BASIS[0] + BASIS[1]) / math.sqrt(2)
    first_active = active_probability(projector(emitter), mix)
    second_active = active_probability(mix, projector(probe))
    last = turn((middle, far))
    first = turn(tuple(path[:2]))
    if not np.allclose(first @ mix @ first.conj().T, mix, atol=1e-13):
        raise ValueError("relay failed its tracial repeat read")
    out = {}
    for name, phase in (("native", 0.0), ("driven", sign * math.pi / 12)):
        distribution = []
        for fired1, p1 in enumerate((1 - first_active, first_active)):
            for fired2, p2 in enumerate((1 - second_active, second_active)):
                frame = last if fired2 else np.eye(3)
                delivered = frame @ probe
                # In switched arm the external driver has received the source sign.
                driven = frame @ np.diag([1, np.exp(1j * phase), 1]) @ frame.conj().T
                y_plus = frame @ ((BASIS[0] + 1j * BASIS[1]) / math.sqrt(2))
                top = abs(np.vdot(y_plus, driven @ delivered)) ** 2
                distribution.extend((p1 * p2 * top, p1 * p2 * (1 - top)))
        out[name] = counts(rng, keep, distribution)
    return out


def local_spin(rng, v, keep):
    out = []
    for axis in BASIS:
        spin = 1j * law.hat(axis)
        square = spin @ spin
        effects = ((square + spin) / 2, np.eye(3) - square, (square - spin) / 2)
        prob = [np.vdot(v, effect @ v).real for effect in effects]
        out.append(counts(rng, keep, prob))
    return out


def spinor_standard(rng):
    """A prepared +z half-spin standard and calibrated x, y, z analyzers."""
    return [counts(rng, 1.0, [p, 1 - p]) for p in (0.5, 0.5, 1.0)]


def source_measurements(rng, port, raw, modes):
    graph = cell().neighbours
    neighbours = sorted(graph[port])
    middle = neighbours[0]
    far = min(set(graph[middle]) - set(neighbours) - {port})
    path = [port, middle, far]
    probes = {"real": BASIS[0], "positive": modes[:, 1], "negative": modes[:, 2]}
    near_rows = []
    remote_rows = {}
    spins = {
        "raw": local_spin(rng, raw, 1),
        "axial": local_spin(rng, modes[:, 0], abs(np.vdot(modes[:, 0], raw)) ** 2),
    }
    for name, sign, emitter in zip(SIGNS, (1, -1), modes[:, 1:].T, strict=True):
        keep = abs(np.vdot(emitter, raw)) ** 2
        spins[name] = local_spin(rng, emitter, keep)
        remote_rows[name] = remote(rng, path, emitter, sign, keep)
        for q in neighbours:
            u = turn((port, q))
            for label, probe in probes.items():
                near_rows.append(
                    {
                        "target": q,
                        "source": name,
                        "probe": label,
                        "idle_activehit_activemiss_refused": near(
                            rng, u, emitter, probe, keep
                        ),
                    }
                )
    return {
        "port": port,
        "path": path,
        "near": near_rows,
        "remote": remote_rows,
        "spin": spins,
    }


def spin_summary(banks):
    by_axis = [bounds(a + c, a + b + c) for a, b, c, refused in banks]
    return np.sum(by_axis, axis=0).tolist()


def remote_y(bank):
    positive = sum(bank[0:-1:2])
    total = sum(bank[:-1])
    return [2 * p - 1 for p in bounds(positive, total)]


def diff(a, b):
    return [a[0] - b[1], a[1] - b[0]]


def summarize_raw(rows):
    records = {
        k: []
        for k in (
            "real",
            "matched",
            "opposite",
            "remote_native",
            "remote_driven",
            "casimir",
        )
    }
    for row in rows:
        near_rows = row["near"]
        for q in sorted({r["target"] for r in near_rows}):
            rates = {}
            for r in (r for r in near_rows if r["target"] == q):
                idle, hit, miss, refused = r["idle_activehit_activemiss_refused"]
                rates[r["source"], r["probe"]] = bounds(miss, hit + miss + idle)
            records["real"].append(
                diff(rates["positive", "real"], rates["negative", "real"])
            )
            for source, opposite in zip(SIGNS, reversed(SIGNS), strict=True):
                records["matched"].append(rates[source, source])
                records["opposite"].append(rates[source, opposite])
        for key in ("native", "driven"):
            arms = [remote_y(row["remote"][s][key]) for s in SIGNS]
            records["remote_" + key].append(diff(*arms))
        records["casimir"].extend(spin_summary(b) for b in row["spin"].values())
    return {
        key: {
            "count": len(intervals),
            "lowest_lower": min(lo for lo, hi in intervals),
            "highest_upper": max(hi for lo, hi in intervals),
            "lowest_upper": min(hi for lo, hi in intervals),
            "highest_lower": max(lo for lo, hi in intervals),
        }
        for key, intervals in records.items()
    }
