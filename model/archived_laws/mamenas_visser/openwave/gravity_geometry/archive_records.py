"""Joint polarization outcomes in the archived universe. No per-port IID assumption."""

import math
import numpy as np
from common import RER, USB, archive_json, digest, result

POPCOUNT = np.array([i.bit_count() for i in range(4096)], dtype=np.int64)
ALPHA = 0.01
CELLS_PER_FACE = 256


def table(data, total):
    a, b, both = map(int, data)
    return np.array(
        [[total - a - b + both, b - both], [a - both, both]], dtype=np.int64
    )


def count_at(level, sweep):
    size, offset, suffix = (9, 6, "internal") if sweep == 1 else (7, 4, "internal2")
    n = 20 * 4**level
    path = USB / f"L{level}.{suffix}"
    if path.stat().st_size != n * size:
        raise ValueError(path)
    data = np.memmap(path, mode="r", dtype=np.uint8, shape=(n, size))
    if level <= 6:
        rows = data
    else:
        # One predetermined block centered inside each original face.
        per_face = n // 20
        rows = np.concatenate(
            [
                data[
                    f * per_face + (per_face - CELLS_PER_FACE) // 2 : f * per_face
                    + (per_face - CELLS_PER_FACE) // 2
                    + CELLS_PER_FACE
                ]
                for f in range(20)
            ]
        )
    words = rows[:, offset:].astype(np.uint32) @ np.array(
        [1, 256, 65536], dtype=np.uint32
    )
    a, b = words & 4095, words >> 12
    totals = [int(POPCOUNT[x].sum()) for x in (a, b, a & b)]
    return len(rows), table(totals, 12 * len(rows))


def product(p):
    return np.outer(p.sum(axis=1), p.sum(axis=0))


def information(p):
    return float(np.sum(p * np.log(p / product(p))))


def scores(p, eps):
    pa, pb = p.sum(axis=1)[:, None], p.sum(axis=0)[None, :]
    assert np.min(p) > eps and min(pa.min(), pb.min()) > 2 * eps
    return (
        np.log((pa - 2 * eps) * (pb - 2 * eps) / (p + eps)),
        np.log((pa + 2 * eps) * (pb + 2 * eps) / (p - eps)),
    )


def contrast(delta_lo, delta_hi, score_bounds):
    lo, hi = score_bounds
    extremes = np.stack([d * s for d in (delta_lo, delta_hi) for s in (lo, hi)])
    return [float(extremes.min(axis=0).sum()), float(extremes.max(axis=0).sum())]


def error(level, cut):
    # Changing one cell's private random tape affects <=1 or <=4 cell histograms.
    # McDiarmid on ideal independent cell tapes and a union bound on 16 entries.
    n = 20 * 4**level
    affected = 1 if cut == 1 else 4
    return affected * math.sqrt(math.log(2 * 16 / ALPHA) / (2 * n))


def run():
    cfg = archive_json("protocol.json")
    assert cfg["candidate_sha256"] == digest(
        RER / "model/candidate_laws/mamenas_visser/candidate.py"
    )
    observations, frequencies = [], {}
    for level in (0, 1, 2, 6, 12, 13):
        for cut in (1, 2):
            name = f"L{level}.audit{'' if cut == 1 else '2'}.json"
            audit = archive_json(name)
            n = 20 * 4**level
            assert n == audit["cells"] and audit["ports"] == 12 * n
            complete = table(audit["internal_meters"], 12 * n)
            read_cells, recounted = count_at(level, cut)
            if read_cells == n:
                np.testing.assert_array_equal(recounted, complete)
            p = complete / (12 * n)
            frequencies[level, cut] = p
            entry = dict(
                level=level,
                cut=cut,
                cells=n,
                counts=complete.tolist(),
                raw_cells_read=read_cells,
                raw_counts=recounted.tolist(),
                covariance=float(p[1, 1] - product(p)[1, 1]),
                mutual_information_nats=information(p),
                inconsistent_gateway_bookings=audit["inconsistent_peer_records"],
            )
            observations.append(entry)
    ref = frequencies[12, 1]
    s = np.log(product(ref) / ref)
    sb = scores(ref, error(12, 1))
    first, last = frequencies[13, 1], frequencies[13, 2]
    delta = last - first
    err = error(13, 1) + error(13, 2)
    # Independent pairing preserves both empirical marginals. Bound them directly.
    pa, pb = first.sum(axis=1)[:, None], first.sum(axis=0)[None, :]
    e = error(13, 1)
    lo = (pa - 2 * e) * (pb - 2 * e) - (first + e)
    hi = (pa + 2 * e) * (pb + 2 * e) - (first - e)
    re_pair = product(first) - first
    return dict(
        source_law_sha256=cfg["candidate_sha256"],
        archive_manifest_sha256=digest(USB / "manifest.json"),
        full_population_joint_layout="Rows A=0,1; columns B=0,1; both are endpoint-copy readers.",
        screens=observations,
        reference="Level 12 first internal cut",
        held_level=13,
        computed_modular_score=s.tolist(),
        first_to_second_nats=float((delta * s).sum()),
        first_to_second_99=contrast(delta - err, delta + err, sb),
        independent_minus_common_nats=float((re_pair * s).sum()),
        independent_minus_common_99=contrast(lo, hi, sb),
        product_reference_nats=0,
        error_scope="Intervals assume independent ideal per-cell random tapes. The archived seeded finite-population counts are exact. A second-cut cell depends on itself and its three neighbors.",
    )


if __name__ == "__main__":
    result("archive-records", run())
