"""Independent material connectivity and detection checks from primary per-history bytes."""

from collections import Counter
from hashlib import sha256
import json
from zipfile import ZipFile

import numpy as np
from scipy.stats import beta
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components


def degree_census(room, archive=None):
    raw = json.loads((room / "refinement-counts.json").read_bytes())
    anti = np.array([3, 2, 1, 0, 7, 6, 5, 4, 11, 10, 9, 8])
    lookup = np.zeros(256, np.uint8)
    for i in range(12):
        for j in range(12):
            lookup[(j << 4) | i] = int(anti[i] != j)
    deg = {}
    for fn, entry in raw["files"].items():
        pairs = np.array(entry["triples"], np.int64)
        b = (pairs[:, 0, None] >> np.array([0, 8, 16])) & 255
        native = lookup[b].sum(1).astype(int)
        count = np.bincount(native, weights=pairs[:, 1], minlength=4).astype(np.int64)
        assert sum(count) == 20 * 4 ** entry["level"]
        if archive:
            h = sha256()
            counted = np.zeros(4, np.int64)
            pos = 0
            exc = []
            with (archive / fn).open("rb") as handle:
                while chunk := handle.read(3 * 2**20):
                    h.update(chunk)
                    a = np.frombuffer(chunk, np.uint8).reshape(-1, 3)
                    z = lookup[a[:, 0]] + lookup[a[:, 1]] + lookup[a[:, 2]]
                    counted += np.bincount(z, minlength=4)
                    if entry["level"] == 12:
                        exc.extend((np.flatnonzero(z == 3) + pos).tolist())
                    pos += len(z)
            assert h.hexdigest() == entry["archive_sha256"] and np.array_equal(
                count, counted
            )
            if entry["level"] == 12:
                with ZipFile(room / "junctions.zip") as z:
                    assert (
                        exc
                        == json.loads(z.read("survey.json"))["exceptional_addresses"]
                    )
        deg[str(entry["level"])] = count.tolist()
    return deg


def independent_split(z, pulse, loc):
    # Exact binomial inversion for each stratum. Nonlinear determinant
    # cancels the within-stratum product before intervals are propagated.
    arms = []
    for pair in range(4):
        raw = []
        for send in (0, 1):
            data = np.frombuffer(z.read(f"{pulse}-{pair}-{send}"), np.uint8).reshape(
                -1, 7
            )
            k = (data[:, 1 + 2 * loc : 3 + 2 * loc] <= 8).sum(axis=0)
            n = len(data)
            eps = 0.01 / (2 * 2000)
            raw.append(
                np.array(
                    [
                        [
                            0 if t == 0 else beta.ppf(eps, t, n - t + 1),
                            1 if t == n else beta.ppf(1 - eps, t + 1, n - t),
                        ]
                        for t in k
                    ]
                )
            )
        arms.append(raw[1] - raw[0][:, ::-1])
    w = np.array([[35, 13, 13, 11], [29, 19, 19, 5]]) / 72
    den = [(u @ np.array(arms).sum(axis=1)) for u in w]
    assert min(den[0]) > 0 and min(den[1]) > 0

    def prod(a, b):
        x = np.outer(a, b)
        return np.array([x.min(), x.max()])

    det = np.zeros(2)
    for i in range(4):
        for j in range(i + 1, 4):
            numerator = (
                prod(arms[i][0], arms[j][1]) - prod(arms[i][1], arms[j][0])[::-1]
            )
            factor = np.linalg.det(w[:, [i, j]])
            det += np.sort(factor * numerator)
    ratio = np.outer(det, 1 / prod(*den))
    return [float(ratio.min()), float(ratio.max())]


def all_data(room, archive=None):
    deg = degree_census(room, archive)
    with ZipFile(room / "geometry.zip") as z:
        g = json.loads(z.read("geometry.json"))
        e = np.frombuffer(z.read("gateway_ports.bin"), dtype="<u4").reshape(-1, 2)
        a, b = e.T
        keep = np.array(g["antipode"])[a % 12] != (b % 12)
        a, b = e[keep].T // 12
        graph = coo_matrix(
            (np.ones(len(a), np.int8), (a, b)), shape=(g["cells"], g["cells"])
        )
        _, labels = connected_components(graph, directed=False)
        sizes = np.bincount(labels)
        assert max(sizes) == 19 and len(a) == len(labels) - len(sizes)
    angles = np.array([i["angle"] for i in g["reference_gaps"]])
    with ZipFile(room / "records.zip") as z:
        shared = native = cross_only = native_n = opened_n = opened_hit = 0
        for f in z.namelist():
            if f.endswith("json"):
                continue
            chamber, mod, side, src, rel = map(int, f.split("-"))
            v = np.frombuffer(z.read(f), dtype=np.uint8).reshape(-1, 17)
            if mod in (0, 2):
                native_n += len(v)
                native += int(np.sum((v[:, 5] <= 32) | (v[:, 10] <= 32)))
                # Native transverse receiver registered itself before any boundary comparison.
                shared += int(np.sum(v[:, 11] <= 32))
                cross_only += int(
                    np.sum((v[:, 11] <= 32) & (v[:, 5] == 33) & (v[:, 10] == 33))
                )
            else:
                opened_n += len(v)
                opened_hit += int(np.sum((v[:, 5] <= 32) | (v[:, 10] <= 32)))
    assert native == 0 and shared > 0 and cross_only == shared and opened_hit > 0
    with ZipFile(room / "confirmation.zip") as z:
        worst = 0
        total_n = 0
        estimates = {}
        for pulse in (0, 1):
            for loc in (0, 1):
                private = []
                histories = []
                for src in (4, 5):
                    both = []
                    for rel in (0, 1):
                        key = f"{pulse}-{src}-{rel}"
                        v = np.frombuffer(z.read(key), np.uint8).reshape(-1, 7)
                        if loc == 0:
                            total_n += len(v)
                        hit = (v[:, 1 + 2 * loc : 3 + 2 * loc] <= 8).astype(np.int8)
                        both.append(hit)
                        for st in (0, 1):
                            stop = np.minimum(v[:, 1 + st], 8)
                            bit = v[:, 5 + st]
                            for i in range(4):
                                method = np.sin if i % 2 else np.cos
                                expect = np.mean(
                                    (1 + method(stop * angles[i // 2])) / 2
                                )
                                meas = np.mean((bit >> i) & 1)
                                worst = max(worst, abs(meas - expect))
                    h = both[1] - both[0]
                    histories.append(h)
                    private.append(h.mean(axis=0))
                lo, hi = private
                signed = (hi - lo) @ np.array([1.0, -1.0])
                ratio = hi[0] / sum(hi) - lo[0] / sum(lo)
                high, low = histories[1], histories[0]
                cross = high[:, 0] * low[:, 1] - low[:, 0] * high[:, 1]
                estimates[f"{pulse}/{loc}"] = dict(
                    low=lo.tolist(),
                    high=hi.tolist(),
                    signed=float(signed),
                    normalized=float(ratio),
                    quartet_cross=float(cross.mean()),
                    per_quartet_sd=float(cross.std()),
                    independently_bounded_fraction_difference=independent_split(
                        z, pulse, loc
                    ),
                )
    return dict(
        degrees=deg,
        component_size_histogram=dict(sorted(Counter(map(int, sizes)).items())),
        material_links=len(a),
        transverse=dict(
            native_histories=native_n,
            native_local=native,
            native_shared=shared,
            opened_histories=opened_n,
            opened_local=opened_hit,
        ),
        two_outlet_mixtures=estimates,
        worst_mixture_hand_frequency_error=worst,
    )
