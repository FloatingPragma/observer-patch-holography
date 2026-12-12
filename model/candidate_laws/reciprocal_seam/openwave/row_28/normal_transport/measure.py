"""Recover the signed comparison and test a common tangent plane on the Level 202 cut."""

import argparse
import gzip
from hashlib import sha256
import json
from math import sqrt

import numpy as np
import sympy as sp

from model.experiments.joined_seam.current_epoch import oriented_cell_frames
from .stations import CUT, HERE, HOME, MANIFEST, RS, SURVEY, check, digest

TABLE = "7537d4f64fd7e4e39cc2ed1dc9587b0639efaa67f6c8f4ee206e61fcf82be13a"
SUMMARY = "ade21816781305d10a43fb2dd8923f74f88b32b55ff60aedea5e41bfb796bf6e"
D = 100000
TRIPLES = ((0, 2, 8), (1, 3, 10))


def panels():
    summary = CUT / "signed-detector-summary.json"
    assert digest(summary) == SUMMARY
    meta = json.loads(summary.read_bytes())
    raw = CUT / "signed-detector-counts.npz"
    assert digest(raw) == meta["bin_sha256"]
    run = json.loads((CUT / "manifest.json").read_bytes())
    assert run["files"][f"{CUT.name}/material/rows.u8"]["sha256"] == meta["rows_sha256"]
    held = np.load(raw, allow_pickle=False)["held"]
    assert held.shape == (120, 24, 24, 3)
    assert held[..., 0].sum() == meta["held_signed_trials"]
    assert np.all(held >= 0) and np.all(held[..., 1:] <= held[..., :1])
    assert np.flatnonzero(held[..., 0].sum(axis=(1, 2))).tolist() == [30, 31]
    tab = gzip.decompress((RS / "coupled/tables.bin.gz").read_bytes())
    assert sha256(tab).hexdigest() == TABLE and tab[:8] == b"RSCPv2\0\0"
    offset = 8 + 20736 + 3600 + 60 + 120
    perm = np.frombuffer(tab, "u1", 1440, offset).reshape(120, 12)
    p = (
        np.frombuffer(tab, "<f8", 120 * 157 * 24 * 2, offset + 1440)
        .reshape(120, 157, 24, 2)[:, 1:25]
        .copy()
    )
    p[:, :, 22:] = 0.5
    assert np.max(abs(p.clip(0, 1) - p)) < 1e-10
    return held, perm, p.clip(0, 1)


def decode(panel, probs, arm):
    n, k = panel[..., 0], panel[..., arm]
    assert n.min() > 0 and n.sum() < 2000000
    p = np.rint(D * probs).astype(np.int64)
    assert p.min() >= 0 and p.max() <= D and abs(p - D * probs).max() < 1
    # All products summed in int64 are bounded by 3 * D^2 * sum(n).
    scores = (n * p**2 - 2 * k * D * p).sum(axis=(1, 2))
    best = int(np.argmin(scores))
    feas = []
    exponents = []
    for i, h in enumerate(p):
        contrast = p[best] - h
        resid = k * D - n * h
        scale = int((n * contrast**2).sum())
        t = int((contrast * resid - n * abs(contrast)).sum())
        exponent = (2 * max(t, 0) ** 2) // (D**2 * scale) if scale else 0
        if exponent < 13:
            feas.append(i)
        else:
            exponents.append(exponent)
    assert np.all((abs(D * k - n * p[best]) + n) ** 2 < 9 * D**2 * n)
    return dict(
        selected=best,
        retained=feas,
        minimum_excluded_exponent=min(exponents, default=None),
    )


def signed(panel, ports):
    """Three independent colour-blade contrasts from the corrected plus counts."""
    matrix = []
    nmin = 10**9
    for j in ports:
        row = []
        for blade, sgn in [(13, 1), (7, -1), (5, 1)]:
            (a, _, x), (b, _, y) = panel[2 * j : 2 * j + 2, blade].tolist()
            nmin = min(nmin, 4 * a * b // (a + b))
            row.append(sgn * (sp.Rational(x, a) - sp.Rational(y, b)))
        matrix.append(row)
    return sp.Matrix(matrix), nmin


def score(panel, ports):
    m, n = signed(panel, ports)
    gram = m.T * m

    # Exact Sylvester test at the two sides of a 10^-6 singular value bin.
    def above(k):
        a = gram - sp.eye(3) * sp.Rational(k * k, 10**12)
        return all(a[:j, :j].det() > 0 for j in (1, 2, 3))

    lo, hi = 0, 4000000
    while hi - lo > 1:
        mid = (hi + lo) // 2
        if above(mid):
            lo = mid
        else:
            hi = mid
    assert above(lo) and not above(hi)
    return dict(
        ports=list(ports),
        minimum_effective_copies=n,
        sigma_min_bin=[lo / 1e6, hi / 1e6],
        lower_n_sigma_squared=n * lo**2 // 10**12,
    )


def geometry(station, permutation, probs):
    u = oriented_cell_frames()[0]
    scale = sp.expand(u[:, 0].dot(u[:, 0]))
    gram = (u.T * u / scale).applyfunc(sp.simplify)
    c = 1 / sp.sqrt(5)
    assert len({tuple(sorted(r["ports"])) for r in station.values()}) == 2
    for data in station.values():
        a = data["ports"]
        assert tuple(sorted(a)) in TRIPLES
        block = gram.extract(a, a)
        assert block == (1 + c) * sp.eye(3) - c * sp.ones(3)
        assert sp.simplify(block.det() - (1 + c) ** 2 * (1 - 2 * c)) == 0
        proj = sp.eye(3) - sp.ones(3) / 3
        assert (proj * block * proj / (1 + c)).applyfunc(sp.simplify) == proj
    assert gram.extract(permutation, permutation) == gram
    # The terminal contrast formula holds on every port in the registered maps.
    coords = np.asarray(u, dtype=float) / sqrt(float(scale))
    forecast = coords[:, permutation].T * (3 + sqrt(3)) / 25
    for j in [30, 31]:
        p = probs[j, :, :, 1]
        observed = (p[::2] - p[1::2])[:, [13, 7, 5]] * [1, -1, 1]
        assert np.max(abs(observed - forecast)) < 1e-11
    source = station[HOME]["neighbors"][0]
    pair = station[source]
    row = bytes.fromhex(pair["row"])
    peer = pair["neighbors"][row[23]]
    other = station[peer]
    assert row[2] == 1 and row[22] == 1 and row[24] == 30
    assert row[25] == pair["ports"][row[23]]
    assert row[26] == other["ports"][other["neighbors"].index(source)]
    assert permutation[row[25]] == row[26]
    assert sorted(permutation[i] for i in pair["ports"]) == sorted(other["ports"])
    return dict(
        source=source,
        peer=peer,
        mouths=list(row[25:27]),
        trial_blade_raw_corrected=list(row[29:33]),
        port_map=permutation,
    )


def run():
    station, faces = check()
    held, perm, p = panels()
    groups = []
    for c in [30, 31]:
        raw, corrected = [decode(held[c], p[..., j - 1], j) for j in (1, 2)]
        assert raw["retained"] == [c] and corrected["retained"] == [30, 31]
        # The two erased blades speak no preference between chart words.
        blank = decode(held[c, :, 22:], p[:, :, 22:, 1], 2)
        assert len(blank["retained"]) == 120
        groups.append(
            dict(
                panel=c,
                counts=int(held[c, :, :, 0].sum()),
                raw=raw,
                corrected=corrected,
                erased_retained=len(blank["retained"]),
                separate=[score(held[c], g) for g in TRIPLES],
            )
        )
    assert np.array_equal(perm[30], perm[31])
    combined = held.sum(axis=0)
    records = [score(combined, g) for g in TRIPLES]
    assert min(r["lower_n_sigma_squared"] for r in records) >= 27
    control = score(combined, [0, 3, 4])
    assert control["lower_n_sigma_squared"] < 1
    # Change to the identity chart on the same setting census.
    identity = next(i for i, pi in enumerate(perm) if pi.tolist() == list(range(12)))
    # Use the larger single panel to keep all integer bounds unchanged.
    planted = held[30].copy()
    planted[..., 2] = np.rint(planted[..., 0] * p[identity, :, :, 1])
    changed = decode(planted, p[..., 1], 2)
    assert all(perm[j].tolist() == list(range(12)) for j in changed["retained"])
    return dict(
        release="20261203-electric-seams-v1",
        manifest_sha256=MANIFEST,
        table_sha256=TABLE,
        signed_receipt_sha256=SUMMARY,
        station_sha256=digest(HERE / "stations.json"),
        survey_sha256=digest(SURVEY),
        faces=faces,
        booking=geometry(station, perm[30].tolist(), p),
        chart_check=groups,
        planted_identity=changed,
        pooled_contrasts=records,
        antipodal_control=control,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Enable assertions")
    text = json.dumps(run(), indent=1) + "\n"
    if args.verify:
        assert text == (HERE / "readings.json").read_text()
        print("Verified chart contrasts, coplanarity controls and station records.")
    else:
        print(text, end="")
