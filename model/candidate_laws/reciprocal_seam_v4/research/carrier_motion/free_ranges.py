"""Compare two sets of blind terminal records. Which squared ranges can be shared?"""

import gzip
import hashlib
import json

import numpy as np

from . import aligned, depth, destinations, ends, side_signs, sign_release
from .registration import HERE, digest

INPUT = HERE / "free_ranges.json.gz"
PIN = "05baf22a3fece2cbf88cac95135ba5a0771d21b31e9c8ece28ca3da417e6fd9b"
REF = [846, 3545, 5139, 5145, 209]
# Inverse of the Gram of references relative to 846, multiplied by six.
DUAL = np.array([[16, -18, 2, 8], [-18, 24, -3, -12], [2, -3, 1, 1], [8, -12, 1, 8]])


def identify(sites, pilots, words, bank):
    a, b = sites
    data = side_signs.unpack(words, 1)[0]
    assert len(data) == len(a) + len(b)
    responses = data[: len(a), None] ^ data[None, len(a) :]
    hit, secret = side_signs.locate(responses, pilots, bank)
    i, j = divmod(hit, len(b))
    return [a[i], b[j]], secret


def restore():
    raw = gzip.decompress(INPUT.read_bytes())
    assert hashlib.sha256(raw).hexdigest() == PIN
    rec = json.loads(raw)
    answers = [
        [identify(rec["sites"], *report, k) for report in bank["reports"]]
        for k, bank in enumerate(rec["banks"])
    ]
    # Open the two check columns and transfer targets after decoding.
    assert rec["transfer_sha256"] == sign_release.PIN == digest(sign_release.FILE)
    moves = json.loads(sign_release.FILE.read_bytes())
    assert moves["manifest_sha256"] == rec["manifest_sha256"]
    actual = {ref: pair for ref, _, pair, _ in moves["trials"]}
    for answer, bank in zip(answers, rec["banks"], strict=True):
        results = {}
        for (sites, sign), (ref, true_sign) in zip(answer, bank["check"], strict=True):
            assert sign == true_sign
            results[ref] = sites
        assert results == actual and len(answer) == len(results) == 59
    return rec, actual


def square(links, table):
    x = table[links]
    assert np.isfinite(x).all()
    differences = x[:, None] - x[None, :]
    sq = (differences**2).sum(axis=-1).mean(axis=-1) / aligned.B**2
    other = ((x[:, None] - x[None, :, ::-1]) ** 2).sum(axis=-1).mean(axis=-1)
    assert (other > sq * aligned.B**2).all()
    return sq


def infer(reference_sq, other_to_ref):
    # All inputs in b². Each row contains five reference distances squared.
    # For a displacement v, twice its four scalar products with the frame.
    gram2 = reference_sq[:1, 1:] + reference_sq[1:, :1] - reference_sq[1:, 1:]
    assert np.array_equal(gram2 @ DUAL, 12 * np.eye(4, dtype=int))
    twice = other_to_ref[:, :1] + reference_sq[:1, 1:] - other_to_ref[:, 1:]
    gram24 = twice @ DUAL @ twice.T
    assert np.array_equal(gram24.diagonal(), 24 * other_to_ref[:, 0])
    diag = gram24.diagonal()
    return diag[:, None] + diag[None, :] - 2 * gram24


def run():
    raw, actual = restore()
    src, d = aligned.read()
    assert src["manifest_sha256"] == raw["manifest_sha256"]
    board = aligned.patch(d)
    names, p, t, h, _ = board
    keys = REF + sorted(set(actual).difference(REF))
    labels = [actual[r] for r in keys]
    ix = np.searchsorted(names, labels)
    assert np.array_equal(names[ix], labels) and (h[ix] == 1).all()
    a, b = ends.calibration()[:2]
    l = square(ix, destinations.chart(board, src["receiver_offset"], a, False))
    r = square(ix, destinations.chart(board, depth.SECOND, b, True))
    # Independent integer check in twice the mean and difference coordinates.
    (u, v), (y, z) = p[ix].astype(int).T, t[ix].astype(int).T
    coords = np.column_stack((u + v, y + z, z - y, u - v))
    delta = coords[:, None] - coords[None, :]
    four = delta**2 @ [3, 1, 1, 3]
    assert not np.any(four % 4)
    sq = four // 4
    error = max(float(abs(table - sq).max()) for table in [l, r])
    assert error < 1e-10
    assert len(np.unique(coords[:, :3], axis=0)) == len(keys)
    # Use one team's reference ranges only. Compare with the other team's
    # 1,431 held-out readings between non-reference placements.
    left = np.rint(l).astype(int)
    forecast = infer(left[:5, :5], left[5:, :5])
    assert np.array_equal(forecast, 24 * np.rint(r[5:, 5:]).astype(int))
    loss = 3 * delta[:, :, 3] ** 2
    signs, counts = np.unique(u - v, return_counts=True)
    assert signs.tolist() == [-1, 0, 1] and (u[:4] == v[:4]).all() and u[4] - v[4] == 1
    return {
        "manifest_sha256": src["manifest_sha256"],
        "unpacked_sha256": PIN,
        "sites": [len(x) for x in raw["sites"]],
        "per_team": len(keys),
        "reference_keys": REF,
        "squared_ranges": sq[:5, :5].tolist(),
        "reference_holders": labels[:5],
        "arm_offsets": {str(i): int(j) for i, j in zip(signs, counts, strict=True)},
        "lost_square_quarters": {
            str(q): int(np.triu(loss == q, 1).sum()) for q in (0, 3, 12)
        },
        "held_out": len(forecast) * (len(forecast) - 1) // 2,
        "max_square_error": error,
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
