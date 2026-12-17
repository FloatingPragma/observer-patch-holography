"""Read interior sign products using only the four side faces and grid adjacency."""

import gzip
import hashlib
import json
from collections import Counter

import numpy as np

from .registration import HERE

INPUT = HERE / "side_signs.json.gz"
PIN = "55b29d9acf7f6640a0ba0ba58cfd114270d5ec805ca54f15e8d1492720b9ce3a"
ALL = (1 << 64) - 1
PILOTS = (1 << 63) - 1


def read():
    raw = gzip.decompress(INPUT.read_bytes())
    assert hashlib.sha256(raw).hexdigest() == PIN
    return json.loads(raw)


def linear(rows, columns):
    """GF(2) row reduction. Bits past columns are a symbolic right hand side."""
    step = 0
    for i in range(columns):
        j = next((u for u in range(step, len(rows)) if (rows[u] >> i) & 1), None)
        if j is None:
            continue
        basis = rows[j]
        rows[step], rows[j] = basis, rows[step]
        for k in range(len(rows)):
            if k != step and (rows[k] >> i) & 1:
                rows[k] ^= basis
        step += 1
    return step


def inverse(height, width, extra=0):
    # Each unknown is one sign at a grid point, represented by its minus bit.
    cells = list(np.ndindex(height, width))
    border = [p for p in cells if p[0] in (0, height - 1) or p[1] in (0, width - 1)]
    data = border + [(1, j) for j in range(1, extra + 1)]
    assert len(set(data)) == len(data)
    n = len(cells)
    equations = [(1 << cells.index(c)) | (1 << (n + k)) for k, c in enumerate(data)]
    for i, j in cells:
        if (i, j) not in border:
            around = ((i - 1, j), (i + 1, j), (i, j - 1), (i, j + 1))
            equations.append(sum(1 << cells.index(p) for p in around))
    rank = linear(equations, n)
    if rank < n:
        return n - rank, None
    mask = (1 << n) - 1
    assert all((equations[k] & mask) == (1 << k) for k in range(n))
    terms = [
        [i for i in range(len(data)) if (row >> (n + i)) & 1] for row in equations[:n]
    ]
    return 0, terms


def unpack(blob, p):
    return np.frombuffer(bytes.fromhex(blob), dtype="<u8").reshape(p, -1)


def solve(faces, terms):
    # Planes are independent. Use precisely the same shot in every factor.
    return np.stack(
        [np.bitwise_xor.reduce(faces[:, ix], axis=1) for ix in terms], axis=1
    )


def locate(words, training, bank):
    calibrated = words ^ np.uint64(ALL if bank else 0)
    matches = np.flatnonzero((calibrated & np.uint64(PILOTS)) == training)
    if len(matches) != 1:
        return None
    k = int(matches[0])
    return k, int(calibrated.flat[k]) >> 63


def restore(training, sides, bank, terms):
    # No knowledge of holder names, programme index, deposited answers,
    # or the selected launch bit enters this calculation.
    raw = solve(unpack(sides, 7), terms)
    k, answer = locate(raw, training, bank)
    return k, answer, raw.reshape(7, 8, 7)


def check(bank, record, terms, square):
    cases = record["pilots_and_sides"]
    predictions = [restore(pilots, sides, bank, terms) for pilots, sides, _, _ in cases]
    hidden = 0
    flipped = 0
    mixed_failures = 0
    measurements = []
    for prediction, (_, _, crop, extra), truth in zip(
        predictions, cases, record["check_after_decoding"], strict=True
    ):
        k, answer, x = prediction
        assert k == truth[0] and answer == truth[1]
        assert hashlib.sha256(x.astype("<u8").tobytes()).hexdigest() == truth[2]
        plane, i, j = (int(t) for t in np.unravel_index(k, x.shape))
        if i not in (0, 7) and j not in (0, 6):
            hidden += 1
        # A blind spot on the 7 by 7 section. Five new products per
        # plane give every value back with the same local equation.
        data = np.hstack((unpack(crop, 7), unpack(extra, 7)))
        y = solve(data, square).reshape(7, 7, 7)
        assert np.array_equal(y, x[:, :7, :])
        if 0 < i < 6 and 0 < j < 6:
            flipped += 1
        measurements.append([plane, i, j, answer])
    # Preserve the full histogram of each bit over the 64 copies.
    # Shifting every other side column spoils the shared shot.
    for training, sides, _, _ in cases:
        mismatched = unpack(sides, 7).copy()
        panel = mismatched[:, 1::2]
        panel[:] = (panel << 1) | (panel >> 63)
        result = locate(solve(mismatched, terms), training, bank)
        if result is None:
            mixed_failures += 1
    assert sorted(k for k, _, _ in predictions) == list(range(392))
    return {
        "trials": len(cases),
        "off_sides": hidden,
        "square_interior": flipped,
        "private_minus": sum(a for _, a, _ in predictions),
        "full_signs_checked": len(cases) * 392 * 64,
        "failed_alignment_unresolved": mixed_failures,
        "first_five": measurements[:5],
    }


def run():
    raw = read()
    assert raw["shape"] == [7, 8, 7]
    deficit, terms = inverse(8, 7)
    miss, none = inverse(7, 7)
    repaired, square = inverse(7, 7, 5)
    assert deficit == repaired == 0 and none is None and miss == 5
    lengths = Counter(len(v) for v in terms)
    return {
        "manifest_sha256": raw["manifest_sha256"],
        "receipt_sha256": PIN,
        "per_section": {str(k): n for k, n in sorted(lengths.items())},
        "square_missing_per_section": miss,
        "banks": [
            check(i, record, terms, square) for i, record in enumerate(raw["banks"])
        ],
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
