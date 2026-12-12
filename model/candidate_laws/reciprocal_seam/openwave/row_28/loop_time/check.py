"""Exact tests of whole loop areas and rational elapsed-time ratios."""

from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations
import json
from math import gcd, isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
M = 60 * 4**202  # 3 corners per owner
MANIFEST = "4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47"


def mult(s, n):
    """tanh(n x)^2 from s = tanh(x)^2, using the addition law."""
    v = F(0)
    for _ in range(n):
        v = (1 + v) / (1 + s * v)
    return s * v**2


def possible_pairs():
    # The odd multiplier argument in README reduces a rational base
    # to m,d both odd, 0 < m < d, d dividing 15. Check the remaining cases.
    for d in (3, 5, 15):
        for m in range(1, d, 2):
            if gcd(m, d) != 1:
                continue
            first = F(m, d)
            for n in (2, 3):
                second = mult(first, n)
                if M % second.denominator == 0:
                    assert M % d == 0
                    yield first, n, second


def deficit(n):
    """Missing corners at twice the duration relative to four times n."""
    return F(4 * n * n * (2 * M + n), (M + n) ** 2)


def threshold():
    # Test both neighbours of the first crossing, using monotonicity.
    n = isqrt(M // 8)
    while deficit(n) < 1:
        n += 1
    assert deficit(n - 1) < 1 <= deficit(n)
    return n


def record():
    files = [
        "operational_endpoint/record.json",
        "waist_test/results.json",
        "clocked-waist-ambiguity.json",
    ]
    raw = [(HERE.parent / name).read_bytes() for name in files]
    loop, tests, replay = map(json.loads, raw)
    assert loop["level202"]["manifests"]["level202-r3000"] == MANIFEST
    assert 1597151118 in loop["level202"]["owners"][1]
    window = tests["level202_certified_window"]
    assert window["center"] == replay["receiver_native_address"]
    assert window["input_digest"] == replay["input_journal_sha256"]
    assert window["reply_duration_histogram"] == replay["direct_returns"]
    durations = sorted(map(int, replay["direct_returns"]))
    pairs = sorted(possible_pairs())
    allowed = {F(n) for _, n, _ in pairs}
    ratios = [F(b, a) for a, b in combinations(durations, 2)]
    return dict(
        release=loop["release"],
        manifest_sha256=MANIFEST,
        inputs={
            name: sha256(data).hexdigest()
            for name, data in zip(files, raw, strict=True)
        },
        observer=window["center"],
        commissioned_replies=window["reply_duration_histogram"],
        total_corners=M,
        allowed_pairs=[dict(ratio=n, first=str(a), second=str(b)) for a, n, b in pairs],
        duration_pairs=len(ratios),
        pairs_admitting_some_exact_shares=sum(r in allowed for r in ratios),
        first_one_corner_deficit=threshold(),
        unit_loop_deficit=str(deficit(6)),
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    print(json.dumps(record(), indent=2))
