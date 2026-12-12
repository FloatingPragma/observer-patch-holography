"""Can one ordinary launch and one radiation bit test every line?"""

from argparse import ArgumentParser
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

import numpy as np

from ....electric import CHARGE_THIRDS, repair_terms
from ...row_04.equal_visit import acquire
from ...row_04.quantum_flight.launch import Field
from ...row_13.field_tags import study as tags
from ..price_spectrum.coverage import rank_mod, PRIME

HERE = Path(__file__).parent
FILE = HERE / "result.json"
# The last opening is a bridge and serves as an exact negative control.
OPEN = [
    (9, 37),
    (32, 70),
    (18, 28),
    (76, 58),
    (75, 73),
    (55, 54),
    (60, 42),
    (38, 39),
    (17, 19),
]
SEEDS = [6, 11, 78, *tags.TIPS]
BANDS = [(0, 8), (8, 17), (17, 26)]
UNIT = 10**12
LEFT, RIGHT = np.triu_indices(8, 1)
WORDS = np.array(list(product([0, 1], repeat=8)))
SIGNS = 2 * WORDS - 1


def pp(v):
    return np.rint(np.asarray(v) * UNIT).astype(np.int64).tolist()


def source(t):
    doubles, holes = map(set, zip(*OPEN))
    assert len(doubles | holes) == 18
    spare = sorted(set(range(80)) - doubles - holes - set(SEEDS))
    tips = SEEDS + spare[:18]
    assert len(set(tips)) == 27
    stocks = np.full(80, 4)
    stocks[list(holes)] = 0
    stocks[list(doubles)] = 6
    stocks[tips] = 1
    active = {(a, b) for a, b in t.seams if {stocks[a], stocks[b]} == {0, 6}}
    assert active == {tuple(sorted(pair)) for pair in OPEN}
    terms = repair_terms(6, 0)
    assert all(4 * t.amplitude**2 == 1 for t in terms)
    assert sorted((t.collar[0], t.flux) for t in terms) == list(product([0, 1], [0, 3]))
    assert all(len(repair_terms(a, b)) == 1 for a, b in product(range(1, 6), repeat=2))
    q = np.array(CHARGE_THIRDS)[stocks]
    assert q.sum() == 0
    impulses = np.zeros((len(OPEN), len(t.seams)), dtype=np.int64)
    for row, (i, j) in zip(impulses, OPEN, strict=True):
        row[t.seams.index(tuple(sorted((i, j))))] = 1 if i < j else -1
    return q, impulses, tips


def rank(t, C, rows):
    # All arithmetic is exact modulo prime, including the chart areas.
    inv = np.array(
        [int(a.denominator) * pow(int(a.numerator), -1, PRIME) % PRIME for a in t.areas]
    )
    K = (C * inv) @ C.T % PRIME
    X = rows.copy()
    W = []
    for _ in range(26):
        X = X @ K % PRIME
        W.append((X @ rows.T)[LEFT, RIGHT] % PRIME)
    assert rank_mod(C) == rank_mod(W) == 26
    return rank_mod(W)


def rectangles(records):
    # Mixed second difference, averaged over the other six locations.
    return (SIGNS[:, LEFT] * SIGNS[:, RIGHT]).T @ records / 64


def run(mounted=False):
    t, c, A, D, _, archive = acquire.chart(1, mounted)
    C = c.toarray().astype(np.int64)
    D = D.toarray().astype(np.int64)
    f = Field(C, A, t.seams, 1)
    q, rows, tips = source(t)
    pins = {}
    for name, path in [
        ("tags", tags.HERE / "result.json"),
        ("active", HERE.parent / "dynamic_scale/result.json"),
    ]:
        raw = path.read_bytes()
        old = json.loads(raw)
        pins[name] = sha256(raw).hexdigest()
        assert old["archive_sha256"] == archive
        if name == "tags":
            assert old["services"] == [list(OPEN[1]), list(OPEN[-1])]
        else:
            assert old["cases"][0]["opening"] == list(OPEN[0])
    first = old["cases"][0]
    assert not (rows[-1] @ C).any()
    assert all((rows[:-1] @ C).any(axis=1))
    R = rank(t, C, rows)
    G = np.linalg.pinv(D @ D.T)
    e = q @ G @ D
    # Include all 512 transfer outcomes. Each has 512 private coin refinements.
    W = np.repeat(WORDS, 2, axis=0)
    W = np.column_stack([W, np.arange(512) % 2])
    E = e + 3 * W @ rows
    sums = E @ D.T
    assert np.max(abs(sums - np.rint(sums))) < 1e-12
    static = np.sum((sums @ G) * sums, axis=1) / 18
    total = np.sum(E * E, axis=1) / 18
    wave = W @ (3 * rows @ f.write.T)
    # After release there are no controls. Counts and work are unchanged.
    occupation = abs(wave * (f.phase**13)) ** 2
    assert np.max(abs(total - static - occupation @ (2 * f.nu))) < 1e-12
    g = 1 - 0.4 * f.k / (9 + f.k)
    changed = occupation * g

    def quiet(n):
        return np.exp(-n.sum(axis=1))

    data = np.column_stack(
        [
            static,
            total,
            quiet(occupation),
            *[quiet(occupation[:, i:j]) for i, j in BANDS],
            static + changed @ (2 * f.nu),
            quiet(changed),
        ]
    )
    shift = np.array([0.5, 0.5, 0, 0, 0, 0, 0.5, 0])
    assert np.max(abs(data[1::2] - data[::2] - shift)) < 1e-12
    assert abs(data[256, 2] - first["no_radiation"] / old["unit"]) < 1e-12
    raw = pp(data[::2])
    record = np.array(raw, dtype=float) / UNIT
    U = rows[:-1] @ (f.u / np.sqrt(f.k))
    for j in range(U.shape[1]):
        if U[np.argmax(abs(U[:, j])), j] < 0:
            U[:, j] *= -1
    M = -U[LEFT] * U[RIGHT]
    sv = np.linalg.svd(M, compute_uv=False)
    assert sv[-1] > 0.0057
    expected = rectangles(record[:, 0])
    assert np.max(abs(expected - M.sum(axis=1))) < 2e-12
    log = rectangles(np.log(record[:, 2:6]))
    assert np.max(abs(log[:, 0] - log[:, 1:].sum(axis=1))) < 1e-11
    # A switched dark count can leave ALL pair averages unchanged.
    parity = np.prod(SIGNS[:, :3], axis=1)

    def high(prob):
        coefficients = np.log(prob) @ ((-1.0) ** (WORDS @ WORDS.T)) / 256
        return float(max(abs(coefficients[WORDS.sum(axis=1) >= 3])))

    extra = np.array(pp(record[:, 2] * np.exp(-0.01 * (1 + parity))))
    parity_dark = extra / UNIT
    assert np.max(abs(rectangles(np.log(parity_dark)) - log[:, 0])) < 1e-11
    assert high(record[:, 2]) < 1e-12 and abs(high(parity_dark) - 0.01) < 1e-12
    recovered = {}
    for name, bill, dark in [("ordinary", 1, 2), ("changed", 6, 7), ("detector", 1, 7)]:
        gain = np.linalg.lstsq(M, rectangles(np.log(record[:, dark])), rcond=None)[
            0
        ] * (2 * f.nu)
        work = np.linalg.lstsq(M, expected - rectangles(record[:, bill]), rcond=None)[0]
        assert max(abs(gain - (1 if name == "ordinary" else g))) < 1e-9
        assert max(abs(work - (g if name == "changed" else 1))) < 1e-9
        recovered[name] = dict(silence=pp(gain), work=pp(work))
    inferred = np.array(recovered["ordinary"]["silence"]) / UNIT
    check = np.column_stack(
        [M[:, a:b] @ (inferred / (2 * f.nu))[a:b] for a, b in BANDS]
    )
    assert np.max(abs(check - log[:, 1:])) < 1e-10
    # Pair 0,1 seen without sorting the six other radiating openings.
    marginal = []
    for x, y in product([0, 1], repeat=2):
        marginal.append(quiet(occupation[(W[:, 0] == x) & (W[:, 1] == y)]).mean())
    odds = np.log(marginal) @ np.array([1, -1, -1, 1])
    return dict(
        release=acquire.native.RELEASE,
        manifest_sha256=acquire.PINS[0],
        archive_sha256=archive,
        seed=2026120113,
        source_sha256=pins,
        unit=UNIT,
        openings=[list(p) for p in OPEN],
        colours=tips,
        age=13,
        locations=len(W),
        bridge_shift=pp(shift),
        bands=[list(p) for p in BANDS],
        angles=pp(-np.angle(f.phase)),
        profiles=pp(U),
        rank=R,
        prime=PRIME,
        singular=pp(sv[[0, -1]]),
        records=raw,
        gains=recovered,
        bands_predicted=pp(check),
        marginal=pp(marginal),
        marginal_log=pp(odds),
        parity=extra.tolist(),
        higher=pp([high(record[:, 2]), high(parity_dark)]),
    )


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("--mounted", action="store_true")
    ap.add_argument("--write", action="store_true")
    args = ap.parse_args()
    output = run(args.mounted)
    if args.write:
        FILE.write_text(json.dumps(output, separators=(",", ":")) + "\n")
    assert json.loads(FILE.read_bytes()) == output
    print(
        output["rank"],
        output["singular"],
        output["marginal_log"],
        output["bands_predicted"][0],
    )
