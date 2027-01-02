"""A lower bound on integrated acceleration using three returns on 19's clock."""

from collections import Counter
from fractions import Fraction as Q
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PATHS = run_path(str(HERE / "corridor.py"))
BASE = PATHS["BASE"]
LEGS = PATHS["legs"]


def events(row):
    books = BASE["decode"](row)
    a, b = LEGS(books, 19, 8), LEGS(books, 8, 19)
    pair = PATHS["select"](a, b, LEGS(books, 8, 21), LEGS(books, 21, 8))
    if pair is None:
        return None
    k, m = pair
    n = len(b)
    assert 2 < k < 67 < n - 2 and n in (101, 102)
    # An issue at 8 after the outward payment, before receipt j+1 at 19.
    last = 0
    for j in (1, 67, n - 1):
        first = min(v for h, v in a if h == j)
        (sent,) = (v for v, h in b if h == j + 1)
        assert first <= sent and last < sent
        last = sent
    return k, n


def cost(k, n, z=Q(1, 500), j=67):
    # Scaled increments x U, x J. P=1, r=exp(x). Bound the log by
    # truncating log(1+z) at alternating orders.
    r = 1 + z
    low = z - z * z / 2 + z**3 / 3 - z**4 / 4
    high = low + z**5 / 5
    upper_num = (k - 1) * high + r ** (j + 1 - k) - 1
    upper_den = (k - 2) * low + 1 - r ** (k - j)
    lower_num = r ** (n - 1 - k) - r ** (j + 1 - k)
    lower_den = r ** (k - j) - r ** (k - n)
    assert min(lower_num, lower_den, upper_num, upper_den) > 0
    ratio = lower_num * upper_den / (lower_den * upper_num)
    assert ratio > 1
    return (ratio - 1) / (ratio + 1)


def changed():
    folder = HERE.parents[2] / "experiments/tidal_shape/registration/sky"
    grant = run_path(str(folder / "grant.py"))
    data = decompress((folder / "grant.jsonl.gz").read_bytes())
    assert sha256(data).hexdigest() == grant["DIGEST"]
    rows = [json.loads(line) for line in data.splitlines()]
    assert [tuple(row[:6]) for row in rows] == list(grant["cases"]())
    assert len(rows) == 12
    return Counter(events(row) for row in rows)


def check():
    t, c, u = [BASE[k] for k in "TCU"]
    counts = Counter()
    for factory in (
        t["records"],
        c["records"],
        lambda: u["records"](t),
        PATHS["MENU"]["PANEL"]["records"],
    ):
        counts.update(events(row) for row in factory())
    print("Selected pairs (central receipt, last receipt)", counts, flush=True)
    assert counts.pop(None) == 496
    assert counts == {
        (22, 102): 96,
        (36, 102): 96,
        (26, 102): 16,
        (40, 102): 16,
        (28, 102): 64,
        (44, 102): 64,
        (22, 101): 36,
        (30, 101): 36,
        (42, 101): 36,
        (56, 101): 36,
    }
    results = {pair: cost(*pair) for pair in counts}
    worst = min(results, key=results.get)
    assert worst == (56, 101)
    assert results[worst] > Q(846, 100000)
    print(
        "Lower bounds rounded down in units of 1/100000",
        {pair: int(100000 * c) for pair, c in sorted(results.items())},
    )
    length = Q(167, 500)
    endpoint = 2 * length - length**2
    assert endpoint == Q(139111, 250000) > 3 * length**2 / 2
    eta = (3 * length - 1) / endpoint
    assert eta == Q(500, 139111)
    strong = {pair: cost(*pair, z=eta) for pair in counts}
    assert min(strong, key=strong.get) == (56, 101)
    assert min(strong.values()) > Q(5131, 100000)
    assert strong[22, 102] > Q(12269, 100000)
    print(
        "Range lower bounds rounded down in units of 1/100000",
        {pair: int(100000 * c) for pair, c in sorted(strong.items())},
    )
    grants = changed()
    print("Grant controls", grants)
    assert grants == {None: 6, (22, 102): 3, (36, 102): 3}
    # For a flat profile the rate ratio is below one.
    for k, n in counts:
        j = 67
        assert Q(n - j - 2, n - j) * Q(j - 2, j) < 1
    # Collinear velocity change saturates the geometric factor.
    for f in (Q(1), Q(3, 2), Q(7)):
        gamma = (f + 1 / f) / 2
        speed = (f - 1 / f) / (f + 1 / f)
        assert gamma**2 * (1 - speed**2) == 1
        assert 1 / (gamma * (1 - speed)) ** 2 == f**2


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
