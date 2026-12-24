"""Read only the saved records, source geometry and certificate. No law imports."""

import ast
from collections import Counter
from decimal import Decimal, localcontext
from itertools import product
import json
from pathlib import Path
from random import Random

if not __debug__:
    raise RuntimeError("Assertions required")

HERE = Path(__file__).resolve().parent
raw = json.loads((HERE / "records/results.json").read_text())
chart = (HERE / "Certificate.lean").read_text()
near = ast.literal_eval(
    chart.split("def near : List (List Nat) :=")[1].split("def opp")[0].strip()
)
opp = ast.literal_eval(chart.split("def opp :=")[1].split("def sign")[0].strip())
source = (HERE.parents[1] / "executable_model/carrier.py").read_text()
edges = ast.literal_eval(source.split("CELL_SEAMS = ")[1].split("NAMES =")[0].strip())
ports = range(12)
for i in ports:
    assert set(near[i]) == {i} | {b for a, b in edges if a == i} | {
        a for a, b in edges if b == i
    }
    assert set(near[opp[i]]) == set(ports) - set(near[i])


def side(i, j):
    return 1 if j in near[i] else -1


def sample(q, h, k, seed):
    # Use high-precision decimal geometry, far from every boundary in these runs.
    t = Random(f"shared probe/{seed}/{h}/{k}").getrandbits(64)
    with localcontext() as ctx:
        ctx.prec = 80
        root = Decimal(5).sqrt()
        m = (10 + 2 * root) / (1 << 64)
        cut = Decimal(0)
        for j in ports:
            end = cut + (root if j in (q, opp[q]) else 1)
            if t * m < end:
                assert cut <= t * m and (t + 1) * m < end
                return j
            cut = end
    raise AssertionError


# Recover registered settings directly from the stream, in local slot order.
checks = 0
for run in raw["runs"]:
    contacts = {}
    for h, peer, x, q, y, w in run["pages"]:
        assert (h, peer) not in contacts and x * y == w
        contacts[h, peer] = (x, q, y, w)
    assert len(contacts) == run["homes"] * 3 and all(
        (j, i) in contacts for i, j in contacts
    )
    for h, peers in enumerate(run["addresses"]):
        rng = Random(f"two reports/{run['seed']}/{h}")
        p = rng.randrange(12)
        assert len(set(peers)) == 3
        for k, j in enumerate(peers):
            q = rng.randrange(12)
            rng.randrange(12)
            rng.randrange(12)
            u = sample(q, h, k, run["seed"])
            x, y = side(p, u), side(q, u)
            w = x * y
            assert contacts[h, j] == (x, q, y, w)
            p = q if w == 1 else opp[q]
            checks += 1
    assert run["disagreements"] == sum(w < 0 for x, q, y, w in contacts.values())
    assert run["sampling_blocks"] == {"1": run["exchanges"]}
assert checks == 600
print(
    "600 directed exchanges verified by address, slot, request and independent geometric cuts."
)

axes = [i for i in ports if i < opp[i]]
C = {(i, j): (0 if i == j else side(i, j)) for i, j in product(axes, repeat=2)}
for i, j in product(axes, repeat=2):
    assert sum(C[i, k] * C[k, j] for k in axes) == 5 * (i == j)
    if i != j:
        # The axial contribution follows C. The five off-axis signs sum to C.
        values = [side(i, k) * side(j, k) for k in axes if k != j]
        assert side(i, j) == C[i, j] == sum(values)
print(
    "Verified C^2 = 5 I, zero diagonal and the axial/off-axis counts on all six lines."
)
for p, u, x, y, w in raw["launch"]["controls"]:
    assert (x, y, w) == (side(p, u), side(0, u), side(p, u) * side(0, u))
assert len({(p, u) for p, u, *_ in raw["launch"]["controls"]}) == 96
print("Verified all 96 first-contact trials against the independent chart.")

# Evaluate the opposite-mixture prediction, the nonzero-mean pair, and the
# effect of revealing the comparison axis, using different arithmetic.
with localcontext() as ctx:
    ctx.prec = 70
    r = Decimal(5).sqrt()

    def distribution(mix, leak=False):
        table = Counter()
        for p, mass in mix.items():
            for u in ports:
                pr = (r if u in (0, opp[0]) else 1) / (10 + 2 * r)
                key = (side(p, u), side(0, u), u if leak else None)
                table[key] += mass * pr
        return table

    def tv(a, b):
        return sum(abs(a[k] - b[k]) for k in set(a) | set(b)) / 2

    left = {i: Decimal(1) / 5 for i in near[0] if i != 0}
    right = {0: (1 + 1 / r) / 2, opp[0]: (1 - 1 / r) / 2}
    assert tv(distribution(left), distribution(right)) < Decimal("1e-65")
    assert tv(distribution(left, True), distribution(right, True)) > Decimal("0.08")
    for i in axes:
        assert all(
            abs(v - Decimal("0.25")) < Decimal("1e-65")
            for v in distribution({i: Decimal("0.5"), opp[i]: Decimal("0.5")}).values()
        )
    delta = abs(
        Decimal(raw["exact"]["grid"]["adjacent_positive"]) / (1 << 64) - (1 + 1 / r) / 2
    )
    assert 0 < delta < Decimal(2) / (1 << 64)
    print(
        f"Maximum probability error on adjacent positive answers for the rounded control: {delta:.5E}"
    )
    print(
        "Both mixture checks verified. Revealing the pole separates the nonzero-mean pair."
    )
