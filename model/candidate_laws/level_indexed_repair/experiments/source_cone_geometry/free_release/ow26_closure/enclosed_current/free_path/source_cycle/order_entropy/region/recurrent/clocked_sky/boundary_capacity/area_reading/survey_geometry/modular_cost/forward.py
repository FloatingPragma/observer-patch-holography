"""Read the forward turns in one local book and two shared count totals."""

from collections import Counter
from fractions import Fraction as F
import gzip
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
V = run_path(str(HERE / "volume.py"))
D = V["D"]
A = run_path(str(HERE / "long_paths.py"))
OFFSETS = run_path(str(HERE / "offsets.py"))
L = V["L"]
PANEL, MOVE, START, ROUTES = V["PANEL"], V["MOVE"], D["PLAN"]["START"], V["ROUTES"]
Q = Counter(ROUTES[s, u][0] for s in V["OPENINGS"] for u in V["H"])
OUT = HERE / "forward.json.gz"
DIGEST = "8dce5b93b97e7cd7955341c2f2ee99c75299db70b9b36108be1f510af31fe917"


def prices(path):
    homes = [u for u, _ in path]
    c, d = path[-1]
    b = int(not homes[0])
    n = homes.count(0)
    single = int(len(path) == 1)
    z = int(single and (d - PANEL["doors"][str(c)].index(0)) % 3 == 2)
    v = homes.count(c)
    r = homes.count(homes[0]) + int(len(path) <= 2)
    turns = [
        (L.index(j) - L.index(i)) % 3
        for i, h, j in zip(homes, homes[1:], homes[2:])
        if h == 0
    ]
    f = turns.count(1)
    u = turns.count(0)
    assert 2 * f == n - b + D["sweep"](path) - u
    p = 1 + single - 2 * z + b - n + v
    q = 1 - 2 * single + r - 2 * n
    assert Q[path] == F(2) ** p * F(3, 2) ** (q + f) * F(7) ** z
    return (p, q, z, f, u, D["sweep"](path), v, r, b, n, single)


def totals(h):
    return tuple(
        sum(a * x for a, x in zip(h.values(), col, strict=True))
        for col in zip(*(prices(path) for path in h), strict=True)
    )


def difference(h, base):
    return tuple(x - y for x, y in zip(totals(h), totals(base), strict=True))


def orders():
    prefix = []
    stops = []
    here = START
    use = Counter()
    for sign in (1, -1):
        for gate in L:
            s, b, c = V["relocated"](gate, "0000", 0, 65)
            approach = D["PLAN"]["prefix_to"](here, MOVE, s)
            stops.append(len(prefix) + len(approach))
            assert MOVE[MOVE[s][b]][c] == MOVE[MOVE[s][c]][b]
            for u in approach + ([b, c] if sign == 1 else [c, b]):
                prefix.append(u)
                use[here, u] += 1
                here = MOVE[here][u]
    k = max(use.values()) + 1
    base = D["PLAN"]["cycle"](MOVE, V["OPENINGS"], prefix, [k] * 4)
    assert len(base) == 216 * k
    plans = [base]
    for group in (stops[:3], stops[3:]):
        changed = base.copy()
        for j in group:
            changed[j], changed[j + 1] = changed[j + 1], changed[j]
        plans.append(changed)
    return k, plans


def acquire():
    bank = run_path(str(HERE / "acquire.py"))["BANK"]
    return json.dumps(
        [bank["acquire"]([*bank["F"]["WARM"], *seq, *seq]) for seq in orders()[1]],
        sort_keys=True,
        separators=(",", ":"),
    ).encode()


def local(bank):
    r = D["PASS"]["LOC"]["R"]
    warm = r["book"](r["WARM"])["books"][0]
    seq = bytes.fromhex(bank["books"][0][len(warm) :])
    assert PANEL["sites"][0] == 0 and seq[: len(seq) // 2] == seq[len(seq) // 2 :]
    counts = Counter()
    for a, j in zip(seq[: len(seq) // 2], seq[1 : len(seq) // 2]):
        if a >= 3:
            assert j < 3
            i = PANEL["incoming"]["0"][a - 3]
            counts[(j - L.index(i)) % 3] += 1
    return counts


def witnesses():
    # Both archives contain a run of twelve closed 648-grant branches,
    # in known order, twice. Read each bank from matched tickets.
    reference = Counter({p: 3 * m for p, m in Q.items()})
    for name, plans, delta in (
        ("pooled", OFFSETS["two_sided"](), (0, -1)),
        ("long_paths", A["both_signs"](), (-1, 0)),
    ):
        raw = gzip.decompress((HERE / (name + ".json.gz")).read_bytes())
        assert sha256(raw).hexdigest() == (
            A["DIGEST"] if name == "long_paths" else OFFSETS["DIGEST"][name]
        )
        bank = json.loads(raw)[-1]
        row = A["native"](bank, [b for plan in plans.values() for b in plan])
        records = {}
        assert len(plans) == 12
        for j, key in enumerate(plans):
            sign, i, h = key
            branch = row[648 * j : 648 * (j + 1)]
            assert branch[0][0] == START
            hist = Counter(p for _, _, p in branch)
            records[key] = A["books"](branch)
            if sign == 0:
                assert hist == reference
            else:
                assert D["margins"](hist)[:2] == D["margins"](reference)[:2]
            assert difference(hist, reference) == tuple(
                sign * x for x in (*delta, 0, 0, 0, 0, *delta, 0, 0, 0)
            )
        for home in V["H"]:

            def law(sign):
                return Counter(
                    records[sign, i, j][home] for i, j in product((0, 1), repeat=2)
                )

            assert law(0) == law(1) == law(-1)
        print(name, "two-sided change of terminal and buyer scores", delta)


def check():
    assert len(Q) == 51 and totals(Q) == (
        327,
        99,
        63,
        72,
        18,
        54,
        246,
        405,
        54,
        162,
        99,
    )
    k, plans = orders()
    assert k == 3
    raw = gzip.decompress(OUT.read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    if sys.argv[1:]:
        assert acquire() == raw
    reference = Counter({p: k * m for p, m in Q.items()})
    # A measured balanced 216-grant block supplies the extra exposure.
    block = gzip.decompress((HERE / "offsets.json.gz").read_bytes())
    assert sha256(block).hexdigest() == OFFSETS["DIGEST"]["offsets"]
    assert D["read"](PANEL, json.loads(block)[0])[0] == Q
    other_raw = gzip.decompress(V["DOC"].read_bytes())
    assert sha256(other_raw).hexdigest() == V["DIGEST"]
    other = json.loads(other_raw)
    reference4 = D["read"](PANEL, other[0])[0]
    assert reference4 == Counter({p: 4 * m for p, m in Q.items()})
    for sign, seq, bank, index in zip(
        (0, 1, -1), plans, json.loads(raw), (0, 26, 25), strict=True
    ):
        row = A["native"](bank, seq)
        if sign == 0:
            assert set(Counter((s, b) for s, b, _ in row).values()) == {k}
        hist = Counter(p for _, _, p in row)
        assert difference(hist, reference) == (
            0,
            0,
            0,
            3 * sign,
            0,
            6 * sign,
            0,
            0,
            0,
            0,
            0,
        )
        counts = local(bank)
        assert (counts[1], counts[0], counts[1] - counts[2]) == totals(hist)[3:6]
        g = V["geometry"](hist)
        assert g["dist"] == V["geometry"](reference)["dist"] and g["volume2"] == F(
            1, 324
        )
        assert sum(g["loops"]) == F(8 * sign, 216 * k)
        z = D["read"](PANEL, other[index])[0]
        assert difference(z, reference4) == (
            0,
            0,
            0,
            3 * sign,
            3 * sign,
            9 * sign,
            0,
            0,
            0,
            0,
            0,
        )
        # Add one further balanced 216-grant period to the shorter experiment.
        combined = hist.copy()
        combined.update(Q)
        assert D["margins"](combined)[1] == D["margins"](z)[1]
        print(
            sign,
            "same complete work per buyer at 864. Forward, return and signed changes",
            difference(combined, reference4)[3:6],
            difference(z, reference4)[3:6],
        )
    witnesses()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--acquire"]):
        raise SystemExit("Enable assertions. Add --acquire to repeat the three orders.")
    check()
