"""Can two ordinary release comparisons cover the silent address too?"""

from argparse import ArgumentParser
import json
from math import ceil, expm1, log, sqrt
from ....electric import repair_terms
from . import measure as m

FILE = m.HERE / "addresses.json"
receiver = m.prior.prior
U = m.U
ORDER = ("00", "10", "01", "11")


def routes():
    out = []
    for k, (left, right) in enumerate(((6, 0), (0, 6))):
        data = repair_terms(left, right)
        for flag in range(2):
            row = [r for r in data if r.collar[0] == flag]
            assert len(row) == 2 and sum(r.amplitude for r in row) == 0
            for r in row:
                assert 2 * abs(r.amplitude) == 1 and r.collar[1] == 2 - 4 * k
                assert r.flux == 3 * (int(r.right == 5) - k)
        for key in ORDER:
            a = int(key[0])
            b = int(key[1])
            out.append(
                dict(
                    sign=1 - 2 * k,
                    location=key,
                    move=f"{a}{b ^ k}",
                    writes=[3 * a, 3 * (b - k)],
                )
            )
    return out


def run():
    old = json.loads(m.FILE.read_bytes())
    source = json.loads(receiver.FILE.read_bytes())
    rows = routes()
    assert all(
        old[k] == source[k]
        for k in (
            "release",
            "archive_sha256",
            "manifest_sha256",
            "contacts",
            "receiver",
        )
    )
    observed = []
    for r in source["rows"]:
        j = int(r["sign"] < 0)
        pair = r["products"][j]
        assert abs(pair[0] - pair[1] - source["unit"]) <= 1
        observed.append([r["age"], r["sign"], *pair])
    assert sorted(x[0] for x in observed if x[1] == 1) == sorted(
        x[0] for x in observed if x[1] == -1
    )
    active = {(q["sign"], q["move"]): q for q in old["records"]}
    budget = {}
    for row in rows:
        if row["move"] == "00":
            continue
        q = active[row["sign"], row["move"]]
        assert q["determinant"] and min(q["power"]) > 0
        row["factor"] = q["factor"]
        row["power_upper"] = sum(q["power"]) + 13
        budget.setdefault(row["location"], []).append(q["factor"])
    # Each sign is pooled over the two equally frequent partner reports.
    edges = [(0, 1), (6, 4), (5, 7), (3, 2)]
    reached = set()
    records = []
    distances = {"00": 0.0}
    for i, j in edges:
        a, b = rows[i], rows[j]
        assert a["sign"] == b["sign"]
        assert a["location"] in reached or a["move"] == "00"
        assert "factor" in b
        expected = 1 if a["sign"] > 0 else 2
        assert ORDER.index(a["location"]) ^ ORDER.index(b["location"]) == expected
        reached.add(b["location"])
        slope = sqrt(8) + sum(sqrt(expm1(x.get("power_upper", 0) / U)) for x in (a, b))
        records.append([i, j, ceil(slope * 10**6)])
    assert len(reached) == 4
    for _ in range(3):
        for i, j, w in records:
            u, v = rows[i]["location"], rows[j]["location"]
            for x, y in [(u, v), (v, u)]:
                distances[y] = min(
                    distances.get(y, 100.0), distances.get(x, 100.0) + w / 1e6
                )
    # Same 162 number comparisons, plus 2 full source signs.
    bound = -expm1(log(0.01 / 164) / m.SHOTS)
    factors = [ceil(1000 * distances[k]) + min(budget[k]) for k in ORDER]
    max_error = max(factors) / 1000 * sqrt(bound)
    power = next(
        x["power_upper"] for x in rows if x["sign"] == -1 and x["location"] == "00"
    )
    low = -expm1(-(power - 26) / U)
    return dict(
        release=old["release"],
        manifest_sha256=old["manifest_sha256"],
        archive_sha256=old["archive_sha256"],
        prior_sha256=m.src.digest(m.FILE),
        receiver_sha256=m.src.digest(receiver.FILE),
        locations=list(ORDER),
        rows=rows,
        edges=records,
        products=observed,
        product_unit=source["unit"],
        shots=m.SHOTS,
        unit=U,
        mean_failure=ceil(bound * U),
        factors=factors,
        retention=int(U * (1 - max_error**2)),
        blind=int(U * low / 2),
        label_control=[0, 0],
        held_control=[U // 2, U // 2],
    )


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    result = run()
    if p.parse_args().write:
        FILE.write_text(json.dumps(result, indent=2) + "\n")
    assert result == json.loads(FILE.read_bytes())
    print({k: v for k, v in result.items() if k not in ("rows", "products")})
