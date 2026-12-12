"""One released shell. Two independent tests with the Level 202 instruments."""

from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
import json

from ....row_26.released_probe_ranges import source_map as guide
from ...normal_plane.gram import read as rim

HERE = Path(__file__).resolve().parent


def station_test(info):
    d = guide.HERE
    s = json.loads((d / "source-map.json").read_text())
    law = guide.Law(s)
    opening = guide.herald(law, s)
    assert s["manifest_sha256"] == info["manifests_sha256"][s["run"]]
    obs = json.loads((d / "observations.json").read_text(), parse_float=Q)
    key = json.loads((d / "setting-key.json").read_text())
    assert obs["stations"] == s["guide"]
    assert obs["pattern_order"].startswith(
        "characters from left to right: stations 5, 4, 3, 2, 1"
    )
    assert key["basis"] == s["neutral_basis"]
    derivatives = {}
    for protocol in ["held", "released"]:
        b = guide.bench(law, s, opening, protocol)
        assert b["digest"] == s["benches"][protocol]["columns_sha256"]
        derivatives[protocol] = {}
        for order in (0, 2, 4):
            mat = guide.derivative(b, 2, order)
            derivatives[protocol][str(order)] = [str(mat[i][i]) for i in (0, 1)]
    heads = []
    for r in obs["records"]:
        if not r["standard"] or not r["role"].startswith("held_outer"):
            continue
        a = 0 if r["standard"] == "reference" else 1
        name = ("reference", "contact_standard")[a]
        assert key["cohorts"][name]["mixture"] == [
            dict(weight="1", amplitudes=[str(int(i == a)) for i in range(4)])
        ]
        assert r["cohort"] == key["cohorts"][name]["token"]
        p, q = [sum(int(k[-i]) * v for k, v in r["outcomes"].items()) for i in (2, 3)]
        e = 16 * obs["probability_allowance"]
        assert p > e and q > e

        # Outward endpoints for z to 10 decimal places, verified by cubing.
        def power(u, v):
            return (2 * (2 * u + 3 * v) / (5 * (u + v))) ** 5

        lo, hi = power(p + e, q - e), power(p - e, q + e)
        precision = 10**10
        j = int(float(lo) ** (1 / 3) * precision)
        k = int(float(hi) ** (1 / 3) * precision) + 1
        assert Q(j, precision) ** 3 <= lo <= hi <= Q(k, precision) ** 3
        heads.append(
            dict(
                role=r["role"],
                name=name,
                id=r["id"],
                p2=str(p),
                p3=str(q),
                z_times_1e10=[j, k],
            )
        )
    return dict(
        source_basis=key["basis"][:2],
        stations=obs["stations"][1:3],
        derivatives=derivatives,
        pattern_allowance=str(obs["probability_allowance"]),
        samples=sorted(heads, key=lambda r: r["id"]),
        input_sha256={
            fn: sha256((d / fn).read_bytes()).hexdigest()
            for fn in ["observations.json", "setting-key.json", "source-map.json"]
        },
    )


def minors(m):
    assert m == m.T
    v = [m[:i, :i].det() for i in range(1, 4)]
    assert min(v) > 0
    return list(map(str, v))


def record():
    src, ids, raw = rim.readings()
    a, b = raw[0] - raw[1], raw[1] - raw[2]
    excess = Q(8, 5) * a - b
    # Each symmetric part of the raw returns may have error 1e-5 per entry.
    err = Q(1, 100000)
    eye = rim.sp.eye(3)
    pulse = dict(
        home=rim.surface.r.survey.START,
        loops=ids,
        entry_error=str(err),
        lower_minors=minors(a - 6 * err * eye),
        upper_minors=minors(excess - 3 * Q(26, 5) * err * eye),
        ratios=[str(2 + b[i, i] / a[i, i]) for i in range(3)],
        upper_ratio="18/5",
        required_lower="192/(5*pi^2)",
    )
    return dict(
        release=src["release"],
        manifests_sha256=src["manifests_sha256"],
        ports_sha256=src["ports_sha256"],
        neutral=station_test(src),
        centred_returns=pulse,
    )


if __name__ == "__main__":
    print(json.dumps(record(), indent=2))
