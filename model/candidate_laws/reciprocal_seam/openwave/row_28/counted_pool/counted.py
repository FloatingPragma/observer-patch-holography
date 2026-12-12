"""A whole-sphere bound for a pooled terminal comparison with exact counts."""

from fractions import Fraction as Q
from hashlib import sha256
import gzip
import json
from math import isqrt
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
RS = HERE.parents[2]
RUNS = RS / "runs"
CUT = RUNS / "level202-r7904"
RUN = "c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac"
SMALL = "dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a"
TABLE = "7537d4f64fd7e4e39cc2ed1dc9587b0639efaa67f6c8f4ee206e61fcf82be13a"
N = 20 * 4**202
P = Q("1.6309682414") / 4
D = 2**32
COUNTS = np.array([0] + [1, 11] * 12 + [2] * 132)


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def tables():
    """Read the primary binary64 tables. Conditional on settings, only two bits matter."""
    raw = gzip.decompress((RS / "coupled/tables.bin.gz").read_bytes())
    assert sha256(raw).hexdigest() == TABLE and raw[:8] == b"RSCPv2\0\0"
    start = 8 + 20736 + 3600 + 60
    lengths = np.frombuffer(raw, np.uint8, 120, offset=start).astype(int)
    data = np.frombuffer(raw, "<f8", offset=start + 120 + 1440)
    j = 120 * 157 * 24 * 2
    held = data[:j].reshape(120, 157, 24, 2).copy()
    held[:, :, 22:] = 0.5
    formed = np.full((120, 157, 9, 2), 0.5)
    formed[:, :, 6:] = (1 + data[j:].reshape(120, 157, 9, 2)[:, :, 6:]) / 2
    return lengths, held.clip(0, 1), formed.clip(0, 1)


def moment(arms):
    """Integer upper numerators, denominator D². The reference can depend on the setting."""
    x, y = arms.transpose((2, 0, 1))
    p = np.stack([(1 - x) * (1 - y), (1 - x) * y, x * (1 - y), x * y], axis=2)
    a = np.floor(D * p).astype(np.int64) + 2
    b = np.floor((D - 8) * p.mean(axis=0)).astype(np.int64) + 1
    assert b.min() > 0 and b.sum(axis=1).max() <= D
    cache = {}

    def term(i, j):
        key = int(i), int(j)
        if key not in cache:
            u, v = key
            z = isqrt(isqrt(u * D**4 // v)) + 1
            assert z**4 * v >= u * D**4
            cache[key] = u * z
        return cache[key]

    return np.frompyfunc(term, 2, 1)(a, b).sum(axis=2)


def scan(channel):
    """Maximize over trials in each exact-count class on each chart."""
    out = {}
    for j, rows in enumerate(channel):
        uniform, selected = [], []
        for label in [0, 1, 2, 11]:
            t = moment(rows[COUNTS == label])
            uniform.append(Q(int(t.sum(axis=1).max()), D * D * t.shape[1]) ** 4)
            selected.append(Q(int(t.max()), D * D) ** 4)
        for name, seq in (("uniform", uniform), ("selected", selected)):
            for copies in (1, 2):
                group = f"{name}_{copies}"
                bound = sum(x**copies for x in seq)
                if group not in out or bound > out[group][0]:
                    out[group] = (bound, j)
    # Record a rational grid upper bound. The highest chart can tie.
    return {
        k: ((x.numerator * 10**7 + x.denominator - 1) // x.denominator, j)
        for k, (x, j) in out.items()
    }


def opposite(loads, links):
    """All geometric edges, even if neither endpoint enrolled."""
    opp = abs(loads[links] - loads[:, None]) == 2
    degree = opp.sum(axis=1)
    left = (opp[:, :2] & (degree[links[:, :2]] == 1)).all(axis=1)
    return degree > 0, left


def grant_pilot(run, lengths):
    """Predict every successful source from the primary rows, without reading its grant bit."""
    path = RUNS / f"level{run['level']}-seed2026120113.npz"
    assert digest(path) == run["archive_sha256"]
    with np.load(path) as data:
        rows, links = data["primary_rows"], data["neighbors"].astype(int)
    assert sha256(rows.tobytes()).hexdigest() == run["primary_rows_sha256"]
    n = len(rows)
    assert all(len(set(adj)) == 3 for adj in links)
    ballots = [int.from_bytes(r[14:22].tobytes(), "little") for r in rows]
    assert len(set(ballots)) == n
    winners = {}
    for a in range(n):
        center = a | 3
        b = center if a != center else a - 3
        slot = links[a].tolist().index(b)
        back = links[b].tolist().index(a)
        if rows[a, 7] & (1 << slot) and rows[b, 7] & (1 << back):
            if center not in winners or ballots[a] > ballots[winners[center][0]]:
                winners[center] = (a, b)
    loads = rows[:, 0].astype(int)
    eligible, defect = opposite(loads, links)
    formed = rows[:, 2] == 2
    assert not np.any(formed & ~eligible)
    assert sum(formed) <= sum(eligible) - sum(defect)
    allowed = set()
    for a, b in winners.values():
        partner = links[a, rows[a, 3]] if formed[a] else None
        if loads[a] != 1 and (partner is None or a > partner):
            continue
        if not formed[b] or b == partner:
            allowed.add(a)
    assert allowed == set(np.flatnonzero(rows[:, 22] == 1))
    for a in allowed:
        r = rows[a]
        chart, trial = r[24], r[29]
        out = int.from_bytes(r[40:42].tobytes(), "little")
        back = int.from_bytes(r[42:44].tobytes(), "little")
        assert out == 12 * (1 + lengths[chart]) + COUNTS[trial]
        assert back == out + 12 * lengths[chart]
    return dict(
        level=run["level"],
        owners=n,
        incident=int(eligible.sum()),
        deficient=int(defect.sum()),
        births=int(formed.sum()) // 2,
        winners=len(winners),
        grants=len(allowed),
        held=sum(int(loads[a] == 1) for a in allowed),
    )


def ln(x):
    """Upper bound for x ≥ 1 via the odd positive series, after extracting powers of two."""

    def series(v):
        z = (v - 1) / (v + 1)
        return sum(2 * z**i / i for i in range(1, 32, 2)) + 2 * z**33 / (
            33 * (1 - z * z)
        )

    x = Q(x)
    assert x >= 1
    k = 0
    while x > 2:
        x /= 2
        k += 1
    return series(x) + k * series(Q(2))


def ceil6(x):
    return (x.numerator * 10**6 + x.denominator - 1) // x.denominator / 10**6


def bounds(held, formed, census):
    # Even with this many arbitrary fixed slots, couple to fresh input on the rest.
    prefix = 91149111
    eps = Q(1, 10**4)
    assert 7 * prefix < eps * N / 2
    # Per-owner changes are at most 7 for the pair bound, 1 for held winners
    # and 4 for formed candidates. Use the worst of these for each tail.
    assert 2 * (eps * N / 2) ** 2 / (49 * N) > 402
    p = Q(2, 7) * (1 - Q(6, 7) ** 3)
    j = Q(2, 7**3) * Q(6, 7) ** 4
    k = (p - j) / 2 + eps
    held_rate = Q(5, 28) + eps
    formed_rate = p / 4 + eps
    overhead = 5 * ln(Q(200, 99))
    assert k <= Q("0.051421") and overhead / N <= Q("0.000001")
    for factor, upper in [("2", ".69315"), ("4.16", "1.42552"), ("5.54", "1.712")]:
        assert ln(Q(factor)) < Q(upper)
    answer = {}
    for name in held:
        h, f = [Q(v[name][0], 10**7) for v in (held, formed)]
        assert f >= h >= 4
        any_offers = ln(h) / 4 + k * ln(2 * f / h) + overhead / N
        independent = k * ln(2) + held_rate * ln(h) + formed_rate * ln(f) + overhead / N
        if name == "selected_1":
            assert h < Q("4.16") and f < Q("5.54")
            coarse = ln(Q("4.16")) / 4 + k * ln(Q("11.08") / Q("4.16")) + overhead / N
            assert any_offers < coarse < Q(".40676") < P
            assert independent < Q(".337") < P
        if name == "selected_2":
            assert independent < P
        cut = (
            census["births"] * ln(2 * f / h) + census["grants"] * ln(h) + overhead
        ) / census["owners"]
        answer[name] = dict(
            eligible_pool_nats_ceil_per_owner=ceil6(any_offers),
            independent_winners_nats_ceil_per_owner=ceil6(independent),
            reported_cut_nats_ceil_per_reporting_owner=ceil6(cut),
        )
    # The uniform terminal bound with four additional exposure labels per grant.
    loose = k * ln(2) + (held_rate + formed_rate) * ln(Q("4.96")) + overhead / N
    assert loose < P
    return dict(
        incident_probability=str(p),
        forced_deficit_probability_lower=str(j),
        births_per_owner_upper=str(k),
        winner_held_upper=str(held_rate),
        winner_formed_upper=str(formed_rate),
        upper_with_four_labels=ceil6(loose),
        ceilings=answer,
    )


def result():
    assert digest(RUNS / "manifest.json") == SMALL
    assert digest(CUT / "manifest.json") == RUN
    m = json.loads((CUT / "manifest.json").read_text())
    for label, filename in [("native", "coupled_run"), ("electric", "electric_run")]:
        assert digest(RS / f"coupled/{filename}.cpp") == m[f"{label}_kernel_sha256"]
    path = CUT / "material/summary.json"
    assert digest(path) == m["files"]["level202-r7904/material/summary.json"]["sha256"]
    s = json.loads(path.read_text())
    assert s["reported_owners"] == m["reporting_owners"]
    census = dict(
        owners=s["reported_owners"],
        grants=s["core_probe_status_counts"][1],
        births=s["strict_all_owners"],
    )
    small = json.loads((RUNS / "manifest.json").read_text())
    assert m["release"] == small["release"] == "20261203-electric-seams-v1"
    lengths, held, formed = tables()
    pilots = [grant_pilot(r, lengths) for r in small["runs"]]
    H, F = scan(held), scan(formed)
    return dict(
        release=m["release"],
        chart_table_sha256=TABLE,
        level202_manifest_sha256=RUN,
        complete_manifest_sha256=SMALL,
        pilots=pilots,
        cut_including_halo_births=census,
        fourth_moment_factor_ceil_times_10m_and_chart=dict(held=H, formed=F),
        success_minimum="0.99",
        target_nats_per_owner=str(P),
        sphere_count=str(N),
        **bounds(H, F, census),
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Require assertions")
    print(json.dumps(result(), indent=2))
