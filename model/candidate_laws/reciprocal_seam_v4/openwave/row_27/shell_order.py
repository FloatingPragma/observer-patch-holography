"""A bearing-independent shell bound and the seven-clock admissibility margin."""

from fractions import Fraction as F
from itertools import combinations, permutations
import json
from pathlib import Path

from ..row_26 import catalogue_clock as c

OUT = Path(__file__).with_suffix(".json")
LIMIT = F(".1833")
RATIO = F("1.0003")
H = F(".0001593")
Z = F("1.00007966")
G = F(".99975")
D_C = F("3727.408")
D_N = F("3726.592")
ARM = F(".5777")
RHO = F(".99995")


def ceiling(panel):
    times = panel["productive_ticks"]
    d = panel["direct_records"]
    T = times[0]
    D = d[0][4]
    J = T - D
    assert times[4] >= J and J >= D
    for i in (1, 2, 3):
        assert times[i] == T - 1
        assert d[4][i] == D - 1 and d[0][i] == d[i][0] == 1
        for j in (1, 2, 3):
            if i != j:
                assert d[i][j] == 2
    assert d[4][5] == d[5][4] == 1
    u = 1 + F(1, J)
    assert c.bound(D, T)["compactness_upper"] < F(".0002")
    assert 1 - 3 * F(".0002") / 2 > F(".999")
    assert F(".999") * (D - 2 - u) > 3700
    assert 1 + F(1, 3700) < RATIO
    assert 1 - F(1, T - 1) > F(".999") and LIMIT < F(".999") / 2
    # Upper bound at the corner delta_i=delta_j=LIMIT.
    rhs = 3 * RATIO**2 * (2 * LIMIT - LIMIT**2)
    assert rhs < 1
    top = 1 + (1 - LIMIT) / J
    h = (top**2 - 1) / (1 - top / (D - 1))
    return dict(
        T=T,
        J=J,
        packing_squared=str(rhs),
        lapse_upper=str(top),
        compactness_upper=str(h),
        mass_length_upper=str(h / 2),
    )


def optical():
    # Rational enclosures common to the flat and thin-shell constructions.
    assert 1 - 3 * H / 2 > G
    lengths = {}
    a, b = D_C - D_N, ARM
    assert (G * a) ** 2 > F(".8") ** 2
    assert a * a + 2 * D_C * b * b / (2 * D_N - 1) < F(".9999") ** 2
    assert 1 < F("1.0003") ** 2 < 3 * (G * b) ** 2 < 3 * b * b < F("1.001") ** 2
    for i in (1, 2, 3):
        lengths[0, i] = (F(".8"), F(".9999"))
    for ii in combinations((1, 2, 3), 2):
        lengths[ii] = (F("1.0003"), F("1.001"))
    # Supplier angle < .0002. The near rim chord uses 1−cos t ≤ t²/2.
    theta = F(".0002")
    assert b / (D_N - 1) < theta
    err = F(".000001")
    assert D_N * RHO * theta**2 < 2 * (D_N - RHO) * err
    assert RHO * (4 * (1 - G) + theta) ** 2 < 2 * err
    for i, x in enumerate([D_C, D_N, D_N, D_N]):
        lengths[i, 4] = (x, x)
        lengths[i, 5] = (x - RHO, x - RHO + err)
        lengths[i, 6] = (x + RHO - err, x + RHO)
    lengths[4, 5] = lengths[4, 6] = (RHO, RHO)
    lengths[5, 6] = (2 * RHO - err, 2 * RHO)
    return lengths


def intervals(panel):
    n = panel["productive_ticks"]
    d = panel["direct_records"]
    assert Z**2 * (1 - H) > 1
    assert (D_N - RHO) * (1 - H) > 3700
    assert H / (3700**2 * (1 - H)) < F(1, 10**10)
    assert (D_C - D_N) < 1
    # Supplier times are j plus at most j/10^10. Rim and A share one z.
    lengths = optical()
    slack = []
    for i, j in permutations(range(7), 2):
        lo, hi = lengths[min(i, j), max(i, j)]
        for lag in (d[i][j] - 1, d[i][j]):
            last = min(n[i], n[j] - lag)
            assert last >= 0
            for start in (0, last):
                for z in (1, Z):

                    def time(k, m):
                        if k >= 4:
                            return m + (z - 1) * (m - 5119)
                        return F(m)

                    gap = time(j, start + lag) - time(i, start)
                    pad = F(max(n), 10**10)
                    slack.append((gap - hi if lag == d[i][j] else lo - gap) - pad)
    assert min(slack) > 0
    return min(slack)


def run():
    receipt, panel, groups = c.records()
    row = groups["release/2"][18373 - 1]
    assert [int(row[i]) for i in (0, 3, 4)] == panel["offsets"][4:]
    assert (row[5:] // 16).tolist() == panel["direct_records"][0][4:]
    top = ceiling(panel)
    slack = intervals(panel)
    return dict(
        manifest_sha256=c.PIN,
        journal_sha256=receipt["journal_file_sha256"],
        panel_sha256=c.PANEL,
        group="release/2",
        entry=18373,
        receivers=panel["offsets"],
        events=sum(panel["productive_ticks"]) + 7,
        thresholds=panel["direct_records"],
        upper=top,
        permitted_shell=dict(
            h=str(H),
            mass_length_lower=str(H * RHO / (2 * Z)),
            minimum_order_slack=str(slack),
        ),
        also_permits_flat=True,
        measured_mass=None,
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
