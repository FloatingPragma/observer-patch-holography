"""Echo from a moving charge on the proposed joint split, compared at exterior stations.

All intervals are rational outwards bounds on ensemble means. The parked
signed pilots use the archived chart. No terminal quantum noise is simulated.
"""

import json
from collections import defaultdict
from fractions import Fraction as F

from . import rail_live as live
from .rail_masked import HERE, collect, digest, qa, read

BASE = 1597170000


def dart(a, b):
    return (BASE + a, BASE + b)


PROBES = {
    "GA": dart(7765, 7786),
    "CD": dart(7412, 7456),
    "AB": dart(7770, 7781),
    "DE": dart(7734, 7740),
    "EH": dart(6962, 7729),
    "EF": dart(4089, 4094),
}
RAYS = (dart(7409, 7420), dart(7415, 7413), dart(6962, 6963), PROBES["EF"])
RING = (
    dart(4410, 4413),
    dart(4436, 4439),
    dart(4437, 4458),
    dart(4459, 4457),
    dart(4593, 4604),
    dart(4597, 4642),
    dart(4640, 4616),
)


def table(c, g, stations):
    """Signed response including the reverse pilots. Four visits need at most three face adjacencies."""
    links = tuple(c.edges) + tuple(stations)
    out = {}
    for src in links:
        lo, hi = [collect(c, g, defaultdict(F), sign, src, 4) for sign in (-1, 1)]
        for dst in links:
            out[src, dst] = tuple(
                (lo[j][0][dst] - hi[j][0][dst]) / (2 * qa.PHASE) for j in range(1, 5)
            )
    assert all(row == out[y, x] for (x, y), row in out.items())
    return out


def opening(c, T, d, target, delay):
    """When can a pilot first change a transfer? Include all ten contacts before that visit."""
    for e in c.edges:
        assert not any(T[d, e][: delay - 1])
    k = live.TAGS.index(target)
    layer = next(a for a in live.MATCHES[:5] if k in a)
    hit = [i for i in layer if T[d, c.edges[i]][delay - 1]]
    assert hit == [k]
    return T[d, c.edges[k]][delay - 1]


def loss(row, delta):
    """Enclose the even loss of integrated transfer. Delta is the absolute incident detuning."""
    a, b = map(F, row["entry_moving_probability"])
    m = F(row["detuning_second_moment_upper"])
    lo = (1 - F(618, 4000)) ** 2 * a / 15 - F(16, 105) * (delta**2 * b / 24 + m / 4)
    assert lo > 0
    return F(616, 1000) * lo * delta**2, F(618, 1000) * b * delta**2 / 15


def first_echo(row, incident, outgoing, s):
    delta = abs(incident) * s / 108
    low, high = loss(row, delta)
    factor = row["sign"] * outgoing / 54
    # Require each raw mean within the specified error. The even combination costs 2.
    return {
        "phase": str(s),
        "detuning": str(delta),
        "integrated_loss": [str(low), str(high)],
        "even_echo": [str(v) for v in sorted((factor * low, factor * high))],
        "per_mean_strict_error": str(abs(factor) * low / 2),
    }


def compare(row, incident, outgoing):
    return {
        mode: first_echo(row, incident, outgoing, s)
        for mode, s in [("pilot", qa.PHASE), ("equal_incident", 54 / abs(incident))]
    }


def range_table(T, links):
    d = []
    k = []
    for s in links:
        a = []
        b = []
        for r in links:
            t, v = (
                (0, 0)
                if r == s
                else next((t, v) for t, v in enumerate(T[s, r], 1) if v)
            )
            a.append(t)
            b.append(str(v))
        d.append(a)
        k.append(b)
    return {"stations": links, "first": d, "signed_first": k}


def make():
    c, g, edges, K, _, _, _ = live.inputs()
    rows = live.bounds(K)
    assert rows == read("rail_live")["unprobed"]
    stations = tuple(dict.fromkeys((*PROBES.values(), *RAYS, *RING)))
    assert all(not set(d).intersection(c.homes) for d in stations)
    assert len(set(sum(RING, ()))) == 14
    T = table(c, g, stations)
    targets = {}
    for tag, d in PROBES.items():
        n = rows[tag]["write"] - 1
        k = opening(c, T, d, tag, n)
        targets[tag] = {
            "station": d,
            "outbound": n,
            "first_echo": 2 * n,
            "K": str(k),
            **compare(rows[tag], k, k),
        }
    gains = [opening(c, T, d, "EF", t) for t, d in enumerate(RAYS, 1)]
    crosses = []
    for i, a in enumerate(gains, 1):
        for j, b in enumerate(gains, 1):
            crosses.append(
                {
                    "send": i,
                    "receive": j,
                    "launch_after": 4 - i,
                    "first_echo": 4 + j,
                    "elapsed": i + j,
                    "incident_K": str(a),
                    "outgoing_K": str(b),
                    **compare(rows["EF"], a, b),
                }
            )
    common = [opening(c, T, d, "EF", 3) for d in RING]
    assert set(common) == {F(-1, 243)}
    assert all(T[s, r][0] == F(2, 3) for s in RING for r in RING if s != r)
    return {
        "scope": "2a to 2b. Conditional analytic signal under joint_field/ACTION.md. Positive, negative and zero pilots on independent releases. No individual reflection time, absolute rate or detector resolution supplied.",
        "source": read("rail_live")["source"],
        "input": digest(HERE / "rail_live.json"),
        "launch_at_release": targets,
        "EF": {"direct": range_table(T, RAYS + (edges[9],)), "echoes": crosses},
        "equal_onsets": {
            "direct": range_table(T, RING + (edges[9],)),
            "launch_after": 1,
            "first_echo": 7,
            "shared": compare(rows["EF"], common[0], common[0]),
            "self": [[str(v) for v in T[d, d]] for d in RING],
            "mutual": [[[str(v) for v in T[d, r]] for r in RING] for d in RING],
        },
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=2))
