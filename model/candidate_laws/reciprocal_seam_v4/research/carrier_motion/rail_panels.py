"""Eight responses from two launch settings. Each four-link team inverts its own returns."""

import json
from fractions import Fraction as F

import sympy as sy

from . import rail_counter as counter
from .rail_live import (
    HERE,
    MATCHES,
    TAGS,
    bounds,
    digest,
    encode,
    inputs,
    matrix,
    read,
    snap,
)
from .rail_scatter import dart, loss, table

ARMS = (
    (dart(7781, 7789), dart(7415, 7413), dart(7734, 7740), dart(7772, 7775)),
    (dart(7790, 7785), dart(7420, 7423), dart(7732, 7735), dart(7728, 7408)),
)
SEND = (
    dart(7773, 7770),
    dart(7458, 7459),
    dart(7788, 7791),
    dart(7779, 7776),
    dart(7411, 7409),
)
# Each row is multiplied by +/-54. Earlier held propagation calibrates the cuts.
DRIVE = sy.Matrix([[-F(1, 2), -F(3, 2), -2, 2, -2], [-2, 0, 1, -1, -2]])
CONTACTS = sum(MATCHES[:5], ())


def clock_sites(g, labels):
    all_links = SEND + sum(ARMS, ())
    busy = set(sum(all_links, ()))
    assert len(busy) == 26 and not busy.intersection(labels)
    busy.update(labels)
    paths = []
    p = counter.code(7)
    for d in sum(ARMS, ()):
        a, spare = next((a, h) for a in d for h in g.rows[a] if h > 0 and h not in busy)
        b = next(b for b in d if b != a)
        assert a in g.rows[spare] and a in g.rows[b] and b in g.rows[a]
        busy.add(spare)
        path = (b, a, spare)
        assert (
            max(abs(x - y) for x, y in zip(counter.registered(path, 7), p, strict=True))
            < 1e-13
        )
        paths.append(path)
    return paths


def peel(L, P):
    """Six records after a silent visit. Decode each prefix while the next matching runs."""
    H = L[2] * P
    prefixes = []
    A = None
    for j in range(6):
        previous = MATCHES[j - 1] if j else ()
        cols = previous + MATCHES[j]
        rank = H[:, list(cols)].to_DM().rank()
        assert rank == len(cols)
        A = matrix(L, P, j + 2) if A is None else A.col_join(matrix(L, P, j + 2))
        prev = 2 * sum(map(len, MATCHES[:j]))
        visible = list(range(prev)) + [prev + i * 2 + 1 for i in range(len(MATCHES[j]))]
        assert [i for i in range(28) if any(A[:, i])] == visible
        X = A[:, visible]
        D = (X.T * X).inv(method="DM") * X.T
        assert D * A == sy.eye(28)[visible, :]
        prefixes.append(
            {
                "at": j + 2,
                "new": rank,
                "identifiable": len(visible),
                "prefix_gain": str(snap.gain(D)),
            }
        )
    D = D[:16, :]
    return {
        "prefixes": prefixes,
        "gain": str(snap.gain(D)),
        "inverse": encode(D),
        "terminal_only_rank": A[-4:, :].to_DM().rank(),
    }


def reflect(H, masks, floors):
    Q = sy.Matrix.vstack(*(H * sy.diag(*list(z)) for z in masks.tolist()))
    U = Q.inv()
    assert U * Q == sy.eye(8)
    gains = [sum(map(abs, U.row(i))) for i in range(8)]
    # Two drives each compare the mean of opposite launches to the blank.
    # Half the lower bound is the decision threshold for every active entry.
    tolerance = min(
        F(lo) / (216 * F(gain)) for lo, gain in zip(floors, gains, strict=True)
    )
    return {
        "readout": encode(H),
        "forward": encode(Q),
        "inverse": encode(U),
        "gain": str(max(gains)),
        "per_coordinate_gain": list(map(str, gains)),
        "per_mean_strict_error": str(tolerance),
        "single_drive_ranks": [Q[:4, :].rank(), Q[4:, :].rank()],
    }


def predict(unprobed, reports):
    """Forecast the subsequent pilot-off comparison from the first echoes alone."""
    tol = F(1, 10**7)
    gain = max(F(panel["unprobed"]["gain"]) for panel in reports)
    noise = 2 * tol * 54 * max(F(panel["echo"]["gain"]) for panel in reports)
    radii = []
    for k in CONTACTS:
        row = unprobed[TAGS[k]]
        M = F(row["detuning_second_moment_upper"])
        # 1/(2*(15/32-1/pi)) < 10/3. Subtract deficits of the same sign.
        bound = F(275, 1000) * M + F(10, 3) * noise
        assert bound < F(181, 100000) < F(row["transfer_magnitude"][0]) / 2
        radii.append(bound)
    return {
        "phase_multiplier": "sqrt(15)*pi/2",
        "conversion": "1/(2*(15/32 - 1/pi))",
        "per_mean_error": str(tol),
        "echo_prediction_radii": list(map(str, radii)),
        "held_out_error": str(2 * tol * gain),
        "maximum_discrepancy": str(max(radii) + 2 * tol * gain),
    }


def make():
    c, g, edges, K, P, _, labels = inputs()
    paths = clock_sites(g, labels)
    sites = SEND + sum(ARMS, ())
    T = table(c, g, sites)
    assert all(T[d, e][0] == 0 for d in sites for e in c.edges)
    J = sy.Matrix([[T[d, edges[k]][1] for k in CONTACTS] for d in SEND])
    M = DRIVE * J
    assert set(M).issubset({-1, 0, 1})
    masks = M.applyfunc(abs)
    unprobed = bounds(K)
    thresholds = [loss(unprobed[TAGS[k]], F(1, 2))[0] for k in CONTACTS]
    reports = []
    L = snap.pilots(c, g, edges, list(sum(ARMS, ())))
    for j, arm in enumerate(ARMS):
        lag = [z[4 * j : 4 * j + 4, :] for z in L[:8]]
        H = sy.Matrix([[T[d, edges[k]][1] for k in CONTACTS] for d in arm])
        assert H == lag[2] * P[:, list(CONTACTS)]
        reports.append(
            {
                "links": arm,
                "clock_paths": paths[4 * j : 4 * j + 4],
                "lag": [encode(z) for z in lag],
                "unprobed": peel(lag, P),
                "echo": reflect(H, masks, thresholds),
            }
        )
    return {
        "scope": "2a to 2b. Two independent panels on the supplied joint split. The positioning test uses unprobed matched stops. The echo experiment uses fresh held lead-ins, no intervening readout and the same eight candidate contacts.",
        "source": read("rail_live")["source"],
        "inputs": {
            s: digest(HERE / s)
            for s in ("rail_live.json", "rail_counter.json", "rail_scatter.json")
        },
        "order": [TAGS[k] for k in CONTACTS],
        "emitters": SEND,
        "profiles": encode(54 * DRIVE),
        "incident": encode(J),
        "masks": encode(masks),
        "loss_floor": list(map(str, thresholds)),
        "prediction": predict(unprobed, reports),
        "panels": reports,
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=2))
