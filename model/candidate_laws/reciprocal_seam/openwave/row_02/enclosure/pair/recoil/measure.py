"""How much conserved field energy separates release from a loss at 1553777120?"""

import argparse
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

import sympy as sp

from .. import measure as pair

OUT = Path(__file__).with_name("readings.json")


def run(collider=None):
    raw = pair.OUT.read_bytes()
    data = json.loads(raw)
    if collider is not None:
        pair.authenticate(collider)
    assert data == pair.run()
    release = data["records"][-1]
    sites = data["apparatus"]["sites"]
    target = sites[0]
    assert target == 1553777120 and release["stocks"][0] == 5
    initial = sp.Rational(release["stationary"])
    # Impose nine independent outward sums and zero circulation directly.
    lift = pair.D[:-1, :].col_join(pair.C.T).inv()
    prices, absent = [], []
    for lowers in combinations(sites, 2):
        for uppers in combinations(sorted(set(sites) - set(lowers)), 2):
            q = [-3 if x in lowers else 0 if x in uppers else 1 for x in sites]
            f = lift * sp.Matrix(q[:-1] + [0])
            assert list(pair.D * f) == q
            price = f.dot(f) / 36
            prices.append(price)
            if target not in lowers:
                absent.append(price)
    assert len(prices) == 1260 and min(prices) == initial
    gap, spread = min(absent) - initial, max(prices) - initial
    stiffness = pair.C.dot(pair.C)
    omega_sq = stiffness * (1 - sp.Rational(stiffness, 36))
    assert gap > 0 and (spread + gap) ** 2 < omega_sq

    # Positive control. Three powered exchanges attain the conditional
    # stationary minimum. The controller can also change the circulation.
    stocks = release["stocks"].copy()
    field = sp.Matrix(list(map(sp.Rational, release["links"])))
    trace = []
    for k in (7, 6, 0):
        a, b = pair.EDGES[k]
        t = pair.native.swap_term(stocks[a], stocks[b])
        stocks[a], stocks[b] = t.left, t.right
        field[k] += t.flux
        reading = pair.reading(field, stocks)
        trace.append(
            [sites[a], sites[b], int(t.flux), reading["stationary"], reading["B"]]
        )
    assert stocks[0] == 1 and sp.Rational(trace[-1][3]) == min(absent)
    assert stocks[3] == release["stocks"][3] == 5
    return {
        **{k: data[k] for k in ("release", "run", "manifest_sha256")},
        "pair_sha256": sha256(raw).hexdigest(),
        "scope": "Finite separated release. Fixed inventory and additive mode work. No outside energy.",
        "owner": target,
        "placements": len(prices),
        "without_lower": len(absent),
        "initial_stationary": str(initial),
        "largest_stationary": str(max(prices)),
        "least_without_lower": str(min(absent)),
        "minimizers_without_lower": absent.count(min(absent)),
        "stationary_spread": str(spread),
        "quantum_lower_bound_squared": str(omega_sq),
        "minimum_absolute_mismatch": str(gap),
        "powered_control": trace,
        "single_rest_cost": None,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("collider", type=Path)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Use assertions")
    text = json.dumps(run(args.collider), indent=2) + "\n"
    if args.verify:
        assert OUT.read_text() == text
    else:
        OUT.write_text(text)
