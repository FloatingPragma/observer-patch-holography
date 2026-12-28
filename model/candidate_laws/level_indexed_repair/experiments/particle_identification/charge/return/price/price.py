"""Run the held one-grant launches and recover at a common paid work witness."""

from dataclasses import replace
from functools import cache
from itertools import product
from pathlib import Path
import argparse
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from run import opening, measure, physical, SITES, Q  # noqa: E402
from returns import LAUNCHER, packet  # noqa: E402

METER, WITNESS = 32674353, 32674358
A = (
    32670746,
    32670741,
    32670742,
    32670739,
    32676876,
    32676879,
    32676874,
    32676891,
    32676884,
    32676887,
    32676880,
    32676977,
    32676936,
    METER,
)
B = (32674400, METER)
C = (32674310, 32674309, 32674332, 32674335)
ENDS = (A[0], B[0], C[0])
CUT = A[1]
MODES = {
    "flight": [LAUNCHER],
    "blank": [],
    "directA": [A[0]],
    "directB": [B[0]],
    "directC": [C[0]],
    "directAB": [A[0], B[0]],
}


@cache
def prepared(width, priority, cut):
    cold, ids, prior = opening(width, priority, True)
    stock = cold.a.stock.copy()
    hand = cold.a.hand.copy()
    original = set(prior)
    assert set(ENDS + (CUT, METER, WITNESS)).isdisjoint(original)
    assert CUT not in SITES and all(Q.get(u, 0) == 0 for u in (*ENDS, METER))
    changed = set()
    for route in (A, B, C, (METER, WITNESS)):
        for u, v in zip(route, route[1:]):
            k = physical.chart(u).index(v)
            if hand[ids[u]] != k:
                changed.add(u)
            hand[ids[u]] = k
    parked = original | set(A[1:-1]) | set(C[1:])
    if cut:
        parked.remove(CUT)
    for u in parked:
        stock[ids[u]] = 1
    return (
        physical.Settlement(replace(cold.a, stock=stock, hand=hand)).advance(),
        ids,
        parked,
        changed,
    )


def run_all(width, reference):
    results = {}
    rosters = [{}, {}]
    parked_sets = {}
    for priority, x, mode, fill in product(
        range(2), range(2), range(5), (32670725, 32670748)
    ):
        oldkey = f"{priority}/{x}/{mode}/{fill}"
        old = reference["cases"][oldkey]
        for cut in (0, 1):
            if cut and (x != 0 or fill != 32670748 or mode not in (1, 2, 3)):
                continue
            bank, ids, parked, changed = prepared(width, priority, cut)
            parked_sets[cut] = sorted(parked)

            def admit(bank, grants):
                next_bank, stage = measure(bank, ids, grants, rosters[priority])
                return next_bank, dict(
                    grants=list(stage["grants"]),
                    books={str(u): w for u, w in stage["books"].items()},
                )

            ready, setup = admit(bank, old["setup"]["grants"])
            assert setup == old["setup"]
            record = {}
            for name, grants in MODES.items():
                # All six controls share the same paid setup; the science shot
                # and blank must reproduce their entire original flight stage.
                after, flight = admit(ready, grants)
                if name in ("flight", "blank"):
                    expected = old["shots"][str(LAUNCHER) if grants else "blank"][
                        "flight"
                    ]
                    assert flight == expected
                    for stage in (setup, flight):
                        assert all(
                            not any(
                                b % 8 < 3
                                for b in bytes.fromhex(stage["books"].get(str(u), ""))
                            )
                            for u in changed
                        )
                recovered, recovery = admit(after, ENDS)
                assert recovered.credit[ids[WITNESS]] in (0, 1)
                coins = []
                while not recovered.credit[ids[WITNESS]]:
                    assert len(coins) < 2
                    recovered, step = admit(recovered, [METER])
                    coins.append(step)
                assert all(recovered.stock[ids[u]] == 1 for u in SITES)
                _, probe = admit(recovered, sorted(SITES))
                record[name] = dict(
                    flight=flight, recovery=recovery, coins=coins, probe=probe
                )
            results[f"{oldkey}/{cut}"] = dict(setup=setup, shots=record)
    return dict(
        cases=results,
        rosters=rosters,
        parked=parked_sets,
        ends=ENDS,
        leads=[A, B, C],
        meter=METER,
        witness=WITNESS,
        cut=CUT,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Verification requires assertions.")
    ref = packet(HERE.parent / "held.json.gz")
    data = run_all(5, ref)
    assert data == run_all(8, ref)
    raw = json.dumps(data, separators=(",", ":"), sort_keys=True).encode()
    path = HERE / "books.json.gz"
    if args.record and not path.exists():
        path.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        len(data["cases"]),
        "preparations; all original setup and science books reproduced on two collars.",
    )
