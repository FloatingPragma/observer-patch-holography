"""Decode every sign/rod count and check the exact integer spectral certificate."""
import argparse
from fractions import Fraction as F
import gzip
import hashlib
import json
import math
from pathlib import Path
try:
    from . import spectrum
except ImportError:
    import spectrum

HERE = Path(__file__).resolve().parent


def work_interval(banks, n):
    """Bernstein inversion, with all timeouts allowed to be either sign."""
    if len(banks) != 40 or any(len(b) != 3 or min(b) < 0 for b in banks):
        raise ValueError("invalid original-start cohort")
    if sum(map(sum, banks)) != n:
        raise ValueError("lost trials")
    t = sum(b[0] for b in banks)
    yes = sum(b[2] for b in banks)
    # Simultaneous 99% for 2 stations x (14 menus and one local positive control).
    ell = math.log(2*30/0.01)
    a, b = 2*ell/n, 2*ell/(3*n)
    root = math.sqrt(a)
    low = (math.sqrt(a + 4*max(0, yes/n-b)) - root)**2 / 4
    high = (math.sqrt(a + 4*((yes+t)/n+b)) + root)**2 / 4
    return (40*max(0, low), 40*min(1, high))


def verify(d, mutate=False):
    p = HERE/"vectors.json.gz"
    assert hashlib.sha256(p.read_bytes()).hexdigest() == d["integer_vectors_sha256"]
    assert hashlib.sha256((HERE/"DESIGN.md").read_bytes()).hexdigest() == d["design_sha256"]
    calibration = HERE.parents[1]/"observer_metrology/mediated_exchange/RESULTS.json"
    assert hashlib.sha256(calibration.read_bytes()).hexdigest() == d["commissioning_receipt_sha256"]
    V = json.loads(gzip.decompress(p.read_bytes()))
    intervals, single, pairs = spectrum.ground_work(V)
    assert list(map(str, single)) == d["single_work_bounds"]
    assert all(list(map(str, b)) == d["interval_work_bounds"][str(n)] for n,b in intervals.items())
    for dist, bound in pairs.items():
        assert list(map(str, bound)) == d["pair_work_bounds"][str(dist)]
        if dist > 1:
            assert bound[0] > pairs[dist-1][1]
        assert bound[1] < 2*single[0]
    small = d["small_tilt_energy_coefficient"]
    for label, sign in (("co_tilt",1), ("opposite_tilt",-1)):
        values = [F(x) for x in small[label].values()]
        assert values == [spectrum.harmonic_distance(d,sign) for d in range(1,11)]
        assert all(sign*(y-x)>0 for x,y in zip(values,values[1:]))
    assert F(small["single"]) == spectrum.harmonic_distance(20,1)
    result = {}
    for lab, rows in d["stations"].items():
        works = {}
        for tag, banks in rows["random_bond_timeout_plus_minus"].items():
            if mutate and tag == "10":
                banks = rows["random_bond_timeout_plus_minus"]["co_rotated"]
            interval = work_interval(banks,d["counts_per_random_bond_cohort"])
            expect = single[1] if tag == "single" else pairs[int(tag)][1] if tag.isnumeric() else 0
            if not interval[0] <= float(expect) <= interval[1]:
                raise ValueError(f"{lab} {tag}: parity readings exclude prepared work")
            works[tag] = interval
        assert rows["odd_local_plus_minus"] == [0,d["counts_per_random_bond_cohort"]]
        resolved = [i for i in range(1,10) if works[str(i+1)][0] > works[str(i)][1]]
        rod = {}
        for k, readings in rows["rod_total_offers_completed_legs"].items():
            hops = len(d["geometry"]["full_carrier_rod_paths"][k])-1
            assert len(readings) == d["rod_starts"]
            done = [offers for offers, steps in readings if steps == hops]
            timed_out = len(readings)-len(done)
            assert all(0 <= steps <= hops and steps <= offers <= d["maximum_offers_per_leg"]*hops
                       for offers,steps in readings)
            rod[k] = [hops,timed_out,sum(done)/len(done)]
        result[lab] = {"resolved_steps_from": resolved, "rod_hops_timeouts_mean_offers": rod,
                       "first_work_99": works["1"], "last_work_99": works["10"]}
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--mutate", action="store_true")
    args = p.parse_args()
    print(json.dumps(verify(json.loads((HERE/"records.json").read_bytes()), args.mutate),indent=2))
