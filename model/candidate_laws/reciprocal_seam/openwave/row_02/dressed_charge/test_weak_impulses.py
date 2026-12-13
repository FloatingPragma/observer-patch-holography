"""Cross-check the impulse comparison on complete and planted observers."""

from copy import deepcopy
from fractions import Fraction
from itertools import product
import json
from pathlib import Path

import numpy as np
import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import weak_impulses as w
from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge.test_weak_sector import bare


def data():
    archived = json.loads(Path(w.__file__).with_suffix(".json").read_bytes())
    original = json.loads(w.INPUT.read_bytes())
    return archived, original


def test_replay_with_and_without_saved_results():
    archive, original = data()
    for deposit in (archive, w.run()):
        report = w.infer(deposit["records"], original)
        def numbers(obj):
            if isinstance(obj, dict):
                for _, v in sorted(obj.items()):
                    yield from numbers(v)
            elif isinstance(obj, list):
                for v in obj:
                    yield from numbers(v)
            else:
                yield float(obj)
        np.testing.assert_allclose(list(numbers(report)), list(numbers(deposit["results"])),
                                   atol=1e-10, rtol=0)
        for key, threshold in (("unit", 1.039), ("half", 1.044)):
            for r in report[key]["travelling"]:
                assert r["opposite"][1] < r["repeat"][0]
                assert r["squared_cosine"][0] > threshold
                assert r["unpushed"]["squared_ratio_floor"] > 1.037
                inputs = [report[key]["single"], r["motion"], r["faster"], r["slower"]]
                # Exact interval arithmetic on a grid covering the enlarged
                # uncertainties. The four signed errors vary independently.
                if deposit is archive:
                    def split(pair):
                        low, high = map(Fraction, pair)
                        step = Fraction(1, 10000)
                        ends = [low-step+(high-low+2*step)*j/6 for j in range(7)]
                        return list(zip(ends[:-1], ends[1:], strict=True))
                    bound = min(w.opposite(*box)["squared_cosine"][0]
                                for box in product(*map(split, inputs)))
                    assert bound > Fraction(101, 100)


def test_counter_on_each_contact():
    # Build the reversible permutation and the phase pulse separately.
    n = w.SIZE
    wheel = np.roll(np.eye(n), 1, axis=0)
    pulse = np.diag(np.exp(2j*np.pi*np.arange(n)/n))
    zero = np.ones(n)/np.sqrt(n)
    for k in (-2, -1, 0, 1, 2):
        hand = np.linalg.matrix_power(pulse, k)@zero
        assert np.linalg.norm(wheel@hand-np.exp(-1j*k*w.TURN)*hand) < 1e-14
        assert abs(np.vdot(wheel@wheel@hand, wheel.T@wheel.T@hand)-w.counter(k)) < 1e-13
    # In a sharp hand preparation opposite returns become distinguishable.
    assert np.vdot(wheel[:, 0], wheel.T[:, 0]) == 0


@pytest.mark.parametrize("gain,key", [(1., "unit"), (.5, "half")])
def test_six_sites_and_independent_field(gain, key):
    # Rebuild actual one-seat transfers on all six locations in the bare
    # oscillator convention. Resolve the two-seat label only after release.
    _, kick, eigen, _ = bare()
    n = 26
    vec = eigen[:, :n]
    shift = np.kron(np.roll(np.eye(6), 1, axis=0), vec.conj().T@kick@vec)
    prices = np.repeat([42/216, 51/216]*3, n)
    free = np.diag(prices+gain+np.tile(np.arange(n)*3*np.arccos(2/3), 6))

    def solve(label, push):
        angle = 2*np.pi*push/48
        t = shift*np.exp(-1j*angle)
        h = free-gain*(t+t.conj().T)/2
        embedding = np.zeros((6, 2), complex)
        for i in range(6):
            embedding[i, i % 2] = np.exp(1j*label*i*np.pi/3)/np.sqrt(3)
        basis = np.kron(embedding, np.eye(n))
        assert np.linalg.norm(h@basis-basis@(basis.conj().T@h@basis)) < 1e-11
        energy, u = np.linalg.eigh(basis.conj().T@h@basis)
        return energy, basis@u

    deposit, parent = data()
    panel = deposit["records"][key]
    old = parent[key]["records"]
    for i, label in enumerate([0, 1, -1]):
        readings = panel["rest"] if not i else panel["moving"][i-1]
        previous = old["rest"] if not i else old["moving"][i-1]
        energy, states = solve(label, 0)
        x = states[:, 0]
        transfer = np.vdot(x, shift@x)
        assert w.power(previous["step"]) <= abs(transfer)**2
        for sign, pairs in readings.items():
            push = int(sign)
            shifted, u = solve(label, push)
            weights = abs(u.conj().T@x)**2
            assert np.sum(weights[1:]) < w.SPILL
            lo, hi = w.read(pairs, push, i != 0)
            assert lo < shifted[0]-energy[0] < hi
            for t, pair in zip(w.WAITS, pairs, strict=True):
                z = weights@np.exp(-1j*t*(shifted-energy[0]))
                for row, expected in zip(pair, (z.real, z.imag), strict=True):
                    a, b = w.sector.decode(row, w.RADIUS)
                    assert a < expected < b


def test_known_free_mass_from_clock_counts():
    # A non-collinear calibration exercises the angular bound as well.
    rng = np.random.default_rng(42)
    mass, c = 1.6, 1.3
    rest = mass*c*c
    p, q = np.array([.92, .37]), np.array([.124, 0.])

    def cost(u):
        return np.hypot(rest, c*np.linalg.norm(u))-rest

    def meter(work, k, moving):
        pairs = [w.sector.quadratures(rng, .002, np.exp(-1j*t*work)) for t in w.WAITS]
        return w.read(pairs, k, moving)

    kick = meter(cost(q), 1, False)
    double = meter(cost(2*q), 2, False)
    motion = cost(p)
    faster = meter(cost(p+q)-motion, 1, True)
    slower = meter(cost(p-q)-motion, -1, True)
    result = w.compare(kick, double, [motion-1e-5, motion+1e-5], faster, slower)
    for name in ("repeat", "opposite"):
        lo, hi = result[name]
        assert lo < rest < hi
    lo, hi = result["squared_cosine"]
    assert lo < (p@q)**2/((p@p)*(q@q)) < hi < 1


def test_no_stale_signs_or_turn_alias():
    archive, original = data()
    records = archive["records"]
    for change in ("counter", "contrast", "time", "alias", "missing"):
        copy = deepcopy(records)
        steps = copy["unit"]["rest"]["1"]
        if change == "counter":
            copy["counter"]["1"] = copy["counter"]["-1"]
        elif change == "contrast":
            steps[0] = [[0, 2**50, 2**50]]*2
        elif change == "time":
            copy["waits"][0] += 1
        elif change == "alias":
            steps[0] = steps[-1]
        else:
            steps.pop()
        with pytest.raises(ValueError):
            w.infer(copy, original)
