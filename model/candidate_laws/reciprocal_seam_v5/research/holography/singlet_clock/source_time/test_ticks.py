"""Check the first-stop experiment without the simulated walk or contact table."""

import numpy as np
import pytest
from flint import acb, arb, ctx

from . import audit, dial, flight, inverse, ticks


def independent(word, service, extra):
    # The polar analysis is a dyadic circuit. Reconstruct the exact populations
    # directly on the six seats, accumulating Gaussian integers without division.
    gates = [0, 0, 1, 1] + [1-int(x) for x in word]
    gates += [2, 2, 1, 3, 2, 2, 3, 3, 2, 2, 1, 1, 1, 3, 3, 3]
    v = [1]+[0]*5
    for j in gates:
        a, b = v[j:j+2]
        v = [2*x for x in v]
        v[j] = a+b+1j*(b-a)
        v[j+1] = a+b+1j*(a-b)
    counts = [int(x.real)**2+int(x.imag)**2 for x in v]
    assert sum(counts) == 4**len(gates)
    p = [arb(n)/sum(counts) for n in counts]
    u = acb(0, -arb(1)/108).exp()
    plus, minus = (0, 1, 3), (2, 4, 5)
    d = 2*sum(p[i] for i in plus)*sum(p[i] for i in minus)
    # First-return transform of a symmetric walk weighted by the actual costs.
    t = 1 if service else u**2
    x, y = [sum(p[i]*u**(service or (len(gates)+2*i+1)) for i in arm)
            for arm in (plus, minus)]
    a = (x+y)**2*((1+t)/2)**2
    b = (x*x+y*y)*((1+t)/2)**2
    e = (x*x+y*y)*((1-t)/2)**2
    h = u**extra
    return d, 1-(1-a*h)*(1-e*h).sqrt()/(1-b*h).sqrt(), a, b, e


def pulse_check(z, proposed, copied=False):
    # Direct two-state exponential, dropping only the common phase.
    k, half = arb.pi()/4, arb(1)/216
    w = (k*k+half*half).sqrt()
    p = (k*w.sin()/w)**2
    cross = 0 if copied else 2*p*acb(w.cos(), -half*w.sin()/w)**2
    for i, target in enumerate(np.round(proposed, 10)):
        delay = acb(0, -arb(i)*144/108).exp()
        exact = 2*p*(1-p)+(z*delay*cross).real
        assert abs(exact-float(target)) < arb("1e-9")


def test_replay_and_prices():
    data = dial.observations()
    assert data == ticks.experiment()
    assert data["dates"] == [1, 2, 3, 5] and data["delay"] == 144
    with ctx.workprec(120):
        for copied in (False, True):
            pulse_check(1, ticks.rates(1, 4, copied=copied), copied)
        for row in data["runs"]:
            key = row["word"], row["service"]
            for extra in (0, 144, 288):
                d, z, a, _, _ = independent(*key, extra)
                if not extra:
                    same, different = ticks.weights(*key, 0)
                    pulse_check(a, ticks.rates(same.sum()+different))
                assert (1-flight.bias(key[0])**2)/2 in d
                actual = ticks.stop(*key, extra)
                assert abs(z-complex(actual)) < arb("1e-11")
                for n in ([1] if extra else data["dates"]):
                    pulse_check(z**n, ticks.rates(actual**n))


def test_blind_predictions():
    data = dial.observations()
    with ctx.workprec(96):
        meter = dial.calibrate(data["reference"], data["n"])
        predictions = [dial.predict(meter, r["ticks"][0]) for r in data["runs"]]
        for (d, phase, fringe, extra), row in zip(predictions, data["runs"], strict=True):
            assert abs(fringe) < .917
            # Third frequency at the first tick is also unused in the fit.
            for k, triple in zip(data["dates"], row["ticks"], strict=True):
                assert meter.accepts(fringe**k, triple)
            service = row["service"]
            truth = (1-flight.bias(row["word"])**2)/2
            assert (truth in d) == bool(service)
            assert meter.accepts(extra, row["extra"]) == bool(service)
            if service:
                assert arb(2*service)/108 in phase
                assert phase.rad() < .000105 and d.rad() < .00024
                check_tapes(row["word"], d.sqrt().lower(), d.sqrt().upper())


def check_tapes(word, lower, upper):
    axes = set()
    for trial in audit.observations()["trials"]:
        tape = trial["paired"]
        if tape and trial["key"][0] == word:
            axes.add(trial["key"][1])
            lo, hi = inverse.paired_rate(tape["ticks"], tape["pairs"])
            assert lower <= hi and upper >= lo
    assert axes == {"X", "Y", "Z"}


def test_unknown_duration():
    data = dial.observations()
    with ctx.workprec(96):
        meter = dial.calibrate(data["reference"], data["n"])
        for row in data["runs"]:
            fit = dial.variable(meter, row["pair"], row["ticks"][0], row["extra"])
            lo, hi = fit.limits()
            z = fit.stop(meter.delay**2)
            assert meter.accepts(z, row["twice"])
            assert not meter.accepts(z, row["extra"])
            assert not meter.accepts(z, row["ticks"][0])
            for i in range(3):
                assert (meter.base+(z*meter.contrast*meter.delay**i).real).rad() < .003
            d, expected, a, b, e = independent(row["word"], row["service"], 288)
            assert z.overlaps(expected) and fit.pair.overlaps(a)
            assert fit.same.overlaps(b) and fit.signed.overlaps(e)
            assert lo <= d <= hi and hi.sqrt()-lo.sqrt() < .0048
            assert (1 in abs(fit.pair)) == bool(row["service"])
            check_tapes(row["word"], lo.sqrt(), hi.sqrt())


def test_loss_of_identification():
    # Both phase mixtures yield the same entire return law, with distinct d.
    # At equal signs the mean phase is .6/(1-d), at different signs .1/d.
    with ctx.workprec(96):
        ref = dial.Returns(acb(".7"), acb(".6"), acb(0))
        delay = acb(0, -1)
        fitted = dial.recover(ref.pair, ref.stop(1), ref.stop(delay), delay)
        lo, hi = fitted.limits()
        assert lo <= arb(".1") and hi >= arb(".4")
        for d in (arb(".15"), arb(".35")):
            assert 0 < arb(".6")/(1-d) < 1 and 0 < arb(".1")/d < 1
            assert lo < d < hi
        with pytest.raises(ValueError, match="service contrast"):
            dial.recover(ref.pair, ref.stop(1), ref.stop(1), acb(1))
        with pytest.raises(ValueError, match="first tick"):
            dial.recover(ref.pair, acb(1), ref.stop(delay), delay)
        with pytest.raises(ValueError, match="Incompatible"):
            dial.Returns(acb(0), acb(".8"), acb(0)).limits()


def test_unresolved():
    data = dial.observations()
    with pytest.raises(ValueError, match="delay"):
        dial.calibrate(data["copied"], data["n"])
    with pytest.raises(ValueError, match="delay|orientation|contrast"):
        dial.calibrate([round(64*x/data["n"]) for x in data["reference"]], 64)
    with pytest.raises(ValueError, match="interval"):
        dial.infer(acb(1))
    with pytest.raises(ValueError, match="polar"):
        dial.infer(acb(-1))
    with pytest.raises(ValueError, match="frequencies"):
        dial.calibrate([0, 2, 3, 5], 4)
