"""Reproduce the signed original receipt, or compare the installed NumPy sampler."""

import argparse
from collections import Counter
from hashlib import sha256
import json
import math
from struct import pack
from types import FunctionType, SimpleNamespace

import numpy as np

from .. import __main__ as acquisition
from .. import chart, verify

RECEIPT = "5effe9f00e0a906525e61c89048bacca24dadea8b35d8820416561630f91e2d6"
CHART = "96cff51786d33ffaf4c9f71fbd786212c34b97a3aec25a29d3c0c79503a79c9b"
PROBABILITIES = "24dda84c15e0b525afe5beb2ea5fb1981e25a8e62215f6b68641322b1f4b06d5"
HISTORICAL_DRAWS = "925011b5dee790a8bb743eb60b15f9513367c5bfbbacac364896469bd41d8e88"


class AcquisitionSampler:
    """The acquisition's one-vector multinomial, using NumPy's frozen binomial API."""

    def __init__(self, seed):
        self.bit_generator = np.random.PCG64(seed)
        self.random_state = np.random.RandomState(self.bit_generator)

    def multinomial(self, n, probabilities):
        probabilities = np.asarray(probabilities, dtype=float)
        n = int(n)
        if (probabilities.ndim != 1 or not len(probabilities) or n < 0
                or not np.isfinite(probabilities).all()
                or np.any((probabilities < 0) | (probabilities > 1))):
            raise ValueError("expected a finite one-dimensional probability vector and n >= 0")
        counts = np.zeros(len(probabilities), dtype=np.int64)
        remaining = 1.0
        tolerance = 64 * len(probabilities) * math.ulp(1.0)
        for j, mass in enumerate(probabilities[:-1]):
            if n == 0:
                break
            mass = float(mass)
            if mass == 0.0:
                continue  # The acquisition's Generator path drew no uniform here.
            conditional = mass / remaining
            if not 0 < conditional <= 1.0 + tolerance:
                raise ArithmeticError("conditional probability outside the archived numerical regime")
            # Sequential subtraction can put the final nonempty bin just above one.
            # Both the historical inversion and p=1 consume one uniform and assign all n.
            counts[j] = self.random_state.binomial(n, min(conditional, 1.0))
            n -= int(counts[j])
            remaining -= mass
        counts[-1] = n
        return counts


def with_sampler(function, factory):
    """Override only the entry function's np.random.default_rng constructor."""
    class NumpyView:
        random = SimpleNamespace(default_rng=factory)

        def __getattr__(self, name):
            return getattr(np, name)

    namespace = dict(function.__globals__, np=NumpyView())
    return FunctionType(function.__code__, namespace, function.__name__, function.__defaults__,
                        function.__closure__)()


class DrawTrace:
    def __init__(self):
        self.calls = 0
        self.probabilities = sha256()
        self.draws = sha256()

    def wrap(self, factory):
        def traced(seed):
            sampler = factory(seed)

            def multinomial(n, p):
                values = np.asarray(p, dtype="<f8")
                observed = sampler.multinomial(n, p)
                self.calls += 1
                self.probabilities.update(pack("<I", len(values)) + values.tobytes())
                self.draws.update(pack("<qI", n, len(values)) + values.tobytes()
                                  + np.asarray(observed, dtype="<i8").tobytes())
                return observed

            return SimpleNamespace(multinomial=multinomial)
        return traced


def differences(a, b, path=()):
    """List exact signed/current scalar differences, retaining the full JSON path."""
    if isinstance(a, dict):
        if a.keys() != b.keys():
            raise ValueError(f"changed keys at {path}")
        for key in a:
            yield from differences(a[key], b[key], (*path, key))
    elif isinstance(a, list):
        for j, (left, right) in enumerate(zip(a, b, strict=True)):
            yield from differences(left, right, (*path, j))
    elif type(a) is not type(b) or a != b:
        yield path, a, b


def replay(native=False, show_diff=False):
    reference = (acquisition.HERE / "results.json").read_bytes()
    chart_bytes = (acquisition.HERE / "chart.json").read_bytes()
    if sha256(reference).hexdigest() != RECEIPT or sha256(chart_bytes).hexdigest() != CHART:
        raise ValueError("signed acquisition or chart bytes differ")
    trace = DrawTrace()
    factory = np.random.default_rng if native else AcquisitionSampler
    fresh = acquisition.clean(with_sampler(acquisition.run, trace.wrap(factory)))
    generated = (json.dumps(fresh, indent=2, allow_nan=False) + "\n").encode()
    delta = list(differences(json.loads(reference), fresh))
    if trace.calls != 10436 or trace.probabilities.hexdigest() != PROBABILITIES:
        raise ValueError("instrument changed an input probability or call")
    if not native and (reference != generated or trace.draws.hexdigest() != HISTORICAL_DRAWS):
        raise ValueError("the historical integer draw stream did not reproduce")
    verify.check(fresh)
    signed_chart = chart.calculate()
    if signed_chart != json.loads(chart_bytes):
        raise ValueError("dependent signed clock chart changed")
    mass_bounds = {}
    for lab, reference_panel in signed_chart["labs"].items():
        winding_zero = fresh["labs"][lab]["board"]["8"]["readouts"]["coherent/0"]
        one_index = winding_zero["receiver_absolute_index"]["1"]
        upper = 1 + one_index["rung1_error_99"][1]
        factor = reference_panel["one_index_pc_per_source_rung"][0]
        mass_bounds[lab] = upper**2 - factor**2
        if mass_bounds[lab] >= 0:
            raise ValueError("the proposed common chart passed the fresh endpoint")
    if show_diff:
        print(json.dumps([{"path": p, "signed": a, "installed": b} for p, a, b in delta]))
    else:
        print(json.dumps({"numpy": np.__version__, "sampler": "installed" if native else "acquisition",
                          "receipt_sha256": sha256(generated).hexdigest(), "bytes": len(generated),
                          "probability_calls": trace.calls,
                          "probability_vector_sha256": trace.probabilities.hexdigest(),
                          "complete_draw_trace_sha256": trace.draws.hexdigest(),
                          "fresh_chart_mass_squared_upper": mass_bounds,
                          "changed_leaves": len(delta),
                          "changed_by_scalar_type": dict(Counter(type(a).__name__ for _, a, _ in delta))},
                         indent=2))
    return fresh


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--native", action="store_true", help="use the installed Generator.multinomial")
    parser.add_argument("--diff", action="store_true", help="print all signed/installed leaf differences")
    args = parser.parse_args()
    replay(args.native, args.diff)
