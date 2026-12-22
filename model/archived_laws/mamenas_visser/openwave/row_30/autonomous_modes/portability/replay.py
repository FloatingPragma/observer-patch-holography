"""Replay the original autonomous-mode acquisition or compare the installed sampler."""

import argparse
from hashlib import sha256
import json
import math
from pathlib import Path
from struct import pack
import sys
from tempfile import TemporaryDirectory
from types import FunctionType, SimpleNamespace
from unittest.mock import patch

import numpy as np

from .. import __main__ as primary

RECEIPT = "c1e54c30125af6b6b4479efc8d04855d5429a35e1fa0ee5ecc4e2afd5d79f6be"
PROBABILITIES = "a624408a31e37b86417ebeeb48c47a93dbd6e99683121d4c1ef9707ae129d23a"
COUNTS = "bc33f4f646e8c1733d04579c9328212a04a566aefe77acbdce7f1a6499061677"


class AcquisitionSampler:
    """Historical scalar binomials on the same seeded PCG64 stream."""

    def __init__(self, seed):
        self.stream = np.random.RandomState(np.random.PCG64(seed))

    def binomial(self, n, p):
        if np.ndim(n) == 0:
            return self.stream.binomial(n, p) if n and p else 0
        n = np.asarray(n)
        out = np.zeros_like(n)
        active = n > 0
        if p:
            out[active] = self.stream.binomial(n[active], p)
        return out

    def multinomial(self, n, probabilities):
        counts = np.zeros(len(probabilities), dtype=np.int64)
        remainder = 1.0
        tolerance = 64 * len(counts) * math.ulp(1.0)
        for i, mass in enumerate(probabilities[:-1]):
            if n == 0:
                break
            if mass == 0:
                continue
            if mass > remainder:
                # Subtracting a long sparse vector can round the last positive
                # remainder just below its mass. That occupied bin gets every trial.
                if (remainder <= 0 or mass - remainder > tolerance
                        or np.sum(probabilities[i + 1:]) > tolerance):
                    raise ValueError("unresolved tail in a retained histogram")
            counts[i] = self.stream.binomial(n, min(float(mass) / remainder, 1.0))
            n -= int(counts[i])
            remainder -= float(mass)
        counts[-1] = n
        return counts


def with_globals(function, **bindings):
    return FunctionType(function.__code__, function.__globals__ | bindings, function.__name__,
                        function.__defaults__, function.__closure__)


def retained_reader(factory, observed_inputs):
    """Substitute the six retained record streams in a local copy of the runner."""
    def recorded(seed):
        if seed[-1] != 3:
            return np.random.default_rng(seed)
        sampler = factory(seed)

        def multinomial(n, weights):
            values = np.asarray(weights, dtype="<f8")
            observed_inputs.update(pack("<qI", n, len(values)) + values.tobytes())
            return sampler.multinomial(n, weights)

        return SimpleNamespace(multinomial=multinomial, binomial=sampler.binomial)

    class NumpyView:
        random = SimpleNamespace(default_rng=recorded)

        def __getattr__(self, name):
            return getattr(np, name)

    return with_globals(primary.retained, np=NumpyView())


def check_histograms(receipt):
    digest = sha256()
    banks = elements = 0
    for seed in primary.SEEDS:
        for cells in (20, 80, 320):
            modes = receipt["labs"][str(seed)]["boards"][str(cells)]["retained"]
            for q in primary.MODES:
                for t in (0, 1, 2):
                    axes = modes[str(q)]["signed_histories"][str(t)]
                    for axis, bank in axes.items():
                        both_plus = np.asarray(bank["all_plus_then_signed"], dtype="<u4")
                        first = [primary.unpack(bank[key]) for key in
                                 ("any_first_minus_then_plus", "any_first_minus_then_minus")]
                        totals = [int(x.sum()) + int(y) for x, y in zip(first, both_plus, strict=True)]
                        if (sum(totals) != primary.SHOTS or totals != bank["signed_all_starts"]
                                or sum(totals) - int(both_plus.sum()) != bank["first_minus_total"]):
                            raise ValueError(f"original-start accounting failed at {seed}/{cells}/{q}/{t}/{axis}")
                        digest.update(f"{seed}/{cells}/{q}/{t}/{axis}\n".encode())
                        for values in (both_plus, *first):
                            digest.update(pack("<I", len(values)) + values.tobytes())
                        banks += 1
                        elements += sum(map(len, first))
    if (banks, elements) != (144, 2903040):
        raise ValueError("retained detector census changed")
    return {"retained_banks": banks, "first_minus_count_bins": elements,
            "retained_counts_sha256": digest.hexdigest()}


def replay(native=False):
    signed = (primary.HERE / "results.json").read_bytes()
    if sha256(signed).hexdigest() != RECEIPT:
        raise ValueError("signed receipt changed")
    inputs = sha256()
    factory = np.random.default_rng if native else AcquisitionSampler
    run = with_globals(primary.run, retained=retained_reader(factory, inputs))
    # Use the acquisition's own serializer and never open the signed file for writing.
    with TemporaryDirectory() as tmp, patch.object(sys, "argv", ["replay", "--write"]):
        temp = Path(tmp)
        primary.run_cli(temp / "__main__.py", run)
        generated = (temp / "results.json").read_bytes()
    fresh = json.loads(generated)
    checks = check_histograms(fresh)
    if inputs.hexdigest() != PROBABILITIES:
        raise ValueError("retained detector probability vectors changed")
    if not native and (generated != signed or checks["retained_counts_sha256"] != COUNTS):
        raise ValueError("a signed detector count or receipt byte failed to reproduce")
    s = fresh["summary"]
    outcomes = [s[k] for k in ("moving_matched_to_rest", "moving_comparisons",
                               "changed_translation_resolved", "retained_moving_recurrences_rejected",
                               "retained_moving_tests")]
    if outcomes != [72, 72, 69, 18, 18]:
        raise ValueError(f"changed registered outcomes: {outcomes}")
    return {"numpy": np.__version__, "retained_sampler": "installed" if native else "acquisition",
            "receipt_sha256": sha256(generated).hexdigest(), "bytes": len(generated),
            "signed_bytes_match": generated == signed, "probability_vectors_sha256": inputs.hexdigest(),
            **checks, "summary": s}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--check", action="store_true", help="require every signed byte (default)")
    mode.add_argument("--native", action="store_true", help="compare the installed NumPy sampler")
    print(json.dumps(replay(parser.parse_args().native), indent=2))
