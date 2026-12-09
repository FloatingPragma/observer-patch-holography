"""A sharp read followed by a parked material source and a three-face pulse."""

from pathlib import Path
import argparse
import json
import math
import numpy as np

import sympy as sp

from ...row_26.tagged_mass_response.released_source import matched_rim as mr
from . import measure as six, pulse_spectrum as pulse

HERE = Path(__file__).resolve().parent


def acquire(archive=None):
    fixture = json.loads((six.HERE / "source.json").read_bytes())
    if archive is not None:
        assert six.archive_fixture(archive) == fixture
    nodes, edges, _ = mr.release.archive(
        None
        if archive is None
        else archive / fixture["release"] / "observations" / fixture["run"]
    )
    words, terms, _, _ = mr.release.chamber(edges)
    h = sum(terms, sp.zeros(len(words)))
    source = json.loads((mr.HERE / "matched-rim.json").read_bytes())
    assert (
        source["manifest_sha256"] == fixture["manifest_sha256"]
        and nodes == source["owners"]
    )
    classes = {}
    for i, (stock, _) in enumerate(words):
        classes.setdefault(
            (stock[:2], tuple(sorted(stock[2:4])), tuple(sorted(stock[4:]))), []
        ).append(i)
    groups = list(classes.values())
    assert [list(words[g[0]][0]) for g in groups] == source[
        "representative_stocks_per_orbit"
    ]
    selectors = sp.Matrix(
        len(words),
        len(groups),
        lambda i, j: sp.Rational(int(i in groups[j]), len(groups[j])),
    )
    diag, _, _ = mr.stationary_diagonals(h, selectors)
    assert set(nodes).isdisjoint((248, 251, 203, 200))
    actual = [(nodes[a], nodes[b]) for a, b in edges]
    traces = []
    for stock, flux in words:
        observed = {(a, b): v for a, b, v in fixture["electric"]}
        for (a, b), f in zip(actual, flux, strict=True):
            key = tuple(sorted((a, b)))
            assert key in observed
            observed[key] = int(f) if a < b else -int(f)
        if (stock, flux) == words[0]:
            assert [[a, b, v] for (a, b), v in observed.items()] == fixture["electric"]
        assigned = dict(fixture["stocks"])
        assigned.update({str(k): v for k, v in zip(nodes, stock)})
        trial = dict(
            fixture,
            electric=[[a, b, v] for (a, b), v in observed.items()],
            stocks=assigned,
        )
        records, normalized = pulse.readings(trial, False)
        ref = [sp.Rational(r[2]) for r in records]
        marked = [sp.Rational(r[3]) for r in records]
        trace = list(sp.Matrix(marked) - sp.Matrix(ref))
        if traces:
            assert traces[0]["impulse"] == trace
        traces.append(dict(blank=ref, impulse=trace))
    baseline = sp.Matrix([d["blank"] for d in traces]).T
    energy_diag = h.diagonal()
    sums = {}
    for key, spec in source["protocols"].items():
        signed = sp.Matrix(
            [
                sp.Rational(spec["arm_selectors"].get(str(i), "0"))
                for i in range(len(groups))
            ]
        )
        dp = diag * signed
        energy_before = (energy_diag * selectors * signed)[0]
        energy_after = (energy_diag * dp)[0]
        assert abs(float(energy_before) - spec["contrast_contact_units"]) < 1e-11
        raw = baseline * dp
        # Simulated independent local counts. Resolve the first differential mark of the prior mean test.
        k = next(i for i, x in enumerate(raw) if x)
        outputs = sorted(set(baseline.row(k)))
        gather = sp.Matrix(
            [[int(x == value) for x in baseline.row(k)] for value in outputs]
        )
        n = 2**20
        banks = []
        rng = np.random.default_rng(203248 if key == "single_holder" else 248203)
        for split in [
            signed.applyfunc(lambda x: max(x, 0)),
            signed.applyfunc(lambda x: max(-x, 0)),
        ]:
            probs = gather * diag * split
            assert sum(probs) == 1 and min(probs) >= 0
            bins = rng.multinomial(n, [float(x) for x in probs]).tolist()
            banks.append(bins)
        estimate = sum(int(a - b) * float(f) / n for a, b, f in zip(*banks, outputs))
        value_range = float(outputs[-1] - outputs[0])
        # Weighted Hoeffding on the difference of two independent bounded means.
        # Add a conservative independent finite dwell error allowance for both arms.
        err = value_range * (math.sqrt(math.log(200) / n) + 2 * math.sqrt(30) * 1e-8)
        assert estimate + err < 0 and abs(estimate - float(raw[k])) < err
        # All difference in initial *mean* seam flux is on the central contact.
        mean_source_flux = sp.Matrix([[w[1][k] for w in words] for k in range(5)]) * dp
        assert all(x == 0 for x in mean_source_flux[1:])

        # Sharp-read ensemble energies after projection, prior to pulse/holder switch.
        def show(x):
            return round(float(x), 12)

        sums[key] = dict(
            interior_contrast_before_sharp=show(energy_before),
            interior_contrast_after_sharp=show(energy_after),
            central_inward_signed_flux_contrast=show(mean_source_flux[0]),
            first_differential_mark_bank=dict(
                copies_per_arm=n,
                outcomes=list(map(str, outputs)),
                counts=banks,
                contrast=show(estimate),
                interval_99=[
                    show(estimate - err - 1e-10),
                    show(estimate + err + 1e-10),
                ],
            ),
            raw_flux_difference=[show(x) for x in raw],
            first_nonzero_mark=next((3 + i for i, x in enumerate(raw) if x), None),
            first_nonzero_relative_to_central_flux=next(
                (str(x / mean_source_flux[0]) for x in raw if x), None
            ),
        )
    return dict(
        release=fixture["release"],
        manifest_sha256=fixture["manifest_sha256"],
        sharp_words_checked=len(words),
        clock_epoch_receiver=3,
        common_marked_minus_blank=[str(x) for x in traces[0]["impulse"]],
        protocols=sums,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--archive", type=Path)
    if not __debug__:
        raise RuntimeError("The verifier uses assertions.")
    expected = json.loads((HERE / "matched-pilot.json").read_bytes())
    if acquire(cli.parse_args().archive) != expected:
        raise ValueError(
            "Source, baseline, marked signal or control differs from the receipt"
        )
    print(
        "Verified thirty sharp outcomes, two local flux contrasts and their common pulse response."
    )
