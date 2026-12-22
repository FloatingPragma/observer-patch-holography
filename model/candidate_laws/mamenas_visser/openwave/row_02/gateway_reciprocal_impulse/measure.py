"""Measure paired translation impulses on the full archived gateway release."""

import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ...clock_readout import signed_error
from ..gateway_exit_continuation import measure as release

HERE = Path(__file__).resolve().parent
GATEWAY = release.gateway
PHASE = release.phase
BINS = np.arange(-2, 3)
SIZE = len(BINS)
ORIGIN = SIZE // 2
SITES = np.arange(SIZE)
ANALYZER = np.exp(-2j * np.pi * np.outer(BINS, SITES) / SIZE) / np.sqrt(SIZE)
PASS = np.abs(BINS) <= 1
APERTURE = ANALYZER.conj().T @ (PASS[:, None] * ANALYZER)
SUPPORT = np.ones(SIZE) / np.sqrt(SIZE)
SEEDS = (225131, 225173)
SHOTS = 2**26
FAMILY = 2**20
TOL = 2e-12
SETTINGS = (
    ("raw_zero", 0, 0, False, False, False),
    ("raw_plus", 1, -1, False, False, False),
    ("raw_minus", -1, 1, False, False, False),
    ("guard_zero", 0, 0, True, False, False),
    ("guard_plus", 1, -1, True, False, False),
    ("guard_minus", -1, 1, True, False, False),
    ("material_only", 1, 0, True, False, False),
    ("copied_zero", 0, 0, False, True, False),
    ("copied_guard", 0, 0, True, True, False),
    ("position_zero", 0, 0, True, False, True),
    ("position_plus", 1, -1, True, False, True),
    ("position_minus", -1, 1, True, False, True),
)


def instrument(pair, material_kick, support_kick, guard, copy, read_site):
    """Route the two actual blocks through the chart without reading either internal record."""
    material = np.zeros((SIZE, 3, 3), complex)
    material[0] = pair[release.MARK]
    material[1] = pair[release.CLEAR].T
    if copy:
        branches = [np.zeros_like(material) for _ in range(2)]
        for site, branch in enumerate(branches):
            branch[site] = material[site]
    else:
        branches = [material]
    reader = np.eye(SIZE) if read_site else ANALYZER
    kicked_support = SUPPORT * np.exp(2j * np.pi * support_kick * SITES / SIZE)
    support_rate = np.abs(reader @ kicked_support)**2
    rates = np.zeros(SIZE)
    for branch in branches:
        admitted = np.einsum("xy,yij->xij", APERTURE, branch) if guard else branch
        phased = np.exp(2j * np.pi * material_kick * SITES / SIZE)[:, None, None] * admitted
        outcomes = np.einsum("kx,xij->kij", reader, phased)
        rates += np.sum(np.abs(outcomes)**2, axis=(1, 2))
    joint = np.outer(rates, support_rate)
    mass = np.vdot(pair, pair).real
    refused = max(0., mass - joint.sum()) if guard else 0.
    np.testing.assert_allclose(joint.sum() + refused, mass, atol=TOL, rtol=0)
    return refused, joint


def laws(setup, host, edge, launch):
    u, v, blank, _, first, _, hops, _ = setup
    banks = {label: [] for label, *_ in SETTINGS}
    history = []
    outside = False
    for event, missed, mark, _ in GATEWAY.transport_branches(u, v, blank, launch, first, hops, "retained"):
        history.append(event)
        if mark is None:
            for values in banks.values():
                values.append(np.r_[missed, 0., np.zeros(SIZE**2)])
            continue
        pair, fringe = release.after_exit(mark, host, edge, 1j)
        mass = np.vdot(pair, pair).real
        base = (mass + fringe.imag * np.cos(2 * np.pi * BINS / SIZE)) / SIZE
        for label, a, b, guard, copy, read_site in SETTINGS:
            refused, joint = instrument(pair, a, b, guard, copy, read_site)
            if not read_site:
                expected = np.ones(SIZE) * mass / SIZE if copy else base
                expected = expected * PASS if guard else expected
                expected_joint = np.zeros_like(joint)
                expected_joint[:, ORIGIN+b] = np.roll(expected, a)
                np.testing.assert_allclose(joint, expected_joint, atol=TOL, rtol=0)
                outside |= label == "raw_plus" and joint[0, ORIGIN+b] > TOL
            elif label != "position_zero":
                np.testing.assert_allclose(joint.ravel(), banks["position_zero"][-1][2:], atol=TOL, rtol=0)
            banks[label].append(np.r_[0., refused, joint.ravel()])
    for label, values in banks.items():
        banks[label] = np.asarray(values)
        np.testing.assert_allclose(banks[label].sum(), 1, atol=TOL, rtol=0)
    assert outside
    return history, banks


def count(rng, bank):
    rates = np.maximum(bank, 0)
    rates[rates < 1e-22] = 0.
    return rng.multinomial(SHOTS, (rates / rates.sum()).ravel()).reshape(bank.shape)


def calibrate(rng):
    # The phase references are prepared independently of the analyzer matrices.
    cycles = SITES / SIZE
    references = {int(k): np.array([complex(np.cos(2*np.pi*k*x), np.sin(2*np.pi*k*x))
                                    for x in cycles]) / np.sqrt(SIZE) for k in BINS}
    records = {}
    for channel in ("material", "support"):
        records[channel] = {}
        for k, reference in references.items():
            counts = count(rng, np.abs(ANALYZER @ reference)**2)
            assert counts[k+ORIGIN] == SHOTS
            records[channel][k] = counts.tolist()
    for a in (-1, 0, 1):
        _, joint = instrument(reference_pair(), a, -a, False, False, False)
        actual = count(rng, joint)
        assert actual[:, ORIGIN-a].sum() == SHOTS
        records[f"zero_support_kick_{a}"] = actual.sum(axis=0).tolist()
    return records


def reference_pair():
    pair = np.zeros((6, 6))
    pair[3, 0] = 1
    return pair


def proportions(row):
    bins = row[:, 2:].sum(axis=0).reshape(SIZE, SIZE)
    return bins / bins.sum(), signed_error(int(bins.sum()), FAMILY)/2


def certify(rng, banks, earlier):
    records = {label: count(rng, law) for label, law in banks.items()}
    paired = {label: proportions(rows) for label, rows in records.items()}
    raw, raw_radius = paired["raw_zero"]
    profile = (1 + earlier["mean"] * np.cos(2*np.pi*BINS/SIZE))/SIZE
    radius = raw_radius + earlier["radius_99"]/SIZE
    profile_error = float(np.max(np.abs(raw[:, ORIGIN] - profile)))
    assert profile_error <= radius
    for label, a, b, guard, copy, read_site in SETTINGS:
        observed, error = paired[label]
        if read_site:
            baseline, base_error = paired["position_zero"]
            assert np.max(np.abs(observed - baseline)) <= error + base_error
            continue
        if copy:
            spectrum = PASS / PASS.sum() if guard else np.ones(SIZE) / SIZE
            assert np.max(np.abs(observed[:, ORIGIN] - spectrum)) <= error
        else:
            baseline, base_error = paired["guard_zero" if guard else "raw_zero"]
            expected = np.roll(baseline, (a, b), axis=(0, 1))
            assert np.max(np.abs(observed - expected)) <= error + base_error
        assert not np.any(np.delete(records[label][:, 2:].reshape(-1, SIZE, SIZE), ORIGIN+b, axis=2))
        if guard:
            admitted_bins = np.roll(PASS, a)
            assert np.all(BINS[admitted_bins] - a >= -1) and np.all(BINS[admitted_bins] - a <= 1)
            assert not np.any(observed[~admitted_bins])
    guard = records["guard_zero"].sum(axis=0)
    admit = int(guard[2:].sum())
    enrolled = int(guard[1]) + admit
    wrap = min(paired["raw_plus"][0][0, ORIGIN-1] - paired["raw_plus"][1],
               paired["raw_minus"][0][-1, ORIGIN+1] - paired["raw_minus"][1])
    assert wrap > 0.
    return {label: rows.tolist() for label, rows in records.items()}, profile_error, admit/enrolled, wrap


def run():
    source = gzip.decompress((PHASE.DONOR_PACKAGE / "sources.json.gz").read_bytes())
    route_file = (GATEWAY.HERE / "gateway_sources.json.gz").read_bytes()
    previous_file = (release.HERE / "records.json.gz").read_bytes()
    previous = json.loads(gzip.decompress(previous_file))
    selected_exit_file = (release.exit_fringe.HERE / "records.json.gz").read_bytes()
    selected_exits = json.loads(gzip.decompress(selected_exit_file))
    assert sha256(source).hexdigest() == PHASE.EXCERPT
    assert sha256(route_file).hexdigest() == previous["gateway_excerpts_sha256"]
    assert sha256(selected_exit_file).hexdigest() == previous["earlier_exit_sha256"]
    routes = {tuple(row["source"]): row for row in json.loads(gzip.decompress(route_file))["routes"]}
    receipts = {tuple(row["source"]): row for row in previous["donors"]}
    exits = {tuple(row["source"]): row for row in selected_exits["donors"]}
    stations = [np.random.default_rng(seed) for seed in SEEDS]
    standards = [calibrate(rng) for rng in stations]
    rows = []
    stats = []
    for level, windows in json.loads(source)["levels"].items():
        for window in windows:
            for donor in window["donors"]:
                port = GATEWAY.recoil.sphere.clock.rest.sphere.first_word(donor).index(1)
                key = (level, donor["cell"], port)
                receipt = receipts[key]
                if "refusal" in receipt:
                    rows.append({"source": key, "refusal": receipt["refusal"]})
                    continue
                route = routes[key]
                edge = tuple(receipt["exit_seam"])
                clear = GATEWAY.material(route["peer_excerpt"], exits[key]["exit_port"], 0)
                setup = GATEWAY.route_setup(donor, route)
                result = {"source": key, "exit_seam": edge, "history": receipt["history"], "launch": []}
                for launch, angle in enumerate((1j, -1j)):
                    history, banks = laws(setup, clear, edge, angle)
                    assert json.loads(json.dumps(history)) == receipt["history"]
                    result["launch"].append([])
                    for station, rng in enumerate(stations):
                        earlier = receipt["stations"][station]["settings"]["positive"][launch]
                        counts, residual, admitted, wrap = certify(rng, banks, earlier)
                        result["launch"][-1].append(counts)
                        stats.append((residual, admitted, wrap))
                rows.append(result)
    assert len(rows) == 240
    assert len(stats) == 197 * 2 * len(stations)
    assert len(stats) * (SIZE**2 * len(SETTINGS) + 6) + len(stations)*100 <= FAMILY
    residuals, admissions, wraps = np.asarray(stats).T
    summary = {"donors": len(rows), "eligible": len(stats)//(2*len(stations)),
               "readout_banks": len(stats)*len(SETTINGS),
               "max_raw_profile_residual": float(residuals.max()),
               "observed_guard_fraction": [float(admissions.min()), float(admissions.max())],
               "min_unguarded_wrap_lower_99": float(wraps.min())}
    return {"formation_excerpt_sha256": PHASE.EXCERPT, "gateway_sha256": sha256(route_file).hexdigest(),
            "earlier_sha256": sha256(previous_file).hexdigest(),
            "design_sha256": sha256((HERE/"DESIGN.md").read_bytes()).hexdigest(),
            "original_starts_per_bank": SHOTS, "seeds": SEEDS, "standards": standards,
            "summary": summary, "donors": rows}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    result = run()
    data = GATEWAY.held.encoded(result)
    path = HERE / "records.json.gz"
    if parser.parse_args().write:
        with path.open("xb") as stream:
            stream.write(gzip.compress(data, mtime=0))
    elif gzip.decompress(path.read_bytes()) != data:
        raise SystemExit("Gateway reciprocal-impulse records differ")
    print(json.dumps(result["summary"], indent=2))


if __name__ == "__main__":
    main()
