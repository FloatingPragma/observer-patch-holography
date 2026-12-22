"""One charge, three distance templates and independent first-arrival forecasts."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.sparse.linalg import spsolve
from scipy.stats import beta

from model.executable_model import federation
from model.executable_model.carrier import Carrier
from ..charge_transfer import __main__ as charge
from ..comparison_green.__main__ import AGES
from ..comparison_green.instrument import occupation, schedule
from ..ranged_field.metrology import angle_chart, pulse, triangles, unit

HERE = Path(__file__).resolve().parent
SOURCE = 0
RACE_SHOTS = 2**30
WORK_SHOTS = 2**40
TRAJECTORIES = 128
TAIL = .005/(2*4096)


def binomial_band(hits, n):
    return [hits/n, float(beta.ppf(TAIL, hits, n-hits+1)) if hits else 0.0,
            float(beta.isf(TAIL, hits+1, n-hits)) if hits < n else 1.0]


def boundary(board, reference, attempts, menus):
    lap = board.laplacian()
    interior = np.delete(np.arange(board.n), (SOURCE, reference))
    hit = np.zeros(board.n)
    hit[SOURCE] = 1
    hit[interior] = spsolve(lap[interior][:, interior], -lap[interior, SOURCE].toarray().ravel())
    assert min(hit) >= 0 and max(hit) <= 1
    np.testing.assert_allclose((lap @ hit)[interior], 0, atol=1e-12)
    late = hit.copy()
    step = lap/(2*menus)
    for _ in range(attempts):
        late -= step @ late
    escape = float((step @ hit)[SOURCE])
    assert escape > 0
    return hit, late, escape


def ranges(board, origin, rng):
    # Relabel only for the root-zero pulse dispatcher. Export counts in native labels.
    labels = np.arange(board.n)
    labels[[SOURCE, origin]] = labels[[origin, SOURCE]]
    renamed = Carrier(board.name, board.n, labels[np.asarray(board.seams)])
    record, _ = pulse(renamed, rng)
    epochs = np.asarray(record["roundtrip_epochs"])[labels]
    tags = np.asarray(record["true_key_by_response_zero_one_erasure"])[labels]
    return epochs/2, {"roundtrip_epochs": epochs.tolist(),
                      "true_key_by_reply": tags.tolist(),
                      "cut_returns_erasures": record["cut_returns_erasures"]}


def witness(board, reference, groups, rng):
    loc = np.concatenate([rng.choice(group, size=TRAJECTORIES) for group in groups])
    total = np.zeros_like(loc)
    live = np.arange(len(loc))
    while live.size:
        sites = loc[live]
        loc[live] = board.table[sites, rng.integers(board.degree[sites])]
        total[live] += 1
        live = live[(loc[live] != SOURCE) & (loc[live] != reference)]
    return [{"source_first": int(np.count_nonzero(out == SOURCE)),
             "reference_first": int(np.count_nonzero(out == reference)),
             "total_jumps": int(ticks.sum())}
            for out, ticks in zip(loc.reshape(len(groups), -1),
                                  total.reshape(len(groups), -1), strict=True)]


def work(p, rng, connected=True):
    bank = {}
    result = [0., 0., 0.]
    for sign in (-1, 1):
        for initial in (-2, 2):
            if connected:
                bins, first = charge.work_curve(0, sign, initial)
                _, second = charge.work_curve(1, sign, initial)
                assert len(bins) == 2
                hits = int(rng.binomial(WORK_SHOTS, float(((1-p)*first+p*second)[1])))
                reading = charge.add([bins[0]]*3, charge.times(
                    binomial_band(hits, WORK_SHOTS), bins[1]-bins[0]))
                result = charge.add(result, charge.times(reading, sign*(1 if initial > 0 else -1)/16))
                counts = [WORK_SHOTS-hits, hits]
            else:
                bins, counts = [initial**2], [WORK_SHOTS]
                assert charge.balance.clock_effect(initial)[bins[0]] > 1 - 1e-12
            bank[f"{sign}/{initial}"] = {"E": list(bins), "counts": counts}
    return result, bank


def acquire():
    board = federation(2)
    angles = angle_chart(board, 2)
    centres = unit(triangles(2).sum(axis=1))
    reference = 12 * int(np.argmin(centres @ centres[0]))
    chart_s = np.linalg.norm(centres - centres[0], axis=1)
    chart_r = np.linalg.norm(centres - centres[reference//12], axis=1)
    band = np.maximum(1, np.ceil(12*angles/np.pi).astype(int))
    band[[0, reference//12]] = 0
    groups = {k: np.flatnonzero(np.repeat(band == k, 12)) for k in range(1, 13)}
    groups = {k: v for k, v in groups.items() if v.size}
    age = AGES[board.cells]
    matches = schedule(board)
    menus = len(matches)
    factor = age/(2*menus)
    early, late, escape = boundary(board, reference, age, menus)
    avg, _ = occupation(board, [SOURCE, reference], age, matches)
    exact = factor * (avg[:, 0] - avg[:, 1])
    np.testing.assert_allclose((early-late)/(2*menus*escape), exact, atol=1e-10, rtol=0)
    original_file = HERE.parent/"single_source_axes/records.json"
    old = json.loads(original_file.read_bytes())
    material = charge.sources()[0]["marked"]
    marked, host = (np.mean([charge.mark(stock) for stock in material[key]])
                    for key in ("word", "host"))
    output = []
    for lab, (seed, calibration) in enumerate(zip((2032081, 2032087), old["stations"], strict=True)):
        optical, boundary_rng, rotor = [np.random.default_rng(s) for s in
                                       np.random.SeedSequence(seed).spawn(3)]
        rs, range_s = ranges(board, SOURCE, optical)
        rr, range_r = ranges(board, reference, optical)
        trajectories = witness(board, reference, list(groups.values()), boundary_rng)
        counts = {k: [int(boundary_rng.binomial(RACE_SHOTS, float(p[ports].mean())))
                      for p in (early, late)] for k, ports in groups.items()}
        n_escape = int(boundary_rng.binomial(RACE_SHOTS, escape))
        esc = binomial_band(n_escape, RACE_SHOTS)
        q = calibration["source_charge"]["in_unit"]
        mechanical_unit = calibration["positive_unit"]["raw"]["work_odd"]

        def take(k):
            ports = groups[k]
            sample = avg[ports].mean(axis=0)
            forward, backward = [work(float(marked*sample[i]+host*sample[j]), rotor)
                                 for i, j in ((0, 1), (1, 0))]
            reading = charge.times(charge.ratio(charge.minus(forward[0], backward[0]),
                                               mechanical_unit), factor)
            return {"reading": reading, "energy": [forward[1], backward[1]]}

        templates = {}
        forecasts = {}
        for k, ports in groups.items():
            ds, dr = chart_s[ports//12], chart_r[ports//12]
            templates[k] = {"ambient_chord": float(np.mean(1/ds-1/dr)),
                            "sphere_log": float(np.mean(np.log(dr/ds))),
                            "relay_inverse": float(np.mean(1/rs[ports]-1/rr[ports]))}
            a, b = (binomial_band(x, RACE_SHOTS) for x in counts[k])
            forecasts[k] = {"first_arrival": charge.times(charge.product(q, charge.ratio(
                charge.minus(a, b), esc)), 1/(2*menus))}
        anchor = take(2)
        for k in groups:
            for name, value in templates[k].items():
                assert templates[2][name] > 0
                forecasts[k][name] = charge.times(anchor["reading"], value/templates[2][name])
        rows = {}
        for (k, ports), trajectory in zip(groups.items(), trajectories, strict=True):
            measured = anchor if k == 2 else take(k)
            q_exact = float((marked-host) * exact[ports].mean())
            bounds = measured["reading"][1:]
            assert bounds[0] <= q_exact <= bounds[1]
            assert abs(trajectory["source_first"]/TRAJECTORIES - early[ports].mean()) < .20
            checks = {}
            for name, prediction in forecasts[k].items():
                checks[name] = {"interval": prediction,
                                "overlap": bool(max(bounds[0], prediction[1])
                                                <= min(bounds[1], prediction[2]))}
            rows[k] = {"owners": len(ports)//12, "race_source_first": counts[k],
                       "race_trajectory": trajectory, "work": measured,
                       "templates": templates[k], "forecast": checks}
        _, cut = work(0, rotor, connected=False)
        output.append({"lab": lab, "seed": seed, "source_echo": range_s, "reference_echo": range_r,
                       "source_escape": n_escape, "held_bands": rows, "work_cut": cut})
    return {"source": SOURCE, "reference": reference, "age": age, "matchings": menus,
            "original_sha256": sha256(original_file.read_bytes()).hexdigest(),
            "anchor": 2, "empty_bands": sorted(set(range(1, 13)) - groups.keys()),
            "race_shots": RACE_SHOTS, "work_shots": WORK_SHOTS, "stations": output}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    receipt = HERE/"transfer.json"
    data = json.dumps(acquire(), separators=(",", ":"), allow_nan=False) + "\n"
    if parser.parse_args().write:
        receipt.write_text(data)
    elif data != receipt.read_text():
        raise SystemExit("The larger-board records differ")
