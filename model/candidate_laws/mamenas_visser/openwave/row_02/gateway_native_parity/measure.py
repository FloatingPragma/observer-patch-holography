"""Read charge translation bins and calibrated rungs after booking the exit seam."""

import argparse
import gzip
from hashlib import sha256
import json
from math import sqrt
from pathlib import Path

import numpy as np

from ...clock_readout import signed_error
from ...row_21.radar_frames.rail import pass_word
from ..gateway_optical import source as stock
from ..gateway_reciprocal_impulse import measure as chart

HERE = Path(__file__).resolve().parent
EXITS = stock.exit_fringe
RELEASE = stock.continuation
GATEWAY = stock.gateway
SEEDS = (226133, 226159)
SHOTS = chart.SHOTS
FAMILY = 2**21
VISIBILITY = .6
SIGNS = (1, -1)
KICKS = (0, 1, -1)
ARMS = ("hold", "sharp", "repeat", "copy", "weak")
SETTINGS = tuple((arm, k) for arm in ARMS for k in KICKS)
LABELS = ("loss", "held", "+", "-", "++", "+-", "-+", "--")
TOL = 2e-12
ODD = np.sin(2*np.pi*chart.BINS/chart.SIZE)
EVEN = np.cos(2*np.pi*chart.BINS/chart.SIZE)


def signed_offer(pair, edge, sign_index, visibility):
    sign = SIGNS[sign_index]
    upper = sqrt((1+visibility)/2)
    lower = sqrt((1-visibility)/2)
    combined = ((upper+lower)*pair + sign*(upper-lower)*pair.T)/2
    turn = RELEASE.full_turn(edge, "+" if sign == 1 else "-")
    return turn @ combined @ turn.T


def read_bins(pair, modes):
    rails = stock.to_rails(pair, modes)
    detector = np.einsum("kp,rpc->krc", chart.ANALYZER[:, :2], rails)
    return np.sum(abs(detector)**2, axis=-1)


def released_law(pair, edge, modes, arm, kick):
    phased = pair.copy()
    phased[RELEASE.CLEAR] *= np.exp(2j*np.pi*kick/chart.SIZE)
    hold = read_bins(phased, modes)
    dist = np.zeros((len(LABELS), chart.SIZE, 3))
    if arm == "hold":
        dist[1] = hold
        return dist
    copied = RELEASE.path_blocks(phased, arm == "copy")
    vis = VISIBILITY if arm == "weak" else 1.
    for _, wave in copied:
        for sign_index, sign in enumerate(SIGNS):
            post = signed_offer(wave, edge, sign_index, vis)
            if arm == "repeat":
                for second in range(2):
                    result = signed_offer(post, edge, second, 1.)
                    dist[4+2*sign_index+second] += read_bins(result, modes)
            else:
                probs = read_bins(post, modes)
                dist[2+sign_index] += probs
                if arm == "sharp":
                    np.testing.assert_allclose(post.T, sign*post, atol=TOL, rtol=0)
    np.testing.assert_allclose(dist.sum(axis=(0, 1)), hold.sum(axis=0), atol=TOL, rtol=0)
    if arm == "weak":
        np.testing.assert_allclose(ODD @ dist.sum(axis=0), .8 * (ODD @ hold), atol=TOL, rtol=0)
    else:
        # Each selected parity and each rung separately predicts every held bin.
        indices = (4, 7) if arm == "repeat" else (2, 3)
        for index, sign in zip(indices, SIGNS, strict=True):
            rate = dist[index].sum(axis=0)
            forecast = (1 + sign*EVEN[:, None])*rate / chart.SIZE
            np.testing.assert_allclose(dist[index], forecast, atol=TOL, rtol=0)
        if arm == "repeat":
            np.testing.assert_allclose(dist[[5, 6]], 0., atol=TOL, rtol=0)
    return dist


def load(bundle):
    modes, _ = EXITS.clock_frame(bundle["seam"])
    settings = []
    for rails, losses in zip(bundle["launches"], bundle["misses"], strict=True):
        laws = {key: [] for key in SETTINGS}
        for event, encoded, loss in zip(bundle["history"], rails, losses, strict=True):
            wave = stock.from_rails(encoded, modes)
            for (arm, kick), rows in laws.items():
                if event[-1] == "arrival":
                    law = released_law(wave, bundle["seam"], modes, arm, kick)
                else:
                    law = np.zeros((len(LABELS), chart.SIZE, 3))
                    law[0, 0, 0] = loss
                rows.append(law)
        settings.append({key: np.asarray(rows) for key, rows in laws.items()})
    return settings


def rod(rng, ports):
    result = []
    for start, finish in (ports, ports[::-1]):
        for cut in (False, True):
            challenge, key = rng.integers(0, 2, size=(2, 32))
            message = challenge.copy()
            valid = np.ones(len(challenge), bool)
            out = pass_word(message, valid, (0, 1), rng, cut=cut, raw=True)
            message ^= key
            back = pass_word(message, valid, (1, 0), rng, cut=cut, raw=True)
            tags = np.where(valid, message ^ challenge, 2)
            assert (not valid.any() if cut else valid.any() and np.array_equal(tags[valid], key[valid]))
            result.append({"ports": [start, finish], "epochs": [0, 1, 2], "cut": cut,
                           "key_by_reply": np.bincount((3*key+tags), minlength=6).reshape(2, 3).tolist(),
                           "out_and_back": [out, back]})
    return result


def calibrate(rng):
    left = np.zeros((6, 6))
    left[3, 0] = 1/sqrt(2)
    refs = {}
    for parity in SIGNS:
        pair = left + parity*left.T
        rates = [np.vdot(out, out).real for j in range(2)
                 for out in (signed_offer(pair, (0, 1), j, VISIBILITY),)]
        counts = chart.count(rng, np.array(rates))
        error = signed_error(SHOTS, FAMILY)
        assert abs((counts[0]-counts[1])/SHOTS - parity*VISIBILITY) <= error
        refs[parity] = counts.tolist()
    return refs


def visibility_factors(standards):
    means = [parity * (counts[0]-counts[1])/SHOTS for parity, counts in standards.items()]
    radius = signed_error(SHOTS, FAMILY)
    low, high = max(means)-radius, min(means)+radius
    assert 0 < low <= VISIBILITY <= high < 1
    return sqrt(1-high**2), sqrt(1-low**2)


def observe(rng, laws, factors):
    records = {}
    readings = {}
    for (arm, kick), law in laws.items():
        np.testing.assert_allclose(law.sum(), 1., atol=TOL, rtol=0)
        counts = chart.count(rng, law)
        flat = counts.ravel()
        filled = np.flatnonzero(flat)
        records[f"{arm}_{kick}"] = np.column_stack((filled, flat[filled])).tolist()
        final = counts[:, 1:].sum(axis=0)
        n = int(final.sum())
        assert n > 0
        r = signed_error(n, FAMILY)
        distribution = final.sum(axis=0)/n
        signed = float(ODD @ distribution.sum(axis=-1))
        late = 0.
        if arm in ("sharp", "repeat", "copy"):
            parity_set = (3, 6) if arm == "repeat" else (1, 2)
            for index, sign in zip(parity_set, SIGNS, strict=True):
                tagged = final[index]
                seen = int(tagged.sum())
                tagged_r = signed_error(seen, FAMILY)
                diff = float(ODD @ tagged.sum(axis=-1)/seen)
                assert abs(diff) <= tagged_r
                late = max(late, abs(diff) + tagged_r)
                forecast = (1+sign*EVEN[:, None])*tagged.sum(axis=0)/chart.SIZE
                assert np.max(abs(tagged - forecast)/seen) <= tagged_r
        if arm == "repeat":
            assert not final[[4, 5]].any()
        readings[arm, kick] = (signed, r, late, int(final[1].sum())/n, distribution.sum(axis=0))

    even_response, held, weak_drift, late, rung = 1., 1., 0., 0., 0.
    zero_sign = readings["sharp", 0]
    assert abs(readings["hold", 0][0]) <= readings["hold", 0][1]
    for kick in (1, -1):
        before, passive_error, *_ = readings["hold", kick]
        control, weak_error, *_ = readings["weak", kick]
        assert kick*before - passive_error > .43
        assert abs(control - .8*before) <= weak_error+.8*passive_error
        weak_low = factors[0]*(kick*before-passive_error)
        weak_high = factors[1]*(kick*before+passive_error)
        assert weak_low <= kick*control + weak_error and kick*control - weak_error <= weak_high
        assert abs(control) - weak_error > .34
        weak_drift = max(weak_drift, abs(control-.8*before))
        held = min(held, kick*before-passive_error)
        seen = readings["sharp", kick]
        even_response = min(even_response, zero_sign[3]-seen[3]-(zero_sign[1]+seen[1])/2)
        flipped = readings["sharp", -kick]
        assert abs(seen[3]-flipped[3]) <= (seen[1]+flipped[1])/2
    assert even_response > .30
    for arm, kick in SETTINGS:
        _, radius, terminal, plus, clock = readings[arm, kick]
        zero_clock = readings["hold", 0]
        delta = float(np.max(abs(clock-zero_clock[4])))
        tolerance = (radius+zero_clock[1])/2
        assert delta <= tolerance
        rung = max(rung, delta+tolerance)
        if arm == "copy":
            assert abs(plus-.5) <= radius/2
        late = max(late, terminal)
    return records, (held, even_response, late, weak_drift, rung)


def run():
    formation = gzip.decompress((stock.phase.DONOR_PACKAGE/"sources.json.gz").read_bytes())
    route_file = (GATEWAY.HERE/"gateway_sources.json.gz").read_bytes()
    exit_file = (EXITS.HERE/"records.json.gz").read_bytes()
    reference_file = (chart.HERE/"records.json.gz").read_bytes()
    ledger = json.loads(gzip.decompress(exit_file))
    routes = {tuple(row["source"]): row for row in json.loads(gzip.decompress(route_file))["routes"]}
    reference = json.loads(gzip.decompress(reference_file))
    assert sha256(formation).hexdigest() == stock.phase.EXCERPT == reference["formation_excerpt_sha256"]
    assert sha256(route_file).hexdigest() == ledger["routes_sha256"] == reference["gateway_sha256"]
    receivers = {tuple(row["source"]): row for row in reference["donors"]}
    donors = {(level, donor["cell"]): donor for level, windows in json.loads(formation)["levels"].items()
              for window in windows for donor in window["donors"]}
    labs = [np.random.default_rng(seed) for seed in SEEDS]
    standards = [calibrate(rng) for rng in labs]
    factors = [visibility_factors(rows) for rows in standards]
    packets = []
    statistics = []
    for row in ledger["donors"]:
        key = tuple(row["source"])
        if "refusal" in row:
            assert row["refusal"] == receivers[key]["refusal"]
            packets.append({"source": key, "refusal": row["refusal"]})
            continue
        donor = donors[key[:2]]
        route = routes[key]
        gate = route["gates"][route["selected_slot"]]
        ports = (gate["peer_port"], row["exit_port"])
        bundle = stock.load_donor(donor, route, row)
        assert list(bundle["seam"]) == receivers[key]["exit_seam"]
        settings = load(bundle)
        packet = {"source": key, "ports": ports, "history": bundle["history"], "stations": []}
        for station, rng in enumerate(labs):
            edge_key = "/".join(map(str, bundle["seam"]))
            clock = EXITS.local_gap(ledger["clock_calibrations"][station][edge_key])
            assert clock[0] <= bundle["gap"] <= clock[1]
            instrument = {"radar": rod(rng, ports), "clock_interval_rad_per_turn": clock, "launches": []}
            for laws in settings:
                bank, bounds = observe(rng, laws, factors[station])
                instrument["launches"].append(bank)
                statistics.append(bounds)
            packet["stations"].append(instrument)
        packets.append(packet)
    assert len(packets) == 240 and len(statistics) == 197*2*2
    assert len(statistics)*len(SETTINGS)*40 + len(labs)*2 <= FAMILY
    held, even, late, drift, rung = np.asarray(statistics).T
    summary = {"eligible": len(statistics)//4, "total": len(packets),
               "min_held_direction_lower_99": float(held.min()),
               "min_even_bright_loss_lower_99": float(even.min()),
               "max_sharp_signed_upper_99": float(late.max()),
               "max_weak_visibility_residual": float(drift.max()),
               "max_clock_rung_change_upper_99": float(rung.max())}
    return {"formation_excerpt_sha256": stock.phase.EXCERPT, "gateway_sha256": sha256(route_file).hexdigest(),
            "exit_sha256": sha256(exit_file).hexdigest(), "impulse_sha256": sha256(reference_file).hexdigest(),
            "design_sha256": sha256((HERE/"DESIGN.md").read_bytes()).hexdigest(),
            "seeds": SEEDS, "shots_per_bank": SHOTS, "labels": LABELS,
            "count_axes": ["gateway_history", "native_sign_history", "chart_bin", "marked_rung"],
            "calibration": standards, "summary": summary, "donors": packets}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run()
    raw = GATEWAY.held.encoded(result)
    path = HERE/"records.json.gz"
    if args.write:
        with path.open("xb") as file:
            file.write(gzip.compress(raw, mtime=0))
    elif gzip.decompress(path.read_bytes()) != raw:
        raise SystemExit("Gateway native parity records differ")
    print(json.dumps(result["summary"], indent=2))


if __name__ == "__main__":
    main()
