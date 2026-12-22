"""Acquire regional boundary comparison channels and independent material spectroscopy."""

import argparse
import hashlib
import json
import math
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import brentq
from scipy.stats import binom
from mpmath import iv

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "interior_balance"))
import relay  # noqa: E402

G = 1 / 4096
OFFERS = 2**22
CUT = math.ceil(5 * OFFERS * G / 6)
CAL = 2**47
HISTORY = 2**32
BLOCKS = 2**24
LABELS = 2**28
ELL = math.log(2 * 65536 / 0.01)


def binary(p):
    if p <= 0 or p >= 1:
        return 0.0
    return -p * math.log(p) - (1 - p) * math.log1p(-p)


def hprime(p):
    return math.log((1 - p) / p)


def binary_mi(q):
    return binary(sum(q) / len(q)) - sum(binary(x) for x in q) / len(q)


def radius(k, n):
    return math.sqrt(2 * min(k / n, 1 - k / n) * ELL / n) + 4 * ELL / n


def mi_estimate(k, n):
    q = [x / n for x in k]
    r = [radius(x, n) for x in k]
    lo = [max(1e-100, a - b) for a, b in zip(q, r)]
    hi = [min(1 - 1e-14, a + b) for a, b in zip(q, r)]
    meanlo = np.mean(lo)
    meanhi = np.mean(hi)
    width = sum(
        w * max(abs(hprime(m) - hprime(z)) for m in (meanlo, meanhi) for z in (a, b))
        for w, a, b in zip(r, lo, hi)
    ) / len(k)
    return binary_mi(q), float(width)


def entropy(p):
    return -sum(x * math.log(x) for x in p if x > 0)


def entropy_bounds(counts, structural=()):
    observed = np.asarray(counts) / sum(counts)
    used = [q for j, q in enumerate(observed) if j not in structural]
    assert len(used) >= 2 and all(q > 0 for q in used)
    r = math.sqrt(ELL / (2 * sum(counts)))
    return entropy(used), len(used) * r * math.log(max(used) / min(used)) / 2 + len(
        used
    ) * r * r / min(used)


def kl(p, q):
    return p * math.log(p / q) + (1 - p) * math.log((1 - p) / (1 - q))


def ordinary_single_offer_price(ordinary, routing):
    # Measured odds at the calibration pole and six separately measured
    # transmission gains are the only inputs to this price interval.
    six = ordinary["source_counts"][0]["six"]
    first = sum(six[:3])
    shape = first / sum(six)
    width = radius(first, sum(six))
    s = iv.mpf([shape - width, shape + width])
    probs = []
    slopes = []
    for j, site in enumerate(routing["calibration"][0]):
        k = sum(site["calibration_words"][1::2])
        low = k / CAL - radius(k, CAL)
        high = k / CAL + radius(k, CAL)
        gain = site["retain"] * iv.mpf([low, high])
        p = (s if j < 3 else 1 - s) / 3
        probs.append(gain * (1 - p))
        slopes.append((-gain if j < 3 else gain) / 3)

    def derivative_h(p):
        return iv.ln((1 - p) / p)

    mean = sum(probs) / 6
    deriv = (
        sum((derivative_h(mean) - derivative_h(q)) * dq for q, dq in zip(probs, slopes))
        / 6
    )
    price = -derivative_h(s) / deriv
    assert price > 0
    return [
        math.nextafter(float(price.a), -math.inf),
        math.nextafter(float(price.b), math.inf),
    ]


def stocks(s0, s3, b, split=0.0):
    assign = [b] * 12
    assign[0] = s0
    assign[3] = s3
    result = [np.array([s / 3] * 3 + [(1 - s) / 3] * 3) for s in assign]
    result[0][3] += split
    result[0][4] -= split
    return result


def volume(p):
    def length(x, y):
        selfx = (1 - x @ x) / 2
        selfy = (1 - y @ y) / 2
        cross = (1 - x @ y) / 2
        return 0.5 / (cross * (1 - selfx * selfy))

    l0 = length(p[0], p[1])
    l3 = length(p[3], p[1])
    m = length(p[1], p[2])
    R = m / (2 * math.sin(math.pi / 5))
    base = 2.5 * R**2 * math.sin(2 * math.pi / 5)
    return 5 * (3 + math.sqrt(5)) * m**3 / 12 + base / 3 * (
        math.sqrt(l0 * l0 - R * R)
        + math.sqrt(l3 * l3 - R * R)
        - 2 * math.sqrt(m * m - R * R)
    )


def word_probs(path, source, line):
    z = relay.histories(path, source, line)
    return z / z.sum()


def paper_protocol():
    p = json.loads((HERE / "protocol.json").read_bytes())
    assert hashlib.sha256((HERE / "DESIGN.md").read_bytes()).hexdigest() == p["sha256"]
    return p


def routes(rng):
    prior = json.loads((HERE.parent / "interior_balance/bulk-pulses.json").read_bytes())
    paths = prior["chosen_paths"]
    assert len(paths) == 12 and max(map(len, paths)) == 3
    banks = []
    effective = []
    all_low = 1.0
    all_high = 0.0
    for i, path in enumerate(paths):
        lines = relay.ALL_LINES[i]
        site = []
        eff = []
        for line_id, line in enumerate(lines):
            known = (np.eye(6) - line) / 5
            probs = word_probs(path, known, line)
            theory = float(sum(probs[1::2]))
            assert abs(theory - relay.route_gain(path, line)) < 2e-12
            raw = rng.multinomial(CAL, probs)
            k = int(sum(raw[1::2]))
            measured = k / CAL
            rad = radius(k, CAL)
            retain = G / measured
            assert 0 < retain < 1
            all_low = min(all_low, retain * (measured - rad))
            all_high = max(all_high, retain * (measured + rad))
            sharp = []
            for source_sector in range(2):
                stock = sum(lines[3 * source_sector : 3 * source_sector + 3]) / 3
                word = word_probs(path, stock, line)
                expected = theory * (2 / 3 if source_sector == line_id // 3 else 1.0)
                assert abs(sum(word[1::2]) - expected) < 2e-12
                hist = rng.multinomial(HISTORY, word)
                assert abs(sum(hist[1::2]) / HISTORY - expected) <= radius(
                    sum(hist[1::2]), HISTORY
                )
                sharp.append(hist.tolist())
            # Check the endpoints of the possible conditional polarization
            # weight at each of the six local lines on the actual native word.
            for j, labeled in enumerate(lines):
                test = word_probs(path, labeled, line)
                assert abs(sum(test[1::2]) - theory * (j != line_id)) < 2e-12
            eff.append(retain * theory)
            site.append(
                dict(
                    gain=theory,
                    calibration_words=raw.tolist(),
                    retain=retain,
                    conditional_native_words=sharp,
                )
            )
        banks.append(site)
        effective.append(eff)
    assert all_low > 0 and all_high < 1
    cutoff = CUT / OFFERS
    err = max(
        math.exp(-OFFERS * kl(cutoff, all_high * 2 / 3)),
        math.exp(-OFFERS * kl((CUT - 1) / OFFERS, all_low)),
    )
    assert all_high * 2 / 3 < cutoff < all_low and err < 1e-6
    return dict(
        paths=paths,
        calibration=banks,
        effective=effective,
        simultaneous_gain_bounds=[all_low, all_high],
        max_error_bound=err,
        capacity_uncertainty_per_site=binary(err),
    )


def probability(first, challenge, conditional, effective):
    sl = slice(3 * challenge, 3 * challenge + 3)
    source = np.asarray(conditional) if first == challenge else np.zeros(3)
    return np.mean(np.asarray(effective[sl]) * (1 - source))


def observed_blocks(rng, stock, effective):
    p0 = sum(stock[:3])
    tag_dist = (p0, 1 - p0)
    matrix = []
    census = []
    maxerr = 0.0
    for x in (0, 1):
        first = int(rng.binomial(BLOCKS, p0))
        split = (first, BLOCKS - first)
        answer = 0
        records = []
        for z, num in enumerate(split):
            conditional = stock[z * 3 : z * 3 + 3] / tag_dist[z]
            pm = probability(z, x, conditional, effective)
            error = float(
                binom.sf(CUT - 1, OFFERS, pm)
                if x == z
                else binom.cdf(CUT - 1, OFFERS, pm)
            )
            maxerr = max(maxerr, error)
            wrong = int(rng.binomial(num, error))
            answer += num - wrong if x == z else wrong
            records.append([num, wrong])
        matrix.append(answer)
        census.append(records)
    return matrix, census, maxerr


def trace(rng, effective):
    out = []
    for i in range(12):
        t = []
        for x in (0, 1):
            for z in (0, 1):
                p = probability(z, x, np.array([1 / 3] * 3), effective[i])
                counts = rng.binomial(OFFERS, p, 32)
                t.append(dict(x=x, z=z, marks=counts.tolist(), offers_per_block=OFFERS))
        out.append(t)
    return out


def collect():
    protocol = paper_protocol()
    rng = np.random.default_rng(protocol["seed"])
    routing = routes(rng)
    block_counts = trace(rng, routing["effective"])
    fixed = json.loads((HERE.parent / "full_credit/full-clock.json").read_bytes())
    ordinary = stocks(0.25, 0.25, 0.5)
    target = volume(ordinary)
    panels = [("ordinary", 0, ordinary)]
    for p in fixed["panels"]:
        if p["name"] == "unscaled_volume":
            panels.append(
                ("fixed_volume", p["t"], stocks(p["pole0"], p["pole3"], p["belt"]))
            )
    h = 1 / 32
    for t in (-h, h):
        b = brentq(
            lambda x: volume(stocks(0.25, 0.25, x, t)) - target, 0.48, 0.525, xtol=8e-16
        )
        panels.append(("polarization", t, stocks(0.25, 0.25, b, t)))
    panels.append(("correlated", 0, ordinary))
    records = []
    for name, t, prep in panels:
        banks = []
        word_width = 0.0
        material = mat_width = 0.0
        mi = 0.0
        ideal = 0.0
        raw6 = 0.0
        raw6_width = 0.0
        for i, stock in enumerate(prep):
            e = routing["effective"][i]
            q, truth, maxerr = observed_blocks(rng, stock, e)
            assert maxerr < routing["max_error_bound"]
            value, w = mi_estimate(q, BLOCKS)
            mi += value
            word_width += w
            h6 = rng.multinomial(LABELS, stock)
            sv, sw = entropy_bounds(h6)
            material += sv
            mat_width += sw
            p0 = sum(stock[:3])
            ideal += math.log(2) - binary(p0)
            # Six independent sharp-line challenges with all offered, retained
            # and quiet chances accounted for. The finite gain is frozen.
            raw = rng.binomial(2**51, np.asarray(e) * (1 - stock))
            a, aw = mi_estimate(raw, 2**51)
            raw6 += a
            raw6_width += aw
            banks.append(
                dict(
                    six=h6.tolist(),
                    accept_by_challenge=q,
                    truth_audit=truth,
                    single_offer_line_marks=raw.tolist(),
                )
            )
        joint = None
        if name == "correlated":
            # Both poles share one nondemolition sector draw. Their two
            # polarizations are independent uniform conditional on that draw.
            weights = np.zeros((6, 6))
            for z, pz in ((0, 0.25), (1, 0.75)):
                weights[3 * z : 3 * z + 3, 3 * z : 3 * z + 3] = pz / 9
            joint = rng.multinomial(LABELS, weights.ravel())
            sv, sw = entropy_bounds(joint, np.flatnonzero(weights.ravel() == 0))
            for i in (0, 3):
                v, w = entropy_bounds(banks[i]["six"])
                material -= v
                mat_width -= w
            material += sv
            mat_width += sw
            joint = joint.tolist()
        known = sum(entropy(p) for p in prep) - (
            binary(0.25) if name == "correlated" else 0
        )
        if name == "correlated":
            assert abs(volume(prep) - target) < 2e-13
        assert abs(material - known) < mat_width
        assert abs(mi - ideal) < word_width + 12 * binary(routing["max_error_bound"])
        records.append(
            dict(
                name=name,
                t=t,
                stocks=[p.tolist() for p in prep],
                clock_volume=volume(prep),
                source_counts=banks,
                joint_poles=joint,
                capacity=mi,
                capacity_99=word_width,
                ideal_capacity=ideal,
                entropy=material,
                entropy_99=mat_width,
                ideal_entropy=known,
                slack=12 * math.log(6) - mi - material,
                slack_99=word_width + mat_width,
                single_offer_info=raw6,
                single_offer_99=raw6_width,
            )
        )
    controls = []
    for i in (0, 3):
        eff = routing["effective"][i]
        s = 0.25
        for x in (0, 1):
            a = probability(0, x, np.array([1 / 3] * 3), eff)
            b = probability(1, x, np.array([1 / 3] * 3), eff)
            for z in (0, 1):
                # First trial still belongs to the requested tag; every
                # subsequent one draws a fresh hidden sector.
                n = 2**17
                head = rng.binomial(1, a if z == 0 else b, n)
                tail = rng.binomial(OFFERS - 1, s * a + (1 - s) * b, n)
                equals = int(np.sum(head + tail < CUT))
                controls.append(
                    dict(port=i, x=x, first_tag=z, blocks=n, decoded_match=equals)
                )
    # Resetting intermediate deliveries makes a non-gateway terminal word quiet.
    pinched = []
    for i, path in enumerate(routing["paths"]):
        if len(path) == 1:
            continue
        for line in relay.ALL_LINES[i]:
            p = relay.histories(path, (np.eye(6) - line) / 5, line, pinched=True)
            assert abs(sum(p[1::2])) < 2e-14
        pinched.append(i)
    formula_eta = math.log(3) / (
        G / 6 * (hprime(G * (1 - 0.25)) - hprime(G * (1 - 1 / 12)))
    )
    return dict(
        protocol=protocol["sha256"],
        seed=protocol["seed"],
        n_offer=OFFERS,
        threshold=CUT,
        blocks_per_challenge=BLOCKS,
        calibration_trials=CAL,
        native_word_trials=HISTORY,
        label_trials=LABELS,
        line_trials=2**51,
        gain_target=G,
        routes=routing,
        block_traces=block_counts,
        panels=records,
        refreshed_tag_controls=controls,
        pinched_interior=pinched,
        uniform_line_price=formula_eta,
        ordinary_measured_line_price_99=ordinary_single_offer_price(
            records[0], routing
        ),
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    d = collect()
    dst = HERE / "capacity.json"
    buf = json.dumps(d, separators=(",", ":"), allow_nan=False) + "\n"
    if cli.parse_args().write:
        dst.write_text(buf)
    else:
        assert json.loads(dst.read_bytes()) == json.loads(buf)
    print(
        "gain range and decoder error",
        d["routes"]["simultaneous_gain_bounds"],
        d["routes"]["max_error_bound"],
    )
    for row in d["panels"]:
        print(
            row["name"],
            row["t"],
            row["clock_volume"],
            row["slack"],
            row["slack_99"],
            12 * math.log(6) - row["ideal_entropy"] - row["ideal_capacity"],
        )
