"""Measure joint source information and compare three physical gateway schedules."""

import argparse
import hashlib
import json
import math
import numpy as np
from scipy.stats import binom
import capacity as cap

HERE = cap.HERE


def protocol(label, design):
    p = json.loads((HERE / (label + "-protocol.json")).read_bytes())
    assert hashlib.sha256((HERE / design).read_bytes()).hexdigest() == p["sha256"]
    return p


def dist_entropy(row):
    n = sum(row)
    return cap.entropy([x / n for x in row]) if n else 0.0


def channel_info(matrix):
    a = np.array(matrix)
    return (
        dist_entropy(a.sum(axis=0)) - sum(dist_entropy(z) * sum(z) for z in a) / a.sum()
    )


def info_error(matrix):
    a = np.array(matrix)

    def hwidth(row):
        n = sum(row)
        alphabet = len(row)
        tv = min(0.5, sum(cap.radius(x, n) for x in row) / 2)
        return cap.binary(tv) + tv * math.log(alphabet - 1)

    # All input symbols are experimentally balanced. A mean of independent
    # nonidentical indicator variables still obeys the bounded-variance bound.
    conditional = [hwidth(row) for row in a]
    r = [sum(cap.radius(x, n) for x in row) / 2 for row, n in zip(a, a.sum(axis=1))]
    total = min(0.5, sum(r) / len(r))
    return float(
        cap.binary(total) + total * math.log(a.shape[1] - 1) + np.mean(conditional)
    )


def source_conditional_info(ledger):
    # Rows per X, then true source word, then returned word.
    a = np.array(ledger)
    return sum(channel_info(plane) * plane.sum() for plane in a) / a.sum()


def error_for(i, x, z, stock, effective, n):
    cond = stock[3 * z : 3 * z + 3] / sum(stock[3 * z : 3 * z + 3])
    p = cap.probability(z, x, cond, effective[i])
    cut = math.ceil(5 * n * cap.G / 6)
    return float(binom.sf(cut - 1, n, p) if x == z else binom.cdf(cut - 1, n, p))


def joint(study):
    proto = protocol("joint", "JOINT_DESIGN.md")
    rng = np.random.default_rng(proto["seed"])
    n = 2**25
    labels = 2**29
    prep = cap.stocks(0.25, 0.25, 0.5)
    eff = study["routes"]["effective"]
    out = []
    for corr in (False, True):
        sector = (
            np.array([0.25, 0, 0, 0.75])
            if corr
            else np.outer([0.25, 0.75], [0.25, 0.75]).ravel()
        )
        ledger = []
        responses = []
        permuted = []
        for x in range(4):
            nums = rng.multinomial(n, sector)
            plane = []
            for z, nz in enumerate(nums):
                chances = np.ones(4)
                for bit, port in ((1, 0), (0, 3)):
                    xx = (x >> bit) & 1
                    zz = (z >> bit) & 1
                    e = error_for(port, xx, zz, prep[port], eff, cap.OFFERS)
                    for y in range(4):
                        correct = ((y >> bit) & 1) == (xx == zz)
                        chances[y] *= 1 - e if correct else e
                plane.append(rng.multinomial(nz, chances).tolist())
            row = np.sum(plane, axis=0).tolist()
            responses.append(row)
            ledger.append(plane)
            yes_a = row[2] + row[3]
            yes_b = row[1] + row[3]
            yes_both = int(rng.hypergeometric(yes_a, n - yes_a, yes_b))
            permuted.append(
                [
                    n - yes_a - yes_b + yes_both,
                    yes_b - yes_both,
                    yes_a - yes_both,
                    yes_both,
                ]
            )
        weights = np.array(
            [sector[2 * (i // 3) + j // 3] / 9 for i in range(6) for j in range(6)]
        )
        pair = rng.multinomial(labels, weights)
        S, sw = cap.entropy_bounds(pair, np.flatnonzero(weights == 0))
        exactH = cap.entropy(sector)
        q = channel_info(responses)
        err = info_error(responses)
        assert abs(q - (math.log(4) - exactH)) < err
        src = source_conditional_info(ledger)
        assert abs(src - exactH) < 0.003
        out.append(
            dict(
                correlated=corr,
                challenge_answers=responses,
                audit_xzy=ledger,
                permuted=permuted,
                material36=pair.tolist(),
                source_entropy=S,
                source_entropy_99=sw,
                pair_info=q,
                pair_info_99=err,
                source_info_retaining_challenge=src,
                permuted_info=channel_info(permuted),
                permuted_info_99=info_error(permuted),
                expected_pair_info=math.log(4) - exactH,
                expected_source_info=exactH,
            )
        )
    return dict(
        protocol=proto["sha256"],
        seed=proto["seed"],
        blocks_per_challenge=n,
        joint_labels=labels,
        arms=out,
    )


def audit_binary(rng, s, i, n, effective, blocks):
    table = []
    for x in (0, 1):
        nt = rng.binomial(blocks, sum(s[:3]))
        rows = []
        for z, b in enumerate((nt, blocks - nt)):
            err = error_for(i, x, z, s, effective, n)
            bad = int(rng.binomial(b, err))
            good = int(b - bad)
            rows.append([bad, good] if x == z else [good, bad])
        table.append(rows)
    return table


def time_test(study):
    p = protocol("time", "TIME_DESIGN.md")
    rng = np.random.default_rng(p["seed"])
    paths = study["routes"]["paths"]
    eff = study["routes"]["effective"]
    grouping = {
        j: [i for i, path in enumerate(paths) if path[-1] == j] for j in (0, 8, 10)
    }
    trees = [set().union(*(set(paths[i]) for i in row)) for row in grouping.values()]
    assert all(
        not a.intersection(b) for i, a in enumerate(trees) for b in trees[i + 1 :]
    )
    settings = {
        "gateways": {0: [0], 8: [8], 10: [10]},
        "two_poles": {0: [0], 8: [3], 10: [10]},
        "all_addresses": grouping,
    }
    rows = []
    for stock in study["panels"]:
        if stock["name"] != "ordinary" and (
            stock["name"] != "fixed_volume" or abs(stock["t"]) != 1 / 32
        ):
            continue
        material = np.array(stock["stocks"])
        for name, assign in settings.items():
            sites = []
            cap_sum = cap_width = source_sum = 0.0
            useful = 0
            worst = 0.0
            for gateway, addresses in assign.items():
                alloted = [
                    cap.OFFERS // len(addresses) + (k < cap.OFFERS % len(addresses))
                    for k in range(len(addresses))
                ]
                assert sum(alloted) == cap.OFFERS
                for i, n in zip(addresses, alloted):
                    a = audit_binary(rng, material[i], i, n, eff, cap.BLOCKS)
                    answers = np.sum(a, axis=1)
                    obs, w = cap.mi_estimate(answers[:, 1], cap.BLOCKS)
                    s = source_conditional_info(a)
                    cap_sum += obs
                    cap_width += w
                    source_sum += s
                    e = max(
                        error_for(i, x, z, material[i], eff, n)
                        for x in (0, 1)
                        for z in (0, 1)
                    )
                    worst = max(worst, e)
                    useful += n * len(paths[i])
                    sites.append(
                        dict(
                            port=i,
                            gateway=gateway,
                            offers=n,
                            audit_xzy=a,
                            info=obs,
                            error_99=w,
                            source_info_retaining_challenge=s,
                            conditional_decoder_error=e,
                        )
                    )
            clocks = rng.binomial(3 * cap.OFFERS, 0.5, len(grouping)).tolist()
            assert max(abs(k / (3 * cap.OFFERS) - 0.5) for k in clocks) < math.sqrt(
                cap.ELL / (6 * cap.OFFERS)
            )
            rows.append(
                dict(
                    source=stock["name"],
                    t=stock["t"],
                    assignment=name,
                    sites=sites,
                    information=cap_sum,
                    information_99=cap_width,
                    source_info_retaining_challenges=source_sum,
                    external_offers=3 * cap.OFFERS,
                    used_native_seam_slots=useful,
                    empty_slots=9 * cap.OFFERS - useful,
                    slots_per_gateway=3 * cap.OFFERS,
                    independent_clock_ticks=clocks,
                    largest_decoder_error=worst,
                )
            )
    # In the matched fresh-tag control, the two input cohorts have equal
    # first-tag conditioning weight by design. Reconstruct X -> answer and
    # first retained tag -> answer given X from all archived outcomes.
    refresh = []
    for i in (0, 3):
        table = []
        for x in (0, 1):
            sub = []
            for z in (0, 1):
                a = next(
                    r
                    for r in study["refreshed_tag_controls"]
                    if r["port"] == i and r["x"] == x and r["first_tag"] == z
                )
                # Reweight the balanced conditional control trials to the
                # actual enrolled ordinary tag prior (1/4,3/4).
                multiplier = 1 if z == 0 else 3
                sub.append(
                    [
                        (a["blocks"] - a["decoded_match"]) * multiplier,
                        a["decoded_match"] * multiplier,
                    ]
                )
            table.append(sub)
        refresh.append(
            dict(
                port=i,
                challenge_information=channel_info(np.sum(table, axis=1)),
                information_about_first_tag_given_challenge=source_conditional_info(
                    table
                ),
            )
        )
    return dict(
        protocol=p["sha256"], seed=p["seed"], n=cap.BLOCKS, rows=rows, refreshed=refresh
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    study = json.loads((HERE / "capacity.json").read_bytes())
    for name, result in (("joint", joint(study)), ("time", time_test(study))):
        dst = HERE / (name + ".json")
        b = json.dumps(result, allow_nan=False, separators=(",", ":")) + "\n"
        if args.write:
            dst.write_text(b)
        else:
            assert json.loads(b) == json.loads(dst.read_bytes())
        for row in result.get("arms", result.get("rows", [])):
            print(
                name,
                *[
                    row[k]
                    for k in (
                        "correlated",
                        "t",
                        "assignment",
                        "pair_info",
                        "pair_info_99",
                        "permuted_info",
                        "information",
                        "information_99",
                        "largest_decoder_error",
                    )
                    if k in row
                ],
            )
