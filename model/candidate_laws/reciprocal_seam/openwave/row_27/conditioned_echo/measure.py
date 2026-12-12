"""Predict and record a signed echo after commissioning a stationary local source."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path

from ...row_26.operational_coarea.consensus_code import (
    instrument as op,
    optics,
    stock_transfer,
)
from .bench import Bench, TRIGGER, UNIT, check
from .clocks import Clocks, MAX_BANKS, SEED, hands, two_waits
from .routes import Chart, PEERS, HERE, PAIRS, HANDS, CENTER, RINGS, require

ARCHIVE = Path(
    "/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations"
)


def source_book(w):
    """Use the independent stock calibration. Each record is measured before the echo."""
    outer = op.neighbourhood(w, CENTER, PEERS)
    scores = stock_transfer.independent_tilt()
    base = 202
    masks = []
    for k in range(3):
        table = []
        for wd in op.openings(k):
            sites, bonds = op.regional_input(CENTER, PEERS, outer, k, wd)
            work = op.star_energy(sites, bonds)
            local = dict(zip(bonds, work, strict=True))
            y = local[57, 77][0] / 8
            require(
                y == local[57, 54][0] / 8 == int(k == 0), "Source witness disagrees"
            )
            price = sum(a + b + c / 18 for a, b, c in work)
            table.append((*wd[1:], int(y), str(price)))
        masks.append(table)
    ordinary = [sum(Q(v[3]) for v in bank) / len(bank) for bank in masks]
    require(
        ordinary[1] == ordinary[2] and ordinary[0] - ordinary[1] == Q(965, 84),
        "Source work changed",
    )
    arms = []
    for t in (-1, 0, 1):
        votes = []
        for k, bank in enumerate(masks):
            total = weighted = 0
            for b, c, _, price in bank:
                tickets = (base + t * scores[0][b]) * (base + t * scores[1][c])
                total += tickets
                weighted += Q(price) * tickets
            require(weighted == total * ordinary[k], "Direct within-mask shift")
            votes.append(total)
        mean = sum(n * z for n, z in zip(votes, ordinary, strict=True)) / sum(votes)
        x = (mean - ordinary[1]) / (ordinary[0] - ordinary[1])
        require(
            x == Q(votes[0], sum(votes)) and votes[1] == votes[2], "Bad source ratio"
        )
        arms.append(
            dict(setting=t, accepted=votes, regional_work=str(mean), P_witness=str(x))
        )
    return dict(
        accepted_B_C_witness_work=masks,
        calibration=list(map(str, ordinary)),
        tickets_per_label=base,
        increments=scores,
        unselected_per_mask=(7 * base) ** 2,
        arms=arms,
    )


def one(bench, chart, clocks, a, b, wait=0, sign=1):
    first = chart.travel(a, b)
    reverse = chart.travel(b, a)
    r = bench.echo(a, b, wait, sign)
    check(first, r["call"], 0)
    check(reverse, r["reply"], r["sent"])
    require(
        r["call_checked"] == first["first"] + 1
        and r["home_checked"] == r["sent"] + reverse["first"] + 1
        and first["first"] == reverse["first"],
        "Failed sign or reciprocal distance",
    )
    return dict(
        prediction=first,
        reply_prediction=reverse,
        events=r,
        clocks=clocks.echo(a, b, r),
    )


def primary(c, bench, clock, first):
    a, b = 22, 16
    reports = {"forward_short": first}
    for name, i, j, wait, sign in (
        ("forward_long", a, b, 3, 1),
        ("forward_held", a, b, 1, -1),
        ("reverse_prompt", b, a, 0, -1),
        ("reverse_wait", b, a, 2, 1),
    ):
        reports[name] = one(bench, c, clock, i, j, wait, sign)
    baseline = two_waits({k: r["clocks"] for k, r in reports.items()}, 1)
    altered = {}
    for key, row in reports.items():
        i, j = (b, a) if key.startswith("reverse") else (a, b)
        altered[key] = clock.echo(
            i, j, row["events"], 1.25 if i == b else 1, 1.25 if j == b else 1
        )
    fast = two_waits(altered, 1.25)
    require(
        fast["A_phase_per_B_phase"][1] < baseline["A_phase_per_B_phase"][0],
        "Changed hand was unresolved",
    )
    pauses = bench.echo(a, b, mode="pause")
    controls = {m: bench.echo(a, b, mode=m) for m in ("omit", "no_reply", "wrong_sign")}
    require(
        not controls["omit"]["heard"]
        and controls["no_reply"]["opposite"]
        and controls["wrong_sign"]["heard"]
        and not controls["wrong_sign"]["opposite"],
        "The recognition test missed a control",
    )
    require(
        pauses["home_checked"] == first["events"]["home_checked"] + 1, "Unresolved hold"
    )
    pause_clocks = clock.echo(a, b, pauses)
    local = reports["forward_held"]["clocks"]
    require(
        local["turn"]["radians"][0] > pause_clocks["turn"]["radians"][1],
        "Confused local and route waits",
    )
    return dict(
        wait_checks={k: r for k, r in reports.items() if k != "forward_short"},
        measured=baseline,
        fast_remote_clocks=altered,
        fast_remote=fast,
        pause=dict(events=pauses, clocks=pause_clocks),
        controls=controls,
    )


def angular(stations):
    raw = {key: val["events"]["call"]["degrees"] for key, val in stations.items()}

    def gap(a, b):
        return round(abs((raw[a] - raw[b] + 180) % 360 - 180), 6)

    return dict(
        beacon_to_primary=gap("18-16", "22-16"),
        two_starts_at_61=gap("22-16", "12-16"),
        two_starts_at_20=gap("5-24", "6-24"),
    )


def survey(w, k, clock, build, step):
    trial = op.enroll(w, CENTER, PEERS[k])
    c = Chart(trial)
    bench = Bench(trial, k, build, step)
    stations = {f"{a}-{b}": one(bench, c, clock, a, b) for a, b in PAIRS}
    # An independent direction at the primary reflector. The reference pulse
    # uses the unchanged loop through 57; no clock is transferred here.
    z = bench.echo(18, 16)
    guide = c.travel(18, 16)
    check(guide, z["call"], 0)
    stations["18-16"] = dict(events=z, prediction=guide)
    return dict(
        closed=PEERS[k],
        fields=bench.prep,
        stations=stations,
        angular_degrees=angular(stations),
        echo_calibration=primary(c, bench, clock, stations["22-16"]),
    )


def forecasts(records, book):
    arms = []
    for source in book["arms"]:
        x = Q(source["P_witness"])
        wt = (x, (1 - x) / 2, (1 - x) / 2)
        stages = {}
        for u, v in PAIRS:
            name = f"{u}-{v}"
            rows = [panel["stations"][name] for panel in records]
            expected = sum(
                p * (2 * z["prediction"]["first"] + 2)
                for p, z in zip(wt, rows, strict=True)
            )
            measured = [
                sum(
                    p * z["clocks"]["round_trip"]["radians"][i]
                    for p, z in zip(wt, rows, strict=True)
                )
                for i in range(2)
            ]
            require(
                measured[0] <= expected <= measured[1],
                "Held source missed the calibrated hand",
            )
            unconditional = sum(Q(z["events"]["home_checked"], 3) for z in rows)
            stages[name] = dict(
                predicted_radians=str(expected),
                observed_radians=hands.outward(measured),
                unselected_radians=str(unconditional),
            )
        arms.append(dict(setting=source["setting"], stages=stages))
    differences = {}
    for name, notation in (
        ("22-16", 1),
        ("22-8", 1),
        ("12-16", 0),
        ("5-24", -1),
        ("6-24", -1),
        ("6-16", 0),
    ):

        def get(i):
            return arms[i]["stages"][name]

        delta = hands.outward(
            hands.subtract(get(-1)["observed_radians"], get(0)["observed_radians"])
        )
        predicted = Q(get(-1)["predicted_radians"]) - Q(get(0)["predicted_radians"])
        require(delta[0] <= predicted <= delta[1], "Contrast fails")
        require(
            (1 if delta[0] > 0 else -1 if delta[1] < 0 else 0) == notation,
            "Wrong delay sign",
        )
        differences[name] = dict(predicted=str(predicted), observed=delta)
    return dict(arms=arms, high_minus_low=differences)


def run(archive=None):
    w, _ = op.release(1, CENTER, archive)
    require(list(PEERS) == op.ordering(w, CENTER, 0), "Wrong star")
    build, step, digests = optics.collider()
    clock = Clocks()
    source = source_book(w)
    records = [survey(w, k, clock, build, step) for k in range(3)]
    return dict(
        release="20261203-electric-seams-v1",
        level=1,
        seed=w["seed"],
        manifest_sha256=op.run.MANIFESTS[1],
        journal_sha256=op.JOURNALS[1],
        collider_sha256=digests,
        clock_reader_sha256=sha256(Path(hands.__file__).read_bytes()).hexdigest(),
        loops=RINGS,
        contacts=HANDS,
        counter=UNIT,
        minimum_trigger=TRIGGER,
        clock=dict(
            seed=SEED,
            shots=hands.SHOTS,
            tail=hands.TAIL,
            paid_banks=clock.banks,
            bound_banks=MAX_BANKS,
        ),
        source=source,
        panels=records,
        comparison=forecasts(records, source),
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    cli.add_argument("--archive", nargs="?", const=ARCHIVE, type=Path)
    args = cli.parse_args()
    data = json.dumps(run(args.archive), indent=1, allow_nan=False) + "\n"
    if args.verify:
        require(
            data == (HERE / "measurements.json").read_text(),
            "Changed optical or clock records",
        )
        print(
            "Verified three masks, six reciprocal marks, angular controls and independent hand counts."
        )
    else:
        print(data, end="")
