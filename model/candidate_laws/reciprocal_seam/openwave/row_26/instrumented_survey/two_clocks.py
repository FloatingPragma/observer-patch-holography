"""Compare two identifiable signals against each exterior witness's own material exchange clock."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import asin, sqrt, log, sin
from pathlib import Path
import subprocess

import numpy as np
from scipy.linalg import expm

from ....electric import swap_term
from ...row_29.finite_pulse import edge, sides
from ..rim_capacity.acquire import (
    ARCHIVE,
    BIRTHS,
    GUARD,
    PRIVATE,
    KAPPA,
    SHARED,
    agreement_book,
    coarse_rule,
    enrolled_graph,
    load,
    mounted_rows,
    require,
)
from .replay import HERE

PEERS = (
    (1597173373, PRIVATE, 1597173375, 1597173365),
    (1597173359, GUARD, 1597173356, 1597173358),
)
EXPOSURE = 0.4
SHOTS = 1 << 28


def acquire_source(path):
    wide = json.loads((HERE / "readings.json").read_text())["archive"]
    faces = [wide["faces"][i] for i in (0, 8)]
    installations = [(a, reserve, edge(a, tap)) for a, _, reserve, tap in PEERS]
    configs = []
    for radius in (3000, 7904):
        run = path / f"level202-r{radius}"
        row = mounted_rows(path, radius)
        peer = enrolled_graph(row)
        owners, words, _, _ = agreement_book(row, coarse_rule())
        guards = {g: [(g, b) for b in peer(g).values()] for _, g, _, _ in PEERS}
        edges = sorted(
            {edge(a, b) for f in faces for a, b in sides(f)}
            | {edge(a, b) for a, b in SHARED}
            | {edge(a, b) for a, b, _ in installations}
            | {edge(a, b) for taps in guards.values() for a, b in taps}
        )
        for (station, guard, reserve, tap), f in zip(PEERS, faces, strict=True):
            require(
                station in f
                and reserve not in f
                and {reserve, guard, tap} <= set(peer(station).values()),
                "Changed local clock installation",
            )
        keys = np.memmap(run / "material/keys.u64", dtype="<u8", mode="r")
        flux = np.memmap(
            run / "material/electric.i8", dtype="i1", mode="r", shape=(len(keys), 8)
        )

        def read(a, b):
            k = int(np.searchsorted(keys, a))
            require(keys[k] == a and b in peer(a).values(), "Missing booked edge")
            return int(flux[k, row(a)[0].index(b)])

        initial = [read(a, b) for a, b in edges]
        require(
            all(
                v != -128 and v == -read(b, a)
                for v, (a, b) in zip(initial, edges, strict=True)
            ),
            "Disputed electric receipt",
        )
        configs.append(
            (
                dict(
                    faces=faces,
                    edges=edges,
                    owners=owners,
                    primary_pairs=SHARED,
                    birth_pairs=BIRTHS,
                    primary_openings=sorted(words),
                    installations=installations,
                    instrument_faces=[0, 1],
                    guard_taps=guards,
                    archived_field=initial,
                    last=6,
                    spacing=3,
                ),
                words,
            )
        )
    require(configs[0] == configs[1], "Nested two-clock installations differ")
    return configs[0]


def signal(config):
    raw = subprocess.check_output(
        ["node", str(HERE / "launch.mjs")], input=json.dumps(config).encode()
    )
    native = json.loads(raw)
    edges = config["edges"]
    out = []
    for j, run in enumerate(native["runs"]):
        k = 1 - j
        r = edges.index(config["installations"][k][2])
        s = edges.index(config["installations"][j][2])

        def received(arm, tap):
            return [
                Q(a[tap]) - Q(b[tap])
                for a, b in zip(run[arm]["marked"], run[arm]["blank"], strict=True)
            ]

        ordinary = received("normal", r)

        def differs(a, b):
            return next(i for i, (x, y) in enumerate(zip(a, b, strict=True)) if x != y)

        arrival = differs(ordinary, [0] * len(ordinary))
        second = differs(received("train", r), ordinary)
        reply = differs(received("normal", s), received(str(k), s))
        delayed = differs(received("hold", s), received("hold" + str(k), s))
        require(
            (arrival, second, reply, delayed) == (1, 4, 2, 3)
            and received("opposite", r) == [-z for z in ordinary],
            "Changed two-mark optical protocol",
        )
        out.append(
            dict(
                sender=j,
                receiver=k,
                emission=[0, 3],
                arrival=[arrival, second],
                fixed_reply=reply,
                delayed_reply=delayed,
            )
        )
    return out, sha256(raw).hexdigest(), native["loops"]


def clock_contrasts(config, words):
    result = {}
    outside_stock = 4
    for idx, (_, g, _, _) in enumerate(PEERS):
        slot = config["owners"].index(g)
        # A full swap calibrates the fraction of copies on which the
        # observer can see its original stock depart. Include identical-stock
        # preparations, whose phase oscillation has zero contrast.
        conditional = []
        for same in (False, True):
            book = [
                (w, n) for w, (sgn, n) in words.items() if (sgn[0] == sgn[1]) == same
            ]
            conditional.append(
                sum(n * (Q(4, 5) if w[slot] == 1 else Q(1)) for w, n in book)
                / sum(n for _, n in book)
            )
        result[idx] = {
            name: (1 - x) * conditional[0] + x * conditional[1]
            for name, x in (("ordinary", Q(6, 11)), ("held", Q(25, 44)))
        }
    for stock in range(7):
        t = swap_term(outside_stock, stock, 0)
        u = swap_term(t.left, t.right, t.flux)
        require(
            (u.left, u.right, u.flux) == (outside_stock, stock, 0),
            "Lost exchange pointer",
        )
        if stock == outside_stock:
            continue
        # In the two dressed configurations the contrast costs are equal.
        # The common offset changes neither eigenfrequency nor tag probability.
        c = KAPPA * (load(stock) - load(outside_stock)) ** 2
        H = np.array([[c + 0.5, -0.5], [-0.5, c + 0.5]])
        for t in (0.4, 1.2, 1.6, 2.0):
            require(
                abs(abs(expm(-1j * t * H)[1, 0]) ** 2 - sin(t / 2) ** 2) < 3e-13,
                "Source-dependent material clock phase",
            )
    return result


def delivered_marks(config, words):
    raw = (HERE.parent / "agreed_records/receipt.json").read_bytes()
    prior = json.loads(raw)
    require(
        prior["owners"] == config["owners"]
        and prior["shared_guard"] == GUARD
        and prior["exterior_witness"] == PEERS[1][0],
        "Changed terminal comparison",
    )
    terms = []
    for report in prior["opening_words"]:
        signs, weight = words[tuple(report["opening"])]
        require(
            list(signs) == report["signs"] and report["weight"] == weight,
            "Clock counter uses a different opening",
        )
        terms.append((signs[0] == signs[1], weight, report["shared_single_report"]))

    def fraction(same):
        group = [(n, k) for sign, n, k in terms if sign == same]
        return Q(sum(n * k for n, k in group), sum(n for n, _ in group))

    def mean(x):
        return x * fraction(True) + (1 - x) * fraction(False)

    ordinary, held = mean(Q(6, 11)), mean(Q(25, 44))
    require(
        (ordinary, held, held / ordinary) == (Q(10, 11), Q(239, 264), Q(239, 240)),
        "Terminal mark prediction changed",
    )
    return dict(
        receiver=PEERS[1][0],
        source=GUARD,
        ordinary=str(ordinary),
        held=str(held),
        held_marks_per_ordinary=str(held / ordinary),
        raw_terminal_source_sha256=sha256(raw).hexdigest(),
    )


def sampled_clocks(config, words, flights):
    visibility = clock_contrasts(config, words)
    rng = np.random.default_rng(202612042627)
    # At most 2 arms x 3 settings x 2 clocks x (one full swap + six times).
    # Bound every individual simulated count under one family-wise budget.
    epsilon = sqrt(log(2 * 84 / 0.01) / (2 * SHOTS))
    panels = {}
    for arm in ("ordinary", "held", "known_clock_shift"):
        for station in (0, 1):
            v = float(visibility[station]["ordinary" if arm == "ordinary" else "held"])
            rate = 240 / 239 if arm == "known_clock_shift" and station == 1 else 1.0
            full = int(rng.binomial(SHOTS, v))
            f = full / SHOTS
            phase = {0: (0.0, 0.0)}
            hits = []
            for tick in range(1, 6):
                h = int(rng.binomial(SHOTS, v * sin(EXPOSURE * rate * tick / 2) ** 2))
                hits.append(h)
                p = h / SHOTS
                phase[tick] = tuple(
                    2 * asin(sqrt(max(0, min(1, z))))
                    for z in (
                        (p - epsilon) / (f + epsilon),
                        (p + epsilon) / (f - epsilon),
                    )
                )
                require(
                    phase[tick][0] <= EXPOSURE * tick * rate <= phase[tick][1],
                    "Clock decoding differs",
                )
            panels[arm, station] = dict(
                full_swap_hits=full, departed_tag_hits=hits, phases=phase
            )

    def interval(p, a, b):
        x, y = p["phases"][a], p["phases"][b]
        return y[0] - x[1], y[1] - x[0]

    readings = {}
    for arm in ("ordinary", "held", "known_clock_shift"):
        result = []
        for f in flights:
            s = panels[arm, f["sender"]]
            r = panels[arm, f["receiver"]]
            sent = interval(s, *f["emission"])
            arrival = interval(r, *f["arrival"])
            ratio = (sent[0] / arrival[1], sent[1] / arrival[0])
            reply = interval(s, 0, f["fixed_reply"])
            late = interval(s, 0, f["delayed_reply"])
            require(reply[1] < late[0], "Clock cannot resolve a true hold")
            require(
                (ratio[0] <= 1 <= ratio[1]) == (arm != "known_clock_shift"),
                "Known clock shift unresolved",
            )
            result.append(
                dict(frequency_ratio=ratio, fixed_reply=reply, delayed_reply=late)
            )
        readings[arm] = result
    return dict(
        full_swap_visibility={
            s: {k: str(x) for k, x in v.items()} for s, v in visibility.items()
        },
        shot_counts={arm: [panels[arm, s] for s in (0, 1)] for arm in readings},
        shots=SHOTS,
        family_tail_budget=0.01,
        measured=readings,
        known_unilateral_exposure_factor="240/239",
        exact_frequency_ratio_at_common_exposure="1",
    )


def result(path):
    config, words = acquire_source(path)
    flights, digest, loops = signal(config)
    return dict(
        manifests=json.loads((HERE / "readings.json").read_text())["manifests"],
        stations=[
            dict(witness=a, clock_partner=g, signal_reserve=b) for a, g, b, _ in PEERS
        ],
        faces=config["faces"],
        source_owners=config["owners"],
        flights=flights,
        native_trace_sha256=digest,
        protected_launch_checks=loops,
        terminal_mark_counter=delivered_marks(config, words),
        local_clocks=sampled_clocks(config, words, flights),
        scope="Time-of-flight and material hand measurements use matched copies with a declared local exposure per optical appointment. The optical reflector and native material gains are fixed. Sharp stock readings terminate each clock trial. A simultaneous unbooked clock driven by the whole repair history would need its own exposure comparison.",
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--archive", type=Path, default=ARCHIVE)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    out = json.dumps(result(args.archive), indent=2) + "\n"
    if args.verify:
        require(
            out == (HERE / "two-clocks.json").read_text(),
            "Changed two-station experiment",
        )
        print(
            "Verified two protected pulse trains, fixed reflectors, material-tag clocks, reciprocal frequency bounds and positive controls."
        )
    else:
        print(out, end="")
