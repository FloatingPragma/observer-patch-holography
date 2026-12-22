"""Held-out timing windows from two couplings of the same L1 preparations."""

import json
from math import pi, atan
from pathlib import Path

import numpy as np

from ....unison_reply import packet, front
from ....unison_loom import reader
from ..refinement import chart, read
from . import acquire, further, matched

OUT = Path(__file__).with_suffix(".json")
U, B, C = 2 * pi / 5, 3 * pi / 5, pi - atan(2) / 2
OPEN = {
    43: ((12, U, 2), (11, C, 5), (13, B, 3)),
    10: ((12, C, 5),),
    20: ((27, U, 2), (18, C, 5)),
}


def exclusion(p, row, deadline):
    """Enrol by preparation, coverage and isolation before scoring."""
    if not p["prepared"]:
        return "source"
    other = row["other_from"]
    if other is not None and other <= deadline:
        return "competing"
    if p["writes"] <= deadline:
        return "short"
    return None


def classify(p, row, deadline, quiet=False):
    reason = exclusion(p, row, deadline)
    if reason:
        return reason

    def grade(t):
        if quiet:
            return "early" if 0 <= t <= deadline else "hit"
        if t < 0:
            return "silent"
        if t < deadline:
            return "early"
        return "late" if t > deadline else "hit"

    return [grade(t) for t in row["first"]]


def first(cases):
    return cases[0] if cases else None


def selection(late, quiet):
    """Count all U,C pairs on the same swap, then the separate B candidates."""
    pairs, final = [], []
    good = [[] for _ in read.LEVELS]
    good_b = [[] for _ in read.LEVELS]
    for p in late:

        def candidates(angle, t):
            return [
                r
                for r in p["rows"]
                if abs(r["angle"] - angle) < 1e-12 and exclusion(p, r, t) is None
            ]

        e = p["e"]
        if p["w"] == 2:
            for u in candidates(U, 4):
                for c in candidates(C, 6 if quiet else 7):
                    choice = [e, u["v"], c["v"]]
                    pairs.append(choice)
                    for k in range(len(good)):
                        if (
                            classify(p, u, 4)[k]
                            == classify(p, c, 6 if quiet else 7, quiet)[k]
                            == "hit"
                        ):
                            good[k].append(choice)
        else:
            for b in candidates(B, 6):
                choice = [e, b["v"]]
                final.append(choice)
                for k in range(len(good)):
                    if classify(p, b, 6)[k] == "hit":
                        good_b[k].append(choice)
    return dict(
        eligible_pairs=len(pairs),
        first_pair=first(pairs),
        hits=list(map(len, good)),
        first_hit=list(map(first, good)),
        eligible_B=len(final),
        first_B=first(final),
        B_hits=list(map(len, good_b)),
        first_B_hit=list(map(first, good_b)),
    )


def summarize(inputs, m):
    samples = {str(seed): [] for seed in acquire.SEEDS}
    total = {}
    records = []

    def register(label, p, r, t, quiet=False):
        counts = total.setdefault(
            label,
            dict(
                candidates=0,
                source=0,
                competing=0,
                short=0,
                eligible=0,
                grades=[dict(hit=0, early=0, late=0, silent=0) for _ in read.LEVELS],
            ),
        )
        counts["candidates"] += 1
        grade = classify(p, r, t, quiet)
        if isinstance(grade, str):
            counts[grade] += 1
        else:
            counts["eligible"] += 1
            for scores, value in zip(counts["grades"], grade, strict=True):
                scores[value] += 1

    for (seed, w, e, sign), run in inputs.items():
        if e < 0:
            continue
        p = further.panel(inputs[seed, 0, -1, 0], run, e, sign, w, m)
        samples[str(seed)].append(p)
        selected = []
        if w == 0:
            for v, angle, t in OPEN[e]:
                r = p["rows"][v]
                if abs(r["angle"] - angle) > 1e-12:
                    raise ValueError("wrong opening direction")
                register(f"{e}-{v}", p, r, t)
                selected.append(r)
        else:
            for r in p["rows"]:
                for label, angle, t in (
                    [("U", U, 4), ("C", C, 7)] if w == 2 else [("B", B, 6)]
                ):
                    if abs(r["angle"] - angle) < 1e-12:
                        register(label, p, r, t)
                        if label == "C":
                            register("C_silent_through_6", p, r, 6, True)
                        selected.append(r)
        records.append(
            dict(
                seed=seed,
                w=w,
                e=e,
                sign=sign,
                matched_writes=p["writes"],
                prepared=p["prepared"],
                # All vertex candidates, including contaminated or censored ones.
                vertices=[
                    [r["v"], r["other_from"], r["raw"], *r["first"]] for r in selected
                ],
            )
        )
    result = {}
    for seed, panels in samples.items():
        op = [p for p in panels if p["e"] == 43 and p["w"] == 0]
        if [p["sign"] for p in op] != [-1, 1]:
            raise ValueError("opening signs")
        late = [p for p in panels if p["w"]]

        def ok(p, v, t, k, quiet=False):
            status = classify(p, p["rows"][v], t, quiet)
            return isinstance(status, list) and status[k] == "hit"

        def opening(v, t, quiet=False):
            return [
                all(ok(p, v, t, k, quiet) for p in op) for k in range(len(read.LEVELS))
            ]

        early = opening(12, 2)
        far = opening(11, 5)
        absent = opening(11, 4, True)
        third = opening(13, 3)
        strict = selection(late, False)
        short = selection(late, True)

        def success(status):
            return [
                bool(a and b and u and q)
                for a, b, u, q in zip(
                    early, far, status["hits"], status["B_hits"], strict=True
                )
            ]

        result[seed] = dict(
            opening_U=early,
            opening_C=far,
            opening_B=third,
            opening_C_silent=absent,
            contacts=[sum(p["w"] == w for p in late) for w in (2, 3)],
            strict=strict,
            through_6=short,
            all_strict=success(strict),
            all_through_6=success(short),
        )
    return dict(
        runs=len(inputs),
        writes=sum(len(h) for _, _, h in inputs.values()),
        counts=total,
        by_seed=result,
        trials=records,
    )


def changes(stream, addressed, mesh):
    """Compare the two couplings on the common prefix of the same arm."""
    changes = []
    challenge = {}

    def gains(run):
        i, t, _ = run
        return front._gains(mesh, read.words(i), t["lab"])

    for arm, r in stream.items():
        s, w, e, sign = arm
        i, t, h = r
        j, u, g = addressed[arm]
        n = min(len(h), len(g))
        if e < 0:
            if (
                i != j
                or set(t) != set(u)
                or not np.array_equal(h, g)
                or any(not np.array_equal(t[k], u[k]) for k in t)
            ):
                raise ValueError("ordinary control changed")
            continue
        hand = read.first_change(h[:n] != g[:n])
        gain = read.first_change(gains(r)[:n] != gains(addressed[arm])[:n])
        rates = read.first_change(t["rate"][:n] != u["rate"][:n])
        if hand or gain or rates or len(h) != len(g):
            changes.append(
                dict(
                    arm=list(arm),
                    hands=hand,
                    gains=gain,
                    loops=rates,
                    stops=[len(h), len(g)],
                )
            )
        if s == 202612917 and w == 3 and e in (55, 71):
            v = 23 if e == 55 else 2
            for kind, runs in [("stream", stream), ("addressed", addressed)]:
                base = runs[s, 0, -1, 0]
                trial = runs[arm]
                loop, _, diff, _ = read.match(base, trial, e, sign, w)
                challenge.setdefault(str(e), {})[kind] = dict(
                    vertex=v,
                    hand49=[int(x[2][2, 49]) for x in (base, trial)],
                    changed_gains_w4=np.flatnonzero(diff[3]).tolist(),
                    delta_t4=float(loop[4, v]),
                    first=[int(read.hits(loop[:, v], tol)) - 1 for tol in read.LEVELS],
                )
    return dict(changed=changes, challenge=challenge)


def report():
    stream = {k: v for phase in acquire.PHASES for k, v in acquire.load(phase)}
    addressed = dict(matched.load())
    if list(stream) != list(addressed):
        raise ValueError("case list")
    info = next(iter(stream.values()))[0]
    m = chart.maps(info)
    return dict(
        receipts={
            k: packet.digest(acquire.paths(k)[0])
            for k in (*acquire.PHASES, "addressed")
        },
        thresholds=list(read.LEVELS),
        stream=summarize(stream, m),
        addressed=summarize(addressed, m),
        coupling=changes(stream, addressed, reader.layout(info)),
    )


if __name__ == "__main__":
    data = report()
    if OUT.exists() and data != json.loads(OUT.read_bytes()):
        raise ValueError("changed windows")
    if not OUT.exists():
        OUT.write_text(
            json.dumps(data, separators=(",", ":"), allow_nan=False).replace(
                '},{"seed":', '},\n{"seed":'
            )
            + "\n"
        )
    for label in ("stream", "addressed"):
        print(
            label, {seed: r["all_strict"] for seed, r in data[label]["by_seed"].items()}
        )
