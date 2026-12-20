"""Score the frozen tests on complete deliveries, with both signs covered in the readers."""

from collections import Counter, defaultdict
import json
from math import exp, log, log1p

import numpy as np
from scipy.stats import binomtest

from .. import front, prefix, readout, packet
from . import carrier, predict, run


def decode_return(c12, c16, visits, vacant, single12, single16, changed12, changed16):
    """The two certificates can be obtained from the delivered contact words."""
    if not (
        vacant
        and single12
        and single16
        and changed12
        and not changed16
        and 0 < c16 - c12 < 0.5
    ):
        return None
    return 1 if visits.index(16) < visits.index(12) else -1


def forecast_return(info, tape):
    """Infer the sign without reading any sign field or later word."""
    w = front._words(info)[2]
    end = w[:, -1] // 3 % 3
    changed = (w // 27 != w // 3 % 3).any(1)
    return decode_return(
        tape["close"][2, 9],
        tape["close"][2, 10],
        tape["lab"][3, 11].tolist(),
        end[11] == 0,
        end[12] == 1,
        end[16] == 1,
        changed[12],
        changed[16],
    )


def prior12(info, tape, h):
    # Local comparisons at 12 only. Neither incoming packet labels nor roots.
    p = readout.project((info, tape, h), 12, 3)
    p["signs"].pop()
    return json.dumps(p, sort_keys=True, allow_nan=False)


def logratio(k, n, p, alt):
    return k * log(p / alt) + (n - k) * (log1p(-p) - log1p(-alt))


def binomial(k, n, p):
    if n == 0:
        return dict(positive=0, total=0, p=p)
    b = binomtest(k, n, p)
    return dict(
        positive=k, total=n, p=p, two_sided=b.pvalue, interval95=list(b.proportion_ci())
    )


def check_inputs(base, info, tape, h):
    """Reject an unintended change in the common preparation or the transfer."""
    ref, orig, signs = base
    for k in ("ballots", "faces", "initial_loads", "partners", "neighbors"):
        if info[k] != ref[k]:
            raise ValueError("opening changed")
    for name in ("lab", "lo", "hi"):
        np.testing.assert_array_equal(tape[name][:2], orig[name][:2])
    for name in ("rate", "close"):
        np.testing.assert_array_equal(tape[name][:3], orig[name][:3])
    for name in ("lo", "hi"):
        np.testing.assert_array_equal(
            np.delete(tape[name][2], predict.EDGES),
            np.delete(orig[name][2], predict.EDGES),
        )
    np.testing.assert_array_equal(
        tape["lo"][2] > tape["hi"][2], orig["lo"][2] > orig["hi"][2]
    )
    np.testing.assert_allclose(
        tape["lo"][2] + tape["hi"][2], orig["lo"][2] + orig["hi"][2], atol=1e-12, rtol=0
    )
    old, w = front._words(ref), front._words(info)
    np.testing.assert_array_equal(w[:2], old[:2])
    np.testing.assert_array_equal(h[0], signs[0])
    np.testing.assert_array_equal(np.delete(h[1], 11), np.delete(signs[1], 11))
    mesh = front.field.layout(info)
    np.testing.assert_array_equal(
        front._gains(mesh, w[:3], tape["lab"][:3]),
        front._gains(mesh, old[:3], orig["lab"][:3]),
    )
    before = h[1, 11] == 1
    expected = [16, 10, 12] if before else [12, 16, 10]
    if (
        tape["lab"][2, 11].tolist() != expected
        or tape["lab"][2, 12].tolist() != [11, 17, 13]
        or w[2, 11].tolist() != ([40, 40, 28] if before else [28, 10, 10])
        or w[2, 12].tolist() != [12, 40, 40]
    ):
        raise ValueError("wrong crossing")


def report():
    f = json.loads((predict.HERE / "predictions.json").read_bytes())
    base = prefix.load()["zero"]
    n = predict.N
    scores = {r: Counter() for r in predict.ROWS}
    before_read = defaultdict(set)
    duration, identities, cache = Counter(), set(), {}
    conditional = defaultdict(lambda: [0, 0])
    paths = Counter()
    for row, _, key, info, tape, h in run.load():
        if key not in cache:
            check_inputs(base, info, tape, h)
            # Discard every hand sign when tracking the other carrier.
            data = {k: tape[k] for k in ("lo", "hi", "lab")}
            release = carrier.forecast(info, data)
            cache[key] = (prior12(info, tape, h), forecast_return(info, tape), release)
        own, decoded, release = cache[key]
        panel = row.replace("Pi", "").replace("0", "")
        before_read[panel].add(own)
        duration[info["passes"]] += 1
        identities.add(key)
        gate, detector = int(h[1, 11]), int(h[2, 12])
        c = scores[row]
        c["first"] += int(gate > 0)
        c["second"] += int(detector > 0)
        c["joint"] += int(gate > 0 and detector > 0)
        c["return"] += int(decoded is not None)
        c["correct"] += int(decoded == detector)
        c["thread_miss"] += int(decoded == 1)
        path = (
            release["t"],
            release["j"],
            tuple(release["path"]),
            tuple(release["cancelled"] or []),
            release["like"],
        )
        paths[path] += 1
        if release["t"] == 12:
            y = int(h[11, release["j"]])
            if abs(y) != 1:
                raise ValueError("missing detector")
            group = conditional[
                (
                    row,
                    gate,
                    detector,
                    tuple(
                        release[k] for k in ("p", "stop3", "stop4", "stop34", "dephase")
                    ),
                )
            ]
            group[0] += 1
            group[1] += int(y == 1)

    rows = {}
    for row, c in scores.items():
        first, second, joint = c["first"], c["second"], c["joint"]
        q = f[row]
        rows[row] = dict(
            gate=binomial(first, n, q["gate"]),
            local=binomial(second, n, q["local"]),
            after_plus=binomial(joint, first, q["plus"]["native"]),
            after_minus=binomial(second - joint, n - first, q["minus"]["native"]),
            returns=c["return"],
            correct=c["correct"],
            thread_misses=c["thread_miss"],
        )
    gap = {
        a: scores[a + "0"]["second"] - scores[a + "Pi"]["second"]
        for a in ("signal", "quiet")
    }
    k, m = scores["signal0"]["joint"], scores["signal0"]["first"]
    clock = f["clock"]["minus"]
    alts = ("stop", "double", "loom", "dephase")
    alternatives = {
        a: logratio(scores["clock"]["second"], n, clock["native"], clock[a])
        for a in alts
    }
    moving = []
    ll = Counter()
    for (row, gate, detector, probs), (size, k7) in sorted(conditional.items()):
        p = probs[0]
        nulls = dict(
            zip(("stop3", "stop4", "stop34", "dephase"), probs[1:], strict=True)
        )
        moving.append(
            dict(
                row=row,
                gate=gate,
                detector=detector,
                n=size,
                positive=k7,
                p=p,
                controls=nulls,
            )
        )
        for a, b in nulls.items():
            ll[a] += logratio(k7, size, p, b)
    return dict(
        sha256=packet.digest(run.BOOK),
        durations={str(k): v for k, v in duration.items()},
        distinct=len(identities),
        local_prefixes={a: len(v) for a, v in before_read.items()},
        rows=rows,
        gaps=gap,
        phase_accuracy=(gap["signal"] + n) / (2 * n),
        phase_bound=exp(-(gap["signal"] ** 2) / n) if gap["signal"] > 0 else 1.0,
        time_only=dict(
            k=k,
            n=m,
            p_upper=binomtest(k, m, 0.495, alternative="greater").pvalue if m else None,
        ),
        clock_log_ratios=alternatives,
        clock_threshold=log(400),
        paths=[
            dict(
                t=p[0],
                receiver=p[1],
                path=list(p[2]),
                cancelled=list(p[3]),
                like=p[4],
                n=c,
            )
            for p, c in paths.items()
        ],
        moving_log_ratios=dict(ll),
        moving=moving,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
