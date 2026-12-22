"""Recover the two updates from nine count pairs and predict a tenth.

The forward table uses the L0 turn geometry. The inverse uses only joint
probabilities, the two observed setting names and the competing exit rates.
The equal-count determinant uses five pairs. Work in interval
arithmetic throughout and round only for displaying the checks.
"""

from math import comb

from flint import acb, arb, arb_mat, ctx

from model.candidate_laws.duet.openwave.flight.certificate import adj, geometric


BITS = 256
PRICES = (3, 3.5, 6, 19)


def table(Q, sign, end=7, mode="ready"):
    """Joint law given launch. k includes the last ready, w counts all waits.

    total[k,w,j] includes the chance of strict exit with setting j. ground and
    next further require a ground tag or a subsequent ready answer respectively.
    Neither readout selects on the other. Q is the price carried into home 4.
    """
    if end not in (3, 7) or sign not in (-1, 1):
        raise ValueError("Use receiver 3 or 7 and launch sign +1 or -1")
    if mode not in ("ready", "question", "silent", "erased"):
        raise ValueError("Unknown phase control")
    with ctx.workprec(BITS):
        Q = arb(Q)
        if not Q >= 3 or not (2 * Q).is_integer():
            raise ValueError("Expected a half-unit price at or above 3")
        beta = arb(1) / 16
        gamma = (3 + arb(5).sqrt()) / 2
        d = ((gamma - 3) * beta).exp()
        strict = 13 * d / 165
        h = 4 * strict + (6 * d / 165 if Q > 3 else 0)
        p, q = [((score - Q) * beta).exp() for score in (0, 1)]
        half = (-beta / 2).exp()
        # After the strict swap home 4 has 3.5 and the receiver has Q + .5.
        # Tags 0,3 leave equal ground and upper weights. Tags 1,2 are excited.
        next_ground = half * (p + ((gamma - Q) * beta).exp()) / 2
        next_excited = half * q
        _, g, turns, proj = geometric()
        launched = turns[5][int(sign < 0)] * g
        parts = [m * launched for m in proj[:2]]
        mass = [(adj(v) * v)[0, 0].real for v in parts]
        total, ground, following = {}, {}, {}
        for j in (0, 1):
            # Home 4 is the first participant on 4-7 and the second on 3-4.
            turn = turns[0][j] if end == 7 else turns[1][1 - j]
            a, b = [(adj(g) * turn * v)[0, 0] for v in parts]
            for k in range(1, 5):
                for w in range(5 - k):
                    weight = comb(k + w - 1, w) * (1 - h) ** (k - 1) * strict
                    u, v = [r**k * (1 - r) ** w for r in (p, q)]
                    t = mass[0] * u + mass[1] * v
                    y = abs(a) ** 2 * u + abs(b) ** 2 * v
                    if mode != "erased":
                        steps = {"ready": k, "question": k + w, "silent": 0}[mode]
                        phase = acb(0, -beta * steps).exp()
                        y += 2 * (a.conjugate() * b * phase).real * (u * v).sqrt()
                    z = next_excited * t + (next_ground - next_excited) * y
                    assert 0 < y < t and 0 < z < t
                    total[k, w, j] = t * weight
                    ground[k, w, j] = y * weight
                    following[k, w, j] = z * weight
        return dict(
            h=h,
            strict=strict,
            d=d,
            calibration=d * half,
            total=total,
            ground=ground,
            next=following,
        )


def _columns(u, v):
    return arb_mat([[u[0], v[0]], [u[1], v[1]]])


def inverse(t, detector="ground"):
    """Infer simultaneously the two rotations and their attenuations.

    No probabilities of the other detector or the population table enter.
    A singular result has no inferred angular rate.
    """
    with ctx.workprec(BITS):
        y = {
            (k, w, j): prob
            / (comb(k + w - 1, w) * (1 - t["h"]) ** (k - 1) * t["strict"])
            for (k, w, j), prob in t[detector].items()
        }

        def z(k, w):
            return [y[k + 1, w, j] + y[k, w + 1, j] - y[k, w, j] for j in (0, 1)]

        # Either population alone gives zero. Two settings read two real
        # coordinates of the remaining cross term in an unknown common basis.
        D = _columns(z(1, 0), z(2, 0))
        result = dict(
            det=D.det(),
            equal_age=_columns(z(2, 0), z(1, 1)).det(),
            same_ready=_columns(z(1, 0), z(1, 1)).det(),
        )
        if result["det"].contains(0):
            return result
        inv = D.inv()
        A = _columns(z(2, 0), z(3, 0)) * inv
        B = _columns(z(1, 1), z(2, 1)) * inv
        ab, cd = A.det(), B.det()
        assert ab > 0 and cd > 0
        # det A = p q and det B = (1-p)(1-q). Recover the two reply rates.
        s = 1 + ab - cd
        delta = (s * s - 4 * ab).sqrt()
        p, q = (s - delta) / 2, (s + delta) / 2
        assert 0 < p < q < 1
        ca, cb = A.trace() / (2 * ab.sqrt()), B.trace() / (2 * cd.sqrt())
        return dict(
            **result,
            A=A,
            B=B,
            p=p,
            q=q,
            cos_ready=ca,
            cos_wait=cb,
            step=ca.acos(),
            gap=(q / p).log(),
        )


def _same(x, y):
    error = x - y
    assert error.contains(0) and abs(error) < arb("1e-42")


def withheld(t, detector):
    """Fit without (1,3) at either setting. Predict its joint probabilities."""
    with ctx.workprec(BITS):
        data = {k: p for k, p in t[detector].items() if k[:2] != (1, 3)}
        assert len(data) == 18
        h, c = t["h"], t["strict"]
        r = inverse({"h": h, "strict": c, detector: data}, detector)
        # In joint units c*z11 and c*z12 have no extra factor at k=1.
        # At k=2, w=1,2 divide by 2(1-h), 3(1-h), respectively.
        z11 = arb_mat(
            [
                [data[2, 1, j] / (2 * (1 - h)) + data[1, 2, j] - data[1, 1, j]]
                for j in (0, 1)
            ]
        )
        z12 = r["B"] * z11
        prediction = [
            z12[j, 0] + data[1, 2, j] - data[2, 2, j] / (3 * (1 - h)) for j in (0, 1)
        ]
        return r, prediction


def _rates(t):
    """Independent calibration from the stop counts alone."""
    h, j = t["h"], t["strict"]
    m1, m2, m3 = [t["total"][k, 0, 0] / (j * (1 - h) ** (k - 1)) for k in (1, 2, 3)]
    assert m2 > m1 * m1
    s = (m3 - m2 * m1) / (m2 - m1 * m1)
    delta = (s * s - 4 * (s * m1 - m2)).sqrt()
    return (s - delta) / 2, (s + delta) / 2


def verify():
    """Check the native and altered instruments with both signs and all prices."""
    if not __debug__:
        raise RuntimeError("Enable assertions")
    examples = []
    with ctx.workprec(BITS):
        for Q in PRICES:
            for sign in (1, -1):
                t = table(Q, sign)
                p, q = _rates(t)
                # The per-setting strict hazard measures a ready reply at
                # price 3. A sharp upper answer at 4 after strict gives 3.5.
                d = 165 * t["strict"] / 13
                price = 2 * (d / t["calibration"]).log()
                checks = [
                    table(Q, sign, mode=m) for m in ("question", "silent", "erased")
                ]
                axial = table(Q, sign, end=3)
                for detector in ("ground", "next"):
                    r, prediction = withheld(t, detector)
                    for j, estimate in enumerate(prediction):
                        _same(estimate, t[detector][1, 3, j])
                    _same(r["p"], p)
                    _same(r["q"], q)
                    _same(r["step"], price)
                    _same(r["gap"], price)
                    _same(r["cos_wait"], 1)
                    _same(r["same_ready"], 0)
                    assert abs(r["det"]) > arb("3.62e-14")
                    assert abs(r["equal_age"]) > arb("2.48e-14")
                    identity = arb_mat([[1, 0], [0, 1]])
                    for x in (r["B"] / r["B"].det().sqrt() - identity).entries():
                        _same(x, 0)
                    trial = inverse(checks[0], detector)
                    _same(trial["step"], price)
                    _same(trial["cos_wait"], trial["cos_ready"])
                    _same(trial["equal_age"], 0)
                    assert not trial["same_ready"].contains(0)
                    for control in (checks[1], checks[2], axial):
                        contrast = inverse(control, detector)
                        _same(contrast["det"], 0)
                        assert "step" not in contrast
                    examples.append(
                        dict(
                            Q=Q,
                            sign=sign,
                            detector=detector,
                            withheld=[float(x) for x in prediction],
                            first=float(t[detector][1, 0, 0] / t["total"][1, 0, 0]),
                            **{
                                key: float(r[key])
                                for key in (
                                    "det",
                                    "equal_age",
                                    "p",
                                    "q",
                                    "step",
                                    "gap",
                                    "cos_wait",
                                )
                            },
                        )
                    )
    return dict(
        bits=BITS,
        cases=len(examples),
        withheld_count=sum(len(r["withheld"]) for r in examples),
        examples=examples,
        minimum_det=min(abs(r["det"]) for r in examples),
        minimum_equal_age=min(abs(r["equal_age"]) for r in examples),
    )


if __name__ == "__main__":
    import json

    print(json.dumps(verify(), indent=2))
