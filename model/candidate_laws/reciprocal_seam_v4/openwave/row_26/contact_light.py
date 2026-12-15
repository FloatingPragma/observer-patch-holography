"""A calibrated zero at P, and the active electric comparison at the same port."""

from math import comb, factorial
from pathlib import Path
import json

from flint import arb, arb_mat, ctx

from . import outside_words as outside

OUT = Path(__file__).with_suffix(".json")
N = 17


def pulse_geometry():
    """Use one circulation on the face touched by GH and missed by P0 and HV."""
    d, lap, s, r, _, h = outside.light.chart()
    face = 2
    assert s[face] == 1 and r["P0"][face] == h[face] == 0
    assert 3 * (r["P0"].T * d * s)[0] == 1
    # The chart has only a principal minor of the Laplacian. A balanced
    # local displacement cancels the kick on precisely the two P0 faces.
    for e in (-1, 0, 1, 3, 4, 5):
        incident = e * lap[:, face]
        p = e * (5 * s - 2 * r["P0"]) / 3
        assert sum(p) == 0
        residual = p - incident / 3
        assert all(not r["P0"][j] or residual[j] == 0 for j in range(s.rows))


def reply(dxy, e, variance=18):
    """Gaussian mean of the change of terminal charge and its time integral."""
    D, X, Y = dxy
    g = arb.pi() / 4
    shift = arb(2 * e - 1) / 216
    var = arb(variance) / 108**2
    moments = [arb(1), shift]
    for j in range(1, 2 * N + 2):
        moments.append(shift * moments[-1] + j * var * moments[-2])

    def power(j, offset):
        return sum(
            comb(j, k) * g ** (2 * (j - k)) * moments[2 * k + offset]
            for k in range(j + 1)
        )

    err = 4**N * (
        2 * (2 * power(N, 0) + power(N, 2)) / factorial(2 * N + 2)
        + power(N, 0) / factorial(2 * N + 1)
    )
    assert err < arb("1e-31")
    q = t = arb(0, err)
    for j in range(N):
        v = power(j, 0)
        a = (
            2
            * (-4) ** j
            * (g * g * D * v - 2 * g * X * power(j, 1))
            / factorial(2 * j + 2)
        )
        b = (-4) ** j * (-2 * g * Y * v) / factorial(2 * j + 1)
        q += a + b
        t += a / (2 * j + 3) + b / (2 * j + 2)
    return q, t


def launch(triple, z):
    base = [arb(1), arb(1) / 3, arb(1) / 3, arb(1) / 3, arb(1) / 9 - 2 * z, arb(0)]
    return outside.flatten(triple * arb_mat([[x] for x in base]))


def rounded(x):
    assert x.rad() < arb("1e-24")
    return round(float(x), 14) + 0.0


def report():
    pulse_geometry()
    origin = outside.n.reg
    with ctx.workprec(160):
        _, triple = outside.instruments()
        arms = {}
        change = []
        for name, z in (
            ("selected", arb(1) / 18),
            ("blank", 0),
            ("remaining", -arb(1) / 9),
        ):
            dxy = launch(triple, z)
            responses = {e: reply(dxy, e) for e in (-1, 0, 1, 3, 4, 5)}
            q, t = responses[0]
            taps = [(responses[b - 1][1] - responses[b + 1][1]) / 18 for b in (0, 4)]
            change.append(taps)
            arms[name] = dict(
                sharp_native_transfer=rounded(reply(dxy, 0, 0)[0]),
                joint_terminal=rounded(q),
                joint_integrated=rounded(t),
                joint_ratio=rounded(q / t),
                P0_signed_at_bias_0_4=list(map(rounded, taps)),
            )
        diff = [a - b for a, b in zip(change[0], change[-1], strict=True)]
        assert diff[0] < arb("-2.606e-7") and diff[1] > arb("9.047e-8")
        return dict(
            release=origin.RELEASE,
            manifest_sha256=origin.DIGEST,
            scope="One GH visit after seven unobserved visits. The simultaneous light test uses the proposed split.",
            receiver=list(outside.light.PORTS["P0"]),
            arms=arms,
            selected_minus_remaining_at_bias_0_4=list(map(rounded, diff)),
            combined_half_difference=rounded((diff[0] - diff[1]) / 2),
        )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
