"""Single positive P0 event after the eighth joined material mark."""

from flint import acb, arb, ctx


def turn(j):
    """Stay and move relative to incoming electric phase at detuning j/27."""
    h = arb(j) / 27
    g = arb.pi() / 4
    k = (g * g + h * h).sqrt()
    phase = acb(0, h - g).exp()
    return phase * acb(k.cos(), -h * k.sin() / k), phase * acb(0, g * k.sin() / k)


def coefficients():
    """Return I-lower probability, offset, swap/handedness gain, switch gain."""
    a, t = turn(1)
    b, u = turn(-1)
    c, v = turn(-2)
    _, w = turn(-3)
    to_i = abs(t * b * u) ** 2
    p_i = to_i * (abs(a) ** 2 + abs(t * c) ** 2)
    both = to_i * abs(v * w * u) ** 2
    left = a**2
    right = t * u * c * b**2 * acb(0, arb(8) / 27).exp()
    z = left * right.conjugate()
    offset = p_i - both * (abs(left) ** 2 + abs(right) ** 2)
    return p_i, offset, -both * z.real, -2 * both * z.imag


if __name__ == "__main__":
    with ctx.workprec(144):
        marginal, constant, correction, gain = coefficients()
        print("I, offset, correction, gain", marginal, constant, correction, gain)
        print(
            "uniform, inverse", constant + correction * 2 / 3 + gain * 4 / 9, 1 / gain
        )
