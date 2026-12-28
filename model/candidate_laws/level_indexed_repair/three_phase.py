"""Exact ternary modular pointer transition from the funded five-source clock suite."""

def bright(prepared, elapsed, orientation, exit_label):
    powers = [
        (k * (prepared + orientation * elapsed - exit_label)) % 3 for k in range(3)
    ]
    coeffs = [powers.count(i) for i in range(3)]
    a, b = coeffs[0] - coeffs[2], coeffs[1] - coeffs[2]
    # |a + b*omega|^2 = a^2 - ab + b^2. Divide by 9 for normalized vectors.
    value = a * a - a * b + b * b
    assert value in (0, 9)
    return value == 9
