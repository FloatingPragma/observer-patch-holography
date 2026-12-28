"""Two conditional C3 filters and a held-out, phase-sensitive reading."""

from cmath import exp
from math import cos, isclose, pi, sqrt


def columns(phase):
    amplitude = exp(1j * phase) / sqrt(2)
    return [[(1, amplitude, amplitude.conjugate())[(output - source) % 3] / 3
             for source in range(3)] for output in range(3)]


def read(phase):
    filt = columns(phase)
    rates = sorted(1 + sqrt(2) * cos(phase + 2 * pi * k / 3) for k in range(3))
    assert min(rates) > 0 and max(rates) < 3
    for k in range(3):
        mode = [exp(-2j * pi * k * j / 3) for j in range(3)]
        eigenvalue = (1 + sqrt(2) * cos(phase + 2 * pi * k / 3)) / 3
        for row, row_mode in zip(filt, mode):
            assert abs(sum(v * x for v, x in zip(row, mode)) - eigenvalue * row_mode) < 1e-12
    quotient = sum(x*x for x in rates) / sum(rates)**2
    assert isclose(quotient, 2 / 3)
    for output, row in enumerate(filt):
        for source, value in enumerate(row):
            assert isclose(abs(value)**2, 1 / 9 if source == output else 1 / 18)
    plus, minus = (abs((filt[1][0] + sign * 1j * filt[1][1]) / sqrt(2))**2
                    for sign in (1, -1))
    dephased = (abs(filt[1][0])**2 + abs(filt[1][1])**2) / 2
    assert isclose(dephased, 1 / 12) and isclose((plus + minus) / 2, dephased)
    return rates, plus, minus


if __name__ == '__main__':
    for phase in (0, pi / 18):
        eigenvalues, plus, minus = read(phase)
        _, reversed_plus, reversed_minus = read(-phase)
        assert isclose(plus, reversed_minus) and isclose(minus, reversed_plus)
        print(f'phase={phase:.8f}, response={eigenvalues}, P+={plus:.8f}, P-={minus:.8f}, contrast={plus-minus:.8f}')
