"""Coherent exchange-parity implication on the same sharp transition columns."""

import argparse
import json
from .measure import HERE, N, R, digest, forecast, sp, terminal, vertex, require


def outcomes(amplitudes, copied=False):
    bins = []
    for j in range(1, N // 2):
        a, b = amplitudes[j - 1], amplitudes[N - j - 1]
        direct = (a * a + b * b) / 2
        interference = 0 if copied else a * b
        bins.append([direct + interference, direct - interference])
    # The two opposite orientations share the same translation class.
    mid = amplitudes[N // 2 - 1] ** 2
    bins.append([mid / 2, mid / 2] if copied else [mid, 0])
    failure = 1 - sum(sum(pair) for pair in bins)
    require(
        failure >= 0 and min(min(pair) for pair in bins) >= 0, "invalid outcome law"
    )
    return bins, failure


def result():
    first = HERE / "readings.json"
    source = json.loads(first.read_text())
    K = sp.Matrix(source["joint"]).applyfunc(R)
    F = sp.Matrix(source["independent"]).applyfunc(R)
    _, _, frozen, contact = vertex(terminal(K, R(1)), terminal(F, R(1)))
    readings = []
    for setting in source["scales"]:
        mu = R(setting["mu"])
        require(
            3 * N**8193 * mu.q**8193 * 10**18 < int(N * mu.q + mu.p) ** 8193, "tail"
        )
        B = terminal(F, mu)
        amp = mu * terminal(K, mu)[0, :]
        bins, failure = outcomes(amp)
        copied, _ = outcomes(amp, True)

        def signed(values):
            return values[2][0] - values[2][1]

        actual = signed(bins)
        require(signed(copied) == 0 and actual > 0, "order coherence")
        rivals = []
        for t in (frozen, contact):
            x = mu * forecast(B, t)[0, :]
            # A rival extrapolation need not give a normalized detector.
            rivals.append(2 * x[2] * x[-3])
        if mu in (2, 4):
            require(min(abs(actual - v) for v in rivals) > R(1, 10**15), "tied rival")
        readings.append(
            dict(
                mu=str(mu),
                bins=[[str(x) for x in pair] for pair in bins],
                failure=str(failure),
                signed_three=str(actual),
                copied_three=str(signed(copied)),
                constant=str(rivals[0]),
                single=str(rivals[1]),
            )
        )
    return dict(
        inputs={
            p: digest(HERE / p) for p in ["PARITY.md", "parity.py", "readings.json"]
        },
        infinite_selector=readings,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--verify", action="store_true")
    mode.add_argument("--record", action="store_true")
    args = parser.parse_args()
    path = HERE / "parity.json"
    content = json.dumps(result(), indent=2) + "\n"
    if args.record:
        with path.open("x") as file:
            file.write(content)
    else:
        require(path.read_text() == content, "changed parity receipt")
    print("Checked full parity law and finite-selector error.")
