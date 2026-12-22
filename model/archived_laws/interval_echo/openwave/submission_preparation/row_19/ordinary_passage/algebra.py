"""Integer certificate for the two passage effects on every admitted head coherence."""

from itertools import product


def zeros(n, m):
    return [[0] * m for _ in range(n)]


def eye(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def times(a, b):
    out = zeros(len(a), len(b[0]))
    for i, line in enumerate(a):
        for j, v in enumerate(line):
            if v:
                for k, w in enumerate(b[j]):
                    if w:
                        out[i][k] += v * w
    return out


def native_matrices():
    """4 h_exchange, 2 h_contrast and 2 times the unit-magnitude projector."""
    words = list(product(range(3), repeat=2))
    labels = list(product(range(2), range(-2, 3)))
    # Columns of sqrt(2) times the native write. Its image is reducing for G.
    columns = []
    for a, b in words:
        n = a + b
        columns.append(
            [
                9 * labels.index((c, a - b))
                + words.index((n // 2 + c * (n % 2), n // 2 + (1 - c) * (n % 2)))
                for c in range(2)
            ]
        )
    complement = [[2 * v for v in row] for row in eye(90)]
    for pair in columns:
        for i in pair:
            for j in pair:
                complement[i][j] -= 1
    h, cost, unit = (zeros(99, 99) for _ in range(3))
    for j, (a, b) in enumerate(words):
        h[j][j] += 2
        h[words.index((b, a))][j] -= 2
        cost[j][j] = 2 * (a - b) ** 2
        unit[j][j] = 2 * int(abs(a - b) == 1)
    for i, row in enumerate(complement):
        c, d = labels[i // 9]
        flip = 9 * labels.index((c, -d)) + i % 9
        for j, q in enumerate(row):
            h[9 + i][9 + j] = q - complement[flip][j]
            cost[9 + i][9 + j] = d * d * q
            unit[9 + i][9 + j] = int(abs(d) == 1) * q
    return words, labels, h, cost, unit


def certificate(kappa):
    words, labels, h, cost, unit = native_matrices()
    twice = [
        [2 * int(i == j) - v for j, v in enumerate(row)] for i, row in enumerate(h)
    ]
    if kappa % 2:
        signed = [
            [int(i == j) - v for j, v in enumerate(row)] for i, row in enumerate(unit)
        ]
        twice = times(twice, signed)
    assert times(twice, twice) == [[4 * v for v in row] for row in eye(99)]
    heads = [0] + [i + 1 for i, (_, d) in enumerate(labels) if abs(d) == 1]
    effects = []
    for q in (1, 2):
        gram = zeros(5, 5)
        for a, b in ((0, q), (q, 0)):
            ci = words.index((a, b))
            co = words.index((b, a))
            for out in range(11):
                amp = [twice[9 * out + co][9 * head + ci] for head in heads]
                for i, x in enumerate(amp):
                    for j, y in enumerate(amp):
                        gram[i][j] += x * y
        effects.append(gram)  # 8 times the direction-balanced effect
    blank = [[8 * int(i == j == 0) for j in range(5)] for i in range(5)]
    assert effects[1] == blank
    target = [row.copy() for row in blank]
    for i in range(1, 5):
        for j in range(1, 5):
            c, d = labels[heads[i] - 1]
            c2, d2 = labels[heads[j] - 1]
            target[i][j] = (
                2
                * int(c == c2)
                * (int(d == d2) + (1 if kappa % 2 else -1) * int(d == -d2))
            )
    assert effects[0] == target
    for i, hi in enumerate(heads):
        for j, hj in enumerate(heads):
            # Compare 8 H_empty against the entire recovered source operator, not just its mean.
            h8 = 2 * h[9 * hi][9 * hj] + 4 * kappa * cost[9 * hi][9 * hj]
            occupied = 8 * int(i == j) - effects[1][i][j]
            delta = 2 * (effects[0][i][j] - effects[1][i][j])
            recovered = (
                (kappa + 1) * occupied - delta
                if kappa % 2
                else kappa * occupied + delta
            )
            assert h8 == recovered
    # For any number of doubles, endpoint words belong to the four even-load inputs.
    # Arbitrary coin coherences and both reversal parities are included in this block test.
    for hi in heads[1:]:
        c, d = labels[hi - 1]
        flip = 1 + labels.index((c, -d))
        for a, b in product((0, 2), repeat=2):
            col = 9 * hi + words.index((a, b))
            for row in range(99):
                assert h[row][col] == 2 * (
                    int(row == col) - int(row == 9 * flip + col % 9)
                )
                assert cost[row][col] == 2 * int(row == col)
    return dict(
        head_basis=["blank", *[list(labels[i - 1]) for i in heads[1:]]],
        single_effect_times_eight=effects[0],
        double_effect_times_eight=effects[1],
    )
