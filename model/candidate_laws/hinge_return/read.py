"""Readers use directed receipts only. Arrays are indexed by arrival, home and lane."""

from fractions import Fraction as Q


def back(words, screen, h):
    """Words received by this home's three neighbours, in this home's order."""
    return tuple(words[screen.across[h, k], screen.back[h, k]] for k in range(3))


def sign(x):
    if not x:
        raise ValueError("A first word cannot be zero")
    return 1 if x > 0 else -1


def first(screen, book, h):
    outgoing = back(book[0], screen, h)
    if len(set(map(abs, outgoing))) != 1:
        raise ValueError("First outgoing strengths disagree")
    count = 6 - abs(outgoing[0])
    if count not in (3, 4, 5):
        raise ValueError("Invalid launch reading")
    return int(count), tuple(map(sign, outgoing))


def echoes(screen, original, changed, h, k):
    """Separate the emitter's second input from the relay's delayed return."""
    z = screen.across[h, k]
    orientation = tuple(map(sign, back(original[0], screen, h)))
    incident = original[0, h, k] - changed[0, h, k]
    if not incident:
        raise ValueError("Missing signal")
    if any(
        original[t, h, i] != changed[t, h, i]
        for i in range(3)
        if i != k
        for t in (0, 1)
    ):
        raise ValueError("Another lane changed at the relay")
    tail = (original[1, h, k] - changed[1, h, k]) / incident

    def output(t):
        values = []
        for i, (a, b) in enumerate(
            zip(back(original[t], screen, h), back(changed[t], screen, h), strict=True)
        ):
            values.append(orientation[i] * (a + b if i == k else a - b) / incident)
        return tuple(values)

    prompt = output(1)
    later = output(2)
    return (
        prompt,
        tail,
        later,
        tuple(y - tail * x for x, y in zip(prompt, later, strict=True)),
    )


def audit(screen, book, h):
    """Calibration ends with first return. Subsequent outputs are held out."""
    q, signs = first(screen, book, h)
    p = Q(2, q)

    def common(t):
        incoming = book[t - 1, h]
        out = back(book[t], screen, h)
        values = {x + sgn * y for x, sgn, y in zip(incoming, signs, out, strict=True)}
        if len(values) != 1:
            raise ValueError("The listeners disagree on the common reply")
        return values.pop()

    u = common(1)
    held = []
    memoryless = []
    for t in range(2, len(book)):
        incoming = book[t - 1, h]
        u = p * (sum(incoming) + sum(book[t - 2, h])) + (1 - 3 * p) * u
        measured = back(book[t], screen, h)
        for x, s, y in zip(incoming, signs, measured, strict=True):
            held.append(s * (u - x) == y)
            memoryless.append(s * (p * sum(incoming) - x) == y)

    # Recover the retained total power without inspecting a retained word.
    stored = 3 * q * q
    for t, words in enumerate(book):
        stored -= sum(x * x for x in back(words, screen, h))
        if stored < 0:
            raise ValueError("More power returned than was available")
        if q == 3 and stored:
            raise ValueError("Apparent storage at an unmodified relay")
        if q > 3:
            # Compute the common retained output from outgoing and incoming means.
            # At the first send the caller supplies the launch convention.
            if t == 0:
                stored_word = Q(6)
            else:
                stored_word = common(t) - stored_word
            if (q - 3) * stored_word**2 != stored:
                raise ValueError("Inconsistent power balance")
        stored += sum(x * x for x in words[h])
    return q, held, memoryless
