"""An exact exclusion for nonnegative costs per directed receipt."""

from collections import Counter
from pathlib import Path
from runpy import run_path

READ = run_path(str(Path(__file__).resolve().parent / "read.py"))

# Signed multipliers for the residual equations at 170 and 131 respectively.
# They are proof coefficients, not the weights of a proposed clock.
SIGNED = {
    "load106/A/0-14-27-29-31-44-46-50": (0, -617),
    "load106/A/0-14-27-29-31-44-46-71": (0, -302),
    "load106/A/0-14-27-29-31-46-50-71": (0, 164),
    "load106/A/0-14-29-31-44-46-50-71": (6, 0),
    "load106/A/0-5-12-14-25-44-50-71": (4, 614),
    "load106/B/0-14-27-29-31-44-46-50": (-5, 0),
    "load106/B/0-14-27-29-31-44-46-71": (-17, 0),
    "load106/B/0-14-27-29-31-46-50-71": (26, 0),
    "load106/B/0-5-12-14-25-27-44-50": (-110, 0),
    "load106/B/0-5-12-14-25-27-44-71": (-13, 0),
    "load106/B/0-5-12-14-25-27-50-71": (24, -59),
    "load106/B/0-5-12-14-25-44-50-71": (55, 0),
    "load77/A/0-14-27-29-31-44-46-50": (0, -47),
    "load77/A/0-14-27-29-31-44-46-71": (-10, 0),
    "load77/A/0-14-29-31-44-46-50-71": (0, 449),
    "load77/B/0-14-27-29-31-44-46-50": (49, 495),
    "load77/B/0-14-27-29-31-44-46-71": (-12, -664),
    "load77/B/0-5-12-14-25-27-44-50": (64, 196),
    "load77/B/0-5-12-14-25-27-44-71": (-2, -234),
    "load77/B/0-5-12-14-25-27-50-71": (-59, 0),
    "plain/A/0-14-27-29-31-44-46-50": (0, 177),
    "plain/A/0-14-29-31-44-46-50-71": (0, 161),
    "plain/A/0-5-12-14-25-27-44-50": (0, -151),
    "plain/A/0-5-12-14-25-27-44-71": (0, -549),
    "plain/A/0-5-12-14-25-27-50-71": (0, -54),
    "plain/A/0-5-12-14-25-44-50-71": (0, 185),
    "plain/B/0-14-27-29-31-44-46-50": (26, -11),
    "plain/B/0-14-27-29-31-44-46-71": (31, 553),
    "plain/B/0-14-27-29-31-46-50-71": (-6, -293),
    "plain/B/0-14-29-31-44-46-50-71": (1, 0),
    "plain/B/0-5-12-14-25-27-44-50": (-33, 0),
    "plain/B/0-5-12-14-25-27-44-71": (0, -77),
    "plain/B/0-5-12-14-25-27-50-71": (-53, 66),
    "plain/B/0-5-12-14-25-44-50-71": (36, 0),
}


def counts(w, cut):
    """One per receipt in the causal past, keyed by sender and receiver."""
    return Counter((v, u) for u, i in cut.items() for inc, v in w[u][: i + 1] if inc)


# Offset by the value at the first stop. Multiplication by 2/3 converts
# the integer increments to the two measured maximum path lengths.
CONTRAST = {
    (77, 100): 3,
    (100, 77): -3,
    (106, 77): -3,
    (260, 215): 9,
    (106, 143): 3,
    (219, 174): 5,
    (174, 219): 3,
}


def score(w, cut):
    return sum(
        weight * w[u][: cut.get(u, -1) + 1].count((1, v))
        for (v, u), weight in CONTRAST.items()
    )


def signed_control():
    numbers = Counter()
    c = READ["PATHS"]["C"]
    for size in (8, 9, 6, 7, 2, 3, 5, 4):
        if size >= 8:
            cases = READ["trials"](size)
        elif size >= 6:
            cases = c["trials"](size)
        else:
            cases = c["T"]["trials"](size)
        for _, w, _, _ in cases:
            # The four-entry rule checked against path lengths by paths.py
            # and check.py labels the same trials, independently of the score.
            short = any(READ["PATHS"]["flags"](w[170]))
            for cuts in READ["COUNTS"]["frontiers"](w):
                a, b, z = [score(w, q) for q in cuts]
                assert b - a == 9 and z - b == (36 if short else 39)
            numbers[short] += 1
    assert numbers == {True: 192, False: 2712}
    print("Signed contrast", numbers, flush=True)


def intermediate(w, row):
    # Test the signed rule between the prescribed stops with a second
    # reconstruction of the matched past, one individual entry at a time.
    order = READ["T"]["PEER"]["TEST"]["R"]
    pred = order["H"]["graph"](w, row["sink"])
    pulses = [(170, i) for i, x in enumerate(w[170]) if x == (1, 135)]
    totals = []
    for stop in pulses[1:8]:
        events = order["reached"](pred, stop)
        totals.append(
            sum(CONTRAST.get((w[u][i][1], u), 0) for u, i in events if w[u][i][0])
        )
    assert totals == [-3, 6, 17, 25, 19, 37, 42]


def main():
    contacts = [set(), set()]
    slack = [Counter(), Counter()]
    passes = Counter()
    used = set()
    for key, w, row, _ in READ["trials"](8):
        label = "/".join(key)
        used.add(label)
        if label == "load106/A/0-14-27-29-31-44-46-50":
            intermediate(w, row)
        lengths = READ["PATHS"]["lengths"](w)
        assert lengths[0] == lengths[1]
        first, later, total = lengths[0]
        assert first == 6 and later in (24, 26) and total == first + later
        n = later // 2
        control = []
        for i, cuts in enumerate(READ["COUNTS"]["frontiers"](w)):
            a, b, c = map(lambda q: counts(w, q), cuts)
            assert a <= b <= c
            early, late = b - a, c - b
            k = SIGNED.get(label, (0, 0))[i]
            for edge in early.keys() | late.keys():
                contacts[i].add(edge)
                residual = 3 * late[edge] - n * early[edge]
                slack[i][edge] += 150 * k * residual - 3 * abs(k) * early[edge]
            pair = [(77, 106), (106, 77)]
            control.append(tuple(sum(x[t] for t in pair) for x in (early, late)))
        assert control[0] == control[1]
        x, y = control[0]
        assert x > 0
        passes[key[0], 3 * y == n * x] += 1
    assert len(used) == 96 and SIGNED.keys() <= used
    assert contacts[0] == contacts[1]
    assert passes == {
        ("plain", True): 24,
        ("turn", True): 24,
        ("load77", False): 24,
        ("load106", False): 12,
        ("load106", True): 12,
    }
    for i, u in enumerate((170, 131)):
        coefficients = [abs(row[i]) for row in SIGNED.values() if row[i]]
        assert (len(coefficients), sum(coefficients)) == (22, (642, 6118)[i])
        assert len(contacts[i]) == 322
        assert len([e for e in contacts[i] if not set(e) & {170, 131}]) == 312
        least = min(slack[i][e] for e in contacts[i])
        assert least == (432, 213)[i] and least > 0
        print(u, "active directions", len(contacts[i]), "minimum coefficient", least)
    print("77 and 106", passes)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
    signed_control()
