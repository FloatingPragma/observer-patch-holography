"""Calibrated small deliveries with integer turns and a two-bit rim counter."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path

from .. import read as rim
from ... import read as pump

HERE = Path(__file__).resolve().parent
# Pulse order is earliest first. One unit is the difference of two rim turns.
WORDS = {
    0: (1,),
    1: (1, -1),
    2: (1, -1, 1),
    3: (1, -2, 2, -1),
    4: (1, 1, -1, 1, 1),
    5: (1, 0, -2, 2, 0, -1),
    6: (1, 0, -1, 0, 0, 1, -2),
    7: (2, 0, 0, -1, 1, 0, 0, -2),
    8: (1, -1, 0, 1, -1, 1, 0, -1, 1),
}
WEIGHTS = (Q(9, 20), Q(1, 10), Q(9, 20))


def price(x, y):
    return ((y - x) ** 2 + 5 * x * x) / 18


def advance(x, y):
    return (x + y) / 3, y - 2 * x


def energy_proof(word):
    # Evaluate at (2 + i sqrt(5))/3 by clearing successive denominators.
    # Every squared modulus times 3**n (not 9**n) is an integer by the
    # recurrence for cos(k theta). The odd-length exclusion is mod five.
    n = len(word) - 1
    a = b = 0
    for j, t in enumerate(word):
        a, b = 2 * a - 5 * b + t * 3**j, a + 2 * b
    norm = a * a + 5 * b * b
    assert norm % 3**n == 0
    unit = norm // 3**n
    if n % 2:
        assert 3**n % 5 in (2, 3) and all(t * t % 5 != 3**n % 5 for t in range(5))
    assert unit == 1 + n % 2
    return Q(unit, 3 ** (n + 1))


def launch(word):
    x = y = total = Q()
    peak = Q()
    for i, t in enumerate(word):
        if i:
            x, y = advance(x, y)
        # Read the electric and mixed terms before and after each impulse.
        total += t * (6 * x + 3 * t - y) / 9
        x += t
        peak = max(peak, total)
        assert total == price(x, y)
    assert total == energy_proof(word)
    return x, y, peak


def signals(word, age=0):
    x, y, _ = launch(word)
    for _ in range(age):
        x, y = advance(x, y)
    rows = []
    for w in WEIGHTS:
        rows.append((x, y, w))
        x, y = advance(x, y)
    e = energy_proof(word)
    moments = [
        sum(w * h(x, y) for x, y, w in rows)
        for h in (lambda x, y: x * x, lambda x, y: x * y, lambda x, y: y * y)
    ]
    assert moments == [9 * e / 5, 9 * e / 5, 54 * e / 5]
    return rows


def quantum(h, low, duty):
    # Signed displacements. Bound the weighted Hilbert-Schmidt norm of
    # the whole output difference, including every off-diagonal entry.
    # tr(M^2)/tr(M)^2 <= .501 on either calibrated single-rim receiver.
    for b in map(Q, ("16.50", "16.77")):
        for t in map(Q, ("2.186", "2.205")):
            ratio = 36 * t / (5 * b)
            assert (1 + ratio**2) / (1 + ratio) ** 2 < Q("0.501")
    # cosh u - 1 <= u^2/2 / (1-u^2/12). u^2 <= 4 h^2/low.
    c = 1 - h * h / (3 * low)
    assert c > 0
    # Lower sandwich by 1-duty or by the symmetric Gaussian mixture.
    floor = max(1 - duty, 1 - h / low)
    assert floor > 0
    # r log(1/r) increasing here. log(1/low)>7.6 by a rational tail.
    from math import factorial

    k = Q("7.6")
    assert (
        sum(k**i / factorial(i) for i in range(36))
        + k**36 / factorial(36) / (1 - k / 37)
        < 1 / low
    )
    return duty * 2 * Q("0.501") * h / (low * k * c * floor)


def stationary(e):
    # A signed pulse, then a private wait lottery at 0,1,2. The first
    # uncancelled coherence has number separation four. Bound distance to
    # the number-diagonal experiment. This is for a single bounded reading.
    assert Q("4.89") ** 2 < 24 and Q("12.2") ** 2 < 150
    return e**2 / (5 * Q("4.89") * (1 - e / Q("12.2")))


def certify(e, duty):
    # n0=(nu-1)/2, r=n0/(1+n0), a=(1-r)eta on the single-rim detector.
    L, U = Q("0.00047"), Q("0.007")
    low, high = map(Q, rim.bounds()["nu"])
    assert L < (low - 1) / (low + 1) and (high - 1) / (high + 1) < U
    h = e * 168 / 722
    assert h < Q("0.009")
    # Geometric blank with an independent compound Poisson addition.
    # Bounds on p1, p2, and survival at 3, uniform from zero to a=h.
    d3 = 3 * U * U + 3 * U * h + h * h / 2
    p1 = U + h
    p2 = U * U + 2 * U * h + h * h / 2
    p3 = U**3 + h * d3
    # Loss of log likelihood on merging n >= 3. Measured in units beta.
    clip = (U**3 + p1 * U * U + p2 * U + p3) / (1 - U) + U * d3 / ((1 - U) * 5)
    # Chi-square bound on the four retained probabilities. Divide the
    # changes by mean a. Use a/r <= h/L before maximizing over r.
    z = h / L
    chi = (
        1 / (1 - U - h)
        + 1 / (L * (1 - U))
        + (2 + z) ** 2 / (1 - U)
        + (3 + 3 * z + z * z / 2) ** 2 * U
    )
    err = clip + duty * chi * h / 5
    whole = quantum(h, L, duty)
    assert max(whole, err) < Q(1, 100)
    return dict(
        duty=str(duty),
        max_added_occupation=str(h),
        clip_ppm=ceil_million(clip),
        total_ppm=ceil_million(err),
        oscillator_ppm=ceil_million(whole),
        stationary_ppt=ceil_million(stationary(e) * 10**6),
    )


def ceil_million(q):
    return -((-q * 1000000) // 1)


def run(full=False):
    raw = (rim.HERE / "readings.json").read_bytes()
    data = json.loads(raw)
    if full:
        assert rim.run(True) == data
    p, C, A = pump.chart()
    d = C[:, 0] - C[:, 1]
    assert C.T * d == 6 * (A[:, 0] - A[:, 1])
    # Unit turns on these two faces return their stock labels exactly.
    source = json.loads((pump.HERE / "readings.json").read_bytes())
    assert source["manifest_sha256"] == data["manifest_sha256"]
    words = source["circuits"][:2]
    assert [c["face"] for c in words] == [77348, 77458]
    strokes = sum(len(c["positive_exchanges"]) for c in words)
    rows = []
    for delay, word in WORDS.items():
        assert delay + 1 == len(word)
        x, y, peak = launch(word)
        e = price(x, y)
        samples = signals(word)
        assert sum(w for _, _, w in samples) == 1
        rows.append(
            dict(
                waits=delay,
                turns=list(word),
                swaps=strokes * sum(map(abs, word)),
                peak_after_block=str(peak),
                energy=str(e),
                final=[str(x), str(y)],
                next_means=[str(x) for x, _, _ in samples],
            )
        )
    checks = [
        dict(waits=t, **certify(energy_proof(WORDS[t]), duty))
        for t, duty in ((2, Q(1, 1024)), (4, Q(1, 64)), (6, Q(1, 8)), (8, Q(1)))
    ]
    return dict(
        release=data["release"],
        run=data["run"],
        manifest_sha256=data["manifest_sha256"],
        rim_sha256=sha256(raw).hexdigest(),
        weights=list(map(str, WEIGHTS)),
        launches=rows,
        two_bit=checks,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Keep assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true")
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = run(args.full)
    if args.verify:
        assert result == json.loads((HERE / "readings.json").read_bytes())
        print("Verified the confined pulses, clock offsets and four-outcome bound.")
    else:
        print(json.dumps(result, indent=2))
