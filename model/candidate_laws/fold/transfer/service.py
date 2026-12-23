"""Compare losing an answer with losing an orientation, on registered questions."""

from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
from itertools import product
import json

from .. import architecture, law, play, run
from ..frames import ports, turns

X, Y, Z = law.axes
SIGNS = (-1, 1)
ARMS = ("pass", "X", "Y", "Z", "turn X", "turn Y", "turn Z", "XY")
INPUT = (X, X, Z)
FILE = Path(__file__).with_name("measured.json")


def compose(g, h):
    return tuple(g[i] for i in h)


def frames():
    """Triples of commuting half turns from the oriented twelve ports."""
    halves = [g for g in turns if g != ports and compose(g, g) == ports]
    return sorted(
        {
            tuple(sorted((g, h, compose(g, h))))
            for g, h in product(halves, repeat=2)
            if g != h and compose(g, h) == compose(h, g)
        }
    )


def rotate(d, frame, turn):
    """Chart calibration from the three nonconstant signs of a four-group."""
    return tuple(x if turn in (ports, g) else -x for x, g in zip(d, frame, strict=True))


def fixed(*q):
    return (), (q,)


def script(arm, frame, *, matched=False):
    if arm not in ARMS:
        raise ValueError(arm)
    plan = [fixed(Z, Z, None)]
    if matched or arm.startswith("turn"):
        plan.append(fixed(None, None, X))
    if arm.startswith("turn"):
        # Coin at question 1 is hidden except from the chart controller.
        control = (1,)
        orientations = (frame["XYZ".index(arm[-1])], ports)
    else:
        if arm != "pass":
            for axis in arm:
                plan.append(fixed(law.axes["XYZ".index(axis)], None, None))
        control = ()
        orientations = (ports,)

    if matched:
        while len(plan) < 4:
            plan.append(fixed(None, None, X))
    plan.append(fixed(None, None, Z))
    parity = len(plan)
    plan.append((control, tuple((rotate(Z, frame, g), None, X) for g in orientations)))
    plan.append(fixed(None, None, (0, Q(4, 5), Q(3, 5))))
    plan.append(fixed(None, X, None))
    choices = tuple(
        (rotate((Q(3, 5), s * Q(4, 5), 0), frame, g), None, None)
        for g, s in product(orientations, SIGNS)
    )
    plan.append((control + (parity,), choices))
    return plan


def read(reset, tilt, other, last):
    """No prefix, hidden readings, parity, chart, labels or question count."""
    return reset * tilt * other * last


def reports(g, seed, questions, reverse):
    result = play.play(g, seed, INPUT, questions, reverse)
    rows = run.pack((law.key, q, hist) for q, hist in result)
    assert len(rows) == len(questions)
    signs = []
    for _, _, page in rows:
        a, b = page[0][1]
        assert a == b and len(page) == len(g.mesh[3])
        assert all(pair == (a, b) for _, pair in page)
        assert abs(a[0][12]) == 53
        signs.append(a[0][12] // 53)
    return (signs[-5], *signs[-3:]), sha256(run.encode(rows)).digest()


def release(g, seed, questions, reverse):
    results, digest = reports(g, seed, questions, reverse)
    return read(*results), digest


def collect():
    frame = frames()[0]
    output = {}
    for size, g in architecture.bind().items():
        reverse = size == 80
        start = 392000000 if reverse else 391000000
        digest = sha256()
        results = {}
        for i, arm in enumerate(ARMS):
            questions = script(arm, frame)
            count = 0
            for j in range(512):
                seed = start + 512 * i + j
                value, raw = release(g, seed, questions, reverse)
                if j == 0:
                    assert (value, raw) == release(g, seed, questions, not reverse)
                count += int(value == 1)
                digest.update(raw)
            results[arm] = count
        output[str(size)] = dict(positive=results, digest=digest.hexdigest())
    return output


def reconstruct(x, y, z, reset):
    return Q(x + y + z - 2 * reset, 512)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable replay checks")
    reports = collect()
    if FILE.exists():
        assert json.loads(FILE.read_text()) == reports
    else:
        with FILE.open("x") as f:
            print(json.dumps(reports, indent=2), file=f)
    for size, report in reports.items():
        p = report["positive"]
        print(size, p, reconstruct(p["X"], p["Y"], p["Z"], p["XY"]))
