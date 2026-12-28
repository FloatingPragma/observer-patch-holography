"""Score three single mouths and the held pair on the detector's paid clock."""

from collections import deque
from fractions import Fraction as F
import gzip
from itertools import product
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from angular_aperture.read import decode


def flight(books, geometry):
    sends, receipts = decode(books, geometry["rosters"])
    src, end, payer, closer = [
        geometry[k] for k in ("source", "terminal", "last", "clock")
    ]
    assert sends.pop(closer) == [end]
    clock = receipts[end]
    assert clock in ([closer], [payer, closer])
    # No second grant was admitted before this flight settled. Each event of
    # the moving excess must continue from the previous recorded recipient.
    pending = {u: deque(events) for u, events in sends.items()}
    track = [src]
    while pending.get(track[-1]):
        track.append(pending[track[-1]].popleft())
    assert all(not events for events in pending.values())
    assert len(track) == 1 or track[1] == geometry["ring"][0]
    return tuple(track), len(clock) == 2


def det3(a):
    return sum(
        a[0][i]
        * (
            a[1][(i + 1) % 3] * a[2][(i + 2) % 3]
            - a[1][(i + 2) % 3] * a[2][(i + 1) % 3]
        )
        for i in range(3)
    )


def power(gram, mask):
    active = [i for i in range(3) if mask & 1 << i]
    return sum(gram[i][j] for i in active for j in active)


def run():
    data = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    atlas = json.loads(
        gzip.decompress((HERE.parent / "angular_aperture/books.json.gz").read_bytes())
    )
    assert all(atlas[k] == v for k, v in data.items() if k in atlas and k != "books")
    mouths, block = data["mouths"], data["block"]
    captures = {}
    for sector, sense in product(range(6), (1, -1)):
        key = f"{sector}/{sense}/"
        reference, hit = flight(atlas["books"][key + "open"], atlas)
        assert hit and reference[-2:] == (atlas["last"], atlas["terminal"])
        for mask in (*range(8), "released"):
            primary = mask != "released"
            selected = mask if primary else 5
            closed = set(data["shutters"]) - {
                u for i, u in enumerate(mouths) if selected >> i & 1
            }
            if primary:
                closed.add(block)
            first_stop = next(
                (n for n, u in enumerate(reference) if u in closed), len(reference) - 1
            )
            path, hit = flight(data["books"][key + str(mask)], data)
            assert path == reference[: first_stop + 1]
            assert hit == (path[-1] == data["terminal"])
            # Independent sector selection and detector credit read the same
            # admissions, with no route names or donor labels supplied at 160.
            captures[sector, sense, mask] = hit
    for mask in range(8):
        path, hit = flight(data["books"][f"dark/{mask}"], data)
        assert not hit and len(path) == 1
    denomin = 12
    hits = {
        mask: sum(captures[i, s, mask] for i, s in product(range(6), (1, -1)))
        for mask in (*range(8), "released")
    }
    prob = {mask: F(n, denomin) for mask, n in hits.items()}
    q = prob[1]
    assert prob[0] == 0 and prob[2] == prob[4] == q == F(1, 12)
    assert prob[3] == prob[6] == 2 * q
    # Stable scalar amplitudes in the real/imaginary plane. A and C can
    # each be real after B is taken imaginary. The two signs exhaust the
    # remaining freedom once both measured adjacent cross terms vanish.
    predictions = set()
    for sign in (-1, 1):
        vec = [(1, 0), (0, 1), (sign, 0)]
        gram = [[q * sum(x * y for x, y in zip(a, b)) for b in vec] for a in vec]
        assert det3(gram) == 0 and all(
            power(gram, m) == prob[m] for m in (0, 1, 2, 4, 3, 6)
        )
        predictions.add(power(gram, 5))
    assert predictions == {0, 4 * q} and prob[5] == 2 * q and prob[5] not in predictions
    # The real-plane cosine addition formula bounds the held normalized
    # cross term even when each calibrated cross term has magnitude <= eps.
    eps = F(1, 10)
    assert 1 - 2 * eps**2 == F(49, 50)
    assert {prob[0], prob["released"]} == predictions
    # Recover the Gram using all detector readings, then test the triple.
    gram = [
        [
            prob[1 << i]
            if i == j
            else (prob[(1 << i) | (1 << j)] - prob[1 << i] - prob[1 << j]) / 2
            for j in range(3)
        ]
        for i in range(3)
    ]
    assert gram == [[q * (i == j) for j in range(3)] for i in range(3)]
    assert det3(gram) == q**3 and all(power(gram, m) == prob[m] for m in range(8))
    # Sharpness of the intensity bound. These Gram matrices come from
    # equilateral unit phasors and three parallel unit phasors, respectively.
    equilateral = [[q if i == j else -q / 2 for j in range(3)] for i in range(3)]
    parallel = [[q] * 3 for _ in range(3)]
    share = F(2, 3)
    assert det3(equilateral) == det3(parallel) == 0
    assert all(
        share * power(equilateral, m) + (1 - share) * power(parallel, m) == prob[m]
        for m in range(8)
    )
    return dict(
        receiver=data["terminal"],
        sciencePayer=data["last"],
        closingPayer=data["clock"],
        mouths=mouths,
        independentBlock=block,
        fundedPerSetting=denomin,
        hits={str(k): v for k, v in hits.items()},
        realGram=[[str(e) for e in row] for row in gram],
        scalarForecast=sorted([int(p * denomin) for p in predictions]),
        separatedBy=str(min(abs(prob[5] - p) for p in predictions)),
        maximumFixedAmplitudeTripleShareOfSummedSingles=str(share),
        numberOfMatchedFundedPrefixes=len(captures),
        noLaunchBlanks=8,
    )


if __name__ == "__main__":
    result = json.dumps(run(), indent=2, sort_keys=True) + "\n"
    path = HERE / "readings.json"
    if sys.argv[1:] == ["--record"]:
        path.write_text(result)
    assert path.read_text() == result
    print(
        "Verified the held pair, scalar alternatives, intensity bound and paid controls."
    )
