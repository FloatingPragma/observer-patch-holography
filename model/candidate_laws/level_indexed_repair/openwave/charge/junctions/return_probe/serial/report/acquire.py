"""Two-way funded reporting after both observers probe one continuing bank."""

import argparse
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from reading import TURN, HELDPATH, candidates, infer, measure, menu, receive  # noqa: E402

sys.path.insert(0, str(HELDPATH.parents[4]))
from engine import Settlement  # noqa: E402
from opening import prepare  # noqa: E402
from continuation import advance_reserved, reserve  # noqa: E402


def pages(bank, begin):
    return [bank.words(u)[begin[u] :].tobytes().hex() for u in range(38)]


def shoot(cold, src, control, cal, dictionary, alternating):
    # Reserve enough capacity at each endpoint for both fixed-price transmissions.
    grants = {0: (25 if alternating else TURN) + 22 * TURN, 1: 25 + 20 * TURN}
    if src is not None:
        assert src not in (0, 1)
        grants[src] = 1
    bank = reserve(cold, grants)
    baseline = cold.debit + cold.credit
    if src is not None:
        advance_reserved(bank, [src])

    def grant(u, n):
        mark = int(bank.debit[u] + bank.credit[u] - baseline[u])
        advance_reserved(bank, {u: n})
        assert bank.settled
        return mark

    def local(u):
        return bank.words(u)[baseline[u] :].tobytes()

    def cast(sender, recipient, code, bits=6):
        marks = []
        for shift in reversed(range(bits)):
            bit = (code >> shift) & 1
            for window in range(2):
                marks.append(grant(recipient, TURN))
                if window == bit:
                    grant(sender, TURN)
        marks.append(grant(recipient, TURN))
        return marks

    if alternating:
        probes = [[], []]
        for _ in range(25):
            for hub in (0, 1):
                probes[hub].append(grant(hub, 1))
    else:
        probes = [[grant(0, 1) for _ in range(TURN)], [grant(1, 1) for _ in range(25)]]
    background = 0 if alternating else measure(cal, 1, 0)[0]
    feasible = [
        candidates(local(u), probes[u], u, background, dictionary) for u in (0, 1)
    ]
    code = min(feasible[1])
    if control == "flipped":
        code ^= 1
    elif control == "substitute":
        code = next(i for i, w in enumerate(dictionary[1]) if w == dictionary[1][31])
    m0 = cast(1, 0, code)
    received, _ = receive(local(0), m0, measure(cal, 0, 0)[1], measure(cal, 0, 1)[1])
    answer = infer(dictionary, feasible[0], received)
    m1 = cast(0, 1, answer)
    returned, _ = receive(local(1), m1, measure(cal, 1, 1)[1], measure(cal, 1, 0)[1])
    ack = cast(1, 0, int(returned in feasible[1]), bits=1)
    assert not bank.remaining
    return dict(
        source=src,
        control=control,
        pages=pages(bank, baseline),
        grants={
            str(u): [
                [int(pos - baseline[u]), list(values)]
                for (site, pos), values in bank.funding_log.items()
                if site == u
            ]
            for u in (0, 1)
        },
        probeMarks=probes,
        reportMarks=[m0, m1, ack],
    )


def collect(seed):
    cold = Settlement(prepare(0, seed=seed, placement=1, stock=4)).advance()
    baseline = cold.debit + cold.credit
    cal = {}
    for u in (0, 1):
        bank = reserve(cold, {u: TURN})
        advance_reserved(bank, {u: TURN})
        cal[str(u)] = pages(bank, baseline)
    reference = menu(seed)
    alternate = seed == 6000
    setups = (
        [(16, "honest"), (19, "honest")]
        if alternate
        else [
            (28, "honest"),
            (31, "honest"),
            (None, "honest"),
            (28, "flipped"),
            (28, "substitute"),
        ]
    )
    return dict(
        seed=seed,
        calibrations=cal,
        cases=[shoot(cold, s, c, cal, reference, alternate) for s, c in setups],
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--record", action="store_true")
    a = ap.parse_args()
    raw = json.dumps(
        [collect(seed) for seed in (5007, 6000)], sort_keys=True, separators=(",", ":")
    ).encode()
    p = HERE / "books.json.gz"
    if a.record:
        p.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(p.read_bytes()) == raw
    print("Verified seven complete two-way reporting trials.")
