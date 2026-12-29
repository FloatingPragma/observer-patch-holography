"""Run the occupied ring and its six three-payment meters on uninterrupted banks."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
IDENTIFY = run_path(str(HERE / "identify.py"))
F = IDENTIFY["F"]
prior = run_path(str(HERE.parent / "two_branches" / "acquire.py"))
S = prior["S"]
RING, RIM = prior["RING"], prior["RIM"]
mounted = prior["PROBE"]["mounted"]


def enroll():
    cases = {"blank": (0, [()] * 5)}
    for p in IDENTIFY["PAIRS"]:
        cases[f"held-{p[0]}{p[1]}"] = (0, [p] * 5)
    for k, (opening, p) in enumerate(IDENTIFY["ambiguous"](IDENTIFY["catalogue"]())):
        cases[f"four-{k}"] = (opening, [p] * 5)
    opening, p, alt = IDENTIFY["variable"]()
    cases["fixed"] = (opening, [p] * 5)
    cases["changed"] = (opening, [p] * 4 + [alt])
    for label, pair in (("last", (0, 0)), ("split", (0, 1))):
        steps = []
        for t in range(F["ROUNDS"]):
            steps.extend([(F["primer"](t),), pair])
        cases[label] = (610, steps)
    cases["silent"] = (2, [(0, 0)] * 20)
    return cases


def make_meter(mesh, ids, opening, capacity, rim_opening=(0,) * 6):
    """Return one occupied native meter. Each call runs the next local payment protocol."""
    exterior = [v for u, t in zip(RING, RIM, strict=True) for v in S.chart(t) if v != u]
    sites = [*RING, *RIM, *exterior]
    js = [ids[u] for u in sites]
    hand = np.zeros_like(mesh.hand)
    hand[js[:6]] = F["HANDS"][opening]
    hand[js[6:12]] = rim_opening
    stock = np.zeros_like(mesh.stock)
    stock[js[:12]] = 1
    bank = S.Settlement(replace(mesh, stock=stock, hand=hand)).advance()
    # Journal capacity for the full enrollment. Only explicit admissions below spend it.
    reserve = {j: 3 * capacity for j in js[:12]}
    bank = S.reserve(bank, reserve)

    def measure(sources):
        old = bank.debit + bank.credit
        S.advance_reserved(bank, [js[s] for s in sources], limit=0)
        # Six named issuers attempt until a full sweep refuses. Hold the catchers.
        while True:
            status = [int(mounted(bank, [j])) for j in js[:6]]
            assert set(status) <= {0, 8}
            if all(s == 8 for s in status):
                break
        cleared = bank.debit + bank.credit
        turns = []
        for j in js[6:12]:
            attempts = []
            while attempts.count(0) < 3:
                status = int(mounted(bank, [j]))
                assert status in (0, 8)
                attempts.append(status)
                if status == 8:
                    S.advance_reserved(bank, [j], limit=0)
            turns.append(attempts)

        def segment(a, b):
            return {
                str(i): bank.words(j)[a[j] : b[j]].tobytes().hex()
                for i, j in enumerate(js)
                if a[j] != b[j]
            }

        final = bank.debit + bank.credit
        assert int(final.sum() - old.sum()) == sum(int(final[j] - old[j]) for j in js)
        return dict(
            flight=segment(old, cleared), turns=turns, payment=segment(cleared, final)
        )

    return bank, measure


def acquire(width):
    mesh, ids, _ = prior["LAB"]["apparatus"](width)
    records = {}
    for name, (opening, steps) in enroll().items():
        steps = [tuple(range(6)), *steps]
        _, meter = make_meter(mesh, ids, opening, len(steps))
        panels = [meter(sources) for sources in steps]
        records[name] = dict(opening=opening, sources=steps, panels=panels)
    return records


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = acquire(4)
    assert data == acquire(6)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    archive = HERE / "books.json.gz"
    if sys.argv[1:] and not archive.exists():
        archive.write_bytes(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(archive.read_bytes())
    print(f"{len(data)} continuous native enrollments match on both collars.")
