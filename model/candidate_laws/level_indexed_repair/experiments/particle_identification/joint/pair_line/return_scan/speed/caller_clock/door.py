"""Change an idle door in the preparation and assay its next actual payment."""

from contextlib import contextmanager
from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import argparse

HERE = Path(__file__).resolve().parent
C = run_path(str(HERE / "acquire.py"))
SPEED, LAB = C["SPEED"], C["LAB"]
J, X, R = C["J"], C["X"], C["R"]


@contextmanager
def opening_turn(x, turn):
    simulator = LAB["SP"]
    original = simulator["Settlement"]

    def make(mesh):
        if turn:
            hand = mesh.hand.copy()
            hand[x] = (int(hand[x]) + turn) % 3
            mesh = replace(mesh, hand=hand)
        return original(mesh)

    simulator["Settlement"] = make
    try:
        yield
    finally:
        simulator["Settlement"] = original


def take(width):
    exposures = json.loads(
        gzip.decompress((HERE.parent / "books.json.gz").read_bytes())
    )
    cells = {}
    sense, reverse = 1, 0
    _, ids, _ = SPEED["mount"](width, sense, "flight", "V-first")
    x = ids[X]
    for arm in SPEED["CLOCKS"]:
        for source, turn in (
            ("return", 0),
            ("direct", 0),
            ("direct", 1),
            ("direct", 2),
        ):
            name = f"{sense}/{arm}/{reverse}/{source}/1"
            with C["capture_continuation"]() as banks, opening_turn(x, turn):
                result = SPEED["exposure"](width, sense, arm, reverse, source, 1)
            assert json.loads(json.dumps(result)) == exposures[name]
            (parent,) = banks
            charts = {}
            tagged = C["follow"](parent, ids, True, charts, True)
            assert C["stripped"](tagged) == C["follow"](
                parent, ids, True, charts, False
            )
            # The job on X's copy may be concurrent with the disposal from R.
            # Verify the first fresh X issue and its opposite end in the paid books.
            bank = LAB["reserve"](parent, [x])
            old = bank.credit + bank.debit
            bank.mask[x] |= 8
            LAB["admit"](bank, [x])
            assert bank.settled
            words = C["words_after"](bank, old, ids)
            cells[f"{arm}/{source}/{turn}"] = dict(
                charts=charts, stages=tagged, work=words
            )
    return cells


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("width", type=int, choices=(8, 12))
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Enable assertions.")
    data = take(args.width)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    file = HERE / f"door-{args.width}.json.gz"
    if args.record:
        with file.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(file.read_bytes()) == raw
    print("Twelve races with the idle X door controlled and its next job witnessed.")
