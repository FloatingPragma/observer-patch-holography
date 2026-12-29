"""First arrivals from the exterior of the gravity survey on its original bank."""

from array import array
from pathlib import Path
import gzip
import json
import runpy
import sys

HERE = Path(__file__).resolve().parent
SURVEY = HERE.parents[5] / "transverse_survey/reciprocal_beams/boundary_range"
LAB = runpy.run_path(str(SURVEY / "six_receivers/acquire_modes.py"))
RING, GATES = LAB["RING"], LAB["GATES"]
DOSE = 512


def run(source, caller, closed):
    bank = LAB["reserve"](source, {caller: DOSE})
    near = bank.near.tolist()
    hands = bank.hand.tolist()
    sink = bank.a.sink
    ring = set(RING)
    flights = []
    for _ in range(DOSE):
        mark = LAB["checkpoint"](bank)
        LAB["advance_reserved"](bank, [caller], limit=0)
        path = array("i")
        u = caller
        while True:
            path.append(u)
            v = near[u][hands[u]]
            hands[u] = (hands[u] + 1) % 3
            if v in ring or v == sink or closed:
                break
            u = v
        LAB["pay"](bank, path)
        flights.append(LAB["since"](bank, mark))
    assert not bank.remaining
    return flights


def acquire():
    data = {}
    for seed, placement in ((1501, 0), (1502, 3)):
        cold = LAB["Settlement"](
            LAB["prepare"](202, seed=seed, stock=4, reverse_priority=True)
        ).advance()
        source = LAB["settle"](
            cold, LAB["grants"](placement, LAB["SWITCHES"], "location")
        )
        assert (source.stock[source.a.active] == 1).all()
        assert (
            LAB["since"](source, LAB["checkpoint"](cold))
            == LAB["archive"](seed)["modes"]["location"]["runs"][str(placement)][
                "words"
            ]
        )
        data[f"{seed}/{placement}"] = {
            mode: {gate: run(source, gate, mode == "closed") for gate in GATES}
            for mode in ("open", "closed")
        }
    return data


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    raw = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as writer:
            writer.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("All exterior releases and their parked controls match the archive.")
