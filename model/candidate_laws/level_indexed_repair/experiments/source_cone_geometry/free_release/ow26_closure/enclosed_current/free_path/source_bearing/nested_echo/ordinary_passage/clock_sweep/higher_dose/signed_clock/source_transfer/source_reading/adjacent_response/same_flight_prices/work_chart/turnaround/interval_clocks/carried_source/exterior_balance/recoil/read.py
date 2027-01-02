"""Which measured balances and passages can serve as a recoil experiment?"""

from collections import Counter
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
BALANCE = run_path(str(HERE.parent / "read.py"))


def archived(folder, digest):
    raw = decompress((folder / "books.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == digest
    return json.loads(raw)


def check():
    # Rebuild every price, custody receipt, next door and unmounted probe.
    BALANCE["read"]()
    plain = archived(
        HERE.parents[1],
        "e0e5d42fcb52c34e6537d11a69372803c9f2d55ea763ddd43a52aec020b4240d",
    )
    assay = archived(
        HERE.parent, "95f35da59d2d07ff8d0598784bbf31f233fbc734e5ce956e665a663deff342c2"
    )
    roster = {int(u): v for u, v in {**plain["enrolled"], **assay["roster"]}.items()}
    sink = BALANCE["B"]["F"]["F"]["PRIOR"]["input_opening"]()[3]
    route = BALANCE["B"]["ROUTE"]
    visits = Counter()
    for label, arms in assay["cuts"].items():
        for arm, branch in arms.items():
            prior = [
                plain["cuts"][label]["prefix"],
                branch["suffix"],
                *(m["books"] for m in branch["meters"]),
            ]
            assert all("16" not in row and "33" not in row for row in prior)
            for home, trial in branch["probes"].items():
                buyer = int(home)
                trip, _ = route(buyer, trial["books"], roster, sink)
                parked = label == "first12" and arm == "parked"
                if buyer == 7:
                    start = [7, 0, 7] if parked else [7]
                    assert trip[: len(start) + 3] == start + [16, 33, 16]
                    visits[16] += 1
                else:
                    assert buyer == 52 and trip[:4] == [52, 33, 16, 33]
                    visits[33] += 1
                if label != "first12":
                    continue
                at = trip.index(12)
                if not parked:
                    assert trip[at - 1 : at + 2] == [25, 12, 27]
                    continue
                assert not branch["suffix"]
                meter = branch["meters"][2]
                assert (meter["feeder"], meter["target"]) == (27, 12)
                # Every full purchased turn places one payment at 12.
                word = bytes.fromhex(meter["books"]["27"])
                assert word.index(3) == 9 and roster[27][1][0] == 12
                assert 4 - word.index(3) // 3 == 1
                assert (at, trip.count(12)) == ({7: 27, 52: 22}[buyer], 1)
                assert trip[at - 2 : at + 2] == [{7: 14, 52: 0}[buyer], 5, 12, 5]
                assert trial["books"]["12"] == "0301"
                local = bytes.fromhex(trial["books"]["5"])
                assert local.count(0) == local.count(4) == 1 and bytes([0, 4]) in local
                visits[5] += 1
    assert visits == {16: 10, 33: 10, 5: 2}
    print(
        "Ten first turns in each direction at 16/33. Two parked returns at the measured balance at 12."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
