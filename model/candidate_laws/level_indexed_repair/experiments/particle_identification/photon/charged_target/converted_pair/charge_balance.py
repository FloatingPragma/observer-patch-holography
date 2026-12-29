"""Which additive charge could the entire N-aperture receiver word identify?"""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
PAIR = run_path(str(HERE / "joint_star_read.py"))
N, Z, D, W, P = (PAIR[k] for k in ("N", "Z", "D", "W", "P"))
DOSES = {
    "idle": (),
    "D": (D,),
    "2Z": (Z, Z),
    "D+6P": (D,) + (P,) * 6,
    "2Z+5W": (Z, Z) + (W,) * 5,
    "N+2P": (N, P, P),
    "3Z": (Z,) * 3,
    "3D": (D,) * 3,
    "3W": (W,) * 3,
    "3N": (N,) * 3,
    "Z+D+W": (Z, D, W),
}


def take(width):
    rig = run_path(str(HERE / "paired_star.py"))
    drive = rig["DRIVE"]
    data = {}
    for case in ("blank", "flight", "last"):
        bank, ids, _, _, _ = drive["prepare"](width, 1, case, "V-first")
        data[case] = {
            name: rig["negative"](bank, ids, dose) for name, dose in DOSES.items()
        }
    return data


def verify(data):
    assert set(data) == {"blank", "flight", "last"}
    previous = PAIR["load"](HERE / "paired_star.json.gz")
    for case, row in data.items():
        assert row.keys() == DOSES.keys()
        assert row["idle"] == previous["trials"][f"1/{case}"]["cuts"]["final"][1]
        for name in ("3Z", "3D", "3W"):
            assert row[name] == row["N+2P"]
        assert row["3N"] == row["Z+D+W"]
        assert row["D"] == row["D+6P"] == row["2Z+5W"]
        assert row["D"] != row["2Z"]
        zero = PAIR["decode"](row["idle"])
        for name, dose in DOSES.items():
            assert (PAIR["decode"](row[name]) - zero) % 6 == sum(
                PAIR["H"].get(u, 0) for u in dose
            ) % 6
    print(
        "All 33 receiver words obey the funded whole-turn controls and the seven-grant balance."
    )


if __name__ == "__main__":
    path = HERE / "charge_balance.json.gz"
    if not __debug__ or sys.argv[1:] not in ([], ["--native"], ["--record"]):
        raise SystemExit(
            "Enable assertions. --native repeats both collars; --record creates a missing archive."
        )
    if sys.argv[1:]:
        data = take(3)
        assert data == take(4)
        raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
        if sys.argv[1:] == ["--record"] and not path.exists():
            with path.open("xb") as out:
                out.write(gzip.compress(raw, mtime=0))
        assert gzip.decompress(path.read_bytes()) == raw
    verify(PAIR["load"](path))
