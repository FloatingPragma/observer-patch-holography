"""Drive to settlement first. Where does the next unmarked 1940 launch actually go?"""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
DRIVE = run_path(str(HERE / "drive.py"))
LAB, EXP, READ, JOINT, A, N = (
    DRIVE[k] for k in ("LAB", "EXP", "READ", "JOINT", "A", "N")
)
STOP = 32676984


def take(width):
    trials = {}
    for turn in (1, -1):
        for mode in ("separate", "V-first", "C-first", "no-V", "no-C"):
            mesh, ids, starts = DRIVE["mount"](width, turn, "flight", mode)
            assert starts == [1940]
            cold = LAB["SP"]["Settlement"](mesh).advance()
            assert cold.settled and not cold.credit.any()
            doses = (
                ((0, 0), (0, 5), (3, 5), (4, 0), (4, 5))
                if mode == "separate"
                else ((3, 5),)
            )
            for a, n in doses:
                drive = [ids[A]] * a + [ids[N]] * n
                launch = [ids[1940]]
                bank = LAB["reserve"](cold, drive + launch)
                LAB["admit"](bank, drive)
                assert bank.settled
                before = LAB["book"](bank)
                opening = EXP["assay"](bank, ids, STOP)
                LAB["admit"](bank, launch)
                assert bank.settled
                after = EXP["assay"](bank, ids, STOP)
                words = JOINT["words_since"](bank, ids, before)
                route = READ["path_of"](words, 1940)
                prefix = EXP["RIG"]["serialize"](words, route)
                trials[f"{turn}/{mode}/{a}/{n}"] = [before, prefix, opening, after]
    return trials


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = take(3)
    assert data == take(4)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "reversed.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(path.read_bytes())
    print(len(data), "reversed admissions agreed on both collars.")
