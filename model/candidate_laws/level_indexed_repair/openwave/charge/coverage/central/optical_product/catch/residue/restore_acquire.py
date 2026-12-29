"""O tests the same seven workers by asking T and R on different copies."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
ACQ = run_path(str(HERE / "acquire.py"))
EXP, LAB, SITES, WORK = (ACQ[k] for k in ("EXP", "LAB", "SITES", "WORK"))
RECEIVER, K = 32670725, 32670726
MENU = [
    "",
    "D",
    "B",
    "X",
    "DDD",
    "B" * 8,
    "XXXBBB",
    "D" * 8,
    "X" * 15 + "B" * 31,
    "D" * 46,
    "XDD",
    "XXB",
    "DBBBBB",
    "DDBB",
]


def take(width, sense):
    cut, ids = EXP["prepare"](width, sense, "flight")
    assert len(cut.words(ids[RECEIVER])) == 0
    assert set(LAB["peers"](RECEIVER)) & set(WORK) == {SITES["R"]}
    assert K in LAB["peers"](RECEIVER) and set(LAB["peers"](K)).isdisjoint(WORK)
    workers = [ids[u] for u in WORK]

    def prices(bank):
        return {u: EXP["EXP"]["assay"](bank, ids, u) for u in WORK + [K]}

    def run(batch, drive):
        start = "NZDDD"
        bank = LAB["reserve"](
            cut,
            [ids[SITES[c]] for c in start + batch + drive * 240] + [ids[K]] * (3 * 241),
        )

        def pay(label):
            if label:
                LAB["admit"](bank, [ids[SITES[c]] for c in label], limit=0)
                EXP["RIG"]["FLUX"]["PHASE"]["clear"](bank, workers)

        def close():
            LAB["admit"](bank, [ids[K]] * 3, limit=0)
            for _ in range(3):
                assert LAB["ATTEMPT"](bank, ids[K])

        pay(start)
        pay(batch)
        close()
        for _ in range(240):
            pay(drive)
            close()
        assert not bank.remaining
        return bank.words(ids[RECEIVER]).tobytes().hex()

    return dict(
        before=prices(cut),
        books={drive: {batch: run(batch, drive) for batch in MENU} for drive in "TR"},
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = take(3, 1)
    for width, sense in ((4, -1), (3, -1), (4, 1)):
        print("Checking collar", width, "sense", sense, flush=True)
        assert data == take(width, sense)
    path = HERE / "restore.json.gz"
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Matched both drive ends on both collars and both optical circulations.")
