"""Read both meters on the silent family, the diagnostic train and two controls."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[2]
PLAN = json.loads((HERE / "PREREG.json").read_bytes())
SKY = LAW / "experiments/tidal_shape/registration/sky"
KEYS = [(pr, 0, 0, c, 113, 118) for pr in (False, True) for c in (0, 1)]


def capture():
    for name, digest in PLAN["sha256"].items():
        assert sha256((LAW / name).read_bytes()).hexdigest() == digest, name
    lib = run_path(str(SKY / "drives.py"))
    panel = lib["PANEL"]
    rows = panel["records"]()
    initial = json.loads(decompress((SKY / "drives.json.gz").read_bytes()))
    saved = {tuple(r[:6]): (r, q[0]) for r, q in zip(rows, initial, strict=True)}
    results = {}
    reader = run_path(str(HERE / "probes.py"))

    def inspect(key, bank, idx, reverse):
        from continuation import advance_reserved, reserve

        loc = [int(idx[i]) for i in lib["T"]["U"]]

        def positions(b):
            return [int(b.credit[i] + b.debit[i]) for i in loc]

        def new(b, cuts):
            return [
                b.words(u)[k:].tobytes().hex() for u, k in zip(loc, cuts, strict=True)
            ]

        cuts = positions(bank)
        bank.advance(reverse=reverse)
        assert bank.settled and new(bank, cuts) == saved[key][1]
        assert all(bank.stock[u] == 1 for u in loc)
        records = []
        i, j = int(idx[40]), int(idx[21])
        side = int(i == bank.a.bea)
        assert i in (0, bank.a.bea)
        origin = int(bank.credit[i])
        assert bank.known[i, side] == origin
        for segments, watch in reader["programs"](key[3]):
            trial = reserve(bank, [int(idx[u]) for part in segments for u in part])
            pieces = []
            marks = []
            for part in segments:
                cuts = positions(trial)
                for u in part:
                    deposit = [int(idx[u])]
                    if watch:
                        while deposit or not trial.settled:
                            count = int(trial.credit[j])
                            advance_reserved(trial, deposit, limit=1, reverse=reverse)
                            deposit = []
                            if trial.credit[j] > count:
                                assert trial.credit[j] == count + 1
                                marks.append(int(trial.known[j, side]) - origin)
                    else:
                        advance_reserved(trial, deposit, reverse=reverse)
                    assert trial.settled
                pieces.append(new(trial, cuts))
            assert not trial.remaining
            records.append([pieces, marks])
        if reverse:
            assert records == results[key]
        else:
            results[key] = records
            print(key, "captured", flush=True)

    for row in lib["T"]["acquire"](
        jobs=KEYS, orders=panel["orders"], stop_at=panel["stop"], after=inspect
    ):
        assert row == saved[tuple(row[:6])][0]
    return [[key, *results[key]] for key in KEYS]


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record creates an absent file only.")
    raw = json.dumps(capture(), separators=(",", ":")).encode()
    print(len(raw), sha256(raw).hexdigest(), flush=True)
    target = HERE / "probes.json.gz"
    if sys.argv[1:]:
        with target.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(target.read_bytes()) == raw
