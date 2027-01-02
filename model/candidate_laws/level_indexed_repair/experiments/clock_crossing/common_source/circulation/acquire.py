"""Run a pair of opposed grants on the unmodified Level 0 service."""

import argparse
from hashlib import sha256
from itertools import product
import json
import lzma
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "survey" / "collect.py"))
C = LAB["C"]
K = LAB["LAB"]
WORKERS = C["WORKERS"]
READERS = 4, 19
CODES = ["".join(c) for c in product("AB", repeat=3)]+["ABBABAABBAAB"]


def digest(entries):
    h = sha256()
    for entry in entries:
        entry.pop("latestForeignCredit", None)
        h.update(json.dumps(entry, sort_keys=True, separators=(",", ":")).encode()+b"\n")
    return h.hexdigest()


def capture(prepared, ids, code, reverse, paired, readers=READERS, expanded=True):
    opening = K["Settlement"](prepared).advance(reverse=reverse)
    assert opening.settled and (opening.stock[:38] == 1).all()
    prefix = [opening.words(i).tobytes().hex() for i in ids]
    bank = K["reserve"](opening, {i: 3*len(code) for i in ids})
    cuts = []
    for letter in code:
        order = (1, 37) if letter == "A" else (37, 1)
        for supply in ({order[0]: 1}, {order[1]: 1},
                       {u: 3-int(u in order) for u in WORKERS}):
            K["advance_reserved"](bank, {ids[u]: n for u, n in supply.items()}, reverse=reverse)
            assert bank.settled and (bank.stock[:38] == 1).all()
            cuts.append([len(bank.words(i)) for i in ids])
    assert not bank.remaining
    tape = [bank.words(i).tobytes().hex() for i in ids]
    if not paired:
        return prefix, cuts, tape
    columns = [bank.front[j, :LAB["measured"](bank.words(ids[u]).tobytes())].tolist()
               for j, u in enumerate(readers)]
    result = dict(code=code, tape=tape, cuts=cuts, columns=columns, digest=bank.fingerprint())
    if expanded:
        result["ordinary"] = [digest(bank.journal(i)) for i in ids]
    return result


def run(flip, reverse):
    opts, a = C["equip"](63452, flip)
    mounted, ids = LAB["register"](a, *READERS)
    results = []
    for code in CODES:
        prefix, cuts, tape = capture(a, list(WORKERS), code, reverse, False)
        trial = capture(mounted, ids, code, reverse, True)
        assert trial["cuts"] == cuts and trial["tape"] == tape
        assert all(w.startswith(prev) for prev, w in zip(prefix, tape, strict=True))
        results.append(trial)
    return dict(law=K["VERSION"], options=opts, names=[a.address(u) for u in WORKERS],
                graph=a.near[:38].tolist(), sink=a.sink, intake=a.priority[:38].tolist(),
                tape=prefix, trials=results)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true", help="create the archive if missing")
    archive = HERE / "opposed.json.xz"
    write = parser.parse_args().record
    results = []
    for flip in (False, True):
        data = run(flip, False)
        assert data == run(flip, True)
        results.append(data)
        print(flip, len(data["trials"]), flush=True)
    raw = json.dumps(results, sort_keys=True, separators=(",", ":")).encode()
    if write and not archive.exists():
        with archive.open("xb") as out:
            out.write(lzma.compress(raw))
    assert raw == lzma.decompress(archive.read_bytes())
    print(sha256(raw).hexdigest(), archive.stat().st_size)
