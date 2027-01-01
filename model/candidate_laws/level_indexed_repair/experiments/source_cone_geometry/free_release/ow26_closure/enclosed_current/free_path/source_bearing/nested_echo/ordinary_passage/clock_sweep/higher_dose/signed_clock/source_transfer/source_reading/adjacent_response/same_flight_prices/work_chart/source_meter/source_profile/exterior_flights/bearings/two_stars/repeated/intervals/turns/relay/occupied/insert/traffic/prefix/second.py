"""Take both local snapshots at U34, then change only later admissions."""
from gzip import compress, decompress
from hashlib import sha256
from itertools import product, islice
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
L = run_path(str(HERE / "acquire.py"))
LAB, BASE, step = L["LAB"], L["BASE"], L["step"]


def snapshot(b, ends=None):
    return {str(u): list(islice(b.journal(u), None if ends is None else len(ends[str(u)])))
            for u in (0, 33)}


def capture():
    scans = {False: {}, True: {}}
    for native, tagged in zip(BASE["S"]["sources"](), BASE["peer_sources"](33), strict=True):
        mesh, reverse, name, src, _ = native
        idx, order, label, peer = tagged
        assert (name, reverse) == (label, order)
        if name not in LAB["SHORT"]:
            continue
        BASE["same_books"](src, peer, idx)
        panel = {}
        for early, x, y, z in product((True, False), (0, 1), (0, 1), (0, 1)):
            def purchase(a, b):
                return {u: n for u, n in ((52, a), (54, b)) if n}

            def run(source, ids, tagged):
                b, cuts, _ = LAB["prepare"](source, ids, reverse, early, {52: 1, 54: 2}, 33)
                log = [snapshot(b)] if tagged else []
                for g in (purchase(x, y), purchase(0, z)):
                    h = ids[16]
                    prev = int(b.credit[h])
                    step(b, g, limit=2, reverse=reverse)
                    assert b.credit[h] == prev+3 and b.words(h)[-1] == 5
                    if tagged:
                        log.append(snapshot(b))
                step(b, purchase(1-x, 2-y-z), reverse=reverse)
                assert not b.remaining and b.settled
                for saved in log:
                    assert snapshot(b, saved) == saved
                return b, log

            b, _ = run(src, range(mesh.sink+1), False)
            twin, cuts = run(peer, idx, True)
            BASE["same_books"](b, twin, idx)
            # Earlier snapshots are exact prefixes. Keep their lengths.
            limits = [{u: len(hist) for u, hist in cut.items()} for cut in cuts]
            words = BASE["S"]["P"]["suffix"](b, src.credit+src.debit)
            marks = [cut["0"][-1]["latestForeignCredit"] for cut in cuts]
            print(name, reverse, early, x, y, z, marks, flush=True)
            panel[f"{int(early)}/{x}/{y}/{z}"] = dict(
                words=words, limits=limits, books=cuts[-1], loss=int(b.stock[-1]-src.stock[-1]))
        scans[reverse][name] = panel
    assert scans[False] == scans[True] and set(scans[False]) == LAB["SHORT"]
    return json.dumps(scans[False], sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record writes a new archive.")
    raw = capture()
    target = HERE / "second.json.gz"
    if sys.argv[1:]:
        with target.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(target.read_bytes()) == raw
    print(sha256(raw).hexdigest())
