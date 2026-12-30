"""Buy the twelve next jobs after one reader's complete clock intake."""

from pathlib import Path
from runpy import run_path
import ctypes
import gzip
import json
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
SP = run_path(str(HERE.parent / "acquire.py"))
K = run_path(str(HERE.parents[2] / "orbit_work/acquire.py"))["KERNEL"]
CASES = {"0/0/0": (0, 0, 0), "4/0/4": (4, 0, 4), "off/off/off": (None, None, None)}


def purchase(parent, u, bonus):
    bank = K["fork"](parent)
    view = K["View"](*(getattr(bank, k).ctypes.data for k in K["FIELDS"]))

    def act(*command):
        arr = np.asarray(command, dtype=np.int32)
        return K["native"]().mounted(ctypes.byref(view), bank.a.sink, bank.a.bea,
                                     bank.front.shape[1], arr.ctypes.data, len(arr))

    opening = bank.credit + bank.debit
    if bonus:
        assert act(-u-1, 1) == 0
    bids = []
    for _ in range(12):
        code = act(u)
        assert code in (0, 8)
        bids.append(code)
        if code == 8:
            assert act(-u-1, 1) == 0 and act(u) == 0
    def name(i):
        return str(2*int(bank.a.names[i//2]) + i%2)
    pages = {name(i): bank.words(i)[opening[i]:].tobytes().hex()
             for i in np.flatnonzero(bank.debit + bank.credit != opening)}
    assert sum(len(bytes.fromhex(w)) for w in pages.values()) == 24
    return [bids, pages]


def release(reverse, setting):
    disc, xy, _, orbits, motors, _ = SP["layout"](202, 0)
    table = SP["RIG"]["TABLE"]
    bank, coords, _ = SP["PROBE"]["prepare"](
        SP["ACQ"]["TEMPLATE"], (202, 0, False, 0), reverse, changes=(),
        hands=tuple(tuple(h for h, _ in lane) for lane in table),
        counts=tuple(n for _, n in table[0]))
    early = []
    for orbit, phase in zip(orbits, setting, strict=True):
        if phase is not None:
            for j in (-2, -1):
                i = (phase + j) % 8
                result = SP["ACQ"]["PAY"](bank, coords[xy[orbit[i]]])
                assert result and tuple(map(int, result[:2])) == (disc.sparse(orbit[i]), disc.sparse(orbit[(i+1)%8]))
                early.append(result)
    science = bank.credit + bank.debit
    prefix, cuts = {}, {}
    for orbit, motor in zip(orbits, motors, strict=True):
        u = coords[xy[orbit[0]]]
        incoming = 3 + list(bank.priority[u]).index(coords[xy[motor]])
        label = str(disc.sparse(orbit[0]))
        prefix[u] = (label, incoming, int(science[u]))
        cuts[label] = []
    while min(map(len, cuts.values())) < 3:
        assert not bank.settled
        bank.advance(limit=1, reverse=reverse)
        for u, (label, signal, start) in list(prefix.items()):
            pos = len(bank.words(u))
            if len(cuts[label]) < 3 and any(w%8 == signal for w in bank.words(u)[start:]):
                cuts[label].append([int(pos-science[u]), purchase(bank,u,False), purchase(bank,u,True)])
            prefix[u] = (label, signal, pos)
    bank.advance(reverse=reverse)
    assert bank.settled
    words = {label: bank.words(u)[science[u]:].tobytes().hex() for u,(label,_,_) in prefix.items()}
    return dict(early=early, words=words, cuts=cuts)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = {str(rev): {k: release(rev, arm) for k, arm in CASES.items()} for rev in (0, 1)}
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    file = HERE / "books.json.gz"
    if sys.argv[1:] and not file.exists():
        with file.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(file.read_bytes()) == raw
    print("54 clock cuts and 54 added-grant controls repriced on both collar runs combined.")
