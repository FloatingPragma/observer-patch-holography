"""Repeat two paid local detector interventions on seed-1499 grant 15."""
import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[1]
sys.path[:0] = [str(LAW/"observer_trials"), str(LAW)]
from continuation import advance_reserved, reserve
from engine import prepare, Settlement
from reacquire import books, snapshot

MARKER = (72,2,581)
DETECTORS = {51:(76,0,551), 103:(138,1,514)}
TURN = LAW/"experiments/matter_clock/turn-books.json.gz"


def run_arm(cut, reference, detector):
    requested = ([] if reference is None else [reference]) + ([] if detector is None else [detector])
    bank = reserve(cut,requested)
    start = snapshot(bank)
    if reference is not None:
        advance_reserved(bank,[reference],limit=0)
    pulse = None
    if detector is not None:
        payer, side, count = DETECTORS[detector]
        pos = int(bank.credit[detector]+bank.debit[detector])
        incoming = 3 + bank.priority[detector].tolist().index(payer)
        base = int(bank.start[detector])
        counted = int(np.count_nonzero((bank.tape[base:base+pos] & 7) == incoming))
        assert counted == bank.sent[payer,side] == count - 1
        pending = False
        while not bank.settled and pulse is None:
            advance_reserved(bank,limit=1)
            end = int(bank.credit[detector]+bank.debit[detector])
            for index in range(pos,end):
                op = int(bank.tape[base+index]) & 7
                if pending:
                    if op < 3:
                        assert index+1 == end
                        pulse = dict(home=detector, afterEntry=end, credit=int(bank.credit[detector]),
                                     forwardedTo=int(bank.near[detector,op]))
                        advance_reserved(bank,[detector],limit=0)
                    pending = False
                if op == incoming:
                    counted += 1
                    pending = counted == count
            pos=end
    advance_reserved(bank)
    assert bank.settled and np.all(bank.stock[bank.a.active]==1)
    return dict(reference=reference, detector=detector, pulse=pulse, local=books(bank,start))


def run():
    source=json.loads(gzip.decompress(TURN.read_bytes()))
    mesh=prepare(level=202,placement=1,seed=1499,stock=4,reverse_priority=True)
    cold=Settlement(mesh).advance()
    assert cold.fingerprint()==source["root"]
    shell=[int(v) for u in (0,2) for v in mesh.near[u]]
    cut=reserve(cold,shell+[0]*15)
    del cold
    advance_reserved(cut,shell)
    for _ in range(14):
        advance_reserved(cut,[0])
    assert cut.settled and np.all(cut.stock[mesh.active]==1)
    pre=snapshot(cut)
    advance_reserved(cut,[0],limit=1)
    while cut.sent[MARKER[:2]] < MARKER[2]:
        assert not cut.settled
        advance_reserved(cut,limit=1)
    assert books(cut,pre)==source["prefix"]
    assert np.array_equal(np.flatnonzero(cut.stock[:mesh.sink]>1),[49])
    arms={}
    for ref, label in [(None,"original"),(72,"reference"),(49,"mixed")]:
        for detector in ([51] if ref==49 else [None,51,103]):
            name=f"{label}-{detector or 'shut'}"
            arm=run_arm(cut,ref,detector)
            if detector is None:
                assert arm["local"]==source["withheld" if ref is None else "localGrant"]
            arms[name]=arm
            print(name,arm["pulse"],flush=True)
    return dict(turnSHA256=sha256(TURN.read_bytes()).hexdigest(), cold=source["root"],
                trigger=MARKER,sink=mesh.sink,arms=arms)


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--write",action="store_true")
    args=ap.parse_args()
    raw=json.dumps(run(),separators=(",",":")).encode()
    held=HERE/"books.json.gz"
    if args.write:
        held.write_bytes(gzip.compress(raw,mtime=0))
    else:
        assert gzip.decompress(held.read_bytes())==raw
