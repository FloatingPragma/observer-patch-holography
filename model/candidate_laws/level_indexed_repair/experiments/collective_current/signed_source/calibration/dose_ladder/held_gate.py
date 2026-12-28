"""Hold the full-message score fixed while testing its next unfitted loading."""

import argparse
from fractions import Fraction
import gzip
from hashlib import sha256
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from local_messages import BASES, digest, prepare_witness, read
from prefixes import ladders
from record_scan import read_exposure, readers, settle
from clock_readers.check import decode


def signature(compact, heard):
    messages = tuple((tuple(m["marks"]),tuple(m["pages"])) for m in heard)
    return compact,messages


def run():
    seed,donor=1879,34
    _,ids = ladders()
    compact = {i:sig for sig,i in ids.items()}
    archive = json.loads(gzip.decompress((HERE/"marginal-messages.json.gz").read_bytes()))
    by_trial = {(r["seed"],r["donor"],r["dose"],r["side"]):
                signature(compact[r["compact"]],r["heard"]) for r in archive}
    observed = set(by_trial.values())
    fit = (HERE/"message-scores.json").read_bytes()
    table = json.loads(fit)["both"]["example"]
    assert table["donor"] == [seed,donor]
    scale = {by_trial[tuple(row["example"])]:Fraction(row["value"]) for row in table["nonzero"]}
    changes = [scale.get(by_trial[seed,donor,n,"R"],0)-scale.get(by_trial[seed,donor,n,"L"],0)
               for n in range(1,13)]
    assert changes == [1,-1]*6
    opening,_=prepare_witness(seed)
    outlets,sides = readers(opening)
    cases = []
    for side,base in BASES.items():
        previous = None
        for n in (11,12,13):
            grants = base+[donor]*n
            bank = settle(opening,grants)
            _,books = read_exposure(opening,bank,outlets,sides,keep=True)
            _,_,tickets = decode(dict(dose=n,collectors=books))
            if previous is not None:
                assert previous.keys() < tickets.keys()
                (t,) = tickets.keys()-previous.keys()
                u = t[0]
                stamp = tickets[t]
                words = bank.words(u)[:stamp.entry].tobytes()
                journal,heard = read(opening,base,donor,n,u,words)
                sig = signature((seed,u,n if donor==u else 0,words),heard)
                if n == 12:
                    assert sig == by_trial[seed,donor,n,side]
                cases.append(dict(background=side,dose=n,ticket=t,entry=stamp.entry,
                                  credit=stamp.credit,words=words.hex(),heard=heard,
                                  journalSHA256=digest(journal),seen=sig in observed,
                                  score=str(scale.get(sig,0))))
            previous = tickets
    def shift(n):
        readings = {c["background"]:Fraction(c["score"]) for c in cases if c["dose"]==n}
        return readings["R"]-readings["L"]
    assert shift(12) == -1
    return dict(tableSHA256=sha256(fit).hexdigest(), enrolled=[seed,donor],
                oldShift=str(shift(12)),predictedShift="1",heldShift=str(shift(13)),cases=cases)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record",action="store_true")
    args=cli.parse_args()
    if not __debug__:
        cli.error("Verification requires assertions")
    report=run()
    raw=json.dumps(report,indent=2)+"\n"
    path=HERE/"held-gate.json"
    if args.record:
        path.write_text(raw)
    assert raw==path.read_text()
    print(report["oldShift"],report["predictedShift"],report["heldShift"],
          [(c["background"],c["seen"]) for c in report["cases"] if c["dose"]==13])
