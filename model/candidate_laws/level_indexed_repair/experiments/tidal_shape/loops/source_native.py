"""Compare a fixed collar, its removal and an isolated dispatch at 12."""
from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
T = run_path(str(HERE.parents[1]/"source_cone_geometry/free_release/ow26_closure/enclosed_current/free_path/source_bearing/nested_echo/ordinary_passage/clock_sweep/higher_dose/signed_clock/source_transfer/source_reading/adjacent_response/same_flight_prices/work_chart/source_meter/source_profile/exterior_flights/bearings/two_stars/repeated/intervals/turns/acquire.py"))
A, S = T["A"], T["SOURCE"]
RING = (5,12,27,46,31,14)


def experiment():
    data = {}
    for mesh, rev, name, base in S["openings"]():
        collar = set(RING).union(*(map(int,mesh.near[h]) for h in RING))
        cut = base.credit+base.debit
        row = {}
        for label, funds in (("collar",dict.fromkeys(sorted(collar),7)),
                             ("inside",dict.fromkeys(RING,7)),("two",{12:2})):
            bank = A["reserve"](base,funds)
            A["advance_reserved"](bank,funds,reverse=rev)
            assert bank.settled and not bank.remaining
            for i,q in funds.items():
                assert bank.funding_log[i,int(cut[i])][-1]==q
            words = S["P"]["suffix"](bank,cut)
            row[label] = dict(grants={str(i):q for i,q in funds.items()},words=words,
                              loss=int(bank.stock[mesh.sink]-base.stock[mesh.sink]))
        used = set().union(*(d["words"] for d in row.values()))
        row["roster"] = {i:[mesh.near[int(i)].tolist(),mesh.priority[int(i)].tolist()] for i in used}
        row["start"] = {i:[int(v[int(i)]) for v in (base.credit,base.debit,base.stock,base.hand)] for i in used}
        row["sink"] = mesh.sink
        assert data.setdefault(name,row)==row
    return data


if __name__=="__main__":
    if not __debug__ or sys.argv[1:] not in ([],["--record"]):
        raise SystemExit("Enable assertions. --record writes once.")
    path = HERE/"source.json.gz"
    raw = json.dumps(experiment(),sort_keys=True,separators=(",",":")).encode()
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(gzip.compress(raw,mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("All nine purchases repeat under both native orders.")
