"""Forecast complete original and reply paths using opening work bids and free-flight books."""
from collections import defaultdict
import json
from pathlib import Path
from runpy import run_path
import sys

HERE=Path(__file__).resolve().parent
P=run_path(str(HERE.parent/"source_meter/forecast.py"))
F=P["P"]["F"]
TURNERS=(18,35)


def words(walk,roster):
    tape=defaultdict(bytearray)
    for u,v in zip(walk,walk[1:]):
        tape[u].append(roster[u][0].index(v))
        tape[v].append(3+roster[v][1].index(u))
    return {str(u):ops.hex() for u,ops in tape.items()}


def make():
    stock,hands,doors,sink,_=P["opening"]()
    route=F["BASE"]["local_route"]
    question=route(5,doors,sink,stock,hands)
    after,ready=P["after_purchase"](5,1,stock,hands,doors,sink)[-2:]
    previous=F["BASE"]["load_file"](HERE.parents[2]/"books.json.gz")
    old=F["BASE"]["load_file"](F["HERE"]/"books.json.gz")
    data,*_=F["calibration"]()
    panel=data["panels"]["97"]
    prefix=[panel["source"],panel["trials"]["18/1/1"]["books"],old["books"]["97"]["flights"]["0"]]
    clocks={}
    for u in (5,*TURNERS):
        tape=bytes.fromhex("".join(stage.get(str(u),"") for stage in prefix))
        clocks[str(u)]=[len(tape),sum(op>=3 for op in tape)]
    # The earlier one-grant probe is a calibration only. Its first payer was 12.
    held,_=F["P"]["FREE_READ"]["recorded_route"](12,previous["97"]["12-14"]["12"],doors,sink)
    assert question==held[1:] and question.count(5)==2
    arms={}
    for b in TURNERS:
        i=question.index(b)
        assert question.count(b)==1
        remote_only=route(b,doors,sink,stock,hands)
        reply=route(b,doors,sink,after,ready)
        assert set(question[i+1:]).isdisjoint(reply)
        assert 5 not in remote_only and reply.count(5)==2
        arms[str(b)]={"reply":reply,"remote_only":remote_only,"turn_index":i}
    return dict(question=question,turns=arms,opening_clocks=clocks)


if __name__=="__main__":
    if not __debug__ or sys.argv[1:] not in ([],["--freeze"]):
        raise SystemExit("Enable assertions. --freeze creates the forecast once.")
    data=make()
    raw=json.dumps(data,sort_keys=True,separators=(",",":"))+"\n"
    file=HERE/"forecast.json"
    if sys.argv[1:]:
        with file.open("x") as out:
            out.write(raw)
    assert file.read_text()==raw
    for u,arm in data["turns"].items():
        w=arm["reply"]
        print(u,"inquiry arrival after",arm["turn_index"],"transfers; reply first reaches 5 after",w.index(5))
