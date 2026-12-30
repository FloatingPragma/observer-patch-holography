"""Reconstruct the tagged inquiry and response from bilateral books and compare local earnings."""
import gzip
import json
from fractions import Fraction
from pathlib import Path
from runpy import run_path

HERE=Path(__file__).resolve().parent
P=run_path(str(HERE/"forecast.py"))
F=P["F"]


def named(tape,u,roster,credit):
    result=[]
    for op in bytes.fromhex(tape.get(str(u),"")):
        if op<3:
            result.append(("send",roster[u][0][op],credit))
        else:
            credit+=1
            result.append(("take",roster[u][1][op-3],credit))
    return result


def main():
    if not __debug__:
        raise SystemExit("Enable assertions.")
    held=json.loads(gzip.decompress((HERE/"books.json.gz").read_bytes()))
    expected=json.loads((HERE/"forecast.json").read_text())
    *_,roster,sink,_=P["P"]["opening"]()
    tickets=F["BASE"]["tickets"]
    recover=F["P"]["FREE_READ"]["recorded_route"]
    assert held["silent"]=={} and held["opening_marks"]==expected["opening_clocks"]
    query,query_edges=recover(5,held["question"],roster,sink)
    assert query==expected["question"]
    assert held["question"]==P["words"](query,roster)
    source_open=held["opening_marks"]["5"][1]
    sender_question=named(held["question"],5,roster,source_open)
    assert sender_question==[("send",14,142),("take",14,143),("send",0,143)]
    for b in (18,35):
        spec=expected["turns"][str(b)]
        trace=held["arms"][str(b)]
        reply,reply_edges=recover(b,trace["separate_reply"],roster,sink)
        solo,_=recover(b,trace["remote_only"],roster,sink)
        assert reply==spec["reply"] and solo==spec["remote_only"] and 5 not in solo
        i=query.index(b)
        assert query.count(b)==1 and i==spec["turn_index"]
        assert set(query[i+1:]).isdisjoint(reply)
        # Isolated words identify both transactions. Their completions can interleave
        # globally, while the untouched query suffix and response share no station.
        combined={u:held["question"].get(u,"")+trace["separate_reply"].get(u,"")
                  for u in held["question"].keys()|trace["separate_reply"].keys()}
        assert combined==trace["prompt"]==trace["delayed"]
        observed,_=tickets(combined,roster,sink)
        assert observed==query_edges+reply_edges
        # Each prompt-cut local tape must be an actual prefix of the unanswered inquiry.
        prefix=trace["prompt_prefix"]
        assert all(held["question"][u].startswith(tape) for u,tape in prefix.items())
        assert prefix["5"]==held["question"]["5"] and prefix[str(b)]==held["question"][str(b)]
        assert prefix!=held["question"]
        assert trace["prompt_release"]==trace["delayed_release"]
        trigger_credit=held["opening_marks"][str(b)][1]+1
        assert trigger_credit=={18:53,35:36}[b]
        local=named(combined,b,roster,trigger_credit-1)
        assert local[:3]==[("take",query[i-1],trigger_credit),("send",query[i+1],trigger_credit),
                           ("send",reply[1],trigger_credit)]
        assert trace["prompt_release"][str(b)]==[held["opening_marks"][str(b)][0]+2,trigger_credit]
        assert trace["prompt_release"]["5"]==[384,143]
        principal=named(combined,5,roster,source_open)
        assert principal==sender_question+[("take",12,144),("send",12,144),("take",0,145),("send",14,145)]
        last_send=max(n for n,v in enumerate(query[:i]) if v==5)
        print("turner",b,"outward and reply transfers",i-last_send,reply.index(5),
              "5's last issue / first reply credit",principal[2][2],principal[3][2],
              "turner's receipt / release credit",trigger_credit,local[2][2])
    assert held["arms"]["18"]["prompt"]["5"]==held["arms"]["35"]["prompt"]["5"]
    # The independent squared-work price table on the same opening separates these homes.
    # A single conversion from the identical echo reading would assign equal ranges.
    measurements=run_path(str(HERE.parent/"glued.py"))["measurements"]
    for k,dist in measurements():
        x,y={6:(24,26),12:(46,52),24:(88,97)}[k]
        assert dist[5,18]==Fraction(x,3*k) and dist[5,35]==Fraction(y,3*k)
    # Retrospective comparison: the neighbouring-budget trials on distinct paid openings.
    evidence=F["BASE"]["load_file"](HERE.parent/"source_meter/books.json.gz")
    paths={}
    for key,buy in evidence["funding"].items():
        if buy[0]==12 and buy[1] in (15,16,17):
            paths[buy[1]],_=recover(12,evidence["probe_books"][key],roster,sink)
    visits=[i for i,u in enumerate(paths[16]) if u==5]
    assert len(visits)==2
    natural=paths[16][visits[0]:visits[1]+1]
    assert natural==[5,0,7,18,35,18,9,18,7,0,3,10,23,10,25,10,3,0,5]
    assert paths[15].count(5)==1 and not {18,35}.intersection(paths[15])
    assert not {5,18,35}.intersection(paths[17])
    print("Separate 16-unit opening naturally returns the single grant through 35 then 18 to 5.")


if __name__=="__main__":
    main()
