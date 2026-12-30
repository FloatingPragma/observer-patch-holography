"""Blind source recovery and sequential predictions from a single continuing observer record."""
from collections import Counter, deque
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE=Path(__file__).resolve().parent
S=run_path(str(HERE/"survey.py"))
P=run_path(str(HERE.parent/"read.py"))
HOMES=S["HOMES"]
OUTSIDE=P["OUTSIDE"]


def exterior(books):
    return {str(v):books.get(str(v),"") for v in OUTSIDE}


def returns(books,roster):
    crossing=P["cut_currents"](exterior(books),roster)
    return {u:sum(crossing[v,u] for v in OUTSIDE) for u in HOMES}


def translate(phase,buyer,back):
    shift=S["SHIFT"][buyer]+sum(S["SHIFT"][u]*n for u,n in back.items())
    return S["STATES"][(S["INDEX"][phase]+shift)%S["ORDER"]]


def inner_walk(donor,phase):
    hand=dict(zip(HOMES,phase,strict=True))
    path=[donor]
    while path[-1] in hand:
        u=path[-1]
        path.append(S["DOORS"][u][hand[u]])
        hand[u]=(hand[u]+1)%3
    return path,tuple(hand[u] for u in HOMES)


def receipt(trial,roster):
    (name,tape),=trial["first"].items()
    outside=int(name)
    op,=bytes.fromhex(tape)
    assert outside in OUTSIDE and 3<=op<6 and roster[outside][1][op-3] in HOMES
    assert trial["books"][name].startswith(tape)
    return outside


def survey(trials,roster,stage,readings):
    choices=S["initial"]()
    assert len(choices)==21 and 1<=len(trials)<=S["policy"](S["FULL"])[0]
    for trial in trials:
        u=S["choose"](choices)
        assert u==trial["donor"]
        first,back=receipt(trial,roster),returns(trial["books"],roster)
        readings.append([stage,"query",u,first,[back[v] for v in HOMES]])
        choices=S["observe"](choices,u,first,back)
    return S["resolve"](choices)


def replay_exterior(donor,phase,outer_books,roster,sink):
    """Observe exterior legs; generate every interior excursion without opening its journals."""
    queues={int(u):deque(bytes.fromhex(t)) for u,t in outer_books.items()}
    assert not set(queues).intersection(HOMES)
    path=[donor]
    back=Counter()
    while True:
        u=path[-1]
        if u in HOMES:
            leg,phase=inner_walk(u,phase)
            path.extend(leg[1:])
            before,v=leg[-2:]
        else:
            if u==sink or not queues.get(u):
                break
            op=queues[u].popleft()
            assert op<3
            before,v=u,roster[u][0][op]
            path.append(v)
        if v in HOMES:
            assert before in OUTSIDE
            back[v]+=1
        elif v!=sink:
            op=queues[v].popleft()
            assert 3<=op<6 and roster[v][1][op-3]==before
    assert all(not q for q in queues.values())
    return path,phase,back


def decode(data,roster):
    readings=[]
    before,current=survey(data["opening_survey"],roster,-1,readings)
    found=[]
    for stage,row in enumerate(data["episodes"]):
        finish,after_survey=survey(row["survey"],roster,stage,readings)
        currents=P["cut_currents"](exterior(row["science"]),roster)
        profile=P["recover"](dict(zip(HOMES,current,strict=True)),
                             dict(zip(HOMES,finish,strict=True)),currents,roster)
        assert profile is not None
        u=HOMES[stage%3]
        guess,_=inner_walk(u,after_survey)  # No test page or funding ledger has reached this predictor.
        test=row["test"]
        assert test["donor"]==u
        first,back=receipt(test,roster),returns(test["books"],roster)
        assert guess[-1]==first
        next_phase=translate(after_survey,u,back)
        readings.append([stage,"test",u,first,[back[v] for v in HOMES]])
        found.append((current,finish,after_survey,next_phase,profile,guess,back))
        current=next_phase
    return before,found,readings


def main():
    if not __debug__:
        raise SystemExit("Enable assertions.")
    data=json.loads(gzip.decompress((HERE/"books.json.gz").read_bytes()))
    roster={int(u):v for u,v in data["enrolled"].items()}
    assert all(tuple(roster[u][0])==S["DOORS"][u] for u in HOMES)
    # Give the decoder a separate input with all funding and inner words physically removed.
    def redact(trial):
        return {"donor":trial["donor"],"first":trial["first"],"books":exterior(trial["books"])}
    permitted={"opening_survey":[redact(t) for t in data["opening_survey"]],
               "episodes":[{"science":exterior(row["science"]),"survey":[redact(t) for t in row["survey"]],
                            "test":redact(row["test"])} for row in data["episodes"]]}
    opening,found,readings=decode(permitted,roster)
    forecast=json.loads((HERE/"forecast.json").read_text())
    prefix=forecast["readings"]
    assert readings[:len(prefix)]==prefix and len(prefix)==18
    assert (forecast["first_unpriced"],forecast["stage"])==(374,5)
    assert prefix[-1][0:2]==[4,"test"]
    # Only now open the hidden wallets, registered programme and interior books.
    expected=run_path(str(HERE/"protocol.py"))["LOADS"]
    assert len(found)==len(expected)==len(data["episodes"])
    calibration=P["F"]["PRIOR"]
    stock,hands,_,sink,_=calibration["input_opening"]()
    assert tuple(hands[u] for u in HOMES)==opening and all(stock[u]==1 for u in HOMES)
    leg_reader=calibration["BASE"]["P"]["FREE_READ"]["recorded_route"]
    tickets=calibration["BASE"]["BASE"]["tickets"]
    lengths=Counter()
    feedback=Counter()
    total_checked=0

    def grade_path(trial,phase):
        u=trial["donor"]
        outer={name:tape for name,tape in trial["books"].items() if int(name) not in HOMES}
        predicted,final,back=replay_exterior(u,phase,outer,roster,sink)
        native,_=leg_reader(u,trial["books"],roster,sink)
        assert native==predicted and final==translate(phase,u,back)
        boundary=returns(trial["books"],roster)
        assert all(back[v]==boundary[v] for v in HOMES)
        initial,_=inner_walk(u,phase)
        assert native[:len(initial)]==initial and initial[-1]==receipt(trial,roster)
        return final,len(initial)-1

    phase=opening
    for trial in data["opening_survey"]:
        phase,_=grade_path(trial,phase)
        total_checked+=1
    omitted=None
    rejected=0
    false_wallets=[]
    for stage,(row,reading,target) in enumerate(zip(data["episodes"],found,expected,strict=True)):
        current,finish,after_survey,next_phase,profile,guess,back=reading
        assert phase==current and tuple(row["funding"].get(str(u),0) for u in (*HOMES,35))==target
        assert profile==target[:3]
        if omitted is not None:
            alternative=P["recover"](dict(zip(HOMES,omitted,strict=True)),
                                     dict(zip(HOMES,finish,strict=True)),
                                     P["cut_currents"](exterior(row["science"]),roster),roster)
            if alternative is None:
                rejected+=1
            elif alternative!=profile:
                false_wallets.append((stage+1,profile,alternative))
        edges,issues=tickets(row["science"],roster,sink)
        for u in HOMES:
            assert sum(n for (_,v),n in edges.items() if v==u)+row["funding"].get(str(u),0)==issues[u]
            phase_u=current[HOMES.index(u)]
            for op in bytes.fromhex(row["science"].get(str(u),"")):
                if op<3:
                    assert op==phase_u
                    phase_u=(phase_u+1)%3
            assert phase_u==finish[HOMES.index(u)]
        phase=finish
        lengths[len(row["survey"])]+=1
        for trial in row["survey"]:
            phase,_=grade_path(trial,phase)
            total_checked+=1
        assert phase==after_survey
        phase,hops=grade_path(row["test"],phase)
        assert phase==next_phase and hops==len(guess)-1
        total_checked+=1
        omitted=translate(after_survey,row["test"]["donor"],{})
        feedback["tests with returns"]+=bool(sum(back.values()))
        feedback["tests with a changed phase from returns"]+=omitted!=next_phase
        feedback["test returns"]+=sum(back.values())
    assert lengths=={1:4,2:5,3:5,4:2} and total_checked==56
    assert feedback=={"tests with returns":10,"tests with a changed phase from returns":8,"test returns":32}
    assert rejected==7 and false_wallets==[(13,(5,1,8),(6,0,8))]
    print("source windows",len(found),"opening survey",len(data["opening_survey"]),
          "science survey lengths",dict(sorted(lengths.items())))
    print("checks",total_checked,"first-exit and all subsequent internal excursions; prefix",len(prefix),
          "last covered zero-based source stage",prefix[-1][0])
    print("test returns",dict(feedback),"omitting returns rejected",rejected,"false wallets",false_wallets)


if __name__=="__main__":
    main()
