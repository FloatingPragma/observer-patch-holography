"""Verify the funded controls, each first receipt and its continuation against the registered panels."""
from collections import Counter
from math import prod
import json
from pathlib import Path
from runpy import run_path

HERE=Path(__file__).resolve().parent
F=run_path(str(HERE/"forecast.py"))
OLD=run_path(str(HERE.parent/"read.py"))
B,route,load=OLD["B"],OLD["route"],OLD["load"]


def read():
    forecast=json.loads((HERE/"forecast.json").read_text())
    earlier=F["calibrations"]()
    # Build the donor's predictions before opening any new probe books.
    donor_prediction={}
    for panel in forecast["panels"]:
        for prediction in panel:
            word=earlier[tuple(prediction["amounts"])][0].get("12","")
            bit=prediction["stop"]==67
            assert donor_prediction.setdefault(word,bit)==bit
    actual=load(HERE/"books.json.gz")
    _,_,roster,sink,_=F["P"]["PRIOR"]["input_opening"]()
    B["R"]["register"](roster,actual["roster"])
    price=B["P"]["D"]["PRICE"]
    baseline,_,_,_,first,_=price["P"]["inputs"]()
    panel=baseline["panels"]["97"]
    beginning=(panel["source"],panel["trials"][price["F"]["WEAK"]]["books"],
               first["books"]["97"]["flights"]["0"])
    calibration, counts, phase_pairs = {}, Counter(), [Counter(),Counter()]
    for group,readings in enumerate(forecast["panels"]):
        for offset,prediction in enumerate(readings):
            trial=actual["trials"][group*8+offset]
            a=tuple(prediction["amounts"])
            assert a==F["PANELS"][group][offset]
            assert trial["funding"]=={str(u):n for u,n in zip(F["HOMES"],a,strict=True) if n}
            source=trial["science"]
            assert source==earlier[a][0]
            calibration[a]=source,earlier[a][1]
            pages=(*beginning,source)
            assert trial["purchase"]==[27,len(B["local"](pages,27)),1]
            full,_=route(27,trial["full"],roster,sink)
            prefix,_=route(27,trial["prefix"],roster,sink)
            assert full==prediction["path"] and full[:len(prefix)]==prefix
            watch={*F["HOMES"],67}
            step=next((i for i,u in enumerate(full[1:],1) if u in watch),None)
            assert step==prediction["step"]
            if step is None:
                assert trial["prefix"]==trial["full"] and trial["receipt"] is None
                assert not trial["next_issue"] and prediction["stop"] is None
            else:
                u=full[step]
                assert step==len(prefix)-1 and u==prediction["stop"]
                local=B["local"]((*pages,trial["prefix"]),u)
                credit=sum(op>=3 for op in local)
                assert trial["receipt"]==[u,credit,len(local)-credit]
                assert local[-1]==3+roster[u][1].index(full[step-1])
                assert route(u,trial["next_issue"],roster,sink)[0]==full[step:step+2]
                for k,word in trial["next_issue"].items():
                    assert trial["full"][k].startswith(trial["prefix"].get(k,"")+word)
            success=step is not None and full[step]==67
            phases=tuple(sum(op<3 for op in bytes.fromhex(source[str(u)]))%3 for u in (27,44))
            phase_pairs[group][phases]+=1
            assert success==(phases==(2,1))
            assert donor_prediction[source.get("12","")]==success
            if success:
                assert prefix==[27,44,67]
            counts[group,"success"]+=int(success)
            counts[group,"absent"]+=int(step is None)
    assert len(actual["trials"])==16
    F["compare_panels"](calibration)
    assert [counts[i,"success"] for i in (0,1)]==[2,1]
    assert [counts[i,"absent"] for i in (0,1)]==[2,2]
    # With eight equal exposures, exp(8*(H_A-H_B)) is the ratio of
    # products of count**count. Equal journal marginals imply equal phase marginals.
    multipliers=[prod(n**n for n in counts.values()) for counts in phase_pairs]
    assert 4*multipliers[1]==27*multipliers[0]
    for group in range(2):
        print("Panel",group+1,"paired issue counts modulo three",dict(phase_pairs[group]))
    print("The first passages score 2/8 and 1/8. Five local book marginals, the funding comparisons and the old 52 flights agree.")
    print("Paired issue phases at 27 and 44 predict all sixteen readings. Donor 12's whole earlier book also predicts all sixteen.")


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    read()
