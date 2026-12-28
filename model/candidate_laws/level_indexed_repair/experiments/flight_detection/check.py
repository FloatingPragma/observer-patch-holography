"""Verify the active meter using only source admissions, endpoint books and local clocks."""
import argparse
from collections import Counter, defaultdict
import gzip
from hashlib import sha256
import json
from pathlib import Path
import runpy

HERE=Path(__file__).resolve().parent
CONTACT={51:(76,0,551),103:(138,1,514)}
FORECAST={51:[76,72],103:[138,136]}
TURN=HERE.parents[1]/"experiments/matter_clock/turn-books.json.gz"


def decode(arm,sink):
    books={int(u):r for u,r in arm["local"].items()}
    local,issues,receipts={},{},{}
    origins={"original":(49,0)}
    if arm["reference"] is not None:
        origins["reference"]=arm["reference"],0
    pulse=arm["pulse"]
    if pulse is not None:
        u=pulse["home"]
        origins["meter"]=u,pulse["afterEntry"]-books[u]["credit"]-books[u]["debit"]
    grants=Counter(origins.values())
    for u,book in books.items():
        held=0
        heard=Counter()
        sent=book["sent"].copy()
        credit,version=book["credit"],book["credit"]+book["debit"]
        rows=[]
        for i,word in enumerate(bytes.fromhex(book["words"])):
            held+=grants[u,i]
            before=held
            op=word&7
            if op<3:
                assert held>=1
                held-=1
                sent[op]+=1
                peer=book["near"][op]
                ticket=(u,op,sent[op])
                index=issues
            else:
                held+=1
                credit+=1
                peer=book["priority"][op-3]
                door=books[peer]["near"].index(u)
                heard[peer]+=1
                ticket=(peer,door,books[peer]["sent"][door]+heard[peer])
                index=receipts
            version+=1
            e=dict(site=u,peer=peer,ticket=ticket,op=op,credit=credit,entry=version,
                   before=before,after=held,mask=word>>3,position=i)
            rows.append(e)
            assert ticket not in index
            index[ticket]=e
        assert held==0
        local[u]=rows
    assert set(receipts)=={t for t,e in issues.items() if e["peer"]!=sink}
    for t,receiver in receipts.items():
        assert (receiver["site"],receiver["peer"],receiver["mask"])==(issues[t]["peer"],issues[t]["site"],issues[t]["mask"])

    routes, stops = {}, {}
    for name,(u,i) in origins.items():
        path=[]
        while u!=sink:
            e=local[u][i]
            if e["before"]!=1 or e["op"]>=3:
                stops[name] = dict(home=u,entry=e["entry"],credit=e["credit"],eligibleBefore=e["before"],op=e["op"])
                break
            t=e["ticket"]
            path.append(t)
            u=e["peer"]
            if u!=sink:
                r=receipts[t]
                if r["after"]!=1:
                    stops[name]=dict(home=u,entry=r["entry"],credit=r["credit"],eligibleAfter=r["after"])
                    break
                i=r["position"]+1
        assert len(set(path))==len(path)
        routes[name]=path
    combined=[t for path in routes.values() for t in path]
    assert len(set(combined))==len(combined)
    labels={t:name for name,path in routes.items() for t in path}
    return local,issues,receipts,routes,labels,stops


def stamp(e):
    return {k:e[k] for k in ("site","peer","ticket","entry","credit","mask")}


def examine(arm,sink):
    local,issues,receipts,routes,labels,stops=decode(arm,sink)
    summaries={}
    for u,t in CONTACT.items():
        if t not in receipts:
            continue
        r=receipts[t]
        assert r["site"]==u
        onward=local[u][r["position"]+1]
        earlier=[dict(**stamp(e),fundedBy=labels.get(e["ticket"],"unresolved"))
                 for e in local[u][:r["position"]] if e["op"]>=3]
        summaries[str(u)]=dict(incoming=stamp(r),fundedBy=labels.get(t,"unresolved"),
                earlier=earlier,forwarded=stamp(onward),onwardFunding=labels.get(onward["ticket"],"unresolved"))
    meter=None
    if arm["pulse"] is not None:
        u=arm["detector"]
        q=summaries[str(u)]
        onward=q["forwarded"]
        assert (onward["site"],onward["entry"],onward["credit"],onward["peer"])==(
            u,arm["pulse"]["afterEntry"],arm["pulse"]["credit"],arm["pulse"]["forwardedTo"])
        safe=routes["meter"]
        if safe:
            s,r=issues[safe[0]],receipts[safe[0]]
            assert s["site"]==u and s["entry"]==onward["entry"]+1
            meter=dict(issue=stamp(s),receipt=stamp(r),uniqueHandoffs=len(safe))
    return dict(readers=summaries,meter=meter,uniqueHandoffs={k:len(v) for k,v in routes.items()},stops=stops,
                issuesIncludingCollection=len(issues)),receipts


def run():
    packed=(HERE/"books.json.gz").read_bytes()
    data=json.loads(gzip.decompress(packed))
    assert data["turnSHA256"]==sha256(TURN.read_bytes()).hexdigest()
    old=json.loads(gzip.decompress(TURN.read_bytes()))
    assert data["cold"]==old["root"] and data["sink"]==old["sink"] and data["trigger"]==[72,2,581]
    previous=runpy.run_path(str(TURN.parent/"turn.py"))
    calibration,trials=previous["pilots"]()
    solo=previous["tickets"].solo_flight(trials[15],calibration["sink"])
    through=previous["cut_index"](solo)+1
    previous["tickets"].checked_prefix(old["prefix"],solo[:through],trials[15])
    assert solo[through-1]==([72,3483,1740,2,581],49,[49,3624,1811,1,581])
    assert data["arms"]["original-shut"]["local"]==old["withheld"]
    assert data["arms"]["reference-shut"]["local"]==old["localGrant"]
    results={}
    receipts={}
    for name,arm in data["arms"].items():
        results[name],receipts[name]=examine(arm,data["sink"])
    for source in ("original","reference"):
        shut=results[source+"-shut"]
        for u,peers in FORECAST.items():
            name=f"{source}-{u}"
            active=results[name]
            report=active["meter"]
            row=active["readers"][str(u)]
            expected=peers[int(source=="reference")]
            assert row==shut["readers"][str(u)] and row["fundedBy"]==row["onwardFunding"]=="original"
            assert [e["fundedBy"] for e in row["earlier"]]==(["reference","reference"] if source=="reference" else ["original"])
            assert report is not None and report["receipt"]["site"]==expected
            t=report["issue"]["ticket"]
            prev=receipts[source+"-shut"].get(t)
            active["sameTicketInShutReader"]=stamp(prev) if prev else None
            assert row["forwarded"]["ticket"]!=t
    mixed=results["mixed-51"]
    assert mixed["stops"]["original"]==mixed["stops"]["reference"]
    assert mixed["stops"]["original"]["home"]==49 and mixed["stops"]["original"]["eligibleBefore"]==2
    assert mixed["meter"]["receipt"]==results["original-51"]["meter"]["receipt"]
    assert results["original-103"]["sameTicketInShutReader"]==results["original-103"]["meter"]["receipt"]
    return dict(booksSHA256=sha256(packed).hexdigest(),originalPaymentsThroughMarker=through,arms=results)


def replay(evidence):
    def frame(label,substrate,observer,clock,reading,*values):
        return dict(label=label,substrate=substrate,observer=observer,clock=clock,reading=reading,
                    values=[dict(label=k,value=str(v)) for k,v in values])
    arms=evidence["arms"]
    early=frame("Release the reference or withhold it",
                "The one freely released original reaches station 49 on side-2 ticket 581 from station 72. At that paid event, 72 can admit a separate reference.",
                "Stations 72 and 49","72 credit 1740 · 49 credit 1811",
                "The two preparations share every earlier payment. Each detector is armed in its own copy of the same trial.",
                ("Initial holder of the original",49),("Reference source when admitted",72))
    frames=[early]
    for u in (51,103):
        blank=arms[f"original-{u}"]
        marked=arms[f"reference-{u}"]
        x,y=[r["readers"][str(u)] for r in (blank,marked)]
        payer,side,ordinal=x["incoming"]["ticket"]
        r,s=blank["meter"]["receipt"],marked["meter"]["receipt"]
        frames.append(frame(f"Interrogate the original at {u}",
            f"{payer} pays {u} on side {side}, ticket {ordinal}, in both runs. The original funds that receipt and the immediate onward issue.",
            f"Station {u} and its two possible readout neighbours",
            f"{u} credit {x['incoming']['credit']} or {y['incoming']['credit']}",
            "Ordinary service sends a fresh meter unit immediately after the forwarding issue. Its first payee agrees with the earlier route forecast in both preparations.",
            ("Reference withheld",f"{u} → {r['site']} · recipient credit {r['credit']}"),
            ("Reference admitted",f"{u} → {s['site']} · recipient credit {s['credit']}"),
            ("Prior receipts funded by the reference",len(y["earlier"]))))
    identical=arms["original-103"]["sameTicketInShutReader"]
    frames.append(frame("Leave the detector shut",
                        "At station 103 with the reference withheld, compare firing the paid meter and withholding its unit.",
                        f"Station {identical['site']}",f"Credit {identical['credit']} · entry {identical['entry']}",
                        "The very same ticket can be paid by the original. The listener’s receipt alone cannot authenticate the meter grant.",
                        ("Payer",identical["peer"]),("Ticket ordinal",identical["ticket"][2]),("Mask",identical["mask"])))
    amb=arms["mixed-51"]["stops"]["original"]
    frames.append(frame("Place the extra unit with the original",
                        "Fund the reference at occupied station 49 instead of 72. The first debit now has two possible funders.",
                        "Station 49 and the readout at 76",f"49 credit {amb['credit']} · entry {amb['entry']}",
                        "Station 51 still sends its meter to 76. Two legal assignments of the initial units give the same observed result.",
                        ("Eligible initial units",amb["eligibleBefore"]),("Meter destination",76)))
    return dict(id="flight-detection",title="Two paid tests of a moving original",rows=["OW-04"],
                preparation="Bounded Level 202, seed 1499, grant 15. At station 72’s named issue to 49, withhold or admit a reference. In separate tests 51 and 103 each fire one meter unit after forwarding the original.",
                scope="Distinguishes a prior reference encounter in the detector’s own records and follows the original through a separate, paid meter operation. Identification is conditional on known funding. A portable particle property remains open.",
                frames=frames)


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--write",action="store_true")
    args=ap.parse_args()
    report=run()
    for name,value in (("readings.json",report),("replay.json",replay(report))):
        s=json.dumps(value,indent=2,ensure_ascii=False)+"\n"
        path=HERE/name
        if args.write:
            path.write_text(s)
        else:
            assert path.read_text()==s
    for name,row in report["arms"].items():
        print(name,row["uniqueHandoffs"],row["meter"],row.get("sameTicketInShutReader"))
