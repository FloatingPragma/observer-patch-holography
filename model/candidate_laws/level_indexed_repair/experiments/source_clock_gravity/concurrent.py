"""Operate both dials on the same preparation; read each packet at two enrolled receivers."""
import argparse
import json

from survey import HERE, Settlement, prepare, reserve, advance_reserved


def pulse_book(root, first, second):
    a = root.a
    source = [8]
    for h, centre in ((0,first),(2,second)):
        source.extend([h]*3 if centre else a.near[h].tolist())
    bank = reserve(root,source+[9,48])
    initial = source
    staged = False
    fired = set()
    releases = {}
    observations = {18:[],48:[]}
    while initial or not bank.settled:
        prior = {h:(int(bank.credit[h]),int(bank.debit[h])) for h in (9,18,48)}
        advance_reserved(bank,initial,limit=1)
        initial = []
        for h in observations:
            credit, debit = prior[h]
            for w in bank.words(h)[credit+debit:]:
                op = int(w)%8
                if op<3:
                    j = op
                    peer = int(a.near[h,j])
                    ticket = [h,j,int(bank.sent[h,j])]
                    observations[h].append([credit,"send",peer,ticket])
                else:
                    credit += 1
                    peer = int(a.priority[h,op-3])
                    j = a.near[peer].tolist().index(h)
                    ticket = [peer,j,int(bank.sent[peer,j])]
                    observations[h].append([credit,"receive",peer,ticket,int(bank.mask[peer]),
                                           bank.page[peer].tolist(),bank.known[peer].tolist()])
        # Station 9 arms itself on its first actual outgoing issue after the preparation.
        # Station 48 arms at the opening. Each grant is admitted at the next admissible visit.
        if not staged and bank.debit[9] > prior[9][1]:
            staged = True
        for h in (9,48):
            if h in fired or (h==9 and not staged):
                continue
            marks = range(prior[h][0]+1, int(bank.credit[h])+1)
            eligible = next((j for j in marks if h==48 or j%2==0),None)
            if eligible is not None:
                fired.add(h)
                initial.append(h)
                releases[h] = [eligible,int(bank.credit[h])]
    assert fired=={9,48} and bank.stock[-1]==root.stock[-1]+9
    assert observations[18] and observations[48]
    result = {"releases":releases,"book18":observations[18],"book48":observations[48],
              "receiver18RetainedMarks":bank.known[18].tolist(),"receiver48RetainedMarks":bank.known[48].tolist()}
    return result


def main():
    a = prepare(202,seed=1499,placement=1,stock=4,reverse_priority=True)
    root=Settlement(a).advance()
    parts = {f"{i}{j}":pulse_book(root,i,j) for i in (0,1) for j in (0,1)}
    for first in (0,1):
        x,y = parts[f"{first}0"],parts[f"{first}1"]
        assert x["book48"] == y["book48"]
        assert x["receiver48RetainedMarks"] == y["receiver48RetainedMarks"]
    observations = {}
    for label,branch in parts.items():
        source_reading = [(row[0],row[2]) for row in branch["book18"] if row[1]=="receive"]
        receipt48 = [(row[0],row[2],row[3]) for row in branch["book48"] if row[1]=="receive"]
        observations[label]={
            "read18":source_reading,"last18Marks":branch["receiver18RetainedMarks"],
            "read48":receipt48,"last48Marks":branch["receiver48RetainedMarks"],
            "18ThirdEntry":branch["book18"][2][:4]}
    assert len({(r["18ThirdEntry"][2], r["last18Marks"][1]) for r in observations.values()})==4
    return {"root":root.fingerprint(),"measurements":parts,"readout":observations}


if __name__ == "__main__":
    cmd=argparse.ArgumentParser(description=__doc__)
    cmd.add_argument("--record",action="store_true")
    opts=cmd.parse_args()
    if not __debug__:
        cmd.error("Verification requires assertions")
    data=main()
    text=json.dumps(data,sort_keys=True,indent=2)+"\n"
    out=HERE/"concurrent.json"
    if opts.record:
        out.write_text(text)
    else:
        assert out.read_text()==text
    for code,book in data["readout"].items():
        print(code,book["18ThirdEntry"],book["last18Marks"],len(book["read48"]))
