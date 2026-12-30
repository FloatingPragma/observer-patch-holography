"""Read the beacon through the receiver's measured three-contact cycle."""
from collections import Counter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE/"read.py"))


def names(tape, home, roster):
    pay,get = roster[str(home)]
    return [("pay",pay[n]) if n<3 else ("get",get[n-3])
            for n in bytes.fromhex(tape.get(str(home),""))]


def main():
    archive = R["load"](HERE/"books.json.gz")
    roster = archive["roster"]
    for case, panels in archive["panels"].items():
        sky = {}
        for launch, row in panels.items():
            # Read each source separately on the same settled preparation.
            # All events before the earliest local receipt are included.
            local = names(row["prefix"],18,roster)+names(row["blank"],18,roster)
            assert local[0][0] == "get"
            sky[launch] = local[0][1]
        assert sky == {"7":35 if case=="4,1,1,0,0" else 7, "52":35}
        print(case,"first-arrival sky at 18, emitters 7 then 52:",sky["7"],sky["52"])
        for buyer, row in panels.items():
            _,home,_,_ = R["FORECAST"]["JUNCTIONS"][int(buyer)]
            blank = names(row["blank"],home,roster)
            assert blank[0][0] == "pay"
            for amount, sales in row["bids"].items():
                payouts = [v for kind,v in names(sales[str(home)]["books"],home,roster) if kind=="pay"]
                cycle = payouts[:3]
                assert len(set(cycle))==3 and len(payouts)>=6
                assert all(v==cycle[i%3] for i,v in enumerate(payouts))
                assert payouts[0] == blank[0][1]
                assert set(cycle)==set(roster[str(home)][1])
                lamp = names(sales["5"]["books"],home,roster)
                excess = Counter(v for kind,v in lamp if kind=="get")
                excess.subtract(v for kind,v in blank if kind=="get")
                if home==18:
                    assert cycle[(cycle.index(7)+1)%3]==35
                    assert tuple(excess[v] for v in (7,9,35))=={3:(1,0,0),6:(2,0,1),12:(5,2,2)}[int(amount)]
                    offset = (cycle.index(blank[0][1])-cycle.index(7))%3
                    assert offset == (1 if case=="4,1,1,0,0" else 2)
                    if int(amount)==3:
                        assert lamp == blank+[("get",7),("pay",9)]
                        receipt = 1+sum(kind=="get" for kind,_ in blank)
                        assert receipt == (1 if case=="4,1,1,0,0" else 3)
                        print(case,"extra beacon receipt through 7 at credit +",receipt,
                              "and signed cyclic offset",1 if offset==1 else -1)
                else:
                    assert home==16
                    assert tuple(excess[v] for v in (7,29,33))=={3:(2,2,1),6:(3,3,2),12:(5,5,3)}[int(amount)]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
