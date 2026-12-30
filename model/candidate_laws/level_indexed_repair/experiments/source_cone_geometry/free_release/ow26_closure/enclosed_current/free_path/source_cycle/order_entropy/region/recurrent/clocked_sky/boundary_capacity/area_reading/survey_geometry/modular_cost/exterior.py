"""Infer funding with the science outlets hidden; test which order records survive."""

from collections import Counter
from fractions import Fraction
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
M = run_path(str(HERE / "read.py"))
Q, G = M["QUERY"], M["G"]
SITES = G["SITES"]
LEAVES = SITES[1:]


def net(centre, panel):
    """Keep just 0's outgoing minus incoming count on each of its three internal links."""
    flow = Counter()
    for op in centre:
        if op < 3:
            flow[panel["doors"]["0"][op]] += 1
        else:
            flow[panel["incoming"]["0"][op-3]] -= 1
    return tuple(flow[u] for u in LEAVES)


def reconstruct(panel, opening, closing, flow, total=None, measured_exit=None):
    """One known funding total OR a single outlet count fixes the common turn."""
    assert (total is None) != (measured_exit is None)
    tail = {}
    for u,s,t in zip(SITES,opening,closing,strict=True):
        tail[u] = {(s+i+1)%3 for i in range((t-s)%3)}
    # With zero complete turns at 0, the edge balances determine every leaf turn.
    turns = {}
    funding = {0:sum(flow)}
    exits = {}
    for u,j in zip(LEAVES,flow,strict=True):
        c = int(panel["doors"]["0"].index(u) in tail[0])
        ports = panel["doors"][str(u)]
        back = ports.index(0)
        turns[u] = c-int(back in tail[u])-j
        funding[u] = 3*turns[u]+len(tail[u])-c
        for d in range(3):
            if d != back:
                exits[u,d] = turns[u]+int(d in tail[u])
    if total is not None:
        shift,remainder = divmod(total-sum(funding.values()),6)
        assert not remainder
    else:
        door,count = measured_exit
        shift = count-exits[door]
    assert shift>=0 and all(shift+t>=0 for t in turns.values())
    for u in LEAVES:
        funding[u] += 2*shift
    exits = {e:n+shift for e,n in exits.items()}
    assert min(funding.values())>=0 and min(exits.values())>=0
    return +Counter(funding),+Counter(exits)


def invisible_turn(panel, moves, routes, states, last):
    centre_word=Q["PLAN"]["centre_word"]
    for start in states:
        at=start
        total_net=Counter()
        exit_counts=Counter()
        issues=Counter()
        for u in (7,7,33,33,65,65):
            path=routes[at,u][0]
            total_net.update(dict(zip(LEAVES,net(centre_word(path,panel),panel),strict=True)))
            exit_counts[path[-1]]+=1
            issues.update(a for a,_ in path)
            at=moves[at][u]
        assert at==start and last[at]==last[start] and all(j==0 for j in total_net.values())
        assert issues==Counter({u:3 for u in SITES})
        assert len(exit_counts)==6 and set(exit_counts.values())=={1}
        for count in (0,1):
            funds,_=reconstruct(panel,last[start],last[start],(0,0,0),measured_exit=((33,0),count))
            assert funds==Counter({u:2*count for u in LEAVES})
    print(len(states),"recurrent openings: a six-grant closed word has zero net currents and one new count at each outlet.")


def main():
    if not __debug__:
        raise SystemExit("Enable assertions.")
    panel,moves,paths,states,last=Q["PLAN"]["census"]()
    work=M["per_event"](panel)
    reference=M["finite_check"](panel,moves,paths,states,last,work)
    invisible_turn(panel,moves,paths,states,last)
    warm=len(Q["PLAN"]["F"]["F"]["LAB"]["WARM"])
    banks=Q["read_book"](HERE/"books.json.gz")
    histograms={}
    total=marked=0
    for name,bank in banks.items():
        ordinary,surveyed=bank["ordinary"],bank["surveyed"]
        plain=list(Q["slices"](ordinary))
        shots=list(Q["slices"](surveyed))
        actual=list(G["routes"](panel,ordinary))[warm:]
        assert len(actual)==864
        hist=Counter()
        ticks=[M["credits_at_33"](plain[:warm]),M["credits_at_33"](shots[:warm+6])]
        before=Q["previous_doors"](b"".join(s[0] for s in shots[warm:warm+6]),panel)
        assert before is not None
        for i,(walk,terminal,book_closing) in enumerate(actual):
            pos=warm+6+7*i
            science=shots[pos]
            survey=shots[pos+1:pos+7]
            after=Q["previous_doors"](b"".join(s[0] for s in survey),panel)
            assert after==book_closing and science==plain[warm+i]
            flow=net(science[0],panel)
            funds,exits=reconstruct(panel,before,after,flow,total=1)
            # Unblind the direct funded donor and terminal entry only here.
            assert funds=={walk[0]:1} and exits=={terminal:1}
            direct_bit=int(terminal==(33,0))
            assert (funds,exits)==reconstruct(panel,before,after,flow,measured_exit=((33,0),direct_bit))
            if i in (2,3):
                first=(i==2)
                if first:
                    block_open=before
                    block_net=flow
                else:
                    both=tuple(a+b for a,b in zip(block_net,flow))
                    assert both==(0,0,0)
                    assert reconstruct(panel,block_open,after,both,total=2)==(
                        {7:1,33:1},{(7,1):1,(33,1):1})
                    reachable={}
                    initial,=[s for s in states if last[s]==block_open]
                    for orders in product(SITES,repeat=2):
                        at=initial
                        readings=[]
                        flow_sum=Counter()
                        for u in orders:
                            path=paths[at,u][0]
                            tape=Q["PLAN"]["centre_word"](path,panel)
                            flow_sum.update(dict(zip(LEAVES,net(tape,panel),strict=True)))
                            readings.append(path[-1])
                            at=moves[at][u]
                        if last[at]==after and all(v==0 for v in flow_sum.values()):
                            reachable[orders]=tuple(readings)
                    assert reachable=={(7,33):((7,1),(33,1)),(33,7):((33,1),(7,1))}
            before=after
            total+=1
            credits=M["credits_at_33"]([science])
            ticks=[t+credits for t in ticks]
            if terminal[0]==33:
                marked+=1
                x=after[:2]
                if i<432:
                    hist[terminal[1],x]+=1
                if i in (2,3):
                    original=name.endswith("/original")
                    assert i==(2 if original else 3) and x==((0,0) if original else (0,1))
                    assert ticks==[2,11 if original else 14]
                    assert reference[x]==Fraction(7,36)
            ticks[1]+=M["credits_at_33"](survey)
        histograms[name]=hist
    assert total==3456 and marked==1152
    for family,counts in (("balanced",(14,14)),("transfer",(13,13))):
        names=[family+"/"+k for k in ("original","exchanged")]
        a,b=[banks[name] for name in names]
        # Forget every supplied purchase cut but keep each complete local ordinary book.
        assert a["ordinary"]["books"]==b["ordinary"]["books"]
        assert a["surveyed"]["books"][2]!=b["surveyed"]["books"][2]
        h,k=[histograms[name] for name in names]
        assert h[1,(0,0)]==counts[0] and h[1,(0,1)]==counts[1]
        assert k-h=={(1,(0,1)):1} and h-k=={(1,(0,0)):1}
        for side in (0,1):
            def prices(hist):
                result=Counter()
                for x,probability in reference.items():
                    result[probability]+=hist[side,x]
                return result
            assert prices(h)==prices(k)
    print(total,"science purchases, including",marked,"numbered marks at 33, recover payer and closing pair without the direct science outlet count.")
    print("The silent exchange switches (0,0) to (0,1) at equal price. Its credit at 33 is 2 in either ordinary book and 11 versus 14 with queries.")


if __name__=="__main__":
    main()
