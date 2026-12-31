"""Date paid motor turns and project a one-surplus route from bilateral tickets."""
from collections import Counter, defaultdict
from graphlib import TopologicalSorter
from typing import NamedTuple


class Entry(NamedTuple):
    sent: bool
    other: int
    number: int   # Directed-contact ordinal, relative to the shared opening.
    credit: int
    debit: int
    opcode: int


def ledger(tape, roster, sink):
    pages, parents, sends, receives = {}, {}, {}, {}
    for key, words in tape.items():
        home = int(key)
        assert home != sink
        credit = debit = 0
        numbered = Counter()
        for page, op in enumerate(bytes.fromhex(words), 1):
            assert op < 6
            sent = op < 3
            if sent:
                debit += 1
                other = roster[home][0][op]
                arc = home,other
            else:
                credit += 1
                other = roster[home][1][op-3]
                arc = other,home
            assert other >= 0
            numbered[sent,other] += 1
            n = numbered[sent,other]
            event = home,page
            pages[event] = Entry(sent,other,n,credit,debit,op)
            parents[event] = {(home,page-1)} if page>1 else set()
            half = sends if sent else receives
            ticket = (*arc,n)
            assert ticket not in half
            half[ticket] = event
    assert {t for t in sends if t[1]!=sink} == receives.keys()
    linked = {}
    for ticket, arrival in receives.items():
        issue = sends[ticket]
        parents[arrival].add(issue)
        linked[issue] = arrival
    order = list(TopologicalSorter(parents).static_order())
    return pages,parents,order,linked,len(sends)


def projection(pages,linked,tape,science,route):
    """The earliest available departure on a contact also gives its earliest receipt."""
    selected = defaultdict(list)
    tickets = []
    for home,other in zip(route,route[1:]):
        after = selected[home][-1] if selected[home] else 0
        issue = next(((home,p) for p in range(after+1,len(tape.get(str(home),""))//2+1)
                      if pages[home,p].sent and pages[home,p].other==other),None)
        if issue is None or issue not in linked:
            return None
        dest,received = linked[issue]
        assert dest==other and (not selected[dest] or selected[dest][-1]<received)
        selected[home].append(issue[1])
        selected[dest].append(received)
        tickets.append((home,dest,pages[issue].number,issue[1],received))
    trimmed = {str(home):bytes(pages[home,n].opcode for n in indices).hex()
               for home,indices in selected.items() if indices}
    assert trimmed == {h:t for h,t in science.items() if t}
    return tickets


def reachable(seed, neighbours, order):
    found = {seed}
    for event in order:
        if event in found:
            found.update(neighbours[event])
    return found


def exact_chain(start,end,sites,pages,linked,parents):
    """Follow the named contacts, retaining intervening local pages."""
    if start[0]!=sites[0] or end[0]!=sites[-1]:
        return None
    events = [start]
    for u,v in zip(sites,sites[1:]):
        n = events[-1][1]
        while (u,n) in pages:
            word = pages[u,n]
            if word.sent and word.other==v:
                break
            n += 1
        issue = u,n
        if issue not in linked:
            return None
        events.extend((u,i) for i in range(events[-1][1]+1,n+1))
        events.append(linked[issue])
    if events[-1][1]>end[1]:
        return None
    events.extend((end[0],i) for i in range(events[-1][1]+1,end[1]+1))
    assert all(a in parents[b] for a,b in zip(events,events[1:]))
    return events



def exchangeable_at_five(pages, selected):
    """At the selected return, can the next two issues exchange funding histories?"""
    if not selected:
        return None
    for prior,following in zip(selected,selected[1:]):
        u,v,_,_,arrival = prior
        w,x,_,issue,_ = following
        if (u,v,w,x)!=(0,5,5,12):
            continue
        events = [(5,n) for n in range(arrival,issue+2)]
        if len(events)!=4 or any(e not in pages for e in events):
            continue
        word = [(pages[e].sent,pages[e].other) for e in events]
        if word==[(False,0),(False,14),(True,12),(True,14)]:
            return dict(pages=[e[1] for e in events],credits=[pages[e].credit for e in events],
                        contact_ordinals=[pages[e].number for e in events],
                        direct=[(0,12),(14,14)],exchanged=[(0,14),(14,12)])
    return None


def analyze(tape, roster, sink, science_tape, source_route):
    pages,parents,order,linked,transfers = ledger(tape,roster,sink)
    selected = projection(pages,linked,tape,science_tape,source_route)
    at12 = [(e,pages[e]) for e in sorted(pages) if e[0]==12 and not pages[e].sent]
    result = dict(transfers=transfers,projection=selected,bracket_payees=None,bracket_receipts=None,
                  bracket_issues=[],bracket_events=[],turn_complete=False,lower_chain=None,upper_chain=None,
                  swap5=exchangeable_at_five(pages,selected),endpoints=None)
    if len(at12)<2 or [x.other for _,x in at12[:2]]!=[27,5]:
        return result
    first,last = (event for event,_ in at12[:2])
    children = {e:[] for e in pages}
    for event,preceding in parents.items():
        for p in preceding:
            children[p].append(event)
    future = reachable(first,children,order)
    past = reachable(last,parents,reversed(order))
    stamps = sorted(e for e in (future & past) if e[0]==16)
    inside = [e for e in stamps if pages[e].sent]
    result["endpoints"] = [first,last]
    result["bracket_payees"] = [pages[e].other for e in inside]
    result["bracket_receipts"] = [pages[e].other for e in stamps if not pages[e].sent]
    result["bracket_issues"] = [dict(payee=pages[e].other,issue=pages[e].debit,page=e[1],
                                     credit=pages[e].credit) for e in inside]
    result["bracket_events"] = [dict(kind="send" if pages[e].sent else "take",peer=pages[e].other,
                                     issue=pages[e].debit,page=e[1],credit=pages[e].credit)
                                for e in stamps]
    if inside:
        result["turn_complete"] = (len(inside)==3 and
                                   pages[inside[-1]].debit-pages[inside[0]].debit==2 and
                                   {pages[e].opcode for e in inside}=={0,1,2})
        result["lower_chain"] = exact_chain(first,stamps[0],(12,5,0,7,16),pages,linked,parents)
        result["upper_chain"] = exact_chain(inside[-1],last,(16,29,14,5,12),pages,linked,parents)
    return result
