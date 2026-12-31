"""Follow interchangeable work through the same signed offers in two clearing accounts."""
from collections import Counter, defaultdict, deque


def trace(tape,roster,source,exchange):
    successor = {}
    terminal = {}
    swapped = 0
    for word, raw in tape.items():
        home = int(word)
        data = bytes.fromhex(raw)
        roots = {27:["science"],16:["a","b","c"]}.get(home,[])
        # A quiet active home finishes with one resident. A net gain of one
        # therefore reveals an opening vacancy. Every conserved grant is read.
        delta = len(roots)+sum(v>=3 for v in data)-sum(v<3 for v in data)
        assert delta in (0,1)
        occupied = delta==0
        queue = deque(roots)
        if not occupied and queue:
            occupied = True
            terminal[queue.popleft()] = home
        pays, takes = Counter(), Counter()
        for op in data:
            if op >= 3:
                payer = roster[home][1][op-3]
                takes[payer] += 1
                credit = (payer,home,takes[payer])
                if occupied:
                    queue.append(credit)
                else:
                    terminal[credit] = home
                    occupied = True
            else:
                dest = roster[home][0][op]
                pays[dest] += 1
                edge = (home,dest,pays[dest])
                if (exchange and home==5 and dest==12 and
                        list(queue)==[(0,5,1),(14,5,1)]):
                    queue.reverse()
                    swapped += 1
                assert queue
                successor[queue.popleft()] = edge
        assert not queue
    assert swapped==int(exchange)
    routes = {}
    used = set()
    for root in ("science","a","b","c"):
        token = root
        homes = [27 if root=="science" else 16]
        while token in successor:
            token = successor[token]
            assert token not in used
            used.add(token)
            assert token[0]==homes[-1]
            homes.append(token[1])
        assert terminal[token]==homes[-1]
        routes[root] = homes
    assert len(used)==sum(sum(v<3 for v in bytes.fromhex(word)) for word in tape.values())==321
    assert len(terminal)==4
    assert routes["science"][:11]==source[:11]
    assert (routes["science"]==source)==(not exchange)
    return routes
