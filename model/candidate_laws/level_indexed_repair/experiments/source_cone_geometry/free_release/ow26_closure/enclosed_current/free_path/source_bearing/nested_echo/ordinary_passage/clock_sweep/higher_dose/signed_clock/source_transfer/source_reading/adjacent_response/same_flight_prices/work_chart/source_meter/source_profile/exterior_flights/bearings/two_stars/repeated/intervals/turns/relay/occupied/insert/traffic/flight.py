"""Check a signed comparison and two explanations on the full observer books."""
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
READ = run_path(str(HERE / "read.py"))


def contacts(panel, early):
    row = panel["arms"]["early-full" if early else "late-full"]
    READ["spans"](row, early, True)
    roster = {int(k): x for k, x in panel["roster"].items()}
    keys, links, pins, events = {}, [], {}, {}
    sent, received, direct = set(), set(), set()
    for s, word in row["words"].items():
        u = int(s)
        w = bytes.fromhex(word)
        if u == 7:
            assert w[1:439] == bytes((1, 2, 0, 3, 4, 5))*73
        counts = [0]*6
        prev = None
        for i, c in enumerate(w, 1):
            counts[c] += 1
            recv = int(c >= 3)
            v = roster[u][recv][c % 3]
            a, b = (v, u) if recv else (u, v)
            x = keys.setdefault((a, b, counts[c]), len(keys))
            if x == len(links):
                links.append([])
            if prev is not None:
                links[prev].append((x, old, recv))
            prev, old = x, recv
            if b != panel["sink"]:
                book = received if recv else sent
                assert x not in book
                book.add(x)
            if (a, b) in ((16, 33), (33, 16)):
                direct.add(x)
            if u in (7, 16, 18, 35, 52, 33) and i <= 400:
                events[u, i] = (x, recv)
            if u == 7 and c == 5 and 7 <= i <= 439:
                pins[x] = ("Y", (i-13)//6)
            if u == 16 and c == 5:
                j = counts[c]-1-early
                if 0 <= j <= 171:
                    pins[x] = ("U", j)
            if u == 33 and recv and i < len(w) and w[i] < 3:
                j = counts[3]-1
                if 0 <= j <= 170:
                    assert (c == 3) == (j in (8, 14, 60)) == (x in direct)
                    pins[x] = ("V", j)
    assert sent == received and len(links) == 260165
    for j in range(172):
        pins[keys[16, 7, j+1]] = ("B", j-1)
        if j < 74:
            pins[keys[7, 16, j+1]] = ("A", j-1)
    assert len(pins) == 662

    def match(u, i, v, k):
        x, flag = events[u, i]
        assert not flag and events[v, k] == (x, 1)
        return pins.get(x)

    shift = int(not early)
    for j, pos in ((8, 51), (60, 341)):
        i = 8+6*j-shift
        assert match(16, i, 33, pos-shift) == ("V", j)
        assert match(16, i+1, 7, 12+6*j) == ("B", j)
        assert pins[events[7, 13+6*j][0]] == ("Y", j)
    assert match(18, 214, 7, 211) == ("Y", 33)
    match(18, 215, 35, 195)
    match(52, 178, 35, 196)
    assert match(52, 179, 33, 190-shift) == ("V", 33)

    degree = [0]*len(links)
    for edges in links:
        for y, _, _ in edges:
            degree[y] += 1
    order = [i for i, n in enumerate(degree) if not n]
    for x in order:
        for y, _, _ in links[x]:
            degree[y] -= 1
            if not degree[y]:
                order.append(y)
    assert len(order) == len(links)
    return order, links, pins, direct


def fit(net, d, extra, shift, strict):
    """Integer half-units. Each receipt occurs one specified flight after its issue."""
    order, links, pins, direct = net
    unit = len(order)+1
    flights = [(2*d+2*extra*(x in direct))*unit for x in range(len(order))]
    # The strict witnesses use extra=2 or shift=2. The limiting rows tie.
    phase = dict(A=-8, B=8-2*d, U=0, V=8+extra+shift, Y=8+(extra+shift)//2)
    fixed = {}
    for x, (tag, j) in pins.items():
        date = 24*j+phase[tag]-2*shift*(tag == "V" and x in direct)
        fixed[x] = date*unit - (flights[x] if tag in "UVY" else 0)
    times = [-unit*unit*40]*len(order)
    for x in order:
        if x in fixed:
            if times[x] > fixed[x]:
                return False
            times[x] = fixed[x]
        for y, old, recv in links[x]:
            limit = times[x]+old*flights[x]-recv*flights[y]+int(strict)
            times[y] = max(times[y], limit)
    assert all(times[y]+recv*flights[y] >= times[x]+old*flights[x]+int(strict)
               for x in order for y, old, recv in links[x])
    assert all(times[x] == t for x, t in fixed.items())
    return True


def check():
    raw = decompress((HERE / "books.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == READ["DIGEST"]
    p, q = json.loads(raw).values()
    assert p["roster"] == q["roster"] and p["sink"] == q["sink"]
    for early in (True, False):
        name = "early-full" if early else "late-full"
        assert p["arms"][name]["words"] == q["arms"][name]["words"]
        net = contacts(p, early)
        assert fit(net, 0, 0, 0, False)
        assert fit(net, 4, 0, 0, False)
        assert fit(net, 2, 2, 0, True)
        assert fit(net, 2, 0, 2, True)
        assert not fit(net, 2, 0, 0, True)
        del net
    return 2, 260165, 662


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
