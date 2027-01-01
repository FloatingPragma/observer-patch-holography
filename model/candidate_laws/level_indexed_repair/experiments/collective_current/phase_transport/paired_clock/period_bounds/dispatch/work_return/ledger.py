"""Replay the apparatus and reconstruct each release from the paid contacts."""
from collections import Counter, defaultdict
from pathlib import Path
from runpy import run_path

D = run_path(str(Path(__file__).with_name("design.py")))
N, W, P, Z = CREW = D["CREW"]
R, BUYERS = D["R"], D["BUYERS"]
TABLE = R["table"]()


def signed(row):
    return {int(v): bytes.fromhex(w) for v, w in row["words"].items()}


def prepare(data, row, s, order, buy):
    graph = {int(v): sides for v, sides in data["graph"].items()}
    hand = {int(v): h for v, (_, h) in data["start"].items()}
    stock = {int(v): n for v, (n, _) in data["start"].items()}
    assert all(n in (0, 1) for n in stock.values())
    raw = signed(row)
    book = defaultdict(bytearray)

    def issue(v):
        assert stock[v] > 1
        d = hand[v]
        stock[v] -= 1
        hand[v] = (d+1) % 3
        book[v].append(d)
        u = graph[v][0][d]
        if u is not None:
            stock[u] += 1
            book[u].append(3 + graph[u][1].index(v))
        return u

    def grant(letter, keep=False):
        v = CREW["NWPZ".index(letter)]
        stock[v] += 1
        while v in CREW:
            v = issue(v)
        assert v in BUYERS
        if not keep:
            stock[v] -= 1
        return v

    for k in "W" + D["command"](s):
        grant(k)
    (report, _), = R["decode"](raw[N][:len(book[N])], TABLE)
    assert R["reading"](report) == s
    ready = hand.copy()
    saved = [grant(k, True) for k in order[:4]]
    assert len(set(saved)) == 4
    if buy:
        assert row["requests"] == sorted(set(BUYERS)-set(saved))
        for v in sorted(BUYERS):
            stock[v] += int(v in row["requests"])
            assert stock[v] == 2
            u = issue(v)
            assert u in CREW[1:]
            stock[u] -= 1
            stock[v] += 2
            for _ in range(2):
                dest = issue(v)
                if dest is not None:
                    stock[dest] -= 1
    else:
        assert not row["requests"]
    for k in order[4:]:
        grant(k)
    assert book == raw and hand == ready
    assert sum(c >= 3 for c in raw[N]) == 20
    bill = tuple(int(u in saved) for u in BUYERS)
    assert bill == D["M"]["vector"](s, order[:4])
    return (graph, hand, stock), D["code"](bill)


def settle(opening, pair, funded, budget, audit=None):
    """No dates. Reconstruct legal service opportunities, accounting for every payment."""
    x, y = pair
    graph, ready, start = opening
    stock, hand = start.copy(), ready.copy()
    for k in funded:
        stock[BUYERS[int(k)-1]] += 1
    stock[x] += budget
    active = {u for u, n in stock.items() if n > 1}
    assert all(u % 2 == 0 for u in active)
    book = defaultdict(bytearray)
    credits, issues, ranks = Counter(), Counter(), Counter()
    last = {}
    known = defaultdict(Counter)
    marks = {x: [], y: []}
    incoming = defaultdict(list)
    visits = []
    while active:
        offers = defaultdict(list)
        for u in active:
            for _ in range(min(stock[u] - 1, 3)):
                stock[u] -= 1
                k = hand[u]
                book[u].append(k)
                hand[u] = (k+1) % 3
                issues[u] += 1
                ranks[u] += 1
                if audit is not None:
                    audit.local(u, last, len(visits), credits[u], ranks[u])
                v = graph[u][0][k]
                if v is not None:
                    assert (u+v) % 2 == 1
                    offers[v].append((graph[v][1].index(u), u, ranks[u], issues[u]))
        j = len(visits)
        seen = {}
        for v, offers_here in offers.items():
            contacts = []
            for slot, u, rank, issue in sorted(offers_here):
                stock[v] += 1
                book[v].append(slot+3)
                credits[v] += 1
                ranks[v] = 0
                if audit is not None:
                    audit.local(v, last, j+1, credits[v], 0)
                    audit.edge(u, v, rank, credits[v]-credits[u])
                for tag in pair:
                    known[v][tag] = max(known[v][tag], known[u][tag])
                if v in marks:
                    known[v][v] = credits[v]
                    marks[v].append(known[v][x if v == y else y])
                contact = (j, u, credits[u], issue, credits[v])
                contacts.append(contact)
                incoming[v].append(contact)
            seen[v] = contacts
        visits.append(seen)
        assert j < 500
        # An overfunded sender may still be waiting for its next visit.
        active = {u for u in stock if u % 2 != j % 2 and stock[u] > 1}
        if not active and any(n > 1 for n in stock.values()):
            visits.append({})
            active = {u for u in stock if stock[u] > 1}
    assert max(stock.values()) == 1
    return book, marks, incoming, visits


def echo(panel, pair, prep, trial, opening, funded, power, audit=None):
    """Read the question and answer only from X and Y, then audit both routes."""
    x, y = pair
    book = signed(trial)
    offsets = []
    for u, old in zip(pair, panel["initial"], strict=True):
        recorded = bytes(old) + signed(prep).get(u, b"")
        offsets.append(sum(c >= 3 for c in recorded))
    marks = {}
    for i, u in enumerate(pair):
        series = trial["marks"][i]
        assert series == sorted(series)
        marks[u] = [max(0, m-offsets[1-i]) for m in series[offsets[i]:]]
        assert len(marks[u]) == sum(c >= 3 for c in book[u])
    # Every nonempty X intake is followed by at least one X issue.
    assert opening[2][x] == 1
    first, group, prev = [], [], False
    for c in book[x]:
        if c >= 3:
            first.append(first[-1] if prev else len(first)+1)
            group.append((group[-1] if group else 0) + int(not prev))
        prev = c >= 3

    def cross(u, threshold):
        return next((j for j, m in enumerate(marks[u], 1) if m >= threshold), None)

    j = cross(y, 4)
    k = cross(x, j) if j else None
    result, frames, incoming, visits = settle(opening, pair, funded, power, audit)
    assert result == book and frames == marks
    if not k:
        return None
    t, sender, launch, ix, _ = incoming[y][j-1]
    r, payer, reply, iy, _ = incoming[x][k-1]
    start = first[k-1]
    assert visits[r][x][0][-1] == start
    assert sum(x in turn for turn in visits[:r+1]) == group[k-1]
    return (start, group[k-1], k, sender == x, payer == y, launch, ix, j, reply,
            iy, (r+1-t)//2, incoming[y][j][1] if j < len(incoming[y]) else None)


def trials(audit=None):
    data = D["READ"]["read"](D["HERE"] / "returns.json.gz",
          "1e7f4d0c88db52911e57f8c2d96a85abbcf36e1e51a7d2efdc03b4bc858d9d23")
    reference = R["LAB"]["read"]("books.json.gz")
    for label in D["LABELS"]:
        for i, pair in enumerate(D["PAIRS"]):
            for flip in (0, 1):
                panel = data.pop(f"{label}-{pair[0]}-{flip}")
                assert all(panel["graph"][u] == v for u, v in reference[label]["chart"].items())
                assert all(panel["start"][u] == v for u, v in
                           reference[label]["preparation"]["start"].items())
                runs = panel["runs"]
                for a, b in D["M"]["REPLIES"]:
                    for idx, order in enumerate(D["M"]["ORDERS"]):
                        for buy in (True, False):
                            prep = runs.pop(f"{a}{b}-{idx}-{int(buy)}")
                            opening, paid = prepare(panel, prep, (a, b), order, buy)
                            keys = set(D["GRID"] if idx == 0 else [paid])
                            assert set(prep["free"]) == (keys | {"ten", "spent"} if buy else {"kept"})
                            for key, trial in prep["free"].items():
                                refund = {"spent": "", "kept": "", "ten": paid}.get(key, key)
                                if audit is not None:
                                    audit.case = (label, pair[0], flip, a, b, idx, key)
                                result = echo(panel, pair, prep, trial, opening, refund,
                                              10 if key == "ten" else 11, audit)
                                yield (label, i, flip, (a, b), idx, key, paid, result)
                assert not runs
    assert not data
