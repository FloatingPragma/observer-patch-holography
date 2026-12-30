"""Compare local work-based clock intervals at 52 and 56 using only causal receipts."""

from collections import defaultdict, deque
from math import gcd
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
READ = run_path(str(HERE.parent / "read.py"))
SOURCE = run_path(str(HERE.parent / "source_control.py"))
RANGE = run_path(str(HERE.parents[1] / "clock_sweep/higher_dose/signed_clock/source_transfer/read.py"))
HOMES = (52, 56)


def frontier(books, pay, receive, kind):
    """Keep the latest foreign predecessor at each named receipt in the full event DAG."""
    after = defaultdict(list)
    degree = defaultdict(int)
    marks = {}
    words = {}
    def before(a,b):
        after[a].append(b)
        degree[b] += 1
    for key, text in books.items():
        u = int(key)
        tape = bytes.fromhex(text)
        count = defaultdict(int)
        previous = 0
        for page, op in enumerate(tape, 1):
            degree[u,page] += 0
            if page > 1:
                before((u,page-1),(u,page))
            if u in HOMES:
                if kind == "work":
                    count[u, str(op)] += 1
                if op >= 3:
                    if kind in ("word", "both_inlets") and previous:
                        start = previous-1 if kind == "both_inlets" else previous
                        count[u, tape[start:page].hex()] += 1
                    marks[u,page] = len(words.setdefault(u,[]))+1
                    words[u].append(((u,page),dict(count)))
                    previous = page
    for e,(issue,_) in pay.items():
        u,v,_ = e
        before((u,issue),(v,receive[e][0]))
    ready = deque(e for e,n in degree.items() if n == 0)
    past = defaultdict(lambda: [0,0])
    rows = [[],[]]
    seen = 0
    while ready:
        e = ready.popleft()
        seen += 1
        if e in marks:
            u = e[0]; side = HOMES.index(u); idx = marks[e]
            own = words[u][idx-1]
            k = past[e][1-side]
            if k:
                foreign = words[HOMES[1-side]][k-1]
                rows[1-side].append((foreign,own))
            past[e][side] = idx
        for child in after[e]:
            degree[child] -= 1
            for i in (0,1):
                past[child][i] = max(past[child][i],past[e][i])
            if not degree[child]:
                ready.append(child)
    assert seen == len(degree)
    return rows,words


def lookup_rows(rows, words, events):
    # For an explicitly named directed comparison, a later foreign predecessor
    # also certifies the requested earlier local receipt through its own book.
    times = {e:v for items in words.values() for e,v in items}
    pairs = {(u,v) for side in rows for (u,_),(v,_) in side}
    result = defaultdict(int)
    for a,b in events:
        assert any(u[0] == a[0] and u[1] >= a[1] and v == b for u,v in pairs)
        for key,c in times[b].items(): result[key]+=c
        for key,c in times[a].items(): result[key]-=c
    return result


def samples():
    for label,b,p,r in RANGE["RANGES"]["all_trials"]():
        yield (96,*label),b,p,r
    for source,_,_,cases in RANGE["verified"]():
        for name,b,p,r in cases:
            yield (source, name),b,p,r


def preparations():
    base, free = SOURCE["PREP"]["BASE"], SOURCE["PREP"]["FREE"]
    load = base["load_file"]
    key = "202/1477"
    panel = load(free / "training.json.gz")[key]
    known = {int(k):v for k,v in panel["roster"].items()}
    archive = load(free.parent / "books.json.gz")[key]
    extra = load(free.parent / "projected/neighbours.json.gz")[key]
    control = RANGE["HELD"]["BASE"]["records"](Path(RANGE["HERE"]) / "books.json.gz")
    known.update({int(k):v for k,v in control["roster"].items()})
    sink = archive["sink"]
    for q in [92,94,95,96,97,98,100,128]:
        b = base["source_pages"](archive,extra,5,q) if q==96 else control["panels"][str(q)]["source"]
        # Collector departures have no clock or outgoing edge at the collector.
        pay, got = {}, {}
        for k, words in b.items():
            u = int(k)
            sent = defaultdict(int); received = defaultdict(int)
            c = 0
            for i,op in enumerate(bytes.fromhex(words),1):
                if op<3:
                    v = known[u][0][op]
                    if v!=sink:
                        sent[v]+=1;pay[u,v,sent[v]]=(i,c)
                else:
                    v=known[u][1][op-3];received[v]+=1;c+=1
                    got[v,u,received[v]]=(i,c)
        assert pay.keys()==got.keys()
        yield (q,),b,pay,got
