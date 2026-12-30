"""Read named payer tickets, keeping unresolved opportunities out of the denominator."""

from collections import Counter
from pathlib import Path
from runpy import run_path
import gzip
import json

HERE = Path(__file__).resolve().parent
READ = run_path(str(HERE.parent / "read.py"))
RIG = READ["RIG"]
LAB = RIG["LAB"]
IDS, OFFSETS, CONTACTS = RIG["layout"](202)
GRID = LAB["discs"]["region"]["grid"]
CENTRE = IDS[RIG["CENTRE"]]
PHASES = (2, 4, 6)
FIXED = (0, 256, 2048, 8192)


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def side(u, v):
    return next(k for k in range(3) if GRID["door"](202, u, k)[0] == v)


def inlet(u, v):
    active = [GRID["door"](202, u, k)[0] for k in range(3)]
    slots = sorted(w for w in active if not GRID["drains"](202,w))
    return 3 + slots.index(v)


def audit_tickets(row, prepared=False):
    words = {int(u):bytes.fromhex(w) for u,w in row["books"].items()}
    for p in RIG["STATIONS"]:
        u = IDS[p]
        for q in CONTACTS(p):
            v = IDS[q]
            outgoing = side(v,u)
            incoming = inlet(u,v)
            assert [w//8 for w in words[v] if w%8 == outgoing] == [
                w//8 for w in words[u] if w%8 == incoming]
    if not prepared:
        for x,y,charged,heard,debit,credit in row["payments"]:
            u,v = int(x),int(y)
            assert charged%8 == side(u,v) and heard%8 == inlet(v,u)
            assert charged == [w for w in words[u] if w%8<3][debit-1]
            assert heard == [w for w in words[v] if w%8>=3][credit-1]
    return READ["books"](202,row,RIG["PATHS"])


def ticks(word):
    # Mark each named payer receipt. A following local issue closes its
    # intake. Keep unresolved clocks in place so later ticks keep their date.
    result = []
    intake = []
    for op in word:
        if op >= 3:
            intake.append(op)
            continue
        count = intake.count(5)
        if count == 1:
            result.append(int(3 in intake) + int(4 in intake) - 1)
        elif count > 1:
            result.extend(["multiple"] * count)
        intake.clear()
    result.extend(["unclosed"] * intake.count(5))
    return result


def look(series, first):
    if first + 1 > len(series):
        return "short"
    pair = series[first-1:first+1]
    if "unclosed" in pair:
        return "unclosed"
    if "multiple" in pair:
        return "multiple"
    return "hit" if pair == [1,-1] else "miss"


def classify(words, offsets, stats):
    series = [ticks(words[p]) for p in RIG["STATIONS"]]
    for k in offsets:
        parts = [look(v, begin+k) for v,begin in zip(series,PHASES,strict=True)]
        for i, part in enumerate(parts):
            stats[i][part] += 1
        for flag in ("short","unclosed","multiple","miss","hit"):
            if flag in parts:
                stats[3][flag] += 1
                break
    return series


def counts():
    return [Counter() for _ in range(4)]


def main():
    rows = load(HERE / "ordinary.json.gz")
    assert set(map(int,rows)) == set(range(1477,1493))
    result = {}
    ready = []
    for seed in range(1477,1493):
        sample = rows[str(seed)]
        raw = sample["banks"]["blank"]["books"]
        eligible = all(
            next(w%8 for w in bytes.fromhex(raw[str(IDS[x])]) if w%8 < 3) == side(IDS[x],IDS[y])
            for path in RIG["PATHS"] for x,y in zip(path,path[1:]))
        assert sample["available"] == eligible
        assert set(sample["banks"]) == ({"blank","local","original"} if eligible else {"blank","local"})
        if eligible:
            ready.append(seed)
        for arm,row in sample["banks"].items():
            words = audit_tickets(row)
            paid = row["payments"]
            if arm == "local":
                assert len(paid) == 2 and int(paid[0][0]) == CENTRE and paid[0][1] == paid[1][0]
            elif arm == "original":
                assert len(paid) == 4
            else:
                assert not paid
            for tag, offsets in [(str(x), [x]) for x in FIXED] + [("scan",range(2048))]:
                stats = result.setdefault(arm,{}).setdefault(tag,counts())
                series = classify(words,offsets,stats)
            if arm == "blank":
                assert all(all(x==1 for x in v[:7]) and len(v)>=7 for v in series)
    controls = load(HERE.parent / "wider.json.gz")
    for delay in (0,1):
        for arm in RIG["ARMS"]:
            row = controls[f"202/44/0/{delay}"][arm]
            words = audit_tickets(row, prepared=True)
            s=counts()
            classify(words,[0],s)
            hit = int(arm in ("both","swapped") and not delay)
            assert all(v["hit"] == hit for v in s)
            s=counts()
            classify(words,[delay],s)
            assert all(v["hit"] == int(arm in ("both","swapped")) for v in s)
    # A fourteen-layer experiment needs no exterior outside the first thirteen
    # links for an issue closure. This also checks the physical collector gap.
    distances = LAB["discs"]["region"]["region"]
    assert GRID["protected"](202).isdisjoint(distances(CENTRE // 2,44))
    for p,expected in zip(RIG["STATIONS"],(22,24,24),strict=True):
        u = IDS[p]
        assert u%2==1
        d = distances(u//2,30)
        assert min(n for h,n in d.items() if GRID["drains"](202,2*h)) == expected
    out = {"eligible_seeds":ready, "fixed_offsets":FIXED,"counts":result}
    assert json.loads((HERE / "counts.json").read_text()) == json.loads(json.dumps(out))
    print(json.dumps(out,sort_keys=True,indent=2))
    for arm,r in result.items():
        n=len(ready) if arm=="original" else 16
        assert all(v.total()==n*2048 for v in r["scan"])
        assert all(all(v.total()==n for v in r[str(k)]) for k in FIXED)
    return out


if __name__ == "__main__":
    assert __debug__
    main()
