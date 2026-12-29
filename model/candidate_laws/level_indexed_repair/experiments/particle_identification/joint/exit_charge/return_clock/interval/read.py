"""Reconstruct the clock bracket from local notebooks and bilateral tickets."""
from collections import Counter
from fractions import Fraction as F
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
RETURN = runpy.run_path(str(HERE.parent / "read.py"))
load, prior = RETURN["load"], RETURN["PRIOR"]
A, B, C = 32670721, 33358336, 33363969
E, W, X = 33358348, 33358361, 33358338


def ledger(frame, roster):
    issue, receipt = Counter(), Counter()
    for u, raw in frame.items():
        doors, slots = roster[u]
        for byte in bytes.fromhex(raw):
            assert 0 <= byte < 6
            if byte < 3:
                issue[int(u), doors[byte]] += 1
            else:
                receipt[slots[byte-3], int(u)] += 1
    assert issue == receipt
    return issue


def chain(frames, roster):
    edges = []
    for frame in frames:
        counts = ledger(frame, roster)
        assert counts.total() == 1
        edges.append(next(iter(counts)))
    assert all(u[1] == v[0] for u,v in zip(edges,edges[1:]))
    return [edges[0][0], *(v for _,v in edges)]


def words(row, u):
    return b"".join(bytes.fromhex(f.get(str(u), "")) for f in row["frames"])


def priced(row, roster, ring, rim, weights, test):
    prices = prior["PRICES"]
    traffic, credits = Counter(), Counter()
    panels = row["panels"]
    cold = prices(panels["cold"], roster, traffic, credits)
    q = dict(zip(ring + rim, weights, strict=True))
    bias = {}
    for u in ring:
        offset = [F(0)]
        for v in roster[str(u)][0]:
            offset.append(offset[-1]+q[u]-q[v])
        assert offset[-1] == 0
        bias[u] = offset[:3]

    def read(key, expect):
        panel = prices(panels[key], roster, traffic, credits)
        result = {}
        extra = {}
        for u, (n,k) in panel.items():
            n0,k0 = cold[u]
            value = (n-n0)*q[u]
            if u in bias:
                value += bias[u][k]-bias[u][k0]
            if n != n0:
                extra[u] = n-n0
            if value:
                result[u] = value
        assert extra == {expect:1} and result == {expect:F(1,3)}

    if test == "original":
        read("source", A)
    for f in row["frames"]:
        edges = ledger(f, roster)
        traffic.update(edges)
        for (_,v),n in edges.items():
            credits[v] += n
        if test == "outer" and any(v == A for _,v in edges):
            read("source", A)
        if (A,B) in edges:
            read("receipt1", B)
        if (B,C) in edges:
            read("issue", C)
        if (C,B) in edges:
            read("receipt2", B)


def main():
    d = load(HERE/"books.json.gz")
    historical = load(HERE.parent/"books.json.gz")
    ring, rim, roster, rows = (d[k] for k in ("ring","rim","roster","cases"))
    weights = RETURN["effective_meter"](ring+rim)
    assert len(rows) == 14
    assert roster[str(B)][1] == [C,rim[1],A]
    for g, prev in (("return","return/0"),("divert","turn2/0")):
        def row(name):
            return rows[g+"/"+name]
        old = row("original")
        native = row("outer")
        assert old["frames"] == [s["entries"] for s in historical["cases"][prev]["cuts"]]
        for name in ("outer","break","source_off","fake"):
            assert row(name)["funds"] == [E]
        assert all(ledger(f, roster) for v in rows.values() for f in v["frames"])
        original = chain(old["frames"], roster)
        coupled = chain(native["frames"], roster)
        capture = coupled.index(A)
        assert len(coupled) == 18 and coupled[capture:capture+len(original)] == original
        assert coupled[:3] == [E,W,33358366] and coupled[-2:] == [X,W]
        assert W not in coupled[2:-1] and coupled.count(B) == (2 if g == "return" else 1)
        # Preserve a positive delay for each distinct send, receipt and reissue.
        # Normalize the two observed W credits to 0 and 1, with either of two
        # delays at B, and make all the remaining causal gaps equally positive.
        left = 1                 # W receives the first of the 17 contacts.
        right = 2*(len(coupled)-1)-1    # W receives the last.
        target = 2*capture+1     # B receives the contact from A.
        assert coupled[capture:capture+3] == [A,B,C]
        for delay in (F(1,100), F(99,100)):
            other = (1-delay)/(right-left-1)
            timeline = [F(0)]
            for step in range(left,right):
                timeline.append(timeline[-1]+(delay if step == target else other))
            assert timeline[-1] == 1
            assert timeline[target+1-left]-timeline[target-left] == delay
        assert words(old,W) == b""
        assert words(native,B) == words(old,B) and words(native,C) == words(old,C)
        assert words(native,A) == bytes([5])+words(old,A)
        for name in ("original","outer"):
            priced(row(name),roster,ring,rim,weights,name)
        assert chain(row("break")["frames"],roster) == coupled[:-1]
        assert words(row("break"),W) == bytes([4,1])
        assert set(native["residents"]) ^ set(row("source_off")["residents"]) == {A,32670725}
        assert chain(row("source_off")["frames"],roster) == coupled[:capture+1]
        assert not words(row("source_off"),B) and words(row("source_off"),W) == bytes([4,1])
        # Same initial residents, same funding, and exactly one different ready door.
        fake = row("fake")
        assert set(native["residents"]) == set(fake["residents"])
        assert native["aims"].keys() == fake["aims"].keys()
        assert [u for u in native["aims"] if native["aims"][u] != fake["aims"][u]] == ["33358363"]
        counterfeit = chain(fake["frames"],roster)
        assert counterfeit[:3] == coupled[:3] and counterfeit[-2:] == coupled[-2:]
        assert not set(counterfeit) & set(ring)
        assert words(native,W) == words(fake,W) == bytes([4,1,5])
        local = row("local")
        assert [ledger(f,roster) for f in local["frames"]] == [
            Counter({(A,B):1,(rim[1],B):1}), Counter({(B,C):1,(B,rim[1]):1})]
        assert words(local,B) == bytes([4,5,0,1])
        early = prior["PRICES"](local["panels"]["mixed"], roster,
                                 Counter({(A,B):1,(rim[1],B):1}), Counter({B:2}))
        assert early[B][0] == 3
        assert chain(row("local_off")["frames"],roster) == [rim[1],B,C]
        assert words(row("local_off"),B) == bytes([4,0])
        print(g, "17 clocked contacts; W receipts 1 and 2 enclose the original B word",
              words(native,B).hex(), "with the same signed single at both first handoffs.")
    print("Cut report, stopped source and one-door bypass distinguish the clock's reading from the signed passage.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
