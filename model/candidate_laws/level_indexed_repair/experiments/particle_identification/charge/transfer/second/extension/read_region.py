"""Read the new guide books using the predicted centres and the old calibration."""
from collections import Counter, defaultdict
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
lab = runpy.run_path(str(HERE / "check.py"))
contacts, panel, book = (lab[name] for name in ("contacts", "panel", "book"))
q, offset = lab["calibrate"](book(lab["CHARGE"] / "books.json.gz"))


def audit(guide, d, arm, case, roster, prefix):
    s, u, t, b, w, z, p, r, y, e = guide
    j, = set(contacts(s)) & set(contacts(w))
    x, = set(contacts(j)) - {s, w}
    k, = set(contacts(d)) & set(contacts(e))
    f, = set(contacts(d)) - {k, x}
    c, = set(contacts(e)) - {w, k}
    a, = set(contacts(c)) & set(contacts(y))
    assert x in contacts(d) and q[k] + q[w] == 3
    assert all(v not in q for v in (a, c, e, j, d, f))
    assert case["grants"] == ([u] * 5 if arm == "neutral" else [s] + [u] * 4)
    traffic, credits = Counter(), Counter()
    cold = panel(case["cold"], roster, traffic, credits)
    assert set(cold) == set(guide[:-1]) | {j, d}
    residents = {s, u, b, w, z, p, r, y, a, c, e, k, d}
    if arm == "vacant":
        residents.remove(d)
    assert all(n == int(v in residents) for v, (n, _) in cold.items())
    stock = Counter(residents)
    stock.update(case["grants"])
    sign = Counter()
    for v in case["grants"]:
        sign[v] += q.get(v, 0)
    books = defaultdict(list)
    next_door = {v: start for v, (_, start) in cold.items()}

    def verify_prices(readings):
        observed = panel(readings, roster, traffic, credits)
        assert observed.keys() == cold.keys()
        for v, (units, direction) in observed.items():
            n, start = cold[v]
            turns = sum(word < 3 for word in books[v])
            assert units == stock[v] and direction == (start + turns) % 3
            # Reconstruct the local inventory again from measured prices.
            rotor = offset.get(v, (0, 0, 0))
            value = (units - n) * q.get(v, 0) + rotor[direction] - rotor[start]
            assert (value - sign[v]) % 3 == 0
        return observed

    verify_prices(case["admission"])
    after = None
    local = None
    for step, cut in enumerate(case["cuts"]):
        sent, received = Counter(), Counter()
        for name, raw in cut["entries"].items():
            v = int(name)
            doors, payers = roster[name]
            assert tuple(doors) == contacts(v)
            for word in bytes.fromhex(raw):
                assert word < 6
                if word < 3:
                    assert word == next_door.get(v, word)
                    next_door[v] = (word + 1) % 3
                    sent[v, doors[word]] += 1
                else:
                    received[payers[word - 3], v] += 1
                    credits[v] += 1
                books[v].append(word)
        assert sent and sent == received
        outgoing = Counter()
        for (v, _), n in sent.items():
            outgoing[v] += n
        assert all(stock[v] > count for v, count in outgoing.items())
        for (v, dest), count in sent.items():
            assert count == 1
            stock[v] -= 1
            stock[dest] += 1
            sign[v] -= q.get(dest, 0)
            sign[dest] += q.get(dest, 0)
        traffic.update(sent)
        measured = verify_prices(cut["panel"])
        if after is None:
            assert cut["entries"] == prefix["cuts"][step]["entries"]
            if (b, w) in sent:
                assert credits[w] == 1 and step == len(prefix["cuts"]) - 2
                after = [w]
            continue
        ((payer, recipient),) = sent
        assert after[-1] == payer
        after.append(recipient)
        if recipient == d:
            assert credits[d] == 1 and payer == k and credits[k] == 1
            assert measured[d] == (1 if arm == "vacant" else 2, contacts(d).index(f))
            assert cut["panel"][str(d)][0][0] == int(arm == "vacant")
            local = {v: n % 3 for v, n in sign.items() if n % 3}
    assert max(stock.values()) == 1
    assert traffic.total() == sum(len(v) for v in books.values()) // 2
    if arm == "divert":
        assert after == [w, b, y, a, c, e, w, j, x]
        assert local is None and not books[d]
        return books
    path = [w, b, y, a, c, e, w, j, w, e, k, d]
    assert after == (path if arm == "vacant" else path + [f])
    expected = {j: q[k], k: q[k]}
    if arm == "neutral":
        expected[s] = q[k]
    assert local == expected == {v: n % 3 for v, n in sign.items() if n % 3}
    assert credits[w] == 3 and credits[j] == 2 and credits[f] == int(arm != "vacant")
    # Independent exterior witness. Price the particular S-to-U task,
    # since the cheapest task at S costs the same in both controls.
    price, = [row[0] for row in case["cuts"][-1]["panel"][str(s)] if row[4] == u]
    assert price == (1 if arm == "neutral" else 3)
    return books


def verify(predicted):
    original = book(HERE.parent / "books.json.gz")
    shifted = book(HERE.parent / "neutral.json.gz")
    archive = book(HERE / "region.json.gz")
    assert len(archive["cases"]) == 48 and len(archive["rosters"]) == 2
    for i, guide in enumerate(original["guides"]):
        d = predicted[i]
        window = {d}
        for _ in range(2):
            window |= {u for v in window for u in contacts(v) if lab["working"](u)}
        assert len(window) in (9, 10)
        assert guide[0] not in window and guide[4] not in window
        j, = set(contacts(guide[0])) & set(contacts(guide[4]))
        k, = set(contacts(d)) & set(contacts(guide[-1]))
        assert {j, k} <= window and j not in contacts(d)
        for p, roster in enumerate(archive["rosters"]):
            key = f"{i}/{p}/"
            results = {}
            for arm in ("full", "vacant", "divert", "neutral"):
                reference = (shifted["cases"][key + "five"] if arm == "neutral"
                             else original["cases"][key + "full"])
                results[arm] = audit(guide, d, arm, archive["cases"][key + arm], roster, reference)
            assert all(results["full"][v] == results["neutral"][v] for v in window)
            assert results["full"][guide[0]] != results["neutral"][guide[0]]
    print("All 48 regional exposures verified. Equal local books survive the neutral launch.")
