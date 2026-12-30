"""Decode each reader alone, then check every native issue against its receipt."""

from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
C = run_path(str(HERE / "cycle.py"))
R = C["R"]
P, Y, WORK, EDGES, READERS = (C[k] for k in ("P", "Y", "WORK", "EDGES", "READERS"))
M, G = R["M"], R["G"]


def read(i, raw):
    """Only incoming words between the opening and closing of the paid assay."""
    v, source, marker = READERS[i]
    signal, end = [R["SLOT"](u, v) for u in (source, marker)]
    assert signal != end
    frames = bytes.fromhex(raw).split(bytes([end]))
    assert len(frames) == R["FRAMES"] + 1 and not frames.pop()
    key = 0
    for frame in frames:
        assert frame in (b"", bytes([signal]))
        key = 4 * key + bool(frame)
    return C["decoder"]()[i][key]


def verify(books, width, hand, stock):
    """Reconstruct both books from issued doors, controls and admission order."""
    warm, probe = books
    pages = {}

    def send(u):
        j = hand[u]
        v = EDGES[u][j]
        assert stock[u] > 1
        stock[u] -= 1
        hand[u] = (j + 1) % 3
        if v in stock:
            stock[v] += 1
        pages.setdefault(str(u), bytearray()).append(j)
        pages.setdefault(str(v), bytearray()).append(R["inlet"](u, v, width))
        return v

    for u in WORK:
        stock[u] += 1
    while any(stock[u] > 1 for u in WORK):
        for u in WORK:
            while stock[u] > 1:
                send(u)
    assert {u: a.hex() for u, a in pages.items()} == warm
    assert set(stock.values()) == {1}
    pages.clear()
    for _ in range(R["FRAMES"]):
        u = R["FAR"]
        stock[u] += 1
        while u in WORK:
            u = send(u)
        for tag in R["PROBES"]:
            stock[tag] += 3
            for _ in range(3):
                send(tag)
    assert {u: a.hex() for u, a in pages.items()} == probe
    return sum(hand[u] * C["UNITS"][u] for u in WORK)


def campaign(row, anchor, width, labels):
    assert row["source"] == anchor["source"] and row["prep"] == anchor["prep"]
    assert row["path"] == anchor["cases"]["real"]["tickets"]
    assert set(row["cuts"]) == {"7", "8", "9", "10"}
    assert set(map(int, row["start"])) == set(EDGES)
    hand = {int(u): j for u, (n, j) in row["start"].items() if n == 1}
    assert set(hand) == set(EDGES)
    stock = dict.fromkeys(EDGES, 1)
    assert set(G["GUIDE"][:8]).isdisjoint(EDGES)
    observations = {}
    for n, (u, v, out, incoming, *_) in enumerate(row["path"], 1):
        if u in WORK:
            assert stock[u] == 2 and hand[u] == out
            assert EDGES[u][out] == v and R["inlet"](u, v, width) == incoming
            stock[u] -= 1
            hand[u] = (out + 1) % 3
        if v in WORK:
            stock[v] += 1
        if n < 7:
            continue
        roster = row["cuts"][str(n)]
        assert set(roster) == {name for name, *_ in R["menu"](n)}
        for name, donor, k in R["menu"](n):
            books = roster[name]
            left, right = (read(i, books[1][str(reader)])
                           for i, (reader, _, _) in enumerate(READERS))
            amounts = stock.copy()
            if donor is not None:
                amounts[donor] += k
            assert left == right == verify(books, width, hand.copy(), amounts)
            observations[n, name] = left
    base = observations[7, "stop"]
    moved = observations[8, "stop"]
    for n, name in observations:
        if n == 7:
            expected = 0
            if name != "stop":
                u, k = map(int, name.split("/"))
                expected = C["PRICE"][u] * k
        else:
            expected = 0 if name == "remove" else 11
        x = observations[n, name]
        assert (labels[x] - labels[base]) % 30 == expected % 30
    for n in (8, 9):
        assert observations[n, "stop"] == observations[n, "replace"] == moved
    assert moved == observations[10, "stop"] == observations[7, f"{P}/1"]
    assert moved != observations[7, f"{Y}/1"]
    assert observations[8, "remove"] == base != observations[9, "remove"]
    for k in (-1, 1, 2, 3, 6, 30, 395, 396, 397):
        a, b = (observations[7, f"{u}/{k}"] for u in (P, Y))
        assert (a == b) == (k == 396)
    return observations


def check():
    assert C["eight"]() == ({0: 1458, -4: 738, 3: 216, -3: 54},
                            {0: 486, -4: 1890, 3: 72, -3: 18})
    assert C["smallest"]() == {10: 11}
    C["alternative"]()
    grid = run_path(str(HERE.parents[1] / "incident_burst/levels.py"))
    sites = R["SITES"] | set(G["GUIDE"])
    roster = {u: grid["peers"](u) for u in sites}
    for level in range(12, 203):
        assert not grid["G"]["compare"](roster, level, grid["image"])
    labels = C["quotient"]()
    data = M["load"](HERE / "books.json.gz")
    original = M["load"](HERE.parent / "books.json.gz")
    bench = M["load"](HERE.parents[1] / "books.json.gz")
    assert set(data) == {f"{s}/{w}" for s in (-1, 1) for w in (5, 6, 7)}
    first = None
    for key, row in data.items():
        sense, width = key.split("/")
        anchor = original[f"{sense}/4"]
        M["compare_pricing"](anchor, bench[f"{sense}/flight"])
        table = campaign(row, anchor, int(width), labels)
        if first is None:
            first = table
        assert first == table
        # Only the slot at a passive edge recipient differs on the narrow mount.
        for n, roster in row["cuts"].items():
            for tag, books in roster.items():
                reference = data[f"{sense}/6"]["cuts"][n][tag]
                for book, other in zip(books, reference, strict=True):
                    wide = book.copy()
                    if width == "5" and "33363982" in wide:
                        raw = wide["33363982"]
                        assert raw == "03" * (len(raw) // 2)
                        wide["33363982"] = "05" * (len(raw) // 2)
                    assert wide == other
    return first


if __name__ == "__main__":
    assert __debug__
    readings = check()
    print(len(readings), "comparisons on each of six mounts, two independent readings.")
    print("Both arrivals give +11 modulo 30. Equal batches first meet at 396.")
