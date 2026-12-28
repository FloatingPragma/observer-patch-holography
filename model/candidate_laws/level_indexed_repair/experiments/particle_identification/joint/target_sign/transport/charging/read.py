"""Reconstruct the source inventories and reciprocal work from paid bilateral tickets."""

from collections import Counter
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
OLD = HERE.parents[2] / "recurring_charge"
reader = runpy.run_path(str(OLD / "read.py"))
assay, meter, books, signed = (
    reader[k] for k in ("assay", "meter", "read_books", "signed")
)
U, S, T, P, N = 32676887, 32676884, 32676880, 32676882, 32674317
R, Q, Z, MINUS = 32676893, 32676977, 32670723, 32676894
PROGRAMS = (
    "",
    "A",
    "B",
    "AA",
    "BB",
    "AB",
    "BA",
    "AAB",
    "ABA",
    "BAA",
    "AAAA",
    "AAA",
    "BBB",
    "BBBB",
)


def read(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def stock_reading(probe, roster, u):
    local, paid = books(probe["words"], roster)
    word = local[u]
    assert all(role == "out" for role, _, _ in word)
    assert len(word) == 1 + probe["free"] == sum(paid.values())
    doors = roster[str(u)][0]
    start = doors.index(word[0][1])
    assert [v for _, v, _ in word] == [doors[(start + i) % 3] for i in range(len(word))]
    assert probe["cost"] in (1, 2)
    return 2 + probe["free"] - probe["cost"]


def inventory(words, roster, q, offsets, stock):
    sides = assay(words, roster, offsets)
    return {z: signed(sides[z] + q.get(z, 0) * stock[z]) for z in offsets}


def delta(a, b):
    assert a.keys() == b.keys()
    return {z: signed(a[z] - b[z]) for z in a if a[z] != b[z]}


def apply(words, roster, stock, u, expected):
    local, paid = books(words, roster)
    assert [v for kind, v, _ in local.get(u, []) if kind == "out"] == expected
    assert sum(paid.values()) == len(expected) and all(z == u for z, _, _ in paid)
    assert stock[u] - len(expected) >= 1
    stock[u] -= len(expected)
    stock.update(expected)
    return local.get(u, [])


def score(row, roster, q, offsets, x, pilot, prog):
    # Independent five-site work assays on the parent's second-receipt cut.
    stock = Counter({S: 1, T: 1, P: 1, N: 1 - x, U: 3 + x})
    expected = Counter(
        {P: 11 + prog.count("A"), R: 1 + 3 * prog.count("B"), Q: 1 + (pilot == "clock")}
    )
    expected[Z] = 26 - sum(expected.values())
    assert Counter(row["grants"]) == expected and len(row["grants"]) == 26
    stock.update(row["grants"])
    open_inv = inventory(row["opening"], roster, q, offsets, stock)
    drive = []
    for c in prog:
        if c == "B":
            drive.append(R)
        drive.append(P)
    if pilot == "material":
        drive.append(P)
    if pilot == "clock":
        drive.append(Q)
    intake = []
    for u, (actor, words) in zip(drive, row["drives"], strict=True):
        assert actor == u
        receivers = {P: [U, N, R], R: [32676868, MINUS, P], Q: [T]}[u]
        entries = apply(words, roster, stock, u, receivers)
        if u == P:
            assert entries[0] == ("out", U, 2)
            intake.append(entries[0])
    assert len(intake) == len(prog) + (pilot == "material")
    before = inventory(row["before"], roster, q, offsets, stock)
    panel = [S, T, P, U]
    inn = [stock_reading(row["inlet"][str(z)], roster, z) for z in panel]
    assert inn == [stock[z] for z in panel]
    first = (S, T, P)[1 - x]
    doors = roster[str(U)][0]
    count = stock[U] - 1
    ports = [doors[(doors.index(first) + j) % 3] for j in range(count)]
    entries = apply(row["payout"], roster, stock, U, ports)
    assert row["stop"] == 8 and all(
        tag == (3 if intake else 1) for _, _, tag in entries
    )
    out = [stock_reading(row["outlet"][str(z)], roster, z) for z in panel]
    assert out == [stock[z] for z in panel]
    gains = tuple(out[i] - inn[i] for i in range(3))
    assert gains == tuple(ports.count(z) for z in (S, T, P))
    return open_inv, before, gains


def main():
    if not __debug__:
        raise SystemExit("Enable assertions.")
    data = read(HERE / "books.json.gz")
    old = read(OLD / "books.json.gz")
    parent = read(HERE.parent / "books.json.gz")
    assert len(data) == 288
    for pr in (0, 1):
        (roster,) = [
            p["roster"] for p in old["panels"] if p["priority"] == pr and not p["gap"]
        ]
        q, offsets = meter(roster, old["support"], old["reporters"])
        assert len(q) == 36 and len(offsets) == 85
        assert [signed(q.get(z, 0)) for z in (P, R, Q, Z, U, MINUS)] == [
            1,
            0,
            0,
            0,
            0,
            -1,
        ]

        def arm(mode, x, pilot, prog):
            return data[f"{pr}/{mode}/{x}/{pilot}/{prog or 'off'}"]

        for x in (-1, 0, 1):
            prefix = parent[f"{pr}/live/{x}"]
            assert [
                stock_reading(prefix["cut"]["work"][str(z)], roster, z)
                for z in (S, T, P, N, U)
            ] == [1, 1, 1, 1 - x, 3 + x]
            for pilot in ("park", "clock", "material"):
                scores = {
                    k: score(arm("live", x, pilot, k), roster, q, offsets, x, pilot, k)
                    for k in PROGRAMS
                }
                for prog, (initial, pre, gains) in scores.items():
                    n, b = len(prog), prog.count("B")
                    assert delta(initial, scores[""][0]) == (
                        {P: signed(n - b)} if signed(n - b) else {}
                    )
                    after = {P: signed(n), MINUS: signed(-b)}
                    assert delta(pre, scores[""][1]) == {
                        z: y for z, y in after.items() if y
                    }
                    ref = arm("live", 0, pilot, prog)
                    if x:
                        ref_open, ref_pre, _ = score(
                            ref, roster, q, offsets, 0, pilot, prog
                        )
                        assert delta(initial, ref_open) == delta(pre, ref_pre) == {U: x}
                    if pilot == "clock":
                        other = arm("live", x, "park", prog)
                        clocked = arm("live", x, "clock", prog)
                        assert other["payout"] == clocked["payout"]
                        assert (
                            clocked["inlet"][str(T)]["free"]
                            == other["inlet"][str(T)]["free"] + 1
                        )
                    if pilot == "park" and prog in ("", "A", "B", "AB", "BA", "AAB"):
                        assert arm("live", x, pilot, prog) == arm(
                            "local", x, pilot, prog
                        )

                def k(both, one, two):
                    return tuple(
                        a - b - c + z
                        for a, b, c, z in zip(
                            *(scores[v][2] for v in (both, one, two, "")), strict=True
                        )
                    )

                units = (-1, 1, 0) if pilot != "material" else (0, -1, 1)
                for first, second in (("A", "A"), ("B", "B"), ("A", "B"), ("B", "A")):
                    assert k(first + second, first, second) == units
                for mixed in ("AAB", "ABA", "BAA"):
                    assert k(mixed, "AA", "B") == (
                        (-1, 0, 1) if pilot != "material" else (1, -1, 0)
                    )
                if pilot != "material":
                    assert k("AAAA", "AA", "AA") == ((0, -1, 1))
                for source in ("A", "B"):
                    w = [scores[source * n][2] for n in range(5)]
                    assert all(w[4][i] - w[3][i] == w[1][i] - w[0][i] for i in range(3))
                    if pilot != "material":
                        g = w[0][1]
                        assert [v[1] for v in w] == [g, g, g + 1, g + 1, g + 1]
    print(
        "288 exposures. Gates, source signs, paired tickets and independently purchased tasks checked."
    )
    print(
        "At outlet T, K(AA)=K(AB)=K(BA)=K(BB)=+1 with or without its local clock pilot."
    )
    print(
        "K(2A,B)=0 and K(2A,2A)=-1 there. A material pilot at U gives unit contrast -1 instead."
    )
    print(
        "Every live intake profile agrees with its local substitute on the six enrolled programs."
    )
    print(
        "Both pure-source drives obey W(4)-W(3)=W(1)-W(0) componentwise at all three measured stores."
    )


if __name__ == "__main__":
    main()
