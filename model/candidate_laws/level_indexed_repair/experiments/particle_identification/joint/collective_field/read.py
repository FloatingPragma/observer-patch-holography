"""Score two independent field surveys, every science payment and the signed catchers."""

from collections import Counter, defaultdict
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
PI = HERE.parents[1]
CAL = runpy.run_path(str(PI / "joint/recurring_charge/read.py"))
read_books, meter, signed = (CAL[k] for k in ("read_books", "meter", "signed"))
CLOCK, WITNESS = 32670793, 32670798
MODES = {"off", "seam+", "seam-", "remote+", "remote-"}


def load(path):
    with gzip.open(path, "rt") as f:
        return json.load(f)


def merge(frames):
    words = defaultdict(str)
    for frame in frames:
        for u, tape in frame.items():
            words[u] += tape
    return dict(words)


def tickets(words, roster):
    _, paid = read_books(words, roster)
    assert all(tag == 0 for u, v, tag in paid)
    return Counter({(u, v): n for (u, v, _), n in paid.items()})


def hands(words, roster, expected):
    local, _ = read_books(words, roster)
    result = {}
    for u, events in local.items():
        out = [v for kind, v, tag in events if kind == "out"]
        if out:
            assert len(out) == 1
            result[u] = roster[str(u)][0].index(out[0])
    assert set(result) == expected
    return result


def price(row, roster, u):
    local, paid = read_books(row["words"], roster)
    out = local[u]
    assert len(out) == sum(paid.values()) == row["free"] + 1
    assert row["cost"] in (1, 2) and (row["cost"] == 1 or not row["free"])
    doors = roster[str(u)][0]
    h = doors.index(out[0][1])
    assert out == [("out", doors[(h + i) % 3], 0) for i in range(len(out))]
    return 2 + row["free"] - row["cost"], h


def face_value(ring, h, roster):
    total = 0
    for k, u in enumerate(ring):
        doors = roster[str(u)][0]
        prev, nxt = doors.index(ring[k - 1]), doors.index(ring[(k + 1) % 6])
        assert (nxt - prev) % 3 == 1
        total -= int(nxt < h[u]) - int(prev < h[u])
    return total


def audit(row, group, faces, mode, roster, q, offsets, original):
    s, u, t, b, w, z, p, r, y, e = group
    f, g = faces
    assert f[:2] == [w, e] and g[:2] == [e, w] and set(f) & set(g) == {w, e}
    catch = f[2]
    (other,) = set(roster[str(g[4])][0]) - {g[3], g[5]}
    bonds = [(w, e), (f[3], f[4]), (g[5], g[4])]
    endpoints = {v for edge in bonds for v in edge}
    assert (
        len(endpoints) == 6
        and catch != other
        and {catch, other}.isdisjoint(endpoints | set(group))
    )
    assert (
        q[s] == q[w]
        and signed(q[catch]) == -signed(q[s])
        and all(not q.get(v, 0) for v in (b, e, CLOCK, WITNESS))
    )
    watchers = set(offsets) | set(f + g)
    base = hands(row["baseline"], roster, watchers)
    first = hands(row["prepared"]["doors"], roster, watchers)
    sign = signed(q[s])
    field = 1 if mode.endswith("+") else -1 if mode.endswith("-") else 0
    expected = Counter()
    funding = []
    for k, (a, c) in enumerate(bonds):
        active = mode.startswith("seam") if k == 0 else mode.startswith("remote")
        if active:
            edge = (a, c) if field == 1 else (c, a)
            funding += [edge[0]] * 2
            expected[edge] += 1
        else:
            funding += [a, c]
    assert Counter(row["field"]) == Counter(funding) and len(funding) == 6
    assert tickets(row["preparation"], roster) == expected
    assert tickets(row["closing"], roster) == {(CLOCK, WITNESS): 1}
    stock = Counter([s, u, b, z, p, r, y, *endpoints, CLOCK, WITNESS])
    cold_work = {
        int(j): price(v, roster, int(j)) for j, v in row["prepared"]["work"].items()
    }
    assert all(
        n == stock[j] and h == first[j] for j, (n, h) in cold_work.items() if j in first
    )
    assert all(n == stock[j] for j, (n, h) in cold_work.items())
    pre = tuple(
        face_value(c, first, roster) - face_value(c, base, roster) for c in faces
    )
    circulation = tuple(
        sum(expected[a, c] - expected[c, a] for a, c in zip(loop, loop[1:] + loop[:1]))
        for loop in faces
    )
    assert pre == (-field, field) and pre == tuple(-n for n in circulation)
    at = row["cuts"]["arrival"]["at"]
    through = merge(row["frames"][:at])
    assert through == original
    assert len(tickets(through, roster)) > 1
    assert all(
        not any(src in ends or dst in ends for src, dst in tickets(through, roster))
        for ends in (set(bonds[1]), set(bonds[2]))
    )
    start = stock.copy()
    stock.update({s: 1, u: 4})
    inventory = Counter({s: q[s]})
    dates = {w: sum(n for (_, v), n in expected.items() if v == w)}
    measured = {}

    def compare(key, panel):
        h = hands(panel["doors"], roster, watchers)
        for site, record in panel["work"].items():
            j = int(site)
            n, door = price(record, roster, j)
            assert n == stock[j] and (j not in h or door == h[j])
        local = {
            j: signed(
                q.get(j, 0) * (stock[j] - start[j])
                + offsets[j][h[j]]
                - offsets[j][first[j]]
            )
            for j in offsets
        }
        actual = {j: signed(n) for j, n in inventory.items() if signed(n)}
        assert {j: n for j, n in local.items() if n} == actual
        measured[key] = (actual, tuple(face_value(c, h, roster) for c in faces))

    emit = row["cuts"]["emission"]["at"]
    assert emit == at + 1
    for i, frame in enumerate(row["frames"], 1):
        paid = tickets(frame, roster)
        for (src, dst), count in paid.items():
            assert dst // 2 % 257 != 139
            stock[src] -= count
            stock[dst] += count
            inventory[src] -= count * q.get(dst, 0)
            inventory[dst] += count * q.get(dst, 0)
            if dst == w:
                dates[w] += count
        if i == at:
            assert paid[b, w] == 1 and dates[w] == 1 + int(mode == "seam-")
            compare("arrival", row["cuts"]["arrival"]["panel"])
            assert measured["arrival"][0] == {w: sign}
            assert {j: n for j, n in stock.items() if n > 1} == {w: 2}
        if i == emit:
            dest = b if mode == "seam+" else e
            assert paid == {(w, dest): 1}
            compare("emission", row["cuts"]["emission"]["panel"])
            assert measured["emission"][0] == {w: sign}
            face_response = tuple(
                a - c
                for a, c in zip(
                    measured["emission"][1], measured["arrival"][1], strict=True
                )
            )
            assert face_response == ((0, -1) if dest == b else (-1, 1))
            assert {j: n for j, n in stock.items() if n > 1} == {dest: 2}
    compare("end", row["end"])
    assert all(n in (0, 1) for n in stock.values())
    hit = int(mode in ("remote+", "seam-"))
    assert stock[catch] == hit and stock[other] == 1 - hit
    assert measured["end"][0].get(catch, 0) == -sign * hit
    return dict(
        pre=pre,
        arr=measured["arrival"][1],
        first=b if mode == "seam+" else e,
        signed=-sign * hit,
        hit=hit,
        sign=sign,
    )


def main():
    data = load(HERE / "books.json.gz")
    old = load(PI / "charge/transfer/second/books.json.gz")
    ref = load(PI / "joint/recurring_charge/books.json.gz")
    assert data["guides"] == old["guides"] and len(data["runs"]) == 2
    count = 0
    for priority, node in enumerate(data["runs"]):
        roster = node["roster"]
        q, offsets = meter(roster, ref["support"], ref["reporters"])
        nsign = Counter()
        for k, (group, faces, rows) in enumerate(
            zip(data["guides"], data["faces"], node["rows"], strict=True)
        ):
            assert set(rows) == MODES
            parts = []
            for cut in old["cases"][f"{k}/{priority}/full"]["cuts"]:
                parts.append(cut["entries"])
                if str(group[4]) in parts[-1]:
                    break
            result = {
                name: audit(row, group, faces, name, roster, q, offsets, merge(parts))
                for name, row in rows.items()
            }
            sign = result["off"]["sign"]
            nsign[sign] += 1
            for field in ("+", "-"):
                near = result["seam" + field]
                far = result["remote" + field]
                assert near["pre"] == far["pre"] and near["arr"] == far["arr"]
                assert (
                    tuple(x - y for x, y in zip(near["arr"], result["off"]["arr"]))
                    == near["pre"]
                )
            assert result["seam+"]["signed"] - result["seam-"]["signed"] == sign
            assert result["remote+"]["signed"] - result["remote-"]["signed"] == -sign
            count += len(rows)
        assert nsign == {-1: 3, 1: 3}
    assert count == 60
    print(
        "60 ordinary releases. Both opposite field sources agree on both faces before launch and at signed capture."
    )
    print(
        "First work destination, seam +/-: B/E; remote +/-: E/E. First payout transfers zero ternary charge."
    )
    print(
        "At the far catcher F, signed deposition (+ field minus - field) is q for the seam and -q for remote drive."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
