"""Score the common incidence, signed inventories and independently paid work."""

from collections import Counter, defaultdict
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
PARTICLES = HERE.parents[1]
meter = runpy.run_path(str(PARTICLES / "charge" / "transfer" / "check.py"))
load, panel, calibrate, sparse = (
    meter[key] for key in ("book", "panel", "calibrate", "sparse")
)
geometry = runpy.run_path(str(PARTICLES / "charge" / "neighbourhood" / "check.py"))
contacts, working = (geometry[key] for key in ("contacts", "working"))


def sites_for(h, role):
    sides = contacts(h)
    c, a, b = (sides[(role + i) % 3] for i in range(3))
    m, n = (contacts(v)[(contacts(v).index(h) + 1) % 3] for v in (a, b))
    return h, c, a, b, m, n


def direct_standards(data, key, roster, c, m, n):
    for holding in (0, 1, 2):
        raw = data["standards"][f"{key}/{holding}"]
        measured = panel(raw, roster, Counter(), Counter())
        assert set(measured) == {c, m, n}
        for v in (c, m, n):
            assert measured[v][0] == holding
            assert raw[str(v)][0][0] == 2 - holding
            assert raw[str(v)][0][4] == contacts(v)[measured[v][1]]


def inspect(row, sites, roster, setting, q, offsets):
    h, c, a, b, m, n = sites
    missing = setting.startswith("vacant")
    preset = setting == "preset-B"
    residents = {h, a, b} if missing else {h, c, a, b}
    source = a if setting in ("A", "vacant-A") else b
    grants = [] if setting == "blank" else [source]
    assert row["grants"] == grants
    traffic, credits = Counter(), Counter()
    reference = panel(row["cold"], roster, traffic, credits)
    assert set(reference) == set(sites)
    first = {
        h: c,
        a: m if preset else h,
        b: h,
        c: h,
        m: contacts(m)[0],
        n: contacts(n)[0],
    }
    for v, (balance, side) in reference.items():
        assert balance == int(v in residents) and contacts(v)[side] == first[v]

    stock = Counter(residents)
    stock.update(grants)
    signed = Counter({v: q.get(v, 0) for v in grants})
    books = defaultdict(list)

    def observe(raw):
        holdings = panel(raw, roster, traffic, credits)
        local = {}
        for v in sites:
            count, side = holdings[v]
            opening, cold_side = reference[v]
            table = offsets.get(v, (0, 0, 0))
            assert count == stock[v]
            assert side == (cold_side + sum(w < 3 for w in books[v])) % 3
            local[v] = (count - opening) * q.get(v, 0) + table[side] - table[cold_side]
        assert sparse(local) == sparse(signed)
        assert sum(local.values()) % 3 == sum(q.get(v, 0) for v in grants) % 3
        return sparse(local)

    admission = observe(row["admission"])
    assert admission == ({source: q[source]} if grants else {})
    trace = []
    common = None
    terminal = row["admission"]
    terminal_signed = admission
    for cut in row["cuts"]:
        sent, got = [], []
        for name, raw in cut["entries"].items():
            v = int(name)
            doors, payers = roster[name]
            for letter in bytes.fromhex(raw):
                assert letter < 6
                if letter < 3:
                    assert (
                        letter == (reference[v][1] + sum(w < 3 for w in books[v])) % 3
                    )
                    sent.append((v, doors[letter], credits[v], len(books[v]) + 1))
                else:
                    got.append((payers[letter - 3], v))
                    credits[v] += 1
                books[v].append(letter)
        ((sender, recipient, credit, version),) = sent
        assert got == [(sender, recipient)] and stock[sender] == 2
        assert {v for v, count in stock.items() if count > 1} == {sender}
        stock[sender] -= 1
        stock[recipient] += 1
        signed[sender] -= q.get(recipient, 0)
        signed[recipient] += q.get(recipient, 0)
        traffic[sender, recipient] += 1
        trace.append((sender, recipient, credit, version))
        terminal = cut["panel"]
        terminal_signed = observe(terminal)
        if recipient == c:
            assert common is None and credits[c] == 1
            common = terminal[str(c)]
            assert common[0][0] == int(missing) and common[0][4] == h
            assert terminal_signed == sparse({source: q[source], h: -q[c], c: q[c]})

    if not grants:
        expected = []
    elif missing:
        expected = [source, h, c]
    elif setting == "B":
        expected = [b, h, c, h, a, h, b, n]
    else:
        expected = [source, h, c, h, a, m]
    assert [ev[:2] for ev in trace] == list(zip(expected, expected[1:]))
    assert all(v <= 1 for v in stock.values())
    assert not terminal_signed.get(m) and not terminal_signed.get(n)
    charge = q[c]
    if setting == "A":
        assert terminal_signed == sparse({a: -charge, h: charge, c: charge})
    elif setting == "B":
        assert terminal_signed == sparse({b: -charge, a: charge, c: charge})
    elif preset:
        assert terminal_signed == sparse({a: charge, b: charge, c: charge, h: charge})
    prices = tuple(terminal[str(v)][0][0] for v in (m, n))
    assert all(terminal[str(v)][0][4] == contacts(v)[0] for v in (m, n))
    return dict(
        common=common, c_book=books[c], m_book=books[m], prices=prices, trace=trace
    )


def archived_meter():
    data = load(
        PARTICLES
        / "matter"
        / "signed"
        / "repeated_incidence"
        / "matched_probe"
        / "books.json.gz"
    )
    detector, payee = data["detector"], data["payee"]
    assert (detector, payee) == (32676891, 32676884)
    for row in data["panels"]:
        for name, cost in (("blank", 2), ("source0", 1)):
            attempts = row["blank"] if name == "blank" else row["singles"][name]["task"]
            assert len(attempts) == cost + 1
            assert all(stage == {"books": {}, "status": 8} for stage in attempts[:-1])
            closing = attempts[-1]
            assert closing["status"] == 0 and closing["books"][str(detector)] == "00"
            (letter,) = bytes.fromhex(closing["books"][str(payee)])
            assert row["roster"][str(payee)][1][letter - 3] == detector
    return detector, payee


def main():
    data = load(HERE / "books.json.gz")
    q, offsets = calibrate(load(PARTICLES / "charge" / "books.json.gz"))
    previous_meter, previous_payee = archived_meter()
    assert data["hubs"] == [32676887, 32670721]
    assert len(data["cases"]) == 72 and len(data["standards"]) == 36
    for idx, hub in enumerate(data["hubs"]):
        for role in range(3):
            sites = sites_for(hub, role)
            h, c, a, b, m, n = sites
            assert (
                set(sites).intersection(q) == {c, a, b}
                and q[c] == q[a] == q[b] == idx + 1
            )
            if idx == role == 0:
                assert (m, contacts(m)[0]) == (previous_meter, previous_payee)
            for pri, roster in enumerate(data["rosters"]):
                for name, (doors, payers) in roster.items():
                    assert tuple(doors) == contacts(int(name))
                    assert payers == sorted(
                        (v for v in doors if working(v)), reverse=bool(pri)
                    )
                key = f"{h}/{role}/{pri}"
                direct_standards(data, key, roster, c, m, n)
                result = {
                    setting: inspect(
                        data["cases"][f"{key}/{setting}"],
                        sites,
                        roster,
                        setting,
                        q,
                        offsets,
                    )
                    for setting in (
                        "blank",
                        "A",
                        "B",
                        "preset-B",
                        "vacant-A",
                        "vacant-B",
                    )
                }
                ra, rb, imitation = (result[k] for k in ("A", "B", "preset-B"))
                assert ra["c_book"] == rb["c_book"] == imitation["c_book"]
                assert ra["common"] == rb["common"] == imitation["common"]
                assert ra["m_book"] == imitation["m_book"] and len(ra["m_book"]) == 1
                assert ra["trace"][-1] == (a, m, 1, 3) and imitation["trace"][-1] == (
                    a,
                    m,
                    1,
                    2,
                )
                assert ra["prices"] == imitation["prices"] == (1, 2) and rb[
                    "prices"
                ] == (2, 1)
                assert all(
                    result[k]["prices"] == (2, 2)
                    for k in ("blank", "vacant-A", "vacant-B")
                )
    print(
        "72 native records and 36 work calibrations. Both signs, three rotations and two priorities."
    )
    print(
        "Common C work, complementary catcher prices, unused-door control and prior physical work meter verified."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
