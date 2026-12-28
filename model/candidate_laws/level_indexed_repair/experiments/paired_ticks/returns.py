"""An extremal comparison using only three matched payments on two registers."""

from ... import Settlement, advance_reserved, prepare, reserve


DOSE = {0: 4, 6: 2, 12: 1, 15: 1, 18: 2, 22: 1, 31: 1, 36: 1}


def contacts(bank, u, v):
    def read(site, peer, kind):
        return [
            e
            for e in bank.journal(site)
            if e["kind"] == kind and e["peer"] == bank.a.address(peer)
        ]

    sent = read(u, v, "debit")
    received = read(v, u, "credit")
    pairs = []
    for n, (s, r) in enumerate(zip(sent, received, strict=True), 1):
        assert s["contact"] == r["contact"] and s["contact"][2] == n
        assert s["packetLabels"] == r["packetLabels"]
        pairs.append((s["clock"]["credit"], r["clock"]["credit"]))
    return pairs


def bracket(bank, a, b, ordinals):
    outward = contacts(bank, a, b)
    back = contacts(bank, b, a)
    i, j, k = ordinals
    a1, b1 = outward[i - 1]
    b2, a2 = back[j - 1]
    a3, b3 = outward[k - 1]
    assert 0 < a1 < a2 < a3 and 0 < b1 < b2 < b3
    return (a1, a2, a3), (b1, b2, b3)


def replay():
    cold = Settlement(prepare(level=0, seed=1615, placement=1, stock=2)).advance()
    assert cold.settled
    nine = bracket(cold, 2, 1, (2, 2, 3))
    assert nine == ((5, 6, 9), (3, 6, 7))
    # At the first issue the opening stock plus five receipts has funded
    # six debits. The only unit left is the resident.
    entry = list(cold.journal(2))[11]
    assert entry["kind"] == "debit" and entry["peer"] == cold.a.address(1)
    assert entry["contact"][2] == 2 and entry["clock"]["credit"] == 5
    b = list(cold.journal(1))
    assert b[12]["peer"] == cold.a.address(2) and b[12]["contact"][2] == 2
    assert all(r["kind"] == "debit" and r["clock"]["credit"] == 6 for r in b[12:14])

    base = Settlement(prepare(level=0, seed=1519, placement=1, stock=2)).advance()
    assert base.settled
    bank = advance_reserved(reserve(base, DOSE), DOSE)
    assert bank.settled
    twelve = bracket(bank, 0, 3, (12, 12, 14))
    assert twelve == ((34, 35, 38), (33, 37, 38))
    assert int(base.credit[0]) == 34 and int(base.credit[3]) == 32
    assert int(base.debit[0]) == 35
    # The first three issues use the three doors and keep one unit in hand.
    # A fourth issue before any intake is decisive even without service times.
    opening = list(bank.journal(0))
    assert opening[70]["grantsSincePrevious"] == [4]
    assert all(r["kind"] == "debit" for r in opening[70:74])
    return nine, twelve
