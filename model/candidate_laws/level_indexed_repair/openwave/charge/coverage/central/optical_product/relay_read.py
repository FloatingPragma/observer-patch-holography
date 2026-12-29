"""Compare P's reference and test using only its six local closure records."""

from collections import Counter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
Q = run_path(str(HERE / "payout_read.py"))
OPT, D, T, N, Z, P, K, ARM, load, peers = (
    Q[k] for k in ("OPT", "D", "T", "N", "Z", "P", "K", "ARM", "load", "peers")
)
SURVEY = run_path(str(OPT / "p_handoff.py"))


def decode(raw):
    words = bytes.fromhex(raw)
    assert words.endswith(b"\x03")
    slots = words.split(b"\x03")[:-1]
    assert len(slots) == 6 and set(slots) == {b"", b"\x05"}
    a, b = slots[:3], slots[3:]
    assert a.count(b"\x05") == 1 and b in (a, [b""] + a[:2])
    return a.index(b"\x05") + 1, str(int(a == b))


def trace(trial, panel, arm):
    limit, funds = arm
    lines = iter(trial["trace"])
    stock = Counter({u: n for u, (n, k) in panel.items()})
    stock.update({D: funds, T: 2 - funds, Z: 4, K: 18, N: 1})
    doors = {u: k for u, (n, k) in panel.items()}
    heard = []

    def issue(u):
        row = next(lines)
        if stock[u] < 2:
            assert row == [u]
            return
        k = doors[u]
        v = peers(u)[k]
        ticket = Q["HAND"]["ticket"](u, v)
        assert row == ticket
        stock[u] -= 1
        stock[v] += 1
        doors[u] = (k + 1) % 3
        if v == P:
            heard.append(ticket[-1])

    for j in range(6):
        if j == 3:
            assert (
                doors[Z] == panel[Z][1]
                and stock[Z] == 1
                and stock[N] == panel[N][0] + 2
            )
            for _ in range(limit):
                issue(D)
            issue(N)
            issue(N)
        if j > 3:
            stock[Z] += 1
        issue(Z)
        for _ in range(3):
            issue(K)
    assert not list(lines) and bytes(heard).hex() == trial["book"]
    return decode(trial["book"])


def verify():
    expected = Q["verify"]()
    survey = load(OPT / "p_survey.json.gz")
    SURVEY["read"](survey)
    run_path(str(OPT / "incident_faces_read.py"))["verify"](
        load(OPT / "incident_faces.json.gz")
    )
    rows = load(HERE / "relay.json.gz")
    assert len(rows) == 72 and set(rows) == set(survey)
    counts = Counter()
    for key, row in rows.items():
        setting, sense, source, station, dest, cut = key.split("/")
        assert int(station) == D and cut in ("available", "after")
        k = (int(dest), "before" if cut == "available" else "after")
        panel = SURVEY["priced"](survey[key]["prices"], SURVEY["SITES"])
        panel.update(SURVEY["priced"](row["extra"], (K, P)))
        assert panel[Z][0] == panel[P][0] == 0 and panel[K][0] == 1
        assert panel[N][1] == 1 and peers(N)[2] == Z
        result = [
            trace(t, panel, arm) for t, arm in zip(row["paired"], ARM, strict=True)
        ]
        ref = 1 + (peers(Z).index(P) - panel[Z][1]) % 3
        assert {j for j, b in result} == {ref}
        bits = "".join(b for j, b in result)
        assert bits == expected[k]
        fixed = Q["classify"]([dict(book=w) for w in row["fixed"]])
        assert ref in (2, 3)
        assert fixed == (bits if ref == 2 else "00000")
        counts[setting, ref, fixed != bits] += 1
        if source == "flight":
            assert row == rows[key.replace("/flight/", "/last/")]
    assert counts == {
        ("original", 2, False): 24,
        ("low", 3, True): 20,
        ("low", 3, False): 4,
        ("high", 2, False): 16,
        ("high", 3, True): 8,
    }
    return counts


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(verify())
