"""Read the two classical command orders at D and the pages delivered to P.

Every location in a payment or rescue panel is decoded at both ends. A page
is dated on its author's receipt count. The later N/Z reporter payments are
part of the probe, including N's extra receipt at D after the two commands.
"""

from collections import Counter, defaultdict
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
JOIN = run_path(str(HERE / "joined_read.py"))
J, load, peers = (JOIN[k] for k in ("J", "load", "peers"))
T, D, B, N, Z, X, P, W = (JOIN[k] for k in ("T", "D", "B", "N", "Z", "X", "P", "W"))
SITES = (T, D, B, N, Z, X, P, W)
SETTINGS = ("source", "local", "no-source", "plain", "no-guard")
CASES = ("flight", "last", "capture", "blank")


class Ledger:
    def __init__(self, case, setting):
        self.mask = Counter()
        self.credits = Counter()
        self.pages = defaultdict(lambda: [None, None])
        if setting != "plain":
            self.mask.update(
                {N: 2, X: 4, Z: 16, P: 16, W: 8 * int(setting != "no-guard")}
            )
            if setting == "local":
                self.mask[D] = 1
            if setting in ("source", "no-guard"):
                self.mask[B if case == "last" else 1940] = 1

    def pay(self, u, v, issue, receipt):
        mask = self.mask[u]
        assert issue == 8 * mask + peers(u).index(v)
        assert receipt == 8 * mask + J["COLD"]["from_payer"](u, v)
        self.credits[v] += 1
        joined = self.mask[v] | mask
        for i, bits in enumerate((3, 5)):
            if joined != self.mask[v] and joined == bits:
                assert self.pages[v][i] is None
                self.pages[v][i] = [v, self.credits[v]]
            if self.pages[v][i] is None:
                self.pages[v][i] = self.pages[u][i]
        self.mask[v] = joined

    def prices(self, panel):
        assert set(map(int, panel)) == set(SITES)
        out = {}
        for u in SITES:
            attempts = panel[str(u)]
            assert attempts and all(t[0] == 0 for t in attempts[:-1])
            rescue = attempts[-1][0]
            assert rescue in (1, 2) and (len(attempts) == 1 or rescue == 1)
            k = attempts[0][1] % 8
            assert k in range(3)
            for i, (_, issue, received) in enumerate(attempts):
                d = (k + i) % 3
                assert issue == self.mask[u] * 8 + d
                assert received == self.mask[u] * 8 + J["COLD"]["from_payer"](
                    u, peers(u)[d]
                )
            out[u] = (len(attempts) + 1 - rescue, k)
        return out


def run_case(source_case, setting, ref, raw, row, donors, h):
    assert (
        set(row) == {"events", "initial", "after", "P", "pages"}
        and len(row["after"]) == 2
    )
    science = "at_D" if source_case != "blank" else "base"
    low = bytes(b % 8 for b in bytes.fromhex(raw)).hex()
    assert low == ref["prefixes"][science]
    path = J["COLD"]["BASE"]["BASE"]["decode_prefix"](low, ref["start"])
    detector = Ledger(source_case, setting)
    stream = bytes.fromhex(raw)
    for a, b, issue, receipt in zip(
        path[:-1], path[1:], stream[::2], stream[1::2], strict=True
    ):
        detector.pay(a, b, issue, receipt)
    old = J["price_panel"](ref["prices"][science])
    state = detector.prices(row["initial"])
    # The four primers fund N/X/W/Z. X and P were initially vacant.
    for u in (T, D, B, N, Z, W):
        n, k = old[u]
        assert state[u] == (n + int(u in (N, Z, W)), k)
    assert state[X][0] == 1 and state[P][0] == 0
    base_d = JOIN["value"](D, state[D], h)
    base_t = JOIN["value"](T, state[T], h)
    dates_before = detector.credits[D]
    assert dates_before == int(source_case != "blank")
    mechanical = []
    words = []
    logs = iter(row["events"])
    gives = Counter({N: 1, X: 1, W: 1, Z: 1})

    def grant(u, n):
        a, k = state[u]
        state[u] = a + n, k
        gives[u] += n

    def turn(u):
        for _ in range(3):
            payer, v, issue, receipt = next(logs)
            assert payer == u
            n, k = state[u]
            assert n >= 2 and peers(u)[k] == v
            detector.pay(u, v, issue, receipt)
            state[u] = n - 1, (k + 1) % 3
            if v in state:
                m, d = state[v]
                state[v] = m + 1, d
            mechanical.append((u, v))
            if v == P:
                words.append(receipt)
            if u == D:
                yield v

    for j, donor in enumerate(donors):
        grant(D, 2)
        grant(donor, 3)
        assert not list(turn(donor))
        if j == 0:
            grant(W, 3)
            assert not list(turn(W))
        assert JOIN["value"](D, state[D], h) == base_d - 3
        restored = False
        for v in turn(D):
            restored |= v == X
            assert JOIN["value"](D, state[D], h) == base_d - (0 if restored else 3)
        assert restored and JOIN["value"](T, state[T], h) == base_t
        assert detector.prices(row["after"][j]) == state
        assert state[D] == old[D]
    for u in (N, Z):
        grant(u, 3)
        assert not list(turn(u))
    assert next(logs, None) is None and len(mechanical) == 21
    assert gives == {N: 7, X: 4, D: 4, W: 4, Z: 4}
    assert JOIN["value"](D, state[D], h) == base_d - 1
    assert state[D] == (old[D][0] + 1, old[D][1])
    assert JOIN["value"](T, state[T], h) == base_t
    assert bytes(words).hex() == row["P"]
    assert row["pages"] == {str(u): detector.pages[u] for u in SITES}
    return state, mechanical, detector.pages, bytes(words), base_d, base_t


def verify(data):
    op = load(HERE / "paired_star.json.gz")
    h = JOIN["verify"](load(HERE / "joined.json.gz"))
    assert set(data) == {"prefixes", "trials"}
    keys = set()
    pairs = set()
    for sense in (-1, 1):
        for case in CASES:
            ref = op["trials"][f"{sense}/{case}"]
            cold = J["price_panel"](ref["prices"]["base"])
            opening = {u: JOIN["value"](u, cold[u], h) for u in (D, T)}
            for setting in SETTINGS:
                key = f"{sense}/{case}/{setting}"
                keys.add(key)
                compare = []
                for name, donors in (("NX", (N, X)), ("XN", (X, N))):
                    shot = f"{key}/{name}"
                    pairs.add(shot)
                    row = data["trials"][shot]
                    st, events, pages, word, d, t = run_case(
                        case, setting, ref, data["prefixes"][key], row, donors, h
                    )
                    live = case != "blank"
                    assert d - opening[D] == -int(live) and t - opening[T] == int(live)
                    assert [u for u, v in events if v == D] == [*donors, N]
                    assert len(word) == 1 and word[0] % 8 == 5
                    visible = setting == "local" or (
                        setting in ("source", "no-guard") and live
                    )
                    writes = [None, None]
                    which = int(name == "XN")
                    if visible:
                        writes[which] = [D, 1 + int(live)]
                    assert pages[D] == writes
                    delivered = writes.copy()
                    if setting == "no-guard" and live and name == "NX":
                        delivered[0] = [N, 2]
                    assert pages[P] == delivered
                    bits = (
                        0
                        if setting == "plain"
                        else 2
                        | 4
                        | 16
                        | (8 * int(setting != "no-guard"))
                        | int(visible)
                    )
                    assert word == bytes([8 * bits + 5])
                    compare.append((st, Counter(events), word))
                # D's first payer changes, but total directed tasks, final
                # holdings/doors, and P's one marked receipt all match.
                assert compare[0] == compare[1]
    assert (
        set(data["prefixes"]) == keys
        and set(data["trials"]) == pairs
        and len(pairs) == 80
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    verify(load(HERE / "order_probe.json.gz"))
    print(
        "At both command boundaries D retains the optical signed deposit. The final N reporting turn adds one receipt at D."
    )
    print(
        "P's compact receipt agrees across orders; the guarded page names D at credit two in field 3 or 5."
    )
