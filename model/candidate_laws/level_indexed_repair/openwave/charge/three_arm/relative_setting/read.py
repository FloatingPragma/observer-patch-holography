"""Reconstruct copies from bilateral tickets; decode only the witness's first receipt."""

from collections import Counter, defaultdict, deque
from fractions import Fraction as F
import gzip
from itertools import permutations
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
X, H, C, W, FREF = 32670726, 32674402, 32674404, 32674429, 32674412
DS = (32670723, 32670725, 32670721)
DR = (32674425, 32674407, 32674357)
PAIRS = (3, 5, 9, 17, 6, 10, 18, 12, 20, 24)


class Account:
    def __init__(self, roster, workers, plain):
        self.roster = roster
        self.stock = Counter(workers)
        self.stock.update([H, *DR])
        self.mask = Counter({u: 1 << j for j, u in enumerate(DS)})
        self.mask.update({u: 7 if plain else 1 << j for j, u in enumerate(DR)})
        self.credit, self.debit = Counter(), Counter()
        self.hand, self.pages = {}, defaultdict(dict)

    def local(self, u):
        pages = [[k, *self.pages[u][k]] for k in PAIRS if k in self.pages[u]]
        return [self.credit[u], self.debit[u], self.mask[u], pages]

    def run(self, record, donors, setting):
        assert tuple(record["grants"]) == donors
        self.stock.update(donors)
        tape = {int(u): deque(bytes.fromhex(w)) for u, w in record["words"].items()}
        spent = Counter()

        def pay(u, v):
            out, inc = tape[u].popleft(), tape[v].popleft()
            k = out % 8
            assert k < 3 and 3 <= inc % 8 < 6
            assert self.roster[str(u)][0][k] == v and self.roster[str(v)][1][inc % 8 - 3] == u
            assert self.hand.get(u, k) == k and out // 8 == inc // 8 == self.mask[u]
            assert self.stock[u] >= 2
            self.stock[u] -= 1
            self.stock[v] += 1
            self.hand[u] = (k + 1) % 3
            self.debit[u] += 1
            self.credit[v] += 1
            spent[u, v] += 1
            joined = self.mask[v] | self.mask[u]
            if joined != self.mask[v] and joined.bit_count() == 2:
                assert joined not in self.pages[v]
                self.pages[v][joined] = [v, self.credit[v]]
            self.mask[v] = joined
            for key, origin in self.pages[u].items():
                self.pages[v].setdefault(key, origin)
            return [u, v, out, inc, self.debit[u], self.credit[v]]

        assert len(record["commands"]) == 3
        for j, ticket in zip(map(int, setting), record["commands"], strict=True):
            u, v = ticket[:2]
            assert u == donors[j] and v == (X if donors == DS else H)
            assert pay(u, v) == ticket
        while any(tape.values()):
            for u, word in tape.items():
                if not word or word[0] % 8 >= 3:
                    continue
                v = self.roster[str(u)][0][word[0] % 8]
                waiting = tape[v]
                if waiting and waiting[0] % 8 >= 3 and self.roster[str(v)][1][waiting[0] % 8 - 3] == u:
                    pay(u, v)
                    break
            else:
                raise AssertionError("Unmatched working ticket")
        assert all(0 <= v <= 1 for v in self.stock.values())
        assert record["local"] == {str(u): self.local(u) for u in (X, H, C, W, FREF)}
        return spent


def decode(reading):
    credits, debits, mask, pages = reading
    assert (credits, debits, mask) == (1, 0, 7)
    by_writer = {}
    for key, writer, date in pages:
        assert date == 2 and key in (3, 5, 6)
        missing = 7 ^ key
        by_writer[writer] = missing.bit_length() - 1
    s = by_writer[X]
    # A certified reference generates exactly one page. If W sees only
    # the source, both pages have the same key and the source arrived first.
    return s, by_writer.get(H, s)


def audit():
    book = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    old = json.loads(gzip.decompress((HERE.parent / "books.json.gz").read_bytes()))
    orders = {"".join(map(str, p)) for p in permutations(range(3))}
    paired = {a + "/" + b for a in orders for b in orders}
    for priority, item in book.items():
        original, roster = old["archive"][priority], item["roster"]
        for u, data in roster.items():
            if u in original["roster"]:
                assert original["roster"][u] == data
        oracle, blank, equivalent, compact = Counter(), Counter(), {}, {}
        for bare, panel in item["panel"].items():
            assert set(panel["source"]) == orders and set(panel["reference"]) == paired
            for key in sorted(paired):
                s_order, r_order = key.split("/")
                s, r = int(s_order[-1]), int(r_order[-1])
                sr, rr = panel["source"][s_order], panel["reference"][key]
                bank = Account(roster, old["parked"], bare == "1")
                science = bank.run(sr, DS, s_order)
                assert sum(science.values()) == len(science) == 57
                assert bank.local(C) == [1, 0, 7, [[7 ^ (1 << s), X, 2]]]
                assert bank.local(W) == bank.local(FREF) == [0, 0, 0, []]
                comparison = bank.run(rr, DR, r_order)
                assert sum(comparison.values()) == len(comparison) == 10
                assert (bank.credit[C], bank.debit[C]) == (2, 1)
                observed = decode(bank.local(W))
                confirmation = bank.local(FREF)
                assert confirmation[:3] == [1, 0, 7]
                if bare == "0":
                    assert observed == (s, r) and confirmation[3] == [[7 ^ (1 << r), H, 2]]
                    oracle[s, r] += 1
                else:
                    assert observed == (s, s) and not confirmation[3]
                    blank[s, r] += 1
                # For each priority the witness's paid byte is independent of both settings
                # and of whether the reference came with any original at all.
                assert compact.setdefault("w", rr["words"][str(W)]) == rr["words"][str(W)]
                assert compact.setdefault("c", rr["words"][str(C)]) == rr["words"][str(C)]
                # Swap just the first two contacts at either source. Every other observer
                # has the same compact history within that class, and W has the same pages.
                projection = (sr["local"], rr["local"],
                              {u: v for u, v in sr["words"].items() if int(u) != X},
                              {u: v for u, v in rr["words"].items() if int(u) != H})
                assert equivalent.setdefault((bare, s, r), projection) == projection
        expected = {(s, r): 4 for s in range(3) for r in range(3)}
        assert oracle == expected and blank == expected


def read_vacancies():
    controls = json.loads(gzip.decompress((HERE / "vacancies.json.gz").read_bytes()))
    old = json.loads(gzip.decompress((HERE.parent / "books.json.gz").read_bytes()))
    combined = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    for priority, panel in controls.items():
        roster = combined[priority]["roster"]
        assert all(roster[u] == v for u, v in panel["roster"].items())
        assert len(panel["tests"]) == 12
        for key, rec in panel["tests"].items():
            bare, order = key.split("/")
            bank = Account(roster, old["parked"], bare == "1")
            spent = bank.run(rec["reference"], DR, order)
            assert sum(spent.values()) == 9 and bank.local(W) == [0, 0, 0, []]
            assert bank.stock[C] == 1 and bank.debit[C] == 0
            no, one = rec["bids"]
            assert no == {"ticket": None, "witness": [0, 0, 0, []]}
            u, v, out, inc, debit, credit = one["ticket"]
            assert (u, v, debit, credit) == (C, W, 1, 1) and out // 8 == inc // 8 == 7
            assert roster[str(C)][0][out % 8] == W and roster[str(W)][1][inc % 8 - 3] == C
            assert one["witness"] == [1, 0, 7, bank.local(C)[3]]
            assert one["witness"][3] == ([] if bare == "1" else [[7 ^ (1 << int(order[-1])), H, 2]])


def optical_control():
    # Three equispaced phases attain p_same=1, p_different=1/4.
    # With common neutral loss, 4/5 peak acceptance instead attains the
    # uniform absolute-error lower bound 1/5 on the binary equality table.
    for gain, wanted in ((F(1), (1, F(1, 4))), (F(4, 5), (F(4, 5), F(1, 5)))):
        assert tuple(gain * (1 + cosine) / 2 for cosine in (1, F(-1, 2))) == wanted


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    audit()
    read_vacancies()
    optical_control()
    deck = json.loads((HERE / "replay.json").read_text())
    assert deck["id"] == "two-paid-phase-settings" and deck["rows"] == ["OW-01"]
    assert [[v["value"] for v in f["values"]] for f in deck["frames"]] == [
        ["57", "2 / 2"], ["9 / 9", "1"], ["7 / 7", "1 / 0"], ["1 / 0", "1/4"]]
    print("Nine setting pairs decoded at W credit 1. All 36 contact orders and both priorities verified.")
    print("Bare union 7 passes the work check; reference witness F reports the missing original.")
