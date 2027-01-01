"""What the last two receipt slots can tell a receiver about its neighbours."""

from fractions import Fraction as F
from pathlib import Path
from runpy import run_path


D = run_path(str(Path(__file__).with_name("local.py")))
P, A, C = D["P"], D["A"], D["C"]


def readings(slots):
    """Use only the received priority slots. These phases fix a convention."""
    phase = previous = None
    for b in slots:
        assert 0 <= b < 3
        phase = b if previous is None else phase+1+(b-previous-1) % 3
        yield phase
        previous = b


def groups(word):
    """Independent check using the receiver's issues as dividers."""
    current = -1
    issuing = True
    for x in word:
        if x < 3:
            issuing = True
        else:
            current += issuing
            issuing = False
            yield current


def score(raw, slot, count):
    word = raw.translate(A["CODE"])
    slots = bytes(x-3 for x in word if x >= 3)
    records = zip(slots, readings(slots), groups(word), strict=True)
    marked = 0
    first = skipped = None
    for credit, (b, phase, group) in enumerate(records, 1):
        turn = phase//3
        if marked < count:
            assert group == turn
        if b == slot:
            if marked < count:
                assert phase == 3*marked+slot
            elif first is None and phase != 3*marked+slot:
                first = (credit, marked+1, turn+1)
            marked += 1
        if group != turn and skipped is None:
            skipped = (credit, group+1, turn+1)
    assert marked >= count
    return first, skipped


def minimax(rates):
    # Rates in contact order 6,12,0, per turn of a supplied neighbour.
    doors = D["DOORS"]
    singles = [rates[(s,)] for s in doors]
    prices = P["solve"](singles, [1]*3)
    assert prices == [F(42, 79), F(42, 79), F(218, 395)]
    triple = rates[(0, 6, 12)]
    assert triple == [1, 1, 1]
    mixture = [F(1319, 2370), F(1319, 2370), F(119, 237)]
    assert sum(mixture) == F(638, 395)
    assert [sum(a*b for a, b in zip(column, mixture, strict=True))
            for column in zip(*singles, strict=True)] == triple
    bound = (sum(mixture)-1)/(sum(mixture)+1)
    errors = [sum(a*b for a, b in zip(row, prices, strict=True))*(1-bound)-1
              for row in rates.values()]
    assert min(errors) == -bound and max(errors) == bound == F(243, 1033)
    return bound


def check():
    rates = {}
    links = marks = 0
    dropped = []
    late = []
    for seed, (s, n, p, _) in P["PLANS"].items():
        data = P["load"](seed)
        words = A["tape"](data)
        count = data["extra"]//3
        for u in s:
            for v in data["graph"][u]:
                if v == data["sink"]:
                    continue
                slot = data["intake"][v].index(u)
                first, skipped = score(words[v], slot, count)
                links += 1
                marks += count
                if first:
                    late.append((seed, v, u, first))
                if skipped:
                    dropped.append((seed, v, u, skipped))
        if 3 in s:
            continue
        slot = data["intake"][3].index(s[0])
        for raw in P["intervals"](words[3], slot, 257, n):
            codes = raw.translate(A["CODE"])
            paid = [codes.count(3+data["intake"][3].index(u)) for u in D["DOORS"]]
            assert [codes.count(i) for i in range(3)] == [p]*3 and sum(paid) == 3*p
            row = [F(k, n) for k in paid]
            assert rates.setdefault(tuple(s), row) == row
    assert len(rates) == 7
    print(links, marks, minimax(rates))
    print("later payer gap", len(late), late[:2])
    print("later missed group", len(dropped), dropped[:2])
    assert (links, marks, len(late), len(dropped)) == (45, 1135044, 40, 45)
    assert dropped[0] == (63430, 9, 6, (105817, 58617, 58616))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
