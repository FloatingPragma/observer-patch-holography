"""Read four independent paid work columns and locally timed paired echoes at Z[20]."""

from fractions import Fraction
from itertools import combinations
from math import acos, degrees, sqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
JOBS = HERE.parents[1]
ORIGINAL = run_path(str(JOBS / "run.py"))
SURVEY = run_path(str(next(p for p in JOBS.parents if p.name == "work_survey") / "read.py"))
KEYS = ("00/11", "01/10", "10/01", "11/00")
DOSES = (24, 96)
AT_20 = {
    ("3", 24): (49, 46, 47, 71, 78, 70),
    ("3", 96): (196, 186, 195, 282, 303, 283),
    ("5", 24): (49, 45, 49, 70, 80, 70),
    ("5", 96): (197, 190, 198, 288, 310, 286),
}


def door_book(words, roster, home, peer):
    """Ordinal identifies each ticket on one directed door; clock counts all receipts."""
    ordinal = {False: 0, True: 0}
    clock = 0
    entries = []
    for word in bytes.fromhex(words[str(home)]):
        op = word % 8
        assert op < 6
        incoming = op >= 3
        clock += incoming
        contacts = roster[str(home)]["incoming" if incoming else "doors"]
        if contacts[op % 3] == peer:
            ordinal[incoming] += 1
            entries.append((incoming, ordinal[incoming], word // 8, clock))
    return entries


def echoes(words, roster, caller, neighbour):
    local = door_book(words, roster, caller, neighbour)
    remote = door_book(words, roster, neighbour, caller)

    def index(entries, incoming):
        return {k: (i, tag) for i, (inc, k, tag, _) in enumerate(entries) if inc == incoming}

    heard, replies = index(remote, True), index(local, True)
    position = 0
    durations = []
    while position < len(local):
        contact = next((event for event in local[position:] if not event[0]), None)
        if contact is None:
            break
        _, k, tag, launched = contact
        reflect_at, heard_tag = heard[k]
        assert tag == heard_tag
        reply = next((event for event in remote[reflect_at + 1:] if not event[0]), None)
        if reply is None:
            break
        _, j, reply_tag, _ = reply
        finish, arrived_tag = replies[j]
        assert finish >= position and reply_tag == arrived_tag
        elapsed = local[finish][3] - launched
        assert elapsed > 0
        durations.append(elapsed)
        position = finish + 1
    return durations


def readings(panel, book):
    landmarks, roster = panel["landmarks"], panel["roster"]

    def counts(words):
        return SURVEY["compare_books"](words, book["local"], roster, landmarks)

    idle = counts(book["empty"])
    squares = {}
    for dose in DOSES:
        columns = book["columns"][str(dose)]
        marginal = {}
        for home in landmarks:
            paid = counts(columns[str(home)])
            marginal[home] = {h: paid[h] - idle[h] for h in landmarks}
            assert min(marginal[home].values()) >= 0
        squares[dose] = tuple(
            marginal[a][a] + marginal[b][b] - marginal[a][b] - marginal[b][a]
            for a, b in combinations(landmarks, 2)
        )
    z, *peers = landmarks
    files = {n: book["columns"][str(n)][str(z)] for n in DOSES}
    files[0] = book["empty"]
    trains = {n: [echoes(words, roster, z, peer) for peer in peers]
              for n, words in files.items()}
    return squares, trains


def geometry(numerators, dose):
    squared = {edge: Fraction(x, 3*dose)
               for edge, x in zip(combinations(range(4), 2), numerators, strict=True)}

    def dot(a, b, at):
        def d(i, j):
            return squared[tuple(sorted((i, j)))] if i != j else 0
        return (d(a, at) + d(b, at) - d(a, b)) / 2

    def gram(corners):
        at, *rest = corners
        return SURVEY["det"]([[dot(i, j, at) for j in rest] for i in rest])

    faces = [gram(points)/4 for points in combinations(range(4), 3)]
    v2 = gram(range(4))/36
    assert all(x > 0 for x in [*faces, v2])
    angles = [degrees(acos(float(dot(i, j, 0)) / sqrt(squared[0, i] * squared[0, j])))
              for i, j in combinations(range(1, 4), 2)]
    return sum(sqrt(x) for x in faces), sqrt(v2), angles


def check_cut(panel, original, case, width, mode, key):
    pair = ORIGINAL["J"]
    z, roster = original["z"], original["roster"]
    bits = tuple(int(b) if s == "E" else 0 for b, s in zip(key[:2], mode, strict=True))
    archived = original["cases"][key][mode]
    writer_books = pair["tapes"](archived["frames"])
    assert tuple(ORIGINAL["R"]["meter"](writer_books[h], h, u, roster)
                 for h, u in zip(original["writers"], original["hubs"], strict=True)) == bits
    request = case.get("request", archived["request"])
    first = ORIGINAL["R"]["pickup"](request["first"], original, bits)
    credits, rest = pair["report"](original, request["pooled"], bits, roster)
    assert len(credits) == 3 + sum(bits)
    assert first + rest == {"3": 35, "5": 29}[width] + 15*bits[0] + 21*bits[1]
    full = pair["tapes"]([request["first"], request["pooled"]])
    prefix = pair["tapes"]([case["at20"]])
    pair["paired"](prefix, roster)
    assert all(full[h].startswith(word) for h, word in prefix.items())
    source, receiver, debit, credit, _, nr = case["ticket"]
    assert int(receiver) == z and nr == 20 and prefix[z][-1] == credit
    assert prefix[int(source)][-1] == debit and credit // 8 == debit // 8
    assert sum(w % 8 >= 3 for w in prefix[z]) == 3
    assert panel["landmarks"] == [z, *roster[str(z)]["doors"]]


def contrast(vals):
    a, b, c, d = vals
    return a - b - c + d


def main():
    load = ORIGINAL["load"]
    archive = load(JOBS / "jobs.json.gz")
    for filename in ("books.json.gz", "reverse.json.gz"):
        data = load(HERE / filename)
        for width, panel in data.items():
            initial, start = readings(panel, panel["before"])
            assert all(not t for t in start[0])
            for mode in ("EE", "EL", "LE", "LL"):
                sixth = {n: [] for n in DOSES}
                first_six = []
                for key in KEYS:
                    case = panel["cases"][key][mode]
                    check_cut(panel, archive[width], case, width, mode, key)
                    edges, trains = readings(panel, case["survey"])
                    for n in (0, *DOSES):
                        assert tuple(t[0] for t in trains[n]) == (3, 2, 1)
                    for n in DOSES:
                        assert edges[n] == AT_20[width, n] and edges[n] != initial[n]
                        sixth[n].append(trains[n][0][5])
                    first_six.append(trains[24][0][:6])
                if mode == "EE":
                    table = ([2, 3, 3, 3] if width == "3" else
                             [3, 4, 1, 1] if filename == "books.json.gz" else [3, 4, 1, 4])
                    assert all(v == table for v in sixth.values())
                    if width == "3" and filename == "books.json.gz":
                        assert [contrast(v) for v in zip(*first_six, strict=True)] == [0]*5 + [-1]
                else:
                    assert all(contrast(v) == 0 for v in sixth.values())
                print(filename, width, mode, "6th door-0 echo", sixth[24],
                      "mixed contrast", contrast(sixth[24]), "(both doses)")
            for n in DOSES:
                area, volume, angles = geometry(AT_20[width, n], n)
                print(width, n, "work area, volume, Z chord angles", round(area, 7),
                      round(volume, 7), [round(angle, 3) for angle in angles])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
