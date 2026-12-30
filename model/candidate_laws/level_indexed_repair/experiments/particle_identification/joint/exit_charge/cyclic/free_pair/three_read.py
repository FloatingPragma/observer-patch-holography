"""Decode two unsplit receipt books without the donors' instructions or their clocks."""

from copy import deepcopy
import gzip
import json
import lzma
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
ORDER = run_path(str(HERE / "order_read.py"))


def starts(book, issue, receipt):
    """Report only the two contact counts at each local block start."""
    sent = heard = grants = 0
    owing = False
    output = []
    for byte in bytes.fromhex(book):
        k = byte % 8
        assert k < 6
        if k >= 3:
            assert not owing
            owing = True
            heard += k == receipt
        else:
            if not owing:
                if grants % 3 == 0:
                    output.append((sent, heard))
                grants += 1
            owing = False
            sent += k == issue
    assert not owing and grants % 3 == 0
    return output


def merge(left, right, letters):
    i = j = 0
    result = []
    while i < len(left) and j < len(right):
        if left[i][0] < right[j][1]:
            result.append(letters[0])
            i += 1
        else:
            result.append(letters[1])
            j += 1
    return "".join(result) + letters[0]*(len(left)-i) + letters[1]*(len(right)-j)


def decode(books, ports):
    a, b = [starts(w, *p) for w, p in zip(books, ports, strict=True)]
    return merge(a, b, "AB"), merge(b, a, "BA")


def contacts(start):
    a, b = start.readers
    for u, v in ((a, b), (b, a)):
        row = start.routes[u]
        incoming = sorted((i for i in row if i != start.sink), reverse=start.rev)
        yield row.index(v), 3 + incoming.index(v)


def control(rev, setup, data):
    # Reconstruct the stated paths by assigning just the first departure at
    # each occupied site. The second departure must follow by cyclic service.
    opening = deepcopy(setup)
    for path in ((0, 5, 16, 27, 36), (3, 6, 21, 32), (11, 14, 29, 34), (18, 31, 28, 35)):
        for u, v in zip(path, path[1:] + (40,)):
            row = opening[str(u)]
            row[1] = row[0].index(v)
    for n in (1, 2, 3):
        for word in ("AB", "BA"):
            bank = ORDER["Sphere"](0, rev, opening)
            bank.stock = dict.fromkeys(bank.stock, 1)
            case = data[f"{n}/{word}"].copy()
            funding = case.pop("funding")
            bank.stage("".join(c*n for c in word), case)
            assert sorted(bank.grants) == funding
            if n == 3:
                books = [case["books"][str(u)] for u in bank.readers]
                assert decode(books, contacts(bank)) == (word, word)
        assert (data[f"{n}/AB"] == data[f"{n}/BA"]) == (n < 3)


def check():
    data = json.loads(lzma.decompress((HERE / "three.json.xz").read_bytes()))
    old = json.loads(gzip.decompress((HERE / "order.json.gz").read_bytes()))
    moves = run_path(str(HERE / "timing.py"))["actions"]()[1]
    assert set(data) == set(old) | {"control/0", "control/1"}
    for key, block in old.items():
        level, rev = map(int, key.split("/"))
        start = ORDER["Sphere"](level, bool(rev), block["setup"])
        ports = tuple(contacts(start))
        if level == 0:
            control(bool(rev), block["setup"], data[f"control/{rev}"])
        answers = set()
        assert len(data[key]) == 3432
        for word, books in data[key].items():
            assert len(word) == 14 and word.count("A") == word.count("B") == 7
            forward, backward = decode(books, ports)
            assert forward == backward == word
            # Apply the independently calibrated action only after decoding.
            row = 0
            for c in forward:
                row = moves[int(c == "B")][row]
            answers.add(row)
        assert answers == set(range(120))
        print(key, "both directions decode 3432 messages covering 120 calculated answers")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
