"""Run every cleared W interval as one native batch. Retain the signed books."""

from gzip import compress, decompress
from hashlib import sha256
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parents[1] / "marks.py"))
PEER = run_path(str(HERE.parent / "peer.py"))
W, C = PEER["W"], PEER["ABC"][2]
CLOSED = (13, 22, 33)


def capture(width, reverse, plans=None, extension=None):
    from continuation import reserve, advance_reserved

    data = PEER["extended"]()
    old = PEER["load"](HERE.parents[2] / "books.json.gz")
    rig = LAB["registration"](width, C, W)
    visitor, _, book, seal, roster = LAB["SCRIPT"]["instruments"](rig)
    assert visitor == W
    names = {u: n for n, u in enumerate(sorted(data["roster"], key=int))}

    def push(bank, size):
        extra = {0: size}
        child = reserve(bank, extra)
        advance_reserved(child, extra, reverse=reverse)
        assert child.settled and not child.remaining
        return child

    def compact(before, after):
        return sorted([names[u], word] for u, word in book(before, after).items())

    def marks(bank):
        return [bank.front[j, :int(bank.credit[i])].tolist()
                for j, i in enumerate((0, bank.a.bea))]

    saved = PEER["load"](HERE / "books.json.gz") if plans else None
    result = {}
    for key, row in old["cases"].items():
        if extension and key not in extension[0]:
            continue
        donors = len(bytes.fromhex(row["formation"].get("2", "")))
        direct = [u for u, bid in row["source"] if len(bid) == 1
                  and str(u) not in row["formation"]]
        start, made = rig["source_bank"]([2] * donors + direct)
        assert made == row["formation"]
        pulse = rig["fund"](start, [2] * 3)
        assert book(start, pulse) == row["pulse"] and pulse.credit[0] == 0
        if extension:
            result[key] = extension[1](key, pulse, push, book, marks, seal,
                                       data["cases"][key]["shots"])
            continue

        def run(stops):
            bank = pulse
            i = 0
            closes = []
            for j in stops:
                nxt = push(bank, j-i)
                assert compact(bank, nxt) == edges[i][j-i-1]
                closes.append(seal(pulse, nxt, [W]))
                i, bank = j, nxt
            return dict(marks=marks(bank), closes=closes)

        if plans:
            edges = saved[key]["edges"]
            result[key] = {name: run(stops) for name, stops in plans.items()}
            continue

        singles = pulse
        edges = []
        for i in range(33):
            choices = []
            for j in range(i+1, 34):
                end = push(singles, j-i)
                choices.append(compact(singles, end))
                if j == i+1:
                    following = end
                    assert book(singles, end) == data["cases"][key]["shots"][i]["books"]
            edges.append(choices)
            singles = following

        result[key] = dict(edges=edges, single=marks(singles),
                           three=run(CLOSED), together=run((33,)))
    assert all(data["roster"][u] == dict(item, doors=list(item["doors"]))
               for u, item in roster.items())
    return result


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in (
        [], ["--record"], ["--transfer"], ["--transfer", "--record"]
    ):
        raise SystemExit("Enable assertions. Use --record once.")
    extra = "--transfer" in sys.argv
    plans = run_path(str(HERE / "forecast.py"))["PLANS"] if extra else None
    raw = PEER["encode"](capture(10, False, plans))
    assert raw == PEER["encode"](capture(14, True, plans))
    out = HERE / ("transfer.json.gz" if extra else "books.json.gz")
    if "--record" in sys.argv and not out.exists():
        with out.open("xb") as file:
            file.write(compress(raw, mtime=0))
    assert decompress(out.read_bytes()) == raw
    print(len(raw), len(out.read_bytes()), sha256(raw).hexdigest())
