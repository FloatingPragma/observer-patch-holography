"""Repeat 44 with the same earlier report under two inquiry timings."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
READ = run_path(str(HERE / "check.py"))
OUT = HERE / "control.json.gz"
DIGEST = "12f41649e3807c197ea90566af23064a4c7d5196957668bbd39e97aba16310a3"
PANELS = (
    ("quiet", 0, 0, 121, (124, 103, 123)),
    ("late", "A28", 1, 121, (123, 103, 122)),
    ("early", "close117", 1, 118, (121, 100, 119)),
)


def acquire():
    apparatus = run_path(str(HERE / "acquire.py"))["apparatus"]
    data = READ["read"]()
    out = {}
    for reverse in (False, True):
        for even, odd in ((50, 131), (170, 131), (170, 135)):
            take, g, start, ix = apparatus(reverse, even, odd=odd)
            assert g.sink == data["sink"]
            for buyer in (14, 31):
                for label, when, amount, _, _ in PANELS:
                    words, marks, trigger = take((buyer, 31, 44), 131, when, amount)
                    for u in words:
                        assert data["roster"][str(u)] == [
                            g.near[u].tolist(),
                            g.priority[u].tolist(),
                            int(start.credit[ix[u]]),
                        ]
                    row = out.setdefault(
                        f"{label}-{buyer}", dict(words=words, marks={}, trigger=trigger)
                    )
                    assert row["words"] == words and row["trigger"] == trigger
                    assert row["marks"].setdefault(f"{even}-{odd}", marks) == marks
    raw = json.dumps(out, sort_keys=True, separators=(",", ":")).encode()
    print(sha256(raw).hexdigest())
    if not OUT.exists():
        with OUT.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(OUT.read_bytes()) == raw


def check():
    d = READ["read"]()
    d["cases"] = READ["archived"]("control", DIGEST)
    assert len(d["cases"]) == 6
    for label, _, amount, credit, reply in PANELS:
        for i, buyer in enumerate((14, 31)):
            key = f"{label}-{buyer}"
            row = d["cases"][key]
            if amount:
                assert row["trigger"][0] == credit
            w = READ["decode"](d, key)
            marks = row["marks"]
            left = marks["50-131"]["131"][108 - d["roster"]["131"][2] - 1]
            right = marks["170-135"]["170"][101 - d["roster"]["170"][2] - 1]
            assert left == 212 + i
            assert right == (117 if label == "early" else 118 + 2 * i)
            marks["170"] = marks["170-131"]
            assert READ["first"](d, key, w, 170, credit) == reply
            assert [READ["credit"](w, j) for j in (27, 28, 29)] == [
                118,
                121,
                124 - amount,
            ]
            print(label, buyer, left, right, reply)


if __name__ == "__main__":
    import sys

    if not __debug__ or sys.argv[1:] not in ([], ["--acquire"]):
        raise SystemExit("Use --acquire for native replay. Enable assertions.")
    if sys.argv[1:]:
        acquire()
    check()
