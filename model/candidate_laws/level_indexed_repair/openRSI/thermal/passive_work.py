"""The sharp passive accuracy of two boundary observers on 1486."""

from gzip import decompress
from hashlib import sha256
from json import loads
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
S = run_path(str(HERE / "standalone.py"))
D = S["DOORS"]
EXTERNAL = (19, 8, 23, 40)
DIGEST = "2e357e56b9d82a8bf23d909a7910414c05d3ee6b21262d83b282861180f16629"


def passive(words, reverse):
    r = q = 0
    for u in (8, 23):
        for b in words[u]:
            if b < 3:
                q += D[u][b] in S["BLOCK"]
            else:
                r += S["SLOTS"][reverse, u][b - 3] in S["BLOCK"]
    return r, q, 2 * r - q


def check():
    raw = decompress((HERE / "blind.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    witness = loads(raw)
    assert [k for k, _ in witness] == [
        [r, 0, 0, c, 113, 118] for r in (False, True) for c in (0, 1)
    ]
    for (rev, _, _, command, _, _), journal in witness:
        hand = dict(zip(D, S["START"][command], strict=True))
        setup = (21,) * 9 + ((10, 3) if command else (3, 3))
        test = (21, 38, 10, 3, 21, 21, 21, 21, 10, 3)
        for g, row in zip(setup + test, journal, strict=True):
            assert [w.hex() for w in S["pay"](hand, g, rev).values()] == row

        def read(rows, actual):
            books = {
                u: b"".join(bytes.fromhex(row[i]) for row in rows)
                for i, u in enumerate(D)
            }
            assert (
                sum(1 if b < 3 else -1 for u in S["BLOCK"] for b in books[u]) == actual
            )
            shown = {u: books[u] for u in EXTERNAL}
            assert passive(shown, rev) == (5, 4, 6)
            return shown

        assert read(journal[11:], 10) == read(journal[15:17], 2)
    print("Four matched controls. 2 and 10 both read 6 at identical exterior books.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
