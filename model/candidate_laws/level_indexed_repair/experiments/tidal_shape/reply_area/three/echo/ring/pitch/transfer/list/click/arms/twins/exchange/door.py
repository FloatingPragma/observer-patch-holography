"""What can 23 tell about 40's working door from its own book?"""

from pathlib import Path
from runpy import run_path
from collections import defaultdict
from gzip import compress, decompress
from hashlib import sha256
import json
import sys

HERE = Path(__file__).resolve().parent
S = run_path(str(HERE / "second.py"))
C, IDS = (S[k] for k in ("C", "IDS"))
OUT = HERE / "door.json.gz"


def cases():
    for pr, h, pair, fill, m, bills, grant, raw, f in C["load"]():
        if tuple(pair) == (21, 38) and tuple(h[1:7]) == tuple(C["FIRST"][1:7]):
            yield pr, h, tuple(pair), tuple(fill), m, bills, grant, raw, f


def native():
    A = run_path(str(HERE.parent / "acquire.py"))
    R = A["R"]
    regs = {pr: R["SWAP"](R["A"]["apparatus"](pr), 40, 23) for pr in (False, True)}
    rows = []
    for pr, h, pair, fill, m, bills, grant, raw, _ in cases():
        args = (*regs[pr], h, pair, fill, m)
        trial = A["take"](*args, False, reporter=23)
        assert trial == A["take"](*args, True, reporter=23)
        assert trial[:3] == [bills, grant, raw]
        rows.append([pr, h, fill, m, trial[3]])
    data = json.dumps(rows, separators=(",", ":")).encode()
    print(len(rows), sha256(data).hexdigest(), flush=True)
    if "--record" in sys.argv:
        with OUT.open("xb") as f:
            f.write(compress(data, mtime=0))
    assert data == decompress(OUT.read_bytes())


def audit():
    buf = decompress(OUT.read_bytes())
    assert (
        sha256(buf).hexdigest()
        == "da212d8cd56000efb25d237920b1a35f45c3a91da35a20437727863eb169a4fd"
    )
    table = defaultdict(dict)
    for (pr, h, pair, fill, m, bills, grant, raw, f), row in zip(
        cases(), json.loads(buf), strict=True
    ):
        assert row[:4] == [pr, h, list(fill), m]
        b = tuple(map(bytes.fromhex, raw))
        hist = S["tags"](pr, b)
        for v, observed in ((23, row[4]), (19, f)):
            assert observed == [S["marks"](hist, u, w) for u, w in ((40, v), (v, 40))]
        # Sponsor issue positions in ordinary local journals, including collector payments.
        for i in (0, 7):
            issues = [x for x in b[i] if x < 3]
            assert len(issues) == 480 and [
                j + 1 for j, d in enumerate(issues) if d == 2
            ] == [3 * k + 3 - h[i] for k in range(160)]
            assert all(
                sum(x < 3 for x in b[i][:pos]) % 3 == 0
                for pos, w in enumerate(b[i])
                if w >= 3
            )
        group = table[pr, fill, m]
        label = h[0], h[7]
        assert label not in group
        # At both sponsors hide the issue door but retain the issue and its order.
        masked = tuple(tuple(-1 if x < 3 else x for x in b[i]) for i in (0, 7))
        group[label] = (b[1:7], hist, masked, grant, bills)
    assert len(table) == 40
    for group in table.values():
        assert len(group) == 9 and all(row == group[0, 0] for row in group.values())
    print(
        "40 groups of nine. Identical local books at six workers and all reconstructed receipt reports. Both registrations verified."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    if "--native" in sys.argv:
        native()
    audit()
