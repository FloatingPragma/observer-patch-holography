"""Two-step correlations from N's unmarked local book on two independent mounts."""

from collections import Counter
from fractions import Fraction as F
from gzip import decompress
from hashlib import sha256
from itertools import product, pairwise
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
READER = run_path(str(HERE / "replay.py"))
N, LAB = READER["N"], READER["LAB"]
read = READER["reading"]


def later():
    source = decompress((HERE / "later.json.gz").read_bytes())
    assert (
        sha256(source).hexdigest()
        == "acfd1a63fc215c22225a95987473d9c1b24397bea46020800105cfe09e36dbdf"
    )
    data = json.loads(source)
    _, more, _ = READER["TEST"]["local_reader"]()
    code = READER["table"]()
    checked = {}
    for mount, lab in LAB["read"]("books.json.gz").items():
        row = data[mount]
        answers = tuple(READER["decode"](bytes.fromhex(row["words"][str(N)]), code))
        full = READER["audit"](lab, row, data["pairs"], answers, more)
        # The test uses N's answers alone, starting with the commissioned one.
        sequence = [read(READER["BEGIN"])] + [read(s) for s, _ in answers]
        assert len(sequence) == 2306
        assert all(
            read(s) == sequence[i] and read(t) == sequence[i + 1]
            for i, (s, _, _, t, _, _) in enumerate(full)
        )
        assert {
            (s, d, e, f, g) for (s, d, e, *_), (_, f, g, *_) in pairwise(full)
        } == set(product(READER["CUTS"], *([READER["SITES"]] * 4)))
        checked[mount] = sequence
    a, b = checked.values()
    assert a == b
    return a


def correlations():
    series = later()
    # Every length-two word occurs once for every start. Do not wrap at the end.
    triple = Counter(zip(series[:-2], series[1:-1], series[2:], strict=True))

    def count(x, y):
        return 1 + 2 * int(x[0] == y[0]) + int(x == y)

    grid = tuple(product(range(3), repeat=2))
    for s, t, u in product(grid, repeat=3):
        assert triple[s, t, u] == count(s, t) * count(t, u)
    answer = []
    for axis in (0, 1):
        f = [3 * int(r[axis] == 0) - 1 for r in series]
        moments = tuple(
            F(sum(f[i] * f[i + k] for i in range(2304)), 2 * 2304) for k in (0, 1, 2)
        )
        x = F((7, 1)[axis], 16)
        assert moments == (1, x, x * x)
        assert moments[2] != 2 * moments[1] ** 2 - 1
        answer.append(moments)
    return tuple(answer)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print("Exact moments through the second lag", correlations())
