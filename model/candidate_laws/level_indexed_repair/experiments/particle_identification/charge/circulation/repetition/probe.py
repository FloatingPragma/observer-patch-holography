"""Price all three tasks through the first positively funded turn."""

from itertools import product
from pathlib import Path
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from trial import ENDS, LEADS, apparatus, measure, physical, prices  # noqa: E402

U = ENDS[0]


def run(width):
    panels = {}
    standards = {}
    for p in (0, 1):
        cold, ids, pilots, _ = apparatus(width, p, 1)
        roster = {}

        def panel(bank):
            return prices(bank, ids, {U}, roster, through_cost=True)[U]

        def deposit(bank, n):
            grants = {ids[U]: n}
            funded = physical.reserve(bank, grants)
            physical.advance_reserved(funded, grants, limit=0)
            return funded

        standards[p] = {"empty": panel(cold)}
        for i, j in product(range(2), repeat=2):
            ready, _ = measure(cold, ids, [pilots[0][i], pilots[1][j]], roster)
            for lead in LEADS[1]:
                d = lead[0]
                captured, _ = measure(ready, ids, [d], roster)
                if i == j == 0 and lead == LEADS[1][0]:
                    for n in (0, 1, 2, 3, 4, 5, 193):
                        standards[p][str(n)] = panel(
                            deposit(captured, n) if n else captured
                        )
                bank = deposit(captured, 46)
                before = panel(bank)
                physical.advance_reserved(bank)
                assert bank.settled
                panels[f"{p}/{i}/{j}/{d}"] = [before, panel(bank)]
    assert len(panels) == 24 and all(len(s) == 8 for s in standards.values())
    return dict(panels=panels, standards=standards)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Optional --record for a new archive.")
    archive = run(9)
    assert archive == run(13)
    data = json.dumps(archive, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "panels.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as target:
            target.write(gzip.compress(data, mtime=0))
    assert gzip.decompress(path.read_bytes()) == data
    print("64 funded panels agree at both collars.")
