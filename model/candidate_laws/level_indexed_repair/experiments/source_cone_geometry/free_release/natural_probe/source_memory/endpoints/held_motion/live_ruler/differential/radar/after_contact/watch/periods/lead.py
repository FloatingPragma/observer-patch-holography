"""Turn the off-route pilot on before the earlier free arrival."""

from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "acquire.py"))
CLOCK, LIVE, N, READER, expose = (
    A[k] for k in ("CLOCK", "LIVE", "N", "READER", "expose")
)
GATES = {
    257: (259, 271, 135, 128),
    364: (366, 378, 116, 119),
    1257: (1258, 1270, 608, 553),
}


def run():
    chart, _, blank, sp = CLOCK["specimens"](2)
    original = LIVE["load"](HERE.parents[1] / "books.json.gz")["cases"]
    result = {}
    for prep, source in (("direct", sp["direct"][2]), ("caught", blank)):
        initial = LIVE["purchase"](source, {268: 1})
        path, _ = READER["flight"](
            original[prep]["flights"]["258"], 258, chart, initial.a.sink
        )
        bank = N["reserve"](initial, {258: 1})
        N["advance_reserved"](bank, {258: 1}, limit=0)
        cases = {}
        for i, (u, _, v) in enumerate(path, 1):
            old = int(bank.debit[u])
            while old == bank.debit[u]:
                bank.advance(limit=1)
            if i not in GATES:
                continue
            a, b, r, k = GATES[i]
            assert k not in [h for h, _, _ in path[i:b]]
            p, h = READER["flight"](
                LIVE["pages"](initial, bank, chart), 258, chart, initial.a.sink
            )
            assert p == path[:i] and h == v
            cases[i] = {
                "start": {
                    u: [int(bank.debit[u]), int(bank.credit[u])] for u in (v, k, r)
                }
            }
            for mode, dose, science in (
                ("bare", 0, True),
                ("combined", 18, True),
                ("pilot", 18, False),
            ):
                cases[i][mode] = expose(bank, v, k, dose, b - i, chart, science)
            print(prep, i, flush=True)
            if i == max(GATES):
                break
        result[prep] = cases
    return result


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions")
    CLOCK["LAB"]["archive"](HERE / "lead.json.gz", run(), bool(sys.argv[1:]))
