"""Stop each exposure on its storage observer's 128th and 512th captured tickets."""

from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
EXPERIMENT = run_path(str(HERE.parent / "acquire.py"))
A, LAB, N = (EXPERIMENT[key] for key in ("A", "LAB", "N"))
escrow = EXPERIMENT["transfer_to_escrow"]


def run(level):
    row, chart, sites = LAB["panel"](level)
    p, q = sites[2:4]
    depth = run_path(str(LAB["SOURCE"] / "read.py"))["distances"](chart, [p])
    emitter = min(h for h in chart if depth[h] == 4 and h not in sites)
    base = N["Settlement"](N["prepare"](level)).advance()
    assert row["opening"] == {
        str(h): [int(base.debit[h]), int(base.credit[h])] for h in chart
    }
    experiments = {}
    for home in (p, q):
        ordinary, held = (N["reserve"](base, {emitter: 256}) for _ in range(2))
        escrow(held, home, 1)
        pulse = 0
        captures = []
        for target in (128, 512):
            while len(captures) < target:
                # Keep one unit unadmitted while a source is in escrow. The
                # ordinary one-batch queue verifier assumes no withdrawals.
                if held.remaining[emitter] == 1:
                    ordinary, held = (
                        N["reserve"](bank, {emitter: 256}) for bank in (ordinary, held)
                    )
                pulse += 1
                start = int(held.debit[home] + held.credit[home])
                for bank in (ordinary, held):
                    N["advance_reserved"](bank, {emitter: 1})
                word = held.words(home)[start:].tobytes()
                if word:
                    assert len(word) == 1 and 3 <= word[0] % 8 <= 5
                    captures.append([pulse, int(held.credit[home]), word[0]])
                    escrow(held, home, 1)
            assert captures[-1][1] == int(base.credit[home]) + target
            refund = N["reserve"](held, {})
            escrow(refund, home, -(target + 1))
            refund.progress[1] = 0
            N["advance_reserved"](refund, {})
            assert (refund.stock == ordinary.stock).all()
            assert (refund.sent == ordinary.sent).all()
            # A separate ordinary comparison groups the same number of grants.
            sham = A["release"](base, emitter, pulse)
            assert (sham.sent == ordinary.sent).all()
            experiments[f"{home}/{target}"] = dict(
                full=A["fresh"](base, ordinary, sites),
                held=A["fresh"](base, held, sites),
                refund=A["fresh"](held, refund, sites),
                sham=A["fresh"](base, sham, sites),
                triggers=captures.copy(),
                directions=[A["directions"](bank, chart) for bank in (ordinary, held)],
            )
    return dict(emitter=emitter, cases=experiments)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record only for a new archive.")
    evidence = {}
    for level in (1, 2):
        evidence[level] = run(level)
        print("Completed whole level", level, flush=True)
    LAB["archive"](HERE / "books.json.gz", evidence, bool(sys.argv[1:]))
