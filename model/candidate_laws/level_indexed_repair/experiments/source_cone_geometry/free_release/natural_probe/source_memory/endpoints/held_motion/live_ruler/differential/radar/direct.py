"""Change only the independently assayable vacancy and test the held radar order."""

from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
L = run_path(str(HERE / "live.py"))
N, CLOCK = L["N"], L["CLOCK"]


def run():
    chart, _, blank, specimens = CLOCK["specimens"](2)
    bank = specimens["direct"][2]
    assert not L["LIVE"]["pages"](blank, bank, chart)
    # Bid one work unit only on detached assay copies.
    bids = [CLOCK["bid"](b, 276) for b in (blank, bank)]
    assert not bids[0] and bytes.fromhex(bids[1])[0] % 8 < 3
    trial = N["reserve"](bank, {440: 1})
    N["advance_reserved"](trial, {440: 1}, limit=0)
    probes = []
    for i, h in enumerate([440, 429]):
        probes.append(L["shot"](trial, 447, [440, 429], chart, 1))
        last = int(trial.debit[h])
        while trial.debit[h] == last:
            trial.advance(limit=1)
        free, _ = L["LIVE"]["R"]["flight"](
            L["LIVE"]["pages"](bank, trial, chart), 440, chart, bank.a.sink
        )
        assert [site for _, _, site, *_ in free] == [429, 430][: i + 1]
    return dict(bids=bids, probes=probes)


if __name__ == "__main__":
    args = set(sys.argv[1:])
    if not __debug__ or args - {"--record"}:
        raise SystemExit("Enable assertions")
    CLOCK["LAB"]["archive"](HERE / "direct.json.gz", run(), "--record" in args)
