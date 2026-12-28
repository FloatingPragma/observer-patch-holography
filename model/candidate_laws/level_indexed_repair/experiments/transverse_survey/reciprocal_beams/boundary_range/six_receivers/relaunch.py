"""Let the most recent gate deposits fund successive whole turns until they stop."""

from argparse import ArgumentParser
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from acquire_modes import (  # noqa: E402
    GATES,
    RING,
    SWITCHES,
    Settlement,
    advance_reserved,
    archive,
    checkpoint,
    grants,
    move,
    prepare,
    reserve,
    settle,
    since,
)  # noqa: E402


def repeat(source, h):
    bank = reserve(source, {h: 2400})
    advance_reserved(bank, {h: 2400}, limit=0)
    cut = checkpoint(bank)
    if h in RING:
        move(bank, {h: 2400})
        counts = {g: int(bank.stock[g]) - 1 for g in GATES}
    else:
        counts = {g: 2400 * int(h == g) for g in GATES}
    assert sum(counts.values()) == 2400
    stages = [since(bank, cut)]
    while any(n >= 3 for n in counts.values()):
        cut = checkpoint(bank)
        credits = {g: int(bank.credit[g]) for g in GATES}
        starts = {g: 3 * (n // 3) for g, n in counts.items()}
        move(bank, starts)
        counts = {g: int(bank.credit[g]) - credits[g] for g in GATES}
        assert 3 * sum(counts.values()) == sum(starts.values())
        assert all(bank.stock[i] == 1 for i in RING)
        stages.append(since(bank, cut))
    return stages


def run():
    saved = archive(1502)
    cold = Settlement(prepare(202, seed=1502, stock=4, reverse_priority=True)).advance()
    result = {}
    for m in (0, 3):
        source = settle(cold, grants(m, SWITCHES, "location"))
        assert (
            since(source, checkpoint(cold))
            == saved["modes"]["location"]["runs"][str(m)]["words"]
        )
        result[str(m)] = {str(h): repeat(source, h) for h in (13, 47, 4, 26, 51)}
    return result


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    flags = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions")
    data = json.dumps(run(), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "stages.json.gz"
    if flags.record:
        path.write_bytes(gzip.compress(data, mtime=0))
    assert data == gzip.decompress(path.read_bytes())
    print(
        "Ten native initial deposits spent down by their catchers on two Level 202 source clearings."
    )
