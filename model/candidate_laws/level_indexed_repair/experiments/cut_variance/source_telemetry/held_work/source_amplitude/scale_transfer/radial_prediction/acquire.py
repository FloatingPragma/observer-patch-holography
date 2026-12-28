"""Fund four timed pulses and compare every nested outward current with collected work."""

from argparse import ArgumentParser
from array import array
from collections import Counter
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
CUT = HERE.parents[4]
sys.path.insert(0, str(CUT / "source_telemetry/held_work"))
from measure import (  # noqa: E402
    Settlement,
    advance_reserved,
    checkpoint,
    pay,
    prepare,
    reserve,
    since,
)
from acquire import settle, switches  # noqa: E402

sys.path.insert(0, str(CUT.parent))
from cut_variance.shared.measure import rims  # noqa: E402

DONORS = (0, 2, 4, 6)


def source_file(seed):
    if seed == 1501:
        return CUT / "nested_sources/books-202-1501.json.gz"
    return HERE.parents[1] / "parity_report/recovery/held/books.json.gz"


def shoot(
    source,
    pairs,
    region,
    stations,
    mark,
    blind=False,
    annulus=(),
    opposed=False,
    enabled=15,
    keep_bank=False,
):
    ranks = [int(source.debit[h] - source.credit[h]) - 3 for h in DONORS]
    assert all(x in (0, 1) for x in ranks) and [u for u, _ in pairs] == list(DONORS)
    if blind:
        ranks = [1] * len(DONORS)
    programme = [(h, ranks[i]) for i, h in enumerate(DONORS) if enabled >> i & 1]
    for h, bit in zip(annulus, ranks):
        programme.extend(
            (h, flag) for flag in ((1 - bit, 1 - bit) if opposed else (1, 0))
        )
    fees = {h: 9 for h in stations} if mark else {}
    bank = reserve(source, Counter(fees) + Counter(h for h, _ in programme))
    start = checkpoint(bank)
    captures, ledgers = Counter(), {}
    hands, near = bank.hand.tolist(), bank.near.tolist()
    cuts = []
    early_tasks = None
    for window, fee in enumerate((2, 3, 4)):
        if mark:
            advance_reserved(bank, {h: fee for h in stations}, limit=0)
        cuts.append(checkpoint(bank))
        if window == 1 and not mark:
            # A separate, unmarked load branch spends the actually available
            # surplus before any of the late pulses are admitted.
            test = reserve(bank, {})
            for h, n in sorted(captures.items()):
                assert int(bank.stock[h] - 1) == n
                pay(test, array("i", [h]) * n)
            early_tasks = since(test, cuts[-1])
        if window == 2:
            break
        for donor, bit in programme:
            if bit != 1 - window:
                continue
            advance_reserved(bank, [donor], limit=0)
            h = donor
            actions = array("i")
            while h in region:
                actions.append(h)
                side = hands[h]
                hands[h] = (side + 1) % 3
                h = near[h][side]
            pay(bank, actions)
            captures[h] += 1

    assert not bank.remaining and sum(captures.values()) == len(programme)
    for h in stations:
        if mark:
            old = {
                v: source.funding_log.get((h, v), ()) for v in [int(c[h]) for c in cuts]
            }
            marks = []
            for v in sorted(old):
                for n in bank.funding_log[h, v][len(old[v]) :]:
                    if n > 1:
                        marks.append((n, v))
            assert [n for n, v in marks] == [2, 3, 4]
            assert [v for n, v in marks] == [int(c[h]) for c in cuts]
        ledgers[str(h)] = [int(c[h]) for c in cuts]
        assert int(bank.stock[h]) == 1 + fees.get(h, 0) + captures[h]
    pulses = since(bank, start)
    before_tasks = checkpoint(bank)
    # On the unmarked control, the received units are the only available
    # stock above reserve at every registered load before any task is paid.
    for h, n in sorted(captures.items()):
        pay(bank, array("i", [h]) * n)
    result = dict(
        pulses=pulses,
        windows=ledgers,
        tasks=since(bank, before_tasks),
        earlyTasks=early_tasks,
    )
    return (result, bank) if keep_bank else result


def survey(source, pairs, region, stations, **settings):
    marked = shoot(source, pairs, region, stations, True, **settings)
    plain = shoot(source, pairs, region, stations, False, **settings)
    assert all(plain[k] == marked[k] for k in ("pulses", "windows", "tasks"))
    marked["earlyTasks"] = plain["earlyTasks"]
    return marked


def run():
    result = {}
    for seed in (1501, 1502):
        src = json.loads(gzip.decompress(source_file(seed).read_bytes()))
        sites = {int(h): s for h, s in src["sites"].items()}
        cold = Settlement(
            prepare(202, seed=seed, stock=4, reverse_priority=True)
        ).advance()
        cuts = list(rims(sites, cold.a.sink))
        stations = tuple(
            sorted({x for _, rim in cuts[:9] for edge in rim for x in edge})
        )
        pairs = switches(cold)
        annulus = sorted(cuts[8][0] - cuts[7][0])[:4]
        for m in range(16):
            source = settle(cold, [pair[(m >> i) & 1] for i, pair in enumerate(pairs)])
            assert (
                since(source, checkpoint(cold))
                == src["modes"]["location"]["runs"][str(m)]["words"]
            )
            for radius in (8,) if seed == 1501 else (7, 8):
                result[f"{seed}/{m}/{radius}"] = survey(
                    source, pairs, cuts[radius][0], stations
                )
            if seed == 1502:
                for enabled in range(15):
                    if m & ~enabled == 0:
                        result[f"{seed}/{m}/dose{enabled}"] = survey(
                            source, pairs, cuts[8][0], stations, enabled=enabled
                        )
                blind = shoot(source, pairs, cuts[8][0], stations, False, blind=True)
                result[f"{seed}/{m}/blank"] = dict(
                    pulses=blind["pulses"], tasks=blind["tasks"]
                )
                for opposed, name in ((False, "balanced"), (True, "opposed")):
                    result[f"{seed}/{m}/{name}"] = survey(
                        source,
                        pairs,
                        cuts[8][0],
                        stations,
                        annulus=annulus,
                        opposed=opposed,
                    )
    return result


def after_load():
    """Launch the same one-unit route after both registered source schedules."""
    archive = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    src = json.loads(gzip.decompress(source_file(1502).read_bytes()))
    sites = {int(h): row for h, row in src["sites"].items()}
    cold = Settlement(prepare(202, seed=1502, stock=4, reverse_priority=True)).advance()
    cuts = list(rims(sites, cold.a.sink))
    region = cuts[8][0]
    stations = tuple(sorted({x for _, rim in cuts[:9] for edge in rim for x in edge}))
    annulus = sorted(region - cuts[7][0])[:4]
    pairs = switches(cold)
    result = {}
    for m in range(16):
        source = settle(cold, [pair[(m >> i) & 1] for i, pair in enumerate(pairs)])
        assert (
            since(source, checkpoint(cold))
            == src["modes"]["location"]["runs"][str(m)]["words"]
        )
        item, banks = {}, []
        for opposed, mode in ((False, "balanced"), (True, "opposed")):
            words, bank = shoot(
                source,
                pairs,
                region,
                stations,
                False,
                annulus=annulus,
                opposed=opposed,
                keep_bank=True,
            )
            assert words == archive[f"1502/{m}/{mode}"]
            banks.append(bank)
            probe = reserve(bank, [0])
            start = checkpoint(probe)
            advance_reserved(probe, [0], limit=0)
            home = 0
            while home in region:
                recipient = int(probe.near[home, probe.hand[home]])
                pay(probe, array("i", [home]))
                home = recipient
            item[mode] = since(probe, start)
        field_names = "stock hand sent credit debit mask page offer ack known front direct progress first".split()
        item["unequalEntriesBeforePulse"] = {
            f: int((getattr(banks[0], f) != getattr(banks[1], f)).sum())
            for f in field_names
        }
        result[str(m)] = item
    return result


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    parser.add_argument(
        "--after-load",
        action="store_true",
        help="Replay the independent downstream pulse",
    )
    options = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions")
    result = after_load() if options.after_load else run()
    raw = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
    tape = HERE / ("after-load.json.gz" if options.after_load else "books.json.gz")
    if options.record:
        tape.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(tape.read_bytes()) == raw
    print(
        "32 after-load pulse continuations verified."
        if options.after_load
        else "145 marked radial surveys, 145 unmarked early-work branches and 16 blind controls verified."
    )
