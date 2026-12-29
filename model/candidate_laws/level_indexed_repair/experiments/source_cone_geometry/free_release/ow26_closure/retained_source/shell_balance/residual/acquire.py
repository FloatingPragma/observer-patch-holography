"""Late source challenges and independent early-arm work measurements."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
MARKERS = HERE.parent / "marker_flights"
LAB = run_path(str(MARKERS / "acquire.py"))
flight = run_path(str(MARKERS / "read.py"))["flight"]


def acquire(width):
    rig = LAB["RIG"]["prepare"](width)
    from continuation import advance_reserved, reserve

    mesh, loc = rig["mesh"], rig["loc"]
    a, b, c = rig["homes"]
    outer = rig["groups"][-1]
    w = next(u for u in outer if str(u).endswith("788144"))
    saved = json.loads(gzip.decompress((MARKERS / "radar.json.gz").read_bytes()))
    saved_flights = saved["rows"]["02"]["flights"]
    shells = json.loads(gzip.decompress((HERE.parent / "books.json.gz").read_bytes()))
    banks = {
        arm: rig["source_bank"](rig["sources"][arm])[0] for arm in ("0", "01", "02")
    }
    roster, collectors = {}, set()
    probe = LAB["instrument"](rig, roster, collectors)

    def witness(bank, u):
        k = loc(u)
        trial = reserve(bank, [k, k])
        for cost in (1, 2):
            advance_reserved(trial, [k], limit=0)
            while not trial.settled and trial.debit[k] == bank.debit[k]:
                trial.advance(limit=1)
            if trial.debit[k] > bank.debit[k]:

                def new_words(home):
                    j = loc(home)
                    return (
                        trial.words(j)[int(bank.credit[j] + bank.debit[j]) :]
                        .tobytes()
                        .hex()
                    )

                roster[str(u)] = LAB["RIG"]["RIG"]["roster"](mesh, u)
                out = new_words(u)
                assert len(out) == 2 and int(out, 16) % 8 < 3
                peer = roster[str(u)]["doors"][int(out, 16) % 8]
                roster[str(peer)] = LAB["RIG"]["RIG"]["roster"](mesh, peer)
                return [cost, out, new_words(peer)]
        raise AssertionError("A two-grant bid failed")

    rows = []
    for t in range(29):
        if 0 < t <= 4:
            for arm, start in banks.items():
                bank = start
                for v in outer:
                    bank = rig["fund"](bank, [v])
                assert (
                    rig["words"](start, bank)
                    == shells["cases"][arm]["exterior"][str(t)]
                )
                banks[arm] = bank
        if t > 4:
            for arm, start in banks.items():
                bank, words = probe(start, w, 1, {})
                if arm == "02":
                    assert words == saved_flights[t - 5]["plain"]
                banks[arm] = bank
        late, ends, late_banks = {}, {}, {}
        for label, source in (("01", b), ("02", c)):
            comparison, words = probe(banks["0"], source, 1, {})
            edges = flight(source, words, roster, collectors)
            ends[label] = edges[-1][1] if edges else source
            late_banks[label] = comparison
            late[label] = words
        homes = sorted(set(ends.values()) - collectors)
        prices = {
            arm: {str(u): witness(bank, u) for u in homes}
            for arm, bank in banks.items()
        }
        clocks = {arm: int(bank.credit[loc(w)]) for arm, bank in banks.items()}
        row = dict(late=late, prices=prices, clocks=clocks)
        if t == 19:
            assert clocks["02"] == 26
            controls = {}
            for label in ("01", "02"):
                u = ends[label]
                assert u not in collectors
                direct, placed = probe(banks["0"], u, 1, {})
                assert not placed["words"] and not placed["loss"]
                group = dict(early=banks[label], late=late_banks[label], direct=direct)
                controls[label] = {}
                for name, bank in group.items():
                    before_prices = [witness(bank, home) for home in homes]
                    moved, words = probe(bank, w, 1, {})
                    controls[label][name] = dict(
                        words=words,
                        before=before_prices,
                        after=[witness(moved, home) for home in homes],
                        clock=[int(bank.credit[loc(w)]), int(moved.credit[loc(w)])],
                    )
            row["controls"] = controls
        rows.append(row)
    return dict(
        source=[a, b, c], w=w, roster=roster, collectors=sorted(collectors), rows=rows
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions.")
    result = acquire(14)
    assert result == acquire(18)
    raw = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as handle:
            handle.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        "29 matched cuts, two late-grant forecasts at each, same readings on both collars."
    )
