"""Release two units together in ordinary service on the bounded Level 202 bank."""
from gzip import compress, decompress
from hashlib import sha256
import json
import sys
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = (HERE.parents[3] / "source_cone_geometry/free_release/ow26_closure/enclosed_current"
       / "free_path/source_bearing/nested_echo/ordinary_passage/clock_sweep"
       / "higher_dose/signed_clock/source_transfer/source_reading/adjacent_response"
       / "same_flight_prices/work_chart/turnaround/interval_clocks"
       / "carried_source/exterior_balance/three_readers")

N = run_path(str(LAB / "transfer_native.py"))["N"]
BUYERS = (69, 46, 71, 131, 178, 168, 174, 133, 98, 96, 44, 31, 25, 215,
          135, 100, 170, 219, 264, 172, 129, 182, 143, 106, 77, 50, 27,
          260, 268, 221, 139, 102)


def series(opening, home, count, reverse):
    """Continue from the previous settlement. Never read a hand to steer a launch."""
    bank = opening
    for _ in range(count):
        bank = N["reserve"](bank, {home: 2})
        start = bank.credit + bank.debit
        ticket = N["admit"](bank, home, 2)
        bank.advance(reverse=reverse)
        assert bank.settled
        yield [ticket, N["words"](bank, start)]


def collect(buyers, count, arm, select=None, prime=False):
    saved = {}

    def follow(bank, label, setting, reverse):
        if label != "at25" or setting != arm:
            return
        assert bank.settled
        preparation = None
        if prime:
            bank = N["reserve"](bank, {178: 1})
            start = bank.credit + bank.debit
            ticket = N["admit"](bank, 178, 1)
            bank.advance(reverse=reverse)
            assert bank.settled
            preparation = [ticket, N["words"](bank, start)]
        roster, series_by_buyer = {}, {}
        for u in buyers:
            runs = list(series(bank, u, count, reverse))
            series_by_buyer[str(u)] = runs
            for _, books in runs:
                for key in books:
                    if key not in roster:
                        h = int(key)
                        roster[key] = [bank.near[h].tolist(), bank.priority[h].tolist()]
        saved[reverse] = dict(arm=arm, roster=roster, runs=series_by_buyer, preparation=preparation)
        print(arm, reverse, count*len(buyers), "purchases", flush=True)

    prior = N["collect"](reporter=25, follow=follow)
    assert prior == json.loads(decompress((LAB.parent / "books.json.gz").read_bytes()))
    assert saved[False] == saved[True]
    panel = saved[False] if select is None else select(saved[False])
    return json.dumps(panel, sort_keys=True, separators=(",", ":")).encode()


def compact(panel):
    """Keep the first raw purchase for each short comparison and hash every series."""
    meetings = run_path(str(HERE / "records.py"))["meetings"]
    seen = set()
    occurrences = 0
    kept, digests = {}, {}
    for u, runs in sorted(panel["runs"].items(), key=lambda item: int(item[0])):
        raw = json.dumps(runs, sort_keys=True, separators=(",", ":")).encode()
        digests[u] = sha256(raw).hexdigest()
        for idx, (ticket, books) in enumerate(runs, 1):
            pairs = list(meetings(panel["roster"], books))
            occurrences += len(pairs)
            if set(pairs) - seen:
                kept[f"{u}/{idx}"] = [ticket, books]
                seen.update(pairs)
    return dict(roster=panel["roster"], hashes=digests, runs=kept,
                occurrences=occurrences, arm=panel["arm"])


def compare(path, raw, record):
    if record and not path.exists():
        with path.open("xb") as out:
            out.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(path.name, len(raw), path.stat().st_size, sha256(raw).hexdigest())


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Require assertions. Use --record only for a new file.")
    compare(HERE / "calibration.json.gz", collect(BUYERS, 240, "original", compact), bool(sys.argv[1:]))
    select = run_path(str(HERE / "blind.py"))["select"]
    for arm in ("original", "parked"):
        raw = collect(BUYERS, 64, arm, select, prime=True)
        compare(HERE / f"{arm}.json.gz", raw, bool(sys.argv[1:]))
