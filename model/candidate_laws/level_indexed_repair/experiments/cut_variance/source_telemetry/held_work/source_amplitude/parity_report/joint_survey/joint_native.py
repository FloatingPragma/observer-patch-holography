"""Apply both mounted instruments without resetting the native registers."""

from argparse import ArgumentParser
from importlib.util import module_from_spec, spec_from_file_location
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from acquire_reports import (
    A,
    CUT,
    Settlement,
    advance_reserved,
    checkpoint,
    continue_query,
)
from acquire_reports import grants, prepare, reserve, settle, since

spec = spec_from_file_location(
    "illumination", HERE.parents[1] / "boundary_survey/acquire.py"
)
illumination = module_from_spec(spec)
spec.loader.exec_module(illumination)


def acquire_joint():
    old = illumination.load(CUT / "nested_sources/books-202-1501.json.gz")
    cold = Settlement(prepare(202, seed=1501, stock=4, reverse_priority=True)).advance()
    holders = [0, 2, 4, 6]
    result = {}
    for m in range(16):
        source = settle(cold, grants(m, old["sourcePairs"], "location"))
        assert (
            since(source, checkpoint(cold))
            == old["modes"]["location"]["runs"][str(m)]["words"]
        )
        gate = reserve(source, holders)
        advance_reserved(gate, holders, limit=0)
        cuts = {}
        for h in holders:
            version = int(gate.credit[h] + gate.debit[h])
            assert gate.funding_log[h, version][-1] == 1
            cuts[h] = version
        assert since(gate, checkpoint(source)) == {}
        result[str(m)] = {"sourceReadAt": cuts}
        for order in ("count-first", "survey-first"):
            if order == "count-first":
                middle, report = continue_query(gate, "report", cuts)
                end, survey = illumination.continue_survey(middle, A)
            else:
                middle, survey = illumination.continue_survey(gate, A)
                end, report = continue_query(middle, "report", cuts)
            assert not end.remaining
            # Store balances relative to each working home's original single resident.
            retained = {
                str(h): int(end.stock[h] - source.stock[h])
                for h in range(end.a.sink + 1)
                if end.stock[h] != source.stock[h]
            }
            result[str(m)][order] = dict(
                report=report, survey=survey, retained=retained
            )
    return result


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Assertions must be enabled")
    raw = json.dumps(acquire_joint(), sort_keys=True, separators=(",", ":")).encode()
    archive = HERE / "books.json.gz"
    if args.record:
        archive.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(archive.read_bytes()) == raw
    print("32 continuous two-instrument histories verified.")
