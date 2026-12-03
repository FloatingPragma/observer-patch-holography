"""Check each additional formation half-gap against the later service on that very port."""
import argparse
import gzip
import json
from pathlib import Path

import numpy as np

from ..catalogue import catalogue_inputs, seam_columns, sha256
from ..formation_work import ranks, require
from ..inverse_catalogue import material
from .seam_readings import LAYOUT

HERE = Path(__file__).resolve().parent


def verify_board(board, cache):
    _, seam_file, hashes = catalogue_inputs(cache, board)
    graph, rows, keys = material(cache, board, hashes)
    marks = seam_columns(seam_file)
    file = HERE / (board + "-seam-readings.bin.gz")
    cached = json.loads((HERE / "seam-readings.json").read_text())["boards"][board]
    require(sha256(file) == cached["table_sha256"] and sha256(seam_file) == cached["seams_sha256"],
            "Formation work ledger and native seam order do not match")
    with gzip.open(file, "rb") as stream:
        stored = np.frombuffer(stream.read(), dtype=LAYOUT)
    counts = np.zeros(len(stored), dtype=int)
    service_count = 0
    for side in ("first", "second"):
        members = np.searchsorted(keys, marks[side + "_offset"])
        require(keys[members] == marks[side + "_offset"], "Missing formed station")
        for start in range(0, len(members), 65536):
            part = slice(start, start+65536)
            owner = members[part]
            record = rows[owner]
            birth_slot = marks[side + "_slot"][part]
            depth = stored["formation_rank"][part]
            for slot in range(3):
                neighbor = graph[owner, slot]
                require(neighbor < len(graph), "Incident neighbor is outside the archive")
                back = graph[neighbor] == owner[:,None]
                require(back.sum(axis=1) == 1, "Incident port has no reciprocal side")
                reverse = back.argmax(axis=1)
                adjacent = rows[neighbor]
                neighbor_prior_strict = ((adjacent[:,4:7] >> 4 == 1) &
                                         (ranks(adjacent) < depth[:,None])).any(axis=1)
                opposing_load = (record[:,0].astype(int) + adjacent[:,0] == 2) & ~neighbor_prior_strict
                enrolled = (record[:,7] >> slot & 1) & (adjacent[:,7] >> reverse & 1)
                contributing = (slot != birth_slot) & opposing_load & (enrolled != 0)
                book = ranks(record)[:,slot]
                other_book = ranks(adjacent)[np.arange(len(owner)), reverse]
                native = record[:,4+slot]
                other = adjacent[np.arange(len(owner)),4+reverse]
                later_quiet = ((book > depth) & (book == other_book) & (native >> 4 == 0) &
                               (other >> 4 == 0) & (native & 3 == 1) & (other >> 2 & 3 == 1))
                require(~contributing | later_quiet, "Extra payout port lacks its later corroborated quiet service")
                counts[part] += contributing
                service_count += int(contributing.sum())
    require(counts + 1 == stored["bond_work_half_gaps"], "Matched ports do not account for each seam payout")
    return {"seams":len(stored), "individually_matched_extra_half_gaps":service_count,
            "strokes_with_extra_reading":int((counts>0).sum()), "unmatched_extra_ports":0,
            "registered_input_sha256":hashes}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--level13-cache",type=Path,required=True)
    parser.add_argument("--level202-cache",type=Path,required=True)
    parser.add_argument("--verify",action="store_true")
    args=parser.parse_args()
    report = {b:verify_board(b,cache) for b,cache in (("l13",args.level13_cache),("l202",args.level202_cache))}
    path = HERE/"work-contact-check.json"
    if args.verify:
        require(report==json.loads(path.read_text()),"Regenerated extra-port checks differ")
        print("Verified the individual later ports behind all additional formation half-gaps.")
    else:
        path.write_text(json.dumps(report,indent=2)+"\n")
