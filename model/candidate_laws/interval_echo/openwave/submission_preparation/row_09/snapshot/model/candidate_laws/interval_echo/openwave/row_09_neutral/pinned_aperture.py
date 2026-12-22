"""Verify the terminal material alphabet of the adopted M10.4 two-load flight."""

import argparse
from collections import Counter
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

from model.candidate_laws.contrast_memory_spherical_v1 import law, sectors
from model.executable_model import carrier, federation

from ..row_04 import corridor_pair, open_pair

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[4]
PIN = "09f062f77f7f540f2783f128ae6314c5d8b818ea"
RECEIPT = HERE / "pinned_aperture.json"


def audit():
    law.exact_checks()
    sector, _, _, detector, _ = open_pair.full_parts()
    board = federation(0)
    owner = set(range(156, 168))
    pairs = list(combinations(range(board.n), 2))
    home_seams = {edge for edge in board.seams if owner.issuperset(edge)}
    native_hits = set(map(int, detector))
    counts = Counter()
    if len(pairs) != sector.P or len(native_hits) != len(home_seams):
        raise ValueError("The pinned sector and independent board census disagree")
    for a, b in pairs:
        hit = (a, b) in home_seams
        if hit != (sector.index(a, b) in native_hits):
            raise ValueError("The native pair reader disagrees with the independent seam")
        counts[int(a in owner) + int(b in owner), hit] += 1

    if any(counts[load, False] == 0 for load in range(3)):
        raise ValueError("Quiet must represent all three local inventories")
    sources = {}
    for module in (law, sectors, carrier, corridor_pair, open_pair):
        path = Path(module.__file__).resolve()
        sources[str(path.relative_to(ROOT))] = sha256(path.read_bytes()).hexdigest()
    return {
        "adopted_pin": PIN,
        "execution": "Exact census of distinct-port basis words, no sampled runs",
        "free_memory": "Blank or fixed neutral collars",
        "receiver_owner": 13,
        "receiver_ports": sorted(owner),
        "reference_load_per_port": 0,
        "distinct_port_words": sector.P,
        "local_inventory_branches": [
            {
                "local_load": load,
                "quiet_words": counts[load, False],
                "seam_click_words": counts[load, True],
            }
            for load in range(3)
        ],
        "source_sha256": sources,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    result = audit()
    if parser.parse_args().check and result != json.loads(RECEIPT.read_text()):
        raise SystemExit("Pinned aperture census differs")
    print(json.dumps(result, indent=2))
