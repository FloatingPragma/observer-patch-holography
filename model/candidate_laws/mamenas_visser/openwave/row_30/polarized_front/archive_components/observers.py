"""Identify the first-hand recipients of a boundary sign on each certified formation component."""
from collections import Counter
import json

from .verify import HERE, check


def direct_observers(record, source):
    """Separate a potential first-hand notice from the historical sign on the enrolled arm."""
    owners = set(source["owners"])
    exterior_ports = set()
    exterior_minus = Counter()
    rows = record["rows"]
    for owner, slot, peer, peer_slot in source["all_inert_outgoing_slots"]:
        near = rows[str(owner)]
        far = rows[str(peer)]
        local_word = bytes.fromhex(near["external"])[slot] & 15
        peer_word = bytes.fromhex(far["external"])[peer_slot] & 15
        if peer in owners or local_word != peer_word:
            raise ValueError("boundary enrollment or shared signs disagree")
        port = bytes.fromhex(far["gates"])[peer_slot] & 15
        exterior_ports.add((peer, port))
        exterior_minus[peer] += local_word.bit_count()
    return {
        "source_owner": source["seed"],
        "material_owners": sorted(owners),
        "exterior_negative_signs_by_owner": dict(sorted(exterior_minus.items())),
        "all_direct_owners": len(owners | set(exterior_minus)),
        "all_direct_ports": 12 * len(owners) + len(exterior_ports),
        "exterior_owners_with_archived_negative": sum(n > 0 for n in exterior_minus.values()),
    }


def main():
    certificate = json.loads((HERE / "components.json").read_bytes())
    census = json.loads((HERE / "census.json").read_bytes())
    check(certificate, census)
    observed = {
        depth: [direct_observers(record, source) for source in record["sources"]]
        for depth, record in certificate["levels"].items()
    }
    print(json.dumps(observed, indent=2))


if __name__ == "__main__":
    main()
