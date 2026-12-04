"""Compare small-diamond chain and subinterval counts on two archived causal readings."""
import argparse
from collections import Counter
from fractions import Fraction
from functools import cache
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

from .causal_reading import check_first_receipts
from ...cosmology.causal import RecordReader, reflexive_ancestry, replay_cone

HERE = Path(__file__).resolve().parent
DEFAULT = Path("/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations")


def require(ok, error):
    if not ok:
        raise ValueError(error)


def histogram(nodes, le):
    predecessors = {i: set() for i in nodes}
    successors = {i: set() for i in nodes}
    for i,j in combinations(nodes,2):
        if le(i,j):
            predecessors[j].add(i)
            successors[i].add(j)
    require(all(predecessors[j] <= predecessors[i] for i in nodes for j in predecessors[i]),
            "Incomplete transitive relation")
    pair_sizes = Counter(len(successors[i] & predecessors[j]) for j in nodes for i in predecessors[j])
    previous = {i:1 for i in nodes}
    chains = [len(nodes)]
    for _ in range(3):
        previous = {i:sum(previous[j] for j in predecessors[i]) for i in nodes}
        chains.append(sum(previous.values()))
    require(chains[1] == sum(pair_sizes.values()), "Chain and interval pair counts differ")
    if len(nodes) <= 43:  # Independent enumeration for this bounded read.
        for k,n in enumerate(chains,1):
            brute = sum(all(le(i,j) for i,j in zip(seq,seq[1:])) for seq in combinations(nodes,k))
            require(brute == n, "Brute-force chain count differs")
    return {"chains_of_length_1_2_3_4": chains,
            "ordering_fraction": str(Fraction(chains[1],len(nodes)*(len(nodes)-1)//2)),
            "pairs_by_open_subinterval_size": dict(sorted(pair_sizes.items()))}


def read(reader):
    events, parents, index, first_receipts = replay_cone(reader,6)
    first_digest = check_first_receipts(reader,first_receipts)
    ancestry = reflexive_ancestry(parents)
    ball = cache(reader.ball)
    start = index[reader.centre,0]

    def productive(i,j):
        return bool(ancestry[j] >> i & 1)

    def consulted(i,j):
        a,t = events[i]
        b,u = events[j]
        return t < u and b in ball(a,u-t)

    trials = []
    for span in (4,6):
        stop = index[reader.centre,span]
        lists = ([i for i in range(start+1,stop) if productive(start,i) and productive(i,stop)],
                 [i for i in range(start+1,stop) if consulted(start,i) and consulted(i,stop)])
        require(lists[0] == lists[1], "The declared two comparisons must use the same events")
        interior = [(reader.key(events[i][0]),events[i][1]) for i in lists[0]]
        p, c = (histogram(nodes,le) for nodes,le in zip(lists,(productive,consulted),strict=True))
        require((p == c) == (span == 4), "Wrong expected comparison of the two causal readings")
        trials.append({"receiver_tip_local_version_not_proper_time":span, "open_events_by_owner_and_version":interior,
                       "productive_reading":p, "all_consultations_reading":c})
    return {"first_receipt_prefix_sha256":first_digest, "centre_native_offset":reader.key(reader.centre),
            "matched_open_intervals":trials}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, default=DEFAULT)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    readers = [RecordReader(args.archive,n) for n in (3000,7904)]
    base, other = map(read,readers)
    require(base == other, "Observers' reconstruction changes with the archive cut")
    total = histogram(list(range(5)),lambda i,j: i<j)
    empty = histogram(list(range(5)),lambda i,j: False)
    require(total["chains_of_length_1_2_3_4"] == [5,10,10,5] and total["pairs_by_open_subinterval_size"] == {0:4,1:3,2:2,3:1},
            "Known chain control failed")
    require(empty["chains_of_length_1_2_3_4"] == [5,0,0,0], "Known antichain control failed")
    source = HERE/"causal-reading.json"
    reference = json.loads(source.read_bytes())
    manifest_hashes = {r.name:r.manifest_digest for r in readers}
    require(manifest_hashes == reference["manifest_sha256"] and
            base["first_receipt_prefix_sha256"] == reference["first_receipt_prefix_sha256"], "Causal reference changed")
    report = {"release":readers[0].manifest["release"], "manifest_sha256":manifest_hashes,
              "known_total_order":total,"known_antichain":empty,
              "reference_replay_sha256":sha256(source.read_bytes()).hexdigest(), **base}
    output = json.dumps(report,indent=2)+"\n"
    if args.verify:
        require((HERE/"chain-readout.json").read_text() == output, "Replay changed")
        print("Verified open-diamond counts on both archives, with independent enumeration and order controls.")
    else:
        print(output,end="")


if __name__ == "__main__":
    main()
