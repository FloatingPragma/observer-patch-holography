"""Exact certificates against a fixed ingress/load-weighted receipt-area proxy.

Usage: python3 weighted_waist.py DIRECTORY_WITH_AUTHENTICATED_HISTORY
Input is the complete selected-receiver replay deposited by history/stream.py.
No optimization or floating-point arithmetic is used to verify the witnesses.
"""
import argparse
from collections import defaultdict
import gzip
from hashlib import sha256
import json
from math import isqrt
from pathlib import Path


WINDOWS = {
    "level8": (350, 390, 430),
    "level10": (5, 317, 629),
    "level13": (43, 1499, 2955),
    "level202-r3000": (2056, 2059, 2062),
    "level202-r7904": (3369, 3409, 3449),
}
MANIFESTS = {
    "level8": "9d07963031855c80293882694d086fb310fa34ceefcdcb1ca84f551935cf57ce",
    "level10": "e2e8e20eb10c2821d274e064b26ed912feccdf463d6b462bfd74596d97568d3b",
    "level13": "33edffbc88f3cf1bbc61054e9b41337febea1dc2ebf29a16b9cafd01a11e8c45",
    "level202-r3000": "4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47",
    "level202-r7904": "c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac",
}


def require(assertion, reason):
    if not assertion:
        raise ValueError(reason)


def audit(root):
    raw = root / "history-counts.tsv.gz"
    report = json.loads((root / "history.json").read_text())
    release = report["release"]
    require(release == "20261203-electric-seams-v1", "Expected the current electric release")
    # Ten columns conceptually: nine non-home ingress/load bins and one
    # arbitrary *constant* nonnegative offset. Constant bins do not move the
    # witness. The actual three home-load columns only authenticate marginals.
    table = defaultdict(list)
    with gzip.open(raw, "rt") as stream:
        require(next(stream).startswith("# run version"), "Unexpected history header")
        for line in stream:
            run, local_version, *words = line.split()
            counts = list(map(int, words))
            require(run in WINDOWS and int(local_version) == len(table[run]),
                    "Unexpected run or nonconsecutive observer versions")
            require(len(counts) == 12 and min(counts) >= 0, "Malformed ingress/load counts")
            table[run].append(counts)
    receipts = {}
    for run, versions in WINDOWS.items():
        meta = report["runs"][run]
        rows = table[run]
        require(meta["manifest_sha256"] == MANIFESTS[run] and len(rows) == meta["last_productive"] + 1,
                f"Unexpected release or extent for {run}")
        total = [sum(row[i] for row in rows) for i in range(12)]
        require(sum(total) == meta["first_readings"] and sum(total[9:]) == 1,
                f"Counts do not reproduce {run}'s census")
        require([sum(total[i::3]) for i in range(3)] == meta["total_by_sharp_load"],
                f"Counts do not reproduce {run}'s load marginals")
        require([sum(total[3*i:3*i+3]) for i in range(4)] == meta["total_by_ingress"],
                f"Counts do not reproduce {run}'s ingress marginals")
        ab,mid,bc = versions
        require(mid-ab == bc-mid > 0 and 0 <= ab < bc < len(rows), "Unequal or missing version spacings")
        a,b,c = [[sum(row[i] for row in rows[:k+1]) for i in range(9)] for k in versions]
        w = [x+z+2*isqrt(x*z)-4*y for x,y,z in zip(a,b,c,strict=True)]
        require(min(w) >= 0 and max(w) > 0, f"Missing exact convexity certificate for {run}")
        zero_bins = [i for i,n in enumerate(w) if n == 0]
        require(all(a[i] == b[i] == c[i] == total[i] for i in zero_bins),
                "A bin with zero margin has not already reached its final census")
        receipts[run] = {
            "manifest_sha256": meta["manifest_sha256"],
            "source_journal_sha256": meta["journal_sha256"],
            "source_raw_words_sha256": meta["reconstructed_raw_words_sha256"],
            "receiver": meta["receiver"],
            "equally_spaced_local_versions": versions,
            "cumulative_nonhome_counts": [a,b,c],
            "integer_lower_bounds": w,
            "zero_margin_bins_already_constant": zero_bins,
        }
    volumes = {}
    for l in (8,10,13):
        run = f'level{l}'
        rows = table[run]
        versions = [j*2**l-1 for j in (2,4,6)]
        require(versions[-1] == len(rows)-1, 'Scaled complete-volume control differs from its seal')
        a,b,c = [[sum(row[i] for row in rows[:v+1]) for i in range(9)] for v in versions]
        w = [2*y-x-z for x,y,z in zip(a,b,c,strict=True)]
        require(min(w)>=0 and max(w)>0,'Missing affine-clock volume certificate')
        require(all(a[i]==b[i]==c[i] for i,n in enumerate(w) if n==0),'A zero margin does not certify a plateau')
        volumes[run]={'versions':versions,'twice_middle_minus_outer_counts_by_bin':w,
                      'finite_verdict':'Each weighted cumulative volume proxy has concave increments or a plateau, not a strictly convex de Sitter proper volume.'}
    return {
        "release": release,
        "history_counts_sha256": sha256(raw.read_bytes()).hexdigest(),
        "bin_index": "3 * receiver ingress slot + first sharp load",
        "measurement": "Exact cumulative first receipts in the current journal, not proper area",
        "tested_reader": "Fixed nonnegative ingress/load weights, arbitrary nonnegative constant area offset, and common positive affine clock intervals",
        "finite_verdict": "Each weighted proxy has convex or zero radius increments in its witness window, inconsistent with strict positive de Sitter concavity on this interpretation",
        "runs": receipts,
        "separate_4_volume_exclusions":volumes,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("history", type=Path)
    args = parser.parse_args()
    print(json.dumps(audit(args.history), indent=2, sort_keys=True))
