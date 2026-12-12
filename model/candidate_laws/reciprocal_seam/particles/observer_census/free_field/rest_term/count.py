"""Count measurements, overlaps, sources and time profiles without postulating particle identities."""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction as Q
import gzip
from hashlib import sha256
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
from replay import PIN, RELEASE, RUN, digest, record, require  # noqa: E402


def summarize():
    data = json.loads((HERE / "readings.json").read_bytes())
    raw = gzip.decompress((HERE / "records.json.gz").read_bytes())
    pairs = HERE.parent / "pairs.json"
    require(
        data["manifest_sha256"] == PIN
        and digest(pairs) == data["pairs_sha256"]
        and sha256(raw).hexdigest() == data["records_uncompressed_sha256"],
        "Unmatched acquisition",
    )
    rows = json.loads(pairs.read_bytes())
    groups = {}
    links = defaultdict(list)
    histories = {}
    active = Counter()
    for row, r in zip(rows, json.loads(raw), strict=True):
        a, b, lam, m, ka, kb, x, _, edges = row
        g = groups.get(a, {a}) | groups.get(b, {b})
        for v in g:
            groups[v] = g
        live = [z for z in edges if z[6]]
        require(sum(z[6] * z[7] for z in live) == x, "Opening")
        for z in live:
            require(z[-1] == 1, "No strict record")
            links[tuple(sorted([z[0], z[3]]))].append([a, b, x])
        active[str(int(bool(x))) + "," + str(len(live))] += 1
        if x:
            seq = next(q for k, q in r["shots"] if k == 0)
            profile = tuple(str(Q(v) / x) for v in seq)
            require(histories.setdefault(lam, profile) == profile, "Extra time profile")
    comps = defaultdict(list)
    for a, b, lam, _, _, _, x, *_ in rows:
        comps[tuple(sorted(groups[a]))].append([a, b, x, lam])
    for g, rs in comps.items():
        require(
            len(g) in (2, 3)
            and len(g) * (len(g) - 1) == 2 * len(rs)
            and len({v[3] for v in rs}) == 1,
            "Comparison group",
        )
        require(
            len(g) == 2 or sum(bool(x) for a, b, x, _ in rs) != 1,
            "Missing third relation",
        )
    fired = {g: rs for g, rs in comps.items() if any(x for a, b, x, _ in rs)}
    require(
        len({v[1] for v in histories.values()}) == len(histories) == 2,
        "Temporal separation",
    )
    return dict(
        run=RUN,
        manifest_sha256=PIN,
        release=RELEASE,
        pairs=len(rows),
        groups=len(comps),
        spatial_rank=sum(len(g) - 1 for g in comps),
        nonzero=sum(bool(x) for a, b, lam, m, ka, kb, x, *_ in rows),
        active_groups=len(fired),
        active_row_rank=sum(len(g) - 1 for g in fired),
        active_by_size=dict(Counter(map(len, fired))),
        active_triples=[rs for g, rs in fired.items() if len(g) == 3],
        normalized_traces=histories,
        distinct_nonzero_strict_contacts=len(links),
        by_signal_and_nonzero_seams=dict(active),
        repeated_sources=[
            dict(offsets=k, comparisons=v) for k, v in links.items() if len(v) > 1
        ],
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    output = summarize()
    record(HERE / "counts.json", output, cli.parse_args().verify)
    print({k: v for k, v in output.items() if type(v) is int})
