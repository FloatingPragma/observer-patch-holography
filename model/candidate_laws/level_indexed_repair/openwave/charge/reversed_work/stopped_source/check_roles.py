"""Identify which local bills and active-role events agree across mountings."""

from pathlib import Path
import gzip
import json

HERE = Path(__file__).resolve().parent


def normalized(row):
    target, relay, far = row["roles"]
    active = (target, relay, far)
    names = dict(zip(active, ("target", "relay", "far")))
    ready = (relay, far, relay)
    # Rotate the local outgoing chart; name its distinct passive ends. An
    # external sink can absorb an issue without a passive receipt (N only).
    order = {}
    for u, v in zip(active, ready, strict=True):
        g = row["chart"][str(u)][0]
        i = g.index(v)
        order[u] = g[i:] + g[:i]
        for k, a in enumerate(order[u]):
            if a not in active:
                assert a not in names
                names[a] = (names[u], k)
    assert len(names) == 8
    assert [[names[v] for v in order[u]] for u in active] == [
        ["relay", ("target", 1), ("target", 2)],
        ["far", "target", ("relay", 2)],
        ["relay", ("far", 1), ("far", 2)],
    ]
    words = []
    for u in active:
        out, inc = row["chart"][str(u)]
        local = []
        for b in bytes.fromhex(row["books"].get(str(u), "")):
            assert b < 6
            local.append(
                ("issue", names[out[b]]) if b < 3 else ("receipt", names[inc[b - 3]])
            )
        words.append(tuple(local))
    return tuple(words), names


def check(data):
    for sample in data.values():
        rows = sample["rows"]
        for guide in ("forward", "bypass"):
            for sign in ("plus", "minus", "zero"):
                for mode in ("loaded", "blank"):
                    all_words = set()
                    for u in ("T", "Z", "C", "N", "P", "Y", "L exit", "B exit"):
                        key = f"{u}/{mode}/{guide}/{sign}"
                        if key not in rows:
                            assert u in ("L exit", "B exit")
                            continue
                        row = rows[key]
                        word, roles = normalized(row)
                        all_words.add(word)
                        if u in ("T", "Z", "C", "N", "P", "Y"):
                            assert (None in roles) == (u == "N")
                    assert len(all_words) == 1
        # Absolute pre-existing clocks make the corresponding sites
        # distinguishable, even where the entire subsequent books agree.
        for u, v in (("C", "Z"), ("T", "N")):
            ru, rv = [rows[f"{q}/loaded/forward/plus"] for q in (u, v)]
            assert ru["start"][str(ru["roles"][0])] != rv["start"][str(rv["roles"][0])]


if __name__ == "__main__":
    with gzip.open(HERE / "outlet-and-stock.json.gz") as f:
        check(json.load(f))
    print("All post-commission three-role notebooks agree on each matched arm.")
