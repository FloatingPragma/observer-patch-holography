"""Small replay fixture from pinned Collider exports, with mounted spot checks."""

from hashlib import sha256
from pathlib import Path
import argparse
import json
import sys

HERE = Path(__file__).parent
PIN = "da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07"
EXPECTED = {
    "bosons": "086181e86d26100ffcce4f90082a3c05168d9156cb304eeba025ccd1ac75db38",
    "regions": "cca79c84ffdc102000f5d7f44d696bebbed381952f487bc75372cedafdce1b16",
    "delayed": "f52b0bfcb798d99d57c96d47f42e5b82a86948606072d5b350e8339a4adfe9a1",
}


def load():
    out = json.loads((HERE / "inputs.json").read_bytes())
    assert out["manifest_sha256"] == PIN and out["digests"] == EXPECTED
    return out


def gather(ldc, source):
    sys.path[:0] = [
        str(ldc / "science/reciprocal_seam_v4"),
        str(ldc / "science/electric_catalogue"),
    ]
    from markers import Window
    from bosons import sites, geometry

    data = ldc / "docs/LSS/data/reciprocal_seam_v4"

    def receipt(name, pin):
        raw = (data / (name + ".json")).read_bytes()
        assert sha256(raw).hexdigest() == pin
        d = json.loads(raw)
        assert d["manifest_sha256"] == PIN and d["run"] == source.name
        return d

    assert sha256((source / "manifest.json").read_bytes()).hexdigest() == PIN
    b, r, d = (receipt(name, pin) for name, pin in EXPECTED.items())
    audit = receipt("observer-audit", b["inputs"]["observer-audit.json"])
    hist = receipt("long_13952", b["inputs"]["long_13952.json"])
    assert b["shot"] == 0 and b["seed"] == 2026120202
    replay = sites(source, audit, hist)
    assert len(replay) == len(b["pairs"]) == 39
    scalar = []
    for row, ex, actual in zip(b["pairs"], hist["examples"], replay, strict=True):
        assert (
            row["owners"] == actual["owners"] == ex["owners"][:2]
            and row["source_sha256"] == actual["source_sha256"]
        )
        s, t = ex["birth"][2::3]
        scalar.append(dict(**row, s=s, t=t))
    rays = []
    triples = []
    for chunk, region in zip(d["windows"], r["windows"], strict=True):
        bank = Window(source, chunk["first_row"])
        index = {int(key): i for i, key in enumerate(bank.keys)}
        positive = region["first"]["positive"]
        for item in positive["contacts"]:
            assert bank.report(index[item["offsets"][0]], item["slots"][0]) == item
        assert positive["charges_HABC_D"][-3:] == [1] * 3
        triples.append(positive)
        for kind in ("signal", "cancel", "strict_zero"):
            trial = chunk["first"][kind]
            a, b0 = trial["source"]["offsets"]
            for key in ("source", "receiver"):
                item = trial[key]
                assert bank.report(index[item["offsets"][0]], item["slots"][0]) == item
            for rim in trial["faces"]:
                for v, w in zip(rim, rim[1:] + rim[:1], strict=True):
                    i, j = index[v], index[w]
                    step = bank.g[i].tolist().index(j)
                    assert bank.edge(i, step) is not None
            (f,) = [f for f in trial["faces"] if {a, b0} <= set(f)]
            stocks = {
                str(x): [int(bank.r[index[x], 1]), int(bank.e[index[x], 6])] for x in f
            }
            rays.append(dict(kind=kind, stock=stocks, **trial))
    bonds, _ = geometry()
    return dict(
        manifest_sha256=PIN,
        digests=EXPECTED,
        seed=b["seed"],
        run=b["run"],
        shot=b["shot"],
        release=b["release"],
        light=rays,
        colour=triples,
        scalar=scalar,
        bonds=bonds,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("ldc", type=Path)
    parser.add_argument("source", type=Path)
    args = parser.parse_args()
    print(json.dumps(gather(args.ldc.resolve(), args.source.resolve()), indent=2))
