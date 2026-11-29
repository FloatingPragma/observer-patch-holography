"""Recover the deposited primary tables and native count records for the sign comparison."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
import urllib.request
from zipfile import ZipFile, ZipInfo, ZIP_DEFLATED

HERE = Path(__file__).resolve().parent
RER = next(x for x in HERE.parents if (x / "Lean/lean-toolchain").exists())
REFS = {
    "table1.dat": "https://cdsarc.cds.unistra.fr/ftp/J/AJ/152/157/table1.dat",
    "table2.dat": "https://cdsarc.cds.unistra.fr/ftp/J/AJ/152/157/table2.dat",
    "lensing.txt": "https://content.cld.iop.org/journals/2041-8205/969/1/L3/revision1/apjlad54b0t1_mrt.txt",
    "author1.mrt": "https://astroweb.case.edu/SPARC/SPARC_Lelli2016c.mrt",
    "author2.mrt": "https://astroweb.case.edu/SPARC/MassModels_Lelli2016c.mrt",
}


def sha(b):
    return sha256(b).hexdigest()


def build(primary, authors, refetch):
    src = RER / "code/cosmology/rar_deep_regime/data"
    packet = HERE.parent / "tagged_volume"
    older = HERE.parent / "astronomical_identification"
    archive = HERE / "observations.zip"
    observed = {
        name: (src / name).read_bytes() for name in ("table1.dat", "table2.dat")
    }
    if primary:
        observed["lensing.txt"] = primary.read_bytes()
    elif archive.exists():
        with ZipFile(archive) as z:
            observed["lensing.txt"] = z.read("lensing.txt")
    else:
        observed["lensing.txt"] = urllib.request.urlopen(
            REFS["lensing.txt"], timeout=30
        ).read()
    for index, k in enumerate(("author1.mrt", "author2.mrt")):
        if authors:
            observed[k] = authors[index].read_bytes()
        elif archive.exists():
            with ZipFile(archive) as z:
                observed[k] = z.read(k)
        else:
            observed[k] = urllib.request.urlopen(REFS[k], timeout=30).read()
    if refetch:
        for k in ("author1.mrt", "author2.mrt", "lensing.txt"):
            assert urllib.request.urlopen(REFS[k], timeout=30).read() == observed[k]
    assert (
        sha(observed["lensing.txt"])
        == json.loads((older / "lens-weights.json").read_bytes())["sha256"]
    )
    coverage = json.loads((older / "astronomy.json").read_bytes())["reference_sha256"]
    for k in ("table1.dat", "table2.dat"):
        assert sha(observed[k]) == coverage[str((src / k).relative_to(RER))]
    ins = json.loads((packet / "instrument.json").read_bytes())
    native = json.loads((packet / "records.json").read_bytes())
    selected = dict(
        route=ins["route"],
        host_vectors=ins["host_vectors"],
        theta=ins["theta"],
        cohort_trials=native["cohort_trials"],
        timeout=native["timeout"],
        price=ins["reference_gap"][1],
        rows=[
            {
                "seed": s["seed"],
                "source": {
                    a: s["arms"][a]["terminal"]["source"] for a in ("low", "high")
                },
            }
            for s in native["stations"]
        ],
    )
    observed["native.json"] = (
        json.dumps(selected, separators=(",", ":")) + "\n"
    ).encode()
    meta = dict(
        original_urls=REFS,
        files_sha256={k: sha(b) for k, b in observed.items()},
        local_refs={
            str(p.relative_to(RER)): sha(p.read_bytes())
            for p in [
                packet / "instrument.json",
                packet / "records.json",
                packet / "experiment.py",
                packet / "TaggedVolume.lean",
                older / "DESIGN.md",
                older / "RADIAL_DESIGN.md",
                older / "lens_stack.py",
            ]
        },
    )
    observed["source.json"] = (json.dumps(meta, indent=2) + "\n").encode()
    return observed


if __name__ == "__main__":
    cmd = argparse.ArgumentParser(description=__doc__)
    cmd.add_argument("--publisher-table", type=Path)
    cmd.add_argument("--author-tables", type=Path, nargs=2)
    cmd.add_argument("--refetch", action="store_true")
    cmd.add_argument("--write", action="store_true")
    args = cmd.parse_args()
    files = build(args.publisher_table, args.author_tables, args.refetch)
    target = HERE / "observations.zip"
    if args.write:
        with ZipFile(target, "w") as z:
            for name, value in sorted(files.items()):
                zi = ZipInfo(name, (1980, 1, 1, 0, 0, 0))
                zi.compress_type = ZIP_DEFLATED
                z.writestr(zi, value)
    else:
        with ZipFile(target) as z:
            assert set(z.namelist()) == set(files) and all(
                z.read(k) == b for k, b in files.items()
            )
    print(
        "Verified complete original SPARC tables, publisher lensing table, native arm counts and source fingerprints."
    )
