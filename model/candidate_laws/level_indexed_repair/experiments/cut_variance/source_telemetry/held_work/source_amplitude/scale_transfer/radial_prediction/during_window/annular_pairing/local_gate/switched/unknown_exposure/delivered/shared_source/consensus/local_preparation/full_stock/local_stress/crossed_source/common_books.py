"""Compare complete observer books at the early endpoints with both funding donors."""

from argparse import ArgumentParser
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
crossed = run_path(str(HERE / "acquire.py"))
zero = crossed["rig"]
two = run_path(str(HERE.parents[1] / "acquire.py"))
rig, radial = zero["rig"], zero["radial"]


def run():
    cold = radial["Settlement"](
        radial["prepare"](202, seed=1500, stock=4, reverse_priority=True)
    ).advance()
    initial = zero["point"](cold)
    roots = json.loads(
        gzip.decompress((zero["DELIVERED"] / "reports.json.gz").read_bytes())
    )
    enrolled = json.loads(gzip.decompress((HERE / "receipts.json.gz").read_bytes()))
    # Both trial functions intern the *full* local journal text together with all
    # local funding at or before the assay endpoint. Use one actual dictionary
    # per observer so that equal identifiers require equal journal and funding.
    books = {4: {}, 43: {}}
    records = {}
    for key, sites, cuts, gates, placement, _, raw in rig["cases"]():
        seed, m, arm = key.split("/")
        if seed != "1500" or arm not in ("baseline", "annulus"):
            continue
        chosen = [
            pair[(int(m) >> i) & 1] for i, pair in enumerate(radial["switches"](cold))
        ]
        base = radial["settle"](cold, chosen)
        assert zero["since"](base, initial) == placement
        early, late = (rig["funding"](raw[k]) for k in ("early", "late"))
        wired = rig["wiring"](sites, gates)
        ref = roots[key]["before"]
        [policy] = [
            g for g in crossed["GATES"] if enrolled[f"{arm}/{m}/{g}"]["immediate"]
        ]
        z = zero["trial"](
            base,
            int(initial[0]),
            int(cold.credit[0]),
            cuts[8][0],
            gates,
            early,
            late,
            wired,
            policy,
            ref,
            raw,
            books,
            {"baseline": 526, "annulus": 527}[arm],
            admit=lambda policy, words, sixth: crossed["choose"](words, sixth)
            == policy,
        )
        prior = bytes(base.words(2)[initial[2] :])
        b = two["trial"](
            base,
            prior,
            cuts[8][0],
            gates,
            wired,
            early,
            late,
            two["classify"](prior),
            arm,
            raw,
            ref,
            books,
        )
        assert z["earlyPayable"] == b["extraHeld"] == 0
        assert len(z["herald"]["sourcesAt4"]) == len(b["herald"]["sourcesAt4"]) == 3
        assert z["prefixClasses"] == b["prefixClasses"]
        records[f"{arm}/{m}"] = z["prefixClasses"]
    assert len(records) == 32
    return records


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    options = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions.")
    encoded = json.dumps(run(), indent=2, sort_keys=True) + "\n"
    output = HERE / "common-books.json"
    if options.record:
        output.write_text(encoded)
    assert encoded == output.read_text()
    print(
        "Verified 64 native continuations in one full-journal and funding register for observers 4 and 43."
    )
