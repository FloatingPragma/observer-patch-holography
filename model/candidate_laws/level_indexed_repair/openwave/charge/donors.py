"""Decode the direction reports and independent net-funding checks on the held bank."""

from hashlib import sha256
import json
from pathlib import Path
import sys
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
from check_halves import decode, next_sides, parity_basis, signature, words


def check():
    apparatus = json.loads((HERE / "results.json").read_bytes())
    target = json.loads((HERE / "donor-controls.json").read_bytes())
    path = HERE / "donor-controls.zip"
    assert sha256(path.read_bytes()).hexdigest() == target["paidSHA256"]
    near = apparatus["runs"][0]["apparatus"]["near"]
    parity = parity_basis(near)
    basis, labels = parity["basisSupports"], parity["siteSignatures"]
    assert len(set(labels)) == len(near)
    recovered = set()
    stops = {}
    with ZipFile(path) as archive:
        prior = words(archive,"cold.bin",len(near))
        baseline = signature(near,basis,next_sides(prior,[b""]*len(near)))
        for name, row in target["readings"].items():
            pages = words(archive,name+"/grant.bin",len(near))
            ends = next_sides(prior,pages)
            delta = signature(near,basis,ends) ^ baseline
            assert delta == row["delta"]
            for reader, meta in row.get("readers",{}).items():
                observed, _ = decode(archive,name,int(reader),meta,apparatus["pulseCalibration"],near)
                assert [(d+1)%3 for d in observed] == ends
            if name.startswith("hidden-"):
                donor = labels.index(delta)
                odd = [u for u,page in enumerate(pages)
                       if sum(1 if (w&7)<3 else -1 for w in page)%2]
                assert odd == [donor] and donor == row["inferred"]
                recovered.add(donor)
            stops[name] = ends
    assert len(recovered)==38 and stops["boundary-three"]==stops["boundary-neighbours"]
    print("38 hidden source initials recovered on the held bank")


if __name__ == "__main__":
    check()
