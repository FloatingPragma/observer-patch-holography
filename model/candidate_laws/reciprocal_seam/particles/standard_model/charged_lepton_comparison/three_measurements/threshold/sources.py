"""Check the three archived strict contacts and the three external field supports."""
import argparse
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.flux_settling_20261203.small_slice_leptons.measure import Native
from ...face import MANIFEST, RUN, digest, gateway


HERE = Path(__file__).resolve().parent


def read(observations):
    reference = json.loads((HERE.parents[1] / "material_return/fixture.json").read_bytes())
    run = observations / RUN
    folder = run / "material"
    assert digest(run / "manifest.json") == reference["manifest_sha256"] == MANIFEST
    expected = reference["input_sha256"]
    native = Native(folder, run / "manifest.json", {"registry_sha256": MANIFEST, "files": expected})
    for name in ("ports.u8", "geometry.json"):
        assert digest(folder / name) == expected[name]
    ports = np.memmap(folder / "ports.u8", "u1", "r", shape=(native.size,3))
    rim = reference["rim"]
    rows = [int(np.searchsorted(native.key,owner)) for owner in rim]
    assert [int(native.key[j]) for j in rows] == rim
    ring, supports, births = [], [], []
    for n,row in enumerate(rows):
        [forward] = np.flatnonzero(native.graph[row] == rows[(n+1)%6])
        forward = int(forward)
        pair = gateway(native,ports,row,forward)
        ring.append(pair)
        if n%2:
            continue
        [external] = [j for j,v in enumerate(native.graph[row]) if int(v) not in rows]
        supports.append(gateway(native,ports,row,external))
        peer = rows[n+1]
        back = int(native.back[row,forward])
        markers = [int(native.rows[j,4+s]) for j,s in ((row,forward),(peer,back))]
        assert all(m>>4 == 1 for m in markers) and sorted(m&3 for m in markers) == [0,2]
        ranks = [int.from_bytes(native.rows[j,8+2*s:10+2*s].tobytes(),"little")
                 for j,s in ((row,forward),(peer,back))]
        assert ranks[0] == ranks[1]
        observation, receipt = native.delivery(row,peer)
        births.append(dict(index=n,precursor_loads=[m&3 for m in markers],rank=ranks[0],
                           original_terminal=observation,terminal_receipt=receipt))
    assert len(set(s["owners"][1] for s in supports))==3
    return dict(release=native.registry["release"],run=RUN,manifest_sha256=MANIFEST,
                native_input_sha256=expected,address_base=str(native.base),face=reference["face"],
                rim=rim,gateways=ring,external_supports=supports,births=births)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("observations",type=Path)
    print(json.dumps(read(parser.parse_args().observations),indent=2))
