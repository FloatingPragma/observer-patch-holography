"""Compare the commissioned clock and enclosure wiring with bounded electric archive reads."""

import argparse
from bisect import bisect_left
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from .clocks import APERTURE_DIGEST
from .clock_sources import RECEIPT
from .source import deposit, require


RELEASE = "20261203-electric-seams-v1"
MANIFESTS = {
    "level13": "33edffbc88f3cf1bbc61054e9b41337febea1dc2ebf29a16b9cafd01a11e8c45",
    "level202-r3000": "4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47",
    "level202-r7904": "c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac",
}


class MaterialRun:
    def __init__(self, archive, run):
        self.run = run
        raw = (archive / run / "manifest.json").read_bytes()
        require(sha256(raw).hexdigest() == MANIFESTS[run], f"{run}: unexpected manifest")
        manifest = json.loads(raw)
        require(manifest["release"] == RELEASE and manifest["run"] == run, f"{run}: wrong release")

        def array(filename, dtype, width):
            member = f"{run}/material/{filename}"
            path = archive / member
            require(path.stat().st_size == manifest["files"][member]["bytes"],
                    f"{member}: size differs from manifest")
            return np.memmap(path, dtype=dtype, mode="r", shape=(manifest["owners"], width))

        self.ports = array("ports.u8", "u1", 3)
        self.peers = array("neighbors.u32", "<u4", 3)
        self.reverse = array("reverse.u8", "u1", 3)
        self.rows = array("rows.u8", "u1", 48)
        self.electric = array("electric.i8", "i1", 8)
        self.keys = self.core = None
        if run != "level13":
            self.keys = array("keys.u64", "<u8", 1)[:, 0]
            self.core = array("core-mask.u8", "u1", 1)[:, 0]

    def station(self, address, ports):
        index = address if self.keys is None else bisect_left(self.keys, address)
        require(0 <= index < len(self.rows), f"{self.run}: missing station {address}")
        if self.keys is not None:
            require(self.keys[index] == address and self.core[index] == 1,
                    f"{self.run}: station {address} outside reporting core")
        require(self.ports[index].tolist() == ports, f"{self.run}: port triple at {address}")
        return index

    def contact(self, left, slot, right, back):
        label = f"{self.run}: rows {left}/{slot} and {right}/{back}"
        require(self.peers[left, slot] == right and self.peers[right, back] == left and
                self.reverse[left, slot] == back and self.reverse[right, back] == slot, label)
        votes, words, ranks, flux = [], [], [], []
        for index, gateway in ((left, slot), (right, back)):
            row = self.rows[index]
            votes.append((int(row[7]) >> gateway) & 1)
            words.append(int(row[4 + gateway]))
            ranks.append(int.from_bytes(row[8 + 2*gateway:10 + 2*gateway].tobytes(), "little"))
            flux.append(int(self.electric[index, gateway]))
        word, peer_word = words
        require(peer_word == ((word & 240) | ((word & 3) << 2) | ((word >> 2) & 3)) and
                ranks[0] == ranks[1] and bool(all(votes)) == (ranks[0] > 0), label)
        service = word >> 4
        require(service in (0, 1, 3) and (service != 3) == bool(all(votes)), label)
        if service == 3:
            require(flux == [-128, -128], label)
        else:
            allowed = (0, 3 if word & 3 == 2 else -3) if service == 1 else (0,)
            require(flux[0] in allowed and flux[0] == -flux[1], label)
        return [*votes, ranks[0], *words], flux[0]


def compare(archive):
    raw = RECEIPT.read_bytes().replace(b"\r\n", b"\n")
    require(sha256(raw).hexdigest() == APERTURE_DIGEST, "Different commissioned clock aperture")
    clock = json.loads(raw)
    source = deposit()
    enclosures = {}
    for run in MANIFESTS:
        material = MaterialRun(archive, run)
        if run == "level13":
            for home, ports in clock["frames"].items():
                material.station(int(home), ports)
            mutual = 0
            for left, slot, right, back, *votes in clock["links"]:
                service, _ = material.contact(left, slot, right, back)
                require(service[:2] == votes, f"{run}: clock enrollment at {left}/{slot}")
                mutual += all(votes)
            clocks = {"port_triples": len(clock["frames"]), "gateways": len(clock["links"]),
                      "mutual_enrollments": mutual}

        counts = Counter()
        board = "l13" if run == "level13" else "l202"
        for case in source["cases"]:
            if case["board"] != board:
                continue
            counts["fixtures"] += 1
            ports = [source["frames"][frame]["mouths"] for _, _, frame in case["cells"]]
            homes = [material.station(cell[0], mouths)
                     for cell, mouths in zip(case["cells"], ports, strict=True)]
            counts["port_triples"] += len(homes)
            for gate, expected in zip(case["gateways"], case["service"], strict=True):
                left, mouth, right, facing = gate
                slot, back = ports[left].index(mouth), ports[right].index(facing)
                service, flux = material.contact(homes[left], slot, homes[right], back)
                require(service == expected, f"{run}: enclosure appointment at {homes[left]}/{slot}")
                counts["gateways"] += 1
                counts["strict_contacts"] += service[3] >> 4 == 1
                counts["nonzero_primary_transfers"] += flux not in (0, -128)
        enclosures[run] = dict(counts)
    return {"release": RELEASE, "manifest_sha256": MANIFESTS, "level13_clock_wiring": clocks,
            "enclosure_wiring_and_primary_flux": enclosures}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, required=True, help="Electric release observations directory")
    print(json.dumps(compare(parser.parse_args().archive), indent=2))
