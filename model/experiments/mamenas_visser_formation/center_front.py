"""Check first-sweep gateway readouts at the certified level-202 center."""

import argparse
import json
from math import comb
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as mv

from .center_clock import decode
from .dynamic_slice import EXTERNAL, READER, SHOTS, X, Y, rotation, wide_draws
from .lss202_geometry.topology import Topology
from .lss202_records import RecordArchive


HERE = Path(__file__).resolve().parent
RECEIPT = HERE / "center_front.json"


def first_internal(banks, word):
    sectors = np.array([(int(word) >> i) & 1 for i in range(12)])
    stocks = np.where(sectors[:, None], Y, X).astype(complex)
    for (p, q), mask in zip(mv.LABELLING, banks[:30], strict=True):
        turn = rotation(p, q, int(mask).bit_count())
        stocks[p], stocks[q] = turn @ stocks[p], turn @ stocks[q]
    return stocks, sectors


def run(records, topology):
    center = decode(records, topology)
    top = Topology.load(topology)
    owners = top.owners
    home = owners.index(int(center["owner"]))
    draw = wide_draws(202)
    output = []
    with records.open("rb") as stream:
        archive = RecordArchive(stream)
        home_row = archive.owner_row(owners[home])
        banks = archive.map_array("sign_banks")[0]
        words = archive.map_array("words")
        detector_words = archive.map_array("click_words")[0, home_row]
        stocks, sectors = first_internal(banks[home_row], words[home_row])
        uniforms = draw(0, READER, 0, (owners[home],), 24).reshape(2, 12)
        for slot, port in enumerate(top.ports[home]):
            port = int(port)
            peer = int(top.neighbors[home, slot])
            back = int(top.reverse_slots[home, slot])
            other_port = int(top.ports[peer, back])
            peer_row = archive.owner_row(owners[peer])
            other, other_sectors = first_internal(banks[peer_row], words[peer_row])
            if home < peer:
                a, b, first, first_slot = port, other_port, home, slot
            else:
                a, b, first, first_slot = other_port, port, peer, back
            bank = int(banks[home_row, 30 + slot])
            assert bank == int(banks[peer_row, 30 + back])
            negative = (1 - abs(np.vdot(stocks[port], other[other_port]))**2) / 2
            negative = float(np.clip(negative, 0, 1))
            drawn = draw(0, EXTERNAL, first_slot, (owners[first],), SHOTS).ravel() < negative
            assert sum(int(bit) << i for i, bit in enumerate(drawn)) == bank

            def click(n):
                received = rotation(a, b, n) @ stocks[port]
                return float(np.clip(1 - abs(received[3*sectors[port]])**2, 0, 1))

            current = click(bank.bit_count())
            archived = [(int(word) >> port) & 1 for word in detector_words]
            assert (uniforms[:, port] < current).astype(int).tolist() == archived
            # Fix the receiver's reconstructed pre-gateway stock. A remote
            # pure stock equal to that ray gives p-=0 and an orthogonal ray
            # in the same triplet gives p-=1/2.
            orthogonal = sum(comb(SHOTS, n)*click(n) for n in range(SHOTS + 1)) / 2**SHOTS
            output.append({
                "center_port": port,
                "peer_port": other_port,
                "center_sector": int(sectors[port]),
                "peer_sector": int(other_sectors[other_port]),
                "negative_shots": bank.bit_count(),
                "archived_station_clicks": archived,
                "archived_stock_negative_probability": round(negative, 12),
                "archived_pre_turn_click_probability": round(click(0), 12),
                "archived_post_turn_click_probability": round(current, 12),
                "conditional_source_control_click_probability": {
                    "same_ray": round(click(0), 12),
                    "orthogonal_ray": round(orthogonal, 12),
                },
            })
    return {
        "owner": center["owner"],
        "source_array_hashes": center["source_array_hashes"],
        "topology_digest": center["topology_digest"],
        "sweep": 1,
        "center_clock_reference_visits": center["clock_port_reference_visits_by_sweep"][0],
        "readout": "registered polarization meter after the gateway pass",
        "source_control": "calculated probability for two local sender preparations before the gateway",
        "gateways": output,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("records", type=Path)
    parser.add_argument("topology", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    encoded = json.dumps(run(args.records, args.topology), indent=2, allow_nan=False) + "\n"
    if args.write:
        RECEIPT.write_text(encoded)
    elif encoded != RECEIPT.read_text():
        raise SystemExit("Center first-sweep calibration differs from the receipt")
    print(encoded, end="")


if __name__ == "__main__":
    main()
