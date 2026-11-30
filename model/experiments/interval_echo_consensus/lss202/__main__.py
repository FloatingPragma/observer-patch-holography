"""Generate or range-read an Interval Echo level-202 strict repair archive."""

import argparse
import json
from math import prod
from pathlib import Path
import zipfile

import numpy as np

from model.experiments.mamenas_visser_formation.lss202_records import (
    array_offset, open_source, read_bytes,
)

from . import SCHEMA, execute


class Archive:
    def __init__(self, stream):
        self.stream = stream
        with zipfile.ZipFile(stream) as archive:
            with archive.open("metadata.npy") as member:
                self.meta = json.loads(np.load(member, allow_pickle=False).tobytes())
            if self.meta["schema"] != SCHEMA:
                raise ValueError("Expected an Interval Echo strict level-202 archive")
            n, w = self.meta["core_owners"], self.meta["suffix_width"]
            self.fields = {}
            for name, dims, kind in (
                ("owner_suffixes", (w,), "|u1"), ("initial_masks", (), "<u2"),
                ("rounds", (12,), "<u2"), ("partners", (12,), "|u1"),
                ("gateway_suffixes", (3, w), "|u1"), ("gateway_ports", (3,), "|u1"),
                ("gateway_initial", (3,), "|u1"),
            ):
                offset = array_offset(stream, archive.getinfo(f"{name}.npy"), (n, *dims), kind)
                dtype = np.dtype(kind)
                self.fields[name] = offset, prod(dims) * dtype.itemsize, dtype, dims
        self.base = int(self.meta["address_base"])

    def field(self, name, row):
        start, count, dtype, shape = self.fields[name]
        return np.frombuffer(read_bytes(self.stream, start + row * count, count), dtype).reshape(shape)

    def owner_row(self, owner):
        left, right = 0, self.meta["core_owners"]
        while left < right:
            middle = (left + right) // 2
            read = self.base + int.from_bytes(self.field("owner_suffixes", middle), "big")
            if read == owner:
                return middle
            if read < owner:
                left = middle + 1
            else:
                right = middle
        raise ValueError("Owner is outside the reported core")

    def query(self, owner, cutoffs):
        if any(not 0 <= step <= self.meta["sweeps"] for step in cutoffs):
            raise ValueError("Sweep is outside the recorded history")
        i = self.owner_row(owner)
        return decode(self.meta, owner, {key: self.field(key, i) for key in self.fields if key != "owner_suffixes"}, cutoffs)


def decode(meta, owner, row, cutoffs):
    base = int(meta["address_base"])
    mask = int(row["initial_masks"])
    initial = [2 * ((mask >> p) & 1) for p in range(12)]
    links = {
        int(port) & 15: {"peer_owner": str(base + int.from_bytes(peer, "big")),
                         "peer_port": int(port) >> 4, "peer_initial_load": 2 * int(load)}
        for port, peer, load in zip(row["gateway_ports"], row["gateway_suffixes"], row["gateway_initial"], strict=True)
    }
    all_repairs = []
    for port, (epoch, partner) in enumerate(zip(row["rounds"].tolist(), row["partners"].tolist(), strict=True)):
        if not epoch or partner < port:
            continue
        peer = links[port] if partner == 12 else {"peer_owner": str(owner), "peer_port": partner}
        all_repairs.append({"sweep": epoch, "port": port, "peer_owner": peer["peer_owner"],
                            "peer_port": peer["peer_port"], "signed_contrast": 2 * (initial[port] - 1)})
    all_repairs.sort(key=lambda event: (event["sweep"], event["port"]))
    cuts = [
        {"sweep": step, "loads": [1 if 0 < t <= step else initial[p] for p, t in enumerate(row["rounds"])],
         "repairs_in_sweep": [event for event in all_repairs if event["sweep"] == step]}
        for step in cutoffs
    ]
    return {"schema": SCHEMA, "owner": str(owner), "initial_loads": initial,
            "external_links": links, "repairs": all_repairs, "cuts": cuts}


def put_json(path, value):
    path.write_text(json.dumps(value, indent=2) + "\n")


def generate(args):
    arrays, receipt = execute(args.topology, args.output, radius=args.radius, cutoff=args.sweeps,
                              expected_topology=args.expected_topology)
    if args.expected_owners is not None and receipt["core_owners"] != args.expected_owners:
        raise ValueError("Reported owner count differs from the fixed run specification")
    receipt["source_revision"] = args.source_revision
    encoded = np.frombuffer(json.dumps(receipt, sort_keys=True).encode("utf-8"), dtype=np.uint8)
    record_file = args.output / "full.records.npz"
    np.savez(record_file, metadata=encoded, **arrays)
    with record_file.open("rb") as stream:
        center = Archive(stream).query(int(receipt["center"]), range(args.sweeps + 1))
    put_json(args.output / "center.records.json", center)
    receipt["archive_bytes"] = record_file.stat().st_size
    put_json(args.output / "full.run.json", receipt)
    print(json.dumps(receipt, sort_keys=True), flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    run = commands.add_parser("run")
    run.add_argument("topology", type=Path)
    run.add_argument("output", type=Path)
    run.add_argument("--radius", type=int, required=True)
    run.add_argument("--sweeps", type=int, default=1000)
    run.add_argument("--expected-topology")
    run.add_argument("--expected-owners", type=int)
    run.add_argument("--source-revision")
    query = commands.add_parser("query")
    query.add_argument("archive")
    query.add_argument("--owner", type=int)
    query.add_argument("--sweep", action="append", type=int)
    args = parser.parse_args()
    if args.command == "run":
        generate(args)
    else:
        with open_source(args.archive) as stream:
            archive = Archive(stream)
            owner = args.owner if args.owner is not None else int(archive.meta["center"])
            print(json.dumps(archive.query(owner, args.sweep or [archive.meta["sweeps"]]), indent=2))


if __name__ == "__main__":
    main()
