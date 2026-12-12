"""Check one named formation in each signed cut. No catalogue or array scan."""

from argparse import ArgumentParser
from contextlib import closing
import gzip
from hashlib import sha256
import json
from pathlib import Path
import sqlite3
import struct

from cryptography.hazmat.primitives.asymmetric.ed25519 import Ed25519PublicKey

HERE = Path(__file__).resolve().parent
SOURCE = json.loads((HERE.parent / "readings.json").read_text())["source"]
RELEASE = "20261203-electric-seams-v1"
# Collider docs/LSS/discovery-source.js, public discovery key and reviewed catalogues.
KEY = Ed25519PublicKey.from_public_bytes(
    bytes.fromhex("c9f7d5fb871e0321a733c506cce96db2e141b76dc46e6e98a62dd48b0c8ccd0c")
)
PINS = {
    2582: "a1d774e48009f0b482e68a0f41ce484739d2eea4f1112053b057f60875ae34c9",
    3000: "9e8a82ece3dbd36c3c78ba804bfacc3c19dec5c527f6d13ea27c84a27d78a676",
    7904: "288263d7ac90aeccaa828def34a8ed7deef9c4886a909f983947e0ce71854f86",
}
A, B, C = 1569405423, 1569405422, 1569405421


def check(ok, what):
    if not ok:
        raise ValueError(what)


def checked(path, digest):
    raw = path.read_bytes()
    check(sha256(raw).hexdigest() == digest, path)
    return raw


def cut(archive, ldc, radius):
    name = f"level202-r{radius}"
    folder = archive / "audits" / (name + "-defect-catalogue")
    raw = (folder / "discovery.json").read_bytes()
    KEY.verify((folder / "discovery.ed25519").read_bytes(), raw)
    index = json.loads(raw)
    digest = index["native_manifest_sha256"]
    run = json.loads(checked(archive / name / "manifest.json", digest))
    cat = json.loads(checked(folder / "catalogue/catalogue.json", PINS[radius]))
    for doc in (index, run, cat):
        check(
            doc["run"] == name and doc["release"] == SOURCE["release"] == RELEASE,
            "different run",
        )
    check(
        index["products"]["catalogue"]["sha256"] == PINS[radius]
        and cat["source_hashes"]["registry_sha256"] == digest
        and run["seed"] == 2026120202,
        "source",
    )
    (board,) = cat["meta"]["boards"]
    base = board["address_base"]
    # For a one-seam footprint this is the minimum directed strict gateway.
    component = radius * 10**10 + 3 * B + SOURCE["gates"][0]["slots"][1]
    (part,) = [p for p in cat["parts"] if p["first"] <= component <= p["last"]]
    data = gzip.decompress(
        checked(folder / "catalogue" / part["file"], part["compressed_sha256"])
    )
    check(sha256(data).hexdigest() == part["sha256"], "expanded database")
    with closing(sqlite3.connect(":memory:")) as db:
        db.deserialize(data)
        db.row_factory = sqlite3.Row

        def rows(table):
            return [
                dict(x)
                for x in db.execute(
                    "SELECT * FROM " + table + " WHERE component_id=?", (component,)
                )
            ]

        (footprint,) = rows("footprints")
        (seam,) = rows("seams")
        (booking,) = rows("seam_dispositions")
        check(not rows("deliveries") and not rows("transport"), "unexpected delivery")
    check(
        (
            footprint["shape"],
            footprint["edges"],
            footprint["readout_group"],
            footprint["third_receipts"],
            footprint["lower_z"],
            footprint["upper_z"],
        )
        == ("single_seam_dipole", 1, "no_third_receipt", 0, 0, 0),
        "footprint",
    )
    check(
        (
            booking["source_offset"],
            booking["partner_offset"],
            booking["disposition"],
            booking["receiver_offset"],
        )
        == (B, A, "no_terminal_acquisition", None),
        "terminal",
    )
    indices = {B: seam["first_row"], A: seam["second_row"]}

    def row(i):
        check(0 <= i < run["owners"], "row outside run")

        def read(file, fmt):
            path = name + "/material/" + file
            spec = run["files"][path]
            width = struct.calcsize(fmt)
            check(
                spec["sha256"] == cat["source_hashes"]["files"][file]
                and spec["bytes"]
                == (archive / path).stat().st_size
                == run["owners"] * width,
                file,
            )
            with (archive / path).open("rb") as f:
                f.seek(i * width)
                return struct.unpack(fmt, f.read(width))

        check(read("core-mask.u8", "B") == (1,), "outside reporting core")
        return dict(
            key=read("keys.u64", "<Q")[0],
            peers=read("neighbors.u32", "<3I"),
            reverse=read("reverse.u8", "3B"),
            ports=read("ports.u8", "3B"),
            words=read("rows.u8", "48B"),
            electric=read("electric.i8", "8b"),
        )

    owners = {k: row(i) for k, i in indices.items()}
    indices[C] = owners[A]["peers"][SOURCE["gates"][1]["slots"][0]]
    owners[C] = row(indices[C])
    for offset, o in owners.items():
        check(
            o["key"] == offset
            and o["electric"][3:5] == (-128, -128)
            and o["electric"][7] == -128
            and o["words"][35:40] == (255,) * 5,
            "unexpected booking",
        )
    for gate, peer in zip(SOURCE["gates"], (B, C), strict=True):
        check(gate["edge"] == [A, peer], "camera identity")
        for n, (here, there) in enumerate(((A, peer), (peer, A))):
            o = owners[here]
            s, t = gate["slots"][n], gate["slots"][1 - n]
            check(
                (
                    o["peers"][s],
                    o["reverse"][s],
                    o["ports"][s],
                    o["words"][4 + s],
                    struct.unpack_from("<H", bytes(o["words"]), 8 + 2 * s)[0],
                )
                == (
                    indices[there],
                    t,
                    gate["ports"][n],
                    gate["receipts"][n],
                    gate["rank"],
                ),
                "gate",
            )
            check(o["electric"][s] == -owners[there]["electric"][t], "facing copies")
    check(
        owners[C]["words"][:2] == (0, 0) and owners[C]["electric"][1] == 0,
        "quiet neighbour",
    )
    for prefix, k in [("first", B), ("second", A)]:
        o = owners[k]
        w, e = o["words"], o["electric"]
        check(
            w[1:4] == (1, 2, 1) and seam["formation_rank"] == 8 and e[1] == e[6] - e[5],
            "strict",
        )
        for suffix, value in dict(
            offset=k,
            slot=1,
            mouth=o["ports"][1],
            gateway_byte=w[5],
            primary_flux_thirds=e[1],
            initial_charge_thirds=e[5],
            settled_charge_thirds=e[6],
            terminal_status=w[22],
        ).items():
            check(seam[prefix + "_" + suffix] == value, suffix)
    check(
        (owners[B]["electric"][1], owners[A]["electric"][1]) == (-3, 3),
        "primary transfers",
    )
    # This published summary concerns OTHER footprints with booked Z comparisons.
    summary = (
        ldc / f"docs/LSS/data/excitations/{name}-electric-weak.json"
    ).read_bytes()
    survey = json.loads(summary)
    check(
        survey["catalogue_sha256"] == PINS[radius]
        and survey["run_manifest_sha256"] == digest,
        "survey",
    )
    (group,) = [
        x
        for x in survey["first_primary_flux_and_settled_charge_thirds"]
        if x["signature"] == [owners[B]["electric"][1], owners[B]["electric"][6]]
    ]
    return dict(
        run=name,
        run_manifest_sha256=digest,
        catalogue_sha256=PINS[radius],
        discovery_sha256=sha256(raw).hexdigest(),
        shard=part,
        component_id=component,
        url=f"https://ldc.floatingpragma.ai/catalogue.html?run={name}&id={component}",
        address_base=base,
        rows=indices,
        native=owners,
        seam=seam,
        booking=booking,
        disposition=footprint["readout_group"],
        other_z_deliveries=group,
        comparison_sha256=sha256(summary).hexdigest(),
    )


if __name__ == "__main__":
    p = ArgumentParser()
    p.add_argument("archive", type=Path)
    p.add_argument(
        "--ldc", type=Path, default=HERE.parents[7] / "large-defect-collider"
    )
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    cuts = [cut(args.archive, args.ldc, r) for r in PINS]
    check(len({x["address_base"] for x in cuts}) == 1, "different address base")
    for k in (A, B, C):
        for key in ("key", "reverse", "ports", "words", "electric"):
            check(
                len({x["native"][k][key] for x in cuts}) == 1, "different nested record"
            )
    data = (
        json.dumps(dict(release=RELEASE, gates=SOURCE["gates"], cuts=cuts), indent=2)
        + "\n"
    )
    file = HERE / "records.json"
    if args.write:
        file.write_text(data)
    else:
        check(data == file.read_text(), "changed receipt")
    for x in cuts:
        print(x["component_id"], x["rows"], x["disposition"])
