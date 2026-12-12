"""Select ordered product/receiver pairs first. Open the two electric records afterwards."""

from argparse import ArgumentParser
from contextlib import ExitStack, closing
import gzip
from hashlib import sha256
from importlib.util import module_from_spec, spec_from_file_location
import json
from pathlib import Path
import sqlite3
import struct

from cryptography.hazmat.primitives.asymmetric.ed25519 import Ed25519PublicKey

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[2]
RUN = "level202-r7904"
RELEASE = "20261203-electric-seams-v1"
MANIFEST = "c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac"
# Public key and reviewed index from Collider docs/LSS/discovery-source.js.
KEY = Ed25519PublicKey.from_public_bytes(
    bytes.fromhex("c9f7d5fb871e0321a733c506cce96db2e141b76dc46e6e98a62dd48b0c8ccd0c")
)
CATALOGUE = "288263d7ac90aeccaa828def34a8ed7deef9c4886a909f983947e0ce71854f86"
spec = spec_from_file_location(
    "stock_reader", HERE.parents[1] / "row_12/closed_components/measure.py"
)
stock = module_from_spec(spec)
spec.loader.exec_module(stock)


def check(ok, reason):
    if not ok:
        raise ValueError(reason)


def checked(file, digest):
    data = file.read_bytes()
    check(sha256(data).hexdigest() == digest, file.name)
    return data


def weak(seed, shot, a, b):
    """Reproduce electric_run.cpp::draw before any charge lookup."""
    ticket = sha256(
        b"reciprocal-seam-electric\0"
        + struct.pack("<4Q", seed, shot, min(a, b), max(a, b))
    ).digest()[0]
    return 4 if (ticket & 1) ^ (a > b) else 5


def select(db, read, seed, shot):
    # Never project electric, terminal-axis or sign columns into the selection.
    query = """SELECT component_id,source_offset,partner_offset,receiver_offset,
        source_row,partner_row,receiver_row,formation_rank,source_seam_slot,
        source_route_slot,receiver_slot FROM deliveries
        ORDER BY component_id,source_row,receiver_row"""
    pairs, selected, skipped, seen = set(), [], 0, 0
    for row in db.execute(query):
        seen += 1
        ident, a, b, c, i, j, k, rank, s, t, u = row
        r = read("rows.u8", k)
        if r[0] != r[1] or r[2] == 2:
            skipped += 1
            continue
        check(read("keys.u64", k) == (c,) and r[0] in (0, 1, 2), "receiver")
        product = weak(seed, shot, a, b)
        receiver = stock.sharp_basis(r[0], c, seed, shot)
        if (product, receiver) in pairs:
            continue
        pairs.add((product, receiver))
        x, y = read("rows.u8", i), read("rows.u8", j)
        v = read("reverse.u8", i)[s]
        check(
            len({i, j, k}) == 3
            and [read("keys.u64", p)[0] for p in (i, j, k)] == [a, b, c]
            and all(read("core-mask.u8", p) == (1,) for p in (i, j, k)),
            "reporting owners",
        )
        for p, slot, q, other in [
            (i, s, j, v),
            (j, v, i, s),
            (i, t, k, u),
            (k, u, i, t),
        ]:
            check(
                read("neighbors.u32", p)[slot] == q
                and read("reverse.u8", p)[slot] == other
                and read("rows.u8", p)[7] & (1 << slot),
                "reciprocal enrollment",
            )
        check(
            sorted([x[0], y[0]]) == [0, 2]
            and x[1:4] == (1, 2, s)
            and y[1:4] == (1, 2, v)
            and x[4 + s] == 16 + x[0] + 4 * y[0]
            and y[4 + v] == 16 + y[0] + 4 * x[0]
            and x[8 + 2 * s] + 256 * x[9 + 2 * s]
            == rank
            == y[8 + 2 * v] + 256 * y[9 + 2 * v],
            "strict birth",
        )
        check(
            x[22:24] == (1, t)
            and x[4 + t] >> 4 == r[4 + u] >> 4 == 0
            and r[37 + u] == 16 + 2 * (x[35] & 1) + (x[36] & 1),
            "third booking",
        )
        selected.append(
            dict(
                id=ident,
                product=product,
                receiver=receiver,
                source_offset=a,
                partner_offset=b,
                receiver_offset=c,
                rows=[i, j, k],
                slots=[s, v, t, u],
                rank=rank,
                source_load=x[0],
                receiver_load=r[0],
                ordinal=seen,
            )
        )
        if len(pairs) == 14:
            break
    return selected, dict(
        inspected=seen,
        changed_receiver=skipped,
        missing=[[p, r] for p in (4, 5) for r in range(7) if (p, r) not in pairs],
    )


def observe(db, chosen, electric):
    for item in chosen:
        i, j, k = item["rows"]
        s, v, t, u = item["slots"]
        a, b, c = electric(i), electric(j), electric(k)
        check(
            a[s] == -b[v] and a[s] == a[6] - a[5] and b[v] == b[6] - b[5],
            "birth copies",
        )
        forward = [a[t], a[3], a[4]]
        reverse = [c[u], c[3], c[4]]
        step = forward[1] - forward[0]
        check(
            a[7] == t
            and c[7] == u
            and -128 not in forward + reverse
            and forward == [-x for x in reverse]
            and a[t] == a[4]
            and c[u] == c[4]
            and c[5] == c[6]
            and step == c[6] - a[6],
            "exchange and inverse",
        )
        (record,) = db.execute(
            """SELECT booked_primary_thirds,booked_outward_thirds,
            booked_returned_thirds,receiver_outward_thirds,receiver_returned_thirds
            FROM deliveries WHERE component_id=? AND source_row=? AND receiver_row=?""",
            (item["id"], i, k),
        )
        check(list(record) == forward + reverse[1:], "catalogue exchange")
        (birth,) = db.execute(
            """SELECT first_primary_flux_thirds,second_primary_flux_thirds
            FROM seams WHERE component_id=? AND first_row=? AND second_row=?""",
            (item["id"], i, j),
        )
        check(birth == (a[s], b[v]), "catalogue primary")
        item.update(
            step=step, source_copy=forward, receiver_copy=reverse, birth=[a[s], b[v]]
        )


def acquire(archive):
    folder = archive / "audits" / f"{RUN}-defect-catalogue"
    raw = (folder / "discovery.json").read_bytes()
    KEY.verify((folder / "discovery.ed25519").read_bytes(), raw)
    index = json.loads(raw)
    check(
        index["products"]["catalogue"]["sha256"] == CATALOGUE
        and index["native_manifest_sha256"] == MANIFEST,
        "signed register",
    )
    cat = json.loads(checked(folder / "catalogue/catalogue.json", CATALOGUE))
    run = json.loads(checked(archive / RUN / "manifest.json", MANIFEST))
    check(
        cat["source_hashes"]["registry_sha256"] == MANIFEST
        and all(d["run"] == RUN and d["release"] == RELEASE for d in (index, cat, run)),
        "run",
    )
    summary_hash = run["files"][RUN + "/material/electric-summary.json"]["sha256"]
    summary = json.loads(
        checked(archive / RUN / "material/electric-summary.json", summary_hash)
    )
    seed, shot = summary["seed"], summary["shot"]
    producer = sha256((LAW / "coupled/electric_run.cpp").read_bytes()).hexdigest()
    check(
        producer == summary["producer_sha256"] == run["electric_kernel_sha256"]
        and summary["electric_sha256"] == run["electric_sha256"]
        and summary["release"] == RELEASE
        and seed == run["seed"] == 2026120202
        and shot == 0,
        "producer, seed or shot",
    )
    result = dict(
        run=RUN,
        release=RELEASE,
        seed=seed,
        shot=shot,
        manifest_sha256=MANIFEST,
        catalogue_sha256=CATALOGUE,
        discovery_sha256=sha256(raw).hexdigest(),
        summary_sha256=summary_hash,
        producer_sha256=producer,
        electric_sha256=run["electric_sha256"],
        shards={},
    )
    with ExitStack() as stack:

        def open_table(name, fmt):
            path = RUN + "/material/" + name
            meta = run["files"][path]
            size = struct.calcsize(fmt)
            check(
                (archive / path).stat().st_size == meta["bytes"] == run["owners"] * size
                and meta["sha256"] == cat["source_hashes"]["files"][name],
                name,
            )
            f = stack.enter_context((archive / path).open("rb", buffering=0))

            def read(i):
                check(0 <= i < run["owners"], "row outside run")
                f.seek(i * size)
                return struct.unpack(fmt, f.read(size))

            return read

        material = {
            name: open_table(name, fmt)
            for name, fmt in [
                ("rows.u8", "48B"),
                ("keys.u64", "<Q"),
                ("neighbors.u32", "<3I"),
                ("reverse.u8", "3B"),
                ("core-mask.u8", "B"),
            ]
        }
        panels = {}
        for label, part in [("panel", cat["parts"][0]), ("held", cat["parts"][-1])]:
            compressed = checked(
                folder / "catalogue" / part["file"], part["compressed_sha256"]
            )
            data = gzip.decompress(compressed)
            check(sha256(data).hexdigest() == part["sha256"], "detail shard")
            db = stack.enter_context(closing(sqlite3.connect(":memory:")))
            db.deserialize(data)
            chosen, scope = select(db, lambda name, i: material[name](i), seed, shot)
            panels[label] = db, chosen
            result["shards"][label] = {**part, **scope}
        # The selections from both shards are now fixed.
        electric = open_table("electric.i8", "8b")
        for label, (db, chosen) in panels.items():
            observe(db, chosen, electric)
            result[label] = chosen
    return result


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("archive", type=Path)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    result = acquire(args.archive)
    file = HERE / "panel.json"
    data = json.dumps(result, separators=(",", ":")) + "\n"
    if args.write:
        file.write_text(data)
    else:
        check(file.read_text() == data, "changed acquisition")
    for name in ("panel", "held"):
        print(
            name,
            len(result[name]),
            "missing",
            result["shards"][name]["missing"],
            "inspected",
            result["shards"][name]["inspected"],
        )
