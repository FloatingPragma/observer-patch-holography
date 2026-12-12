"""Check the signed cross-cut graph evidence and compare observer 0's journals."""

import argparse
from contextlib import ExitStack
from hashlib import sha256
from io import BytesIO
import json
from zipfile import ZipFile

import numpy as np
from cryptography.hazmat.primitives.serialization import load_pem_public_key

from check import ARCHIVE, HERE, PIN, RELEASE, RS, digest
from register import RUNS, database, metadata


def check(test, message):
    if not test:
        raise ValueError(message)


def read(ref, checksum):
    raw = (ARCHIVE / ref).read_bytes()
    check(sha256(raw).hexdigest() == checksum, f"Digest mismatch for {ref}")
    return raw


def journal_chunks(raw, size):
    # Keep the three native columns aligned without expanding the entire journal in RAM.
    with ExitStack() as stack:
        archive = stack.enter_context(ZipFile(BytesIO(raw)))
        files = []
        for name, kind in (
            ("offset_delta", "<u8"),
            ("version_delta", "<i4"),
            ("port_and_load", "u1"),
        ):
            f = stack.enter_context(archive.open(name + ".npy"))
            check(
                np.lib.format.read_magic(f) == (1, 0),
                "Unexpected journal column format",
            )
            shape, _, dtype = np.lib.format.read_array_header_1_0(f)
            check(shape == (size,) and dtype == np.dtype(kind), "Wrong journal layout")
            files.append((f, dtype))
        offset = version = 0
        for first in range(0, size, 2**18):
            n = min(2**18, size - first)
            delta, step, tag = [
                np.frombuffer(f.read(n * dt.itemsize), dtype=dt, count=n)
                for f, dt in files
            ]
            ids = np.cumsum(delta, dtype=np.uint64) + offset
            versions = np.cumsum(step, dtype=np.int64) + version
            check(
                ids[0] > offset and np.all(ids[1:] > ids[:-1]),
                "Repeated or disordered origin",
            )
            check(np.all((tag // 4 <= 3) & (tag % 4 <= 2)), "Unexpected port or load")
            offset, version = int(ids[-1]), int(versions[-1])
            yield ids, versions, tag
        check(all(not f.read(1) for f, _ in files), "Trailing journal bytes")


def compare_prefix(small, big, depth, center):
    prior = iter(journal_chunks(*small))
    old = next(prior, None)
    matched = start = 0
    home = []
    for block in journal_chunks(*big):
        select = block[1] <= depth
        home.extend(block[0][block[1] == 0].tolist())
        cols = [col[select] for col in block]
        at = 0
        while at < len(cols[0]):
            check(old is not None, "Extra origin on retained prefix")
            n = min(len(cols[0]) - at, len(old[0]) - start)
            for x, y in zip(old, cols, strict=True):
                check(
                    np.array_equal(x[start : start + n], y[at : at + n]),
                    "Origin, version, port or load changed",
                )
            matched += n
            start += n
            at += n
            if start == len(old[0]):
                old = next(prior, None)
                start = 0
    check(
        home == [center] and old is None and matched == small[1],
        "Home or prefix coverage mismatch",
    )
    return matched


def audit():
    raw = (ARCHIVE / "audits.json").read_bytes()
    key = load_pem_public_key(read("audits/public-key.pem", PIN))
    key.verify((ARCHIVE / "audits.ed25519").read_bytes(), raw)
    index = json.loads(raw)
    check(index["release"] == RELEASE, "Unrelated release")
    reader = digest(RS / "cloud/verify_slice_graph.py")

    def evidence(name):
        rec = json.loads(read(name, index["files"][name]["sha256"]))
        check(
            rec["reader_sha256"] == reader and rec["release"] == RELEASE,
            "Different graph test",
        )
        return rec

    result = dict(
        release=RELEASE,
        signed_audits_sha256=sha256(raw).hexdigest(),
        graph_reader_sha256=reader,
        runs={},
        pairs={},
    )
    previous = None
    for run in RUNS:
        checksum = index["verified_manifests_sha256"][run]
        meta = json.loads(read(run + "/manifest.json", checksum))
        check(meta["run"] == run and meta["release"] == RELEASE, "Unrelated manifest")
        graph = evidence(index["complete_level202_graphs"][run])
        inputs = graph["native_inputs_sha256"]
        for name, value in inputs.items():
            check(
                meta["files"][run + "/material/" + name]["sha256"] == value,
                "Different graph input",
            )
        geom = json.loads(
            read(run + "/material/geometry.json", inputs["geometry.json"])
        )
        elec = json.loads(
            read(
                run + "/material/electric-summary.json", inputs["electric-summary.json"]
            )
        )
        scope = dict(
            seed=meta["seed"],
            shot=elec["shot"],
            address_base=geom["address_base"],
            observer_0=geom["center"],
            electric_reference=elec["reference"],
        )
        check(
            result.setdefault("scope", scope) == scope,
            "Different observer, preparation or chart",
        )
        center = int(scope["observer_0"]) - int(scope["address_base"])
        counts = graph["counts"]
        check(
            counts["reporting_owners"] == meta["reporting_owners"]
            and counts["buffered_owners"] == meta["owners"],
            "Graph size mismatch",
        )
        jhash = meta["files"][meta["journal"]]["sha256"]
        journal = (read(meta["journal"], jhash), meta["origin_count"])
        # The independent reverse walk accounts for every reporting formed
        # owner exactly once in either the complete or the additional table.
        info, cat, folder = metadata(run)
        discovery = json.loads((folder.parent / "discovery.json").read_bytes())
        ref = discovery["products"]["independent_audit"]
        coverage = json.loads(read(ref["path"], ref["sha256"]))
        check(
            info["manifest_sha256"] == checksum == coverage["registry_sha256"]
            and coverage["catalogue_sha256"] == info["catalogue_sha256"]
            and coverage["all_core_formed_owners_accounted"],
            "Unbound coverage audit",
        )
        with database(folder, cat["unmapped"]) as db:
            boundary = {
                r[0]
                for r in db.execute("SELECT station_offset FROM unlinked_formed_halves")
            }
        check(
            len(boundary) == coverage["counts"]["unmapped_owners"],
            "Duplicate boundary owner",
        )
        result["runs"][run] = dict(
            catalogue_sha256=info["catalogue_sha256"],
            coverage_sha256=ref["sha256"],
            boundary_owners=len(boundary),
            manifest_sha256=checksum,
            journal_sha256=jhash,
            origins=journal[1],
            certified_version=meta["last_exact_version"],
            closure_certified=meta["closure_certified"],
            face_field_ticks=meta.get("face_field_ticks"),
            reporting_owners=meta["reporting_owners"],
            buffered_owners=meta["owners"],
            exterior_stubs=counts["exterior_halo_stubs"],
        )
        if previous:
            name, prior, prior_inputs, prior_boundary = previous
            pair = name + "-to-" + run
            overlap = evidence(index["nested_level202_comparisons"][pair])
            check(
                overlap["earlier_inputs_sha256"] == prior_inputs
                and overlap["larger_inputs_sha256"] == inputs,
                "Overlap tested on different inputs",
            )
            old = result["runs"][name]
            record = overlap["comparisons"]
            check(
                record["matched_reporting_material_and_electric_rows"]
                == old["reporting_owners"]
                and record["matched_addresses_and_slot_triples"]
                == old["buffered_owners"]
                and record["earlier_outer_stubs_resolved"] == old["exterior_stubs"],
                "Incomplete graph overlap",
            )
            matched = compare_prefix(prior, journal, old["certified_version"], center)
            # All prior reporting rows persist. Removing the intersection
            # leaves exactly those owners that moved into complete footprints.
            result["pairs"][pair] = dict(
                signed_graph_comparison=record,
                compared_journal_origins=matched,
                boundary_owners_in_complete_footprints=len(prior_boundary - boundary),
                boundary_owners_remaining_additional=len(prior_boundary & boundary),
            )
        previous = (run, journal, inputs, boundary)
        print(run, "checked", flush=True)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    data = json.dumps(audit(), indent=2) + "\n"
    output = HERE / "cut_scope.json"
    if args.verify:
        check(output.read_text() == data, "Different scope receipt")
    else:
        output.write_text(data)
