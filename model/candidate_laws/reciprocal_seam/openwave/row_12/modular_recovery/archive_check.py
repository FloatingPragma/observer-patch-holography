"""Bounded reread of both sides of 598 archived Level 202 gates and of both transfer paths."""

from argparse import ArgumentParser
from collections import Counter, defaultdict
from contextlib import ExitStack
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
import struct

from ..closed_components.measure import require, sharp_basis

HERE = Path(__file__).resolve().parent


def best_error(keys, labels):
    """Minimize empirical errors over every deterministic predictor on THIS finite reference."""
    cells = defaultdict(Counter)
    for key, value in zip(keys, labels, strict=True):
        cells[key][value] += 1
    wrong = sum(sum(c.values()) - max(c.values()) for c in cells.values())
    return {
        "distinct_records": len(cells),
        "minimum_wrong": wrong,
        "trials": len(labels),
        "empirical_error": str(Fraction(wrong, len(labels))),
    }


def check(folder):
    def read(path):
        return json.loads(path.read_bytes())

    gates = read(HERE.parent / "vacant_receiver/gates.json")
    charts = read(
        HERE.parent.parent / "row_02/charged_recoil_grating/closed-enrollment.json"
    )
    native = read(HERE / "transfers.json")
    manifest = read(folder / "manifest.json")
    mhash = sha256((folder / "manifest.json").read_bytes()).hexdigest()
    require(
        mhash
        == gates["manifest_sha256"]
        == charts["manifest_sha256"]
        == native["manifest_sha256"],
        "Run mismatch",
    )
    summary_path = folder / "material/electric-summary.json"
    expected = manifest["files"][manifest["run"] + "/material/electric-summary.json"][
        "sha256"
    ]
    require(
        sha256(summary_path.read_bytes()).hexdigest() == expected,
        "Changed sharp preparation",
    )
    shot = read(summary_path)["shot"]
    sizes = {
        "rows.u8": 48,
        "keys.u64": 8,
        "neighbors.u32": 12,
        "reverse.u8": 3,
        "electric.i8": 8,
        "core-mask.u8": 1,
    }
    with ExitStack() as stack:
        handles = {
            name: stack.enter_context((folder / "material" / name).open("rb"))
            for name in sizes
        }

        def at(name, index):
            require(0 <= index < manifest["owners"], "Index outside run")
            f = handles[name]
            f.seek(index * sizes[name])
            raw = f.read(sizes[name])
            require(len(raw) == sizes[name], "Outside material file")
            return raw

        def key(i):
            return int.from_bytes(at("keys.u64", i), "little")

        def receipt(a, s, b, t):
            require(
                struct.unpack("<3I", at("neighbors.u32", a))[s] == b
                and struct.unpack("<3I", at("neighbors.u32", b))[t] == a
                and at("reverse.u8", a)[s] == t
                and at("reverse.u8", b)[t] == s,
                "Reciprocal slots differ",
            )
            require(
                all(at("core-mask.u8", i)[0] for i in (a, b)), "Both ends must report"
            )
            x, y = at("rows.u8", a), at("rows.u8", b)
            require(x[7] & (1 << s) and y[7] & (1 << t), "One witness absent")
            rank = int.from_bytes(x[8 + 2 * s : 10 + 2 * s], "little")
            require(
                rank == int.from_bytes(y[8 + 2 * t : 10 + 2 * t], "little") > 0,
                "Rank differs",
            )
            return x, y, rank

        id_rows = {key(i): i for i in charts["participant_rows"]}
        enrolled = {
            (a, b): (s, t, rank, u, v, f)
            for a, b, s, t, rank, u, v, f in charts[
                "oriented_gates_owner_peer_slots_rank_receipts_flux"
            ]
        }
        checked_paths = []
        for chart in native["native_rings"]:
            for a, b in zip(chart["path"][:-1], chart["path"][1:], strict=True):
                s, t, rank, u, v, f = enrolled[a, b]
                A, B = id_rows[a], id_rows[b]
                for i, k, j, h, readout, other, flux in (
                    (A, s, B, t, u, v, f),
                    (B, t, A, s, v, u, -f),
                ):
                    left, right, r = receipt(i, k, j, h)
                    require(
                        (r, left[4 + k], right[4 + h]) == (rank, readout, other),
                        "Prior path receipt differs",
                    )
                    require(
                        struct.unpack("8b", at("electric.i8", i))[k] == flux,
                        "Wrong signed face",
                    )
            checked_paths.append(
                {"cut": chart["cut"], "verified_oriented_path_edges": 18}
            )
        result = {}
        for name in ("vacant_receiver", "held_singles"):
            labels, shared, facing, classes = [], [], [], Counter()
            for a, s, b, t, *saved in gates["banks"][name]:
                left, right, _ = receipt(a, s, b, t)
                require(
                    left[0] == left[1] and right[0] == right[1],
                    "Requires retained material",
                )
                near, far = (struct.unpack("8b", at("electric.i8", i)) for i in (a, b))
                require(
                    list((near[s], near[3], near[4], far[t], far[3], far[4])) == saved,
                    "Prior gate pulse disagrees",
                )
                require(
                    near[7] == s
                    and far[7] == t
                    and near[4] == near[s]
                    and far[4] == far[t],
                    "Booking or inverse differs",
                )
                target = near[3] - near[s]
                labels.append(target)
                shared.append(
                    (left[4 + s], right[4 + t])
                )  # two facing retained material openings only
                facing.append(
                    far[t] - far[3]
                )  # peer's electrode with reciprocal orientation
                if name == "vacant_receiver":
                    require((left[0], right[0]) == (0, 1), "Wrong vacancy orientation")
                    tag = sharp_basis(1, key(b), manifest["seed"], shot)
                    classes[
                        (
                            "colour" if tag <= 3 else "upper" if tag == 4 else "lower",
                            target,
                        )
                    ] += 1
            require(facing == labels, "Facing electric reconstruction differs")
            # Pairing a receiver with the next peer leaves both banks' marginal distributions exact.
            wrong_pair = facing[1:] + facing[:1]
            result[name] = {
                "full_facing_minimum_error": best_error(facing, labels),
                "material_openings_minimum_error": best_error(shared, labels),
                "blank_minimum_error": best_error([None] * len(labels), labels),
                "rotated_facing_errors": sum(
                    a != b for a, b in zip(wrong_pair, labels, strict=True)
                ),
                "raw_pulse_counts": dict(sorted(Counter(labels).items())),
                "material_opening_counts": {
                    " ".join(map(str, k)): n for k, n in sorted(Counter(shared).items())
                },
            }
            if classes:
                result[name][
                    "independent_sharp_preparation_and_raw_electrode_counts"
                ] = {f"{k}, {q}": n for (k, q), n in sorted(classes.items())}
    return {
        "manifest_sha256": mhash,
        "run": manifest["run"],
        "file_sha256_from_manifest": {
            name: manifest["files"][manifest["run"] + "/material/" + name]["sha256"]
            for name in sizes
        },
        "bounded_reread_paths": checked_paths,
        "archive_gate_reconstruction": result,
    }


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument(
        "--archive", type=Path, required=True, help="mounted level202-r7904 directory"
    )
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    reading = check(args.archive)
    path = HERE / "archived.json"
    # JSON object keys are always strings in the deposited representation.
    reading = json.loads(json.dumps(reading))
    if args.write:
        path.write_text(json.dumps(reading, indent=2) + "\n")
    else:
        require(
            reading == json.loads(path.read_bytes()),
            "Deposited archive reading differs",
        )
    print(json.dumps(reading["archive_gate_reconstruction"], indent=2))
