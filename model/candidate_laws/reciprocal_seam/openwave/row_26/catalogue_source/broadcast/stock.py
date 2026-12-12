"""The two sender pairs and their adjacent, zero-charge helpers at shot zero."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
from struct import Struct, pack

from .....electric import CHARGE_THIRDS
from .. import measure as m

HERE = Path(__file__).resolve().parent
# Zero-based file positions, in upper, lower, helper order.
ORDINALS = {
    (38077, 38078): (141226, 141221, 141223),
    (77348, 77458): (275696, 275699, 275697),
}
FORMATS = {
    "keys.u64": "<Q",
    "neighbors.u32": "<3I",
    "reverse.u8": "<3B",
    "ports.u8": "<3B",
    "rows.u8": "<48B",
    "electric.i8": "<8b",
}
SAMPLE = "8923411aed8a1ca3c637c3ec382ea1a1ff08bb463eaffd718ef8d4cc8ed36a46"
PAIRS = "125d56dee6c3216d0021f3caac308724f509a2ec427c44f0d078a1df7d0c994b"
SEED = 2026120202


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def archived():
    """Read exactly six rows of each large file. No whole-array scan."""
    folder = m.ARCHIVE / m.RUN
    raw = (folder / "manifest.json").read_bytes()
    require(sha256(raw).hexdigest() == m.PIN, "Unrecognized run manifest")
    manifest = json.loads(raw)
    require(
        (manifest["release"], manifest["run"], manifest["seed"])
        == (m.RELEASE, m.RUN, SEED),
        "Wrong launch",
    )
    files = manifest["files"]
    directory = folder / "material"
    meta = (directory / "electric-summary.json").read_bytes()
    require(
        sha256(meta).hexdigest()
        == files[f"{m.RUN}/material/electric-summary.json"]["sha256"],
        "Electric calibration digest",
    )
    spec = json.loads(meta)
    require(
        spec["seed"] == SEED
        and spec["shot"] == 0
        and tuple(spec["charge_thirds"]) == CHARGE_THIRDS,
        "Electric calibration mismatch",
    )
    require(
        sha256(m.SOURCE.read_bytes()).hexdigest() == manifest["electric_kernel_sha256"],
        "Changed electric kernel",
    )
    records = {}
    for name, fmt in FORMATS.items():
        path = directory / name
        width = Struct(fmt).size
        require(
            path.stat().st_size
            == width * manifest["owners"]
            == files[f"{m.RUN}/material/{name}"]["bytes"],
            "Wrong file extent",
        )
        with path.open("rb", buffering=0) as f:
            rows = []
            for indices in ORDINALS.values():
                for i in indices:
                    f.seek(width * i)
                    rows.append(f.read(width).hex())
        records[name] = rows
    decode(records)
    return dict(
        release=m.RELEASE,
        run=m.RUN,
        manifest_sha256=m.PIN,
        seed=SEED,
        shot=0,
        sample_sha256=SAMPLE,
        records=records,
    )


def decode(records):
    raw = b"".join(bytes.fromhex(s) for name in FORMATS for s in records[name])
    require(sha256(raw).hexdigest() == SAMPLE, "Local row digest mismatch")
    keys = [k for group in ORDINALS.values() for k in group]
    return {
        name: {
            k: Struct(fmt).unpack(bytes.fromhex(s))
            for k, s in zip(keys, records[name], strict=True)
        }
        for name, fmt in FORMATS.items()
    }


def draw(domain, a, b):
    # electric_run.cpp includes the domain terminator.
    return sha256(domain + b"\0" + pack("<4Q", SEED, 0, a, b)).digest()[0]


def check(data, pairs):
    """Return {face pair: (native helper key, helper stock index)}."""
    result = {}
    for face, (a, b, c) in ORDINALS.items():
        (taps,) = [line[8] for line in pairs if tuple(line[:2]) == face]
        ids = data["keys.u64"]
        rows = data["rows.u8"]
        field = data["electric.i8"]
        A, B, C = [ids[i][0] for i in (a, b, c)]
        for i, j, status, flux in ((a, b, 1, 3), (b, c, 0, 0)):
            slot = data["neighbors.u32"][i].index(j)
            back = data["reverse.u8"][i][slot]
            require(
                data["neighbors.u32"][j][back] == i
                and data["reverse.u8"][j][back] == slot,
                "Nonreciprocal neighbour",
            )
            edge = [
                ids[i][0],
                slot,
                data["ports.u8"][i][slot],
                ids[j][0],
                back,
                data["ports.u8"][j][back],
            ]
            require(
                any(t[:6] == edge and t[6] == flux and t[8] == status for t in taps),
                "Edge absent from pair",
            )
            require(
                rows[i][4 + slot] >> 4 == rows[j][4 + back] >> 4 == status,
                "Wrong repair status",
            )
            require(
                rows[i][7] & (1 << slot) and rows[j][7] & (1 << back),
                "Missing enrollment",
            )
            require(field[i][slot] == -field[j][back] == flux, "Wrong signed transfer")
        require(
            rows[a][:3] == (2, 1, 2) and rows[b][:3] == (0, 1, 2), "Wrong load history"
        )
        require(
            field[a][5:7] == (-3, 0) and field[b][5:7] == (0, -3),
            "Wrong partner charges",
        )
        require(
            (draw(b"reciprocal-seam-electric", min(A, B), max(A, B)) & 1) ^ (A > B),
            "Wrong shot outcome",
        )
        require(all(rows[k][47] == 1 for k in (a, b, c)), "Unsealed row")
        load = rows[c][1]
        require(
            load in (0, 1) and rows[c][:3] == (load, load, load),
            "Helper not a quiet single or vacancy",
        )
        require(
            field[c][5:7] == (0, 0) and all(q in (-128, 0) for q in field[c][:3]),
            "Charged helper",
        )
        stock = 0
        if load:
            # The registered first byte is accepted on this shot.
            u = draw(b"reciprocal-seam-electric-stock", C, 0)
            require(u < 255, "Stock requires a subsequent draw")
            stock = 1 + u % 5
        require(CHARGE_THIRDS[stock] == 0, "Independent stock replay mismatch")
        result[face] = (C, stock)
    return result


def verify(full=False):
    """Check the small receipt. With full=True, reread all six selected owners."""
    saved = json.loads((HERE / "stock.json").read_bytes())
    require(
        (
            saved["release"],
            saved["run"],
            saved["manifest_sha256"],
            saved["seed"],
            saved["shot"],
            saved["sample_sha256"],
        )
        == (m.RELEASE, m.RUN, m.PIN, SEED, 0, SAMPLE),
        "Incorrect receipt metadata",
    )
    if full:
        require(saved == archived(), "Archived receipt changed")
    pairs = (m.CAT / "pairs.json").read_bytes()
    require(sha256(pairs).hexdigest() == PAIRS, "Catalogue digest mismatch")
    return check(decode(saved["records"]), json.loads(pairs))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    cli.add_argument("--full", action="store_true")
    args = cli.parse_args()
    if args.verify:
        print("Verified helper keys and stock indices", verify(args.full))
    else:
        print(json.dumps(archived(), indent=2))
