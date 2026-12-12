"""Reconstruct the existing formed-idle sample from reciprocal cut-2 receipts."""

import argparse
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[2]
RELEASE = "20261203-electric-seams-v1"
RUN = "level202-r3000"
DEFAULT = (
    Path("/Volumes/My Passport/OPH Universes/Reciprocal Seam")
    / RELEASE
    / "observations"
    / RUN
)
MANIFEST = "4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47"
SUMMARY = "7c3146d2a161a46232ed1e37c3e68caa32a83ab7a130f6467454d699a5d6dacc"
CATALOGUE = "c23583700db1a14a90e85156e5f78c477a9fc3deb7b63cb85d5f2c5f31ec40cd"
WIDTHS = {
    "rows.u8": (48, "u1"),
    "core-mask.u8": (1, "u1"),
    "ports.u8": (3, "u1"),
    "keys.u64": (1, "<u8"),
    "neighbors.u32": (3, "<u4"),
}
CHUNK = 1 << 17


def check(ok, reason):
    if not ok:
        raise ValueError(reason)


def checked(path, pin):
    raw = path.read_bytes()
    check(sha256(raw).hexdigest() == pin, path)
    return raw


def blocks(folder, run, name):
    """Stream complete tables in dense row order, including the halo in the hash."""
    width, dtype = WIDTHS[name]
    file = folder / "material" / name
    spec = run["files"][f"{RUN}/material/{name}"]
    count = run["owners"]
    check(
        file.stat().st_size
        == spec["bytes"]
        == count * width * np.dtype(dtype).itemsize,
        name,
    )
    digest = sha256()
    with file.open("rb") as f:
        for start in range(0, count, CHUNK):
            size = min(CHUNK, count - start)
            batch = np.fromfile(f, dtype=dtype, count=size * width).reshape(size, width)
            digest.update(batch)
            yield start, batch
    check(digest.hexdigest() == spec["sha256"], name)


def select(folder, run, summary, size):
    ids = {}
    reported = acquired = 0
    rows = blocks(folder, run, "rows.u8")
    mask = blocks(folder, run, "core-mask.u8")
    for (start, batch), (other, core) in zip(rows, mask, strict=True):
        check(start == other and core.max() <= 1, "scope")
        reported += int(core.sum())
        booked = (core[:, 0] == 1) & (batch[:, 22] == 1)
        acquired += int(booked.sum())
        check(np.all(batch[booked, 47] == 1), "uncertified acquisition")
        for j in np.flatnonzero(booked & (batch[:, 2] == 2) & (batch[:, 29] == 0)):
            check(len(ids) < size, "too many trial records")
            ids[start + int(j)] = batch[j].tolist()
    check(reported == run["reporting_owners"] == summary["reporting_owners"], "core")
    check(acquired == summary["terminal_acquisitions"], "acquired")
    return ids


def gather(folder, run, name, indices):
    """Retain only the requested rows. Sequential reads keep the memory bounded."""
    keep = np.array(sorted(indices))
    result = {}
    for start, batch in blocks(folder, run, name):
        i, j = keep.searchsorted([start, start + len(batch)])
        for a in keep[i:j]:
            result[int(a)] = batch[a - start].tolist()
    check(len(result) == len(indices), name)
    return result


def footprint(source, slot):
    # Catalogue convention for a single strict edge, smaller endpoint first.
    return 3000 * 10**10 + 3 * source + slot


def run_audit(folder):
    run = json.loads(checked(folder / "manifest.json", MANIFEST))
    check(run["release"] == RELEASE and run["run"] == RUN, "run")
    checked(LAW / "coupled/coupled_run.cpp", run["native_kernel_sha256"])
    pins = {name: run["files"][f"{RUN}/material/{name}"]["sha256"] for name in WIDTHS}
    source = LAW / "runs" / RUN
    summary = json.loads(checked(source / "signed-detector-summary.json", SUMMARY))
    check(
        summary["rows_sha256"] == pins["rows.u8"] and summary["seed"] == run["seed"],
        "binding",
    )
    counts = checked(source / "signed-detector-counts.npz", summary["bin_sha256"])
    with np.load(BytesIO(counts), allow_pickle=False) as z:
        expected = z["formed_idle"]
    catalogue = json.loads(
        checked(HERE.parent / "order_stabilizer/catalogue/records.json", CATALOGUE)
    )
    (known,) = [cut for cut in catalogue["cuts"] if cut["run"] == RUN]
    check(known["run_manifest_sha256"] == MANIFEST, "catalogue")
    size = int(expected[:, :, 0].sum())
    selected = select(folder, run, summary, size)
    check(len(selected) == size, "trial count")
    first = gather(folder, run, "neighbors.u32", selected)
    needed = set(selected).union(known["rows"].values())
    for i, row in selected.items():
        needed.update([first[i][row[3]], first[i][row[23]]])
    rows, links, keys, ports = (
        gather(folder, run, name, needed)
        for name in ("rows.u8", "neighbors.u32", "keys.u64", "ports.u8")
    )

    for offset, i in known["rows"].items():
        ref = known["native"][offset]
        check(
            keys[i] == [int(offset)]
            and rows[i] == ref["words"]
            and links[i] == ref["peers"]
            and ports[i] == ref["ports"],
            "catalogue receipt",
        )
    low, high = sorted(catalogue["gates"][0]["edge"])
    k = known["rows"][str(low)]
    check(
        footprint(low, rows[k][3]) == known["component_id"] and rows[k][22] != 1,
        "known source",
    )

    split = {route: np.zeros((3, 3, 3), dtype=int) for route in ("same", "distinct")}
    by_mouth = np.zeros((12, 2), dtype=int)
    named = {}
    for i, row in selected.items():
        birth, back = row[3], row[23]
        j, b = links[i][birth], links[i][back]
        src, partner, receiver = keys[i][0], keys[j][0], keys[b][0]
        check(
            src < partner and rows[j][2] == 2 and links[j][rows[j][3]] == i, "partner"
        )
        check(
            {row[4 + birth], rows[j][4 + rows[j][3]]} == {18, 24} and rows[j][22] == 3,
            "strict pair and passive partner",
        )
        check((j == b) == (birth == back), "route")
        route = "same" if j == b else "distinct"
        rev = links[b].index(i)
        check(ports[i][back] == row[25] and ports[b][rev] == row[26], "route ports")
        held, active = divmod(row[34], 4)
        check(active < 3 and held < 3 and held == rows[j][45], "axes")
        # Count signs from the other two owners' copies and compare with the source.
        ab, hb = rows[b][37 + rev], rows[j][46]
        check(16 <= ab < 20 and hb < 4, "missing copy")
        raw = ((ab >> 1) & 1, hb & 1)
        corrected = (ab & 1, hb >> 1)
        check([u + 2 * v for u, v in (raw, corrected)] == row[35:37], "partner signs")
        opposite = [u ^ v for u, v in (raw, corrected)]
        split[route][active, held] += [1, *opposite]
        mouth = ports[i][birth]
        if active == held == 2:
            by_mouth[mouth] += [1, opposite[1]]
        if active == held and active in (0, 2):
            axis = "XYZ"[active]
            named.setdefault(
                f"{route}_{axis}{axis}",
                dict(
                    dense_row=i,
                    source=src,
                    partner=partner,
                    receiver=receiver,
                    source_formation_slot=birth,
                    source_formation_mouth=mouth,
                    return_slot=back,
                    chart=row[24],
                    raw=list(raw),
                    corrected=list(corrected),
                    single_seam_id=footprint(src, birth),
                ),
            )
    total = split["same"] + split["distinct"]
    check(np.array_equal(total, expected), "3x3x3 detector comparison")
    check(np.array_equal(by_mouth.sum(axis=0), total[2, 2, [0, 2]]), "mouth totals")
    return dict(
        release=RELEASE,
        run=RUN,
        seed=run["seed"],
        manifest_sha256=MANIFEST,
        kernel_sha256=run["native_kernel_sha256"],
        tables_sha256=pins,
        summary_sha256=SUMMARY,
        counts_sha256=summary["bin_sha256"],
        reporting_owners=run["reporting_owners"],
        acquisitions=summary["terminal_acquisitions"],
        selected=len(selected),
        axes=summary["formed_idle_axes"],
        formed_idle=total.tolist(),
        by_route={key: a.tolist() for key, a in split.items()},
        zz_columns=["total", "corrected opposite"],
        zz_by_active_formation_mouth=by_mouth.tolist(),
        examples="First core rows in dense order. Bits in active, partner order.",
        first=named,
        prior_footprint=dict(
            id=known["component_id"],
            source=low,
            partner=high,
            dense_row=k,
            terminal_status=rows[k][22],
            catalogue_receipt_sha256=CATALOGUE,
        ),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run", type=Path, default=DEFAULT)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    record = run_audit(args.run)
    target = HERE / "archive.json"
    if args.write:
        target.write_text(json.dumps(record, indent=2) + "\n")
    check(json.loads(target.read_bytes()) == record, "archive receipt differs")
    print(
        "Matched all 27 entries from",
        record["selected"],
        "partner and receiver copies.",
    )
    for route, cells in record["by_route"].items():
        print(route, "Z,Z", cells[2][2], "X,X", cells[0][0])
