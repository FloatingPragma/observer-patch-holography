"""Stream the signed Level 202 charge records in native address order. No global clock."""

import argparse
from base64 import b64encode
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ..charged_tags.measure import encode

HERE = Path(__file__).resolve().parent
RUN = "level202-r7904"
RELEASE = "20261203-electric-seams-v1"
MANIFEST = "c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac"
KERNEL = "18e3153e4cdb4ee1e436a6807e6e43aa17cc34e5f7e7bee6fe30abab2518ebc1"


def extract(archive, progress=False):
    if not __debug__:
        raise RuntimeError("Checks require Python assertions")
    root = archive/RUN
    blob = (root/"manifest.json").read_bytes()
    assert sha256(blob).hexdigest() == MANIFEST
    manifest = json.loads(blob)
    assert manifest["release"] == RELEASE and manifest["run"] == RUN and manifest["seed"] == 2026120202
    assert manifest["native_kernel_sha256"] == KERNEL
    assert sha256((HERE.parents[2]/"coupled/coupled_run.cpp").read_bytes()).hexdigest() == KERNEL
    materials = {}

    def stream(name, width, dtype="u1"):
        rel = f"{RUN}/material/{name}"
        record = manifest["files"][rel]
        row = np.dtype(dtype).itemsize * width
        assert manifest["owners"] * row == record["bytes"]
        digest = sha256()
        n = 0
        with (archive/rel).open("rb") as source:
            while buf := source.read(262144*row):
                digest.update(buf)
                rows = np.frombuffer(buf, dtype=dtype).reshape(-1, width)
                yield n, rows
                n += len(rows)
        assert n == manifest["owners"] and digest.hexdigest() == record["sha256"]
        materials[name] = digest.hexdigest()
        if progress:
            print("Verified", name, n, flush=True)

    def gather(indices, *args):
        ordered, inverse = np.unique(indices, return_inverse=True)
        values = []
        for start, rows in stream(*args):
            i, j = ordered.searchsorted([start, start+len(rows)])
            if i != j:
                values.append(rows[ordered[i:j]-start].copy())
        return np.concatenate(values)[inverse]

    core = np.empty(manifest["owners"], dtype=np.uint8)
    for start, block in stream("core-mask.u8", 1):
        core[start:start+len(block)] = block[:, 0]
    assert core.max() == 1 and int(core.sum()) == manifest["reporting_owners"]
    statuses = np.zeros(9, dtype=np.int64)
    axes = np.zeros(11, dtype=np.int64)
    selected = []
    records = []
    for start, rows in stream("rows.u8", 48):
        members = (core[start:start+len(rows)] == 1) & (rows[:, 2] == 2)
        statuses += np.bincount(rows[members, 22], minlength=9)
        acquired = members & (rows[:, 22] == 1)
        axes += np.bincount(rows[acquired, 34], minlength=11)
        pick = np.flatnonzero(acquired & (rows[:, 34] == 10))
        selected.append(pick+start)
        records.append(rows[pick])
    original, receipts = np.concatenate(selected), np.concatenate(records)
    assert axes.sum() == statuses[1] and axes[10] == len(original)
    assert np.all(receipts[:, 47] == 1)
    n = np.arange(len(original))
    slots = receipts[:, [3, 23]]
    assert slots.max() < 3
    links = gather(original, "neighbors.u32", 3, "<u4")[n[:, None], slots].astype(np.int64)
    reverse = gather(original, "reverse.u8", 3)[n[:, None], slots]
    assert links.max() < len(core) and reverse.max() < 3
    complete = np.all(core[links] == 1, axis=1)
    all_ids = np.concatenate((original, links[:, 0], links[:, 1]))
    origins, held, target = np.split(gather(all_ids, "keys.u64", 1, "<u8").ravel(), 3)
    assert np.all(origins[:-1] < origins[1:]) and np.all(origins < held)
    ports = gather(all_ids, "ports.u8", 3)
    home, _, terminal = np.split(ports, 3)
    assert np.array_equal(home[n, slots[:, 1]], receipts[:, 25])
    assert np.array_equal(terminal[n, reverse[:, 1]], receipts[:, 26])
    assert np.array_equal(receipts[:, 25:27], receipts[:, 27:29])
    assert np.all(receipts[:, 24] % 2 == (origins > target))
    partners, receivers = np.split(gather(all_ids[len(original):], "rows.u8", 48), 2)
    assert np.all(partners[:, 2] == 2) and np.array_equal(partners[:, 3], reverse[:, 0])
    assert np.all(np.isin(receipts[:, 0], [0, 2])) and np.all(
        receipts[:, 0]+partners[:, 0] == 2)
    assert np.all(receipts[n, 4+slots[:, 0]] == 24-3*receipts[:, 0])
    assert np.all(partners[n, 4+reverse[:, 0]] == 18+3*receipts[:, 0])
    assert np.all(partners[:, 45] == 2)
    raw, corrected = receipts[:, 35], receipts[:, 36]
    assert raw.max() <= 3 and corrected.max() <= 3
    receiver_bit = receivers[n, 37+reverse[:, 1]]
    assert np.array_equal(partners[:, 46], ((raw >> 1) & 1) | (corrected & 2))
    assert np.array_equal(receiver_bit, 16 | ((raw & 1) << 1) | (corrected & 1))
    # Recover the event from the two other owners, without using either input
    # bit at the source. Raw and corrected are different cohorts.
    def outcomes(rep):
        pair = (receiver_bit & 1) + (rep[:, 46] & 2)
        return (pair == 0) | (pair == 3)
    equal = outcomes(partners)
    assert np.array_equal(equal, np.isin(corrected, (0, 3)))
    def cross():
        # Diagnostic only. Change which partner's report is consulted.
        return outcomes(np.roll(partners, 1, axis=0))
    reassigned = cross()
    assert np.all(receipts[:, 24] < 120) and np.all(receipts[:, 29] < 157)
    chart = receipts[:, 24].astype(np.int64)
    route = (target != held).astype(np.int64)
    word = receipts[:, 29].astype(np.int64)
    key = (chart*2+route)*157 + word
    # The bit strings preserve address order in each stratum, with no peer data.
    rows = []
    for k in np.unique(key[complete]):
        i = np.flatnonzero(complete & (key == k))
        bits = b64encode(np.packbits(equal[i], bitorder="little")).decode("ascii")
        rows.append([int(k//314), int(k//157 % 2), int(k % 157), len(i), int(equal[i].sum()),
                     int(reassigned[i].sum()), bits])
    examples = []
    for arm in (0, 1):
        for outcome in (0, 1):
            ids = np.flatnonzero(complete & (route == arm) & (equal == outcome) & (word >= 25))
            if len(ids):
                i = ids[0]
                examples.append(dict(addresses=list(map(int, (origins[i], held[i], target[i]))),
                                     chart=int(chart[i]), trial=int(word[i]), route=arm,
                                     receiver=int(receiver_bit[i]), held=int(partners[i, 46]),
                                     equal=bool(equal[i])))
    return dict(release=RELEASE, run=RUN, seed=manifest["seed"], manifest_sha256=MANIFEST,
                kernel_sha256=KERNEL, file_sha256=materials, reporting=int(core.sum()),
                closed_universe=manifest["closure_certified"],
                formed_by_status=statuses.tolist(), grants_by_axes=axes.tolist(),
                checked_zz=len(original), outside=int((~complete).sum()), complete=int(complete.sum()),
                examples=examples, columns=["chart", "distinct route", "trial", "starts", "like",
                                            "reassigned like", "address-ordered little-endian bits (base64)"],
                rows=rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("--output", type=Path, help="write a separate receipt")
    args = parser.parse_args()
    result = extract(args.archive, True)
    if args.output:
        with args.output.open("x") as target:
            target.write(encode(result))
    elif result != json.loads((HERE/"archive.json").read_text()):
        raise RuntimeError("different charge records")
    print("Complete triples", result["complete"], "of", result["checked_zz"])


if __name__ == "__main__":
    main()
