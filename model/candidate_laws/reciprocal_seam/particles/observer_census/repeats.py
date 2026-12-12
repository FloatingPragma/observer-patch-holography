"""Compare three actual sharp readings with exact one-route support at fixed bookings."""

import argparse
import json
from itertools import product
import numpy as np
from census import arrays, block_array, validate
from replay import HERE, PIN, RUN, RELEASE, inputs, check, digest, record, require

LABELS = (
    "held_vacancy",
    "held_single",
    "held_double",
    "formed_vacancy",
    "formed_single",
    "formed_double",
    "own_partner",
)
TARGET = ((0,), (-3, 0, 1), (-3,))


def allowed(label):
    # The two stocks on the same strict pair share a joint outcome.
    if label == 6:
        return {(-3, 0), (0, -3)}
    return set(product((-3, 0, 1) if label < 3 else (-3, 0), TARGET[label % 3]))


def compare(folder, m, work):
    n = m["owners"]
    keys, peer, reverse, ports, stock, core, q = arrays(folder, n)
    replay = json.loads((HERE / "replay.json").read_text())
    require(
        replay["manifest_sha256"] == PIN
        and replay["shots"]["0"]["sha256"] == m["electric_sha256"],
        "Wrong replay",
    )
    copies = [q]
    for shot in (1, 2):
        filename = f"shot-{shot}.i8"
        require(
            digest(work / filename) == replay["shots"][str(shot)]["sha256"],
            "Different shot",
        )
        copies.append(block_array(work, n, filename, "i1", 8))
    sums = np.zeros((3, 7, 25), np.int64)
    strict = np.zeros((3, 2), np.int64)
    recur = np.zeros((7, 4), np.int64)
    recorded = np.zeros((7, 3), np.int64)
    example = None
    for start in range(0, n, 2**18):
        sl = slice(start, min(n, start + 2**18))
        r = stock[sl]
        present = core[sl] == 1
        a = np.flatnonzero(present & (r[:, 2] == 2) & (r[:, 0] == 2)) + start
        k = stock[a, 3]
        clean = core[peer[a, k]] == 1
        a = a[clean]
        k = k[clean]
        x = np.flatnonzero(present & (r[:, 22] == 1)) + start
        u = stock[x, 23]
        y = peer[x, u]
        clean = core[y] == 1
        x = x[clean]
        u = u[clean]
        y = y[clean]
        v = reverse[x, u]
        category = np.where(
            stock[x, 2] == 1,
            stock[y, 0],
            np.where(stock[x, 3] == u, 6, 3 + stock[y, 0]),
        )
        ds = []
        for j, f in enumerate(copies):
            require(np.all(f[sl, 7] == q[sl, 7]), "Changed booking")
            z = f[a, k]
            require(np.all((z == 0) | (z == 3)), "Primary alternative")
            strict[j] += np.bincount(z // 3, minlength=2)
            require(np.all((f[x, 7] == u) & (f[y, 7] == v)), "Slot changed")
            validate(
                f[x, u],
                f[y, v],
                f[x, 3],
                f[y, 3],
                f[x, 4],
                f[y, 4],
                f[x, 6],
                f[y, 6],
                f[y, 7],
                v,
            )
            ds.append(f[x, 3] - f[x, u])
            code = 25 * category.astype(int) + 5 * (f[x, 6] + 3) + f[y, 6] + 3
            sums[j] += np.bincount(code, minlength=7 * 25).reshape(7, 25)
        hits = sum((d != 0).astype(int) for d in ds)
        distinct = (
            1 + (ds[0] != ds[1]).astype(int) + ((ds[0] != ds[2]) & (ds[1] != ds[2]))
        )
        recur += np.bincount(category * 4 + hits, minlength=7 * 4).reshape(7, 4)
        recorded += np.bincount(category * 3 + distinct - 1, minlength=7 * 3).reshape(
            7, 3
        )
        if example is None:
            cand = np.flatnonzero((category == 1) & (ds[0] == 0) & (hits == 2))
            if cand.size:
                i = cand[0]
                example = dict(
                    issuer=int(keys[x[i]]),
                    receiver=int(keys[y[i]]),
                    slots=[int(u[i]), int(v[i])],
                    changes=[int(d[i]) for d in ds],
                    settled_charges=[
                        [int(f[x[i], 6]), int(f[y[i], 6])] for f in copies
                    ],
                )
    classes = {}
    total = 0
    for label, name in enumerate(LABELS):
        permitted = allowed(label)
        frequencies = []
        for counts in sums[:, label]:
            found = {divmod(int(i), 5): int(counts[i]) for i in np.flatnonzero(counts)}
            actual = {(a - 3, b - 3): count for (a, b), count in found.items()}
            require(set(actual) <= permitted, "Out of calibration")
            frequencies.append([actual.get(pair, 0) for pair in sorted(permitted)])
        require(len(set(map(sum, frequencies))) == 1, "Changed cohort")
        total += sum(frequencies[0])
        classes[name] = dict(
            pairs=sum(frequencies[0]),
            allowed_settled_charges=sorted(permitted),
            counts_each_shot=frequencies,
            nonzero_on_0_to_3_shots=recur[label].tolist(),
            distinct_transfers_1_to_3=recorded[label].tolist(),
            alternatives_absent_per_shot=[counts.count(0) for counts in frequencies],
        )
    target = json.loads((HERE / "observer-census.json").read_text())
    require(
        total == target["booked"]["total"]
        and int(strict[0, 1]) == target["primary"]["moving"]
        and int(recur[:, 0].sum() + recur[:, 1:].sum()) == total,
        "Population changed",
    )
    return dict(
        run=RUN,
        release=RELEASE,
        manifest_sha256=PIN,
        shots=[0, 1, 2],
        primary_zero_and_plus3_from_double=strict.tolist(),
        booked=classes,
        nonzero_on_0_to_3_shots=recur.sum(axis=0).tolist(),
        distinct_transfers_1_to_3=recorded.sum(axis=0).tolist(),
        example=example,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    inputs(p)
    opt = p.parse_args()
    folder = opt.material or opt.archive / RUN / "material"
    obj = compare(folder, check(opt.archive, folder), opt.scratch)
    record(HERE / "repeats.json", obj, opt.verify)
    print(obj["nonzero_on_0_to_3_shots"], obj["example"])
