"""Compare two public Level 202 records. Read the release without evolving a sphere."""

import argparse
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[1]
sys.path.insert(0, str(LAW))
from runs.read_selected import packed_blocks  # noqa: E402

RELEASE = "20261203-electric-seams-v1"
RUN = "level202-r7904"
URL = f"https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/{RELEASE}/observations/"
MANIFEST = "c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac"
BLOCK = 262144


def require(test, message):
    if not test:
        raise ValueError(message)


def array(path, dtype, shape, pin):
    """Read each large input sequentially, checking the complete object."""
    data = np.empty(shape, dtype=dtype)
    buf = memoryview(data).cast("B")
    h = sha256()
    with path.open("rb") as f:
        for index in range(0, len(buf), 8 << 20):
            chunk = buf[index:index + (8 << 20)]
            require(f.readinto(chunk) == len(chunk), f"Truncated {path.name}")
            h.update(chunk)
        require(not f.read(1) and h.hexdigest() == pin, f"Bad digest for {path.name}")
    return data


def read_primary(root, n, pins, counts):
    """Validate all primary stocks and reduce the 48-byte services to strict endpoints."""
    electric = array(root / "electric.i8", "i1", (n, 8), pins["electric.i8"])
    load = np.empty(n, dtype=np.int8)
    slot = np.full(n, 3, dtype=np.uint8)
    delta = np.empty(n, dtype=np.int8)
    h = sha256()
    with (root / "rows.u8").open("rb") as f:
        for start in range(0, n, BLOCK):
            stop = min(start + BLOCK, n)
            data = f.read(48 * (stop - start))
            h.update(data)
            rows = np.frombuffer(data, dtype="u1").reshape(stop - start, 48)
            q = electric[start:stop]
            load[start:stop] = home = rows[:, 0]
            status = rows[:, 4:7] >> 4
            strict = status == 1
            flux = q[:, :3]
            unavailable = (status == 3) | (rows[:, 4:7] == 255)
            require(np.all(home <= 2) and np.all((status < 2) | unavailable)
                    and np.array_equal(flux == -128, unavailable)
                    and np.all(flux[status == 0] == 0), "Service code or missing reading")
            require(np.all(strict.sum(axis=1) <= 1), "Two strict comparisons at one endpoint")
            i, s = np.where(strict)
            slot[i + start] = s
            change = q[:, 6] - q[:, 5]
            delta[start:stop] = change
            require(np.all(np.isin(q[:, 5:7], (-3, 0, 1)))
                    and np.all(np.where(unavailable, 0, flux).sum(axis=1) == change),
                    "Stock change and signed primary changes disagree")
            x = home[i].astype(int)
            require(np.all((x == 0) | (x == 2)) and np.all(rows[i, 1] == 1)
                    and np.all(rows[i, 4 + s] == 16 + x + 4 * (2 - x))
                    and np.all(q[i, 5] == -3 * (x == 2))
                    and np.all((change[i] == 0) | (change[i] == 3 * (x - 1))),
                    "Unexpected sharp reading on a strict service")
        require(not f.read(1) and h.hexdigest() == pins["rows.u8"], "Wrong material rows")
    del electric
    donors = np.flatnonzero((slot < 3) & (load == 2))
    require(len(donors) == counts["strict_seams"] and (slot < 3).sum() == 2 * len(donors),
            "Strict endpoint counts")
    links = array(root / "neighbors.u32", "<u4", (n, 3), pins["neighbors.u32"])
    back = array(root / "reverse.u8", "u1", (n, 3), pins["reverse.u8"])
    s = slot[donors]
    other = links[donors, s]
    t = back[donors, s]
    require(np.all(other < n) and np.all(t < 3) and np.all(load[other] == 0)
            and np.array_equal(slot[other], t) and np.array_equal(links[other, t], donors)
            and np.array_equal(back[other, t], s) and np.array_equal(delta[donors], -delta[other])
            and np.count_nonzero(delta[donors]) == counts["nonzero_strict_seams"],
            "The two strict reports fail to match")
    return load, delta, donors, other, s, t


def arrivals(folder, receipt, n, pins, load, center):
    root = folder / "material"
    last = receipt["last_exact_version"]
    core = array(root / "core-mask.u8", "u1", (n,), pins["core-mask.u8"])
    keys = array(root / "keys.u64", "<u8", (n,), pins["keys.u64"])
    require(core.max() <= 1 and core.sum() == receipt["reporting_owners"]
            and np.all(keys[1:] > keys[:-1])
            and int(keys[center]) + int(receipt["key_offset_base"]) == int(receipt["observer_native_address"]),
            "Bad core or key space")
    archive = folder / receipt["journal"]
    require(sha256(archive.read_bytes()).hexdigest() == receipt["journal_file_sha256"], "Journal digest")
    r = np.full(n, last + 1, dtype=np.uint16)  # Sentinel for absence from the prefix.
    seen = np.zeros(last + 1, dtype=np.int64)
    for ids, versions, words in packed_blocks(archive, receipt["origin_count"]):
        lo, hi = np.searchsorted(keys, [ids[0], ids[-1]])
        i = lo + np.searchsorted(keys[lo:hi + 1], ids)
        require(np.array_equal(keys[i], ids) and np.all(core[i] == 1)
                and np.array_equal(load[i], words % 4) and np.all(words < 16)
                and np.array_equal(words // 4 == 3, versions == 0)
                and np.array_equal(i == center, versions == 0)
                and versions.min() >= 0 and versions.max() <= last,
                "Observer 0 key, version or first load does not match")
        r[i] = versions
        seen += np.bincount(versions, minlength=last + 1)
    require(seen.sum() == receipt["origin_count"] and seen.min() > 0 and r[center] == 0, "Coverage")
    return keys, r, seen.cumsum()


def prefixes(load, delta, i, j, r, seen):
    """Compare stock sums, signed pair reports and counts at every prefix, even version zero."""
    last = len(seen) - 1

    def cumul(at, values=None):
        return np.bincount(at, weights=values, minlength=last + 2)[:last + 1].astype(np.int64).cumsum()

    # All weights are small integers and every intermediate sum lies below 2**53.
    net = cumul(r, delta)
    mixed = cumul(r, (load - 1) * delta)
    centered_load = cumul(r, load - 1)
    early, late = np.minimum(r[i], r[j]), np.maximum(r[i], r[j])
    moved = delta[i] == 3
    k, m = cumul(late), cumul(late[moved])
    singles = cumul(early) - k
    crossing = cumul(early[moved]) - m
    require(np.array_equal(net, 3 * (cumul(r[i][moved]) - cumul(r[j][moved])))
            and np.array_equal(mixed, 3 * (cumul(r[i][moved]) + cumul(r[j][moved])))
            and np.array_equal(mixed, 6 * m + 3 * crossing), "Stock and address projections disagree")
    summaries = []
    for v in (last // 4, last // 2, last):
        n, count, transfers = int(seen[v]), int(k[v]), int(m[v])
        f = Fraction(transfers, count)
        cov = Fraction(int(mixed[v]) * n - int(net[v]) * int(centered_load[v]), n * n)
        summaries.append(dict(version=v, origins=n, complete=count, complete_moved=transfers,
                              single_endpoint=int(singles[v]), single_moved=int(crossing[v]),
                              net_thirds=int(net[v]), weighted_thirds=int(mixed[v]),
                              centered_load_sum=int(centered_load[v]), load_covariance_thirds=str(cov),
                              moved_fraction=str(f), paired_covariance_e_squared=str(-f * (1 - f))))
    full = late <= last
    gaps = late - early

    def histogram(mask):
        h = np.bincount(gaps[mask])
        return {str(d): int(h[d]) for d in np.flatnonzero(h)}

    parity = (gaps % 2 == 1) & full & moved
    x, y = delta[i][full] // 3, delta[j][full] // 3
    alternating = x * np.where(r[i][full] % 2, -1, 1) + y * np.where(r[j][full] % 2, -1, 1)
    powers = {"constant": int(((x + y)**2).sum()), "alternating": int((alternating**2).sum()),
              "endpoints_separate": int((x*x + y*y).sum())}
    require(powers == {"constant": 0, "alternating": 4 * int(parity.sum()),
                       "endpoints_separate": 2 * int(m[-1])}, "Direct endpoint power check")
    return dict(prefixes_checked=last + 1, prefixes=summaries,
                version_gaps_complete=histogram(full), version_gaps_moved=histogram(full & moved),
                raw_pair_power_in_e_squared=powers)


def replay(archive):
    folder = archive / RUN
    manifest = (folder / "manifest.json").read_bytes()
    require(sha256(manifest).hexdigest() == MANIFEST, "Use the public Level 202 electric prefix")
    m = json.loads(manifest)
    require(m["release"] == RELEASE and m["run"] == RUN and not m["closure_certified"],
            "Wrong release or journal scope")
    for key, file in [("native_kernel_sha256", "coupled_run.cpp"), ("electric_kernel_sha256", "electric_run.cpp")]:
        require(sha256((LAW / "coupled" / file).read_bytes()).hexdigest() == m[key], f"Wrong {file}")
    pins = {Path(path).name: spec["sha256"] for path, spec in m["files"].items()}

    def document(path):
        raw = (archive / path).read_bytes()
        require(sha256(raw).hexdigest() == pins[Path(path).name], f"Wrong {path}")
        return json.loads(raw)

    receipt = document(m["receipt"])
    geometry = document(f"{RUN}/material/geometry.json")
    summary = document(f"{RUN}/material/electric-summary.json")
    n = m["owners"]
    center = geometry["center_index"]
    require(m["seed"] == summary["seed"] == receipt["base_seed"] and summary["shot"] == 0
            and n == geometry["owners"] == summary["owners"] and summary["unit"] == "e/3"
            and summary["producer_sha256"] == m["electric_kernel_sha256"]
            and summary["electric_sha256"] == pins["electric.i8"] == m["electric_sha256"]
            and receipt["journal_file_sha256"] == pins[receipt["journal"]]
            and geometry["center"] == receipt["observer_native_address"]
            and receipt["first_halo_version"] == m["last_exact_version"] + 1
            and all(pins[key] == digest for key, digest in summary["input_sha256"].items()),
            "Records are from different preparations")
    load, delta, i, j, s, t = read_primary(folder / "material", n, pins, summary["counts"])
    keys, r, seen = arrivals(folder, receipt, n, pins, load, center)
    result = prefixes(load, delta, i, j, r, seen)
    result.update(release=RELEASE, run=RUN, manifest_url=URL + RUN + "/manifest.json", manifest_sha256=MANIFEST,
                  seed=m["seed"], shot=summary["shot"], native_kernel_sha256=m["native_kernel_sha256"],
                  electric_kernel_sha256=m["electric_kernel_sha256"], electric_sha256=m["electric_sha256"],
                  journal_sha256=receipt["journal_file_sha256"], observer_0_row=center,
                  observer_0_offset=int(keys[center]), closure_certified=False, all_strict=len(i))
    examples = []
    for value in (0, 3):
        # Lexicographic first by latest arrival and then the double's native offset.
        end = np.maximum(r[i], r[j])
        candidates = np.flatnonzero((end < len(seen)) & (delta[i] == value))
        a = candidates[np.argmin(end[candidates])]
        examples.append([dict(row=int(p), offset=int(keys[p]), version=int(r[p]),
                              load=int(load[p]), slot=int(u), change_thirds=int(delta[p]))
                         for p, u in [(i[a], s[a]), (j[a], t[a])]])
    result["earliest_examples"] = examples
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path, help="Root observations directory of the public electric release")
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    receipt = json.dumps(replay(args.archive), indent=2, allow_nan=False) + "\n"
    if args.verify:
        require(receipt == (HERE / "receipt.json").read_text(), "Changed receipt")
        print("Verified all observer 0 prefixes and both example pairs.")
    else:
        print(receipt, end="")
