"""Four disjoint first-step listeners on one Level 202 catalogue appointment."""

import argparse
from fractions import Fraction
from functools import cache
from hashlib import sha256
import json
from pathlib import Path
from struct import Struct
import subprocess

HERE = Path(__file__).resolve().parent
RUN = "level202-r7904"
RELEASE = "20261203-electric-seams-v1"
ARCHIVE = Path("/Volumes/My Passport/OPH Universes/Reciprocal Seam") / RELEASE / "observations"
MANIFEST = "c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac"
INDEX = "3ab5fb46dfc9789fe5cb77fadcd2ad258faf16f4cf510b4e75f7800f4ae9600e"
BLOCK = 1486
A, H, B, C, U, V = SITES = (48693617, 48693641, 48693620, 48693618, 48693619, 48693623)
WRITES = [(A, 2), (A, 1), (B, 0)]
TAPS = [(48693921, 0), (48693644, 0), (48693614, 0), (48693951, 1)]


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def checked(data, digest):
    require(sha256(data).hexdigest() == digest, "Digest mismatch")
    return data


def native(root, base):
    run = json.loads(checked((root / RUN / "manifest.json").read_bytes(), MANIFEST))
    index = json.loads(checked((base / "data/observer-directory/index.json").read_bytes(), INDEX))
    require((index["run"], index["release"], index["manifest_sha256"]) ==
            (run["run"], run["release"], MANIFEST) == (RUN, RELEASE, MANIFEST), "Acquisition")
    arrays = {}
    for name, fmt in {"core-mask.u8":"B", "keys.u64":"<Q", "neighbors.u32":"<3I",
                      "ports.u8":"3B", "reverse.u8":"3B", "rows.u8":"48B", "electric.i8":"8b"}.items():
        record = Struct(fmt)
        require(index["widths"][name] == record.size, "Record width")
        size = record.size * index["block"]
        with (root / RUN / "material" / name).open("rb") as f:
            f.seek(BLOCK * size)
            buf = checked(f.read(size), index["blocks"][name][BLOCK])
        arrays[name] = record, buf

    @cache
    def get(i):
        group, j = divmod(i, index["block"])
        require(group == BLOCK, "Outside the authenticated block")
        values = [fmt.unpack_from(buf, j * fmt.size) for fmt, buf in arrays.values()]
        core, (key,), peers, ports, reverse, row, electric = values
        require(core == (1,) and row[47] == 1, "Uncertified owner")
        return key, peers, ports, reverse, row, electric
    return get


def geometry(get):
    def point(d):
        i, s = d
        return [get(i)[0], s, get(i)[2][s]]

    def status(d):
        return get(d[0])[4][4+d[1]] >> 4

    @cache
    def mate(d):
        i, s = d
        _, peers, _, reverse, row, e = get(i)
        j, t = peers[s], reverse[s]
        _, other, _, back, peer, f = get(j)
        require(other[t] == i and back[t] == s, "Gateway")
        enrolled = (row[7] >> s) & (peer[7] >> t) & 1
        guard = status(d)
        require(guard == status((j, t)) and guard in (0, 1, 3) and
                enrolled == (guard != 3), "Enrollment")
        if enrolled:
            require(e[s] == -f[t] and (guard or e[s] == 0), "Reciprocal primary")
        return j, t

    def face(start):
        # Join complete corner orbits across every abstention.
        pending, seen = [start], set()
        while pending:
            first = x = pending.pop()
            if x in seen:
                continue
            size = 0
            while True:
                require(x not in seen, "Open orbit")
                seen.add(x)
                j, t = mate(x)
                if status(x) == 3:
                    pending.append((j, t))
                x = j, (t+1) % 3
                size += 1
                if x == first:
                    break
            require(size in (5, 6), "Native corners")
        return seen

    sites = [get(i)[0] for i in SITES]
    require(sites == [1553752664,1553752688,1553752667,1553752665,1553752666,1553752670],
            "Lead offsets")
    require([mate(x) for x in WRITES + [(B,1),(C,0)]] ==
            [(H,0),(B,2),(C,1),(U,1),(V,2)], "Wrong contact")
    require([get(i)[4][0] for i in SITES] == [2,0,0,0,1,1] and
            [get(i)[5][6] for i in SITES] == [-3,0,0,0,1,1], "Lead opening")
    require(get(A)[5][3:5] == (3,0) and get(B)[5][3:5] == (-3,0), "Booked signs")
    listeners, corners, side = [], [], {}
    owners = set(SITES)
    for tap in TAPS:
        pair = [tap, mate(tap)]
        for i, s in pair:
            require(i not in owners and status((i,s)) == 0 and
                    all(status((i,t)) != 1 for t in range(3)), "Listener involved")
            owners.add(i)
            f = face((i,s))
            require(not side.keys() & f, "Repeated face")
            side.update(dict.fromkeys(f, len(corners)))
            corners.append(len(f))
        listeners.append(dict(first=point(tap), peer=point(pair[1]), corners=corners[-2:]))

    # Every active rim belongs to A's component. The exterior side of a
    # boundary seam cannot contribute to a listener's first update.
    active = {x for x in side if status(x) != 3}
    require({x for x in active if status(x) == 1} == {WRITES[0], mate(WRITES[0])},
            "Unmodelled strict write")
    connected = {A}
    while True:
        enlarged = connected | {mate(x)[0] for x in active if x[0] in connected}
        enlarged.update(x[0] for x in active if mate(x)[0] in connected)
        if enlarged == connected:
            break
        connected = enlarged
    require(all(x[0] in connected for x in side), "Disconnected rim")
    edges = WRITES + TAPS
    require(all(x in active and mate(x) in active for x in edges), "Missing side")
    covered = set(edges) | {mate(x) for x in edges}
    for x in sorted(active - covered):
        if mate(x) not in active or x < mate(x):
            edges.append(x)
    chart = dict(corners=corners, faces=len(corners), left=[side[x] for x in edges],
                 right=[side.get(mate(x), -1) for x in edges])
    return listeners, dict(chart=chart, sites=sites)


def recover(increments):
    a, b, c, held = map(Fraction, increments)
    require(held == -a-b-2*c, "Fourth listener disagrees")
    return [9*a, 9*(a+b), 18*c]


def run(root, base):
    listeners, payload = geometry(native(root, base))
    trial = subprocess.run(["node", HERE / "listeners.mjs", base], check=True,
                           input=json.dumps(payload), capture_output=True, text=True)
    result = json.loads(trial.stdout)
    for arm in result["arms"].values():
        require(recover(arm["increments"]) == arm["writes"], "Inferred transfer")
    return dict(lead=79044661257994, release=RELEASE, run=RUN, manifest=MANIFEST,
                index=INDEX, block=BLOCK, units="e/3", listeners=listeners, **result)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("collider", type=Path)
    p.add_argument("--archive", type=Path, default=ARCHIVE)
    mode = p.add_mutually_exclusive_group(required=True)
    mode.add_argument("--verify", action="store_true")
    mode.add_argument("--emit", action="store_true")
    args = p.parse_args()
    body = json.dumps(run(args.archive, args.collider.resolve() / "docs/LSS"), indent=2) + "\n"
    if args.verify:
        require((HERE / "listeners.json").read_text() == body, "Different listener receipt")
        print("Verified four first-step listeners on six preparations.")
    else:
        print(body, end="")
