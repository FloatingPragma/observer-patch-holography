"""Certify one Level 202 origin unreachable in the native sharp journal."""

import argparse
from collections import deque
from contextlib import ExitStack
from hashlib import sha256
import json
from pathlib import Path
from struct import unpack


HERE = Path(__file__).resolve().parent
RELEASE = "20261203-electric-seams-v1"
ARCHIVE = Path("/Volumes/My Passport/OPH Universes/Reciprocal Seam") / RELEASE / "observations"
RUNS = {
    "level202-r3000": "4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47",
    "level202-r7904": "c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac",
}
ORIGIN, RECEIVER, LIMIT = 1597171742, 1597151118, 24


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def collect(root, run, wanted_sha):
    folder = root / run
    raw = (folder / "manifest.json").read_bytes()
    require(sha256(raw).hexdigest() == wanted_sha, "Different registered run manifest")
    manifest = json.loads(raw)
    require(manifest["release"] == RELEASE, "Different Reciprocal Seam release")
    layout_name = "material/geometry.json"
    layout = (folder / layout_name).read_bytes()
    require(sha256(layout).hexdigest() == manifest["files"][f"{run}/{layout_name}"]["sha256"],
            "Different registered chart")
    geometry = json.loads(layout)
    n = geometry["owners"]
    base = int(geometry["address_base"])
    require(geometry["level"] == 202 and int(geometry["center"]) == base+RECEIVER,
            "Different Level 202 receiver")

    with ExitStack() as stack:
        files = {}
        widths = {"keys.u64": 8, "neighbors.u32": 12, "reverse.u8": 3,
                  "rows.u8": 48, "core-mask.u8": 1}
        for name, width in widths.items():
            file = folder / "material" / name
            info = manifest["files"][f"{run}/material/{name}"]
            require(file.stat().st_size == info["bytes"] == n*width, "Unexpected packed row extent")
            files[name] = stack.enter_context(file.open("rb"))

        def read(name, index):
            require(0 <= index < n, "Native owner ordinal outside the archive")
            size = widths[name]
            files[name].seek(index*size)
            data = files[name].read(size)
            require(len(data) == size, "Truncated packed row")
            return data

        def key(index):
            return unpack("<Q", read("keys.u64", index))[0]

        def peers(index):
            return unpack("<III", read("neighbors.u32", index))

        low, high = 0, n
        while low < high:
            middle = (low+high)//2
            if key(middle) < ORIGIN:
                low = middle+1
            else:
                high = middle
        isolated = low
        center = geometry["center_index"]
        require(key(isolated) == ORIGIN and key(center) == RECEIVER, "Different native chart keys")

        # Compare chart proximity, not a signal flight or common elapsed time.
        todo, dist, previous = deque([center]), {center: 0}, {}
        while todo:
            owner = todo.popleft()
            if owner == isolated:
                break
            if dist[owner] < LIMIT:
                for peer in peers(owner):
                    if peer not in dist:
                        previous[peer] = owner
                        dist[peer] = dist[owner]+1
                        todo.append(peer)
        require(dist.get(isolated) == LIMIT, "Different chart proximity")
        route = [isolated]
        while route[-1] != center:
            route.append(previous[route[-1]])

        local = read("rows.u8", isolated)
        local_peers = peers(isolated)
        require(len(set(local_peers)) == 3 and isolated not in local_peers and local[47] == 1,
                "Incomplete owner star")
        edges = []
        for slot, (peer, back) in enumerate(zip(local_peers, read("reverse.u8", isolated), strict=True)):
            other = read("rows.u8", peer)
            require(back < 3 and peers(peer)[back] == isolated and read("reverse.u8", peer)[back] == slot,
                    "Reciprocal gateway does not return to the same owner and slot")
            require(read("core-mask.u8", peer) == b"\x01" and other[47] == 1,
                    "Reciprocal record outside the sealed core")
            accepted = (local[7] >> slot & 1, other[7] >> back & 1)
            decisions = (local[4+slot] >> 4, other[4+back] >> 4)
            depth = (unpack("<3H", local[8:14])[slot], unpack("<3H", other[8:14])[back])
            require(not all(accepted) and decisions == (3, 3) and depth == (0, 0),
                    "Offered or executed shared comparison crossed this seam")
            edges.append({"slot": slot, "peer_key": key(peer), "peer_slot": back,
                          "endpoint_offers": list(accepted), "endpoint_decisions": list(decisions),
                          "endpoint_booking_depths": list(depth), "peer_row_sha256": sha256(other).hexdigest()})
        require(read("core-mask.u8", isolated) == b"\x01", "Isolated star is not interior")
        return {"manifest_sha256": wanted_sha, "receiver_to_origin_chart_path": [key(x) for x in reversed(route)],
                "origin_row_sha256": sha256(local).hexdigest(), "edges": edges}


def report(root):
    runs = {run: collect(root, run, digest) for run, digest in RUNS.items()}
    first, second = runs.values()
    edge_fields = ("slot", "peer_key", "peer_slot", "endpoint_offers", "endpoint_decisions", "endpoint_booking_depths")
    require(all(all(x[field] == y[field] for field in edge_fields)
                for x, y in zip(first["edges"], second["edges"], strict=True)),
            "The two cuts disagree on the measured reciprocal offers")
    return {"release": RELEASE, "receiver_key": RECEIVER, "unreachable_origin_key": ORIGIN,
            "scope": "Sharp origin-tag renewal with fixed mutually enrolled gateways only",
            "raw_chart_distance": LIMIT, "enrolled_degree_at_origin": 0, "runs": runs}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--archive", type=Path, default=ARCHIVE)
    p.add_argument("--verify", action="store_true")
    v = p.parse_args()
    output = json.dumps(report(v.archive), indent=2)+"\n"
    if v.verify:
        require(output == (HERE / "isolated-owner.json").read_text(), "Changed native isolation receipt")
        print("Verified the three reciprocally declined Level 202 seams on both cuts")
    else:
        print(output, end="")


if __name__ == "__main__":
    main()
