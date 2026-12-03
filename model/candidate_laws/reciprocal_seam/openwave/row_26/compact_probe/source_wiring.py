"""Reconstruct local mouths and original appointments from the collider's native tiles."""
from functools import lru_cache
import gzip
from hashlib import sha256

from tools.strict_json import loads


PINS = {
    "native-wiring/manifest.json": "71f7a2678b1e0e7a4676ade9e3e733b526c781f83a830f26e84a1467de9d466e",
    "material-ports.json": "8b5d5f4de59faa63cf13df56eb504d4cfe29d5d4247fe4679a9bc9e7a65aaaca",
    "probe-fixtures.json": "e04696a58d9e4d76e4cfad4e08be1ae159ead098a23c5f73a903ebd66ed0e2d7",
}


def centroid(depth, station):
    a = b = c = 1
    for k in range(depth):
        half = 3 << k
        a,b,c = ((a+half,b,c), (c,a+half,b), (b,c,a+half),
                 (half-b,half-c,half-a))[(station >> (2*k)) & 3]
    if station >> (2*depth) or min(a,b,c) < 1:
        raise ValueError("Station outside its native ancestor chart")
    return a,b


def neighbor(point, byte, slot):
    x,y = point
    direction = (byte >> (2*slot)) & 3
    if direction == 3:
        return None
    dx,dy = ((1,1), (-2,1), (1,-2))[direction]
    sign = 1 if x % 3 == 1 else -1
    return x + sign*dx, y + sign*dy


def original_appointments(directory, cases):
    """Audit the whole induced graph, including seams refused during the sharp run."""
    data = {}
    for name, digest in PINS.items():
        raw = (directory/name).read_bytes().replace(b"\r\n", b"\n")
        if sha256(raw).hexdigest() != digest:
            raise ValueError(f"Different collider register {name}")
        data[name] = loads(raw.decode("utf-8"))
    manifest, chart, registrations = (data[key] for key in PINS)
    origins = {(r["board"],r["id"]): r for r in registrations["cases"]}
    width, side = manifest["tile_width"], manifest["cells_per_side"]
    cells_per_tile = 2*side**2

    @lru_cache(maxsize=24)
    def tile(board, tx, ty):
        spec = manifest["boards"][board]["tiles"][f"{tx},{ty}"]
        packed = (directory/"native-wiring"/board/spec[0]).read_bytes()
        raw = gzip.decompress(packed)
        if (sha256(packed).hexdigest() != spec[3] or sha256(raw).hexdigest() != spec[4]
                or len(raw) != 9*cells_per_tile):
            raise ValueError("Different native tile")
        return raw

    result = []
    for case in cases:
        board = case["board"]
        registration = origins[board,case["id"]]
        if (registration["shard_sha256"] != case["archive_sha256"] or
                registration["formation"]["source_offset"] != case["cells"][0]["offset"]):
            raise ValueError("Fixture disagrees with its catalogue formation")
        points, words = [], []
        specs = chart["boards"][board]
        for cell in case["cells"]:
            station = cell["offset"]
            frame = specs["root_frame"]
            for k in reversed(range(specs["chart_depth"])):
                frame = chart["child_frames"][frame][(station >> (2*k)) & 3]
            if chart["material_ports_by_slot"][frame] != cell["mouths"]:
                raise ValueError("Material mouth differs from its address chart")
            x,y = centroid(manifest["boards"][board]["depth"], station)
            tx,lx = divmod(x,width)
            ty,ly = divmod(y,width)
            index = 2*((ly//3)*side+lx//3) + lx%3-1
            raw = tile(board,tx,ty)
            if lx%3 not in (1,2) or lx%3 != ly%3 or not raw[index] & 128:
                raise ValueError("Uncovered native station")
            points.append((x,y))
            words.append(raw[index::cells_per_tile])
        indices = {point:i for i,point in enumerate(points)}
        appointments, edges = [], []
        for i, point in enumerate(points):
            for slot, mouth in enumerate(case["cells"][i]["mouths"]):
                j = indices.get(neighbor(point, words[i][2], slot))
                if j is None or j <= i:
                    continue
                reverse = [s for s in range(3) if neighbor(points[j],words[j][2],s) == point]
                if len(reverse) != 1:
                    raise ValueError("Native port lacks a unique reciprocal slot")
                back = reverse[0]
                edges.append([i,mouth,j,case["cells"][j]["mouths"][back]])
                rank, a, b = words[i][3+slot], words[i][6+slot], words[j][6+back]
                votes = (words[i][0] >> slot) & 1, (words[j][0] >> back) & 1
                if (rank != words[j][3+back] or b != ((a & 240) | (a & 3) << 2 | (a >> 2 & 3))
                        or bool(all(votes)) != (0 < rank < 255) or (a >> 4 == 3) == bool(all(votes))):
                    raise ValueError("Native endpoint appointments disagree")
                appointments.append([*votes, rank, a, b])
        if edges != case["gateways"]:
            raise ValueError("Enclosure graph differs from its native induced subgraph")
        result.append(appointments)
    return result
