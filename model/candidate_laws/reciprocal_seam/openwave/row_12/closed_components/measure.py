"""Compare absolute charge closure and the released sharp-electrode couplings."""

import argparse
from collections import Counter
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
import struct
import subprocess
import sys
from tempfile import TemporaryDirectory
from urllib.request import urlopen

HERE = Path(__file__).resolve().parent
KERNEL = HERE.parents[2] / "coupled/electric_run.cpp"
RELEASE = "20261203-electric-seams-v1"
BASE = f"https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/{RELEASE}/observations"
MANIFESTS = {
    "level1": "af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3",
    "level2": "1224d7926950ec05890252f9d3f1fd155bd05520b7ec89dd8f98c8635c094594",
    "level3": "3d219cfc680b34b9ac5a66d3b6e870b5d0a23f1e7370322791dee0dac3801135",
    "level4": "c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6",
}
COUPLINGS = {"registered": 1, "neutral_colour": 0, "whole_colour": 3}
ABSENT = -128


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(data):
    return sha256(data).hexdigest()


def fetch_inputs(archive, run):
    folder = archive / run

    def get(name):
        p = folder / name
        if not p.exists():
            raise FileNotFoundError(p)
        return p.read_bytes()

    raw = get("manifest.json")
    require(digest(raw) == MANIFESTS[run], "Wrong manifest")
    m = json.loads(raw)
    require(
        m["release"] == RELEASE and m["run"] == run and m["closure_certified"],
        "Wrong sphere or boundary",
    )
    require(m["electric_kernel_sha256"] == digest(KERNEL.read_bytes()), "Changed electric source")
    data = {}
    for name in ["rows.u8", "neighbors.u32", "reverse.u8", "electric.i8", "electric-summary.json"]:
        path = "material/" + name
        data[name] = get(path)
        require(digest(data[name]) == m["files"][run + "/" + path]["sha256"], "Changed " + path)
    return m, data


def download(archive):
    for run in MANIFESTS:
        for name in [
            "manifest.json",
            *[
                "material/" + f
                for f in (
                    "rows.u8",
                    "neighbors.u32",
                    "reverse.u8",
                    "electric.i8",
                    "electric-summary.json",
                )
            ],
        ]:
            p = archive / run / name
            p.parent.mkdir(parents=True, exist_ok=True)
            with urlopen(f"{BASE}/{run}/{name}", timeout=30) as response:
                p.write_bytes(response.read())


def sharp_basis(load, owner, seed, shot):
    if load != 1:
        return (0, 6)[load // 2]
    attempt = 0
    while True:
        ticket = sha256(
            b"reciprocal-seam-electric-stock\x00" + struct.pack("<4Q", seed, shot, owner, attempt)
        ).digest()[0]
        if ticket != 255:
            return 1 + ticket % 5
        attempt += 1


def components(adjacency):
    unseen = set(range(len(adjacency)))
    result = []
    while unseen:
        start = min(unseen)
        unseen.remove(start)
        queue = [start]
        for a in queue:
            for b in adjacency[a]:
                if b in unseen:
                    unseen.remove(b)
                    queue.append(b)
        result.append(queue)
    return result


def read_sphere(archive, run, exe, temporary):
    m, data = fetch_inputs(archive, run)
    n = m["owners"]
    seed, shot = m["seed"], json.loads(data["electric-summary.json"])["shot"]
    rows = list(struct.iter_unpack("48B", data["rows.u8"]))
    adjacent = list(struct.iter_unpack("<3I", data["neighbors.u32"]))
    reverse = list(struct.iter_unpack("3B", data["reverse.u8"]))
    saved = list(struct.iter_unpack("8b", data["electric.i8"]))
    basis = [sharp_basis(row[0], i, seed, shot) for i, row in enumerate(rows)]
    colour = [int(1 <= j <= 3) for j in basis]
    lower = [int(j in (5, 6)) for j in basis]
    neighbours = [[] for _ in rows]
    bookings = []
    require(len(rows) == len(adjacent) == len(reverse) == len(saved) == n, "Wrong row count")
    for a, peers in enumerate(adjacent):
        require(
            saved[a][5] == colour[a] - 3 * lower[a], "Sharp source disagrees with archived calibration"
        )
        div = 0
        for s, b in enumerate(peers):
            t = reverse[a][s]
            require(adjacent[b][t] == a and reverse[b][t] == s, "Missing reverse")
            enrolled = bool(rows[a][7] & (1 << s) and rows[b][7] & (1 << t))
            require(
                enrolled == (saved[a][s] != ABSENT) == (saved[b][t] != ABSENT),
                "Enrollment disagreement",
            )
            if enrolled:
                require(saved[a][s] == -saved[b][t], "Facing reports disagree")
                neighbours[a].append(b)
                div += saved[a][s]
        require(div == saved[a][6] - saved[a][5], "Local Gauss change")
        if rows[a][22] == 1:
            s = rows[a][23]
            b = peers[s]
            require(saved[a][7] == s and saved[b][7] == reverse[a][s], "Missing booking")
            bookings.append((a, b, s, reverse[a][s]))
    inventories = []
    for group in components(neighbours):
        c, l = sum(colour[a] for a in group), sum(lower[a] for a in group)
        require(sum(saved[a][6] - saved[a][5] for a in group) == 0, "Primary component charge change")
        inventories.append(
            {
                "first_owner": min(group),
                "owners": len(group),
                "colour": c,
                "lower_including_double": l,
                "required_q_over_e": str(Fraction(l, c)) if c else ("any" if l == 0 else "impossible"),
            }
        )
    arms = {}
    for name, q in COUPLINGS.items():
        charges = temporary / (run + name + ".table")
        charges.write_bytes(struct.pack("7b", 0, q, q, q, 0, -3, -3))
        output = temporary / (run + name + ".i8")
        result = subprocess.check_output(
            [exe, archive / run / "material", str(n), "implicit", str(seed), str(shot), charges, output]
        )
        raw = output.read_bytes()
        readings = list(struct.iter_unpack("8b", raw))
        if name == "registered":
            require(raw == data["electric.i8"], "Full released output differs")
        hist, changes = Counter(), 0
        for a, (new, old) in enumerate(zip(readings, saved, strict=True)):
            require(new[:3] == old[:3] and new[7] == old[7], "Different primary or booking")
            require(
                new[5] - old[5] == new[6] - old[6] == (q - 1) * colour[a],
                "Calibration was not the only change",
            )
        for a, b, s, t in bookings:
            step = readings[a][3] - readings[a][s]
            old = saved[a][3] - saved[a][s]
            require(step - old == (q - 1) * (colour[b] - colour[a]), "Held custody prediction fails")
            require(
                readings[b][3] - readings[b][t] == -step
                and readings[a][4] == readings[a][s]
                and readings[b][4] == readings[b][t],
                "Facing or inverse check",
            )
            hist[step] += 1
            changes += step != old
        arms[name] = {
            "output_sha256": digest(raw),
            "strict_seams": json.loads(result)["strict_seams"],
            "booked_step_histogram_raw": {str(k): v for k, v in sorted(hist.items())},
            "fractional_bookings": sum(v for k, v in hist.items() if k % 3),
            "changed_bookings": changes,
        }
    return {
        "manifest_sha256": MANIFESTS[run],
        "owners": n,
        "shot": shot,
        "seed": seed,
        "components": inventories,
        "absolute_residual_thirds": sum(colour) - 3 * sum(lower),
        "booked_gates": len(bookings),
        "arms": arms,
    }


def run(archive, web):
    with TemporaryDirectory() as temp:
        temporary = Path(temp)
        if web:
            archive = temporary / "observations"
            download(archive)
        exe = temporary / "electric_kernel"
        cmd = ["c++", "-std=c++17", "-O2", str(KERNEL), "-o", str(exe)]
        if sys.platform != "darwin":
            cmd.append("-lcrypto")
        subprocess.run(cmd, check=True)
        spheres = {key: read_sphere(archive, key, exe, temporary) for key in MANIFESTS}
    return {
        "release": RELEASE,
        "protocol_sha256": digest((HERE / "PROTOCOL.md").read_bytes()),
        "electric_kernel_sha256": digest(KERNEL.read_bytes()),
        "weak_unit_raw": 3,
        "spheres": spheres,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    origin = parser.add_mutually_exclusive_group(required=True)
    origin.add_argument("--archive", type=Path, help="observations directory of the release")
    origin.add_argument(
        "--download", action="store_true", help="read only the four small published inputs"
    )
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run(args.archive, args.download)
    path = HERE / "readings.json"
    if args.write:
        path.write_text(json.dumps(result, indent=2) + "\n")
    else:
        require(result == json.loads(path.read_bytes()), "Deposited readings differ")
    for name, r in result["spheres"].items():
        print(
            name,
            len(r["components"]),
            r["absolute_residual_thirds"],
            r["booked_gates"],
            r["arms"]["registered"]["fractional_bookings"],
            r["arms"]["whole_colour"]["changed_bookings"],
        )
