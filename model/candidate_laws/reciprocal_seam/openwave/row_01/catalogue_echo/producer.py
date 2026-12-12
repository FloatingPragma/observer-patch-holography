"""Bounded replay of the Level 1 C++ electric producer and a temporary control."""

from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
import struct
import subprocess
import sys
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[2]
MANIFEST = "af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3"
OLD = "charge[4]!=0 || charge[5]!=charge[6]"
NEW = "charge[4]+charge[5]!=charge[6]"


def check(test, name):
    if not test:
        raise ValueError(name)


def digest(data):
    return sha256(data).hexdigest()


def read(folder):
    mf = (folder / "manifest.json").read_bytes()
    check(digest(mf) == MANIFEST, "Level 1 manifest")
    run = json.loads(mf)
    base = folder / "material"
    tables = {}
    for name in (
        "electric-summary.json",
        "rows.u8",
        "neighbors.u32",
        "reverse.u8",
        "electric.i8",
    ):
        data = (base / name).read_bytes()
        check(digest(data) == run["files"]["level1/material/" + name]["sha256"], name)
        tables[name] = data
    summary = json.loads(tables["electric-summary.json"])
    code = (LAW / "coupled/electric_run.cpp").read_bytes()
    check(
        digest(code) == run["electric_kernel_sha256"] == summary["producer_sha256"],
        "producer",
    )
    check(
        run["seed"] == summary["seed"] == 2026120113
        and summary["shot"] == 0
        and run["owners"] == 80
        and run["release"] == "20261203-electric-seams-v1",
        "source",
    )
    return code.decode(), tables, summary


def inspect(tables, raw):
    rows = list(struct.iter_unpack("48B", tables["rows.u8"]))
    electric = list(struct.iter_unpack("8b", raw))
    peers = list(struct.iter_unpack("<3I", tables["neighbors.u32"]))
    reverse = list(struct.iter_unpack("3B", tables["reverse.u8"]))
    check(len(rows) == len(electric) == len(peers) == len(reverse) == 80, "lengths")
    strict, booked, copies = [], [], set()
    for i, (m, e) in enumerate(zip(rows, electric, strict=True)):
        divergence = 0
        for s, j in enumerate(peers[i]):
            t = reverse[i][s]
            status = m[4 + s] >> 4
            if status == 3:
                check(e[s] == -128, "absent")
                continue
            check(e[s] != -128 and e[s] == -electric[j][t], "facing primary records")
            divergence += e[s]
            if status == 1 and m[0] == 0:
                check(rows[j][0] == 2, "other end")
                strict.append([i, j, e[s], electric[i][6], electric[j][6]])
        check(divergence == e[6] - e[5], "Gauss change")
        if m[22] != 1:
            continue
        s = m[23]
        j = peers[i][s]
        t = reverse[i][s]
        f = electric[j]
        check(
            e[7] == s and f[7] == t and e[3] == -f[3] != -128 and e[4] == e[s] == -f[4],
            "booking copies and inverse",
        )
        step = e[3] - e[s]
        check(step == f[6] - e[6], "difference")
        booked.append([i, j, step])
        copies.update((i, j))
    check(len(strict) == 3 and len(booked) == 14 and len(copies) == 28, "coverage")
    check(
        copies == {i for i, e in enumerate(electric) if e[7] != -128},
        "unexpected bookings",
    )
    hist = Counter(abs(r[2]) for r in booked)
    return dict(
        strict=strict,
        booked=booked,
        absolute_steps={str(n): hist[n] for n in sorted(hist)},
    )


def run(archive):
    folder = archive / "level1"
    code, tables, summary = read(folder)
    check(code.count(OLD) == 1, "guard changed")
    alt = code.replace(OLD, NEW)
    tables_to_try = {"archive": summary["charge_thirds"]}
    for n in range(13):
        tables_to_try[f"split_{n}"] = [0, 4, 4, 4, -n, n - 12, -12]
    tables_to_try["half_colour"] = [0, -6, -6, -6, 0, -12, -12]
    tables_to_try["unbalanced"] = [0, 4, 4, 4, -1, -12, -12]
    results = {}
    with TemporaryDirectory() as scratch:
        root = Path(scratch)
        for tag, text in [("released", code), ("additive", alt)]:
            source = root / f"{tag}.cpp"
            source.write_text(text)
            executable = root / tag
            cmd = ["c++", "-std=c++17", "-O2", source, "-o", executable]
            if sys.platform != "darwin":
                cmd.append("-lcrypto")
            subprocess.run(cmd, check=True)
            accepted = []
            for name, q in tables_to_try.items():
                charge = root / "calibration.bin"
                charge.write_bytes(struct.pack("7b", *q))
                out = root / f"{tag}-{name}.i8"
                trial = subprocess.run(
                    [
                        executable,
                        folder / "material",
                        "80",
                        "implicit",
                        str(summary["seed"]),
                        "0",
                        charge,
                        out,
                    ],
                    capture_output=True,
                    text=True,
                )
                entry = results.setdefault(name, dict(table=q))
                entry[tag] = trial.returncode == 0
                if trial.returncode:
                    check(
                        trial.returncode == 1
                        and trial.stderr.strip()
                        == "electric_run: Unexpected seven-stock electric calibration",
                        "unexpected refusal",
                    )
                    continue
                accepted.append(name)
                raw = out.read_bytes()
                if name == "archive":
                    check(raw == tables["electric.i8"], "archive byte mismatch")
                if name == "split_0":
                    check(
                        all(
                            a == b if k % 8 == 7 or a == -128 else a == 4 * b
                            for k, ((a,), (b,)) in enumerate(
                                zip(
                                    struct.iter_unpack("b", raw),
                                    struct.iter_unpack("b", tables["electric.i8"]),
                                    strict=True,
                                )
                            )
                        ),
                        "scale",
                    )
                readings = inspect(tables, raw)
                counts = json.loads(trial.stdout)
                check(
                    counts["nonzero_strict_seams"]
                    == sum(s[2] != 0 for s in readings["strict"])
                    and counts["nonzero_booked_transfers"]
                    == sum(b[2] != 0 for b in readings["booked"]),
                    "counter",
                )
                if "output_sha256" in entry:
                    check(
                        entry["output_sha256"] == digest(raw),
                        "controls changed common readings",
                    )
                entry.update(output_sha256=digest(raw), counts=counts, **readings)
            expected = (
                {"archive", "split_0", "half_colour"}
                if tag == "released"
                else set(tables_to_try) - {"unbalanced"}
            )
            check(set(accepted) == expected, "unexpected acceptance set")
    check(results["half_colour"]["absolute_steps"].get("6", 0) > 0, "missing half step")
    check(
        all(s[3:] == [-6, -6] for s in results["split_6"]["strict"]),
        "missing half split",
    )
    return dict(
        manifest_sha256=MANIFEST,
        release=summary["release"],
        seed=summary["seed"],
        shot=summary["shot"],
        producer=digest(code.encode()),
        control=digest(alt.encode()),
        before=OLD,
        after=NEW,
        results=results,
    )


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("archive", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run(args.archive)
    file = HERE / "producer.json"
    text = json.dumps(result, indent=2) + "\n"
    if args.write:
        file.write_text(text)
    else:
        check(text == file.read_text(), "different receipt")
    for name, row in result["results"].items():
        print(
            name,
            row["released"],
            row["additive"],
            row.get("absolute_steps"),
            [b[2] for b in row.get("strict", [])],
        )
