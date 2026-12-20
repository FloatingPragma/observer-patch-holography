"""Validate signed, delivered records, then compute physical comparisons."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
import platform
import numpy as np
from ..chime import delivery, ports, sphere
from ..chime.replay import decode_ports
from . import audit_record, candidate, certificate, cutoff, dispersion, meters, source

ROOT = Path(__file__).parent


def load(path):
    return json.loads(path.read_text())


def hashes():
    return {
        file.relative_to(ROOT).as_posix(): sha256(file.read_bytes()).hexdigest()
        for folder in ("records", "wave")
        for file in sorted((ROOT / folder).rglob("*"))
        if file.suffix in (".json", ".npz", ".npy")
    }


def replay(level):
    folder = ROOT / "records" / str(level)
    log = load(folder / "home.json")
    n = len(log["faces"])
    source_checks = source.audit(log)
    if sphere.settle(level, log["seed"]) != log:
        raise ValueError("load replay failed")
    with np.load(folder / "meter.npz") as data, np.load(folder / "counts.npz") as counts:
        raw = dict(data)
        other = delivery.audit(log, raw, n - 1)[2]
        result, (received, tape, basis, fit) = candidate.observe(
            log, raw, counts, 0, 520 + level
        )
    if other["payload_sha256"] != result["receipt"]["payload_sha256"]:
        raise ValueError("observers disagree")
    stored = load(folder / "header.json")
    if stored["header"] != result["header"]:
        raise ValueError("inconsistent preparation reading")
    for key, value in stored["sampler"].items():
        np.testing.assert_allclose(result["sampler"][key], value, rtol=1e-6, atol=1e-9)
    j = result["header"]["J"]
    ranks = log["ballots"].copy()
    ranks[-1] = ranks[0]
    controls = dict(
        duplicate=audit_record.announce(log, j, ranks=ranks),
        unprepared=audit_record.announce(log, j, ready=False),
    )
    if any(flag["valid"] or flag["J"] != j for flag in controls.values()):
        raise ValueError("invalid record lost or approved")
    hot = meters.read(received, tape, basis, prior=1.5 + np.sqrt(2))
    ratio = audit_record.hot_check(fit, hot)
    if ratio["absolute_discrepancy"] > 1e-6:
        raise ValueError("number tilted likelihood failed")
    seal = dict(cell=0, records_sha256=log["records_sha256"], pass_count=log["passes"])
    port = ports.audit(seal)
    return dict(
        level=level,
        homes=n,
        passes=log["passes"],
        strict=log["strict_repairs"],
        last_flags=log["stop_flags"][-1],
        control_pairs=log["control"]["unresolved_pairs"],
        source=source_checks,
        second_receiver=other,
        header_controls=controls,
        likelihood=ratio,
        cutoff=cutoff.audit(level),
        dispersion=dispersion.audit(log),
        ports=decode_ports(port),
        **result,
    )


def run():
    return dict(
        payloads=hashes(),
        levels=[replay(i) for i in range(4)],
        hermite=audit_record.small_control(),
        certificate=certificate.audit(),
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    output = ROOT / "results.json"
    if not args.write and hashes() != load(output)["payloads"]:
        raise ValueError("a recorded input has changed")
    result = run()
    if args.write:
        result["environment"] = dict(
            python=platform.python_version(), numpy=np.__version__
        )
        output.write_text(
            json.dumps(
                result,
                allow_nan=False,
                indent=2,
                sort_keys=True,
                default=lambda x: x.item(),
            )
            + "\n"
        )
    for row in result["levels"]:
        print(row["homes"], row["header"], row["analysis"], row["likelihood"])


if __name__ == "__main__":
    main()
