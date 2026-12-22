"""Freeze the observable columns of the workspace's native Mamenas–Visser gravity receipts."""
import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[4]
SOURCE = ROOT.parent / "temp/mamenas_visser_gravity"
SNAPSHOT = HERE / "native_inputs.json"


def extract(source):
    names = ("clock-transfer.json", "geometry.json", "row26_stationarity/receipts.json")
    raw = {n: (source / n).read_bytes() for n in names}
    clock, geometry, regional = [json.loads(raw[n]) for n in names]
    arms = []
    for arm in clock["arms"]:
        arms.append({
            "source_z_probability": arm["source_z_probability"], "hand": arm["hand"],
            "port_banks": arm["port_banks"],
            "routes": [{"direction": x["route"], "gates": x["gates"]} for x in arm["gated"]],
        })
    radar = regional["radar"]
    def link(x):
        return {k: x[k] for k in ("trials", "ticks", "distance_interval", "exact_distance")}
    chambers = {t: {edge: link(x) for edge, x in c["links"].items()} for t, c in radar["chambers"].items()}
    return {
        "raw_sha256": {n: hashlib.sha256(raw[n]).hexdigest() for n in names},
        "origin": "oph-meta/temp/mamenas_visser_gravity",
        "clock": {"trains_per_gate": clock["trains_per_gate"], "arms": arms,
                  "allowed_rate_rectangle": clock["allowed_rate_rectangle"]},
        "screen_conformal_control": geometry["curvature"],
        "cell": {"source_chambers": chambers, "probe_change_link_2_3": link(radar["spectator_control_edge_23"]),
                 "source_entropy_slopes": regional["external_readers"]["entropy_slopes"],
                 "regional_seed": regional["seed"], "joint_risk": regional["familywise_risk"]},
    }


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--capture", action="store_true")
    group.add_argument("--verify", action="store_true")
    parser.add_argument("--source", type=Path, default=SOURCE)
    args = parser.parse_args()
    captured = extract(args.source)
    if args.capture:
        SNAPSHOT.write_text(json.dumps(captured, indent=2, allow_nan=False) + "\n")
    elif json.loads(SNAPSHOT.read_text()) != captured:
        raise SystemExit("Frozen receipt columns or source hashes differ")
    else:
        print("Native gravity receipt columns and hashes verified")
