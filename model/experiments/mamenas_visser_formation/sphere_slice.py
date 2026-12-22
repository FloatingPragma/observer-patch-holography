"""Generate Mamenas–Visser formation records in a finite sphere neighborhood."""

import argparse
from functools import cache
from hashlib import sha256
import json
from pathlib import Path
import sys

from model.candidate_laws.mamenas_visser import candidate as mv
from model.executable_model.spherical_carrier import SphericalCarrier
from .local import legacy_gateways, replay_records
from .reader import peer
from .reference import word

WIDE_SCHEME = "oph/mamenas-visser/formation-wide/v1"
LAST_LEGACY_LEVEL = 14
LAST_CERTIFIED_LEVEL = 202


def wide_word(seed, owner, tag):
    payload = (
        WIDE_SCHEME.encode()
        + b"\0"
        + seed.to_bytes(8, "big")
        + owner.to_bytes(52, "big")
        + tag.to_bytes(2, "big")
    )
    return int.from_bytes(sha256(payload).digest()[:8], "big")


def neighborhood(cfg, level, center, radius):
    """Map each included owner to its minimum gateway distance from center."""
    if radius < 0 or not 0 <= level <= LAST_CERTIFIED_LEVEL:
        raise ValueError("Use a nonnegative radius and a level from 0 to 202")
    if not 0 <= center < SphericalCarrier(level).cells:
        raise ValueError("Address outside the sphere")
    distances = {center: 0}
    front = {center}
    for distance in range(1, radius + 1):
        candidates = {
            peer(cfg, level, owner, slot)[0] for owner in front for slot in range(3)
        }
        front = {owner for owner in candidates if owner not in distances}
        if not front:
            break
        distances.update((owner, distance) for owner in front)
    return distances


def certified_gateways(cfg, level):
    from model.candidate_laws.mamenas_visser.openwave.gravity_geometry.row28_level.level202_gateway import (
        check,
    )

    data = json.loads((check.HERE / "inputs.json").read_bytes())
    check.verify_inputs(data)
    if (
        data["root_neighbors"] != cfg["root_neighbor"]
        or data["root_reverse_slots"] != cfg["root_reciprocal_slot"]
    ):
        raise ValueError("Formation protocol and certified sphere root tables differ")
    sphere = check.Sphere(data)
    # The certificate's class-level caches assume a one-shot process. Keep
    # each slice's cached geometry with that slice in a long-running session.
    for name in ("peer", "triangle", "center", "assign"):
        method = getattr(check.Sphere, name).__wrapped__.__get__(sphere)
        setattr(sphere, name, cache(method))

    @cache
    def gateways(owner):
        cert = sphere.assign(level, owner)
        if any(len(ports) != 1 for ports in cert["possible"]):
            raise ArithmeticError(
                f"Unresolved gateway choices at owner {owner}: {cert['possible']}"
            )
        return tuple(ports[0] for ports in cert["possible"])

    return gateways


def form_slice(cfg, level, center, radius, *, sim=None):
    """Return the shared two-sweep records used by the native donor instruments."""
    distances = neighborhood(cfg, level, center, radius)
    if (
        cfg["schema"] != "oph.mamenas_visser.screen_formation.v1"
        or cfg["external_visits"] != 4
        or tuple(tuple(edge) for edge in cfg["internal_seams"]) != tuple(mv.LABELLING)
    ):
        raise ValueError("Expected the native primary two-sweep formation protocol")
    if level <= LAST_LEGACY_LEVEL:
        if sim is not None:
            sys.path.insert(0, str(sim.resolve()))
        from oph_model_sim import bigboard, boards

        gateways, _ = legacy_gateways(cfg, boards, bigboard, level)
        scheme, word_at = "legacy SplitMix64", word
    else:
        gateways = certified_gateways(cfg, level)
        scheme, word_at = WIDE_SCHEME, wide_word
    tape, first_owners = replay_records(
        cfg, level, sorted(distances), gateways, word_at
    )
    records = []
    for owner, fields in tape.items():
        contacts = []
        for slot, pair in enumerate(fields["gates"]):
            other, back = peer(cfg, level, owner, slot)
            contacts.append(
                {
                    "port": pair & 15,
                    "peer_cell": other,
                    "peer_port": pair >> 4,
                    "peer_slot": back,
                }
            )
        records.append(
            {
                "cell": owner,
                "distance": distances[owner],
                "peers": contacts,
                "cell_bytes_hex": {kind: data.hex() for kind, data in fields.items()},
            }
        )
    return {
        "level": level,
        "center": center,
        "radius": radius,
        "addressed_draws": scheme,
        "first_sweep_owners": first_owners,
        "gateway_owners": gateways.cache_info().currsize,
        "records": records,
    }


def json_addresses(result):
    """Keep decimal owner labels exact when loaded into JavaScript clients."""
    records = []
    for rec in result["records"]:
        peers = [{**c, "peer_cell": str(c["peer_cell"])} for c in rec["peers"]]
        records.append({**rec, "cell": str(rec["cell"]), "peers": peers})
    return {**result, "center": str(result["center"]), "records": records}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "protocol", type=Path, help="The formation archive's protocol.json"
    )
    parser.add_argument("level", type=int)
    parser.add_argument("center", type=int, help="Decimal native owner address")
    parser.add_argument(
        "--radius", type=int, default=1, help="Gateway hops of reported cells"
    )
    parser.add_argument("--sim", type=Path, help="Simulator checkout for levels 0–14")
    args = parser.parse_args()
    try:
        result = form_slice(
            json.loads(args.protocol.read_bytes()),
            args.level,
            args.center,
            args.radius,
            sim=args.sim,
        )
    except (ArithmeticError, ValueError) as exc:
        parser.exit(1, f"Slice refused. {exc}\n")
    print(json.dumps(json_addresses(result), indent=2))


if __name__ == "__main__":
    main()
