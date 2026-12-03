"""Run the deposited coupled kernel on a native small sphere, using the archived v2 producer and deposited detector tables."""
from argparse import ArgumentParser
import json
import runpy

from hashlib import sha256
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from ..reciprocal_seam.coupled.native import GEOMETRY, PILOT_SEED, calibrated_table
from ..reciprocal_seam.coupled.geometry import topology, pilot_geometry
from ..reciprocal_seam.experiments.neutral_current.native_preparation import LEGACY_RELEASE
from .source import stage_sources, verified_blob


def main(argv=None):
    p = ArgumentParser(description=__doc__)
    p.add_argument('--level', type=int, choices=(1, 2), default=2)
    p.add_argument('--seed', type=int, default=PILOT_SEED)
    p.add_argument('--observer', type=int)
    p.add_argument('--round', type=int, choices=(0, 1, 2), default=2)
    p.add_argument('--source-checkout', type=Path, help='Explicit earlier RER checkout for a shallow clone')
    a = p.parse_args(argv)
    owners = 20 * 4**a.level
    if not 0 <= a.seed < 2**64:
        p.error('seed must fit in an unsigned 64-bit integer')
    if a.observer is not None and not 0 <= a.observer < owners:
        p.error('observer is outside the selected sphere')
    arrays = topology(a.level, pilot_geometry()["native_root"])[:3]
    with TemporaryDirectory(prefix="archived-coupled-") as scratch:
        work = Path(scratch)
        source_dir = stage_sources(work, a.source_checkout)
        source = source_dir / "coupled_run.cpp"
        decoder = source_dir / "coupled_decode.py"
        decoder.write_bytes(verified_blob(decoder.name, a.source_checkout))
        decode_record = runpy.run_path(str(decoder))["decode_record"]
        schema = json.loads(verified_blob("row_schema.json", a.source_checkout))
        for name, array in zip(GEOMETRY, arrays, strict=True):
            array.tofile(work / name)
        binary = work / "coupled_run"
        subprocess.run(["c++", "-O2", "-std=c++17", source, "-o", binary], check=True)
        subprocess.run([binary, "--geometry", work, "--owners", str(owners), "--seed", str(a.seed),
                        "--keys", "implicit", "--core", "all", "--tables", calibrated_table(work),
                        "--rows", work / "rows.u8", "--summary", work / "summary.json"], check=True)
        rows = (work / "rows.u8").read_bytes()
        summary = json.loads((work / "summary.json").read_bytes())
    result = {'release': LEGACY_RELEASE, 'level': a.level, 'rows_sha256': sha256(rows).hexdigest(),
              'summary': summary}
    if a.observer is not None:
        owner = a.observer
        graph, reverse, ports = arrays
        gateways = [{"owner": str(int(peer)), "local_port": int(ports[owner, slot]),
                     "peer_port": int(ports[peer, reverse[owner, slot]])}
                    for slot, peer in enumerate(graph[owner])]
        result['observer'] = {"owner": str(owner), "gateways": gateways,
                              "record": decode_record(rows[owner*48:(owner+1)*48], schema=schema, round_cut=a.round)}
    print(json.dumps(result, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
