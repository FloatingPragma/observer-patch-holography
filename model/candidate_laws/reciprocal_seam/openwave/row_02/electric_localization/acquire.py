"""Replay the electric settlement in two buffered cuts of the same Level 202 core."""

import argparse
import gzip
import json
import subprocess
from collections import deque
from hashlib import file_digest
from pathlib import Path

import numpy as np

from model.candidate_laws.reciprocal_seam.electric_archive import acquire


LAW = Path(__file__).resolve().parents[3]
MISSING = 2**32 - 1
SOURCE_SHA256 = {
    "coupled/coupled_run.cpp": "18e3153e4cdb4ee1e436a6807e6e43aa17cc34e5f7e7bee6fe30abab2518ebc1",
    "coupled/electric_run.cpp": "de9c49ec42ac42407e5ae7b99769b1100e94c415451c8d6a29e5190f2e3c27e5",
    "coupled/boundary_closure.hpp": "9cceed1615df16993ec3b632e64040dcf1f35420dfbe9241aca5100e2efaa711",
}


def digest(path):
    with path.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def replay(source, mouths, certificate, output):
    hashes = json.loads(certificate.read_text())["inputs_sha256"]
    if any(digest(LAW / name) != expected for name, expected in SOURCE_SHA256.items()):
        raise ValueError("Load the exact production source from the 3 December electric release")
    output.mkdir(parents=True)
    for name in ('geometry.json', 'keys.u64', 'neighbors.u32', 'reverse.u8'):
        if digest(source / name) != hashes[name]:
            raise ValueError(f'Historical geometry differs: {name}')
    assert digest(mouths) == '5f07ac87c246cc62f26a0b125177d05d791979f4dbe4ed4598cd91efe39578a9'
    g = json.loads((source / 'geometry.json').read_text())
    size = g['owners']
    keys = np.memmap(source / 'keys.u64', '<u8', 'r', shape=size)
    all_peers = np.memmap(source / 'neighbors.u32', '<u4', 'r', shape=(size, 3))
    all_reverse = np.memmap(source / 'reverse.u8', 'u1', 'r', shape=(size, 3))
    all_ports = np.memmap(mouths, 'u1', 'r', shape=(size, 3))
    start = g['center_index']
    assert int(keys[start]) + int(g['address_base']) == int(g['center'])
    distance = {start: 0}
    todo = deque([start])
    while todo:
        home = todo.popleft()
        if distance[home] >= 192:
            continue
        for peer in all_peers[home].tolist():
            assert peer != MISSING
            if peer not in distance:
                distance[peer] = distance[home] + 1
                todo.append(peer)

    tables = output / 'tables.bin'
    tables.write_bytes(gzip.decompress((LAW/'coupled/tables.bin.gz').read_bytes()))
    assert digest(tables) == '7537d4f64fd7e4e39cc2ed1dc9587b0639efaa67f6c8f4ee206e61fcf82be13a'
    compiler = ['c++','-O3','-std=c++17',LAW/'coupled/coupled_run.cpp','-o',output / 'settle']
    subprocess.run(compiler, check=True)

    for batch in (128, 192):
        ids = sorted(i for i, d in distance.items() if d <= batch)
        mapper = {i: local for local, i in enumerate(ids)}
        peers = np.array([[mapper.get(peer,MISSING) for peer in all_peers[i].tolist()] for i in ids],
                         dtype='<u4')
        reverse = all_reverse[ids].copy()
        reverse[peers == MISSING] = 255
        core = np.array([distance[i]<=32 for i in ids], dtype='u1')
        for seed in (2026120202, 2026120302):
            out = output / f'r{batch}-s{seed}'
            out.mkdir(exist_ok=False)
            geometry = {'level': 202, 'owners': len(ids), 'core': int(core.sum()), 'core_radius': 32,
                        'halo_rings': batch-32, 'address_base': g['address_base'], 'center': g['center'],
                        'center_index':mapper[start], 'original_geometry_sha256':hashes['geometry.json'],
                        'producer': SOURCE_SHA256}
            (out/'geometry.json').write_text(json.dumps(geometry,indent=2)+'\n')
            peers.tofile(out/'neighbors.u32')
            reverse.tofile(out/'reverse.u8')
            all_ports[ids].tofile(out/'ports.u8')
            keys[ids].tofile(out/'keys.u64')
            core.tofile(out/'core-mask.u8')
            subprocess.run([output / 'settle','--geometry',out,'--owners',str(len(ids)),
                            '--seed',str(seed),'--keys',out/'keys.u64','--core',out/'core-mask.u8',
                            '--tables',tables,'--rows',out/'rows.u8','--summary',out/'summary.json'],check=True)
            report = acquire(out,seed)
            print(out.name, geometry['owners'], geometry['core'], report['electric_sha256'], flush=True)

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("geometry", type=Path, help="Versioned radius-3000 material directory")
    parser.add_argument("mouths", type=Path, help="Certified ports.u8")
    parser.add_argument("certificate", type=Path, help="Historical Level 202 material certificate")
    parser.add_argument("output", type=Path, help="New replay directory")
    args = parser.parse_args()
    replay(args.geometry, args.mouths, args.certificate, args.output)
