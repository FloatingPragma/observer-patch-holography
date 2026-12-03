"""Cross a source-local electric drive with stock removal and a Level 202 ruler test."""

import argparse
import json
from math import acos, degrees, pi, sqrt
from pathlib import Path
import subprocess

import numpy as np

from model.executable_model.carrier import CELL_SEAMS
from ...level202_observer import file_hash
from ...spacetime.rank_attachment import PORT_SHA, slow_gram
from .native_flight_timing import FOOTPRINT, PARTNER, SOURCE, V3, require


HERE = Path(__file__).resolve().parent
RECEIPT = HERE / 'flight-baseline-test.json'

# The production material-wave exports implement the one-lower-stock sector.
# Only the two source-cell ports have amplitude at launch in this test.
WASM_READ = r'''
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
const params = JSON.parse(readFileSync(0, 'utf8'));
const a = (await WebAssembly.instantiate(readFileSync(process.argv[1]))).instance.exports;
const all = [];
for (const sign of [0, 1, -1]) {
  assert(a.material_reset(params.sites));
  for (let i = 0; i < params.sites; ++i) assert(a.material_edge(i,(i+1)%params.sites,1));
  const norm = Math.SQRT1_2;
  assert(a.material_prepare(params.anchor,norm,0));
  assert(a.material_prepare(params.emitter,norm*Math.cos(sign*Math.PI/2),norm*Math.sin(sign*Math.PI/2)));
  assert(a.material_seal());
  const arm = [];
  for (let t = 0; t < params.epochs; ++t) {
    if(t) assert(a.material_step(params.step));
    arm.push(params.detectors.map(i=>a.material_component(i,0)**2+a.material_component(i,1)**2));
  }
  all.push(arm);
}
console.log(JSON.stringify(all));
'''


def compare_ruler(gram):
    """Two inequivalent Euclidean placements, even granting local unit bars and angles."""
    d = 1 / sqrt(5)
    require(np.allclose(gram, -d, atol=1e-12, rtol=0), 'Different mouth-angle data in the six-cycle')
    r = sqrt(2 * (1 + d) / 3)
    h = sqrt(1 - r*r) / 2
    theta = np.arange(6) * pi / 3
    chair = np.array([r*np.cos(theta), r*np.sin(theta), h*(-1)**np.arange(6)]).T
    b, a, c = .5, .5 + d, sqrt((1 + d) / 2)
    z = sqrt((1-d) / 2 - d*d)
    boat = np.array([(a, 0, z), (b, c, 0), (-b, c, 0), (-a, 0, z), (-b, -c, 0), (b, -c, 0)])

    def validate(coords, opposite):
        prev = np.roll(coords, 1, axis=0) - coords
        nex = np.roll(coords, -1, axis=0) - coords
        np.testing.assert_allclose(np.linalg.norm(nex, axis=1), 1, atol=1e-12)
        np.testing.assert_allclose(np.einsum('ij,ij->i', prev, nex), gram, atol=1e-12)
        lengths = np.linalg.norm(coords[1:4] - coords[0], axis=1)
        np.testing.assert_allclose(lengths, [1, sqrt(2+2*d), opposite], atol=1e-12)
        turn_cos = (nex[0] @ nex[2] - d*d) / (1-d*d)
        turn = degrees(acos(float(np.clip(turn_cos, -1, 1))))
        require(abs(lengths[2]**2 - (3+4*d+2*(d*d+(1-d*d)*turn_cos))) < 1e-12,
                'One-axis cross-cell comparison failed to predict the far chord')
        return {'station_coordinates': np.round(coords, 12).tolist(),
                'source_to_one_two_three_hop_station': np.round(lengths, 12).tolist(),
                'angle_between_first_and_third_edges_after_projection_normal_to_middle_edge_degrees':
                    round(turn, 5)}

    return {
        'scope': 'Grant Euclidean distances, rest, unit seam lengths and angles from the slow port response. '
                 'Neither fit uses wave arrival data. These are placements of the selected six-cycle only.',
        'turn_between_two_outgoing_mouths_degrees': round(degrees(acos(-d)), 9),
        'common_two_step_chord_exact': 'sqrt(2+2/sqrt(5))',
        'chair_opposite_chord_exact': 'sqrt(3+2/sqrt(5))',
        'boat_opposite_chord_exact': '1+2/sqrt(5)',
        'chair': validate(chair, sqrt(3+2*d)),
        'boat': validate(boat, 1+2*d),
    }


def measure_stock(kernel, *, n, emitter, anchor, detectors):
    epochs, step = 49, 0.25
    raw = subprocess.check_output(['node', '--input-type=module', '-e', WASM_READ, kernel],
                                  input=json.dumps(dict(sites=n, emitter=emitter, anchor=anchor,
                                                        detectors=detectors, epochs=epochs, step=step)), text=True)
    clicks = np.asarray(json.loads(raw))
    # Independent spectral prediction from H=sum (I-SWAP)/2 in this sector.
    h = np.eye(n) - .5*(np.roll(np.eye(n), 1, axis=0) + np.roll(np.eye(n), -1, axis=0))
    e, basis = np.linalg.eigh(h)
    phases = np.exp(-1j * np.outer(step * np.arange(epochs), e))
    pred = []
    for arm in (0, 1, -1):
        initial = np.zeros(n, dtype=complex)
        initial[anchor] = 1/sqrt(2)
        initial[emitter] = np.exp(1j*arm*pi/2)/sqrt(2)
        pred.append(abs((phases * (basis.T @ initial)) @ basis[detectors].T)**2)
    np.testing.assert_allclose(clicks, pred, atol=2e-12, rtol=0)
    require(np.all(clicks[:, 0, :] == 0), 'A receiver contains stock at launch')
    delta = clicks[1] - clicks[2]
    strongest = np.argmax(abs(delta), axis=0)
    require(np.min(abs(delta[strongest, np.arange(len(detectors))])) > .01,
            'Crossed detector lacks sensitivity on the stock control')
    threshold_readouts = {}
    for threshold in (.001, .01, .05):
        first = [np.flatnonzero(abs(delta[:, i]) >= threshold) for i in range(len(detectors))]
        threshold_readouts[str(threshold)] = [step * int(x[0]) if len(x) else None for x in first]
    return {
        'clock': 'Driven collider exposures, not receiver proper time',
        'exposures': (step * np.arange(epochs)).tolist(),
        'source_words_in_order': ['idle', 'plus_quarter_turn', 'minus_quarter_turn'],
        'receiver_click_probabilities_by_word_epoch_and_port': np.round(clicks, 12).tolist(),
        'strongest_signed_contrasts_by_receiver': [[float(step*t), *np.round(clicks[:, t, i], 12).tolist()]
                                                   for i, t in enumerate(strongest)],
        'first_sample_exposure_at_selected_absolute_contrast_thresholds': threshold_readouts,
    }


def stock_removed(n):
    # Each edge is native exchange. The zero-lower-stock sector contains one
    # vector. Transport and the electric source operation fix that vector.
    dressed = np.array([1, 0], dtype=int)
    pair = np.kron(dressed, dressed)
    swap = np.eye(4, dtype=int)[[0, 2, 1, 3]]
    q = np.diag([0, -1])
    require(not np.any((np.eye(4, dtype=int) - swap) @ pair) and not np.any(q @ dressed),
            'Blank preparation has a nontrivial drive or exchange')
    return {'scope': 'Exact zero-lower sector of the same weak exchange and electric turn, '
                     'verified edgewise. The material-wave Wasm export represents only the one-lower sector.',
            'rank_of_sector': 1, 'number_of_checked_exchange_edges': n,
            'source_words_change_any_receiver_distribution': False,
            'tagged_arrival_detected': False}


def run(material, mouths_file, ldc):
    release = json.loads((V3 / 'runs/level202-r3000/level202-central.json').read_text())
    pins = {name: release['inputs_sha256'][name] for name in
            ('keys.u64', 'rows.u8', 'neighbors.u32', 'reverse.u8', 'core-mask.u8')}
    for name, digest in pins.items():
        require(file_hash(material / name) == digest, f'Changed material input: {name}')
    require(file_hash(mouths_file) == PORT_SHA, 'Changed native mouth survey')
    size = release['buffered_owners']
    keys = np.memmap(material/'keys.u64', dtype='<u8', shape=(size,), mode='r')
    links = np.memmap(material/'neighbors.u32', dtype='<u4', shape=(size, 3), mode='r')
    back = np.memmap(material/'reverse.u8', dtype='u1', shape=(size, 3), mode='r')
    opened = np.memmap(material/'rows.u8', dtype='u1', shape=(size, 48), mode='r')
    core = np.memmap(material/'core-mask.u8', dtype='u1', shape=(size,), mode='r')
    mouths = np.memmap(mouths_file, dtype='u1', shape=(size, 3), mode='r')
    path_file = ldc/'data/colour-routes.json'
    kernel = ldc/'engine/material-wave.wasm'
    route, = [r for r in json.loads(path_file.read_text())['routes']
              if (r['board'], r['fixture'], r['length']) == ('l202', FOOTPRINT, 24)]
    sites = route['sites']
    n = len(sites)
    emitter, = [i for i, r in enumerate(sites) if (r['station'], r['port']) == (SOURCE, 8)]
    anchor = (emitter - 1) % n
    require(sites[anchor]['station'] == SOURCE and sites[anchor]['slot'] is None,
            'Reference stock is not inside the source')
    station_loop = [r['station'] for i, r in enumerate(sites) if r['station'] != sites[i-1]['station']]
    require(len(station_loop) == len(set(station_loop)) == 6 and station_loop[:2] == [SOURCE, PARTNER],
            'Different ring or launch route')
    ix = {station: int(keys.searchsorted(station)) for station in station_loop}
    require(all(i < size and keys[i] == station and core[i] == opened[i,47] == 1 for station, i in ix.items()),
            'Incomplete local archives')
    internal = {frozenset(edge) for edge in CELL_SEAMS}
    gateway_records = {}
    for a, b in zip(sites, [*sites[1:], sites[0]], strict=True):
        i, j = ix[a['station']], ix[b['station']]
        p, q = a['port'], b['port']
        if i == j:
            require(frozenset((p, q)) in internal, 'Unbooked internal hop')
            continue
        u, v = a['slot'], b['slot']
        require(u in range(3) and v in range(3) and links[i,u] == j and links[j,v] == i
                and back[i,u] == v and back[j,v] == u and mouths[i,u] == p and mouths[j,v] == q
                and ((int(opened[i,7]) >> u) & 1) and ((int(opened[j,7]) >> v) & 1),
                'Ring seam failed reciprocal enrollment or mouth survey')
        gateway_records[a['station'], b['station']] = [u, p, v, q]
    exact_gram = slow_gram()
    inner = []
    for prev, now, nex in zip(station_loop[-1:]+station_loop[:-1], station_loop,
                              station_loop[1:]+station_loop[:1], strict=True):
        inner.append(exact_gram[gateway_records[prev,now][3], gateway_records[now,nex][1]])
    detector_indices = [next(i for i, r in enumerate(sites) if r['station'] == key) for key in station_loop[1:4]]
    ring_seams = {frozenset((a, b)) for a, b in gateway_records}
    chart_records = []
    for key, i in ix.items():
        if opened[i, 22] == 1:
            peer = int(keys[links[i, opened[i, 23]]])
            chart_records.append({'owner': key, 'receiver': peer, 'chart': int(opened[i, 24]),
                                  'on_this_ring': frozenset((key, peer)) in ring_seams})
    return {
        'schema': 'reciprocal-seam-v3.flight-baseline-test.v1',
        'footprint': FOOTPRINT,
        'ring_stations': station_loop,
        'ring_gateway_pairs_in_order': [[a, b, *rec] for (a, b), rec in gateway_records.items()],
        'native_terminal_chart_records_on_or_off_ring': chart_records,
        'launch_port_and_local_reference': [sites[emitter], sites[anchor]],
        'receiving_ports': [sites[i] for i in detector_indices],
        'survey': compare_ruler(inner),
        'one_moving_stock_positive_control': measure_stock(kernel, n=n, emitter=emitter, anchor=anchor,
                                                            detectors=detector_indices),
        'stock_removed': stock_removed(n),
        'native_proper_time_at_a_carrier_free_arrival': None,
        'independently_identified_physical_far_baseline': None,
        'speed_in_the_reconstructed_volume': None,
        'input_sha256': {**pins, 'ports.u8': PORT_SHA, 'collider_routes': file_hash(path_file),
                         'collider_material_wave_kernel': file_hash(kernel)},
    }


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('material', type=Path)
    parser.add_argument('mouths_file', type=Path, help='Native surveyed ports.u8')
    parser.add_argument('ldc_data_root', type=Path, help='LDC docs/LSS directory')
    parser.add_argument('--verify', action='store_true')
    args = parser.parse_args()
    result = run(args.material, args.mouths_file, args.ldc_data_root)
    if args.verify:
        require(result == json.loads(RECEIPT.read_text()), 'Changed flight baseline receipt')
    else:
        print(json.dumps(result, indent=2))
