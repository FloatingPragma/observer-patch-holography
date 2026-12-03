"""Audit original particle-assay receipts that can be matched to a sealed v3 journal."""
import argparse
import json
import math
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

import numpy as np

from model.candidate_laws.reciprocal_seam.complete_journal import base_records
from model.candidate_laws.reciprocal_seam.level202_observer import file_hash
from model.candidate_laws.reciprocal_seam_history.experiments.higgs_response import native as weak
from model.candidate_laws.reciprocal_seam.experiments.neutral_current.native_preparation import (
    TABLE_HASH, build_table)
from .source_intervention import measure as paired_experiment

HERE = Path(__file__).resolve().parent
RUNS = HERE.parent / 'runs'
# The existing neutral-current scripts share their standalone import directory.
sys.path.insert(0, str(HERE.parents[0] / 'experiments/neutral_current'))
from q_projection import native_weights, ANALYZERS
sys.path.pop(0)
CONTRACT_SHA = '47142f2e53356f9c666491bf70c4db7a6f43ec3b7bd517f56237e36fa0317cb8'


def face(graph, reverse, rows, owner, slot):
    """Walk the oriented native face and read the agreed signed sharp collars."""
    first = (owner, slot)
    edges = []
    for _ in range(6):
        peer = int(graph[owner,slot])
        back = int(reverse[owner,slot])
        a = int(rows[owner,4+slot])
        b = int(rows[peer,4+back])
        assert a>>4 == b>>4 and (a&3) == ((b>>2)&3) and ((a>>2)&3) == (b&3)
        increment = ((a&3) - ((a>>2)&3))//2 if a>>4 == 1 else 0
        edges.append([owner,peer,increment])
        owner, slot = peer, (back+1)%3
        if (owner,slot) == first and len(edges) in (5,6):
            return edges
    raise ValueError('Gateway face did not close in the native cyclic order')


def measured_contour(owner, graph, reverse, rows):
    slot = int(rows[owner,3])
    partner = int(graph[owner,slot])
    receiver = int(graph[owner,rows[owner,23]])
    if receiver == partner:
        return None
    faces = [face(graph, reverse, rows, owner, slot),
             face(graph, reverse, rows, partner, int(reverse[owner,slot]))]
    if any(any(edge[2] for edge in boundary[1:]) for boundary in faces):
        return None
    outer = faces[0][1:] + faces[1][1:]
    assert all(edge[1] == nxt[0] for edge,nxt in zip(outer,outer[1:]+outer[:1]))
    assert sorted(sum(edge[2] for edge in f) for f in faces) == [-1,1]
    return {'source':owner, 'partner':partner, 'receiver':receiver,
            'two_faces':faces, 'outer_edges':outer, 'outer_sum':sum(edge[2] for edge in outer)}


def electromagnetic(contract, totals, clicks):
    weights, diagonal = native_weights()
    setting = np.arange(1,25).reshape(12,2)
    factor = 2*(3+2*math.cos(math.pi/6))*math.sin(math.pi/6)/25
    result = {}
    for name in ('Y','Q'):
        w = weights[name]
        contrasts = {}
        for label in ANALYZERS:
            axis = contract['analyzers'].index(label)
            n, k = totals[setting,axis], clicks[setting,axis]
            assert np.all(n > 0) and np.all(k <= n)
            frequencies = k/n
            measured = float(w @ (frequencies[:,0] - frequencies[:,1]))
            # 2 directions x 12 registered blades in this measured population.
            radius = math.sqrt(math.log(2 * 2*len(ANALYZERS)/.05)*np.sum(w[:,None]**2/n)/2)
            predicted = (diagonal[name][int(label[0])] - diagonal[name][int(label[3])])*factor if '-' in label else 0.
            contrasts[label] = {'admissions':int(n.sum()), 'measured':measured,
                                'interval95_family':[measured-radius, measured+radius],
                                'registered_expectation':predicted}
        result[name] = contrasts
    return result


def audit(directory, contract):
    base, _, summary = base_records(directory)
    receipt = json.loads((RUNS/'level10-observer0.json').read_text())
    n = base['owners']
    assert base['rows_sha256'] == receipt['native_input_provenance']['rows_sha256']
    assert receipt['closure_certified'] and receipt['observer_native_address'] == '0'
    journal = RUNS/receipt['journal']
    assert file_hash(journal) == receipt['journal_file_sha256']
    with np.load(journal, allow_pickle=False) as archive:
        keys = np.cumsum(archive['offset_delta'], dtype='<u8')
        versions = np.cumsum(archive['version_delta'], dtype='<i4')
        packed = archive['port_and_load']
    rows = np.memmap(directory/'rows.u8',dtype='u1',mode='r',shape=(n,48))
    graph = np.memmap(directory/'neighbors.u32',dtype='<u4',mode='r',shape=(n,3))
    reverse = np.memmap(directory/'reverse.u8',dtype='u1',mode='r',shape=(n,3))
    trials = contract['trials']
    # Map a booked port in the receiver frame back to its source chart before pooling.
    lookup = {tuple(tuple(step) for step in word):i for i,word in enumerate(trials)}
    inv_trial = np.empty((120,len(trials)),dtype='u1')
    for g, perm in enumerate(contract['chart_action_order']):
        to_source = np.argsort(perm)
        inv_trial[g] = [lookup[tuple((int(to_source[p]),sign) for p,sign in word)] for word in trials]
    held_n = np.zeros((len(trials),24), dtype='i8')
    held_plus = np.zeros_like(held_n)
    aligned = np.zeros((len(trials),3), dtype='i8')
    equal = np.zeros_like(aligned)
    counts = dict(held_assays=0, formed_pair_assays=0, formed_endpoints=0, formed_active_to_third=0,
                  acquired_source_slot_copies=0, paired_original_sign_records=0,
                  idle_aligned=0, idle_aligned_opposite=0, idle_cross=0, idle_cross_equal=0)
    contour = None
    for start in range(0,len(keys),100000):
        end = min(len(keys),start+100000)
        ids = keys[start:end]
        block = rows[ids]
        assert np.array_equal(block[:,0],packed[start:end]%4)
        assert np.all(block[:,47] == 1)
        counts['formed_endpoints'] += int(np.count_nonzero(block[:,2] == 2))
        acquired = block[:,22] == 1
        active = ids[acquired]
        mat = block[acquired]
        assert np.all((mat[:,2] == 1)|(mat[:,2] == 2))
        dest = graph[active,mat[:,23]]
        back = reverse[active,mat[:,23]]
        held_mask = mat[:,2] == 1
        raw = np.where(held_mask, mat[:,31], mat[:,35]&1)
        corr = np.where(held_mask, mat[:,32], mat[:,36]&1)
        expected = np.where(held_mask,8,16) | (raw<<1) | corr
        assert np.array_equal(rows[dest,37+back], expected)
        counts['acquired_source_slot_copies'] += len(active)
        held = mat[held_mask]
        counts['held_assays'] += len(held)
        setting = inv_trial[held[:,24],held[:,29]].astype('i4') * 24 + held[:,30]
        held_n += np.bincount(setting, minlength=held_n.size).reshape(held_n.shape)
        held_plus += np.bincount(setting[held[:,32] == 1], minlength=held_n.size).reshape(held_n.shape)

        formed, sources = mat[~held_mask], active[~held_mask]
        partner = graph[sources,formed[:,3]]
        assert np.all(graph[partner,rows[partner,3]] == sources) and np.all(rows[partner,2] == 2)
        assert np.all(rows[partner,45] == formed[:,34]//4)
        assert np.all(rows[partner,46] == (formed[:,35]>>1) | ((formed[:,36]>>1)<<1))
        counts['formed_pair_assays'] += len(formed)
        counts['paired_original_sign_records'] += len(partner)
        counts['formed_active_to_third'] += int(np.count_nonzero(partner != dest[~held_mask]))
        if contour is None:
            for owner in sources:
                contour = measured_contour(int(owner),graph,reverse,rows)
                if contour is not None:
                    break
        axis = formed[:,34]%4
        parallel = axis == formed[:,34]//4
        outcome_equal = formed[:,36]>>1 == formed[:,36]&1
        idle = formed[:,29] == 0
        for name,mask in [('idle_aligned',parallel),('idle_aligned_opposite',parallel & ~outcome_equal),
                          ('idle_cross',~parallel),('idle_cross_equal',~parallel & outcome_equal)]:
            counts[name] += int(np.count_nonzero(mask & idle))
        panel = parallel & (formed[:,24] == weak.CHART)
        indices = formed[panel,29].astype('i4')*3 + axis[panel]
        aligned += np.bincount(indices,minlength=aligned.size).reshape(aligned.shape)
        equal += np.bincount(indices[outcome_equal[panel]],minlength=equal.size).reshape(equal.shape)
    assert counts['formed_endpoints']%2 == 0 and len(keys) == receipt['origin_count']
    counts['formed_strict_pairs_in_enrolled_component'] = counts['formed_endpoints']//2
    for key in ('source','partner','receiver'):
        owner = contour[key]; idx = np.searchsorted(keys,owner)
        assert int(keys[idx]) == owner
        contour[key+'_journal_reading_at_owner_0'] = {
            'version':int(versions[idx]), 'initial_load':int(packed[idx]%4), 'receiving_slot':int(packed[idx]//4)}
    frame, norm = weak.weak_space()
    scalar = {name: weak.estimate(aligned,equal,ids,pred) for name,ids,pred in weak.groups(trials,frame,norm)}
    return {'release':receipt['release'], 'material_release':base['release'], 'level':10, 'seed':base['seed'],
            'sphere_owners':n, 'journal_receiver':0, 'journal_members':len(keys),
            'journal_productive_versions':receipt['last_exact_version'], 'journal_file_sha256':file_hash(journal),
            'rows_sha256':base['rows_sha256'], 'detector_table_sha256':TABLE_HASH,
            'calibration_contract_sha256':CONTRACT_SHA,
            'whole_sphere_native_material':{'strict_seams':summary['strict_all_owners'],
                                            'acquisitions':summary['core_probe_status_counts'][1]},
            'matched_source_material_census':counts, 'electromagnetic_projection':electromagnetic(contract, held_n,held_plus),
            'pooled_original_weak_pair_scalar_chart30':scalar,
            'first_eligible_isolated_collar_with_third_receiver_in_native_address_order':contour}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('material_directory',type=Path)
    parser.add_argument('--tables',type=Path,help='directory with tables.bin and table-contract.json')
    parser.add_argument('--output',type=Path,default=HERE)
    args = parser.parse_args()
    args.output.mkdir(parents=True,exist_ok=True)
    with TemporaryDirectory(prefix='oph-v3-particle-') as tmp:
        work = Path(tmp)
        table_dir = args.tables or work
        table = table_dir/'tables.bin' if args.tables else build_table(work)
        contract_path = table_dir/'table-contract.json'
        if file_hash(table) != TABLE_HASH or file_hash(contract_path) != CONTRACT_SHA:
            raise ValueError('Detector calibration differs from the archived native source')
        results = audit(args.material_directory, json.loads(contract_path.read_text()))
        (args.output/'level10-observer0.json').write_text(json.dumps(results,indent=2,allow_nan=False)+'\n')
        control = paired_experiment(work, table, RUNS)
        (args.output/'level2-interventions.json').write_text(json.dumps(control,indent=2,allow_nan=False)+'\n')
