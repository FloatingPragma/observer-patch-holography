"""Stream complete selected-receiver journals and compare exact receipt growth."""

import argparse
import gzip
import json
import math
import os
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
from pathlib import Path

import numpy as np

from model.candidate_laws.reciprocal_seam.level202_observer import FIELDS
from model.candidate_laws.reciprocal_seam.runs.read_selected import packed_blocks


RELEASE = '20261203-electric-seams-v1'
ARCHIVE = Path('/Volumes/My Passport/OPH Universes/Reciprocal Seam') / RELEASE / 'observations'
RUNS = ('level8', 'level10', 'level13', 'level202-r3000', 'level202-r7904')
EXPECTED = {
    'level8': '9d07963031855c80293882694d086fb310fa34ceefcdcb1ca84f551935cf57ce',
    'level10': 'e2e8e20eb10c2821d274e064b26ed912feccdf463d6b462bfd74596d97568d3b',
    'level13': '33edffbc88f3cf1bbc61054e9b41337febea1dc2ebf29a16b9cafd01a11e8c45',
    'level202-r3000': '4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47',
    'level202-r7904': 'c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac',
}
WINDOW = 3000


def require(test, message):
    if not test:
        raise ValueError(message)


def digest(path):
    h = sha256()
    with path.open('rb') as stream:
        while (block := stream.read(1 << 23)):
            h.update(block)
    return h.hexdigest()


def check_file(archive, name, hashes):
    path = archive / name
    h = digest(path)
    require(path.stat().st_size == hashes[name]['bytes'] and h == hashes[name]['sha256'], f'Archive mismatch: {name}')
    return path, h


def route_control(route, receiver, selected, last, receipt):
    counts = Counter()
    hand = receiver
    depth = last
    first_slot = None
    route_sample = []
    with gzip.open(route, 'rt') as stream:
        for line in stream:
            owner, version, slot, next_owner = map(int,line.split())
            require(owner == hand and version == depth and 0 <= slot < 3 and owner != next_owner,
                    'Farthest tag route violates the named handoff order')
            if first_slot is None:
                first_slot = slot
                require(receipt['supplier_offsets_by_native_slot'][slot] == next_owner,
                        'Farthest tag does not cite the archived immediate supplier')
            if last > 1 and (depth in (1,last) or (last-depth) % max(1,last//32) == 0):
                route_sample.append((owner,slot,next_owner))
            counts[slot] += 1
            hand,depth = next_owner,depth-1
    require(depth == 0 and hand == int(receipt['deepest_origin_key_offset']) and selected[0] == last
            and selected[1] == first_slot and selected[2] == receipt['direct_signal_replay']['received_sharp_load'],
            'Farthest origin in packed journal and independent route disagree')
    facts_checked = 0
    if receipt['level'] == 13:
        directory = route.parent / 'material'
        with (directory/'neighbors.u32').open('rb') as neighbors, (directory/'rows.u8').open('rb') as material:
            for a,slot,b in route_sample:
                outgoing = np.frombuffer(os.pread(neighbors.fileno(),12,12*a),dtype='<u4')
                back = np.frombuffer(os.pread(neighbors.fileno(),12,12*b),dtype='<u4')
                k, = np.flatnonzero(back == a)
                left = os.pread(material.fileno(),48,48*a)
                right = os.pread(material.fileno(),48,48*b)
                require(int(outgoing[slot]) == b and ((left[7] >> slot) & (right[7] >> int(k)) & 1),
                        'A sampled handoff lacks native two-ended enrollment')
                facts_checked += 1
    return {'matched_handoffs':last, 'farthest_origin_offset':str(hand), 'first_ingress':first_slot,
            'handoff_slots_along_one_route':[counts[k] for k in range(3)], 'sampled_two_end_native_links':facts_checked}


def scan(archive, name):
    folder = archive/name
    mbytes = (folder/'manifest.json').read_bytes()
    manifest_sha = sha256(mbytes).hexdigest()
    require(manifest_sha == EXPECTED[name], f'Unregistered run: {name}')
    m = json.loads(mbytes)
    require(m['release'] == RELEASE and m['run'] == name, f'Incorrect law or run: {name}')
    rp, rh = check_file(archive,m['receipt'],m['files'])
    receipt = json.loads(rp.read_bytes())
    jp, jh = check_file(archive,m['journal'],m['files'])
    require(receipt['journal_file_sha256'] == jh and receipt['release'] == RELEASE,
            'Receipt does not identify the archived signed-law journal')
    total,last = receipt['origin_count'],receipt['last_exact_version']
    base = int(receipt['key_offset_base'])
    owner = int(receipt['observer_native_address'])-base
    hist = np.zeros((last+1,4,4),dtype=np.int64)
    raw, prefix = sha256(),sha256()
    checked = 0
    selected = None
    deepest = int(receipt['deepest_origin_key_offset'])
    for keys,versions,codes in packed_blocks(jp,total):
        require(versions.min() >= 0 and versions.max() <= last and codes.max() < 16,
                'First-reading code or local version outside its registered domain')
        require(np.array_equal(keys == owner,versions == 0) and np.array_equal(keys == owner,codes//4 == 3),
                'A nonhome reading carries the home version or ingress code')
        words = np.empty(len(keys),dtype=FIELDS)
        words['key'],words['version'],words['load'],words['port'] = keys,versions,codes%4,codes//4
        raw.update(memoryview(words).cast('B'))
        if name.startswith('level202'):
            prefix.update(memoryview(words[versions <= WINDOW]).cast('B'))
        hit = int(np.searchsorted(keys,np.uint64(deepest)))
        if hit < len(keys) and keys[hit] == deepest:
            selected = (int(versions[hit]),int(codes[hit]//4),int(codes[hit]%4))
        hist += np.bincount(16*versions+codes,minlength=hist.size).reshape(hist.shape)
        checked += len(keys)
    require(checked == total and hist.sum() == total and not hist[:,:,3].any()
            and raw.hexdigest() == receipt['raw_origin_rows_sha256'], 'Lossless native words failed the committed digest')
    valid = hist[:,:,:3]
    require(valid.sum(axis=(0,1)).tolist() == receipt['load_counts'] and
            valid.sum(axis=(0,2)).tolist() == receipt['ingress_counts_slots_0_1_2_self'], 'Archived marginals differ')
    data = valid.sum(axis=(1,2))
    require(data[0] == 1 and np.all(data > 0), 'Journal skips or doubles a certified productive version')
    route, route_sha = check_file(archive,name+'/'+receipt['route'],m['files'])
    witness = route_control(route,owner,selected,last,receipt)
    if 'origins_per_update' in receipt:
        q = receipt['origins_per_update']
        require((int(data[1]),int(np.argmax(data)),int(data.max()),int(data[-1])) ==
                (q['first_update'],q['first_peak_version'],q['peak_count'],q['last_productive_count']), 'Recorded first, peak or final arrivals disagree')
    return valid, {'manifest_sha256':manifest_sha,'receipt_sha256':rh,'journal_sha256':jh,
                   'reconstructed_raw_words_sha256':raw.hexdigest(),'route_sha256':route_sha,
                   'captured_prefix_through_3000_sha256':prefix.hexdigest() if name.startswith('level202') else None,
                   'run':name,'level':receipt['level'],'receiver':receipt['observer_native_address'],
                   'owners':m['owners'],'reporting_owners':m['reporting_owners'],
                   'first_readings':total,'last_productive':last,'seal':receipt.get('seal_version'),
                   'deepest_tag_route':witness}


def share(num,denom):
    return round(num/denom,9) if denom else None


def entropy(counts):
    n = sum(counts)
    return round(-sum(v/n*math.log2(v/n) for v in counts if v),9)


def describe(hist,meta):
    fresh = hist.sum(axis=(1,2))
    pop = fresh.cumsum()
    slot = hist.sum(axis=(0,2)).tolist()
    vals = hist.sum(axis=(0,1)).tolist()
    peak = int(np.argmax(fresh))
    last = meta['last_productive']
    milestones = {str(p):int(np.searchsorted(pop, (int(pop[-1])*p+99)//100)) for p in (1,10,25,50,75,90,99)}
    rates = []
    for v in (8,16,32,64,128,256,512,1024,2048,4096,8192,16384):
        if 2*v <= last:
            rates.append([v, int(pop[v]), int(pop[2*v]), round(math.log2(pop[2*v]/pop[v]),6)])
    stage = []
    for a,b in ((a*len(fresh)//20,(a+1)*len(fresh)//20) for a in range(20)):
        block = hist[a:b]
        total = int(pop[b-1]-(pop[a-1] if a else 0))
        loads = block.sum(axis=(0,1)).tolist()
        stage.append({'local_versions_inclusive':[a,b-1],'arrivals':total,'load_counts':loads,
                      'ingress_counts':block.sum(axis=(0,2)).tolist(),
                      'share_extreme_load':share(loads[0]+loads[2],total),'one_read_entropy_bits':entropy(loads)})
    return {**meta, 'total_by_sharp_load':vals,'total_by_ingress':slot,
            'total_first_reading_entropy_bits':entropy(vals), 'peak_version_and_receipts':[peak,int(fresh[peak])],
            'last_positive_receipts':int(fresh[-1]),'milestone_versions_by_percent_of_captured_reads':milestones,
            'doubling_growth_columns':['starting_local_version','origins_v','origins_at_2v','log2_ratio'],
            'doubling_growth':rates,'twentile_version_windows':stage}


def rescale(hists,records):
    names = [r for r in RUNS if records[r]['seal'] is not None]
    shares = {r:hists[r].sum(axis=(1,2)).cumsum()/records[r]['first_readings'] for r in names}
    pairs = []
    for a,b in combinations(names,2):
        gain = records[b]['seal']//records[a]['seal']
        n = records[a]['last_productive']
        diffs = shares[b][gain*np.arange(n+1)] - shares[a]
        peak = int(np.argmax(np.abs(diffs)))
        pairs.append({'reference':a,'compared':b,'version_multiplier':gain,'levels_compared':n+1,
                      'greatest_absolute_difference_of_completion_fractions':round(abs(float(diffs[peak])),9),
                      'local_versions_at_greatest_difference':[peak,gain*peak],
                      'signed_max_difference_point':round(float(diffs[peak]),9)})
    return pairs


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--archive',type=Path,default=ARCHIVE)
    parser.add_argument('--out',type=Path,default=Path(__file__).parent)
    args = parser.parse_args()
    hists, records = {},{}
    for name in RUNS:
        hists[name],meta = scan(args.archive,name)
        records[name] = describe(hists[name],meta)
        print(f"{name}: authenticated {meta['first_readings']:,} native words",flush=True)
    a,b = records['level202-r3000'],records['level202-r7904']
    same_prefix = (a['captured_prefix_through_3000_sha256'] == b['captured_prefix_through_3000_sha256'])
    cpop = hists['level13'].sum(axis=(1,2)).cumsum()
    lpop = hists['level202-r7904'].sum(axis=(1,2)).cumsum()
    compare = [[n,int(cpop[n]),int(lpop[n]),str(Fraction(int(lpop[n]),int(cpop[n])))] for n in (64,128,256,512,1024,2048,3000,4096,7904)]
    result = {'release':RELEASE,'scope':'One named receiver per run. Versions order observer records, not proper time. Loads are first reports on origins, not evolving particle populations.',
              'runs':records,'scaled_complete_receiver_comparisons':rescale(hists,records),
              'same_level202_native_words_through_version_3000':same_prefix,
              'same_version_population_columns':['observer_local_version','level13_first_origins','level202_first_origins','ratio_202_to_13'],
              'same_version_population':compare}
    args.out.mkdir(parents=True,exist_ok=True)
    (args.out/'history.json').write_text(json.dumps(result,sort_keys=True,indent=2)+'\n')
    header = '# run version then 4 ingress slots (0 1 2 self) each with counts at loads (0 1 2)\n'
    out = args.out/'history-counts.tsv.gz'
    with out.open('wb') as target, gzip.GzipFile(filename='',mode='wb',fileobj=target,mtime=0) as zipped:
        zipped.write(header.encode())
        for name,hist in hists.items():
            for i,row in enumerate(hist):
                zipped.write((name+'\t'+str(i)+'\t'+'\t'.join(map(str,row.flat))+'\n').encode())


if __name__ == '__main__':
    main()
