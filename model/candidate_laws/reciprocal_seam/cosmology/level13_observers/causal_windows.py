"""Compare authenticated observer-local causal windows across sphere levels."""

import argparse
from collections import deque
from functools import cache
from hashlib import sha256
from itertools import combinations
import json
from math import comb
from pathlib import Path
import struct
import zlib

import numpy as np

from ...openwave.row_21.signal_order import journal
from ...openwave.row_26.causal_stationarity.shared_birth_diamond import mounted_rows
from ...openwave.row_30.cross_level import enrolled_graph
from ...runs.read_selected import packed_blocks
from .history.stream import ARCHIVE, EXPECTED, RELEASE, check_file, require


WINDOWS = (4, 6, 8, 12, 16, 24)
STOP = WINDOWS[-1]


def archive_receiver(archive, case):
    p = archive/case
    raw = (p/'manifest.json').read_bytes()
    require(sha256(raw).hexdigest() == EXPECTED[case], 'Unexpected run manifest')
    manifest = json.loads(raw)
    require(manifest['run'] == case and manifest['release'] == RELEASE, 'Unexpected electric release')
    receipt_path, _ = check_file(archive,manifest['receipt'],manifest['files'])
    receipt = json.loads(receipt_path.read_text())
    center = int(receipt['observer_native_address'])-int(receipt['key_offset_base'])
    if case.startswith('level202'):
        base = mounted_rows(archive,3000)
    else:
        n = manifest['owners']
        peers = np.memmap(p/'material'/'neighbors.u32',mode='r',dtype='<u4',shape=(n,3))
        material = np.memmap(p/'material'/'rows.u8',mode='r',dtype='u1',shape=(n,48))

        def base(owner):
            return peers[owner], material[owner]

    used = {}

    @cache
    def row(owner):
        raw_peers, contents = base(owner)
        p = tuple(map(int,raw_peers))
        b = bytes(contents)
        used[owner] = struct.pack('<4Q',owner,*p)+b
        return p,b

    if case == 'level13':
        # This independently registered small query band avoids rescanning a 748 MB journal.
        stem = 'api/level13/band-00000'
        paths = [check_file(archive,stem+s,manifest['files'])[0] for s in ('.json','.idx','.bin')]
        meta, indices, words = (p.read_bytes() for p in paths)
        meta = json.loads(meta)
        require(meta['first']==0 and len(meta['counts'])>STOP,'Unexpected receiver query band')
        native = {}
        for v in range(STOP+1):
            lo,hi = meta['offsets'][v:v+2]
            count = 0
            for at,size,n in struct.iter_unpack('<QII',indices[16*lo:16*hi]):
                block = zlib.decompress(words[at:at+size])
                require(len(block)==5*n, 'Bad Level 13 archive block')
                bits = np.cumsum(np.frombuffer(block[:4*n],dtype='<u4'),dtype='<u8')
                for owner, word in zip(bits.tolist(),block[4*n:],strict=True):
                    require(owner not in native, 'Duplicate first read')
                    native[owner] = (v,*divmod(word,4))
                count += n
            require(count == meta['counts'][v], 'Bad Level 13 version count')
    else:
        jp,_ = check_file(archive,manifest['journal'],manifest['files'])
        native = {}
        for keys,versions,codes in packed_blocks(jp,receipt['origin_count']):
            mask = versions<=STOP
            native.update({a:(b,c//4,c%4) for a,b,c in zip(keys[mask].tolist(),versions[mask].tolist(),codes[mask].tolist(),strict=True)})
    return center,row,used,native


def cone(center,near):
    distance = {center:0}
    pending = deque([center])
    while pending:
        a = pending.popleft()
        d = distance[a]+1
        if d>STOP:
            continue
        for b in near(a).values():
            if b not in distance:
                distance[b] = d
                pending.append(b)
    return distance,{a:{s:b for s,b in near(a).items() if b in distance} for a in distance}


def interior_fraction(n,p):
    # Remove the bottom/top and their mandatory relations.
    return round((p-2*(n-2)-1)/comb(n-2,2),8) if n>3 else None


def analyze(center,near,row,exact_reads=None):
    depth,graph = cone(center,near)
    loads = {a:row(a)[1][0] for a in depth}
    old_c,old_stop = journal.chart.CENTRE,journal.STOP
    journal.chart.CENTRE,journal.STOP = center,STOP
    try:
        catalogues,ingress=journal.replay(graph,loads,depth)
        distances=journal.check_native(graph,loads,depth,catalogues,ingress)
    finally:
        journal.chart.CENTRE,journal.STOP=old_c,old_stop
    central = {a:(v,s,loads[a]) for v in range(STOP+1) for a,s in ingress[center,v].items()}
    if exact_reads is not None:
        require(central == exact_reads,'Explicit kernel differs from archived center receipts')
    direct,ancestors=journal.productive_ancestors(graph,ingress)

    def possible(x,y):
        a,t=x
        b,u=y
        return t<u and distances[a][b]<=u-t

    result=[]
    for t in WINDOWS:
        p=sorted(x for x in ancestors[center,t] if (center,0) in ancestors[x])
        c=sorted(e for e in ingress if depth[e[0]]<=min(e[1],t-e[1]))
        require(set(p)<=set(c),'Productive ancestry outside consultation cone')
        n_p=sum(a in ancestors[b] for a in p for b in p if a!=b)
        n_c=sum(possible(a,b) for a in c for b in c)
        extra=sum(possible(a,b) and a not in ancestors[b] for a in p for b in p)
        result.append({'observer_version_tip':t,'productive_events':len(p),'consultation_events':len(c),
                       'productive_ordered_pairs':n_p,'consultation_ordered_pairs':n_c,
                       'extra_consultation_relations_on_shared_events':extra,
                       'productive_interior_relation_fraction':interior_fraction(len(p),n_p),
                       'consultation_interior_relation_fraction':interior_fraction(len(c),n_c)})
    return {'receiver_offset':center,'independent_native_snapshots_checked':len(ingress),
            'first_receipts':len(central),'independent_archive_receipt_match':exact_reads is not None,
            'windows':result}, set(p), ancestors


def audit(archive):
    results={}
    for case in ('level8','level10','level13','level202-r3000'):
        center,row,used,archive_reads=archive_receiver(archive,case)
        near=enrolled_graph(row)
        baseline,iv,anc=analyze(center,near,row,archive_reads)
        others=[]
        if case=='level13':
            for slot,peer in sorted(near(center).items()):
                msg,other,local=analyze(peer,near,row)
                common=iv & other
                require(all((a in anc[b]) == (a in local[b]) for a,b in combinations(sorted(common),2))
                        and all((b in anc[a]) == (b in local[a]) for a,b in combinations(sorted(common),2)),
                        'Named receivers disagree on shared productive relations')
                others.append(dict(msg,center_port=slot,productive_events_in_common_at_last_window=len(common),
                                   pair_relations_agree_on_last_overlap=comb(len(common),2)))
        results[case]={'manifest_sha256':EXPECTED[case],'center':baseline,'neighbours':others,'bounded_native_rows':len(used),
                       'bounded_native_rows_sha256':sha256(b''.join(used[k] for k in sorted(used))).hexdigest()}
    return {'release':RELEASE,'scope':'Versioned protocol relations only, not proper times, dimension or expansion.',
            'flat_iid_causal_diamond_interior_pair_expectations':{'2+1':'8/35','3+1':'1/10'},'runs':results}


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--archive',type=Path,default=ARCHIVE)
    cli.add_argument('--verify',action='store_true')
    opt=cli.parse_args()
    report=json.dumps(audit(opt.archive),indent=2,sort_keys=True)+'\n'
    if opt.verify:
        require(report == Path(__file__).with_name('causal-windows.json').read_text(),'Changed causal windows')
        print('Verified matched multi-observer causal windows')
    else:
        print(report,end='')
