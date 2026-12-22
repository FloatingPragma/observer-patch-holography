"""Replay of fully sign-resolved transfer spectroscopy with the OW-20 source."""
import argparse
import json
from pathlib import Path
import numpy as np
from model.executable_model import carrier
from ..central_probe.field import matched_age
from .instrument import (BANK,RAMSEY,RAW,CAP,angle,geometry,posted,renewed,
                         spectral_lines,transport_log)
from .headline import certify

HERE=Path(__file__).resolve().parent


def run(mutate=False):
    evidence={'seed_labs':[311510,311509],'self_and_cross_starts':BANK,'ramsey_starts':RAMSEY,
              'raw_starts':RAW,'attempt_cap':CAP,'boards':{}}
    for li,board in enumerate((carrier.cell(),*(carrier.federation(i) for i in range(3)))):
        hosts,edges,layers,routes,forward=geometry(board)
        h,k,age,_,eps=matched_age(board)
        u=np.full(len(hosts),1/board.n)
        h=h[hosts]
        gamma=np.array([angle(edge,np.sqrt(2.)) for edge in edges])
        data={'ports':board.n,'hosts':hosts,'receiver_edges':edges,'moves_per_link':routes,
              'forward':forward.tolist(),'menu':k,'age':age,'numerical_field_bound':eps,
              'source_profile':h.tolist(),'raw_active_angle':gamma.tolist(),'labs':{}}
        for lab in evidence['seed_labs']:
            streams=[np.random.default_rng(i) for i in np.random.SeedSequence([311669,lab,li]).spawn(9)]
            central=posted(h,edges,streams[0],mutate,streams[7])
            uniform=posted(u,edges,streams[1],False,streams[8])
            phases=np.array([x['phase'] for x in central])
            background=np.array([x['phase'] for x in uniform])
            records,control=spectral_lines(phases,background,forward,layers,streams[2],mutate)
            kinetic=transport_log(len(hosts),streams[3])
            counts=renewed(h,gamma,streams[4])
            # A complete individual source tape for a 128-circuit localized launch.
            # Bit 0/1 are independent AA tag labels, bit 2 is the AB tag,
            # bit 3/4 are the resulting negative AA/AB SWAP records. BB is +.
            pg=np.tile(h[np.fromiter(orbit(forward),dtype=int)],128)
            tags=streams[5].random((3,len(pg)))<pg
            aa=(tags[0]!=tags[1]) & (streams[5].random(len(pg))<.5)
            ab=tags[2] & (streams[5].random(len(pg))<.5)
            source_tape=sum(tags[i].astype('u1')*2**i for i in range(3))+8*aa+16*ab
            data['labs'][str(lab)]={'central_banks':central,'uniform_banks':uniform,
                    'lines':records,'changed_pointer':control,'movement':kinetic,
                    'orientation_key_for_logged_two_rail_launch':int(streams[6].integers(12)),
                    'renewed_source':counts,'example_raw_source_word_bytes_hex':source_tape.astype('u1').tobytes().hex()}
        evidence['boards'][str(board.cells)]=data
    return evidence


def orbit(f):
    j=0
    for _ in range(len(f)):
        yield j
        j=f[j]


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    group=parser.add_mutually_exclusive_group()
    group.add_argument('--write',action='store_true')
    group.add_argument('--check',action='store_true')
    group.add_argument('--mutate',action='store_true')
    a=parser.parse_args()
    f=HERE/'results.json'
    data=run(a.mutate) if a.write or a.check or a.mutate else json.loads(f.read_text())
    try:
        metrics=certify(data)
    except AssertionError as exc:
        raise SystemExit(f"Orbital observer comparison rejected the run: {exc}") from None
    if a.write:
        f.write_text(json.dumps(data,indent=1)+'\n')
    if a.check:
        assert f.read_bytes()==(json.dumps(data,indent=1)+'\n').encode(), 'saved evidence differs from deterministic rebuild'
    print(json.dumps(metrics,indent=2))
