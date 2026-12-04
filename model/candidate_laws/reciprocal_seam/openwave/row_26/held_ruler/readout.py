"""Read the ordinary phase calibration and blind return banks on Level 202."""
import argparse
from contextlib import ExitStack
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import asin, log, pi, prod, sqrt
from pathlib import Path
import struct

import numpy as np

from ....clocks.audit import GAP, SWING, pulse_probabilities

HERE = Path(__file__).resolve().parent
TRIP = HERE / 'round-trip.json'
SOURCE = HERE / '../../row_19/two-collar-source.json'
VOLUME = HERE / '../causal_stationarity/volume-witness.json'
CAMERA = HERE / '../../../../../../../large-defect-collider/docs/LSS/data/player-electric/face.json'
N = 2**21
SEED = 202612040126


def archive_receipts(root, source):
    assert sha256(CAMERA.read_bytes()).hexdigest() == source['cameraSha256']
    camera = json.loads(CAMERA.read_bytes())
    chart = {row[0]:row for row in camera['nodes']}
    initial = set(source['ownerOffsetsInOrder'])
    exterior = {peer for off in initial for peer,rank in zip(chart[off][4], chart[off][7])
                if peer is not None and rank not in (None,0)} - initial
    assert len(exterior) == 9
    run = root/source['run']
    manifest = (run/'manifest.json').read_bytes()
    assert sha256(manifest).hexdigest()==source['runManifestSha256']
    receipts = json.loads(manifest)['files']
    forms = {'keys.u64':'<Q','core-mask.u8':'B','neighbors.u32':'<3I','reverse.u8':'3B','rows.u8':'48s'}
    with ExitStack() as stack:
        calls = {}
        for name, form in forms.items():
            rel=f'{source["run"]}/material/{name}'
            path=run/'material'/name
            assert path.stat().st_size==receipts[rel]['bytes']
            calls[name]=(stack.enter_context(path.open('rb')),struct.Struct(form))

        def read(name,index):
            stream, form=calls[name]
            stream.seek(index*form.size)
            return form.unpack(stream.read(form.size))

        rows = []
        for off in sorted(initial|exterior):
            ix = chart[off][2]
            rec, = read('rows.u8',ix)
            assert read('keys.u64',ix)==(off,) and read('core-mask.u8',ix)==(1,)
            entry={'owner':off,'archive_row':ix,'in_rim_aperture':off in initial,
                   'terminal_status':rec[22],'row_sha256':sha256(rec).hexdigest()}
            if rec[22]==1:
                s=rec[23]
                assert s in range(3)
                near=read('neighbors.u32',ix)[s]
                peer,=read('keys.u64',near)
                back=read('reverse.u8',ix)[s]
                assert back in range(3)
                assert read('neighbors.u32',near)[back]==ix
                assert read('reverse.u8',near)[back]==s
                other,=read('rows.u8',near)
                assert other[37+back]!=255
                entry['hand']={'slot':s,'peer':peer,'peer_slot':back,'chart':rec[24],
                    'trial':rec[29],'quadratures':rec[33],
                    'outbound_and_corrected_exposures_pi_over_six':list(struct.unpack_from('<HH',rec,40))}
            rows.append(entry)
    return rows


def build(rows):
    rng=np.random.default_rng(SEED)
    trip=json.loads(TRIP.read_bytes())
    def sample(exposure):
        a=rng.binomial(N,pulse_probabilities(exposure,GAP))
        return list(map(int,a))
    def phasor(clicks):
        return complex(*(np.asarray(clicks)/N-1/6))
    def angle(a,b):
        return float(np.angle(phasor(b)/phasor(a)))
    def bank(e):
        return {'launch_clicks':sample(0),'return_clicks':sample(e)}
    plain=trip['ordinary']
    training=bank(plain[0]['coBookedExposures'])
    omega=angle(training['launch_clicks'],training['return_clicks'])/2
    assert .65<omega<.8
    held_ordinary=bank(plain[1]['coBookedExposures'])
    def unwrap(x):
        # The named arms allow at most seven exposures. The ordinary positive
        # calibration fixes the direction and fits the full range below 2*pi.
        if x < -.25:
            return x+2*pi
        return x
    def phase(b):
        return unwrap(angle(b['launch_clicks'],b['return_clicks']))
    hist=[]
    for arm in trip['all']:
        entry={'word':arm['word'],'completion_coins':arm['completionCoins']}
        entry['banks']={z['id']:bank(z['coBookedExposures']) for z in trip['lookedUpReturnReadings']}
        hist.append(entry)
    assert len(hist)==16
    middle=[Q(47,64),Q(49,64)]
    summaries={}
    max_phase_fit_error=abs(phase(held_ordinary)-4*omega)
    for z in trip['lookedUpReturnReadings']:
        id=z['id']
        weights=[]
        for q in middle:
            q=float(q)
            w=[(q if a['word'][0]==a['word'][1] else 1-q)/8 for a in hist]
            assert abs(sum(w)-1)<1e-14
            aggregate={event:sum((x*np.array(a['banks'][id][event]) for a,x in zip(hist,w)),
                                  np.zeros(2)) for event in ('launch_clicks','return_clicks')}
            weights.append(phase(aggregate)/omega)
        max_phase_fit_error=max(max_phase_fit_error,max(
            abs(phase(a['banks'][id])-z['coBookedExposures']*omega) for a in hist))
        summaries[id]={'each_word_expected_exposures':z['coBookedExposures'],
            'reconstructed_exposures_at_47_and_49_64':weights,'first_minus_second_exposures':weights[0]-weights[1]}

    # On the supplied compatible smooth charts, time two identical signals
    # on each local stationary hand. Each emission and reception is at one
    # station. No synchronization between their zero marks enters the ratio.
    roots=[Q(r) for r in json.loads(VOLUME.read_bytes())['distinct_station_abscissas_over_R']]
    def P(u):
        return prod((u-r)**2 for r in roots)
    rate=1+P(Q(-9,10))/(4*P(-1))
    centre=bank(2)
    interior={k:bank(e) for k,e in [('flat',2),('rescaled',2*float(rate))]}
    rate_observed={k:phase(b)/phase(centre) for k,b in interior.items()}
    # Family-wise Hoeffding over all launch/return quadrature frequencies.
    binaries=4*(2+16*3+3)
    p_err=sqrt(log(2*binaries/.01)/(2*N))
    phase_error=asin(sqrt(2)*p_err/SWING)
    two_stamp_error=2*phase_error
    gain=(omega-phase_error,omega+phase_error)
    time_err=(two_stamp_error+7*phase_error)/gain[0]
    contrast_err=2*two_stamp_error/gain[0]  # common slope and common reference convention
    # The fixed ordinary calibration predicts the held phase within its bound.
    assert max_phase_fit_error < two_stamp_error+7*phase_error
    assert all(abs(s['first_minus_second_exposures']) < contrast_err for s in summaries.values())
    assert summaries['addedReflectorHold']['reconstructed_exposures_at_47_and_49_64'][0]            - summaries['outAndBackForward']['reconstructed_exposures_at_47_and_49_64'][0] > .8
    assert rate_observed['rescaled']-rate_observed['flat'] > 2*two_stamp_error/abs(phase(centre))
    entropy=lambda q: log(2)-float(q)*log(float(q))-float(1-q)*log(float(1-q))
    return {'release':trip['release'],'manifest_sha256':trip['runManifestSha256'],
            'route_receipt_sha256':sha256(TRIP.read_bytes()).hexdigest(),
            'causal_volume_control_sha256':sha256(VOLUME.read_bytes()).hexdigest(),
            'archive_row_records':rows,'seed':SEED,'independent_shots_per_setting_per_quadrature':N,
            'ordinary_calibration_bank':training,'hold_out_ordinary_two_gateway_bank':held_ordinary,
            'measured_rad_per_booked_exposure':omega,'measured_exposures_held_two_gateway':phase(held_ordinary)/omega,
            'holds_and_overlap_portfolios':summaries,
            'held_joint_entropy_gain_nats':entropy(middle[0])-entropy(middle[1]),
            'simultaneous_99_single_exposure_read_error_bound':time_err,
            'simultaneous_99_paired_portfolio_contrast_error_bound_exposures':contrast_err,
            'clock_banks_all_completions':hist,
            'supplied_interior_proper_clock_control':{'place_chart_units':[-180,0,0],
                'centre_local_emission_labels':[10,12],'remote_local_reception_labels':[190,192],
                'predicted_rate_ratio_in_rescaled_chart':float(rate),
                'measured_receiver_to_centre_ratios':rate_observed,
                'emitter_bank':centre,'receiver_banks':interior,
                'scope':'Clock generator driven by exact proper intervals of two supplied static charts. This is not a new native archive booking.'}}


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--archive',type=Path,required=True)
    parser.add_argument('--verify',action='store_true')
    args=parser.parse_args()
    source=json.loads(SOURCE.read_bytes())
    text=json.dumps(build(archive_receipts(args.archive,source)),indent=2)+'\n'
    if args.verify:
        assert text==(HERE/'readouts.json').read_text()
        print('Verified all 19 archive rows, two reciprocal hand bookings, ordinary clock calibration and held returns.')
    else:
        print(text,end='')
