"""Compare the full receipt ladder to a distinct, unfitted vacuum-rate forecast."""

import argparse
from math import cosh, expm1, log, pi, sqrt, tanh
from pathlib import Path
import gzip
import json

import numpy as np

from .history.stream import EXPECTED, RELEASE, require


PIXEL = 1.6309682414
TP = 5.391247e-44
COMPLETE = ('level8','level10','level13')


def h_time(level):
    return sqrt(pi/(5*PIXEL))*2.0**(-level)


def forecasts():
    rows=[]
    for l in range(8,14):
        h=h_time(l)
        rows.append({'level':l,'carrier_cells':20*4**l,'has_registered_complete_history':f'level{l}' in COMPLETE,
                     'predicted_vacuum_H_times_tP':h,'predicted_vacuum_H_per_second':h/TP,
                     'predicted_vacuum_Lambda_times_planck_length_squared':3*h*h,
                     'predicted_wait_for_1_percent_scale_change_in_tP':log(1.01)/h,
                     'proper_duration_T_in_tP_for_H_T_0_9':0.9/h})
    T=.9
    def volume(x):
        return 2*log(cosh(x))-tanh(x)**2
    return {'premises':'pinned cell scale, full screen identified with proper horizon, expanding flat Einstein vacuum branch',
            'levels':rows,'held_de_sitter_optical_waist_ratios_at_matched_HT_0_9':
            {'2T_over_T':(tanh(T)/tanh(T/2))**2,'4T_over_T':(tanh(2*T)/tanh(T/2))**2,
             'flat_control':[4,16]}, 'held_de_sitter_proper_4_volume_ratios_at_matched_HT_0_9':
            {'2T_over_T':volume(T)/volume(T/2),'4T_over_T':volume(2*T)/volume(T/2),
             'flat_control':[16,256]}, 'level13_conditional_scale_change_over_52_planck_times':expm1(52*h_time(13))}


def data(folder):
    report = json.loads((folder/'history.json').read_text())
    require(report['release']==RELEASE,'Wrong history release')
    meta = {run:report['runs'][run] for run in COMPLETE}
    hist = {}
    for run,r in meta.items():
        require(r['manifest_sha256']==EXPECTED[run],'Unexpected completed sphere')
        hist[run]=np.zeros((r['last_productive']+1,3),dtype=np.int64)
    with gzip.open(folder/'history-counts.tsv.gz','rt') as f:
        next(f)
        for line in f:
            name,slot,*nums=line.split('\t')
            if name in hist:
                hist[name][int(slot),:]=np.array(nums,dtype=np.int64).reshape(4,3).sum(axis=0)
    for name in COMPLETE:
        require(hist[name].sum()==meta[name]['first_readings'],'Inconsistent verified history')
    return report,meta,hist


def audit(folder):
    report,meta,hist=data(folder)
    windows={}
    for name in COMPLETE:
        h=hist[name]
        N=2**meta[name]['level']
        seal=meta[name]['seal']
        require(seal==6*N,'Observed seal scale differs')
        # Ten equally spaced cutoffs in units of the carrier subdivision.
        # They are determined by geometry and are not a proper clock.
        cuts=[j*6*N//10 for j in range(11)]
        chan=np.array([h[a:b].sum(axis=0) for a,b in zip(cuts,cuts[1:])])
        observed=np.array((chan[:,0]+chan[:,2])/chan.sum(axis=1))
        windows[name]={'geometric_local_version_cutoffs':cuts,'enrolled_seal_over_two_power_L':6,
                       'fraction_of_new_reads_with_extreme_opening_load_by_window':observed.round(10).tolist(),
                       'window_origin_totals':chan.sum(axis=1).tolist()}
    a,b,c = [np.array(windows[run]['fraction_of_new_reads_with_extreme_opening_load_by_window']) for run in COMPLETE]
    # Fixed per-window arithmetic midpoint of Levels 8 and 10, tested on
    # Level 13. Diagnostic of first-receipt composition, not a physics fit.
    predicted=(a+b)/2
    err=abs(c-predicted)
    return {'release':RELEASE,'first_receipt_counts':{k:int(x.sum()) for k,x in hist.items()},
            'per_receiver_records':windows,'level13_receipt_composition_holdout':
            {'forecast_from_equal_weight_average_of_smaller_levels':predicted.round(10).tolist(),
             'largest_absolute_fraction_error':float(err.max()),'one_based_window_of_largest_error':int(err.argmax())+1},
            'matched_full_history_population_comparisons':report['scaled_complete_receiver_comparisons'],
            'vacuum_ladder_conditional_forecast':forecasts(),
            'scope':'Local first reports and a separate conditional calculation. No physical duration inferred from a journal version.'}


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('history',type=Path)
    p.add_argument('--verify',action='store_true')
    opt=p.parse_args()
    s=json.dumps(audit(opt.history),indent=2,sort_keys=True)+'\n'
    if opt.verify:
        require(s==Path(__file__).with_name('observer-ladder.json').read_text(),'Observer ladder differs')
        print('Verified receipt composition holdout and conditional rate ladder')
    else:
        print(s,end='')
