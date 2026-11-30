"""Original charge/departure count reader with its full enrollment domain."""

import json
from fractions import Fraction
from pathlib import Path
HERE=Path(__file__).resolve().parent

def require(condition,message):
    if not condition:raise ValueError(message)

def read(folder,name='results.json'):
    return json.loads((HERE/'evidence'/folder/name).read_text())

def near(a,b,tolerance=2e-10):
    require(abs(a-b)<=tolerance,f'Numeric record mismatch: {a} vs {b}')

def particle_hole():
    r=read('row_08/particle_hole')
    require(len(r['reference_rows'])==36 and len(r['source_rows'])==126,'Missing source classes')
    require(len(r['transcript_blocks'])==4536,'Missing transcript blocks')
    expected={'high_high':float(Fraction(1,20736)),'two_excited':float(Fraction(1,5184)),
              'any_positive':float(Fraction(5,5184))}
    for key,value in expected.items():near(r['summary']['all_original_start_departure_probability'][key],value)
    for lab in r['labs']:
        counts=lab['complete_original_start_transcript_counts']
        require(len(counts)==78192 and sum(counts)==lab['original_starts'],'Lost original-start fates')
        totals=dict.fromkeys(expected,0)
        previous=0
        for block in r['transcript_blocks']:
            start,end=block['count_slice'];require(start==previous and end>start,'Incomplete fate partition');previous=end
            if block['response_shape'] is None:continue
            require(block['response_shape']==[2,4,4,2,4,4],'Changed receiving alphabet')
            ref=r['reference_rows'][block['reference_row']]['record']
            source=r['source_rows'][block['source_row']]
            initial=source['input'];out=source['output']
            if initial[0]==ref[0] or initial[2]==ref[2]:continue
            l0,l1=out[1],out[3]
            index=l0*32+l1
            success=counts[start+index]
            if initial[1]==2 and initial[3]==2:totals['high_high']+=success
            if initial[1]>0 and initial[3]>0:totals['two_excited']+=success
            if initial[1]>0 or initial[3]>0:totals['any_positive']+=success
        require(previous==len(counts),'Unaccounted terminal records')
        for key,value in totals.items():
            summary=lab['sufficient_neutral_departure_events'][key]
            require(value==summary['count'],'Departure count mismatch')
            lo,hi=summary['probability_interval_99'];require(lo<=expected[key]<=hi,'Departure outside count enclosure')
    return {'probabilities':expected,'high_pair_counts':[l['sufficient_neutral_departure_events']['high_high']['count'] for l in r['labs']]}
