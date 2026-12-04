"""Plot measured receipt scaling beside, not as, a vacuum expansion rate."""

import argparse
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

import numpy as np

from .observer_ladder import audit, data, COMPLETE


def render(history, output):
    _,meta,hist=data(history)
    result=audit(history)
    plt.rcParams.update({'font.family':'DejaVu Sans','svg.hashsalt':'oph-level13-ladder-v1',
                         'font.size':10,'axes.spines.top':False,'axes.spines.right':False})
    fig, axes=plt.subplots(1,3,figsize=(12,3.7), layout='constrained')
    for name,color,style in zip(COMPLETE,('#ba733e','#714b96','#196d78'),('--',':','-'),strict=True):
        h=hist[name]
        cumulative=h.sum(axis=1).cumsum()/h.sum()
        axis=np.arange(len(h))/meta[name]['seal']
        label=f'Level {meta[name]["level"]}'
        axes[0].plot(axis,cumulative*100,style,color=color,lw=2.2,label=label)
        windows=result['per_receiver_records'][name]
        y=np.array(windows['fraction_of_new_reads_with_extreme_opening_load_by_window'])*100
        axes[1].plot(np.arange(1,len(y)+1),y,style,color=color,lw=2.0,marker='o',ms=2.7,label=label)
    axes[0].set(title='Recorded coverage',xlabel='Fraction of the way to the local seal',ylabel='Final origin records learned (%)')
    axes[0].legend(loc='upper left',frameon=False)
    axes[1].set(title='Opening-load mix',xlabel='Tenth of the local journal',ylabel='New records with load 0 or 2 (%)')
    axes[1].set_xticks((1,3,5,7,10))
    rows=result['vacuum_ladder_conditional_forecast']['levels'][-4:]
    axes[2].plot([r['level'] for r in rows],[r['predicted_vacuum_H_times_tP'] for r in rows],
                 '--o',mfc='white',color='#313853',lw=1.9,label='Conditional theory only')
    axes[2].set(title='Predicted vacuum rate',xlabel='Sphere level',ylabel='H × Planck time',yscale='log')
    axes[2].set_xticks([r['level'] for r in rows])
    axes[2].legend(loc='upper right',frameon=False)
    for a in axes:
        heading = a.get_title()
        a.set_title('',loc='center')
        a.set_title(heading,fontweight='bold',loc='left')
        a.grid(axis='y',color='#c9ced8',alpha=.54,linewidth=.65)
    fig.savefig(output,metadata={'Date':None})
    if output.suffix.lower() == '.svg':
        output.write_text('\n'.join(line.rstrip() for line in output.read_text().splitlines())+'\n')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('history',type=Path)
    p.add_argument('output',type=Path)
    q=p.parse_args()
    render(q.history,q.output)
