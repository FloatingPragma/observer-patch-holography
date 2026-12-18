"""Render the measured discrepancy and two predictions on the L2 records."""
import argparse
import json

import matplotlib as mpl
from matplotlib.figure import Figure

from .law import HERE

INK, GREY, TEAL, RED = '#17384a','#506374','#006c62','#b6411d'


def render(preview=None):
    a = json.loads((HERE/'relativity.json').read_bytes())['groups']['L2']
    b = json.loads((HERE/'facets.json').read_bytes())['5']['groups']['L2']
    with mpl.rc_context({'svg.hashsalt':'loom-dispersion','svg.fonttype':'none',
                         'font.family':'DejaVu Sans'}):
        fig = Figure(figsize=(10.3,4.93))
        fig.text(.042,.909,'Do the next angular bands match the field prediction?',
                 color=INK,fontsize=17,weight='bold')
        fig.text(.042,.837,'Four 320-home settlements   /   First 24 active writes   /   Two bands used for calibration',
                 color=GREY,fontsize=11)
        ax = fig.add_axes([.255,.278,.684,.447])
        ax.set(xlim=(-2,9),ylim=(-.55,3.55),xticks=range(-2,10,2))
        ax.set_yticks([3,2,1,0],['Third   ·   round','Third   ·   icosahedral',
                                 'Fourth   ·   round','Fourth   ·   icosahedral'])
        ax.tick_params(axis='both',colors=INK,labelsize=11,length=0,pad=9)
        for spine in ax.spines.values():
            spine.set_visible(False)
        ax.axvspan(-1.96,1.96,color='#e4f1ef')
        ax.axvline(0,color=TEAL,lw=1.35)
        ax.axhline(1.5,color='#bed0d5',lw=.85)
        for y,row in enumerate([b['fourth'],a['fourth']['kg'],b['third'],a['third']['kg']]):
            z = row['toward_mesh']
            ax.plot([0,z],[y,y],color='#aabec4',lw=1.8,zorder=1)
            ax.scatter(row['separation'],y,s=90,marker='|',linewidth=2.5,color=INK,zorder=2)
            color = TEAL if abs(z)<1.96 else RED
            ax.scatter(z,y,s=82,color=color,edgecolor='white',zorder=3)
            ax.text(z+.22,y+.30,f'{z:.2f}',color=color,fontsize=11,va='center',weight='bold')
        fig.text(.255,.147,'Discrepancy toward the mesh prediction, in standard deviations',
                 color=INK,fontsize=10.8)
        fig.text(.042,.057,'Dots show measured projections. Dark ticks show mesh predictions. Shading covers the central 95% for each field.',
                 color=GREY,fontsize=9.6)
        path = HERE/'loom_dispersion.svg'
        fig.savefig(path,metadata={'Date':None,'Title':'Loom angular predictions on the four L2 settlements'})
        path.write_text(''.join(line.rstrip()+'\n' for line in path.read_text().splitlines()))
        if preview:
            fig.savefig(preview,dpi=104)


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--preview')
    render(parser.parse_args().preview)
