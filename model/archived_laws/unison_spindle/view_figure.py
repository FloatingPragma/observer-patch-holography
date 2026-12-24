"""Reproduce the two measured comparisons from the saved outputs."""
import json

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

from . import early_sky as sky
from .clock import HERE

ink, muted, line = '#142E47', '#4B6378', '#D6E2EB'
blue, teal, orange = '#2F58A7', '#007969', '#BA4805'


def figure():
    observations = json.loads((HERE/'growing_view.json').read_bytes())['reach']
    cmb = json.loads((HERE/'early_sky.json').read_bytes())
    plt.rcParams.update({'text.color': ink, 'axes.labelcolor': muted, 'xtick.color': muted,
                         'ytick.color': muted, 'font.size': 10, 'axes.spines.top': False,
                         'axes.spines.right': False, 'axes.edgecolor': line, 'axes.axisbelow': True})
    fig, (a, b) = plt.subplots(1, 2, figsize=(12, 5.1))
    fig.subplots_adjust(left=.067, right=.978, bottom=.23, top=.765, wspace=.26)
    for ax, label, title in [(a, 'SPINDLE   /   SHARED RECORDS', 'More distant bands respond later'),
                              (b, 'PLANCK   /   TEMPERATURE SKY', 'The simple sky reading misses the peak')]:
        ax.text(0, 1.31, label, fontsize=9, weight='bold', color=teal, transform=ax.transAxes)
        ax.text(0, 1.14, title, fontsize=14, weight='bold', transform=ax.transAxes)
        ax.grid(axis='y', color=line, lw=.65)
        ax.tick_params(length=0, pad=6)
    data = observations['shared']
    steps = np.array(observations['windows'])
    for i, (color, name) in enumerate([(teal,'Near'), (blue, 'Second'), ('#82518F','Third'), (orange,'Far')]):
        y = np.array(data['response'])[:, i]
        err = np.array(data['se'])[:, i]*observations['cutoff']
        a.fill_between(steps, y-err, y+err, color=color, alpha=.12, lw=0)
        a.plot(steps, y, color=color, lw=2, marker='o', ms=4)
        target = (.765, .69, .61, .31)[i]
        a.plot([36, 37.15], [y[-1], target], color=color, lw=.8)
        a.text(37.4, target, name, fontsize=9, va='center', color=color, weight='bold')
    a.axhline(observations['threshold'], lw=1, ls='--', color=muted, xmax=.805)
    a.text(11.7, .382, 'Half', color=muted, fontsize=9)
    a.set(xticks=steps, xlim=(11.5,43), ylim=(-.06,.85), xlabel='Lag at start of each four-write window')
    a.set_ylabel('Mean signed meter response')
    lo, y = np.loadtxt(sky.LOW, unpack=True)
    x, z, e = np.loadtxt(sky.HIGH, usecols=(0,1,2), unpack=True)
    b.set_xscale('log')
    b.scatter(lo, y, color=blue, s=12, zorder=3)
    use = x <= 500
    b.errorbar(x[use], z[use], yerr=e[use], color=blue, lw=1, marker='o', ms=3.7, capsize=2)
    ell = np.geomspace(2, 535, 180)
    b.plot(ell, sky.potential(ell)*cmb['sky']['potential']['gain'], color=orange, ls='--', lw=2)
    b.annotate('Measured power', (225, 5793), (15, 5240), color=blue, weight='bold',
               arrowprops=dict(arrowstyle='-', color=blue))
    b.annotate('Inverse-distance prediction', (62, 833), (4, 2740), color=orange,
               arrowprops=dict(arrowstyle='-', color=orange))
    b.set(xlim=(1.85, 580), ylim=(0,6400), xlabel='Angular multipole   ℓ', ylabel='Temperature power   Dℓ  (µK²)')
    ticks = [2,5,10,20,50,100,200,500]
    b.set_xticks(ticks, labels=ticks)
    fig.text(.067, .052, '66 launches on six spheres. Shading gives simultaneous 95%\nmeter noise intervals. Bands use the proposed chord ruler.',
             color=muted, fontsize=9, linespacing=1.45)
    fig.text(.576, .052, 'The gain uses ℓ = 2–29 only. Points above ℓ = 29 show\npublished bins with their quoted errors.', color=muted, fontsize=9, linespacing=1.45)
    fig.savefig(HERE/'growing_view.png', dpi=160)
    plt.close(fig)


if __name__ == '__main__':
    figure()
