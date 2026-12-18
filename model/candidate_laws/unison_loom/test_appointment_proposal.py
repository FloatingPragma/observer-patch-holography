"""Two-gap proposal. No simulated or imputed detector outcomes."""
import json
import numpy as np
from . import appointment_proposal as ap
from .test_moments import compare


def test_quiet_windows():
    report = json.loads((ap.HERE/'appointment_proposal.json').read_bytes())
    compare(ap.collect(),report)
    sites = []
    for folder in sorted((ap.HERE/'records').glob('L?-*')):
        with np.load(folder/'versions.npz') as z:
            t = int(z['passes'])
            for i in np.flatnonzero(z['hand'][t-1]):
                sites.append([folder.name,int(i),t,int(z['seal'][i])])
    assert len(sites)==108
    for name in ['ideal','tolerance']:
        chosen = report[name]['chosen']
        assert len(chosen)==len(set(map(tuple,chosen)))==report[name]['size']
        assert all(r in sites for r in chosen)
        high = (5+np.sqrt(5))/4
        low = (5-np.sqrt(5))/4
        offsets = np.outer(np.arange(1,79),[r[3]-r[2] for r in chosen])
        phase = 2*np.pi*offsets*(high/low)
        if name=='tolerance':
            miss = np.maximum(abs(np.angle(np.exp(1j*phase)))-.01,0.)
            p = (1+np.cos(miss))/2
            p = np.maximum(p,.001+.998*p)
        else:
            p = (1+np.cos(phase))/2
        assert np.prod(p,axis=1).max()<=report[name]['upper']<.05
        assert report[name]['zero_lower']>.95


def test_minimum_by_remaining_counts():
    # Independent exhaustive search at size 31 suffices by monotonicity.
    p = np.cos(np.pi*(3+np.sqrt(5))/2*np.outer(np.arange(1,79),[12,22,23,24]))**2
    for x in range(11):
        for y in range(7):
            m = 31-x-y
            n = np.arange(m+1)
            q = p[:,0,None]**n*p[:,1,None]**(m-n)
            assert ((q*(p[:,2]**x*p[:,3]**y)[:,None]).max(axis=0)>.05).all()
