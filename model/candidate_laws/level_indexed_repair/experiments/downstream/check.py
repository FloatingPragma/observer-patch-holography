"""Read both native records independently and rederive the single-unit detector windows."""
from collections import Counter
from copy import deepcopy
import gzip
from hashlib import sha256
import json
from pathlib import Path

HERE=Path(__file__).resolve().parent


def load(name):
    return json.loads(gzip.decompress(name.read_bytes()))


def ordinary(cold,source,records):
    nodes={int(k):deepcopy(s['state']) for k,s in cold.items()}
    counts={int(k):Counter(w&7 for w in bytes.fromhex(s['words'])) for k,s in cold.items()}
    current=source
    nodes[source]['stock']+=1
    for e in records:
        assert current==e['sender']
        s=nodes[current]
        k=s['hand']
        v=cold[str(current)]['neighbours'][k]
        assert e['door']==k and e['peer']==v and e['packet']==s['content']
        assert s['stock']==2
        counts[current][k]+=1
        assert counts[current][k]==e['sent']
        s['hand']=(k+1)%3
        s['stock']-=1
        s['entry']+=1
        assert e['issue']==s and e['outWord']==8*s['content'][0]+k
        if v in nodes:
            t=nodes[v]
            assert t==e['before'] and t['stock']==1 and t['content'][0]==s['content'][0]==31
            t['credit']+=1
            t['entry']+=1
            t['stock']+=1
            t['content'][1]=[max(i,j) for i,j in zip(t['content'][1],s['content'][1])]
            if v in (0,11):
                t['content'][1][int(v==11)]=t['credit']
            t['content'][2]=[i or j for i,j in zip(t['content'][2],s['content'][2])]
            assert e['receipt']==t
            assert e['inWord']==248+3+cold[str(v)]['intake'].index(current)
        current=v
    assert current not in nodes


def word(raw):
    return bytes.fromhex(raw['words'])


def main():
    cold=load(HERE/'opening.json.gz')['coldBooks']
    data=load(HERE/'flights.json.gz')
    assert data['planSHA256']==sha256((HERE/'PLAN.md').read_bytes()).hexdigest()
    for u,r in data['rays'].items():
        ordinary(cold,int(u),r)
    counts=Counter()
    for r in data['rows']:
        b,a=r['b'],r['a']
        left,right=data['rays'][str(b)][1:],data['rays'][str(a)]
        accum={j:[[],[]] for j in range(len(cold)) if j not in (a,b)}
        for i,(x,y) in enumerate(zip(left,right),1):
            assert all(x[k]==y[k] for k in ('sender','door','sent','peer','outWord'))
            for n,e in enumerate((x,y)):
                u,v=e['sender'],e['peer']
                if u in accum:
                    accum[u][n].append([e['issue'],e['outWord'],e['packet'],e.get('direct')])
                if v in accum:
                    accum[v][n].append([e['receipt'],e['inWord'],e['packet'],e.get('direct')])
            if x['peer']==b or x['peer']>=len(cold):
                break
        assert r['steps']==i and r['unequalBooks']==[j for j,z in accum.items() if z[0]!=z[1]]
        assert sorted(accum)==r['enrolled']
        counts[r['opposite'],bool(r['unequalBooks']),bool(r['onward'])]+=1
    assert counts[True,False,False]==11 and counts[True,True,True]==4
    active=load(HERE/'amplified.json.gz')
    assert active['planSHA256']==data['planSHA256']
    for row in active['rows']:
        left,sham,right,quiet=row['arms']
        assert left['triggered'] and left['reading']==sham['reading'] and not sham['triggered']
        assert right['reading']==quiet['reading'] and right['book']==quiet['book']
        if row['sourcePair']==[23,20]:
            assert [x['receive']['site'] for x in left['remote']]==[8,5,16]
            assert all(x['order']=='no later receipt at B' for x in left['remote'])
            book=left['book']['local']
            assert not any((w&7)>=3 for w in word(book['23']))
            for trial,peer in ((left,8),(sham,16)):
                s=trial['book']['local']['5']
                assert s['credit']+1==96 and s['priority'][(word(s)[0]&7)-3]==peer
        else:
            assert not left['path'] and not left['remote']
    print(len(data['rays']),'independent native rays;',len(data['rows']),'neutral coalitions;',len(active['rows']),'amplifier controls.')


if __name__=='__main__':
    main()
