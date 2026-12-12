"""Exact small circuits on the six-contact Level 202 aperture."""
from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path
import subprocess

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parents[1]/'row_09/sibling_flight/source.mjs'
LDC = HERE.parents[6]/'large-defect-collider/docs/LSS'
EDGES = [(i,(i+1)%6) for i in range(6)]+[(0,6)]
# (A,P,X,D,Y,Q,B). D and Y are the two output ports, B holds the partner.
RULES = {'registered':(0,-3), 'swapped':(-3,0), 'quarters':(F(-3,4),F(-9,4)),
         'thirds':(-1,-2), 'halves':(F(-3,2),F(-3,2)), 'zero':(0,0),
         'shifted':(F(-3,2),F(-9,2)), 'opposites':(F(3,2),F(-3,2))}


def check(ok, message):
    if not ok:
        raise ValueError(message)


def get_source():
    def verify(file, expected):
        actual = sha256(file.read_bytes()).hexdigest()
        check(actual==expected, file.name)
        return actual
    pins = dict(
        manifest=verify(HERE.parents[2]/'runs/manifest.json',
          'dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a'),
        source=verify(SOURCE,'d68ddc965007f997ff1537c46c8998d6e5ff5943844a6211d0d578175f5ebc3a'),
        reader=verify(LDC/'electric-field.js',
          '6ce1b645705dfc526f1aaf113cae019658b14aa7c821b0f57c1e810334f434c6'),
        decoder=verify(LDC/'player-camera.js',
          'a8060c8d769c77347ae970beb831fd705f8123bbfc2c7b6fb6a66c50ce64cc9a'),
        wasm=verify(LDC/'engine/lss.wasm',
          '2942b3a5d670dceea255782c1ec41f2b06817da0b794d75f14c83c35918f5916'))
    native=json.loads(subprocess.check_output(['node',SOURCE]))
    owners=native['rim']+[native['balance'][0]]
    check(len(set(owners))==7,'addresses')
    rows={r['id']:r for r in native['rows']}
    gates=[]
    for i,j in EDGES:
        a,b=rows[owners[i]],rows[owners[j]]
        s,t=a['peers'].index(b['id']),b['peers'].index(a['id'])
        x,y=a['words'][s],b['words'][t]
        rank=a['ranks'][s]
        check(rank and rank==b['ranks'][t] and (x>>4)==(y>>4)<2 and
              (x&3)==((y>>2)&3) and (y&3)==((x>>2)&3) and
              a['electric'][s]==-b['electric'][t],'reciprocal gate')
        gates.append(dict(edge=[i,j],slots=[s,t],receipts=[x,y],rank=rank))
    check(gates[6]['rank']==8 and gates[6]['receipts']==[18,24],'source')
    return native['kernelTerms'],dict(release='20261203-electric-seams-v1',owners=owners,
            contacts=gates,pins=dict(**pins,camera=native['camera_sha256']))


def weight(a):
    # Gaussian integer amplitudes. The common norm is counted at each splitter.
    return int(a.real)**2+int(a.imag)**2


def norm(bank):
    return sum(map(weight,bank.values()))


class Rig:
    def __init__(self,native,rule):
        self.kernel=native
        self.rule=rule
        u,l=RULES[rule]
        self.q={0:0,4:u,5:l,6:u+l}

    def column(self,x,y,op='exchange'):
        terms=self.kernel[op][f'{x},{y}']
        for term in terms:
            a,b=term['left'],term['right']
            delta=self.q[a]-self.q[x]
            check(delta==self.q[y]-self.q[b],'additivity')
            if self.rule=='registered':
                check(delta==term['changeThirds'],'deployed shift')
                delta=term['changeThirds']
            if op=='exchange':
                check(len(terms)==1 and (a,b)==(y,x) and term['amplitudeHalves']==2,
                      'expected full swap')
            yield a,b,delta,term

    def source(self,opening=(0,)):
        bank={}
        for a,b,delta,t in self.column(6,0,'repair'):
            for f in opening:
                key=((a,0,0,0,0,0,b),(f,)*6+(delta,),t['coin'],None)
                check(key not in bank and {a,b}=={4,5} and t['collar']==2,'strict')
                bank[key]=t['amplitudeHalves']
        check(norm(bank)==len(bank)==4*len(opening),'all branches retained')
        return bank

    def gate(self,bank,index,split=0,copy=False):
        """split = ±1 books I ± iS, without the common normalization."""
        result=defaultdict(complex)
        i,j=EDGES[index]
        for (x,f,coin,flag),amp in bank.items():
            if split:
                result[x,f,coin,(flag,0) if copy else flag]+=amp
            (a,b,d,_),=self.column(x[i],x[j])
            y,g=list(x),list(f)
            y[i],y[j],g[index]=a,b,f[index]+d
            result[tuple(y),tuple(g),coin,(flag,1) if copy else flag]+=amp*(1j*split if split else 1)
        check(norm(result)==norm(bank)*(2 if split else 1),'splitter norm')
        return {k:z for k,z in result.items() if z}

    def pass_once(self,bank,copy=False,sign=-1):
        bank=self.gate(bank,0,-1,copy)
        for index in (5,1,4,2):
            bank=self.gate(bank,index)
        return self.gate(bank,3,sign)

    def circuit(self,copy=False,sign=-1,opening=(0,)):
        bank=self.pass_once(self.source(opening),copy,sign)
        counts=[0,0]
        for (x,_,_,_),amp in bank.items():
            check((bool(x[3])+bool(x[4]))==1 and x[0]==x[1]==x[2]==x[5]==0,'wrong exit')
            counts[int(x[4]!=0)]+=weight(amp)
        return dict(weights=counts,P_D=str(F(counts[0],sum(counts))))

    def both(self,opening=(0,),copy=False):
        # D then Y. The first exit is retained. The link profile passes
        # unmeasured into the next exchange, never reset or re-prepared.
        first=self.pass_once(self.source(opening),copy)
        weights=[]
        for port,home in [(3,(2,1,0)),(4,(4,5))]:
            path={key:a for key,a in first.items() if key[0][port]}
            for edge in home:
                path=self.gate(path,edge)
            path=self.gate(path,6)   # the first product parks at B
            for x,_,_,_ in path:
                check(set((x[0],x[6]))=={4,5} and not any(x[1:6]),'source return')
            second=self.pass_once(path,copy)
            for end in (3,4):
                weights.append(sum(weight(a) for (x,_,_,_),a in second.items() if x[end]))
        total=sum(weights)
        check(total==64*len(opening),'exit pairs')
        return dict(DD_DY_YD_YY=weights,first_dark=str(F(sum(weights[2:]),total)),
                    both_dark=str(F(weights[3],total)))

    def bare(self,flip):
        """Separate tree control on an A=4, P=0 preparation, no active partner."""
        start={((4,0,0,0,0,0,0),(0,)*7,0,None):1}
        bank=self.gate(start,0,-1)
        # Apply a bare local permutation at each end. No link is shifted.
        if flip=='dressed':
            bank=self.gate(bank,0)
        else:
            swap={4:flip,flip:4}
            bank={(tuple(swap.get(i,i) for i in x[:2])+x[2:],f,c,k):a
                  for (x,f,c,k),a in bank.items()}
        bank=self.gate(bank,0,1)
        target=0 if flip==5 else 1
        return str(F(sum(weight(a) for (x,_,_,_),a in bank.items() if x[target]),norm(bank)))


def run():
    kernel,result=get_source()
    out={}
    for name,(u,l) in RULES.items():
        rig=Rig(kernel,name)
        p=rig.circuit()
        check(F(p['P_D'])==F(1,2)+F((u==0)+(l==0),4),'sharp prediction')
        out[name]=dict(charges=list(map(str,(u,l,u+l))),sharp=p,both=rig.both(),
                       weak_flip_at_A=rig.bare(5),load_flip_at_P=rig.bare(0),
                       dressed_at_P=rig.bare('dressed'))
    rig=Rig(kernel,'registered')
    result['rules']=out
    result['controls']=dict(path_copy=rig.circuit(copy=True),reversed=rig.circuit(sign=1),
        two_term_halves=Rig(kernel,'halves').circuit(opening=(0,F(3,2))),
        both_halves=Rig(kernel,'halves').both(opening=(0,F(3,2))),
        both_copied=rig.both(copy=True))
    return result


if __name__=='__main__':
    p=ArgumentParser()
    p.add_argument('--write',action='store_true')
    result=run()
    text=json.dumps(result,indent=2)+'\n'
    path=HERE/'readings.json'
    if p.parse_args().write:
        path.write_text(text)
    else:
        check(path.read_text()==text,'changed receipt')
    for name,row in result['rules'].items():
        print(name,row['sharp']['P_D'],row['weak_flip_at_A'],row['load_flip_at_P'])
    print(result['controls'])
