"""Reconstruct spherical gateway meshes and compile retained-sector routes within each physical cell."""
from collections import Counter, deque
from functools import lru_cache
from itertools import pairwise
from model.executable_model import carrier

CELL=carrier.cell()
LOCAL=[set(x) for x in CELL.neighbours]


def short(adj,a,b):
    if a==b:return [a]
    q=deque([a]); prev={a:None}
    while q:
        x=q.popleft()
        for v in sorted(adj[x]):
            if v in prev:continue
            prev[v]=x
            if v==b:
                p=[v]
                while p[-1]!=a:p.append(prev[p[-1]])
                return p[::-1]
            q.append(v)
    raise ValueError('disconnected material addressing')


def rank(vectors):
    base={}
    for x in vectors:
        while x and x.bit_length() in base:
            x^=base[x.bit_length()]
        if x:base[x.bit_length()]=x
    return len(base)


def geometry(level):
    board=carrier.federation(level)
    n=board.cells;m=len(board.external)
    gates={tuple(sorted((a//12,b//12))):(a,b) for a,b in board.external}
    edge=sorted(gates)
    idx={v:i for i,v in enumerate(edge)}
    adj=[set() for _ in range(n)];gateways=[{} for _ in range(n)]
    for a,b in edge:
        adj[a].add(b);adj[b].add(a)
        u,v=gates[a,b];gateways[a][b]=u%12;gateways[b][a]=v%12
    def mask(path):
        result=0
        for a,b in pairwise(path):result^=1<<idx[tuple(sorted((a,b)))]
        return result
    faces=[]
    def walk(p):
        if len(p) in (5,6) and p[0] in adj[p[-1]] and p[1]<p[-1]:
            faces.append(tuple(p))
        if len(p)<6:
            for w in sorted(adj[p[-1]]):
                if w>p[0] and w not in p:walk(p+[w])
    for i in range(n):walk([i])
    faces.sort();masks=[mask([*p,p[0]]) for p in faces]
    assert len(faces)==m-n+2 and rank(masks)==m-n+1
    assert set(Counter(tuple(sorted((a,b))) for p in faces for a,b in pairwise([*p,p[0]])).values())=={2}
    paths={}
    for v in range(n):
        p=short(adj,0,v);paths.setdefault(len(p)-1,p)
    def boundary(x):
        out=0
        while x:
            b=x&-x;x^=b
            a,c=edge[b.bit_length()-1];out^=(1<<a)|(1<<c)
        return out
    assert not any(boundary(x) for x in masks)
    return {'n':n,'m':m,'edges':edge,'gates':gates,'gateway':gateways,'adj':adj,'faces':faces,
            'fm':masks,'idx':idx,'mask':mask,'boundary':boundary,'paths':paths}


class Cell:
    """Resident identities survive a transposition compiled from unlike-sector physical swaps."""
    def __init__(self,gateways,live):
        self.gateways=set(gateways)
        free=sorted(set(range(12))-self.gateways)
        self.matter=free[0]
        self.identity=list(range(12))
        # Q0 link material and neutral D mobile stock. Other stocks are
        # Q1 tracial transport vacancies except a reserved Q0 buffer.
        self.kinds=['link' if i in self.gateways else 'hole' for i in range(12)]
        self.kinds[self.matter]='charge' if live else 'blank'
        self.kinds[free[-1]]='blank'
        self.log=[]
    def category(self,p):
        return self.kinds[self.identity[p]]
    def sector(self,p):
        return self.category(p) in ('charge','hole')
    def exchange(self,u,v):
        assert v in LOCAL[u] and self.sector(u)!=self.sector(v)
        self.log.append((u,v,self.category(u),self.category(v)))
        self.identity[u],self.identity[v]=self.identity[v],self.identity[u]
    def adjacent(self,u,v):
        if self.sector(u)!=self.sector(v):
            self.exchange(u,v);return
        same=self.sector(u)
        # Find an opposite-sector vacancy next to both chosen sites without
        # disturbing them. A shortest such access path has only same-sector interior.
        free={i:(LOCAL[i]-{u,v}) for i in range(12) if i not in (u,v)}
        choices=[short(free,x,w) for x in free if self.sector(x)!=same for w in LOCAL[u]&LOCAL[v]]
        route=min(choices,key=lambda p:(len(p),p));w=route[-1]
        for a,b in pairwise(route):self.exchange(a,b)
        self.exchange(w,u);self.exchange(u,v);self.exchange(v,w)
        for a,b in pairwise(route[::-1]):self.exchange(a,b)
    def transpose(self,u,v):
        orig=self.identity.copy()
        p=short(LOCAL,u,v);there=list(pairwise(p))
        for a,b in there+there[:-1][::-1]:
            self.adjacent(a,b)
        orig[u],orig[v]=orig[v],orig[u]
        assert self.identity==orig
    def visit(self,rail):
        op=[]
        for token,dest in ((self.matter,2),(rail,3)):
            old=self.identity.index(token)
            self.transpose(old,dest);op.append((old,dest))
        assert self.identity[2]==self.matter and self.identity[3]==rail
        for a,b in reversed(op):self.transpose(a,b)
        assert self.identity==list(range(12))


@lru_cache(None)
def cross_plan(g1,g2,a,b):
    left=Cell(g1,True);right=Cell(g2,False)
    left.visit(a);right.visit(b)
    left.transpose(left.matter,a);right.transpose(right.matter,b)
    # A real Q1/Q0 retained exchange across the unique intercell gateway.
    assert left.category(a)=='charge' and right.category(b)=='blank'
    left.kinds[left.matter]='blank';right.kinds[right.matter]='charge'
    left.transpose(left.matter,a);right.transpose(right.matter,b)
    assert left.identity==right.identity==list(range(12))
    return left.log,right.log


@lru_cache(None)
def parked_visit(gateways,port):
    lab=Cell(gateways,False)
    lab.visit(port)
    return Counter(tuple(sorted((x,y))) for _,_,x,y in lab.log)


def audit_routes(g):
    longest=0;sample=None;all_shapes=Counter()
    offered={}
    for a,b in [v for e in g['edges'] for v in (e,e[::-1])]:
        u=g['gateway'][a][b];v=g['gateway'][b][a]
        left,right=cross_plan(tuple(sorted(g['gateway'][a].values())),tuple(sorted(g['gateway'][b].values())),u,v)
        seq=[(12*a+x,12*a+y,p,q) for x,y,p,q in left]+[(12*a+u,12*b+v,'charge','blank')]+[(12*b+x,12*b+y,p,q) for x,y,p,q in right]
        # Local template validates the time order of both bench contacts and
        # both staging/recovery sequences. This concatenation counts their costs.
        counts=Counter(tuple(sorted((p,q))) for _,_,p,q in seq)
        offered[a,b]=(dict(counts),len(seq));longest=max(longest,len(seq));all_shapes.update(counts)
        if sample is None:sample={'edge':[a,b],'gate':[12*a+u,12*b+v],
                       'left_local_order':left,'right_local_order':right,'external_order':'after staging, before restoring'}
    return offered,{'longest_unlike_transpositions_per_charged_hop':longest,'number_of_orders_verified':len(offered),
                    'total_transposition_checks_by_stock':{','.join(k):v for k,v in all_shapes.items()},'example':sample}
