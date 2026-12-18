"""Identify hidden round trips whose two possible load histories rejoin."""
from copy import copy

from .load_signal import Visits, shuttle
from .law import BOOKINGS, HERE

END = 60
KEYS = [f'L{l}-{s}' for l,s in BOOKINGS if l==2]


def pulse(row):
    """Signed gains added to the hold ledger if a discrepancy is sent."""
    steps = zip(row['moves'],row['path'][:-1],row['path'][1:],strict=True)
    return [(w-1,e,row['kind']*(1 if a>b else -1)) for (w,e),a,b in steps]


def toggle(visits,rows):
    """Change only the decisions at the specified launches. No new random draws."""
    out = copy(visits)
    out.raw = visits.raw.copy()
    out.ends = visits.ends.copy()
    out.stock = visits.stock.copy()
    expect = {}
    flips = set()
    for r in rows:
        for n,(t,e,gain) in enumerate(pulse(r)):
            h = t*visits.M+visits.edge.index(e)
            if h in expect:
                return None
            if n==0:
                flips.add(h)
            expect[h] = gain*(-1 if r['sent'] else 1)
    if not rows:
        return out
    carry = [0]*visits.n
    for w in range(min(expect)//visits.M,1+max(expect)//visits.M):
        for i,(a,b) in enumerate(visits.pair):
            h = w*visits.M+i
            if not (carry[a] or carry[b] or h in expect):
                continue
            u,v,x,y,win = visits.raw[h]
            l,r = u+carry[a],v+carry[b]
            choice = win^(h in flips)
            first = (l+r+choice)//2
            second = l+r-first
            if (first-l)-(x-u)!=expect.get(h,0):
                return None
            out.raw[h] = l,r,first,second,choice
            carry[a],carry[b] = first-x,second-y
            if (h in expect and h not in flips and
                    any(row['contact']==visits.address(h) for row in rows) and
                    len(rows)==1 and any(carry)):
                return None
        end = [x+d for x,d in zip(visits.ends[w],carry,strict=True)]
        out.ends[w] = end
        out.stock[w] = end.count(0),end.count(2)
        if (0 in end and 2 in end)!=(w+1<visits.T):
            return None
    return out if not any(carry) else None


def select(book):
    rows = []
    for row in book.scan()[1]:
        if (shuttle(row) and row['reunion'] and row['launch'][0]>1
                and row['contact'][0]+12<=min(END,book.T) and toggle(book,[row]) is not None):
            rows.append(row)
            if len(rows)==4:
                break
    return rows


def settings(rows):
    return [(row['moves'],row['path'],row['kind']) for row in rows]


def exact(book):
    rows = select(book)
    truth = sum(int(r['sent'])<<i for i,r in enumerate(rows))
    valid = []
    for word in range(2**len(rows)):
        alt = toggle(book,[r for i,r in enumerate(rows) if (truth^word)>>i&1])
        if alt is None:
            raise ValueError('overlapping pulse assignments or a different stop')
        new = select(alt)
        if settings(new)!=settings(rows):
            continue
        if sum(int(r['sent'])<<i for i,r in enumerate(new))!=word:
            raise ValueError('wrong allocation')
        valid.append(word)
    if truth not in valid:
        raise ValueError('missing observed assignment')
    return rows,truth,valid


if __name__=='__main__':
    for key in KEYS:
        rows,truth,valid = exact(Visits(key))
        print(key,len(rows),truth,valid,[(r['launch'],r['contact'],r['sent']) for r in rows],flush=True)
