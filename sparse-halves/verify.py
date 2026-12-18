"""Exact certificate check for the 3/125 sparse-half bound. Python 3.10+."""
from itertools import combinations, permutations, product
from functools import lru_cache
from collections import defaultdict
import json, gzip
from pathlib import Path
M = 100000
Q = 1000000

def require(ok):
    if not ok:
        raise ValueError('invalid certificate')

def bit(i,j):
    if i>j: i,j=j,i
    return j*(j-1)//2+i

def relabel(g, p):
    return sum(((g >> bit(i,j))&1)<<t for t,(i,j) in
               enumerate((p[i],p[j]) for j in range(len(p)) for i in range(j)))

def independent(g,m,k):
    return not any((g>>bit(i,j))&1 for i,j in
                   combinations((i for i in range(k) if m>>i&1),2))

def canon(g,n):
    classes=defaultdict(list)
    for i in range(n):
        d=sum((g>>bit(i,j))&1 for j in range(n) if j!=i)
        classes[-d].append(i)
    return min(relabel(g,sum(parts,())) for parts in
               product(*(permutations(classes[j]) for j in sorted(classes))))

def generate():
    gs={0}
    for k in range(8):
        gs={canon(g+(m<<bit(0,k)),k+1) for g in gs for m in range(1<<k) if independent(g,m,k)}
    require(len(gs)==410)
    return sorted(gs)

def products(gs,keys):
    by_size=defaultdict(dict)
    for k,r,masks in keys:
        by_size[k][r]={v:j for j,v in enumerate(masks)}
        require(len(by_size[k][r])==len(masks))
    sums=[]
    for k,flags in by_size.items():
        h=(8-k)//2
        orders=defaultdict(list)
        for r in flags:
            for p in permutations(range(k)):
                q=tuple(p.index(i) for i in range(k))
                orders[relabel(r,p)].append((r,q))
        @lru_cache(None)
        def free(g):
            return min(relabel(g,tuple(range(k))+p) for p in permutations(range(k,k+h)))
        for i,g in enumerate(gs):
            for subset in combinations(range(8),k):
                tail=tuple(x for x in range(8) if x not in subset)
                for r,q in orders[relabel(g,subset)]:
                    root=tuple(subset[t] for t in q)
                    if k==6:
                        x,y=tail
                        u=sum(((g>>bit(x,t))&1)<<j for j,t in enumerate(root))
                        v=sum(((g>>bit(y,t))&1)<<j for j,t in enumerate(root))
                        e=(g>>bit(x,y))&1
                        sums.append((i,k,r,flags[r][r+(u<<15)],flags[r][r+(v<<15)],(u,v,e)))
                    else:
                        for half in combinations(tail[1:],h-1):
                            left=(tail[0],)+half
                            right=tuple(x for x in tail if x not in left)
                            a=free(relabel(g,root+left))
                            b=free(relabel(g,root+right))
                            sums.append((i,k,r,flags[r][a],flags[r][b],None))
    return sums

def local(rows,a,b,h,S):
    # Score of a pair with root neighbourhoods u,v and edge indicator e.
    tables=defaultdict(lambda:defaultdict(int))
    for w,g,kind,*data in rows:
        require(w>=0)
        patterns=[j for j in range(64) if independent(g,j,6)]
        if kind==0:
            lam,s=data
            require(len(s)==len(patterns) and max(map(abs,s))<=1000)
            z=dict(zip(patterns,s)); L=100*abs(lam)
            den=4*M*(L+2*h)*Q
            coef=[((e*M*(L+2*h)-8*h*(L+2*h)+(a+b-8*h)*e*(M//2)-a*b+16*h*h)*Q,
                   (e*M+4*L)*(L+2*h)) for e in (0,1)]
        else:
            require(1<=kind<=5)
            if kind<=3:require(all(0<=j<6 for j in data))
        T=tables[g]
        for u in patterns:
            for v in patterns:
                if u>v:continue
                for e in range(1 if u&v else 2):
                    if kind==0:
                        c,d=coef[e]
                        num=c+d*z[u]*z[v]
                        if lam<0:
                            num=((e*M-8*h)*(L+2*h)+(b-4*h)**2)*Q
                            num+=(e*M+4*L)*(L+2*h)*z[u]*z[v]
                            num+=(e*M-2*b)*(L+2*h)*1000*(z[u]+z[v])
                        t=-((-num*S)//den)
                    else:
                        if kind<=3:
                            i=data[0];x=(u>>i)&1;y=(v>>i)&1
                        if kind==1:
                            n=(1-x)*(1-y)*(e*M//2-4*h)
                        if kind==2:
                            j=data[1]; xx=(u>>j)&1;yy=(v>>j)&1
                            n=e*M//2*(1+(x-xx)*(y-yy))-4*h
                        if kind==3:n=2*M//5-(x+y)*M//2
                        if kind==4:n=e*M//2-a
                        if kind==5:n=b-e*M//2
                        t=n*S//M
                    T[u,v,e]+=w*t
    return tables

def reject_float(value):
    raise ValueError('integer certificate data required')

def load(record):
    a,b,h,S,blocks,rows=record
    require(S>0 and S%M==0 and 0<a<b<=M//4 and h>=M//50)
    keys=[(k,g,tuple(masks)) for k,g,masks,B in blocks]
    require(len(keys)==len(set((k,g) for k,g,m in keys))==48)
    require(all(k in {0,2,4,6} and 0<=g<1<<(k*(k-1)//2) and canon(g,k)==g for k,g,m in keys))
    return (a,b,h,S,blocks,rows,keys)

def verify(record,gs,common):
    a,b,h,S,blocks,rows,keys=load(record)
    require(h==2400)
    if 'keys' not in common:
        common['keys']=keys
        common['sums']=products(gs,keys)
    require(keys==common['keys'])
    gram={}
    for k,g,masks,B in blocks:
        require(len(B)==len(masks) and all(len(r)==len(B) for r in B))
        gram[k,g]=[[2*sum(x*y for x,y in zip(u,v)) for v in B] for u in B]
    T=local(rows,a,b,h,S)
    scores=[0]*410
    for i,k,g,x,y,extra in common['sums']:
        scores[i]+=gram[k,g][x][y]
        if extra:
            u,v,e=extra
            scores[i]+=T[g][min(u,v),max(u,v),e]
    print('m in', (a,b),'target',h,'in units of 1/100000',
          'max numerator',max(scores),'denominator',S*S,flush=True)
    require(max(scores)<0)
    return a,b,h

if __name__=='__main__':
    gs=generate(); print('Verified enumeration of',len(gs),'graphs.',flush=True)
    common={}
    with gzip.open(Path(__file__).with_name('certificates.json.gz'),'rt') as fd:
        records=json.load(fd,parse_float=reject_float,parse_constant=reject_float)
    require(len(records)==4)
    intervals=[verify(record,gs,common) for record in records]
    covered=9600  # m <= 0.096 follows from the constant fractional half.
    for a,b,h in sorted(intervals):
        if a<=covered and h==2400:
            covered=max(covered,b)
    require(covered>=18750)  # Above 3/16, use the independence-number bound.
    print('PASS. The full density range is covered.')
