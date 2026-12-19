if not __debug__:
    raise RuntimeError("Run without -O: assertions are part of the verifier.")
"""Independent dual-based Fraction verification of the S7 low-case trees."""
from fractions import Fraction as Q
from pathlib import Path
import json

ROOT = Path(__file__).resolve().parent
N = 2**24
A, B, C, RHO, CAP = Q(1,108), Q(1,27), Q(3,4), Q(7,4), Q(5,6)

def dual_bound(lo, hi):
    m = [(u+v)/2 for u,v in zip(lo,hi)]
    h = [(v-u)/2 for u,v in zip(lo,hi)]
    a,b,c,d,e,f = m
    x,y = max(d,f),max(a,c)
    val = A/(1-x)+A/(1-y)+B/(2-x-b)+B/(2-y-e)-C-a*b-c*d-e*f+sum(m)/2
    gg = [Q(1,2)-v for v in [b,a,d,c,f,e]]
    for inds, z, other in [((3,5),x,b), ((0,2),y,e)]:
        winners = [i for i in inds if m[i] == z]
        slope = A/(1-z)**2 + B/(2-z-other)**2
        for i in winners:
            gg[i] += slope/len(winners)
    gg[1] += B/(2-x-b)**2
    gg[4] += B/(2-y-e)**2
    bounds=[]
    # Equivalent necessary polynomial inequalities:
    # ab+cd+ef>=7/4; cd+ef>=11/12; ab+cd>=11/12; cd>=1/12.
    for pairs,target in [([(0,1),(2,3),(4,5)],Q(7,4)),
                         ([(2,3),(4,5)],Q(11,12)),
                         ([(0,1),(2,3)],Q(11,12)),
                         ([(2,3)],Q(1,12))]:
        gp=[Q(0)]*6
        req=target
        for i,j in pairs:
            req-=m[i]*m[j]+h[i]*h[j]
            gp[i]+=m[j];gp[j]+=m[i]
        if sum(t*r for t,r in zip(gp,h))<req:
            return None
        candidates=[Q(0)]+[g/t for g,t in zip(gg,gp) if t>0 and g>=0]
        dual=max(lam*req-sum(r*abs(g-lam*t) for r,g,t in zip(h,gg,gp))
                 for lam in candidates)
        bounds.append(val+dual-sum(r*r for r in h)/2)
    return max(bounds)

def verify(k):
    data=(ROOT/f's7_low_{k}.cert').read_bytes()
    lo=[Q(0)]*6;hi=[Q(1)]*6;hi[k]=Q(1,2)
    stack=[(lo,hi)];ptr=0;counts=[0,0,0];min_bound=None
    while stack:
        lo,hi=stack.pop()
        assert ptr<len(data)
        op=data[ptr];ptr+=1
        if op==0:
            assert min(hi[0]*hi[1],CAP)+hi[2]*hi[3]+min(hi[4]*hi[5],CAP)<RHO
            counts[0]+=1
        elif op==1:
            assert max(lo[0],lo[2],lo[3],lo[5])>=Q(80,81)
            counts[1]+=1
        elif op==2:
            bound=dual_bound(lo,hi)
            assert bound is None or bound>=0,(k,ptr,bound)
            if bound is not None:
                min_bound=bound if min_bound is None else min(min_bound,bound)
            counts[2]+=1
        else:
            j=op-3;assert 0<=j<6
            t=Q((int(lo[j]*N)+int(hi[j]*N))//2,N)
            assert lo[j]<t<hi[j]
            lh=hi.copy();lh[j]=t
            rl=lo.copy();rl[j]=t
            stack.append((rl,hi));stack.append((lo,lh))
    assert ptr==len(data)
    return dict(coordinate=k,nodes=ptr,leaves=counts,minimum=str(min_bound))

if __name__=='__main__':
    print(json.dumps([verify(k) for k in range(3)],indent=2))
