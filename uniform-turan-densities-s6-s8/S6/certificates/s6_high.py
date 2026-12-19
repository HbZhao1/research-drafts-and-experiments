"""Independent exact two-dimensional envelope certificate for high coordinates.

All accepted cells use rational interval lower bounds; no floating point enters.
"""
from fractions import Fraction as Q
from math import isqrt
import json
from pathlib import Path

A=Q(3,250);B=Q(6,125);C=Q(21,25);K=Q(3,5)
L=1<<50

def sqrt_down(q):
    assert q>=0
    v=isqrt(q.numerator*L*L//q.denominator)
    return Q(v,L)
def sqrt_up(q):
    v=sqrt_down(q)
    return v if v*v==q else v+Q(1,L)

def clip(t,low,high):return max(low,min(high,t))
def local_t_bounds(u,v):
    m=Q(1,2)-v
    assert m>0
    if B <= m*u*u:return u,u
    if B >= m*(u+K)*(u+K):return u+K,u+K
    q=B/m
    return sqrt_down(q),sqrt_up(q)
def t_bounds_rectangle(u0,u1,v0,v1):
    a=clip(sqrt_down(B/(Q(1,2)-v0)),u0,u0+K)
    b=clip(sqrt_up(B/(Q(1,2)-v1)),u1,u1+K)
    return a,b

def b_bounds_rectangle(u0,u1,v0,v1):
    # b*(u,v) increases with u, decreases with v
    tl,tu=local_t_bounds(u0,v1)
    low=1+u0-tu
    tl,tu=local_t_bounds(u1,v0)
    high=1+u1-tl
    return low,high

def E_lower(u,v):
    m=Q(1,2)-v
    if B<=m*u*u:return B/u-m
    if B>=m*(u+K)**2:return B/(u+K)-K*m
    return 2*sqrt_down(B*m)-m*(1+u)

def Gamma_lower(u,v):
    return A/u+A/v+E_lower(u,v)+E_lower(v,u)+1-u*v-C

def grad_bounds(u0,u1,v0,v1):
    tlo,thi=t_bounds_rectangle(u0,u1,v0,v1)
    bmin,bmax=b_bounds_rectangle(v0,v1,u0,u1)
    gu_lo= -A/u0**2-B/tlo**2-v1+bmin
    gu_hi= -A/u1**2-B/thi**2-v0+bmax
    tlo,thi=t_bounds_rectangle(v0,v1,u0,u1)
    bmin,bmax=b_bounds_rectangle(u0,u1,v0,v1)
    gv_lo= -A/v0**2-B/tlo**2-u1+bmin
    gv_hi= -A/v1**2-B/thi**2-u0+bmax
    assert gu_lo<=gu_hi and gv_lo<=gv_hi
    return max(abs(gu_lo),abs(gu_hi)),max(abs(gv_lo),abs(gv_hi))

def test_rect(u0,u1,v0,v1):
    if u0>=Q(19,100) and u1<=Q(21,100) and v0>=Q(19,100) and v1<=Q(21,100):
        return 0,Q(0),Q(0),Q(0)
    um=(u0+u1)/2;vm=(v0+v1)/2
    hu=(u1-u0)/2;hv=(v1-v0)/2
    mu,mv=grad_bounds(u0,u1,v0,v1)
    lower=Gamma_lower(um,vm)-mu*hu-mv*hv
    if lower>=0:return 1,lower,mu*hu,mv*hv
    return None,lower,mu*hu,mv*hv

def generate(limit=200000):
    l=Q(1,70);h=Q(2,5)
    stack=[(l,h,l,h,0)]
    out=bytearray();counts=[0,0];lowest=None;depth=0
    while stack:
        u0,u1,v0,v1,dp=stack.pop();depth=max(depth,dp)
        if len(out)>limit:raise RuntimeError('too many boxes')
        kind,margin,cu,cv=test_rect(u0,u1,v0,v1)
        if kind is not None:
            out.append(kind);counts[kind]+=1
            if kind==1:lowest=margin if lowest is None else min(lowest,margin)
            continue
        i=0 if cu>=cv else 1
        out.append(2+i)
        if i==0:
            mid=(u0+u1)/2
            stack.append((mid,u1,v0,v1,dp+1));stack.append((u0,mid,v0,v1,dp+1))
        else:
            mid=(v0+v1)/2
            stack.append((u0,u1,mid,v1,dp+1));stack.append((u0,u1,v0,mid,dp+1))
    return out,{'nodes':len(out),'leaf_counts':counts,'maxdepth':depth,'min_interval_margin':str(lowest)}

if __name__=='__main__':
    out,meta=generate()
    path=Path(__file__).parent
    (path/'s6_high.cert').write_bytes(out)
    (path/'s6_high.json').write_text(json.dumps(meta,indent=2)+'\n')
    print(meta)
