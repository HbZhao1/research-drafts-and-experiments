"""Exact low-region tree verification. See the analytic certificate section in the root README."""
if not __debug__:
    raise RuntimeError("Run without -O: assertions are part of the verifier.")
from fractions import Fraction as F
from pathlib import Path
import json,time

SCALE=1<<24
A=F(5,686);B=F(10,343);C=F(33,49);S=F(93,49)

def tangent_lower(l,u):
    m=[F(x+y,2*SCALE) for x,y in zip(l,u)]
    h=[F(y-x,2*SCALE) for x,y in zip(l,u)]
    a,b,c,d,e,f=m
    x=max(d,f);y=max(a,c)
    p=a*b+c*d+e*f
    dx=1-x;dy=1-y;db=2-x-b;de=2-y-e
    assert min(dx,dy,db,de)>0
    g=A/dx+A/dy+B/db+B/de-C-p+sum(m)/2
    grad=[F(1,2)-b,F(1,2)-a,F(1,2)-d,F(1,2)-c,F(1,2)-f,F(1,2)-e]
    rx=A/dx**2+B/db**2;ry=A/dy**2+B/de**2
    if d>f:grad[3]+=rx
    elif f>d:grad[5]+=rx
    else:grad[3]+=rx/2;grad[5]+=rx/2
    if a>c:grad[0]+=ry
    elif c>a:grad[2]+=ry
    else:grad[0]+=ry/2;grad[2]+=ry/2
    grad[1]+=B/db**2;grad[4]+=B/de**2
    dp=[b,a,d,c,f,e]
    req=S-p-h[0]*h[1]-h[2]*h[3]-h[4]*h[5]
    got=F(0);linear=F(0);choices=[]
    for i in range(6):
        delta=-h[i] if grad[i]>=0 else h[i]
        linear+=grad[i]*delta;got+=dp[i]*delta
        if grad[i]>=0 and dp[i]>0:choices.append((grad[i]/dp[i],i))
    choices.sort()
    for _,i in choices:
        if got>=req:break
        increase=min(2*h[i],(req-got)/dp[i])
        linear+=grad[i]*increase;got+=dp[i]*increase
    if got<req:
        return None
    return g+linear-sum(t*t for t in h)/2

def verify(low):
    data=(Path(__file__).resolve().parent / f's8_low_{low}.cert').read_bytes()
    lower=[0]*6;upper=[SCALE]*6;upper[low]=SCALE//2
    stack=[(lower,upper)];pos=0;counts=[0,0,0];min_bound=None
    while stack:
        l,u=stack.pop()
        assert pos<len(data),'incomplete coverage'
        op=data[pos];pos+=1
        if op==0:
            pup=F(u[0]*u[1]+u[2]*u[3]+u[4]*u[5],SCALE*SCALE)
            assert pup<S,(low,pos,'invalid infeasibility leaf')
            counts[0]+=1
        elif op==1:
            assert max(l[3],l[5])*462>=457*SCALE or max(l[0],l[2])*462>=457*SCALE
            counts[1]+=1
        elif op==2:
            lb=tangent_lower(l,u)
            assert lb is None or lb>=0,(low,pos,'negative exact bound',lb)
            if lb is not None:min_bound=lb if min_bound is None else min(min_bound,lb)
            counts[2]+=1
        else:
            i=op-3;assert 0<=i<6
            mid=(l[i]+u[i])//2
            assert l[i]<mid<u[i]
            lu=u.copy();lu[i]=mid
            rl=l.copy();rl[i]=mid
            stack.append((rl,u));stack.append((l,lu))
    assert pos==len(data),'unused nodes'
    return {'low_coordinate':low,'nodes':len(data),'infeasible_leaves':counts[0],'exterior_leaves':counts[1],'tangent_leaves':counts[2],'minimum_exact_lower_bound':str(min_bound),'minimum_lower_bound_decimal':float(min_bound)}

if __name__=='__main__':
    start=time.monotonic()
    results=[verify(i) for i in range(3)]
    out={'verified':True,'arithmetic':'Python Fraction only','results':results,'seconds':time.monotonic()-start}
    print(json.dumps(out,indent=2),flush=True)
    (Path(__file__).resolve().parent / 's8_low_verification.json').write_text(json.dumps(out,indent=2)+'\n')
