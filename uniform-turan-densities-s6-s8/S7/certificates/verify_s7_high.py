"""Exact high-region verification. See the analytic certificate section in the root README."""
if not __debug__:
    raise RuntimeError("Run without -O: assertions are part of the verifier.")
from fractions import Fraction as F
from math import isqrt
import time,json
A=F(1,108);B=F(1,27);C=F(3,4);H=F(1,2)
DEN=2**60
# Exact checks for the analytic parts used below.
assert 128*A>C
assert B==4*A
assert A/F(3,16)**3==F(1024,729)>1
assert F(32,297)>F(11,64)**2
assert F(64,567)<F(11,32)**2
assert F(53,64)>F(13,16)
# At x=y=b=e=5/6, Q=0 and all four first derivatives vanish.
r=F(5,6)
assert 2*A/(1-r)+2*B/(2-2*r)-C==(3*r*r-3*r)
assert A/(1-r)**2+B/(2-2*r)**2==2*r-1
assert B/(2-2*r)**2==r-F(1,2)


def sqrt_bounds(z):
 k=isqrt(z.numerator*DEN*DEN//z.denominator)
 lo=F(k,DEN)
 return lo,F(k+1,DEN)

def qbounds(u,v):
 if v==H:return (u+H,u+H)
 lo,hi=sqrt_bounds(B/(H-v))
 return min(max(lo,u),u+H), min(max(hi,u),u+H)

def b_bounds(ul,uh,vl,vh):
 _,qu=qbounds(ul,vh)
 ql,_=qbounds(uh,vl)
 return max(H,1+ul-qu),min(F(1),1+uh-ql)

def EE(u,v):
 m=H-v
 if B<=m*u*u:return B/u-m
 if B>=m*(u+H)**2:return B/(u+H)-m/2
 lo,_=sqrt_bounds(B*m)
 return 2*lo-m*(1+u)

def lower(box):
 ul,uh,vl,vh=box;u=(ul+uh)/2;v=(vl+vh)/2
 cen=A/u+A/v+EE(u,v)+EE(v,u)+1-u*v-C
 ql,_=qbounds(ul,vl);_,qh=qbounds(uh,vh)
 el,eh=b_bounds(vl,vh,ul,uh)
 dul=-A/(ul*ul)-B/(ql*ql)-vh+el
 duh=-A/(uh*uh)-B/(qh*qh)-vl+eh
 ql,_=qbounds(vl,ul);_,qh=qbounds(vh,uh)
 bl,bh=b_bounds(ul,uh,vl,vh)
 dvl=-A/(vl*vl)-B/(ql*ql)-uh+bl
 dvh=-A/(vh*vh)-B/(qh*qh)-ul+bh
 eu=max(abs(dul),abs(duh))*(uh-ul)/2
 ev=max(abs(dvl),abs(dvh))*(vh-vl)/2
 return cen-eu-ev,eu,ev

# Outside this square, A/u >= A*128 > C, and every pair contribution to F is non-positive.
# The central square [5/32,11/64]^2 is covered analytically by the positive Hessian on [13/16,1]^4.
stack=[(F(1,128),H,F(1,128),H)]
visited=certified=central=0;maxdepth=0
start=time.monotonic()
while stack:
 box=stack.pop();visited+=1
 ul,uh,vl,vh=box
 if ul>=F(5,32) and uh<=F(11,64) and vl>=F(5,32) and vh<=F(11,64):
  central+=1;continue
 lb,eu,ev=lower(box)
 if lb>=0:certified+=1;continue
 if visited%10000==0:print('progress',visited,len(stack),time.monotonic()-start,flush=True)
 if min(uh-ul,vh-vl)<F(1,2**30):
  print('FAILED tiny box',box,float(lb));raise SystemExit(1)
 if eu>=ev:
  mid=(ul+uh)/2;stack.extend([(ul,mid,vl,vh),(mid,uh,vl,vh)])
 else:
  mid=(vl+vh)/2;stack.extend([(ul,uh,vl,mid),(ul,uh,mid,vh)])
print(json.dumps({'result':'proved k7 high-degree majorant','visited':visited,'certified_by_interval':certified,'certified_by_hessian':central,'seconds':time.monotonic()-start}),flush=True)
