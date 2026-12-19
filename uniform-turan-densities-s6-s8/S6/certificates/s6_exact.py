"""Exact rational primitives for the six-leaf star certificate.

Arithmetic used to certify inequality is exclusively Python Fraction/int.
No numerical feasibility optimization is used for accepted boxes.
"""
from fractions import Fraction as Q

A=Q(3,250); B=Q(6,125); C=Q(21,25); T=Q(39,25)
HALF=Q(1,2); FIFTH=Q(1,5)

def psi(z):
    a,b,c,d,e,f=z
    u=max(Q(0),a+b-1); v=max(Q(0),e+f-1)
    return a*b+c*d+e*f-(u*u+v*v)*FIFTH

def G(z):
    a,b,c,d,e,f=z
    x=max(d,f); y=max(a,c)
    if x>=1 or y>=1: return None
    F=a*b+c*d+e*f -sum(z)*HALF
    L=a-c-d+f
    R=A/(1-x)+A/(1-y)+B/(2-x-b)+B/(2-y-e)-C
    return R-F-L/10

def g_gradient(z):
    a,b,c,d,e,f=z
    x=max(d,f); y=max(a,c)
    dx=A/(1-x)**2+B/(2-x-b)**2
    dy=A/(1-y)**2+B/(2-y-e)**2
    g=[-b+HALF-Q(1,10), B/(2-x-b)**2-a+HALF,
       -d+HALF+Q(1,10), -c+HALF+Q(1,10), B/(2-y-e)**2-f+HALF, -e+HALF-Q(1,10)]
    if a>c:g[0]+=dy
    else:g[2]+=dy
    if d>f:g[3]+=dx
    else:g[5]+=dx
    return g

def psi_gradient(z):
    a,b,c,d,e,f=z
    u=Q(2,5)*max(Q(0),a+b-1);v=Q(2,5)*max(Q(0),e+f-1)
    p=[b-u,a-u,d,c,f-v,e-v]
    assert all(x>=0 for x in p), (z,p)
    return p

def dual_lower(g,p,h,s):
    # for all |delta_i|<=h_i, p·delta>=s, g·delta >= this lower bound
    candidates={Q(0)}
    candidates.update(g_i/p_i for g_i,p_i in zip(g,p) if p_i and g_i>=0)
    return max(l*s-sum(h_i*abs(g_i-l*p_i) for g_i,p_i,h_i in zip(g,p,h)) for l in candidates)

def taylor_remainder_bound(lo, m, h, lam=Q(0)):
    """Bound quadratic Taylor remainder by a scaled diagonally-dominant PSD matrix.

    The reciprocal functions are expanded at m and retain their exact
    positive curvature lower bound across the full rectangle.  To avoid
    nonsmoothness, replace each max in R by its midpoint-active variable;
    monotonicity makes this a valid underestimator that is tight at m.
    """
    ix=3 if m[3]>m[5] else 5
    iy=0 if m[0]>m[2] else 2
    mat=[[Q(0) for _ in range(6)] for _ in range(6)]
    def square(idx,k):mat[idx][idx]+=k
    def sum_square(i,j,k):
        mat[i][i]+=k; mat[j][j]+=k;mat[i][j]+=k;mat[j][i]+=k
    square(ix,A/(1-lo[ix])**3)
    square(iy,A/(1-lo[iy])**3)
    sum_square(ix,1,B/(2-lo[ix]-lo[1])**3)
    sum_square(iy,4,B/(2-lo[iy]-lo[4])**3)
    for i,j in [(0,1),(2,3),(4,5)]:
        mat[i][j]-=(1+lam)*HALF;mat[j][i]-=(1+lam)*HALF
    # Positive quadratic Bregman remainder for the active penalty branches.
    if lo[0]+lo[1]>=1 and lam:
        sum_square(0,1,lam*FIFTH)
    if lo[4]+lo[5]>=1 and lam:
        sum_square(4,5,lam*FIFTH)
    # For every |delta_i|<=h_i, delta^T M delta >= -sum(lambda_i).
    # M'=diag(h) M diag(h), lambda_i=max(0,sum_{j!=i}|M'_ij|-M'_ii)
    # implies M'+diag(lambda) is symmetric diagonally dominant, hence PSD.
    loads=[]
    for i in range(6):
        row=sum(abs(mat[i][j])*h[i]*h[j] for j in range(6) if j!=i)
        diag=mat[i][i]*h[i]*h[i]
        loads.append(max(Q(0),row-diag))
    return sum(loads)

def mixture_taylor_data(lo,m,h,lam=Q(0)):
    """A smooth convex minorant of the two max-reciprocal terms.

    For φ increasing, φ(max(d,f))>=t φ(d)+(1-t)φ(f).
    When the box crosses d=f, t=1/2; otherwise use t=0 or 1.
    Identically for a,c in the second pair.  This cures the nonsmooth
    diagonal which makes simple coordinate bisection expensive.
    """
    a,b,c,d,e,f=m
    if lo[3]>=m[5]+h[5]: wd=Q(1)
    elif lo[5]>=m[3]+h[3]:wd=Q(0)
    else:wd=HALF
    if lo[0]>=m[2]+h[2]:wa=Q(1)
    elif lo[2]>=m[0]+h[0]:wa=Q(0)
    else:wa=HALF
    # Even in noncrossing boxes, midpoint-dominance determines sharpest mix.
    # The (lo vs hi) tests above suffice to imply pointwise order.
    def phi(x,z):return A/(1-x)+B/(2-x-z)
    F=a*b+c*d+e*f-sum(m)*HALF
    L=a-c-d+f
    R=wd*phi(d,b)+(1-wd)*phi(f,b)+wa*phi(a,e)+(1-wa)*phi(c,e)-C
    value=R-F-L/10
    g=[-b+HALF-Q(1,10),-a+HALF,-d+HALF+Q(1,10),-c+HALF+Q(1,10),-f+HALF,-e+HALF-Q(1,10)]
    mat=[[Q(0) for j in range(6)] for i in range(6)]
    def pos_sq(i,j,w):
        mat[i][i]+=w;mat[j][j]+=w;mat[i][j]+=w;mat[j][i]+=w
    for ix,iz,weight in [(3,1,wd),(5,1,1-wd),(0,4,wa),(2,4,1-wa)]:
        if not weight:continue
        x,z=m[ix],m[iz]
        g[ix]+=weight*(A/(1-x)**2+B/(2-x-z)**2)
        g[iz]+=weight*B/(2-x-z)**2
        mat[ix][ix]+=weight*A/(1-lo[ix])**3
        pos_sq(ix,iz,weight*B/(2-lo[ix]-lo[iz])**3)
    for i,j in [(0,1),(2,3),(4,5)]:
        mat[i][j]-=(1+lam)*HALF;mat[j][i]-=(1+lam)*HALF
    if lo[0]+lo[1]>=1 and lam:pos_sq(0,1,lam*FIFTH)
    if lo[4]+lo[5]>=1 and lam:pos_sq(4,5,lam*FIFTH)
    loads=[]
    for i in range(6):
        cross=sum(abs(mat[i][j])*h[i]*h[j] for j in range(6) if j!=i)
        diag=mat[i][i]*h[i]*h[i]
        loads.append(max(Q(0),cross-diag))
    return value,g,sum(loads)

def mixture_box_bound(lo,hi):
    m=[(a+b)/2 for a,b in zip(lo,hi)]
    h=[(b-a)/2 for a,b in zip(lo,hi)]
    pm=psi_gradient(m)
    val,g,loading=mixture_taylor_data(lo,m,h)
    candidates={Q(0)}
    candidates.update(g_i/p_i for g_i,p_i in zip(g,pm) if p_i and g_i>=0)
    vals=[]
    for lam in candidates:
        v,grad,load=mixture_taylor_data(lo,m,h,lam)
        vals.append(v+lam*(T-psi(m))
             -sum(h_i*abs(g_i-lam*p_i) for h_i,g_i,p_i in zip(h,grad,pm))-load)
    return max(vals)

def box_cert(lo,hi,quick=True):
    """Return (kind, rational margin), kind 0 infeasible, 1 singular, 2 tangent, None split.
    Parent box assumed intersects [0,1]^6, no zero-width coordinates.
    """
    if psi(hi)<T:
        return 0, T-psi(hi)
    xlo=max(lo[3],lo[5]); ylo=max(lo[0],lo[2])
    # F+L/10 <= 1/5 on [0,1]^6; sufficient to discard x,y near the pole
    if xlo>=Q(257,260) or ylo>=Q(257,260):
        return 1, max(A/(1-xlo),A/(1-ylo))-(C+Q(1,5))
    # Exact monotonicity/vertex bound: R increases in x,y,b,e,
    # whereas F-L/10 is a sum of three independent bilinear pairs.
    # Evaluate each bilinear pair at four corners, with no relaxation other
    # than replacing min R and max polynomial separately.
    xl=max(lo[3],lo[5]); yl=max(lo[0],lo[2]);
    Rlower=A/(1-xl)+A/(1-yl)+B/(2-xl-lo[1])+B/(2-yl-lo[4])-C
    def pairmax(i,j,wi,wj):
        return max(u*v-wi*u-wj*v for u in (lo[i],hi[i]) for v in (lo[j],hi[j]))
    Fupper=pairmax(0,1,Q(2,5),HALF)+pairmax(2,3,Q(3,5),Q(3,5))+pairmax(4,5,HALF,Q(2,5))
    if Rlower>=Fupper:
        return 3,Rlower-Fupper
    m=[(a+b)/2 for a,b in zip(lo,hi)]
    h=[(b-a)/2 for a,b in zip(lo,hi)]
    if max(m[3],m[5])>=1 or max(m[0],m[2])>=1:
        return None,None
    gm=G(m); g=g_gradient(m);pm=psi_gradient(m)
    s=T-psi(m) - (h[0]*h[1]+h[2]*h[3]+h[4]*h[5])
    if sum(p_i*h_i for p_i,h_i in zip(pm,h))<s:
        return 0, s-sum(p_i*h_i for p_i,h_i in zip(pm,h))
    old_lower=gm -taylor_remainder_bound(lo,m,h) +dual_lower(g,pm,h,s)
    if old_lower>=0: return 2,old_lower
    candidates={Q(0)}
    candidates.update(g_i/p_i for g_i,p_i in zip(g,pm) if p_i and g_i>=0)
    lower=max(
        gm +lam*(T-psi(m))
          -sum(h_i*abs(g_i-lam*p_i) for h_i,g_i,p_i in zip(h,g,pm))
          -taylor_remainder_bound(lo,m,h,lam)
        for lam in candidates
    )
    if lower>=0:return 2,lower
    mixed=mixture_box_bound(lo,hi)
    if mixed>=0:return 2,mixed
    return None,max(old_lower,lower,mixed)

def split_box(lo,hi,i):
    mid=(lo[i]+hi[i])/2
    a=list(lo);b=list(hi);b[i]=mid
    c=list(lo);d=list(hi);c[i]=mid
    return (tuple(a),tuple(b)),(tuple(c),tuple(d))
