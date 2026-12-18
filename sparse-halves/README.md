# Sparse halves in triangle-free graphs

**Theorem.** Every triangle-free graph $G$ on $n\ge1$ vertices contains a set $S$ of $\lfloor n/2\rfloor$ vertices such that

$$e(G[S])\le \frac{3}{125}n^2.$$

The argument combines a fractional half with exact inequalities on eight sampled vertices. The supporting files are [verify.py](verify.py) and the four integer certificates in [certificates.json.gz](certificates.json.gz).

## 1. Fractional halves and the easy density ranges

Sample vertices uniformly and independently, with replacement. Put $W(x,y)=1$ when $xy$ is an edge (and $W(x,x)=0$), and define

$$m=\frac{e(G)}{n^2},\qquad q(f)=\frac12\mathbb E_{x,y}W(x,y)f(x)f(y),\qquad \beta=\min_{\mathbb E f=1/2}q(f),$$

where $0\le f\le1$. A minimizer can be rounded to a set of $\lfloor n/2\rfloor$ vertices at no greater cost: while two vertex weights are fractional, vary them with their sum fixed. The quadratic objective is concave along that segment because the coefficient of their product is nonnegative, so an endpoint is no worse. At most one fractional weight remains; if $n$ is odd, discard it. Thus it suffices to show $\beta\le h:=3/125$.

The constant function $f=1/2$ gives $\beta\le m/4\le h$ when $m\le4h=12/125=0.096$. For the other end, let $\alpha=\alpha(G)/n$. The neighborhood of a maximum-degree vertex is independent, so $\alpha\ge2m$. [Razborov's Theorem 3.6](https://arxiv.org/abs/2104.09406) gives, when $3/8\le\alpha\le1/2$,

$$\beta\le\frac{\alpha(1/2-\alpha)}2\le\frac3{128}<\frac3{125}.$$

If $\alpha\ge1/2$, an independent half gives $\beta=0$. Hence $m\ge3/16$ is settled. It remains to treat $12/125\le m\le3/16$.

## 2. Inequalities for a density interval

Fix an interval $a\le m\le b$ within the remaining range and suppose $\beta\ge h$. For any $0\le f\le1$, set $s=2\mathbb Ef-1$, $k=|s|$, and $D=q(f)+q(1-f)$. Scaling the heavier of $f,1-f$ to a half, and completing the lighter one to a half, gives

$$D\ge2h(1+k)^2-mk,\qquad 2q(f)\ge2h(1+k)^2-mk+ms.$$

For example, if $F$ is the heavier function, $B=q(F)$, and $A=q(1-F)$, then $B\ge h(1+k)^2$ and

$$h\le A+\frac{k}{1+k}(m-A-B)+\frac{k^2}{(1+k)^2}B.$$

These two estimates imply the displayed bounds. Completing the square, for every $\lambda\ge0$, now yields the symmetric correction

$$D+\lambda s^2-2h+\frac{(a+b-8h)m-ab+16h^2}{4(\lambda+2h)}\ge0,$$

and the asymmetric correction

$$2q(f)-bs+\lambda s^2-2h+\frac{(b-4h)^2}{4(\lambda+2h)}\ge0.$$

For the symmetric correction, use $(m-a)(m-b)\le0$ to bound the numerator below by $(m-4h)^2$. For the asymmetric correction, use $(m-b)s\ge-(b-m)k$. In both cases the resulting quadratic in $k$ is a square.

## 3. Nonnegative local scores

Choose six ordered root vertices. Write $u_i=W(x,i)$ and $v_i=W(y,i)$ for two further independently sampled vertices $x,y$, and $e=W(x,y)$. Under $\beta\ge h$, Razborov's bound above forces $\alpha<3/8$; in particular every degree is below $2n/5$. For each fixed root the following scores have nonnegative conditional expectation:

| Type | Score |
| --- | --- |
| 1 | $(1-u_i)(1-v_i)(e/2-4h)$ |
| 2 | $\tfrac e2[1+(u_i-u_j)(v_i-v_j)]-4h$ |
| 3 | $2/5-(u_i+v_i)/2$ |
| 4 | $e/2-a$ |
| 5 | $b-e/2$ |

For type 1, complete a half inside the complement of the neighborhood of root $i$. For type 2, the two differences of the neighborhoods of $i$ and $j$ are disjoint independent sets $A,B$. If $c$ is their crossing-edge mass, taking a fractional half on $A$, zero on $B$, and its complement shows $m-c\ge4\beta$. Types 3–5 follow from the degree and density bounds.

Type 0 uses a function $z$ from independent root-neighborhood patterns to $[-1,1]$. Put $U=z(u)$, $V=z(v)$, and $f(x)=(1+U)/2$. The expectations of the following two scores are the symmetric and asymmetric corrections, respectively:

$$\frac e4(1+UV)+\lambda UV-2h+\frac{(a+b-8h)e/2-ab+16h^2}{4(\lambda+2h)},$$

$$\frac e4(1+U)(1+V)-\frac b2(U+V)+\lambda UV-2h+\frac{(b-4h)^2}{4(\lambda+2h)}.$$

The certificate gives nonnegative integer weights for selected scores of types 0–5. A score contributes only when the root induces its specified graph.

## 4. Squares and the finite certificate

Root graphs have $k\in\{0,2,4,6\}$ vertices. Their triangle-free isomorphism classes number $1,2,7,38$ respectively. Each certificate assigns an integer row $B_F$ to every flag $F$ for each of these 48 roots. Split the remaining $8-k$ sampled positions equally into two independent groups giving flags $F,F'$. Conditional on the root,

$$\mathbb E\langle B_F,B_{F'}\rangle=\big\|\mathbb E B_F\big\|_2^2\ge0.$$

For every triangle-free graph $H$ on eight labeled positions, `verify.py` sums these squares over root injections and balanced splits, plus the weighted local scores. It rounds each scaled local score upward using integer arithmetic, obtaining an integer $T(H)$ with $\mathbb E T(H)\ge0$ under the assumed $a\le m\le b$ and $\beta\ge h$. The verifier enumerates the 410 triangle-free isomorphism classes on eight vertices and checks the following maxima; all interval endpoints and $h$ are in units of $10^{-5}$:

| $10^5a$ | $10^5b$ | $10^5h$ | $\max_H T(H)$ |
| ---: | ---: | ---: | ---: |
| 9600 | 13500 | 2400 | $-189680867148555400944$ |
| 13500 | 15100 | 2400 | $-87164315320029656494$ |
| 15100 | 16400 | 2400 | $-21498060368939709390$ |
| 16300 | 18750 | 2400 | $-8630236988985297978$ |

The intervals cover $[12/125,3/16]$. Since every $T(H)<0$, its expectation cannot be nonnegative. Therefore $\beta<h$ throughout this range. Together with the two easy ranges and rounding, this proves the theorem.

## Run the verifier

From the repository root, run `python3 sparse-halves/verify.py` with Python 3.10 or newer. Alternatively, enter the `sparse-halves` directory and run `python3 verify.py`. The script uses only the standard library. It reads the adjacent `certificates.json.gz`, checks all four bands with exact integer arithmetic, and prints `PASS. The full density range is covered.`
