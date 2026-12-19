# Uniform Turán densities of the stars S6, S7, and S8

Let $S_k$ be the 3-uniform star with a center and $k$ leaves: every edge consists of the center and two leaves. The results in this directory are

| Star | Uniform Turán density | Verifier |
| --- | ---: | --- |
| $S_6$ | $\pi_{\mathrm u}(S_6)=13/25$ | [S6/verify.py](S6/verify.py) |
| $S_7$ | $\pi_{\mathrm u}(S_7)=7/12$ | [S7/verify.py](S7/verify.py) |
| $S_8$ | $\pi_{\mathrm u}(S_8)=31/49$ | [S8/verify.py](S8/verify.py) |

Each case has its own exact certificates and verifier. The argument below gives the mathematical reduction and the finite certificate rules.

## 1. Palette lower bounds

By [Lamaison's palette theorem](https://arxiv.org/abs/2408.09643), the uniform Turán density of a 3-graph is the supremum of the densities of finite palettes it does not admit. A palette consists of colors $C$ and admissible ordered triples $\mathcal A\subseteq C^3$. The star $S_k$ admits a palette if some ordering of its vertices and coloring of its vertex pairs makes every edge's three pair colors an admissible triple.

For $q=k-1$, take $C=\mathbb Z/q\mathbb Z$ and

$$
\mathcal A=\{(i,j,\ell):i\ne j,\ j\ne\ell,\ \ell\ne i+1\}.
$$

For each first color $i$, there are $(q-1)+(q-2)^2$ admissible pairs $(j,\ell)$. Thus the palette density is

$$
p_k=\frac{(q-1)+(q-2)^2}{q^2}
    =\frac{k^2-5k+7}{(k-1)^2}.
$$

It is $S_k$-bad. In a hypothetical colored star, the colors of the spokes before the center are pairwise distinct, as are those after it; after shifting the former colors by $1$, all $k$ colors would be distinct in a set of size $k-1$. Therefore $\pi_{\mathrm u}(S_k)\ge p_k$.

## 2. Local restrictions on a bad palette

Fix an $S_k$-bad palette, nonnegative color weights $w_v$ summing to $1$, and weighted density

$$
D=\sum_{(i,j,\ell)\in\mathcal A} w_iw_jw_\ell.
$$

For $i\ne j$, let $R_{ij}(v,u)$ indicate whether some admissible triple has $v,u$ in positions $i,j$, and let $e_{ij}(v)=\sum_u w_uR_{ij}(v,u)$. At a color $v$ write

$$
(a,b,c,d,e,f)=(e_{12},e_{13},e_{21},e_{23},e_{31},e_{32}),\qquad
x=\max(d,f),\quad y=\max(a,c).
$$

Make a digraph on two copies of the color set. Its internal arcs are $R_{23}$ and $R_{12}$; a supported $R_{13}$ pair gives both cross arcs. A loop or a transitive tournament on $k$ vertices would yield a coloring of $S_k$. Hence the digraph is loopless and contains no transitive $k$-tournament.

We use the weighted degree estimate of [Lamaison and Wu](https://arxiv.org/abs/2409.03699). In a loopless digraph with no transitive $k$-tournament, with total vertex weight $M$ and $m(v)$ the larger weighted in- or out-degree,

$$
\sum_v\frac{w_v}{M-m(v)}\le k-1.
$$

For clarity, induct on $k$. Choose a vertex with maximum $m(v)=s$, and take the in- or out-neighborhood of weight $s$ that realizes it. The neighborhood is transitive-$(k-1)$-tournament-free and contributes at most $k-2$ by induction; the complement contributes at most $1$. Jensen's inequality also bounds the weighted arc density on a set of weight $t$ by $(k-2)t^2/(k-1)$.

Applying the estimate to the two internal copies and their union gives, with expectation over a color drawn according to $w$,

$$
\mathbb E\!\left(\frac1{1-x}+\frac1{1-y}\right)\le 2(k-1),\qquad
\mathbb E\!\left(\frac1{2-x-b}+\frac1{2-y-e}\right)\le k-1.
$$

Suppose a fixed bad palette has weighted density above $p_k$. Maximize its density on its finite weight simplex and discard zero-weight colors. The three coordinate slices $q_1(v),q_2(v),q_3(v)$ then satisfy, at every remaining color,

$$
q_1(v)+q_2(v)+q_3(v)=3D.
$$

Their support rectangles give $q_1\le ab$, $q_2\le cd$, $q_3\le ef$.

For $k=7$, the directed degree estimate further gives $q_1,q_3\le5/6$. Thus a hypothetical counterexample has

$$
\min(ab,5/6)+cd+\min(ef,5/6)\ge7/4.
$$

Equivalently, all four inequalities below hold:

$$
ab+cd+ef\ge7/4,\qquad cd+ef\ge11/12,\qquad
ab+cd\ge11/12,\qquad cd\ge1/12.
$$

For $k=8$, it suffices to use $ab+cd+ef\ge93/49$.

For $k=6$, the support intersection sharpens the first and third rectangle bounds. If two neighborhoods have weights $s,t$, their intersection has weight at least $(s+t-1)_+$, and the directed degree estimate removes at least one fifth of the complete directed density on it. Consequently

$$
q_1\le ab-\frac{(a+b-1)_+^2}{5},\qquad
q_2\le cd,\qquad
q_3\le ef-\frac{(e+f-1)_+^2}{5}.
$$

Set

$$
\Psi=ab+cd+ef-\frac{(a+b-1)_+^2+(e+f-1)_+^2}{5}.
$$

A hypothetical $S_6$ counterexample therefore satisfies $\Psi\ge39/25$. This strengthened condition is needed for the $S_6$ certificate.

## 3. The analytic inequalities imply the upper bounds

Put

$$
F=ab+cd+ef-\frac{a+b+c+d+e+f}{2}.
$$

Inclusion–exclusion for the three supported coordinate pairs gives $D\le1+\mathbb EF$. The following coefficients define the reciprocal majorants:

| $k$ | $A_k$ | $B_k$ | $C_k$ | Local condition |
| --- | ---: | ---: | ---: | --- |
| 6 | $3/250$ | $6/125$ | $21/25$ | $\Psi\ge39/25$ |
| 7 | $1/108$ | $1/27$ | $3/4$ | Capped four inequalities above |
| 8 | $5/686$ | $10/343$ | $33/49$ | $ab+cd+ef\ge93/49$ |

Write

$$
R_k=A_k\left(\frac1{1-x}+\frac1{1-y}\right)
    +B_k\left(\frac1{2-x-b}+\frac1{2-y-e}\right)-C_k.
$$

The exact inequalities established by the certificates are $F\le R_7$ and $F\le R_8$ under their respective local conditions. For $S_6$ let $L=a-c-d+f$; its exact inequality is

$$
F+\frac{L}{10}\le R_6\qquad\text{whenever }\Psi\ge39/25.
$$

Weighted in-degree and out-degree balance gives $\mathbb EL=0$. The preceding reciprocal estimates now imply in each case

$$
D\le1+2(k-1)A_k+(k-1)B_k-C_k=p_k.
$$

Together with the cyclic palettes, this yields the three values in the table.

## 4. Exact certification of the local inequalities

For the high-coordinate region, raise $a,c$ to $y$ and $d,f$ to $x$. This leaves $R_k$ unchanged and increases the expression being bounded when all coordinates are at least $3/5$ for $S_6$, or $1/2$ for $S_7,S_8$. It reduces all three cases to

$$
Q_k(x,y,b,e)=\frac{A_k}{1-x}+\frac{A_k}{1-y}
+\frac{B_k}{2-x-b}+\frac{B_k}{2-y-e}-C_k
-xy-xe-yb+x+y+\frac{b+e}{2}\ge0.
$$

Set $u=1-x$, $v=1-y$. For $k=7,8$, minimize over $b,e\in[1/2,1]$ separately. If $m=1/2-v$, the minimizing denominator in the $b$ term is

$$
t_*(u,v)=\min\!\left(u+\frac12,\max\!\left(u,\sqrt{\frac{B_k}{m}}\right)\right),
$$

with the endpoint defined continuously when $m=0$. The resulting two-variable envelope is

$$
\Gamma_k(u,v)=\frac{A_k}{u}+\frac{A_k}{v}
+E_k(u,v)+E_k(v,u)+1-uv-C_k,
$$

where $E_k(u,v)$ is the minimum of $B_k/(1+u-b)-(1/2-v)b$ over $1/2\le b\le1$. Its clipped formula and derivative intervals are implemented using exact rational bounds on square roots in the high-region verifiers.

For $S_6$, the same minimization uses $3/5\le b,e\le1$ and $t_*(u,v)$ clipped to $[u,u+2/5]$. The case $u\le1/70$ or $v\le1/70$ follows directly from a reciprocal term; the remaining square is $[1/70,2/5]^2$. For $S_7,S_8$, the corresponding square is $[1/128,1/2]^2$.

The central part follows from convexity. The central $(u,v)$ rectangles are $[19/100,21/100]^2$ for $S_6$, $[5/32,11/64]^2$ for $S_7$, and $[1/8,1/6]^2$ for $S_8$. The clipped minimizers on these rectangles lie in the respective four-variable convexity regions. In the four-variable form, the Hessian quadratic form is bounded below by

$$
\kappa\{2p^2+2q^2+(p+r)^2+(q+s)^2\}-2(pq+ps+qr).
$$

At $\kappa=1$ this is $(r+p-q)^2+(s-p+q)^2+(p+q)^2$. The constants are $\kappa_6=1500/1331$, $\kappa_7=1024/729$, and $\kappa_8=10240/9261$, all greater than $1$. The value and gradient of $Q_k$ vanish at $x=y=b=e=4/5,5/6,6/7$, respectively. Exact interval checks cover the rest of the two-dimensional squares.

For the low-coordinate region, reversal

$$
(a,b,c,d,e,f)\longmapsto(f,e,d,c,b,a)
$$

reduces coverage to the three boxes in which $a$, $b$, or $c$ is at most $3/5$ for $S_6$, or at most $1/2$ for $S_7,S_8$.

For $S_6$, each low-region tree has four leaf rules. A box is accepted if its upper corner violates $\Psi\ge39/25$; if its lower corner has $x\ge257/260$ or $y\ge257/260$; if a direct rational interval bound proves $R_6-F-L/10\ge0$; or if a rational Taylor bound and a nonnegative multiplier for $\Psi-39/25$ certify it. For the last rule, the checker bounds the Hessian below, makes it diagonally dominant with an explicit rational correction, and verifies a nonnegative lower bound over the entire box. It can also use a one-constraint linear dual bound. All formulas and branch decisions are in [S6/certificates/s6_exact.py](S6/certificates/s6_exact.py) and [S6/certificates/s6_high.py](S6/certificates/s6_high.py).

For $S_7,S_8$, let $G=R_k-F$. The function $G(z)+\|z\|^2/2$ is convex. On a box centered at $m$ with half-widths $h_i$, a subgradient $g$ therefore gives

$$
G(m+\delta)\ge G(m)+g\cdot\delta-\frac12\sum_i h_i^2.
$$

Each local product condition gives a necessary linear halfspace after bounding the bilinear remainder by the product of the two half-widths. The primary verifiers minimize $g\cdot\delta$ on that halfspace by an exact one-constraint fractional-knapsack calculation. Independent auditors use the rational dual bound

$$
g\cdot\delta\ge\lambda s-\sum_i h_i|g_i-\lambda p_i|\qquad(\lambda\ge0).
$$

A leaf is accepted when its upper corner violates the local condition, a reciprocal term alone dominates ($x$ or $y$ at least $80/81$ for $S_7$ or $457/462$ for $S_8$), or the exact box lower bound is nonnegative. The trees encode midpoint splits and verify both children and all leaves.

| Case | High-region nodes | Three low-region tree sizes |
| --- | ---: | ---: |
| $S_6$ | 515 | 18,257; 34,385; 15,201 |
| $S_7$ | 477 | 3,521; 3,907; 551 |
| $S_8$ | 323 | 513; 839; 319 |

## Run the verifiers

Use Python 3.10 or later, with no external packages. From the directory containing this README:

    python3 -I -S S6/verify.py
    python3 -I -S S7/verify.py
    python3 -I -S S8/verify.py

Each command checks only its own star and certificate directory. Run without the Python -O optimization flag: assertions are part of the checks. The S7 and S8 low-region scripts write their execution summaries into their own certificates directories.

## References

- A. Lamaison, [Palettes determine uniform Turán density](https://arxiv.org/abs/2408.09643).
- A. Lamaison and Z. Wu, [The uniform Turán density of large stars](https://arxiv.org/abs/2409.03699).
- H. Lin and W. Zhou, [Turán densities of stars in uniformly dense hypergraphs](https://arxiv.org/abs/2510.12576).
