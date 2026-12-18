# Tower lower bounds for tight cycles versus cliques

For $s>k$, the tight $k$-uniform cycle $C_s^{(k)}$ has vertex set $\mathbb Z/s\mathbb Z$ and edges $\{i,i+1,\ldots,i+k-1\}$, with indices taken modulo $s$. Let $r_k(C_s^{(k)},n)$ be the least $N$ such that every $N$-vertex $k$-graph contains $C_s^{(k)}$ or an independent set of size $n$. Define $\operatorname{twr}_1(x)=x$ and $\operatorname{twr}_{j+1}(x)=2^{\operatorname{twr}_j(x)}$.

**Theorem.** For every $k\ge4$ there are constants $c_k>0$ and $n_0(k)$ such that, for every $s>k$ with $k\nmid s$ and every $n\ge n_0(k)$,

$$r_k(C_s^{(k)},n)>\operatorname{twr}_{k-2}(c_k n).$$

This gives a tower height growing with $k$ in the range highlighted by [Mubayi and Suk, Problem 8.10](https://homepages.math.uic.edu/~mubayi/papers/HypRamSurvey_050618.pdf), including $s=k+2$. The construction uses ordered bipartitions of edges that are compatible on tight overlaps and adapts the two-input stepping-up method of [He, Nie, Wigderson and Yu](https://arxiv.org/abs/2507.05641).

## 1. Consistent cuts exclude the cycle

Order the vertices of an $r$-graph. Give each edge $e=\{x_1<\cdots<x_r\}$ a cut size $d(e)\in\{1,\ldots,r-1\}$ and label $x_1,\ldots,x_{d(e)}$ with $L$ and the remaining vertices with $R$. The cuts are **consistent** if edges sharing $r-1$ vertices have the same cut size and agree on the labels of all shared vertices.

In a tight cycle, consecutive edges are adjacent in this sense, so they all have one cut size $d$. Each vertex occurs in $k$ consecutive cycle edges, throughout which its label is fixed. If $\ell$ cycle vertices have label $L$, double-counting the $L$ incidences gives $sd=k\ell$. Consequently,

$$\frac{k}{\gcd(k,s)}\mid d.$$

When $k\nmid s$, put $q=k/\gcd(k,s)\ge2$. A $k$-graph with consistent cuts, no cut divisible by $q$, and small independence number therefore gives the desired lower bound.

## 2. The forbidden-residue construction

We prove the following stronger inductive statement. For any $q\ge2$, residue $z\pmod q$, rank $r\ge4$, and sufficiently large $m$, there is an ordered $r$-graph $G_r(z)$ on $\operatorname{twr}_{r-2}(m)$ vertices with consistent cuts avoiding $d(e)\equiv z\pmod q$, such that

$$\alpha(G_4(z))\le C_4\sqrt m,\qquad \alpha(G_r(z))\le C_r m\quad(r\ge5).$$

The constants depend on $r$ alone.

### Base case: four-uniform graphs

Choose $d\in\{1,2\}$ with $d\not\equiv z\pmod q$. On $[2^m]$, label each triple independently and uniformly by one of $R^3,LR^2,L^2R,L^3$. Retain a four-set precisely when each of its four triples has the labels induced by $L^dR^{4-d}$; give the retained set cut $d$. Any two retained edges sharing a triple agree on its labels, so the cuts are consistent.

Each four-set is retained with probability $4^{-4}$. In any fixed $t$-set one can greedily choose at least $\binom{t}{4}/[4(t-3)]$ four-sets with pairwise disjoint collections of triples. Their retention events are independent. Thus the expected number of independent $t$-sets is at most

$$\binom{2^m}{t}\exp\!\left(-4^{-4}\frac{\binom{t}{4}}{4(t-3)}\right)<1$$

for $t=\lceil C_4\sqrt m\rceil$ and a sufficiently large absolute constant $C_4$. This gives the base case.

### Step from rank $r-1$ to rank $r$

Let $r\ge5$ and $M=\operatorname{twr}_{r-3}(m)$. The new ordered vertex set consists of the $2^M$ binary strings of length $M$. For $x<y$, let $\delta(x,y)$ be their highest differing bit position. If $x<y<w$, then $\delta(x,y)\ne\delta(y,w)$ and

$$\delta(x,w)=\max\{\delta(x,y),\delta(y,w)\}.$$

For $x_1<\cdots<x_r$, write $\delta_i=\delta(x_i,x_{i+1})$. The largest gap is unique; splitting there and recursing produces an ordered binary tree on the vertices. A shape $(a,b)$ specifies $a$ leaves on the left of the root and $b$ on the right. Nested parentheses specify further splits.

Use $G_{r-1}(z-1)$ and $G_{r-1}(z)$ on the bit positions $[M]$. The edges of $G_r(z)$ are selected by three rules:

1. If $\delta_1<\cdots<\delta_{r-1}$, retain the $r$-set when its gap set is an edge of $G_{r-1}(z-1)$; prefix $L$ to the lower label word.
2. If $\delta_1>\cdots>\delta_{r-1}$, reflect the gaps to the increasing list $M+1-\delta_1,\ldots,M+1-\delta_{r-1}$. Retain the set when that list is an edge of $G_{r-1}(z)$; append $R$ to the lower label word.
3. Retain the following additional tree shapes, labelling the left root child entirely $L$ and the right root child entirely $R$. Discard all other sets.

| Rank | Condition | Additional shapes | Cut sizes |
| --- | --- | --- | --- |
| $5$ | $z\not\equiv2\pmod q$ | `(2,(2,1))` | $2$ |
| $5$ | $z\equiv2\pmod q$ | `((1,2),2)` | $3$ |
| $6$ | $z\not\equiv3\pmod q$ | `(3,3)` | $3$ |
| $6$ | $z\equiv3\pmod q$ | `(2,(3,1))` and `((1,3),2)` | $2,4$ |
| $r\ge7$ | $z\not\equiv3\pmod q$ | `(3,r-3)` | $3$ |
| $r\ge7$ | $z\equiv3\pmod q$ | `(4,r-4)` | $4$ |

Every cut avoids $z$: the first rule adds one to a lower cut avoiding $z-1$, the second preserves a cut avoiding $z$, and the table chooses a different residue. Deleting one vertex preserves the direction of a monotone gap sequence. No face of an additional shape is monotone. Two additional edges sharing a face have the same root split and induced labels, including when both rank-six shapes occur. Among two increasing edges, the corresponding lower edges are equal or share a face; the lower consistency condition transfers the labels of all surviving vertices. The initial vertex is always $L$. The decreasing case is reflected, with the final vertex always $R$. These observations establish consistency at rank $r$.

## 3. Independence number

Let $A$ be the larger of the independence numbers of the two lower graphs, and let $S$ be independent in $G_r(z)$. Every monotone subset of $S$ has at most $A+1$ vertices: any $r-1$ selected gaps are realized by an $r$-subset, so their positions (reflected when decreasing) form an independent set in the appropriate lower graph.

Let $h$ be the height of the ordered binary tree of $S$. At least half the steps on a deepest root-to-leaf path go in one direction. Choosing the terminal leaf and one leaf in the unused sibling subtree at each of those steps produces a monotone set. Hence $h\le2A$.

Because $S$ contains no additional edge, its tree avoids the shapes in the table. A tree of height at most $h$ avoiding the root split $(a,b)$ has at most $1+\max\{a-1,b-1\}h$ leaves: at each split, discard the child that is too small and continue down the other one. This gives $O_r(A)$ leaves for the rank-six shape `(3,3)` and all ranks $r\ge7$.

At rank five, avoiding `(2,(2,1))` or its reflection gives at most $1+h(1+h)=O(A^2)$ leaves. Since the rank-four bound is $A=O(\sqrt m)$, the rank-five bound is $O(m)$. At rank six with the two shapes `(2,(3,1))` and `((1,3),2)`, discard single-leaf children along a path. When both sides of a split have at least two leaves, the left side avoids `(1,3)` and the right side avoids `(3,1)`; each has at most $1+2h$ leaves. The total is at most $h+2(1+2h)=O(A)$. Thus the bound stays $O_r(m)$ from rank five onward.

Finally, set $r=k$, $q=k/\gcd(k,s)$, and $z=0$. The first section excludes $C_s^{(k)}$. Taking $m$ proportional to $n$ with a sufficiently small factor gives $\alpha(G_k(0))<n$ and at least $\operatorname{twr}_{k-2}(c_k n)$ vertices. This proves the theorem.

For comparison, if $k\mid s$, then $C_s^{(k)}$ embeds in a complete $k$-partite $k$-graph with bounded part sizes. The classical multipartite extremal bound and a random $n$-set give a polynomial upper bound on $r_k(C_s^{(k)},n)$ for fixed $k,s$.

## Finite checks

Run [verify.py](verify.py) as `python3 tight-cycles/verify.py` from the repository root, or `python3 verify.py` from this directory. Python 3.9 or newer and the standard library suffice; keep assertions enabled. The script enumerates ordered binary-tree shapes through rank 12 and checks the additional-shape face labels and monotone face inheritance. It also checks the forbidden cut residues for $2\le q\le2r+1$ and every $z\pmod q$. It ends with `All finite checks passed.`

The induction above handles arbitrary rank; the script checks the finite configurations and residue cases through rank 12.
