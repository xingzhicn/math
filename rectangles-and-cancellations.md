# Rectangle covers and cancellation in incidence tensors

**张金霸 (Jinba Zhang)**

## Abstract

Replacing a bipartite graph by disjoint complete bipartite graphs can preserve all three dimensions of its incidence tensor. How much does this replacement change the tensor? We compare three quantities. For coordinate covers, an entropy maximization gives the exact exponential rate. An explicit distribution on the incidences of a graph with 24 edges bounds the ratio of every pair of corresponding spectral values by $1.26661848$. For complex linear covers, we quantify the dimension outside the prescribed support required to improve on a rectangle count. Over a finite field, analytic rank distinguishes the two tensors at every positive power, although for the eight-cycle the distinction disappears upon taking exponential rates.

## 1. A comparison with complete blocks

Let $B$ be a simple bipartite graph with parts $X,Y$ and edge set $E$. Over a field $k$, form the tensor
$$
 T_B=\sum_{(x,y)\in E} e_{xy}\otimes e_x\otimes e_y
 \quad\text{in}\quad k^E\otimes k^X\otimes k^Y .
$$
Here $e_{xy}$ is a distinct basis vector for each edge. Write $B^{[n]}$ for the bipartite graph on $X^n,Y^n$ with adjacency in every coordinate. Grouping like tensor factors identifies $T_B^{\otimes n}$ with $T_{B^{[n]}}$.

Suppose each $x$ has degree $b$, each $y$ has degree $a$, and $|X|=ca$, $|Y|=cb$ for integers $a,b\ge2$ and $c\ge1$. Put
$$
 D=cK_{a,b},\qquad |E|=cab.
$$
The notation denotes a disjoint union. Both tensors have dimensions $(cab,ca,cb)$. In $D^{[n]}$ the edges occupy $c^n$ disjoint rectangles, each of size $a^n\times b^n$.

Two examples will recur.

* For the eight-cycle, take $X=Y=\mathbb Z/4\mathbb Z$ in separate copies and join $x$ to $x$ and $x+1$. Here $a=b=c=2$.
* For a positive integer $m$, take two copies of the $2m$-subsets of a $4m$-set. Join two sets in opposite copies when their intersection has size $m$. Call this graph $G_m$. In its incidence graph $B_m$, the vertices on the left are the edges of $G_m$, and those on the right are its vertices. A left vertex is adjacent to its two endpoints. Thus
  $$
  a=\binom{2m}{m}^{\!2},\qquad b=2,\qquad c=\binom{4m}{2m}.
  $$
  At $m=1$ there are 24 edges in $G_1$ and 48 incidences in $B_1$.

Both examples admit automorphisms preserving the parts and acting transitively on edges. In the first, translations and the reflection $(x,y)\mapsto(-x,1-y)$ suffice. In the second, permutations of the ground set act transitively on the pairs with prescribed intersection, and interchange of the two copies exchanges the endpoints.

## 2. How many rectangles suffice?

For each $n$, let $R_n$ be the minimum number of rectangles of at most $a^n$ rows and $b^n$ columns covering the edges of $B^{[n]}$. Extra positions inside a rectangle are allowed. Write $L_n$ for the largest number of edges in one such rectangle.

A restriction of a tensor applies a linear map to each of its three factors. From a rectangle cover, assign each edge to just one covering rectangle. In each copy of the complete block map row and column vectors to the selected coordinates and map unused vectors to zero. In the first factor keep exactly the assigned edges and send their basis vectors to the corresponding edge vectors. This gives a restriction from $R_n$ copies in direct sum of $T_{K_{a^n,b^n}}$ to $T_B^{\otimes n}$.

Following Strassen [1], take $F$ to be nonnegative, additive on direct sums, multiplicative on tensor products, normalized to one on a nonzero scalar and monotone under restriction. Every nonzero tensor restricts to a nonzero scalar. The comparison therefore gives
$$
 \left(\frac{F(T_B)}{F(T_D)}\right)^n\le \frac{R_n}{c^n}.
 \tag{1}
$$

### 2.1. The coordinate rate

All entropies below are in bits. For an edge $(U,V)$ drawn from any distribution on $E$, form the triple
$$
 (H(U),H(V),H(U,V)).
$$
Let $\mathcal C$ be the convex hull of these triples and put
$$
 h=\max\{z:(s,t,z)\in\mathcal C,\ s\le\log_2 a,\ t\le\log_2 b\}.
$$
This hull is compact. A convex combination amounts to using several distributions on separate groups of coordinates.

**Theorem 1.** If $B$ is edge-transitive by automorphisms preserving the parts, then
$$
 \lim_{n\to\infty}\frac{\log_2 L_n}{n}=h,\qquad
 \lim_{n\to\infty}\frac{\log_2 R_n}{n}=\log_2|E|-h .
$$
In particular, over every field,
$$
 \frac{F(T_B)}{F(T_D)}\le 2^{\log_2(ab)-h}.
 \tag{2}
$$

**Proof.** Choose a uniform edge word among the $L_n$ words in a maximizing rectangle. In coordinate $i$ condition on all earlier pairs of letters. Average the resulting entropy triples over the past and over $i$. The third coordinate is $n^{-1}\log_2 L_n$ by the chain rule. The first is at most $H(U^n)/n\le\log_2 a$ since the past pairs contain the past row letters. The second is at most $\log_2 b$ by the same argument. This proves the upper estimate for $L_n$.

For the converse, first mix an optimizer with an arbitrarily small proportion of a point mass to make both inequalities strict. Approximate the mixing proportions and the distributions by rational ones. Choose $n$ divisible by all necessary denominators. In each group of coordinates prescribe the exact frequency of each edge. The multinomial formula and Stirling's estimate give $2^{nz-O(\log n)}$ edge words altogether, where $z$ is the averaged joint entropy. The numbers of possible row and column words are at most $2^{ns}$ and $2^{nt}$ by the multinomial bound. All these words therefore fit inside one allowed rectangle. Since $L_{n+r}\ge L_nL_r$, the estimate along multiples gives the full limiting lower bound as $z$ tends to $h$.

There are $|E|^n$ edges to cover. A uniform translate of a maximizing rectangle covers any given edge with probability $L_n/|E|^n$. Taking
$$
 \left\lceil (1+n\ln |E|)\frac{|E|^n}{L_n}\right\rceil
$$
independent translates leaves fewer than one edge uncovered in expectation. The counting lower bound $R_n\ge |E|^n/L_n$ gives the same exponential rate. Equation (1) finishes the proof. $\square$

One can also express the maximum as a minimum over two multipliers. With $P$ ranging over edge laws,
$$
 h=\min_{u,v\ge0}\left[
 u\log_2 a+v\log_2 b+
 \max_P\{H_P(U,V)-uH_P(U)-vH_P(V)\}\right].
$$
Indeed, adjoining all vectors $(r,s,-t)$ with $r,s,t\ge0$ to $\mathcal C$ by Minkowski addition gives a closed convex set with boundary point $(\log_2 a,\log_2 b,h)$. An outward supporting normal has signs $(-,-,+)$ allowing zeros. Its last entry is positive because the origin is feasible with strict slack in both budgets. Normalize that entry to one. The resulting supporting inequality gives equality in the displayed minimum, and every nonnegative pair gives an upper bound by direct substitution.

### 2.2. A distribution for every $m$

Fix a vertex of $G_m$ and choose one of its $a$ incident edges uniformly. Use this edge for $U$. For $V$, take the fixed endpoint with probability $1-t$ and the other endpoint with probability $t$. The $a$ other endpoints are distinct. With $h_2$ denoting binary entropy, the triple is
$$
 (\log_2 a,\ h_2(t)+t\log_2 a,\ \log_2 a+h_2(t)).
$$
There is a unique $t\in(0,1/2)$ solving $h_2(t)+t\log_2 a=1$, by strict increase on this interval. Substitution in (2) gives
$$
 \frac{F(T_{B_m})}{F(T_D)}\le 2^{1-h_2(t)}=a^t<2.
$$

### 2.3. A rational certificate for $m=1$

A distribution concentrated near a vertex uses the two budgets differently from a distribution concentrated near an edge. We use both. All weights in the following table are **per incidence**, in units of $10^{-10}$. Each of the two groups sums to one.

| Choice of center in $G_1$ | Incidences used | Count | Weight |
|---|---|---:|---:|
| Vertex $v$ | At $v$ | 4 | $A=2073844401$ |
| | Opposite ends of the same four edges | 4 | $B'=425342950$ |
| | Other incidences at the four neighbors of $v$ | 12 | $C=270883$ |
| Edge $e$ | Both ends of $e$ | 2 | $P=4160889365$ |
| | Other incidences at the ends of $e$ | 6 | $Q=270068146$ |
| | Opposite ends of those six edges | 6 | $R=9635399$ |

Use the vertex distribution, the edge distribution and a point mass in proportions $994826:5173:1$. For clarity, the marginal weights below use the same units, with exponents in parentheses indicating multiplicities.

| Center | Row weights | Column weights |
|---|---|---|
| Vertex | $(A+B')^{(4)}, C^{(12)}$ | $(4A)^{(1)},(B'+3C)^{(4)}$ |
| Edge | $(2P)^{(1)},(Q+R)^{(6)}$ | $(P+3Q)^{(2)},R^{(6)}$ |

Taking the weighted average of the three entropy triples gives
$$
 \begin{aligned}
 1.9999985098&<s<1.9999985100,\\
 0.9999989588&<t<0.9999989591,\\
 2.6590179697&<z<2.6590179699 .
 \end{aligned}
$$
These inequalities can be checked with rational arithmetic. For a positive rational $x$, write $x=2^j w$ with $1\le w<2$. Use $\log_2 x=j+\ln w/\ln 2$. For $1\le w\le2$ put $r=(w-1)/(w+1)$ and use
$$
 0\le \ln w-2\sum_{i=0}^{19}\frac{r^{2i+1}}{2i+1}
 \le \frac{2r^{41}}{41(1-r^2)}.
$$
This follows by integrating the geometric series for $2/(1-r^2)$. Applying the same bounds to $\ln 2$ and $\ln(126661848/10^8)$ gives $\log_2(1.26661848)>0.3409820336$. Thus $s<2$, $t<1$ and $3-z<0.3409820303$. Equation (2) proves
$$
 \frac{F(T_{B_1})}{F(T_{6K_{4,2}})}<1.26661848.
$$
The distribution proves an upper bound. Its optimality is unnecessary.

## 3. What linear cancellation requires

Consider the eight-cycle and fix $n\ge1$. Set $K=2^n$. In the complex matrix space with rows $X^n$ and columns $Y^n$, let $S$ be the span of the matrix units on edges, and $P_S$ its orthogonal projection for the Frobenius inner product. We have $\dim S=8^n$ and $L_n<K^2$. Indeed a full $K\times K$ rectangle would force all its rows to have the same $K$ neighbors, whereas distinct row words have distinct neighborhoods.

Replace coordinate rectangles by arbitrary product spaces $A_i=U_i\otimes V_i$ with both factors of dimension at most $K$. For $M\ge2$ put
$$
 W=\sum_{i=1}^M A_i,\qquad
 d=\dim(W\cap S),\qquad
 r=\dim((I-P_S)W).
$$
The dimension $r$ counts the independent directions in positions outside the edge set.

**Theorem 2.** For every such collection,
$$
 d\le (M-1)4^n+L_n-1.
 \tag{3}
$$
If all factors have dimension $K$, then
$$
 d>ML_n\quad\Longrightarrow\quad r\ge 4^n-L_n+1.
 \tag{4}
$$

**Proof.** For one block $A=U\otimes V$ write $p_x,q_y$ for the diagonal entries of the two orthogonal projections. They belong to $[0,1]$ and their respective sums are at most $K$. Hence
$$
 \dim(A\cap S)\le \operatorname{tr}(P_A P_S P_A)
 =\sum_{(x,y)\in E(B^{[n]})}p_xq_y\le L_n.
$$
For the last inequality first maximize over $p$ by putting ones at the $K$ largest coefficients, then do the same for $q$. For the first, the compression is a positive contraction acting as the identity on $A\cap S$. If $\dim(A\cap S)=L_n$, its remaining eigenvalues must vanish. As $\langle z,P_S z\rangle=\|P_S z\|^2$, this forces
$$
 A=(A\cap S)\oplus(A\cap S^\perp).
$$

If $r\le\min_i\dim A_i-L_n$, rank-nullity gives $\dim(A_i\cap S)\ge\dim A_i-r\ge L_n$ for every $i$. Each block therefore splits as above. The sum also splits, with $d\le ML_n$. This proves (4).

For (3), write $\epsilon_i=K^2-\dim A_i\ge0$. If $d\ge (M-1)K^2+L_n$, then
$$
 r=\dim W-d\le K^2-L_n-\sum_i\epsilon_i
 \le \min_i\dim A_i-L_n.
$$
Consequently $d\le ML_n$, contradicting $(M-1)(K^2-L_n)>0$. Integrality gives (3). $\square$

For $M=2^n$ at least $4^n-L_n+1$ dimensions of $S$ remain uncovered. At $n=1$ we have $L_1=3$. Two blocks can indeed capture six edges by using rows and columns $\{0,1\}$ in one block and $\{2,3\}$ in the other. These statements concern sums of actual product spaces. The splitting argument gives no bound for a limiting subspace obtained by degenerating the entire sum.

## 4. Analytic rank and independent sets

Over $\mathbb F_q$ define the analytic rank of a trilinear form $T$ by
$$
 \operatorname{arank}_q(T)=-\log_q \Pr[T(\cdot,u,v)=0],
$$
with $u,v$ independent uniform vectors [2]. Let $I_B(\lambda)$ be the sum of $\lambda^{|J|}$ over all independent vertex sets $J$ of $B$. Since the coordinates of the contraction are $u_xv_y$, its vanishing means exactly that the union of the two supports is independent. Each occupied coordinate has $q-1$ choices. Thus
$$
 \operatorname{arank}_q(T_B)=|X|+|Y|-\log_q I_B(q-1).
 \tag{5}
$$

**Theorem 3.** If $B$ has a component that is not complete bipartite, then for every $n\ge1$ and every prime power $q$,
$$
 \operatorname{arank}_q(T_B^{\otimes n})>
 \operatorname{arank}_q(T_D^{\otimes n}).
$$
This applies to both families in Section 1.

**Proof.** We give the weighted independent-set argument in the entropy approach of Kahn and Galvin–Tetali [3,4], keeping track of strictness. Fix $\lambda>0$. Choose an independent set with probability proportional to $\lambda^{|J|}$ and let $Z=J\cap Y$. For $Z\subseteq Y$ the total weight is
$$
 \lambda^{|Z|}(1+\lambda)^{|X|-|N(Z)|}.
$$
Let $Z_x=Z\cap N(x)$. The entropy chain rule gives $aH(Z)\le\sum_x H(Z_x)$, since each indicator on $Y$ occurs in $a$ neighborhoods and conditioning on fewer preceding indicators can only increase entropy. Taking the entropy of the displayed distribution and counting each occupied vertex $a$ times gives
$$
 a\log_2 I_B(\lambda)\le
 \sum_{x\in X}\left[
 H(Z_x)+\mathbb E\log_2\!\left(
 \lambda^{|Z_x|}(1+\lambda)^{a\mathbf 1_{Z_x=\varnothing}}
 \right)\right].
$$
For any positive weights $w_i$ and probabilities $p_i$, concavity of the logarithm gives $\sum p_i\log_2(w_i/p_i)\le\log_2\sum w_i$. Each bracket is therefore at most $\log_2((1+\lambda)^a+(1+\lambda)^b-1)$.

To see strictness, choose rows $x,x'$ with a common neighbor $y$ and a vertex $y'\in N(x')\setminus N(x)$. Such rows exist in a noncomplete component, since otherwise consecutive rows along every path would have identical neighborhoods. Order the indicators with $y$ last. The odds of including $y$ given that all other entries are absent change by the factor
$$
 (1+\lambda)^{|N(y)\cap N(y')|}>1
$$
when the other entries instead consist of $y'$ alone. Both conditions have positive probability and agree inside $N(x)\setminus\{y\}$. Strict concavity of binary entropy gives a strict inequality for the last term in the chain rule for this row. We obtain
$$
 I_B(\lambda)<\big((1+\lambda)^a+(1+\lambda)^b-1\big)^c=I_D(\lambda).
$$
The pair of overlapping, unequal neighborhoods persists in every power by fixing all other coordinates at one edge. The parameters become $a^n,b^n,c^n$, and $D^{[n]}=c^nK_{a^n,b^n}$. Apply (5). $\square$

For example, at $q=2$ the eight-cycle has $47$ independent sets and two disjoint four-cycles have $49$. Indeed the eight-cycle has $1,8,20,16,2$ independent sets of sizes zero through four. The strict distinction at each power is compatible with identical exponential growth. All subsets of either side are independent, so for the eight-cycle
$$
 2q^{4^n}-1\le I_{B^{[n]}}(q-1)
 <(2q^{2^n}-1)^{2^n}<2^{2^n}q^{4^n}.
$$
By (5) both analytic ranks lie between $4^n-2^n\log_q 2$ and $4^n$. Their ratio tends to one and their $n$th roots tend to four. Thus this strict finite-field comparison alone does not give a strict separation of asymptotic spectral values.

## References

1. V. Strassen, "The asymptotic spectrum of tensors," *Journal für die reine und angewandte Mathematik* **384** (1988), 102–152.
2. W. T. Gowers and J. Wolf, "Linear forms and higher-degree uniformity for functions on $\mathbb F_p^n$," *Geometric and Functional Analysis* **21** (2011), 36–69.
3. J. Kahn, "An entropy approach to the hard-core model on bipartite graphs," *Combinatorics, Probability and Computing* **10** (2001), 219–237.
4. D. Galvin and P. Tetali, "On weighted graph homomorphisms," *DIMACS Series in Discrete Mathematics and Theoretical Computer Science* **63** (2004), 97–104.
