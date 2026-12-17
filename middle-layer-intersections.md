# Half intersections in the middle layer and ranks of incidence tensors

**张金霸 (Jinba Zhang)**

## Abstract

Choose a set of size $2m$ from $4m$ points, then replace half its elements by points outside it. We compute the norm of this averaging operator on functions of mean zero. The answer is $1/(4m-2)$, with a tie between two distinct eigenspaces when $m=2$. A finite recurrence for Dixon's sum gives the entire spectrum. We use the spectrum to distinguish two incidence tensors of equal rank and then examine a three-coordinate variant. In the latter example the geometric ranks agree for all positive integer block sizes. At unit block size, fixing the support size at twelve makes the minimum codimensions differ by seven.

## 1. The averaging operator

Write $X$ for the family of $2m$-subsets of $[4m]$, where $m$ is a positive integer. Put

$$
v=\binom{4m}{2m},\qquad d=\binom{2m}{m}^2,\qquad
(Pf)(S)=\frac{1}{d}\sum_{T\in X,\ |S\cap T|=m}f(T).
$$

Each choice of $m$ points from $S$ and $m$ from its complement specifies a neighbor. Thus $P$ is symmetric and preserves constants. We use the uniform measure on $X$.

**Theorem 1.** The sharp inequality for complex functions of mean zero is

$$
\|Pf\|_2\le \frac{1}{4m-2}\|f\|_2.
$$

Equivalently, the absolute spectral gap is $1-1/(4m-2)$.

To see a candidate for equality, take four distinct points $a,b,c,e$ and write $x_i(S)=\mathbf 1_{i\in S}$. The function $(x_a-x_b)(x_c-x_e)$ changes sign under the transposition of $a,b$. We will see that its eigenvalue is $-1/(4m-2)$. The issue is to bound all higher degrees.

### 1.1. Decomposition by degree

For $0\le r\le 2m$, let $V_r$ be spanned by the functions $x_R(S)=\mathbf 1_{R\subseteq S}$ with $|R|=r$. Put $V_{-1}=0$. Summing over one-point extensions of an $(r-1)$-set shows $V_{r-1}\subseteq V_r$.

These spanning functions are independent. Indeed, on functions of $h$-subsets define $U_h$ by summing over the $h$-subsets of each $(h+1)$-set. With counting measure, direct expansion gives

$$
U_h^*U_h-U_{h-1}U_{h-1}^*=(4m-2h)I,
$$

where the second term is zero at $h=0$. The terms exchanging one element cancel, and the two diagonal coefficients are $4m-h$ and $h$. Thus $U_h$ is injective for $h<2m$. Iterating from layer $r$ to layer $2m$ sends each coordinate vector to $(2m-r)!x_R$. In particular the orthogonal differences $W_r=V_r\ominus V_{r-1}$ decompose the whole function space, with

$$
\dim W_r=\binom{4m}{r}-\binom{4m}{r-1}.
$$

We take binomial coefficients to be zero outside their usual range. The function $Px_R$ depends only on $h=|S\cap R|$. Expanding it in the basis $\binom{h}{i}$ for $0\le i\le r$ expresses it as a linear combination of $\sum_{I\subseteq R,\ |I|=i}x_I$. The coefficient at $i=r$ is independent of $R$ by symmetry. Hence $P$ acts by a scalar on $V_r/V_{r-1}$ and, by self-adjointness, by the same scalar on $W_r$.

Choose $r$ disjoint pairs $(a_i,b_i)$. The product $\prod_i(x_{a_i}-x_{b_i})$ belongs to $W_r$ since every monomial of degree less than $r$ misses both points of some pair and is invariant under their exchange. Evaluate at a set containing all $a_i$ and no $b_i$. A contributing neighbor chooses one point per pair. If it chooses $s$ of the $b_i$, its sign is $(-1)^s$, and the remaining choices inside and outside the set number $\binom{2m-r}{m-r+s}\binom{2m-r}{m-s}$. The two factors agree. This gives the Johnson scheme eigenvalue of $dP$ on $W_r$,

$$
\theta_r=\sum_{s=0}^r(-1)^s\binom rs\binom{2m-r}{m-s}^2.
\tag{1}
$$

### 1.2. A finite proof of the centered Dixon identity

For nonnegative integers $a,b,c$, set $F(k)=(-1)^k\prod_{u\in(a,b,c)}\binom{2u}{u+k}$, with repeated entries counted, and let $D(a,b,c)=\sum_kF(k)$. We claim

$$
D(a,b,c)=\frac{(2a)!(2b)!(2c)!(a+b+c)!}
{a!b!c!(a+b)!(b+c)!(c+a)!}.
\tag{2}
$$

For $a=0$ this follows from the term $k=0$. For $a>0$ use the shift

$$
(a+k+1)(b+k+1)(c+k+1)F(k+1)
=-(a-k)(b-k)(c-k)F(k).
$$

Summing over all integers cancels the odd powers of $k$ and gives
$(a+b+c)\sum_k k^2F(k)=-abcD(a,b,c)$. Lowering $a$ by one multiplies each summand by $(a^2-k^2)/(2a(2a-1))$. Consequently

$$
D(a-1,b,c)=\frac{(a+b)(a+c)}{2(2a-1)(a+b+c)}D(a,b,c).
$$

The factorial expression satisfies this recurrence and has the required initial value.

### 1.3. Comparing the eigenvalues

Reflection $s\mapsto r-s$ in (1) gives $\theta_r=0$ for odd $r$. For $r=2t$, translate by $s=t+k$ and apply (2) to obtain

$$
\theta_{2t}=(-1)^tD(t,m-t,m-t)
=(-1)^t\frac{\binom{2t}{t}\binom{2m-2t}{m-t}\binom{2m-t}{m}}{\binom mt}.
$$

In particular $\theta_0=d$. Consecutive absolute values have ratio

$$
\frac{|\theta_{2t}|}{|\theta_{2t-2}|}
=\frac{2t-1}{2m-t+1}\frac{m-t+1}{2(m-t)+1},
\qquad 1\le t\le m.
$$

Both factors increase strictly with $t$. The logarithms therefore form a strictly convex sequence, whose maximum on $1\le t\le m$ occurs at an endpoint. After division by $d$, the endpoint values are $1/(4m-2)$ and $1/\binom{2m}{m}$. The central binomial coefficient equals $4m-2$ at $m=1,2$ and exceeds it thereafter. Indeed its growth factor $(4m+2)/(m+1)$ exceeds $(4m+2)/(4m-2)$ for $m\ge2$. This proves Theorem 1. At $m=2$ the two extremal nonconstant eigenvalues of $dP$ are $-6$ and $6$, with $d=36$.

## 2. Two ways to label the same words

A word of length $4m$ in which each of $00,01,10,11$ occurs $m$ times determines two sets $S,T$ of positions carrying a one in the respective bits. Conversely $S,T\in X$ with $|S\cap T|=m$ determine the word. On two copies of $X$ take each word as an edge, joining $S$ on the left to either $S$ or $T$ on the right. Call these choices the repeated and mixed labellings. Both graphs have $vd$ edges. Their respective biadjacency matrices are $dI$ and $dP$.

For either graph let $E$ be its edge set, $L$ its vertex set and $\partial_i e$ its two endpoints, indexed by $i=0,1$. Over $\mathbb C$ use the tensor

$$
A=\sum_{e\in E}\sum_{i=0}^1
u_{e,i}\otimes b_e\otimes c_{\partial_i e},
$$

where each letter denotes a vector in the corresponding coordinate basis.

**Theorem 2.** Both tensors have rank and border rank $2vd$, and flattening ranks $(2vd,vd,2v)$. Their centroid dimensions are $v$ for repeated labels and $1$ for mixed labels. Thus independent invertible changes of basis cannot identify them.

**Proof.** The first flattening has distinct coordinate vectors for its rows. The other two flattenings have nonzero rows of disjoint support. The first flattening gives a lower bound on border rank because matrix rank bounds are closed under limits, and the displayed decomposition gives the matching upper bound on rank.

The centroid consists of triples of linear operators, one per factor, whose separate actions on the tensor give the same result. Its dimension is unchanged by basis changes, which conjugate the three operators. Equating the last two actions at each index $(e,i)$ forces $b_e$ and $c_{\partial_i e}$ to be eigenvectors with equal eigenvalues. Thus the eigenvalue is constant on each connected component. The first operator is uniquely fixed by the first flattening and acts by these same scalars. Conversely any choice of one scalar per component works.

To count components let $J$ be the unsigned edge-by-vertex incidence matrix. For biadjacency matrix $B$ we have

$$
J^*J=\begin{pmatrix}dI&B\\B&dI\end{pmatrix}.
$$

A vector in its kernel takes opposite values at the ends of each edge. Since the graphs are bipartite, the nullity equals the number of components. The repeated case has nullity $v$. In the mixed case the eigenvalues are $d\pm\theta_r$ on paired copies of $W_r$. Only $d-\theta_0$ vanishes, with multiplicity one by Theorem 1. This proves the assertion.

The same calculation compares higher moments. For fixed integer $h\ge2$,

$$
\frac{\operatorname{tr}((J_{\mathrm{mix}}^*J_{\mathrm{mix}})^h)}
{\operatorname{tr}((J_{\mathrm{rep}}^*J_{\mathrm{rep}})^h)}
=2^{1-h}+O_h(m^{-2}).
$$

Indeed the denominator is $v(2d)^h$. Each nonconstant eigenvector contributes $d^h(2+O_h(m^{-2}))$ to the numerator because the linear terms in $(1\pm\theta_r/d)^h$ cancel. The constant eigenvector contributes $(2d)^h$, and $1/v=O(m^{-2})$.

## 3. Three labels and the cost of a prescribed support

Take $m=1$. The six two-element subsets of $[4]$ form $X$, and the $24$ words correspond to ordered pairs $S,T$ sharing one point. There is a third two-element set $S\mathbin{\triangle}T$, given by the positions where the bits differ. Compare the triples

$$
(L_1,L_2,L_3)=(S,S,S)\quad\text{and}\quad
(L_1,L_2,L_3)=(S,T,S\mathbin{\triangle}T).
$$

Use separate copies of $X$ in each position. Each label occurs four times in its position. Choose three pairwise nonproportional nonzero vectors $q_i\in\mathbb C^2$. Write $w$ for a word. The associated tensor of format $72\times48\times18$ is

$$
C=\sum_{w,i} u_{w,i}\otimes(b_w\otimes q_i)\otimes c_{i,L_i(w)}.
$$

For positive integers $a,b$ consider the tensor obtained by adjoining indices $1\le j\le a$ and $1\le k\le b$ to this sum, replacing the three basis labels by $(w,i,j,k)$, $(w,j)$ and $(i,L_i(w),k)$ respectively, and keeping $q_i$ unchanged. Its geometric rank is the codimension of the locus where contraction against the last two factors vanishes. In coordinates this locus is

$$
Y_w(q_i)\otimes z_{i,L_i(w)}=0\quad\text{for every }w,i,
\qquad Y_w\in\operatorname{Hom}(\mathbb C^2,\mathbb C^a),
\quad z_{i,R}\in\mathbb C^b.
$$

**Theorem 3.** Both choices have geometric rank $\min(18b,48a)$ for all such $a,b$. At exactly twelve nonzero vectors $z_{i,R}$, the least codimensions are $6b+32a$ and $6b+39a$, respectively.

**Proof.** Let $D_i$ be the labels with $z_{i,R}\ne0$, put $s=\sum_i|D_i|$, and let $h_w$ count the selected labels in word $w$. The zero vectors cost $b(18-s)$ dimensions. Each $Y_w$ must vanish on a subspace of dimension $\min(2,h_w)$. These conditions are independent across words. The least codimension for fixed $s$ is therefore $b(18-s)+a f(s)$, where

$$
f(s)=\min_{\sum_i|D_i|=s}\sum_w\min(2,h_w).
$$

Every selection has $\sum_wh_w=4s$. Since $\min(2,h)\ge 2h/3$ for $0\le h\le3$, the graph of $f$ lies on or above the chord from $(0,0)$ to $(18,48)$. Both endpoints are attained. Minimization over $s$ proves the geometric rank formula.

For the fixed-size calculation, $\min(2,h)=h-\mathbf 1_{h=3}$. We must maximize the number of words having all three labels selected. For repeated labels this maximum is $4\lfloor s/3\rfloor$, obtained by filling whole triples first. For mixed labels, fix $D_1,D_2$ and give each $R\in X$ the score

$$
c_R=\#\{(S,T)\in D_1\times D_2:\ S\mathbin{\triangle}T=R\}.
$$

Each pair counted here shares precisely one point. The best third set of size $t$ selects the $t$ largest scores. The following finite calculation gives both profiles. Entries in each list are indexed by $s$ starting at zero.

```python
from itertools import combinations

X = [set(pair) for pair in combinations(range(4), 2)]
choices = [part for size in range(7) for part in combinations(X, size)]
best = [0] * 19
for left in choices:
    for right in choices:
        scores = [sum((S ^ T) == R for S in left for T in right) for R in X]
        scores.sort(reverse=True)
        for t in range(7):
            s = len(left) + len(right) + t
            best[s] = max(best[s], sum(scores[:t]))
print([4*s - 4*(s//3) for s in range(19)])
print([4*s - best[s] for s in range(19)])
```

```text
[0, 4, 8,  8, 12, 16, 16, 20, 24, 24, 28, 32, 32, 36, 40, 40, 44, 48, 48]
[0, 4, 8, 11, 15, 18, 20, 24, 27, 30, 32, 36, 39, 42, 44, 45, 47, 48, 48]
```

The loops cover all $64^2$ choices of the first two sets, and sorting optimizes the last set exactly for each cardinality. At $s=12$ the difference is seven, the largest in the table. The chord explains why this difference disappears after minimization over $s$.

## References

1. A. C. Dixon, "Summation of a certain series," *Proceedings of the London Mathematical Society*, Series 1, **35** (1903), 284–291.
2. P. Delsarte, "An algebraic approach to the association schemes of coding theory," *Philips Research Reports Supplements* **10** (1973).
3. S. Kopparty, G. Moshkovitz and J. Zuiddam, "Geometric rank of tensors and subrank of matrix multiplication," *Computational Complexity* **32** (2023).
