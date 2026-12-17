# Product subspaces for powers of an eight-cycle

**张金霸 (Jinba Zhang)**

## Abstract

An eight-cycle and two disjoint squares have the same number of vertices, edges and neighbors at each vertex. How much of that agreement survives when we replace each edge by a matrix unit and take tensor powers? We give two ways of distinguishing every pair of powers. One counts dimensions of orthogonality loci. The other uses exterior multiplication and works in every characteristic.

We then allow product subspaces in arbitrary positions. Pairwise orthogonal blocks require more than $2^{1.22210085 n}$ summands to cover the $n$th power. For the second tensor power of the eight-cycle, six coordinate blocks can reach exactly 58 of the 64 edges. A one-parameter family of six blocks reaches 60 in the limit. We give the blocks, their perturbations and the finite checks for both bounds.

## 1. The covering question

For a simple bipartite graph $G$ with sides $X,Y$ and edge set $E$, form the tensor and its space of matrix slices
$$
t_G=\sum_{xy\in E} u_{xy}\otimes e_x\otimes f_y,
\qquad
S_G=\operatorname{span}\{e_x\otimes f_y:xy\in E\}.
$$
The three bases are indexed by $E,X,Y$, respectively. We work over $\mathbb C$ except where a field is specified.

Let $C_n$ have two copies of $(\mathbb Z/4\mathbb Z)^n$ as its sides, with $x$ adjacent to $y$ when $y-x\in\{0,1\}^n$. Write $d=2^n$ for $n\ge1$. This graph has $d^2$ vertices on each side, degree $d$ and $d^3$ edges. Let $D_n$ be the disjoint union of $d$ copies of $K_{d,d}$. Under the convention of grouping like factors, $t_{C_n}$ and $t_{D_n}$ are the $n$th powers of $t_{C_1}$ and $t_{D_1}$.

A block is a product $U\otimes V$ with each factor of dimension at most $d$. A cover of $S_G$ is a list of blocks whose sum contains $S_G$. A **border cover** allows the sum to vary, with its limit containing $S_G$. We take limits of sums of constant dimension in the corresponding Grassmannian. Over an arbitrary field one can use a formal parameter, extending scalars to an algebraic closure for geometric statements.

A single block is the slice space of a linearly transformed $t_{K_{d,d}}$. Given a cover by $m$ blocks, expand every edge unit in their product bases. The expansion coefficients give the linear transformation on the first factor of the direct sum of $m$ copies of $t_{K_{d,d}}$. Thus a cover produces $t_G$ by applying linear maps on the three factors. The same implication holds for limits. Indeed, near the limiting subspace one may choose bases converging to a chosen limiting basis by using any nonvanishing maximal minor as a coordinate chart. The edge units are then limits of vectors in the varying sums.

## 2. Two tests at the dimension bound

Counting dimensions alone requires at least $d$ blocks to cover $S_{C_n}$. We prove that even in the limit $d$ do not suffice.

### 2.1. Orthogonality in two dimensions

For a tensor in $A\otimes B\otimes C$, geometric rank is the codimension of the zero set of its contraction on $B^*\times C^*$ [1]. First tensor the last two factors with the bilinear form having identity matrix of size two. Denote the resulting geometric rank of $t_G$ by $g(G)$. Its defining equations are
$$
a_x^{\mathsf T} b_y=0\quad(xy\in E),\qquad a_x,b_y\in\mathbb C^2 .
$$
This is a bilinear pairing throughout this section.

**Proposition.** If $v$ is the total number of vertices and $c$ counts connected components, including isolated vertices, then
$$
g(G)=\min_{Z\subseteq X\sqcup Y}\{v+|Z|-c(G-Z)\}.
$$
In particular,
$$
g(C_n)=2d^2-1,\qquad g(D_n)=2d^2-d .
$$

**Proof.** Prescribe the set $Z$ of zero vectors. On a component of the remaining graph, a line at one vertex determines all other lines by taking perpendiculars. Bipartiteness ensures consistency and an isotropic line poses no difficulty. Each component therefore contributes one projective parameter, and each surviving vertex one nonzero scalar. Subtracting the largest such dimension from $2v$ proves the formula.

In a connected $d$-regular graph in which every proper nonempty cut has at least $d$ edges, each component after deleting a nonempty $Z$ sends at least $d$ edges to $Z$. Since at most $d|Z|$ edges arrive, the minimum occurs at $Z=\varnothing$.

For completeness, the cut hypothesis holds in any connected vertex-transitive simple graph. Let $A$ be a smallest side of a minimum cut. Its images under automorphisms coincide or are disjoint. Indeed, if two distinct images overlap, their union is proper since $|A|$ is at most half the order. Submodularity of the edge boundary would make their intersection another side of a minimum cut. The stabilizer of $A$ thus acts transitively on it. All vertices in $A$ have a common internal degree $r$ and a positive external degree $s$. The boundary has size $s|A|\ge s(r+1)\ge r+s=d$.

To see transitivity for $C_n$, send $x$ to $2x$ and $y$ to $2y-\mathbf1$ modulo eight. The image is the subgroup of tuples of common parity. The edge differences are all sign vectors. These generate the subgroup since their differences include every $2e_i$ and one generator is $\mathbf1$. This gives a connected Cayley graph. The same cut argument applies to each complete bipartite component of $D_n$, and codimensions add on disjoint components. $\square$

Geometric rank cannot increase under linear maps or degeneration [1]. Here the doubled pairing is compatible with all three maps by tensoring the last two with the identity. Since $d$ blocks supply $D_n$, the strict inequality proves the border lower bound $d+1$.

### 2.2. An exterior multiplication test over any field

Consider the Koszul flattening [2] with $L$ the vector space on the edges,
$$
\mathcal K_G:\bigoplus_{x\in X}\bigwedge^d L\longrightarrow
\bigoplus_{y\in Y}\bigwedge^{d+1}L,\qquad
(\mathcal K_G z)_y=\sum_{x\sim y}u_{xy}\wedge z_x .
$$

**Lemma.** If each left vertex has degree $d$ and distinct left vertices have distinct neighborhoods, then $\dim\ker\mathcal K_G=|X|$.

**Proof.** Take an exterior monomial with nonzero coefficient in $z_x$ and let $I$ be its edge set. For every neighbor $y$ of $x$, at least one edge of $I$ ends at $y$. Otherwise adjoining $xy$ gives a nonzero term with only one edge ending at $y$, so no other summand of that equation could cancel it. Thus $I$ uses each vertex of $N(x)$ once.

Suppose that the edge of $I$ ending at $y$ starts at $x'\ne x$. Now the only possible cancellation comes from $z_{x'}$ with $x'y$ replaced by $xy$ in $I$. Its right endpoints are unchanged, forcing $N(x')=N(x)$. This contradiction leaves exactly the monomial of all edges through $x$. These monomials, one in each summand, lie in the kernel. $\square$

For $C_n$, different left vertices have at most $d/2$ common neighbors. Its nullity is therefore $d^2$. On one component of $D_n$, label both sides by $1,\ldots,d$. For every multiset $R$ of $d+1$ row indices define a vector supported on that component by
$$
z_r(R)=\sum_{(i_1,\ldots,i_d)}
u_{i_1,1}\wedge\cdots\wedge u_{i_d,d}.
$$
Take the distinct orderings of $R$ with one occurrence of $r$ removed, using the zero vector if $r$ is absent. In the equation for column $j$, swapping $r$ with $i_j$ pairs terms with opposite signs. Fixed terms vanish by alternation. This also gives zero in characteristic two. The component index, row $r$ and exterior monomial uniquely recover $R$, proving independence. Hence
$$
\dim\ker\mathcal K_{D_n}\ \ge\ d\binom{2d}{d+1}>d^2 .
$$
The strict inequality follows already by counting the $d$ constant multisets and one mixed multiset.

Both tensors have identical factor dimensions. The flattening rank is unchanged by invertible basis changes, by functoriality of exterior powers. Its upper bounds are closed conditions given by minors. After extension to the algebraic closure, invertible endomorphisms are dense among all endomorphisms. The strict rank comparison therefore excludes a border cover by $d$ blocks in every characteristic.

## 3. Orthogonal product subspaces

Let $B$ be a biadjacency matrix of the eight-cycle and put $S=S_{C_n}$. Let $h_n$ be the largest number of edges in a rectangle of at most $d$ rows and $d$ columns of $B^{\otimes n}$. For complex subspaces use Hermitian orthogonal projections $P$.

**Theorem.** A cover by $m$ pairwise orthogonal blocks satisfies
$$
m\ \ge\ \left\lceil 8^n/h_n\right\rceil>2^{1.22210085n}.
$$
More generally, for any cover with frame operator $F=\sum_i P_{U_i}\otimes P_{V_i}$, the compression to $S$ satisfies
$$
0<\lambda_{\min}\big((P_S F P_S)|_S\big)\le m h_n/8^n .
$$

**Proof.** The contribution of a block to the trace on $S$ is
$$
\operatorname{tr}\big(P_S(P_U\otimes P_V)\big)=
(\operatorname{diag}P_U)^{\mathsf T}B^{\otimes n}(\operatorname{diag}P_V).
$$
Both diagonals belong to the polytope of vectors in $[0,1]^{d^2}$ with sum at most $d$. Its vertices are indicators. Two fractional coordinates can be perturbed in opposite directions, and a lone fractional coordinate leaves slack in the integer sum bound. Maximizing separately over the two polytopes therefore gives at most $h_n$.

The compression is positive definite since a vector of $S$ orthogonal to every block must vanish. Its smallest eigenvalue cannot exceed its average eigenvalue. For pairwise orthogonal blocks the compression is the identity, giving the first inequality.

For the exponential bound put $p=158/107$, $q=158/51$ and $K=2.4827222244$. The certificate below gives $\|B\|_{p\to q}^q<K$ in counting norms. Hölder's inequality on the row and column indicators gives
$$
h_n\le d^{2/p}\|B\|_{p\to q}^n
<2^{1.77789915 n}.
$$
Indeed the operator norm tensorizes. Apply the first operator along columns, interchange mixed norms by Minkowski's inequality for $q\ge p$, then apply the second along rows. In detail, for the intermediate array $z$, the interchange uses
$$
\left(\sum_i\left(\sum_j |z_{ij}|^p\right)^{q/p}\right)^{1/q}
\le
\left(\sum_j\left(\sum_i |z_{ij}|^q\right)^{p/q}\right)^{1/p}.
$$
Product inputs give the reverse norm bound. The scalar inequality $(214+51\log_2 K)/158<1.77789915$ follows by evaluating $\log_2 K=1+\log(K/2)/\log 2$. For either natural logarithm use $z=(x-1)/(x+1)$ and bound $\tfrac12\log x$ by the sum of $z^j/j$ over odd $1\le j\le31$ with remainder between zero and $z^{33}/(33(1-z^2))$. $\square$

## 4. Six blocks on the second tensor power

For the explicit tables we order the two vertex sets so that the biadjacency matrix is
$$
B=\begin{pmatrix}
1&0&1&0\\
1&0&0&1\\
0&1&1&0\\
0&1&0&1
\end{pmatrix}.
$$
Index $B\otimes B$ by $4i+j$ for $0\le i,j<4$. Write the indices as hexadecimal digits, so that $\mathrm{A},\ldots,\mathrm{F}$ mean $10,\ldots,15$. Each four-character word denotes a set.

### 4.1. Coordinate maximum

The following row and column sets cover 58 edges, by direct union.

| Rows | Columns |
|---|---|
| 0124 | 028A |
| 1237 | 139B |
| 89AC | 468A |
| 9ABF | 579B |
| 45CD | 7CEF |
| 67EF | 5DEF |

Here is a finite proof of optimality. Each rectangle contains at most ten edges. If six reached 59, five would have to contain ten edges each and be pairwise disjoint on the support. Indeed, the total loss from 60 is at most one, either from one smaller rectangle or from one repeated edge. Discard one rectangle accounting for that loss. It suffices to examine the unions of five disjoint ten-edge sets and to try one further rectangle of size at least nine.

The code enumerates all four-row sets, then all four-column sets for each eligible choice. Smaller rectangles can be extended. Each edge has one bit, with four bits per row. The column masks are disjoint for fixed rows, so their sum is their union. The search gives 2,944 distinct sets of size at least nine, including 192 of size ten. The 192 possible five-set unions extend to at most 56 edges with one further eligible rectangle. This excludes 59 and 60.

```python
from itertools import combinations

links = [(0, 2), (0, 3), (1, 2), (1, 3)]
N = [[4*j + l for j in links[i] for l in links[k]]
     for i in range(4) for k in range(4)]
quads = list(combinations(range(16), 4))
masks = set()
for rows in quads:
    cols = [sum(1 << (4*r + N[r].index(c)) for r in rows if c in N[r])
            for c in range(16)]
    if sum(sorted(a.bit_count() for a in cols)[-4:]) < 9:
        continue
    for x in combinations(cols, 4):
        a = sum(x)
        if a.bit_count() >= 9:
            masks.add(a)
assert max(a.bit_count() for a in masks) == 10
full = sorted(a for a in masks if a.bit_count() == 10)

def pack(free, union, left):
    if left == 0:
        yield union
        return
    for i, a in enumerate(free):
        rest = [b for b in free[i+1:] if a & b == 0]
        if len(rest) >= left - 1:
            yield from pack(rest, union | a, left - 1)

packed = set(pack(full, 0, 5))
print(len(masks), len(full), len(packed))
print(max((u | a).bit_count() for u in packed for a in masks))
```

### 4.2. Six varying blocks

We start afresh with the six blocks below. An entry $a\to b$ replaces the basis vector of index $a$ by that vector plus $t$ times the basis vector of index $b$ on the indicated side.

| Block | Rows | Columns | Change |
|---|---|---|---|
| I | 123B | 139B | None |
| II | 59DF | 47CF | None |
| III | 6AEF | 56DE | None |
| IV | 0145 | 038C | Rows $1\to7$, $5\to\mathrm C$ |
| V | 0246 | 12AE | Rows $2\to7$, $6\to\mathrm C$ |
| VI | 89AC | 468A | Columns $4\to\mathrm B$, $6\to9$ |

At zero the rectangles have ten edges each. The full rectangles intersect in precisely six doubled positions. Each occurs in a fixed block and a varying block. The table records these positions and the new matrix units they yield, with the row digit first.

| Varying block | Doubled positions | New positions |
|---|---|---|
| IV | 13, 5C | 73, CC |
| V | 21, 6E | 71, CE |
| VI | 94, A6 | 9B, A9 |

For example the two copies of position 13 give
$$
\frac{(e_1+t e_7)\otimes f_3-e_1\otimes f_3}{t}=e_7\otimes f_3 .
$$
All six differences are exact since each varying block changes only one factor. Direct inspection against $B\otimes B$ shows that the six old positions are edges and that the six new ones are distinct edges outside the union. Retain one generator for every position at zero, and replace the six duplicate generators by the divided differences. This basis change is invertible for $t\ne0$. The 90 old units and six new units are independent at zero, so they span the whole limiting subspace. Exactly $54+6=60$ of them lie on the support. The argument works over every field with $t$ an indeterminate.

This comparison concerns partial coverage. Four edge directions remain missing, and the construction leaves open whether six varying blocks can cover all 64.

## Appendix. An integer certificate for the norm

Reorder $B$ so its outputs are adjacent sums around a four-cycle. Since its entries are nonnegative, absolute values suffice. Normalize a nonzero input to $(1,b,c,a)$ with $b\ge a$ by rotation and reflection. If $c>a$, swapping $c,a$ cannot decrease the sum of adjacent $q$th powers, since $(1+t)^q-(b+t)^q$ is increasing. Reflect once more if needed. We can now use the sector $1\ge b\ge a\ge c\ge0$.

Write $x=(b,a,c)$ and $A(x)=1+\sum_i x_i^p$. The numerator
$$
N(x)=(1+b)^q+(1+a)^q+(b+c)^q+(a+c)^q
$$
is convex. At the center $x$ of a cube the tangent to the convex denominator $A^{q/p}$ has value at $y$ given by
$$
T_x(y)=A(x)^{56/51}
\left(1+\sum_i \big(x_i+q(y_i-x_i)\big)x_i^{51/107}\right).
$$
If $N(y)<K T_x(y)$ at all eight vertices then it holds throughout the cube by convexity of the difference. Subdivide all failing cubes, retaining children whose centers are ordered. This covers the sector because coordinates tied at a grid boundary may be assigned to the same side of that boundary.

The following Python code measures lengths in units of $2^{-33}$. For $S=2^{33}$, the routine `floor_power` computes $\lfloor S(x/S)^{a/b}\rfloor$. The two integer comparisons correct the initial guess in either direction. The numerator rounds up. The bracket in $T_x$ rounds down in units of $1/(51 S^2)$, using the upper slope for a negative coefficient. A nonpositive lower bound always forces subdivision. The counts of cubes tested, starting with the unit cube, are
$$
\begin{gathered}
1,\ 4,\ 20,\ 50,\ 132,\ 334,\ 906,\ 2234,\ 5150,\\
11442,\ 24716,\ 50328,\ 48790,\ 45600,\ 43004,\ 29666,\ 7840 .
\end{gathered}
$$

```python
from functools import cache
from itertools import product

scale = 1 << 33
signs = list(product((-1, 1), repeat=3))

@cache
def floor_power(x, a, b):
    target = (x**a * scale**b) // scale**a
    u = int(scale * (x / scale)**(a / b))
    while u**b > target:
        u -= 1
    while (u+1)**b <= target:
        u += 1
    return u

def passes(x, h):
    slopes = [floor_power(t, 51, 107) for t in x]
    A = scale + sum(t*r for t, r in zip(x, slopes)) // scale
    F = floor_power(A, 56, 51)
    for s in signs:
        i, j, k = (t+h*e for t, e in zip(x, s))
        U = sum(1+floor_power(z, 158, 51)
                for z in (scale+i, scale+j, i+k, j+k))
        L = 51 * scale**2
        for t, r, e in zip(x, slopes, s):
            c = 51*t + 158*h*e
            L += c * (r + int(c < 0))
        if U * 51 * scale**2 * 10**10 >= 24827222244 * F * L:
            return False
    return True

h = scale // 2
cells = [(h, h, h)]
while cells:
    print(len(cells))
    new = []
    for x in cells:
        if passes(x, h):
            continue
        assert h > 1
        for s in signs:
            y = tuple(t+e*(h//2) for t, e in zip(x, s))
            if y[0] >= y[1] >= y[2]:
                new.append(y)
    cells, h = new, h//2
```

## References

1. S. Kopparty, G. Moshkovitz and J. Zuiddam, "Geometric rank of tensors and subrank of matrix multiplication," *Computational Complexity* **32** (2023).
2. J. M. Landsberg and G. Ottaviani, "New lower bounds for the border rank of matrix multiplication," *Theory of Computing* **11** (2015), 285–298.
