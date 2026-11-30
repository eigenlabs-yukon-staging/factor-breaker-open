# Deterministic factoring with balanced grouping of the grids

Let $L(n)=\log_2(n+2)$ and let $\gamma=\log_2(12/11)>0$. We construct one deterministic finite-alphabet Mathlib TM2 computing Nat.minFac, with worst-case time in $2^{O(n/L(n)^\gamma)}$. Both encodings are Computability.encodeNat. The class consists of nonnegative functions bounded eventually by $A 2^{C n/L(n)^\gamma}$ for fixed $A,C>0$. All logs below have base 2 unless indicated otherwise.

We use the divisor-prefix, group-and-count and grid-expansion approach of Rudich and Rousseau (2610.00600v1), whose grid expansion uses the three-bit crossing identity of the Anthropic ETH work. The network, all algebra and probabilistic estimates, the uniform algorithm, and its machine simulation are given below. For the recursive grouping, we use the bound on the width of each row-pair or column-pair edge. This permits exactly balanced random groups in the existence proof and a grid side linear in the number of new groups up to logarithmic factors. The level comparison uses the accepted level-3 result, whose chain begins at B0.

## 1. From a divisor-prefix query to a small-interaction network

For $N\ge2$ of length $n$, use $n$-bit fixed-width words for potential divisors. For each trial high-bit prefix, count pairs $0\le x,y<2^n$ with $xy=N$ and $x$ having that prefix. There is precisely one $y$ for each matching divisor. Subtract the known contribution of 1 if its word has the prefix. To find the least divisor greater than 1, try 0 at each next high-bit position and retain it exactly when the count after subtraction is positive. At the start $N$ is a witness, and at each stage a positive count ensures at least one extension. Numeric and lexicographic orders coincide for fixed-width words. The least divisor greater than 1 is prime, since any proper factor greater than 1 of a composite divisor also divides $N$. Handle $N=0,1$ separately by returning 2 and 1. Below we compute each count in the ring $\mathcal R=\mathbb Z/(2^{n+1}+1)\mathbb Z$. Its canonical residue is the exact count, since the count is between 0 and $2^n$ inclusive.

A network is a finite vertex set. Vertex $i$ has a setting of $b_i$ bits and a unary weight $w_i$ of its setting. For each unordered pair $i,j$ a factor is specified in separated form
$$
 F_{ij}(z_i,z_j)=\sum_{h\in\{0,1\}^{c_{ij}}} f_{ij}(z_i,h)g_{ij}(z_j,h)
$$
over the count ring. An absent edge has width 0 and factor 1. The value is the sum over all settings of the product of unary weights and factors. Several factors between the same vertices can be combined by concatenating their labels $h$ and multiplying the respective endpoint functions. A wire of width $w$ sending a deterministic function of one setting and receiving a field of the other is represented by an equality factor of width $w$, using indicators of equality to $h$ on both sides. We will write $c_{ji}=c_{ij}$ and $c_{ii}=0$. The incident width is $\sum_j c_{ij}$ and the ordered total width is $\sum_{i,j} c_{ij}$.

We construct gates of total incident width $O(n)$, with large gates in $O(n^{1/4})$-sized collections. Let $A$ be the least power of two at least 2 with $A^4/2\ge n$, set $J=A^2$ and let $B=2^J$ be a digit base. The two inputs have $J/2$ potentially nonzero digits and are padded with zero digits to length $J$. On the $J/2$ digits enforce the $n$-bit limits and the divisor's trial prefix bit-by-bit locally. For the convolution use $\mathcal S=\mathbb Z/(2^{4J}+1)\mathbb Z$, a different ring from $\mathcal R$, and $\omega=2^8$ in $\mathcal S$. We have $\omega^J=1$ and $\omega^{J/2}=-1$. If $0<a<J$, write $a=2^v u$ with $u$ odd. Shifting the sum $\sum_{j<J}\omega^{aj}$ cyclically by $J/2^{v+1}$ multiplies it by $-1$, so this sum is zero because 2 is a unit. The same identity holds for $\omega^{-1}$. The unnormalized transforms with $\omega,\omega^{-1}$ therefore multiply to $J$ times the identity by expanding the sums; $J$, a power of 2, is invertible. If $\widehat x_k=\sum_j x_j\omega^{jk}$ and $\widehat y_k=\sum_j y_j\omega^{jk}$, the inverse transform of $\widehat x_k\widehat y_k$ equals the cyclic convolution by expanding the two sums and applying the same orthogonality identity. Both inputs vanish above index $J/2-1$, so their ordinary convolution already fits in $J$ coefficients. Each ordinary nonnegative convolution coefficient is at most $J(B-1)^2<2^{4J}$. It is thus recovered as the canonical residue.

Each transform uses two layers of $A$ gates with $A$ fields per gate. Write $j=r+As,\ k=u+Av$ with all four indices in $[0,A)$. Then $\omega^{jk}=\omega^{ru}(\omega^A)^{us+rv}$. One gate for each $r$ forms the sums in $s$ for all $u$ and applies $\omega^{ru}$. One gate for each $u$ receives one field from each $r$ and takes the sums in $r$ for all $v$. This gives exactly the stated transform. Use this layout for each forward transform and for the inverse with $\omega^{-1}$ and final multiplication by $J^{-1}$. Place $A$ gates between forward and inverse transforms, each doing $A$ pointwise multiplications, with the wire from each output $u+Av$ going to its appropriate inverse input. The first gates of the forward transforms hold the corresponding operand digits as their free fields, apply the bit constraints above, and have no input wires. All arithmetic inside a gate involves only polynomially many operations on $O(J)$-bit residues. Roots, inverse $J$ and all wire endpoints can be computed from $A$ using modular multiplication and the explicit inverse of 2.

Put one carry gate at each index $j<J$, with the coefficient and incoming carry as its setting fields, a local check that $(c_j+\mathrm{coeff}_j)\bmod B$ is digit $j$ of $N$, and outgoing carry $\lfloor(c_j+\mathrm{coeff}_j)/B\rfloor$. The initial carry is zero and the final carry must be zero. In the correct setting each carry is less than $2^{4J}$ by induction. If $c_j,\mathrm{coeff}_j<2^{4J}$ then their sum divided by $B\ge 2$ is less than $2^{4J}$. One may enforce these bounds in the unary weights. Carry propagation represents the exact integer $\sum_j\mathrm{coeff}_j B^j$, as follows by telescoping $c_j+\mathrm{coeff}_j=(\text{digit }j)+B c_{j+1}$ after multiplication by $B^j$ and summation. Thus the digit checks and final carry check are equivalent to the product $N$. In all computational gates a setting consists of the incoming fields and any free input digit fields. Outgoing fields are deterministic functions and unary checks reject invalid encodings. The directed wires go forward through the transform and carry stages. For any choices of operand digits there is precisely one assignment of all input fields obeying the wires, by evaluation in forward order. It has weight 1 exactly when the prescribed constraints hold. Therefore the value of the network is the desired count in $\mathcal R$.

Each of the constantly many collections of transform and pointwise gates has $A$ members with $O(AJ)$ setting bits and incident width per gate. There are $J$ carry gates with $O(J)$ bits and width per gate. These facts follow from the explicit field counts, including both directions of the wires at each gate. The total width is $O(A^2J+J^2)=O(n)$, since $A^4=\Theta(n+1)$. For any $g$, assign the gates of each collection cyclically to $g$ clusters, including empty clusters. The cluster settings concatenate their gates' bits. The unary weights check their internal wires and multiply the original weights; remaining wires give the pair factors between clusters. Grouping preserves the network value by the bijection between original and clustered settings and the product of the same wire factors. Incident width and setting size per cluster are
$$
 O\bigl((A/g+1)AJ+(J/g+1)J\bigr)=O(n/g+n^{3/4}),
$$
and the total width remains $O(n)$. Endpoint and unary functions at this stage take polynomial time in $n$, as they process only polynomially many fields from the explicit gates. This construction uses only arithmetic on binary strings of polynomial length.

## 2. Deterministic grouping and conversion to a clique

For the top network and $K\ge2$ put $g=4K^6$. Consider any network with $g$ vertices, each setting length at most $b$, incident width at most $P_0$, and ordered total width $U$. There exists a coloring into $K$ groups such that every group contains at most $2g/K$ vertices and, for each pair of different groups, the sum of widths between them is at most
$$
 \frac{U}{K^2}+\frac{gP_0}{K^3}.
$$
Here is a proof including the dependence on $K$. For independent uniform colors, a fixed group size has mean $g/K$ and variance at most $g/K$, so the chance that some size exceeds $2g/K$ is at most $K^2/g$, by the expectation bound on the squared deviation. For a fixed unordered pair of groups, let $I_e$ indicate that the endpoints of an unordered edge $e$ receive those two colors in either order. It has mean $2/K^2$ and the weighted sum $Y=\sum_e c_e I_e$ has mean $U/K^2$. Disjoint edges give covariance zero. For edges meeting in at least one endpoint, the covariance is at most $2/K^2$, because $I_e I_f\le I_e$. This includes $e=f$. For each edge, the weights of edges meeting it sum to at most $2P_0$. Hence
$$
 \operatorname{Var}(Y)\le(2/K^2)(2P_0)\sum_e c_e
 \le 2gP_0^2/K^2.
$$
For $P_0>0$ the bad probability is at most $2K^4/g$ by the squared deviation bound at $gP_0/K^3$. Summing over fewer than $K^2/2$ pairs gives at most $K^6/g$. For $P_0=0$ no pair fails. The two bounds sum to less than 1 at $g=4K^6$. This proves existence. In the algorithm, enumerate the at most $K^g$ colorings in lexicographic order and take the first passing the integer tests. This enumeration is deterministic.

For recursive networks we use a different grouping lemma. Let $v(K)=1+\lceil\log_2 K\rceil$, $h(K)=8v(K)$, $u(K)=64 v(K)h(K)^2$ and $G(K)=Ku(K)$. Consider a symmetric width array on $g=G(K)$ vertices with zero diagonal and every pair width at most $M$. There exists a partition into $K$ groups of exactly $u=u(K)$ vertices such that the width $Y$ between any pair of different groups satisfies
$$
 Y\le \frac{U}{K^2}\left(1+\frac1{g-1}\right)
       +\frac{g^2M}{h(K)K^2}.
 \tag{15}
$$
For $M=0$ the bound is immediate. Otherwise, choose a uniform permutation of the vertices and allocate consecutive blocks of $u$ vertices to the groups. Fix a group pair. By symmetry arrange their blocks as the first two. Each ordered pair of different vertices lands in the first and second group respectively with probability $u^2/(g(g-1))$, so $\mathbb E Y=(U/K^2)(1+1/(g-1))$.

Expose the first $2u$ positions in order. At any step and fixed exposed prefix, compare the conditional averages of $Y$ for two different choices of the next vertex. Coupling the two sets of remaining permutations by transposing the identities of these two vertices gives a bijection between the conditional samples. Under this transposition, either neither group changes as a set, or at most one vertex in each group is replaced. Replacing one vertex in a group can change the sum over the other group's $u$ vertices by at most $uM$. Thus the possible next conditional averages lie in an interval of length $2uM$. Subtracting their conditional mean shows that each martingale difference has conditional mean zero and lies in an interval of length at most $2uM$.

For a finite random variable $Z$ of mean zero whose values lie in an interval of length $D$, put $f(z)=\ln\mathbb E e^{zZ}$. Differentiating finite sums shows that $f''(z)$ is the variance under the probability weights proportional to $e^{zZ}$ times the original probabilities. This variance is at most $D^2/4$, since the squared deviation from the midpoint of the interval is at most $D^2/4$ and variance is no larger than the expected squared deviation from any fixed point. As $f(0)=f'(0)=0$, integrating twice yields $f(z)\le z^2D^2/8$ for $z\ge0$. Apply this bound conditionally to the successive differences, then take expectations in reverse order of exposure. The sum of the differences is $Y-\mathbb EY$, and there are $2u$ differences, so
$$
 \mathbb E e^{z(Y-\mathbb EY)}\le \exp(z^2 u^3M^2).
$$
The expectation bound on the positive exponential, with $z=1/(2h(K)uM)$ and deviation $u^2 M/h(K)$, gives probability at most $\exp(-u/(4h(K)^2))=\exp(-16v(K))$ for a fixed pair to exceed (15). The sum over fewer than $K^2/2$ pairs is less than 1, since $v(K)\ge\ln K$. Thus the desired partition exists. The deterministic algorithm exhaustively enumerates assignments to $K$ colors and checks group sizes and (15) by integer arithmetic. This takes at most $K^g$ tests. The probability model is only the existence proof.

In either grouping set $\lambda$ to the floor of the proved common upper bound on the cross widths. A $(K,\lambda)$-clique in this proof consists of $K$ explicitly stored unary tables. To vertex $i$, its table assigns a weight $T_i$ to a tuple of $K-1$ strings of length $\lambda$, one for each other vertex. The value is the sum over one common $\lambda$-bit string per unordered pair of the product of these table entries. Equivalently give every vertex independent copies of its labels and enforce equality for each pair. To make this clique from the grouping, concatenate the cross-edge labels for each pair of groups in fixed order, pad with zeroes to $\lambda$ bits, and use it as the common string. For every group and every tuple of its outgoing strings, set its table entry to zero for nonzero padding. Otherwise sum over all original settings in that group and all labels of edges internal to the group. Each summand multiplies the unary weights of its vertices, the two endpoint functions of each internal edge at its internal label, and the group's endpoint functions at all specified cross labels. The distribution of finite sums shows that the resulting clique value equals the original network value. Every original edge label appears once in the expanded sum, and enforced zero padding gives a unique extended label.

The direct definition gives an explicit cost estimate. A group with $h\le 2g/K$ vertices enumerates at most $2^{hb}$ original settings and at most $2^{hP_0}$ internal label tuples for each of the $2^{(K-1)\lambda}$ external tuples. Each summand uses polynomially many endpoint evaluations and additions and multiplications in the count ring, provided the number of vertices, field widths, and labels per tuple are polynomial in $n$; our uses below have that property. Including the coloring search, the total number of such logical operations, treating lookup of a previously built table entry as one operation for now, is at most
$$
 \operatorname{poly}(n)\left(2^{g\log_2 K}+2^{(2g/K)(b+P_0)+(K-1)\lambda}\right).
 \tag{1}
$$
Each polynomial here and below has fixed degree. The bit cost of table access and the translation to TM2 are charged in Section 6.

## 3. Algebra for a crossing pair

Work first over the integers. For a three-bit vector $p=(p_1,p_2,p_3)$, define over $\mathbb F_2$
$$
 a(p)=(p_1+p_2p_3,\ p_1+p_2+p_1p_3,\ p_1+p_2+p_3+p_1p_2).
$$
Let $\psi_h(p,q)=[h=p+q](-1)^{a(p)\cdot q}$ for a three-bit label $h$. For three-bit strings $x,y,u,v$ in the respective corners of a rectangle in row order, set
$$
 R=\sum_h\psi_h(x,y)\psi_h(v,u),\qquad
 C=\sum_h\psi_h(x,u)\psi_h(v,y).
$$
Both sums vanish unless $x+v=y+u$ in $\mathbb F_2^3$. If that equality holds with common value $d$, both are signs. The sum modulo 2 of the two sign exponents is $(a(x)+a(x+d))\cdot d$. The linear part of $a$ contributes $\sum_i d_i+\sum_{i<j}d_id_j$. In the quadratic part, the terms linear in a coordinate of $x$ cancel in pairs. The remaining term is $3d_1d_2d_3=d_1d_2d_3$ in $\mathbb F_2$. The result equals $1+\prod_i(1+d_i)$. For $d\ne0$ the two signs are opposite. For $d=0$ both products of signs are 1. This proves
$$
 R+C=2[x=v][y=u].
 \tag{2}
$$
It also displays a width-3 separation of $R$ between the two rows and of $C$ between the two columns.

Now the corner data $x,y,u,v$ consist of $\lambda$ bits each. Split them into $t=\lceil\lambda/3\rceil$ blocks, zero-padding the last one, and form $R_s,C_s$ on block $s$. Let $A_j$, for $0\le j\le t$, be the coefficient of $X^j$ in $\prod_{s=1}^t(R_s+X C_s)$. Equation (2) implies
$$
 \sum_{j=0}^t A_j=2^t[x=v][y=u].
 \tag{3}
$$
For row separation of $A_j$, use $t$ selector bits to specify the $j$ blocks using $C_s$. Invalid selectors contribute zero. Use a 3-bit label for each remaining block (the displayed separating label for $R_s$) and a 6-bit label for each chosen block. The latter transmits both three-bit strings $x_s,y_s$ from the first row by an equality indicator, allowing the second row to evaluate $C_s$. For a fixed valid selector the two endpoints multiply their block functions. Concatenate the selector and constituent labels in block order. Its total width is $t+3(t-j)+6j=4t+3j$. The sum over all labels expands exactly the coefficient $A_j$. Column separation exchanges the two roles and uses $t-j$ blocks with expensive factors $R_s$, for width $4t+3(t-j)$. Alternatively each orientation can use a label of $2\lambda$ bits by transmitting the two full strings of one side to the other with an equality indicator. In that representation the latter endpoint computes the coefficient directly. For this computation keep a list of coefficients, initialized with 1. Multiplying by each linear factor replaces coefficient $i$ by $R_s$ times its old value plus $C_s$ times the old coefficient $i-1$. This takes $O((t+1)^2)$ ring operations. The endpoint functions of all these representations therefore take polynomially many operations on strings and residues of polynomial bit length.

Choose the narrower representation in each orientation. Its widths $c_R(j),c_C(j)$ satisfy
$$
 c_R(j),c_C(j)\le2\lambda,\qquad c_R(j)+c_C(j)\le11t
 \le (11\lambda+22)/3.
 \tag{4}
$$
These identities and separated sums apply over any commutative ring by reducing the integer operations to that ring, in particular over $\mathcal R$. Empty strings and $t=0$ give the single coefficient 1 with width zero.

## 4. Reducing one clique to many smaller cliques

Take an input clique with $G^2$ vertices, listed in a $G$ by $G$ square grid, and edge-label width $\lambda$. Start with the independent copies of all vertex labels and the original clique's explicit unary tables. The edges between vertices in different rows and different columns come in pairs of diagonals, one pair for each rectangle determined by two rows and two columns. For a rectangle, let $x$ be the copy at its top left of the top-left to bottom-right label and $v$ the bottom-right copy. Let $y$ be the top-right copy of the other diagonal and $u$ its bottom-left copy. Replace the two equality factors in that rectangle using (3). Because 2 is invertible in $\mathcal R$, the clique value equals
$$
 (2^{-1})^{t\,\binom{G}{2}^2}
 \sum_{\mathbf j\in\{0,\dots,t\}^{\binom{G}{2}^2}}
 \operatorname{Value}(\mathbf j).
 \tag{5}
$$
Here $\operatorname{Value}(\mathbf j)$ is the sum over independent copies of the vertex settings with the coefficient factor $A_{j}$ for each rectangle, the unmodified equality factors for edges sharing a row or column, and the original table weights. This is the distributive law applied to all diagonal factors. The expression $2^{-1}$ within the count ring is the residue $(2^{n+1}+2)/2$ and the power is obtained by repeated squaring.

For a fixed $\mathbf j$, first consider combining all vertices of each row into a setting of a single vertex, so there are $G$ new vertices. Within a row include its equality constraints and the $G$ old table entries in its unary weight. Edges between distinct rows that share a column give $G$ equality factors per row pair. Diagonal pairs for that row pair give $\binom G2$ coefficient factors, usable via row separation. Concatenate all these labels. The resulting row network has the value $\operatorname{Value}(\mathbf j)$. Combining by columns gives the same value via column separation. In either network a setting has $G(G^2-1)\lambda\le G^3\lambda$ bits. The width for a pair of groups in this row or column network is at most
$$
 G\lambda+2\lambda\binom G2=G^2\lambda
$$
by (4). In particular each vertex has incident width at most $G^3\lambda$.

Write $U_R,U_C$ for the ordered total widths of the row and column networks. The sums of same-column equality widths in the row network and same-row equality widths in the column network, divided by 2 to pass to unordered widths, total $2\binom G2 G\lambda$. Therefore, using (4),
$$
\begin{aligned}
 \min(U_R,U_C)
 &\le (U_R+U_C)/2\\
 &\le 2\binom G2 G\lambda+\binom G2^2(11\lambda+22)/3\\
 &\le G^3\lambda+(11/12)G^4\lambda+2G^4.
\end{aligned}
 \tag{6}
$$
The algorithm chooses the narrower total, with a fixed tie rule, using these explicit width formulas for the chosen coefficients. Row and column unary values and pair endpoint functions are evaluated directly as above, with previously stored clique tables providing the old vertex weights.

Use $G=G(K)$ and apply the balanced grouping lemma with $g=G$ and $M=G^2\lambda$, then convert each selected network to a $(K,\lambda')$-clique. Writing $X=G^4\lambda$ and $X'=K^2\lambda'$, (6) and (15) with integer rounding give
$$
 X'\le
 \left(\frac{11}{12}+\frac1G\right)X\left(1+\frac1{G-1}\right)
 +\frac{X}{h(K)}+2G^4\left(1+\frac1{G-1}\right)
 \le\left(\frac{11}{12}+\frac2{G-1}+\frac1{h(K)}\right)X+4G^4.
 \tag{7}
$$
Here $G\ge12$, so $11/12+1/G\le1$. This applies to every $\mathbf j$. The width $\lambda'$ can vary with the choice. At each recursive call, evaluate its own identity (5) with that call's width, so this variation does not affect correctness or require any common scale across branches. The conversion work per branch from (1) has a logical operation bound
$$
 \operatorname{poly}(n)\left(2^{G\log_2 K}+2^{4X/K+X'/K}\right).
 \tag{8}
$$
Indeed both $b$ and $P_0$ are at most $G^3\lambda$; the contribution of the outgoing tuple is $(K-1)\lambda'\le X'/K$. Formula (8) already includes the old table lookups counted as logical operations. Enumeration of the branches uses binary counters for the rectangle indices, and all coefficients' endpoint functions are computed by the rules in Section 3 rather than by enumerating their full truth tables.

## 5. Uniform schedule and cost of the recursion

Define $K_0=48$, $G_d=G(K_d)=4096K_d v(K_d)^3$, and $K_{d+1}=G_d^2$. For $n\ge K_0^{40}$ choose the largest $\ell$ with $K_\ell^{40}\le n$, put $P=K_\ell$ and $H=G(P)^4$. The routine computes each next integer by fixed powers, bit-length tests for $v(K_d)$, and multiplication. For $2\le N$ of length below $K_0^{40}$ use trial division. We have $v(P)^3=O(P)$, so $G(P)=O(P^2)$, and
$$
 P^{40}\le n<K_{\ell+1}^{40}=O(P^{160}),\qquad K_d\ge48\,2^d.
 \tag{9}
$$
The first failing parameter has polynomial size in $n$, and all parameter selection is polynomial time in $n$. For the sharper depth law, put $x_d=\log_2 K_d$. We have $x_{d+1}=2x_d+24+6\log_2 v(K_d)=2x_d+O(1+\log_2 x_d)$ with a nonnegative added term. In particular $x_d\ge 2^d x_0$. Also $x_{d+1}\le Bx_d$ for some fixed $B$, since $x_d\ge x_0>0$. Then $\log_2 x_d=O(d+1)$, so the series of added terms divided by $2^{d+1}$ converges. Dividing the recurrence by $2^{d+1}$ and summing gives $x_d=O(2^d)$, hence $x_d=\Theta(2^d)$. Applying both threshold inequalities in (9) to these $x_d$ bounds gives
$$
 \ell=\log_2 L(n)+O(1),\qquad
 (11/12)^\ell=O(L(n)^{-\gamma}).
 \tag{10}
$$

Use $g_{\rm top}=4P^6$ clusters for the multiplication network in Section 1, then use the top grouping lemma with $K=P$. The cluster bounds give $b,P_0=O(n/g_{\rm top}+n^{3/4})$, $U=O(n)$, and $g_{\rm top}P_0=O(n+g_{\rm top} n^{3/4})=O(n)$ since $g_{\rm top}=O(n^{6/40})$. Thus the top clique has $X_\ell=P^2\lambda_\ell=O(n)$. Its construction has logical cost, from (1),
$$
 2^{O\bigl(\log(n+2)+g_{\rm top}\log(P+2)+(n+g_{\rm top} n^{3/4})/P\bigr)}.
 \tag{11}
$$
Here $(n+g_{\rm top} n^{3/4})/P=O(n/P)$. Equation (9) gives $n/P=O(n^{1-1/160})$, strictly smaller than $n/L(n)^\gamma$ by a vanishing ratio as $n\to\infty$.

Recursively use (5) through (8) at levels $\ell-1,\dots,0$; a level $d$ reduces a $K_{d+1}$-clique to $K_d$-cliques. When the clique has $K_0$ vertices, enumerate the common label of every unordered pair outright and sum the product of the table entries. This costs $2^{O(\log(n+2)+X_0)}$ logical operations. Correctness of the recursion follows by induction from (5), preservation of the value in each grouping, and the definition of the base computation. The same recursion and all its index bounds are computed afresh for each input and prefix.

To bound the widths along every branch, put $q=11/12$ and $r=23/24$, and set $s_d=q+2/(G_d-1)+1/h(K_d)$. We have $s_d\le q+2/143+1/56<r$ since $G_d\ge3K_d\ge144$ and $v(K_d)\ge7$. The sequence $2/(G_d-1)$ is summable because $G_d\ge K_d\ge48\,2^d$. Also $1/h(K_d)\le 1/(8x_d)$ and $x_d\ge2^d x_0$, so those corrections too are summable. For any interval of $j$ heights,
$$
 \prod s_d \le q^j \exp\!\left(\frac1q\sum_{d\ge0}(2/(G_d-1)+1/h(K_d))\right)=C_1 q^j
$$
with $C_1$ fixed. From (7) we have $X_d\le s_dX_{d+1}+4H$. Unrolling the recurrence, use this constant for the term from $X_\ell$ and a geometric sum with ratio $r<1$ for the additive terms. Thus uniformly over choices
$$
 X_d=O(n q^{\ell-d}+H) \qquad (0\le d\le \ell).
 \tag{12}
$$
In particular all widths are $O(n)$ because $H=O(n^{8/40})$. Also, for every internal level $d<\ell$,
$$
 \frac{X_{d+1}+X_d}{K_d}
 =O\!\left(\frac{n q^{\ell-d-1}}{K_d}+H\right)
 =O(n q^\ell+H).
 \tag{13}
$$
The last step uses $q^{-d-1}/K_d\le (48q)^{-1}(2q)^{-d}$ and $2q>1$.

The number of branches at an internal vertex is $(t+1)^{\binom{G_d}{2}^2}$, which is at most $2^{O(H\log(n+2))}$ by (12) and $t=\lceil\lambda/3\rceil$. There are at most $\ell+1$ levels of calls. A traversal may process every branch separately, with no assumption of shared computation between branches. Formula (8) bounds the per-branch conversion time, and $G_d\log K_d=O(H\log(n+2))$. Formula (13) and the base enumeration bound give a total number of logical operations for one query of
$$
 2^{O\bigl(\log(n+2)+n/P+g_{\rm top}\log(P+2)+nq^\ell+(\ell+1)H\log(n+2)\bigr)}.
 \tag{14}
$$
This estimate adds the top work (11) and bounds the work over all tree edges and calls by the maximum per-branch or base cost times the bound on the number of visits. All local state vectors have polynomial length in $n$: each network has polynomially many vertices, each setting or label tuple has polynomially many bits, and at each depth we store polynomially many bits for counters and reconstructed indices in addition to the explicit tables. The branch count has a polynomial-length binary representation by the same estimates. In (14), $(\ell+1)H\log(n+2)=O(n^{1/5}(\log(n+2))^2)$ by (9) and (10). This and every sublinear power of $n$ are $o(n/L(n)^\gamma)$. Together with (10) and (11), the cost is $2^{O(n/L(n)^\gamma)}$ logical operations. At most $n$ prefix queries are made, which is absorbed in the same bound.

## 6. Bit costs and Mathlib TM2

The logical operations used in the estimates have uniform implementations. Integers, residues, counters and strings are binary. At the two moduli, keep each residue canonical after each ring operation. Shift-and-add multiplication and binary long division use polynomially many bit operations in the bit lengths. Repeated squaring uses one such multiplication and reduction per bounded number of input exponent bits. All digit extraction, setting enumeration, width tests, and index computations consist of these operations, comparisons, or scanning and copying polynomial-length strings. The ring $\mathcal R$ has $O(n)$-bit residues and $\mathcal S$ has $O(J)$-bit residues. The polynomial bit-length guarantees also hold for table keys, which contain a table identifier, vertex number, and the tuple of label strings. Use an increasing binary identifier for each constructed table, at most the number of logical operations plus one, so its length is $O(n+1)$ by (14). The current recursion and its return information are a list of binary records.

More explicitly, implement the algorithms on a fixed finite number of ordinary work tapes. Put all dynamically sized tables and records on one storage tape as a delimiter-separated list of key and value strings, and use work tapes for comparisons, counters, the current record, and arithmetic. Store each immutable table key once. For mutable information append one record per update. A lookup scans the list from the end and copies the value of the first matching key, so mutable records return their newest value. If the computation uses at most $S$ logical operations, there are at most $\operatorname{poly}(n)(S+1)$ stored bits, as each operation can append at most polynomially many bits and all records have polynomial length. Each logical operation, including any access, scan, tape repositioning, or arithmetic, can thus be implemented in $\operatorname{poly}(n)(S+1)^{O(1)}$ tape steps with fixed exponent. This gives $\operatorname{poly}(n)(S+1)^{O(1)}$ overall time as well, with a possibly larger fixed exponent. The machine need not know $S$. Each algorithm above uses a fixed list of instructions with loops controlled by binary counters and a data stack for recursion. The tape program is independent of $n$. Growing integers and tables are processed through the charged bit operations.

To translate to the exact Mathlib stack machine, for each work tape use two stacks with that tape's finite alphabet, containing the symbols to the left and the symbols at and to the right of the head, nearest first. A missing symbol is the tape blank. Writing changes the top of the right stack after accounting for an empty stack. Moving right transfers the written symbol from the right side to the left. Moving left transfers the nearest left symbol (or blank) to the right on top of the written symbol. Thus each tape transition is simulated by a fixed bounded number of push, pop, and peek instructions for each tape, with finite-state branches depending only on the exposed symbols. In Mathlib TM2 each such finite sequence is a finite statement ending in goto or halt. Encode the finite tape control and bounded temporary symbols by a finite state and use one finite collection of labels for the tape instruction blocks. This constructs a FinTM2 with finitely many stacks and labels and finite alphabets throughout. The simulation condition follows by induction on tape transitions using the two-stack representation. All stack instructions access only the top of a stack.

Use a separate Boolean input stack and a Boolean output stack. Mathlib's encodeNat gives the least significant bit first, with the empty list for zero and with no zero bits beyond the most significant 1. Read the input stack by popping into the work-tape representation, preserving that order and counting $n$. Translate the fixed-width factor answer to the canonical list by removing the leading zeroes in numeric order, and push the remaining bits from most to least significant to get the prescribed list in the output stack. Empty the input and all work stacks by popping, leave the output stack as constructed, and use load to set the internal state to its initial value before halt. This gives exactly Mathlib's haltList configuration, including the internal state and other stacks. Reading, formatting, output and cleanup cost at most the time and storage bounds just proved. The terminal label is none. With the identity equivalences at the Boolean input and output alphabets, the simulation and the correctness argument show the required TM2ComputableInTime property. One may choose its time function to be the maximum actual number of steps over the finite set of canonically encoded inputs of each length, using zero for a length with no such inputs. The fixed-polynomial overhead preserves $2^{O(n/L(n)^\gamma)}$. This time bound is for minFac, with the exceptional inputs handled as in Section 1.

## 7. Strict class comparison

The accepted level-3 result 24fc4739-7b64-40d2-869f-b251f6e412b5 has the exact accepted bound "2^{O(n/L(n)^gamma)}". Writing its exponent parameter as $\gamma_3$, it has class $2^{O(n/L(n)^{\gamma_3})}$ with $\gamma_3=\log_2(12/11)/2$ and $L(n)=\log_2(n+2)$. This submission uses $\gamma=\log_2(12/11)>\gamma_3$. For any function $f$ in the new class choose the fixed constants $A,C>0$ of its bound. Eventually $C/L(n)^{\gamma-\gamma_3}\le1/2$, giving $f(n)\le A2^{n/(2L(n)^{\gamma_3})}$ and hence inclusion in the prior class. The single function $g(n)=2^{n/L(n)^{\gamma_3}}$ belongs to the prior class and for every $f$ in the new class satisfies
$$
 0\le f(n)/g(n)\le A2^{-n/(2L(n)^{\gamma_3})}\longrightarrow0.
$$
This proves strict improvement at level 4.
