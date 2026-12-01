# Deterministic factoring with blocked carry gates

Let $L(n)=\log_2(n+2)$, $q=(8+\log_2 7)/12$, and $\gamma=\log_2(1/q)>0$. We construct one deterministic finite-alphabet Mathlib TM2 computing Nat.minFac, with worst-case time $O(2^{90n/L(n)^\gamma})$. Both encodings are Computability.encodeNat. The constant $90$ is fixed explicitly; only the outer multiplicative bound is hidden. All logs below have base 2 unless indicated otherwise.

We use two grouping procedures. The input network uses the general grouping lemma, which bounds an incident sum of widths. After grid expansion, each pair has a smaller individual width bound. Balanced relabeling then gives the needed uniform pair bound with a smaller grid, doubling the asymptotic recursion depth. Each crossing uses exact projected coefficients over the unchanged count ring.

## 1. From a divisor-prefix query to a small-interaction network

For $N\ge2$ of length $n$, use $n$-bit fixed-width words for potential divisors. For each trial high-bit prefix, count pairs $0\le x,y<2^n$ with $xy=N$ and $x$ having that prefix. There is precisely one $y$ for each matching divisor. Subtract the known contribution of 1 if its word has the prefix. To find the least divisor greater than 1, try 0 at each next high-bit position and retain it exactly when the count after subtraction is positive. At the start $N$ is a witness, and at each stage a positive count ensures at least one extension. Numeric and lexicographic orders coincide for fixed-width words. The least divisor greater than 1 is prime, since any proper factor greater than 1 of a composite divisor also divides $N$. Handle $N=0,1$ separately by returning 2 and 1. Below we compute each count in the ring $\mathcal R=\mathbb Z/(2^{n+1}+1)\mathbb Z$. Its canonical residue is the exact count, since the count is between 0 and $2^n$ inclusive.

A network is a finite vertex set. Vertex $i$ has a setting of $b_i$ bits and a unary weight $w_i$ of its setting. For each unordered pair $i,j$ a factor is specified in separated form
$$
 F_{ij}(z_i,z_j)=\sum_{h\in\{0,1\}^{c_{ij}}} f_{ij}(z_i,h)g_{ij}(z_j,h)
$$
over the count ring. An absent edge has width 0 and factor 1. The value is the sum over all settings of the product of unary weights and factors. Several factors between the same vertices can be combined by concatenating their labels $h$ and multiplying the respective endpoint functions. A wire of width $w$ sending a deterministic function of one setting and receiving a field of the other is represented by an equality factor of width $w$, using indicators of equality to $h$ on both sides. We will write $c_{ji}=c_{ij}$ and $c_{ii}=0$. The incident width is $\sum_j c_{ij}$ and the ordered total width is $\sum_{i,j} c_{ij}$.

Let $h_1=1+\lceil\log_2(n+2)\rceil$ and $b_{max}=\lfloor\log_2 h_1\rfloor$. Choose the least $J=2^\alpha3^\beta$ with $\alpha≥1$, $1≤\beta≤b_{max}$ and $h_1J^2≥(2h_1+1)n$. Enumerate β and find each minimum α by integer tests. Then $J^2=(2+o(1))n$. Indeed $θ=\log_2 3$ is irrational by unique factorization. For any fixed $δ>0$, pigeonhole on fractional parts of $0,θ,\ldots,mθ$ with $m>1/δ$ gives a positive d whose distance $η$ from an integer is in $(0,δ)$. The first $1+\lfloor1/η\rfloor$ multiples of $dθ$ have circular gaps at most η, since they progress by $η$ or $-η$ modulo one. Translating all their indices by one makes the corresponding β positive. For sufficiently large n these finitely many β occur below $b_{max}$, and their powers of 3 are small enough that the restriction $\alpha≥1$ leaves the nearby choices. Thus the multiplicative gap is at most $2^δ$ eventually for each δ. The lower square threshold and $h_1\to\infty$ prove the claim. Split the factors of J into two integers a,b for the transform layout. Assign every prime factor 2 or 3 to the smaller product, so their ratio remains at most 3 and both are $O(\sqrt J)$. These operations use binary integers.

Let $w_0=\lceil 2n/J\rceil$ and $B=2^{w_0}$ be the digit base. Both inputs have $J/2$ potentially nonzero digits, with local bit and prefix checks, then zero padding to length J. Put $t=J$, $M=2^{2t}-2^t+1$, $\mathcal S=\mathbb Z/M\mathbb Z$ and $\omega=2^6$ there. The modulus is odd and prime to 3 since t is even; J is a unit. The factorization of $2^{3t}+1$ gives $2^{3t}=-1$ in the ring, hence $\omega^J=1$ and $\omega^{J/2}=-1$. Also $w=\omega^{J/3}=2^{2t}=2^t-1$ satisfies $1+w+w^2=0$.

For $0<k<J$, if the two-adic valuation v of k is below that of J, shifting $\sum_{j<J}\omega^{kj}$ by $J/2^{v+1}$ multiplies it by $-1$, so it vanishes. Otherwise use the three-adic valuation v of k, below that of J, and shift by $J/3^{v+1}$. This multiplies the same sum by w or $w^2$. Thus the sum equals each of its products by $w,w^2$, so three times the sum is zero. Invert 3 to conclude zero. These identities for $\omega$ and its inverse prove Fourier inversion after multiplying by $J^{-1}$. After pointwise products the inverse is cyclic convolution by the same identity. Padding makes it ordinary convolution, whose coefficients are at most $J(B-1)^2<M$ eventually since $w_0≤J(1-1/(2h_1+1))+1$ and $2w_0+\log_2 J<2J-1<\log_2 M$ eventually. An exact check may use trial division for the finitely many exceptional sizes. Hence canonical residues recover the actual coefficients.

Each transform uses a layer of a gates and a layer of b gates, with J field links between them. Write $j=r+as$ and $k=u+bv$, with $r,v<a$, $s,u<b$ and all indices nonnegative. Then $\omega^{jk}=\omega^{ru}(\omega^a)^{us}(\omega^b)^{rv}$ since the omitted cross term is a multiple of J. For each r the first gate sums in s for all u and applies $\omega^{ru}$. For each u the second gate receives one field from each r and takes the sums in r for all v. Use the same layout for the two forwards and for the inverse with $\omega^{-1}$ and the final $J^{-1}$ normalization. Use b pointwise gates indexed by u, each multiplying the a coordinate pairs. Connect each output to the specified input of the inverse transform. The first forward gates hold the free digits and enforce the local bit constraints. Every gate uses only fixed-polynomial binary work in the field and index lengths. Roots, inverses, and wiring are computed from J,a,b by explicit arithmetic.

Partition the J carry positions into consecutive blocks of length $s=\lceil\sqrt J\rceil$ except the last remainder. One gate per block receives all its convolution coefficients and its first carry. It sequentially checks $(c_j+\mathrm{coeff}_j)\bmod B$ against the required digit and advances $c_{j+1}=\lfloor(c_j+\mathrm{coeff}_j)/B\rfloor$ locally. Enforce initial and final carries zero. Send only the last carry to the next block. Since $c_j,\mathrm{coeff}_j<M$, the next carry is less than M, using $B≥2$. Multiplying each digit-check identity by $B^j$ and summing telescopes, so the accepted settings have product N. Conversely, if the product is $N<B^J$, these deterministic carries produce its digits and have final carry zero. For each pair of operand strings the wiring and all carry computations are determinate, with exactly one assignment to input fields across the forward-directed circuit. Its weight is one precisely if the input bit constraints and product checks hold. Thus the network value in the count ring is the required exact count.

There are six transform gate collections and one pointwise collection. Within each collection, the number of incident fields per gate is uniform for each wire type because each index field has the prescribed rectangular layout. The carry collection has $O(\sqrt J)$ gates with at most $s+2$ fields, and each of the other collections has $O(\sqrt J)$ gates with $O(\sqrt J)$ fields. Each field has $O(J)$ bits. Cyclically distribute each collection into g clusters, concatenate settings, check internal wires and keep cross wires as separated factors. The preserved network has per-cluster setting and incident width $O(J²/g+J^{3/2})=O(n/g+n^{3/4})$ and ordered total width $O(n)$, since $J²=(2+o(1))n$. All ground endpoint and unary evaluation takes polynomial time in n.

## 2. Deterministic grouping and conversion to a clique

For $K\ge2$ put $v(K)=1+\lceil\log_2 K\rceil$, $h=h(K)=8v(K)$, and $g=G_{top}(K)=32K^2h(K)^2v(K)$. Consider a network with $g$ vertices, each setting length at most $b$, incident width at most $P_0$, and ordered total width $U$. We prove that a coloring into $K$ groups exists such that every group has at most $2g/K$ vertices and each pair of different groups has sum of widths between them at most
$$
 U/K^2+gP_0/(hK^2).
$$
For independent uniform colors, each group size has mean $g/K$ and variance at most $g/K$. The squared deviation bound gives probability at most $K^2/g$ for any group to exceed $2g/K$.

For the pair bound, $P_0=0$ is immediate. Otherwise, expand each unordered edge of width $c$ into $c$ parallel edges of unit weight. Each vertex has degree at most $P_0$, counting multiplicity. The expanded edges can be colored with $s=2P_0$ colors into matchings. Greedily place each edge in any class not already used at either endpoint. At most $2(P_0-1)$ class colors can have appeared at its two endpoints. Use empty classes as needed. This construction serves only to prove the probability bound, so it need not be executed by the algorithm.

Fix a pair of distinct group colors, and let $Y_i$ count the matching-$i$ edges with endpoints in those two colors in either order. Each edge succeeds with probability $p=2/K^2$, and independence of vertex colors makes the edge indicators independent within a matching. Write $\mu_i=\mathbb E Y_i$, $Y=\sum_i Y_i$, and $\mu=\sum_i\mu_i=U/K^2\le gP_0/K^2$. For any $z>0$,
$$
 \mathbb E e^{z(Y_i-\mu_i)}
 = e^{-z\mu_i}(1+p(e^z-1))^{|M_i|}
 \le \exp(\mu_i(e^z-1-z)),
$$
where $|M_i|$ is the number of edges in the matching. Dependence between matchings is handled as follows. Normalize each variable $e^{z(Y_i-\mu_i)}$ by its expectation. The product of the $s$ normalized variables raised to $1/s$ is at most their arithmetic mean. Taking expectations bounds that normalized product by 1, and therefore
$$
 \mathbb E e^{(z/s)(Y-\mu)}
 \le \prod_i(\mathbb E e^{z(Y_i-\mu_i)})^{1/s}
 \le \exp\big((\mu/s)(e^z-1-z)\big).
$$
At $z=1/(2h)$, the inequality $e^z-1-z\le z^2$ follows from the exponential series for $0\le z\le1$. Applying the expectation bound to the positive exponential at deviation $gP_0/(hK^2)$ gives
$$
 \Pr[Y-\mu\ge gP_0/(hK^2)]\le
 \exp\!\left(-\frac{zgP_0}{shK^2}+\frac{\mu z^2}{s}\right)
 \le e^{-g/(8K^2h^2)}.
$$
The pair failures have total probability at most $\tfrac12 K^2e^{-g/(8K^2h^2)}\le1/(2K^2)$ because $g/(8K^2h^2)=4v(K)\ge4\ln K$. Adding the group-size failure bound yields a sum strictly below 1. The algorithm enumerates the at most $K^g$ colorings in lexicographic order and takes the first passing the same integer tests, so it is deterministic.

Set $\lambda=\lfloor (h U+gP_0)/(hK^2)\rfloor$. A $(K,\lambda)$-clique in this proof consists of $K$ explicitly stored unary tables. To vertex $i$, its table assigns a weight $T_i$ to a tuple of $K-1$ strings of length $\lambda$, one for each other vertex. The value is the sum over one common $\lambda$-bit string per unordered pair of the product of these table entries. Equivalently give every vertex independent copies of its labels and enforce equality for each pair. To make this clique from the grouping, concatenate the cross-edge labels for each pair of groups in fixed order, pad with zeroes to $\lambda$ bits, and use it as the common string. For every group and every tuple of its outgoing strings, set its table entry to zero for nonzero padding. Otherwise sum over all original settings in that group and all labels of edges internal to the group. Each summand multiplies the unary weights of its vertices, the two endpoint functions of each internal edge at its internal label, and the group's endpoint functions at all specified cross labels. The distribution of finite sums shows that the resulting clique value equals the original network value. Every original edge label appears once in the expanded sum, and enforced zero padding gives a unique extended label.

The direct definition gives an explicit cost estimate. A group with $j\le 2g/K$ vertices enumerates at most $2^{jb}$ original settings and at most $2^{jP_0}$ internal label tuples for each of the $2^{(K-1)\lambda}$ external tuples. Each summand uses polynomially many endpoint evaluations and additions and multiplications in the count ring, provided the number of vertices, field widths, and labels per tuple are polynomial in $n$; our uses below have that property. Including the coloring search, the total number of such logical operations, treating lookup of a previously built table entry as one operation for now, is at most
$$
 \operatorname{poly}(n)\left(2^{g\log_2 K}+2^{(2g/K)(b+P_0)+(K-1)\lambda}\right).
 \tag{1}
$$
Each polynomial here and below has fixed degree. The bit cost of table access and the translation to TM2 are charged in Section 7.

### Balanced grouping when individual widths are bounded

Put $m=256h(K)^2v(K)$ and $G(K)=Km$. Suppose $g=G(K)$ and every unordered edge width $c_{uv}$ lies in $[0,W]$. Color by a uniform permutation of the vertices, with each group consisting of a consecutive block of m. For a specified pair of groups A,B, $Y=\sum_{u\in A,v\in B}c_{uv}$ has mean $m^2U/(g(g-1))$, since U counts all ordered pairs. Its excess over $U/K^2$ is at most $m^2W/g≤m^2W/(2h)$, where $g≥2h$.

For concentration expose the two group blocks as an ordered sample of $2m$ vertices drawn without replacement. At step j and any fixed earlier outcomes, two possible next vertices can be exchanged in each completion by transposing those vertices. This is a bijection of completions with their uniform measures. It changes no cross-edge sum when the two vertices both lie in the same group, and otherwise changes at most $2m$ terms, each by at most W. Thus the conditional mean of Y ranges over an interval of length at most $2mW$ as the next vertex varies. The Doob martingale increments have conditional mean zero and absolute value at most $2mW$. For a random increment Z with conditional mean zero in $[-c,c]$, convexity bounds the conditional expectation of $e^{tZ}$ by $\cosh(tc)≤e^{t^2c^2/2}$, the last inequality by comparing series coefficients. Multiply these bounds by repeated conditioning and minimize the exponential Markov bound in t. For $W>0$ this gives
$$
 \Pr\left[Y-\mathbb EY\ge\frac{m^2W}{2h}\right]
 \le \exp\left(-\frac{(m^2W/(2h))^2}{2(2m)(2mW)^2}\right)
 =e^{-m/(64h^2)}.
$$
If $W=0$ the width requirement is automatic. The union bound at $m=256h^2v$ shows that some balanced coloring meets $Y≤U/K^2+g^2W/(hK^2)$ for every pair. We find it by enumerating the same $K^g$ assignments, checking exactly m vertices per group and all inequalities by integer arithmetic. Set $\lambda'=\lfloor(hU+g^2W)/(hK^2)\rfloor$. The table conversion already proved above applies with this chosen width, since each group has at most $2g/K$ vertices. It preserves the value with the same cost (1).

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
### Separated projectors over the count ring

For row separation index the row matrix by $(x,y)$ and $(v,u)$, with the second row reordered. Then $[x=v][y=u]$ is the identity matrix $I$. Partition the 64 indices into eight blocks $h=p+q$. On block h the vector $u_h$ has the eight entries $\psi_h(p,q)\in\{1,-1\}$. On that block the row matrix of R is $u_hu_h^\top$; between different blocks it is zero. Hence $P_h=u_hu_h^\top/8$ is a projector over the count ring, since $u_h^\top u_h=8$ and 2 is a unit. Put $P=\sum_h P_h$ and $Q=I-P$. Within block h, enumerate coordinates by $i=0,\ldots,7$, with signs $u_i$. Writing $e_i$ for its coordinate vector, an exact separated representation of $Q_h=I_h-P_h$ is
$$
 Q_h=\sum_{i=1}^7(e_i-u_i u_0e_0)\left(e_i^\top-u_i u_h^\top/8\right).
$$
Indeed $w=Q_h z$ obeys $u_h^\top w=0$. Its coordinates $w_i$ for $i>0$ are the second factors evaluated at z, and $w_0=-u_0\sum_{i>0}u_i w_i$. This argument uses no division except powers of 2. Thus P uses one separated label per h and Q uses seven labels per h. From (2), in row coordinates
$$
 R+XC=(8-6X)P+2XQ.
$$
The same construction in column coordinates, indexed by $(x,u)$ and $(v,y)$, starts with C instead of R, giving $R+XC=(-6+8X)P+2Q$ there.

In the product of t blocks choose a mask of the blocks that use Q. If the mask has k such blocks, its scalar coefficient in the row representation of $A_j$ vanishes for $k>j$. Otherwise it is
$$
 2^k\binom{t-k}{j-k}8^{t-j}(-6)^{j-k}.
$$
In the column representation it vanishes for $k>t-j$, and otherwise is $2^k\binom{t-k}{j}8^j(-6)^{t-k-j}$. These formulas come from binomial expansion of the displayed linear functions, and the same scalar multiplies all separated entries with that mask. Each factor has a 3-bit h. The k Q factors carry one digit each from $0,\ldots,6$ identifying $i=1,\ldots,7$. For rows, pad with zero digits to j positions and encode these digits as a single base-seven number, using $\lceil\log_2(7^j)\rceil$ bits. Reject encodings of numbers $\ge 7^j$, nonzero padding, and masks with too many Q blocks. For columns use $t-j$ positions. This makes the representation exactly one term per valid encoding, including $j=0$ and $j=t$. Binary long division by 7 decodes the digits, and the width is the binary bit length of $7^j-1$ (zero for $j=0$). Combine the endpoint factors and multiply one endpoint by the scalar coefficient. All endpoint work is polynomial in t and n. Binomials can be evaluated by integer Pascal addition, and constant powers and divisions by 8 in the count ring are explicit.

In each orientation, also allow the separation of width $2\lambda$ transmitting the two full strings from one side and computing the coefficient directly. Multiply the t linear factors sequentially in a coefficient list of length $t+1$, costing $O((t+1)^2)$ ring operations. The narrower representations have widths
$$
 c_R(j),c_C(j)\le2\lambda,\qquad
 c_R(j)+c_C(j)\le (8+\log_2 7)t+2.
 \tag{4}
$$
We only need the commutative count ring with 2 invertible. For $t=0$ use the single coefficient 1 with width zero.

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
 &\le 2\binom G2 G\lambda+\binom G2^2((8+\log_2 7)\lceil\lambda/3\rceil+2)\\
 &\le G^3\lambda+qG^4\lambda+3G^4.
\end{aligned}
 \tag{6}
$$
The algorithm chooses the narrower total, with a fixed tie rule, using these explicit width formulas for the chosen coefficients. Row and column unary values and pair endpoint functions are evaluated directly as above, with previously stored clique tables providing the old vertex weights.

Use balanced grouping with $G=G(K)$, $g=G$, $W=G^2\lambda$ and incident bound $P_0=G^3\lambda$, and convert each selected network to a $(K,\lambda')$-clique. Writing $X=G^4\lambda$ and $X'=K^2\lambda'$, (6) and the integer choice of $\lambda'$ give
$$
 X'\le \left(q+\frac1G+\frac1{h(K)}\right)X+3G^4.
 \tag{7}
$$
This applies to every $\mathbf j$. The width $\lambda'$ can vary with the choice. At each recursive call, evaluate its own identity (5) with that call's width, so this variation does not affect correctness or require any common scale across branches. The conversion work per branch from (1) has a logical operation bound
$$
 \operatorname{poly}(n)\left(2^{G\log_2 K}+2^{2X/K+X'/K}\right).
 \tag{8}
$$
The balanced groups have exactly $G/K$ vertices. Both $b$ and $P_0$ are at most $G^3\lambda$; the contribution of the outgoing tuple is $(K-1)\lambda'\le X'/K$. Formula (8) already includes the old table lookups counted as logical operations. Enumeration of the branches uses binary counters for the rectangle indices, and all coefficients' endpoint functions are computed by the rules in Section 3 rather than by enumerating their full truth tables.

## 5. Uniform schedule and cost of the recursion

Define $K_0=8$, $G_d=G(K_d)=16384K_dv(K_d)^3$, and $K_{d+1}=G_d^2$. For $n\ge K_0^9$ choose the largest $\ell$ with $K_\ell^9\le n$, put $P=K_\ell$ and $H=G(P)^4$. The routine computes each next integer by fixed powers, bit-length tests for $v(K_d)$, and multiplication. For $2\le N$ of length below $K_0^9$ use trial division. We have $v(P)^3=O(P)$, so $G(P)=O(P^2)$ and $G_{top}(P)=O(P^{21/10})$, and
$$
 P^9\le n<K_{\ell+1}^9=O(P^{36}),\qquad K_d\ge8\,2^d.
 \tag{9}
$$
The first failing parameter has polynomial size in $n$, and all parameter selection is polynomial time in $n$. For the sharper depth law, put $x_d=\log_2 K_d$. We have $x_{d+1}=2x_d+28+6\log_2 v(K_d)=2x_d+O(1+\log_2 x_d)$ with a nonnegative added term. In particular $x_d\ge 2^d x_0$. Also $x_{d+1}\le Bx_d$ for some fixed $B$, since $x_d\ge x_0>0$. Then $\log_2 x_d=O(d+1)$, so the series of added terms divided by $2^{d+1}$ converges. Dividing the recurrence by $2^{d+1}$ and summing gives $x_d=O(2^d)$, hence $x_d=\Theta(2^d)$. Applying both threshold inequalities in (9) to these $x_d$ bounds gives
$$
 \ell=\log_2 L(n)+O(1),\qquad
 q^\ell=O(L(n)^{-\gamma}).
 \tag{10}
$$

Use $g=G_{top}(P)$ clusters for the multiplication network in Section 1, then use Section 2 with $K=P$. The cluster bounds give $b,P_0=O(n/g+n^{3/4})$, $U=O(n)$, and $gP_0=O(n+g n^{3/4})=O(n)$ since $g=O(n^{7/30})$. Thus the top clique has $X_\ell=P^2\lambda_\ell=O(n)$. Its construction has logical cost, from (1),
$$
 2^{O\bigl(\log(n+2)+g\log(P+2)+(n+g n^{3/4})/P\bigr)}.
 \tag{11}
$$
Here $(n+g n^{3/4})/P=O(n/P)$. Equation (9) gives $n/P=O(n^{1-1/36})$, strictly smaller than $n/L(n)^\gamma$ by a vanishing ratio as $n\to\infty$.

Recursively use (5) through (8) at levels $\ell-1,\dots,0$; a level $d$ reduces a $K_{d+1}$-clique to $K_d$-cliques. When the clique has $K_0$ vertices, enumerate the common label of every unordered pair outright and sum the product of the table entries. This costs $2^{O(\log(n+2)+X_0)}$ logical operations. Correctness of the recursion follows by induction from (5), preservation of the value in each grouping, and the definition of the base computation. The same recursion and all its index bounds are computed afresh for each input and prefix.

To bound the widths along every branch, put $r=23/24$, and set $s_d=q+1/G_d+1/h(K_d)$. We have $s_d≤q+1/131072+1/32<r$ since $K_d≥8$, $G_d≥16384K_d$ and $h(K_d)≥32$. The sequence $1/G_d$ is summable because $G_d≥16384K_d≥131072·2^d$. Also $1/h(K_d)\le 1/(8x_d)$ and $x_d\ge2^d x_0$, so those corrections too are summable. For any interval of $j$ heights,
$$
 \prod s_d \le q^j \exp\!\left(\frac1q\sum_{d\ge0}(1/G_d+1/h(K_d))\right)=C_1 q^j
$$
with $C_1$ fixed. From (7) we have $X_d\le s_dX_{d+1}+3H$. Unrolling the recurrence, use this constant for the term from $X_\ell$ and a geometric sum with ratio $r<1$ for the additive terms. Thus uniformly over choices
$$
 X_d=O(n q^{\ell-d}+H) \qquad (0\le d\le \ell).
 \tag{12}
$$
In particular all widths are $O(n)$ because $H=O(n^{22/45})$ since $G(P)=O(P^{11/10})$. Also, for every internal level $d<\ell$,
$$
 \frac{X_{d+1}+X_d}{K_d}
 =O\!\left(\frac{n q^{\ell-d-1}}{K_d}+H\right)
 =O(n q^\ell+H).
 \tag{13}
$$
The last step uses $q^{-d-1}/K_d\le (8q)^{-1}(2q)^{-d}$ and $2q>1$.

The number of branches at an internal vertex is $(t+1)^{\binom{G_d}{2}^2}$, which is at most $2^{O(H\log(n+2))}$ by (12) and $t=\lceil\lambda/3\rceil$. There are at most $\ell+1$ levels of calls. A traversal may process every branch separately, with no assumption of shared computation between branches. Formula (8) bounds the per-branch conversion time, and $G_d\log K_d=O(H\log(n+2))$. Formula (13) and the base enumeration bound give a total number of logical operations for one query of
$$
 2^{O\bigl(\log(n+2)+n/P+n q^\ell+(\ell+1)H\log(n+2)\bigr)}.
 \tag{14}
$$
This estimate adds the top work (11) and bounds the work over all tree edges and calls by the maximum per-branch or base cost times the bound on the number of visits. All local state vectors have polynomial length in $n$: each network has polynomially many vertices, each setting or label tuple has polynomially many bits, and at each depth we store polynomially many bits for counters and reconstructed indices in addition to the explicit tables. The branch count has a polynomial-length binary representation by the same estimates. In (14), $(\ell+1)H\log(n+2)=O(n^{22/45}(\log(n+2))^2)$ by (9) and (10). This and every sublinear power of $n$ are $o(n/L(n)^\gamma)$. Together with (10) and (11), the cost is $2^{O(n/L(n)^\gamma)}$ logical operations. At most $n$ prefix queries are made, which is absorbed in the same bound.

## 6. Explicit exponent bound

Each field has at most $2J$ bits for large n. The three transforms have $3J$ internal links and the pointwise gates use $3J$ external links. Inverse outputs contribute J links to the carry gates, and only $O(\sqrt J)$ carry links cross block boundaries. The ordered total $U≤2(7J+O(\sqrt J))2J=56n+o(n)$. For each transform or pointwise collection the uniform incident-field bound times its cardinality is precisely its total incidence bound with fields counted at length $2J$. For the carry gates the product of maximum field count and number of gates is $J+O(\sqrt J)$, using the block division. Thus adding one rounding gate per collection in the cyclic grouping gives
$$
 gP_0≤2(7J+O(\sqrt J))2J+O(gJ^{3/2})=56n+o(n),
$$
since $g=O(n^{7/30})$. The top normalized width satisfies $X_\ell≤U+gP_0/h(P)<57n$ eventually because $P\to\infty$ and $h(P)\to\infty$.

The product correction is at most $9/8$. We have $q>9/10$ from $7^5>2^{14}$, $G_d≥131072·2^d$ and $x_d≥3·2^d$. Hence the sums for $1/G_d$ and $1/h(K_d)$ are at most $1/65536$ and $1/12$, and their total divided by q is below $1/10$. Thus the exponential factor is below $10/9<9/8$ by $e^x≤1/(1-x)$. The additive geometric sum is at most $72H$. Therefore every branch obeys
$$
 X_d≤65n q^{\ell-d}+72H.
$$
Here $x_0=3$ and $x_1=46$. For $d≥1$ the same recurrence gives $x_{d+1}≤14x_d$ and $\log_2 v(K_d)≤6+4(d-1)$. Therefore dividing the expansion by $2^d$ yields $x_d≤67·2^d$: the first increment is $40/2$, and the remaining sum is at most $\sum_{i≥1}(64+24(i-1))/2^{i+1}=44$. Consequently $L(n)<1210·2^\ell$. As $q>.9$ and $.9^{13}>1/4$, $γ<2/13$ and $3^{13}>1210^2$, $q^\ell≤3/L(n)^γ$.

At the base the actual label enumeration uses at most $\binom{8}{2}\lambda_0=7X_0/16≤86n/L(n)^γ+32H$ exponent bits. At an internal conversion, using $K_d≥8·2^d$, $q>1/2$ and $q<1$,
$$
 (2X_{d+1}+X_d)/K_d
 ≤27n q^\ell+216H
 ≤81n/L(n)^γ+216H .
$$
For the first inequality the homogeneous coefficient is $65(2/q+1)q^{-d}/K_d≤65(2/q+1)/8<27$. All other exponent terms in Section 5, including top setup, layout, coloring factors, log number of branches and polynomial work, are $o(n/L(n)^γ)$, with fixed constants. The sum of costs over the recursion and up to n prefix queries is therefore at most $S=2^{88n/L(n)^γ}$ logical operations eventually.

## 7. Bit costs and Mathlib TM2

The logical operations used in the estimates have uniform implementations. Integers, residues, counters and strings are binary. At the two moduli, keep each residue canonical after each ring operation. Shift-and-add multiplication and binary long division use polynomially many bit operations in the bit lengths. Repeated squaring uses one such multiplication and reduction per bounded number of input exponent bits. All digit extraction, setting enumeration, width tests, and index computations consist of these operations, comparisons, or scanning and copying polynomial-length strings. The ring $\mathcal R$ has $O(n)$-bit residues and $\mathcal S$ has $O(J)$-bit residues. The polynomial bit-length guarantees also hold for table keys, which contain a table identifier, vertex number, and the tuple of label strings. Use an increasing binary identifier for each constructed table, at most the number of logical operations plus one, so its length is $O(n+1)$ by (14). The current recursion and its return information are a list of binary records.

Use a fixed number of work tapes and keep the complete clique tables at active recursion depths in stack order, with delimiter marks. Each record key consists of the vertex and its specified label tuple, and each completed clique has its records sorted by key. The program can scan only the top clique by moving between its two delimiters. At a step that builds a child, its parent remains the top clique until the child is complete. Append the completed child and recur. Upon return, discard the child's segment by scanning back to its delimiter. No table of an earlier ancestor needs to be scanned to locate a key in the current parent. Numerical recursion frames and running sums use a separate work tape with a stack of binary records.

Within one fixed rectangle branch, the formula for each child table entry is a sum over settings and internal labels. For each summand, enumerate its description and compute all factors other than the parent table weights directly. Every parent table key needed in that summand is determined by these settings and labels, independent of the values read. In a tape pass emit a base-factor record for the summand and separately emit all its parent requests, tagged by the child output key and an integer summand counter. The number of these records per summand is polynomial in n. Sort the requests by parent key and merge with the sorted parent tape, copying the parent value onto each request. Sort the resulting records together with the base-factor records by child output key and summand counter. For each summand multiply all its factors, and for each output key add the resulting products in the count ring. This yields the exact child table, sorted by its output key. A padding-forbidden entry outputs zero, and a summand with no parent lookup is represented by its base-factor record. Base enumeration uses the same procedure with one scalar output key, and the top construction uses direct enumeration without parent requests.

For completeness, to sort r polynomial-length records, a fixed collection of tapes supports bottom-up merge passes. Split each current stream into alternating runs of the current length on two tapes. Merge corresponding runs by comparing the current keys, writing sequentially to the output scratch tape. Double the indicated run length until all records form one run. Delimiters and binary counters let each pass compare and copy a record with a fixed polynomial in n cost, since all relevant counters have polynomial bit length. There are $O(\log(r+2))=O(n+1)$ passes by the abstract operation bound. Thus sorting, merging and accumulating use $\operatorname{poly}(n)(r+1)$ tape steps. In every branch, enumerating the summands and requests takes at most a fixed polynomial multiple of the logical work from Section 5. The additional scan of the parent uses at most $\operatorname{poly}(n)2^{X_{d+1}/K_{d+1}}$ steps because each parent's table exponent is $(K_{d+1}-1)\lambda_{d+1}$. This is bounded by the per-branch exponent in (8), since $K_{d+1}≥K_d$ and $2X_{d+1}+X_d≥X_{d+1}$. At the base, an old table's label width is at most the number of label bits enumerated across all edges. Appending and removing a table are charged to the size of its own construction. The prefix loop and the depth-first running sums can be processed sequentially with fixed work tapes. These bounds therefore give total tape time $O(\operatorname{poly}(n)S)$, with S as bounded in Section 6.

To translate to the exact Mathlib stack machine, for each work tape use two stacks with that tape's finite alphabet, containing the symbols to the left and the symbols at and to the right of the head, nearest first. A missing symbol is the tape blank. Writing changes the top of the right stack after accounting for an empty stack. Moving right transfers the written symbol from the right side to the left. Moving left transfers the nearest left symbol (or blank) to the right on top of the written symbol. Thus each tape transition is simulated by a fixed bounded number of push, pop, and peek instructions for each tape, with finite-state branches depending only on the exposed symbols. In Mathlib TM2 each such finite sequence is a finite statement ending in goto or halt. Encode the finite tape control and bounded temporary symbols by a finite state and use one finite collection of labels for the tape instruction blocks. This constructs a FinTM2 with finitely many stacks and labels and finite alphabets throughout. The simulation condition follows by induction on tape transitions using the two-stack representation. All stack instructions access only the top of a stack.

Use a separate Boolean input stack and a Boolean output stack. Mathlib's encodeNat gives the least significant bit first, with the empty list for zero and with no zero bits beyond the most significant 1. Read the input stack by popping into the work-tape representation, preserving that order and counting $n$. Translate the fixed-width factor answer to the canonical list by removing the leading zeroes in numeric order, and push the remaining bits from most to least significant to get the prescribed list in the output stack. Empty the input and all work stacks by popping, leave the output stack as constructed, and use load to set the internal state to its initial value before halt. This gives exactly Mathlib's haltList configuration, including the internal state and other stacks. Reading, formatting, output and cleanup cost at most the time and storage bounds just proved. The terminal label is none. With the identity equivalences at the Boolean input and output alphabets, the simulation and the correctness argument show the required TM2ComputableInTime property. One may choose its time function to be the maximum actual number of steps over the finite set of canonically encoded inputs of each length, using zero for a length with no such inputs. The batched tape bound and the fixed TM2 simulation factor give at most $2^{90n/L(n)^\gamma}$ steps eventually. The finite exceptional lengths fit one outer constant. This time bound is for minFac, with the exceptional inputs handled as in Section 1.

## 8. Strict class comparison

Accepted Level 4 b484c84a-189b-4577-beac-e56b7bcb17b5 has exact bound $O(2^{105n/L(n)^\gamma})$ with the same $L(n)=\log_2(n+2)$, $q=(8+\log_2 7)/12$ and $\gamma=\log_2(1/q)$. The new coefficient 90 is smaller. Every function f in the new class belongs to the old one. For the single function $g(n)=2^{105n/L(n)^\gamma}$ permitted by the old class, their fixed outer constants A give
$$
 f(n)/g(n)\le A2^{-15n/L(n)^\gamma}\to0 .
$$
This is a strict improvement at Level 5.
