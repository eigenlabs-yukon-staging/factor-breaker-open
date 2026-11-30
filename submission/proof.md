# Deterministic factoring with polynomial-packed batched contraction

Let $L(n)=\log_2(n+2)$, with $n$ the input length under Computability.encodeNat. We show that a single deterministic finite-alphabet Mathlib TM2 computes Nat.minFac on every natural input in time $O(2^{10.345 n/\sqrt{L(n)}})$. The encodings are both Computability.encodeNat. Here the exponent coefficient is the fixed decimal $10.345$, and the leading multiplicative constant is unrestricted. All logs have base 2 except the natural logarithm $\ln$.

Shunia (Hexagon 2610.00711v1) obtains the square-root-log rate from a Fourier reduction and the contraction in Appendix D of OpenAI’s October 25, 2026 ETH manuscript.

## 1. From a divisor-prefix query to a small-interaction network

For $N\ge2$ of length $n$, use $n$-bit fixed-width words for potential divisors, and at each prefix decide whether a divisor greater than 1 matches. Follow a 0 choice if it has an extension, otherwise 1. This finds the least divisor greater than 1, because these words are in numeric order and $N$ gives an initial witness. That divisor is prime, since every proper factor greater than 1 of a composite divisor would also divide $N$. Return 2 and 1 for inputs 0 and 1.

We use a weighted count to decide a prefix. Let $S_N$ be the set of eligible divisors for the prefix. With $h=\max(1,\lfloor\log_2(n)/2\rfloor)$, we have
$$
|S_N|\le K=2^{\lceil n/h\rceil+2^h\lceil\log_2(n+1)\rceil},
\qquad \log_2 K=O(n/\log(n+2)).
$$
Indeed each prime below $2^h$ gives at most $n+1$ exponent choices. For the other primes the sum of exponents is at most $n/h$, and every exponent $b$ contributes at most $2^b$ choices. A nonzero difference of two distinct elements has fewer than $n+1$ prime divisors, all at least 2. Thus at most $nK^2$ primes have a collision on $S_N$.

Enumerate $nK^2+1$ primes by trial division. For $m\ge2$, $4^m/(2m+1)\le\binom{2m}m\le(2m)^{\pi(2m)}$: the central coefficient is maximal and its exponent of prime $p$ is a sum of terms $\lfloor2m/p^j\rfloor-2\lfloor m/p^j\rfloor\in\{0,1\}$. Thus $\pi(2m)=\Omega(m/\log m)$. A cutoff quadratic in the requested count suffices eventually, so the maximum prime and enumeration time are $2^{O(n/\log(n+2))}$.

For prime $\ell$, sum $Z^d$ over $d\in S_N$ in $R_\ell=\mathbb F_2[Z]/(Z^\ell-1)$. For a nonempty set the collision-free prime gives distinct basis monomials, hence a nonzero sum. The exponent splits into local digit contributions. Each valid tensor entry is its weight in $R_\ell$, each failure gives zero, and ring operations take polynomial time in $\ell$.

Use the at most $n^2$ slices of positive operand lengths $i,j$ with $i\ge2$ and $i+j\le n+1$, since $2^{i+j-2}\le xy=N<2^n$. Enforce lengths and prefix locally and sum the slices in $R_\ell$.

Let $J\ge4$ be the least power of two with $J\lfloor L(n)\rfloor^2\ge n$. Write $J=A_1A_2$ for near-equal powers of two, $A_1\ge A_2$. Put $b=\lceil(n+1)/(J-1)\rceil$, $B=2^b$. Pad both base-$B$ arrays to $J$. The unpadded lengths sum to at most $\lceil(i+j)/b\rceil+1\le J$, so cyclic and ordinary convolution coincide. Put $\omega=e^{2\pi\mathbf i/J}$. The geometric sum gives inverse transform with $\omega^{-1}$ and normalization $1/J$ and sends pointwise products to cyclic convolution. The integer coefficients lie in $[0,J(B-1)^2]$.

Use signed grids $t=2^{-p}$, $p=b+20\log_2 J+20$, and $\eta=2^{-10\log_2 J-10}$. Compute dyadics $W_e$ approximating $\omega^e$ within $t^2$. Use $32p+100$ terms of the arctangent series in Machin's formula $\pi/4=4\arctan(1/5)-\arctan(1/239)$ (by tangent addition), and the same Taylor degree for sine and cosine. The arctangent error after $m$ terms is at most $|x|^{2m+1}$ by geometric-series integration. For angles bounded by 8, Taylor tails are bounded via $8^j/j!$, at most $2^{48}$ at $j=16$ and then decreasing by at least a factor two per step. The angle and Taylor errors are below $2^{-2p-18}$ after derivative propagation. Round each component to mesh $2^{-2p-10}$. These rational calculations have polynomial bit cost.

Write a digit index as $r+A_1s_0$ and a transformed index as $k=u+A_2v$, for $r,v\in[0,A_1)$ and $u,s_0\in[0,A_2)$. Then
$$
 \omega^{(r+A_1s_0)(u+A_2v)}
   =\omega^{A_1s_0u}\omega^{r(u+A_2v)}.
$$
For each operand a first gate for each $r$ represents the partial transform values
$$
 F_{r,u}=\sum_{s_0=0}^{A_2-1} d_{r+A_1s_0}\omega^{A_1s_0u}.
$$
Conjugation identifies $F_{r,-u\bmod A_2}$ with $\overline{F_{r,u}}$. Use a middle gate for each orbit, indexed by its smaller representative. Compute $F$ using $W_e$ and round each retained component down to grid $t$, using fixed signed encodings and unique zero. Retain only the real part for a singleton, and recover an absent partner by conjugation. The error is at most $JBt^2+2t<3t$ and magnitude at most $JB+1$, requiring $2b+O(\log J)$ bits per real field.

A first gate inverts its partial transform using the dyadics, normalization $1/A_2$ and real nearest-integer rounding with fixed ties. On canonical fields the error is at most $6t+JBt^2<1/4$. Check digit range, lengths, leading bits, prefix and padding, then re-encode and compare all fields. This enforces canonical image membership with unique digits. The first operand contributes $Z^{v_r\bmod\ell}$ for the local base-weighted digit value $v_r$ and the second contributes 1.

For its representative $u$, the middle gate computes all full transform values at $k=u+A_2v$ for both operands by summing the partial values multiplied by $W_{rk}$ over $r$. Each true full transform has magnitude at most $JB$, and each approximation has error at most $J(6t+JBt^2)\le7Jt$, with magnitude at most $2JB$. Products of approximations have error at most $21J^2Bt$. Let $P(k)$ be the exact product of the two full transforms. For each $r$, the middle gate then uses these products to approximate the inverse partial value
$$
 G_{r,u}=\sum_{v=0}^{A_1-1} P(u+A_2v)\omega^{-r(u+A_2v)} .
$$
The pointwise products of the true transforms obey $P(-k)=\overline{P(k)}$. Negation of $k$ permutes the summation indices for the opposite orbit, giving $G_{r,-u\bmod A_2}=\overline{G_{r,u}}$, and $G_{r,u}$ is real on singleton orbits. Using $W_e$ in the inverse factors, the unrounded error is at most
$J(42J^2Bt+J^2B^2t^2)\le43J^3Bt<\eta$.
Round each transmitted component down to grid $\eta$, retaining only a real part at a singleton, and require the outgoing fields to equal these deterministic results. The error is then at most $3\eta$. The true magnitude is at most $J^3B^2$, so $2b+O(\log J)$ bits per transmitted real field suffice. All approximations within a gate can be added and multiplied at their exact dyadic scales until the specified final rounding.

At $r$, reconstruct conjugate partners and round the real part of $(1/J)\sum_u G_{r,u}\omega^{-A_1s_0u}$ evaluated using the dyadics and $W_e$. Error is at most $6\eta+J^3B^2t^2<1/4$, so the result is the exact coefficient at $r+A_1s_0$.

Let $F_0$ be the largest power of two at most $\lfloor L(n)\rfloor$, capped at $A_1$. Merge consecutive residue classes $r$ in blocks of $F_0$ final gates. Each merged gate computes coefficients in its disjoint digit intervals of length $F_0$. Within each interval divide $c_j+\mathrm{coeff}_j$ by $B$, pass the quotient as carry and require the remainder to equal digit $j$ of $N$. Compare the carry at each interval boundary and hardwire $c_0=c_J=0$. Since $B+(B-1)^2<B^2$, induction gives $c_j<JB$, needing $b+\log_2 J$ bits. Summing the checks weighted by $B^j$ telescopes to $xy=N$. Given operands the transform fields and carries are unique. Conversely valid fields decode uniquely to operands satisfying the slice and product.

Put first and final gates on one side and middle gates on the other. Subdivide each carry bit with one equality vertex on the other side. For sufficiently large $n$, $F_0<A_1$ and consecutive intervals belong to different final gates; use trial division for the finite exceptions. Counting real fields, for each $r$ there are exactly $A_2$ first values per operand and exactly $A_2$ inverse partial values, because a two-element orbit uses two real fields and a singleton one. Thus the three sets of transform fields use $3J(2b+O(\log J))$ bit edges. Including carries, the graph has
$$
 3J(2b+O(\log J))+2(J/F_0-1)(b+\log_2 J)\le6n+o(n)
$$
bit edges since $J=\Theta(n/\log^2(n+2))$, $Jb\le n+O(n/J+J)$ and $F_0\to\infty$. A first or final gate before merging has at most $O(A_2(b+\log J))$ incident bits and a middle gate $O(A_1(b+\log J))$, at most two real fields per original pair. After merging and adding degree-two carry vertices, degree is $O(F_0(A_1+A_2)(b+\log J))=O(\sqrt n\log^2(n+2))$ and pair multiplicity $O(F_0(b+\log J)+2)=O(\log^3(n+2))$. Construction and entry evaluation cost polynomial bit time in $n,\ell$.

## 2. Contraction goal and choice of parameters

We contract a bipartite graph with at most $Cs$ bit edges, maximum degree at most $\Delta=\lceil s^{5001/10000}\rceil$, a depth-dependent parallel-edge multiplicity bound given below, and polynomially many vertices, for $s=n+2$ in this application and a fixed $C$. Use $\Lambda=\lceil\log_2 s\rceil$ and $e=4\Lambda$. As coefficient field inside the ring use $\mathbb F_{2^e}$, constructed by enumerating degree-$e$ monic binary polynomials and testing divisibility by every monic polynomial through degree $\lfloor e/2\rfloor$. This costs polynomial time in $s$. To see existence, the distinct roots of $X^{2^e}-X$ form a field with $2^e$ elements by closure under addition, multiplication and nonzero inversion. Elements generating a proper subfield have degree $d\mid e$ with $d\le e/2$ and satisfy $X^{2^d}-X=0$. The sum of these root counts for $1\le d\le e/2$ is below $2^e$, so an element of degree $e$ exists.

Set $k=\mathbb F_{2^e}[Z]/(Z^\ell-1)\supset R_\ell$, $O=k[[\tau]]$, $O_p=O/(\tau^p)$. Formal identities may use $k((\tau))$. Divide only by scalar series: remove their known valuation and invert the remaining unit coefficient by coefficient by forcing its product to 1. Distinct $\mathbb F_{2^e}$ nodes have unit differences, allowing Lagrange interpolation in $O_p$. Coefficient arrays in $Z,\tau$ and the field basis give polynomial bit cost in $s,\ell$ for all polynomial precisions used below.

A call has a graph and target precision $p$. Each tensor is stored as an entry recipe tagged with its creation precision. Evaluate entries there and lift as the unique polynomial representative below that precision, then reduce at the requested precision. Precisions increase along descent, so these are also the prescribed coordinate lifts at each call.

Let $H=\lceil s/\lfloor\Lambda^{11/20}\rfloor\rceil$ and $v=\lceil\Lambda^{1/4}\rceil$, computed by integer power comparisons. Directly sum when $M\le H$. Use $r=6$ at the root, 4 at depth one and 12 later. Set $\eta_0=.1872,\eta_1=.1910$, and $\eta_d=.065(2/5)^{d-2}$ at $d\ge2$. Put $u_d=\lfloor\eta_d\Lambda\rfloor$, $a_d=\sum_{k\le d}(u_k+v)$, $a_{-1}=0$. At depth $d$ use $u=u_d$, $a=a_d$, $B=2^a$, $\kappa=r^u$, $D_0=\kappa^2$. Label only slot bits $0$ through $u-1$, since only those valuation indices are used. Other slot bits are free copies. The shrink guard $(1001/1000)(2/r)$ gives active depth at most $(11/20)\log\Lambda/\log(6000/1001)+O(1)$, since the tail shrink is at most $1001/6000$. As $(6000/1001)^{10}>(5/2)^{11}$, $u\ge\sqrt\Lambda$ eventually uniformly, with total reserve $o(\Lambda)$.

Let $A_d=\sum_{k\le d}\eta_k$ and $A_\infty=.1872+.1910+.065/.6<.486$. Thus $B\le s^{.487}$ eventually. Take $\xi_6=.167,\xi_4=.251,\xi_{12}=.09$. The pair bound is $\lceil s^{.001}\rceil$ at the root. At later depths use its maximum with $2^{a_{d-1}-u_{d-1}+\lfloor\xi_{r_{d-1}}u_{d-1}\rfloor}$, proved by the child construction. Use $\log 6<2.585,\log12<3.585$ by integer powers. The degree error exponent is at most $.5001+\max(2.585(.1872),2(.1910),3.585(.065))<.985$. The pair error exponents at the first three depths are at most $5.17(.1872)+.001$, $4(.1910)+.167(.1872)$ and $7.17(.065)+.1872+.251(.1910)$. Subsequently use $3.585(.065)+A_\infty$. All are below $.970$. Thus both packing errors are $o(M)$ including polylog factors when $M>H$.

Section 3 bounds the rounding excess by $B(r^2/2)^u2^{\xi_r u}$. Leading exponents at the first three depths are at most $5.337(.1872)$, $.1872+4.251(.1910)$ and $.1872+.1910+7.26(.065)$. Later use $A_\infty+6.26(.065)(2/5)$. All are below $.9995$. Test degree, pair multiplicity, $u\ge2$, $2B\le\Delta$, $MB^2+1\le2^e$ and the padding guards, using direct summation on finite exceptions.

## 3. Packing the edges by vertex labels and slot numbers

Label vertices by $\{0,\ldots,r-1\}^u$, with $\kappa=r^u$ possible labels. We bound the load of every ordered pair of endpoint labels by choosing the two sides' labels in sequence.

We first give a weighted labeling lemma. For a finite set of items, consider $L_0\ge1$ constraints. Each names a subset of labels and weights $c_j$ on all items $j$, with $0\le c_j\le B_\ast$ integral and $B_\ast\ge1$. Each constraint can have its own $B_\ast$. We want to upper bound the sum $X$ of weights of items assigned its named label subset. Under independent uniform labels its mean is $\mu=\pi\sum_j c_j$, where $\pi$ is the fraction of labels in its subset. For a rational $0<\varepsilon\le1$, put $\lambda=\lceil\log_2(L_0+2)\rceil$ and in this constraint set
$$
 z=1+\frac{\varepsilon}{4B_\ast},\qquad
 h_\ast=\left\lfloor(1+\varepsilon)\mu+
                     64 B_\ast \lambda/\varepsilon\right\rfloor.
$$
Use the sum over constraints of $\mathbb E[z^{X-h_\ast}\mid\text{assigned labels}]$ as potential. By convexity, $z^{c_j}-1\le(c_j/B_\ast)(z^{B_\ast}-1)$. For $v_\ast=B_\ast\ln z\le\varepsilon/4$, use $e^{v_\ast}-1\le v_\ast+v_\ast^2$, which follows from the exponential series for $0\le v_\ast\le1$ and $\sum_{j\ge2}1/j!\le1$. The initial logarithm of the constraint's term is at most
$$
 -h_\ast\ln z+\frac{\mu}{B_\ast}(z^{B_\ast}-1)
 \le \big((1+\varepsilon/4)\mu-h_\ast\big)\ln z
 <-7\lambda,
$$
where the last bound uses $\ln z\ge\varepsilon/(8B_\ast)$ and the floor error at most 1. The whole initial potential is below 1. A conditional term is $z^{-h_\ast}$ times the product of $1+(z^{c_j}-1)\Pr(j\text{ gets a label in the named subset})$ over items, since the unassigned items are independent. The probabilities are $0,1,\pi$, and the expected factors are exact rationals. Enumerate each next label and choose one minimizing the potential, which by averaging does not increase. At the end $X>h_\ast$ in any constraint would make its term exceed 1. All counts, weights and exponents in the application are polynomial in $s$, and rational multiplication and comparison have polynomial bit costs, including the lengths of products across the polynomially many constraints.

First label the left vertices with $\varepsilon=1/\Lambda$. For each label $\alpha$, constrain the total degree $M_\alpha$ of left vertices with that label using the degree weights, bounded by $\Delta$. For each right vertex $b$ and each $\alpha$, constrain its edge count $d_{b,\alpha}$ into left vertices with that label, using the pairwise parallel-edge multiplicities bounded by $W_{\max}$. All constraint-count logs are $O(\Lambda)$. The lemma gives
$$
 M_\alpha\le(1+\varepsilon)M/\kappa+O(\Delta\Lambda^2),\qquad
 d_{b,\alpha}\le(1+\varepsilon)\deg(b)/\kappa+O(W_{\max}\Lambda^2).
$$
Next label right vertices, using the now fixed integer weights $d_{b,\alpha}$ for every ordered pair $(\alpha,\beta)$ with named label $\beta$. Their sum over $b$ is $M_\alpha$, and their maximum is $O(\Delta/\kappa+W_{\max}\Lambda^2)$. The same lemma gives the pair load
$$
 X_{\alpha,\beta}\le (1+\varepsilon)^2 M/\kappa^2
        +O(\Delta\Lambda^2/\kappa+W_{\max}\Lambda^4)
 \le (1+o(1))M/\kappa^2 .
$$
The last error is uniform. Let $J_0$ be the maximum ordered class load, so $J_0\le(1+o(1))M/D_0$. The unordered descriptor of a class has $h$ equal coordinates. Under the uniform count of ordered classes, $h$ is binomial with parameters $u,1/r$. The fraction with $h>\xi_r u$ is at most $[z^{-\xi_r}(1+(z-1)/r)]^u$. Use $z=1001/1000$ at $r=4,6$ and $21/20$ at $r=12$; the brackets are strictly below 1 since $(6001/6000)^{1000}<(1001/1000)^{167}$ and $(4001/4000)^{1000}<(1001/1000)^{251}$ and $(241/240)^{100}<(21/20)^9$. Since $u\ge\sqrt\Lambda$ and each class has at most $J_0$ edges, there are $O(M\exp(-c\sqrt\Lambda))$ edges in those descriptors for a fixed $c>0$.

Enumerate assignments to these edges, fixing their bits at both endpoint tensors and deleting them before deformation. Sum the results. This partitions the exact contraction, preserving creation precision by inserting fixed port bits into each original entry recipe. This uses polynomial work and storage per trial beyond its contraction. Keep the original $M$ as the size parameter in this call. Each trial retains $M-o(M)$ real edges.

Pack only descriptors with $h\le\xi_r u$. Such a descriptor has $2^{u-h}$ orientations. Pad its ordered classes to $J_0$ rounded up to a multiple of $2^{a-u+h}$, the number of slots per orientation in a packet. The active unequal-coordinate bits specify orientations, with 0 placing the smaller label on the row side. Equal and inactive bits are free copies. Use each real edge's slot at both ports. The number of retained descriptors is at most
$$
 2^{\xi_r u}\bigl(r(r-1)/2+r/2\bigr)^u
 =2^{\xi_r u}(r^2/2)^u.
$$
Indeed weighting each equal coordinate by $1/2$ gives a sum of $(r^2/2)^u$ over all descriptors, and each retained descriptor has weight at least $2^{-\xi_r u}$. The rounding excess is below $B$ times this bound. The base slots contribute at most $D_0J_0$ total, and at most $D_0J_0/r$ per active coordinate and symbol on each side. It follows that $PB=(1+o(1))M$, and each symbol count is at most $(1+o(1))M/r$. Check $PB\le(1001/1000)M$ and each per-symbol count at most $(1001/1000)M/r$. If they fail, directly sum the residual graph. The strict margins imply these exceptions only for finitely many root sizes.

## 4. Deforming the wire equalities

Fix $\beta=65536$. For the current slot width $a$, put $b_i=\beta^{a-i}$ for $0\le i\le a$, $\sigma_0=0$ and $\sigma_{i+1}=\sigma_i+b_i$. Encode the binary digits $x_j$ of a slot as $\bar x=\sum_j x_j\tau^{\sigma_j}$. Set $S=\{\bar x:0\le x<2B\}$, $S_0=\{\bar x:0\le x<B\}$ and $\alpha=\tau^{\sigma_{a+1}}$. The least nonzero bit $i$ of a grid point is its valuation index, with actual valuation $\sigma_i$. The exponents are polynomial in $s$ since $a=O(\Lambda)$ and $\beta$ is fixed. Let $C(T)=\prod_{q\in S_0}(T-q)$ and set
$$
 W_{xy}(T)=\frac{C(T)}{C'(0)(T-\bar y+\bar x)}. \tag{18}
$$
The denominator's linear factor cancels since $S_0$ is additive, and $W(0)$ is the identity. For $t\in S$ there is a unique $q\in S_0$ with matching lower $a$ bits. For all $k\ne q$ in $S_0$, the valuations of $t-k$ are those of the nonzero grid points, by translation. Each such valuation is below $\sigma_a$. In $C(t+\alpha z)$ their powers cancel $v_\tau C'(0)$, and the factor for $q$ is divisible by $\tau^{\sigma_a}$. Omitting that factor still covers the powers in $C'(0)$; omitting any other loses less than $\sigma_a$. Thus $K=C(t+\alpha z)/C'(0)$ is divisible by $\tau^{\sigma_a}$ coefficientwise, and every local $W$ entry is integral. Scalar identities and divisions can be computed in $\mathbb F_{2^e}(\tau)$ or at sufficient finite precision.

Take independent bits $X,Y$ at the real column and row ports. The products $A(Y),B_1(X)$ of the tensor-entry lifts come from the two bipartite sides. For every packet, denote the selected rows and columns by $Y_P,X_P$ (those with bit one). Define
$$
 F(T)=\sum_{X,Y} A(Y)B_1(X)\prod_{\text{packets }P}
                       \det W[Y_P,X_P](T). \tag{19}
$$
A determinant of mismatched sizes is defined to be zero. An empty determinant is 1. At zero, the determinant of a minor of the identity is precisely the test that the selected subsets agree, so $F(0)$ gives the contraction. Local expansions are integral by the entrywise integrality.

For row and column subsets of the same size $j$, the degree of a packet determinant is at most $j(B-j)$, which is at most $B^2/4$. To see this, first use distinct indeterminates $u_r,v_c$. Multiply the determinant of $1/(u_r+v_c)$ by $\prod_{r,c}(u_r+v_c)$. The result is a polynomial of total degree at most $j^2-j$. It vanishes whenever two row indeterminates or two column indeterminates agree, so it is divisible by both Vandermonde products, whose combined degree is $j^2-j$. Their quotient is therefore a scalar. This argument works over the scalar field of characteristic two, where differences still give distinct prime factors in the polynomial ring. Now specialize $u_r=T+\bar x_r,v_c=\bar y_c$; the Vandermonde products are independent of $T$ and the denominator has degree $j^2$. Multiplication by $(C(T)/C'(0))^j$ accounts for all numerator factors of (18), giving degree at most $jB-j^2$ because the determinant is a polynomial. The assertion holds for $j=0$ by the empty determinant convention. With $P$ denoting the number of packets, the degree of $F$ is at most $PB^2/4$.

## 5. Recovering the contraction from tapered local data

Use slope $h=\lceil PB/(8(u-1))\rceil$ and multiplicities $m(i)=h\max(0,u-i)$. Use nonzero nodes $t$ of index $i$ with $m_t=m(i)>0$, and let $D_t=B/2^i$. Take
$$
 p_t=p+D_t\sum_{j=1}^{a-i}\frac{\sigma_{i+j}-\sigma_i}{2^j}\bigl(m(i)-m(i+j)\bigr)+8M b_i. \tag{20}
$$
The jet count is $Bh\sum_{l<u}(2-2^{-l})>PB^2/4$. Since $PB=(1+o(1))M$ and $u\to\infty$ uniformly, $h=(1+o(1))M/(8u)$ and $m_t\le4M$ eventually. Test these multiplicity conditions before use and directly sum on failure. Set

$$
 E_t(T)=\prod_{q\in S\setminus\{0,t\}}
                   ((T-q)/(t-q))^{m_q}.
$$
Over the Laurent series algebra we have an interpolation identity
$$
 F(0)=\sum_{t:m_t>0} E_t(0)
 \left[\frac{F(t+\alpha z)}{E_t(t+\alpha z)}\right]_{<m_t}
       \bigg|_{z=-t/\alpha}.
 \tag{21}
$$
To verify it, replace zero by an indeterminate $T$ at $E_t(0)$ and put $z=(T-t)/\alpha$. Each term agrees with $F$ through its own jet modulo $(T-t)^{m_t}$ and is zero modulo $(T-q)^{m_q}$ at each other node. The factors at distinct nodes are coprime, because their difference is a nonzero scalar with Laurent inverse. The total degree on both sides is below the sum of multiplicities, so the difference vanishes. The polynomial identity follows over the Laurent series algebra because the factors are monic and pairwise comaximal.

The reciprocal jet of $E_t(t+\alpha z)$ is integral since the factors are powers of $1+\alpha z/(t-q)$ with integral coefficient and constant 1. Invert it coefficientwise. The negative valuation of $E_t(0)$ is exactly the sum term in (20). Nodes $q$ of valuation index below $i$ contribute zero, and for $j>0$ there are $D_t/2^j$ nodes $q$ of index $i+j$, and equally many with $q$ of index $i$ but $t-q$ of index $i+j$. Their differences of valuations are respectively $\sigma_{i+j}-\sigma_i$ and its negative. This gives (20) and an integer formula for its sum. Substitution $z=-t/\alpha$ loses at most $m_t(\sigma_{a+1}-\sigma_i)\le8M b_i$ since $m_t\le4M$ and the decreasing gaps sum to at most $2b_i$ from $i$ onward. Thus (20) suffices for (21). Compute the products and scalar valuations explicitly and invert units at enough precision. The counts and degrees of factors and all needed precisions are polynomial in $s$.

For each $t$, interpolate $F(t+\alpha z)$ at $\lfloor PB^2/4\rfloor+1$ distinct constants from $\mathbb F_{2^e}$. Their pairwise differences are units even with the extra coefficient variable $Z$. There are enough points for large $s$ because $PB\le(1+o(1))M$ and $B\le s^{.487}$, so the degree bound is below $s^4-1$. The next section computes each local value by recursion.

Write $\lambda=1/(2\beta)$ and $K_\beta=(2-\lambda)/(1-\lambda)^2$. As $m(i)-m(i+j)\le jh$, the sum term in (20) is bounded by $D_t b_i h K_\beta$, using
$$
 \sum_{j\ge1}j\,2^{-j}\sum_{l<j}\beta^{-l}
 =\sum_{l\ge0}(l+2)\lambda^l=K_\beta.
$$
The inherited precision is bounded by $s\Lambda^{O(1)}(2\beta)^{a_{d-1}}$ since at each prior node $D_tb_i=(2\beta)^{a-i}\le(2\beta)^a$ and the exponents increase. At the root $p=1$. Since $a-u=a_{d-1}+v$, the new scale is larger by at least $(2\beta)^v$. Thus the inherited term and $8M b_i$ are $o(MD_t b_i/u)$ for active calls. We obtain $p_t/b_i\le P^*=(K_\beta/8+o(1))MD_t/u$ uniformly, with polynomial unnormalized precision.

## 6. Evaluating one local polynomial value

Fix $t$ with $m_t>0$ and a field lift $\zeta$. Put $T=t+\alpha\zeta$ and $D=D_t$. Let $i<u$ be the valuation index of $t$. A vertex is in the group specified by its label at coordinate $i$. Put every same-group matrix entry into a matrix $L$, and set the remaining entries of $L$ to zero. Packets with equal label symbols at that coordinate have only same-group entries.

Consider a packet with differing labels at coordinate $i$. Its two off-group directions are indexed by pairs of slots with the same bit $i$, one direction for each bit value. Restore the dummy positions on each axis temporarily. In a direction, remove that fixed $i$th bit from both coordinates. It cancels in $\bar y-\bar x$ since the field has characteristic two. Each direction therefore uses the same full matrix $K H$, with $K=C(T)/C'(0)$ and
$$
 H_{xy}=\frac1{T+x+y},
 \qquad
 \mathcal V=\{x\in S_0 : [\tau^{\sigma_i}]x=0\},\qquad x,y\in\mathcal V.
$$
Since $v_\tau(T)=\sigma_i$, every denominator has valuation at most $\sigma_i$; the digits of $x,y$ at $i$ are both zero. Write the elements of $\mathcal V$ as $\eta_b$ for $0\le b<B/2$, inserting a zero bit at position $i$ in the binary representation of $b$. The lower $i$ bits run fastest. Let $q_b=\lfloor b/2^i\rfloor$.

Perform exact symmetric elimination on $H$ in the scalar Laurent field, using pivots in this order. After the first $b$ pivots the residual matrix on the remaining indices is
$$
 H^{(b)}_{xy}=\frac{G_b(x)G_b(y)}{T+x+y},
 \qquad
 G_b(x)=\prod_{j<b}\frac{x+\eta_j}{T+x+\eta_j}. \tag{24}
$$
For $b=0$ the formula defines $H$. If $u=\eta_b$, the pivot is $P_b=G_b(u)^2/T\ne0$. Updating the residual entry by subtracting $H^{(b)}_{xu}H^{(b)}_{uy}/P_b$ multiplies $1/(T+x+y)$ by
$$
 \frac{(x+u)(y+u)}{(T+x+u)(T+y+u)}.
$$
Indeed $(T+x+u)(T+y+u)-T(T+x+y)=(x+u)(y+u)$ in characteristic two. This proves (24). Define $R_b(x)=H^{(b)}_{xu}/P_b$ for remaining $x$ and zero on earlier indices. Removing one pivot subtracts $P_b R_b(x)R_b(y)$, which makes the entire removed row and column zero. Iterating gives $H_{xy}=\sum_b P_bR_b(x)R_b(y)$.

Each $R_b$ is integral. Earlier grid points with different lower $i$ bits from $x$ have valuation below $\sigma_i$ in $x+\eta_j$, giving equal numerator and denominator valuations in $G_b(x)$. With the same low bits their high indices run consecutively from 0 to $q-1$, with $q=q_b$ or $q_b+1$. If $k\ge q$ is the high index of $x$, the combined excess over the denominator valuations is
$$
 \sum_{h=0}^{q-1}\sum_{l=0}^{v_2(k-h)} b_{i+l}
 \ \ge\ \sum_{l\ge0} b_{i+l}\lfloor q_b/2^l\rfloor .
$$
For each $l$, any $q$ consecutive positive integers have at least $\lfloor q/2^l\rfloor$ multiples of $2^l$. The pivot has $k=q=q_b$ and equality. Only existing gaps occur in nonzero terms. Since $v_\tau(T+x+u)\le\sigma_i$, the formula $R_b(x)=T G_b(x)/(G_b(u)(T+x+u))$ is integral. Moreover $v_\tau K\ge\sigma_a$ and $i<a$, so $\sigma_a-\sigma_i\ge b_i$ and
$$
 v_\tau(KP_b)\ge b_i+2\sum_{l=0}^{a-i}b_{i+l}\lfloor q_b/2^l\rfloor .
$$
If $K=0$ omit all its modes. Restrict the factors to real slots, putting $KP_bR_b(x)$ in a column of $U$ and $R_b(y)$ in a row of $V$, so $W=L+UV$. Use as integer weight $w_j$ the displayed lower bound with $j=q_b$. There are $2^i$ modes per direction per index. Factor products, unit inversions, and mode generation have polynomial bit cost in $s,\ell$. For the normalized weights we have
$$
 \frac{w_j}{b_i}=1+2\sum_{l\ge0}\beta^{-l}\lfloor j/2^l\rfloor
 \ge k_\beta j-O(1),\qquad k_\beta=\frac{2}{1-\lambda}.
$$
The equality uses $j<D/2$ so that all terms beyond the grid vanish. The inequality follows by replacing floors by values with total error bounded by $2\sum_{l\ge0}\beta^{-l}$.

At coordinate $i$, link $\{g,h\}$ comprises the ordered symbols $(g,h),(h,g)$, giving at most $2D_0J_0/r^2$ base slots and excess $o(M)$. Its packets thus contribute at most $(4/r^2+o(1))M/D$ modes of each weight index. Selected columns of total weight at least $p_t$ vanish modulo $\tau^{p_t}$.

Use each mode at most once in expanding a packet determinant. For equal-sized $Y_P,X_P$, the determinant identity over a ring of characteristic two is
$$
 \det W[Y_P,X_P]
 =\det\begin{pmatrix}L[Y_P,X_P]&U[Y_P,*]\\ V[*,X_P]&I\end{pmatrix}
 =\sum_{S_P}\det\begin{pmatrix}L[Y_P,X_P]&U[Y_P,S_P]\\ V[S_P,X_P]&0\end{pmatrix}.
$$
For the first equality subtract the lower block rows with coefficients $U$ from the upper rows. The upper left becomes $L-UV=L+UV$ and the upper right zero. The second uses column multilinearity in the mode columns, separating each into the top part and its identity entry. Expansion along the chosen identity columns eliminates the mode rows of the same indices. All permutation signs are 1 in characteristic two. Column divisibility bounds the surviving subsets by total mode weight below $p_t$ over all packets.

Permute rows and columns by group. Same-group entries are diagonal by group; each $V$ row goes to its source and $U$ column to its target. This gives independent group blocks. The determinant is their product if all are square, and zero otherwise because no permutation can match every row within its group. If original row and column totals differ, at least one group must also be rectangular, giving the required zero convention.

A child for one group and fixed incident modes retains that group's old vertex recipes at creation precision and discards the old edges. Its other bipartition side has a vertex per relevant packet. Each real old port becomes one bit edge from its old vertex to its packet. The new entry is the corresponding group block determinant, or zero for a rectangular block. The zero mode-mode rectangle also forces zero if the sourced modes outnumber original selected columns or targeted modes outnumber original selected rows. Otherwise the size is at most $2B$ and the permutation formula costs $\exp(O(B\log B))\operatorname{poly}(s,\ell)$ with polynomial storage. Portless blocks are scalar tensors. Old degrees do not increase and new degrees are at most $2B$. The per-symbol slot bounds give child edge count at most $(1+o(1))2M/r$ and certified $(1001/1000)2M/r$.

A retained vertex has a fixed label and original side, so within any packet its label fixes the opposite label from the unordered descriptor. Its incident slots at that packet all have the same orientation, at most $2^{a-u+h}\le 2^{a-u+\lfloor\xi_r u\rfloor}$. This proves the parallel-edge bound for the next call.

For a fixed global mode subset, the sum over real bits in (19) therefore splits exactly into the product of the $r$ child contractions, by the packet block formula and the old tensors remaining within their groups. Summing these products over mode subsets of total weight below $p_t$ gives the local value.

At $p'=p_t$, enumerate exact link weights with sum below $p'$ for nonroot calls. List subsets by inclusion/exclusion traversal, pruning sums above the link's requested weight. Each visited prefix extends to some subset below that cutoff by excluding all later modes, giving polynomial work per subset of at most the requested weight. Skip any empty domain. At the root enumerate exact packet weights $w_P$ with sum below $p'$. There are at most $(p'+1)^P$ vectors, log $O(P\Lambda)=o(M/\sqrt\Lambda)$ since $P=O(M/B)$ and $B\ge s^{.1872-o(1)}$. Each active packet involves only one link, and its domain consists of subsets of weight $w_P$. Count them by suffix and residual weight, adding the exclude and include counts, with empty suffix contributing one exactly at residual zero. The $O(B(p'+1))$ counts of $O(B)$ bits per packet give the sizes and unrank by comparison with the exclude count. Mixed-radix lookup costs polynomial work. Each root link domain is a product of its packet domains; either method injects link tuples into subsets of the indicated total weight.

One group has $Q_{\rm tab}(r)=4(r-1)/r^2$ in the per-index bound since it touches $r-1$ links. Ordinary groups form a table by calling the children over these incident index tuples, with one stream per link and polynomial overhead per emitted cell. At the root each group's table is computed by the batched procedure in Section 7 instead.

Use a binary tree on the groups. A node table sums its internal links and retains boundary indices. For sibling sets $A_0,B_0$ and exterior $C_0$, let $X_0,Y_0,Z_0$ be the links across $A_0B_0,A_0C_0,B_0C_0$, respectively. An axis index is a tuple from its link lists, the empty axis yielding a singleton. Merge as $U[y,z]=\sum_x A[x,y]B[x,z]$. This sums exactly the newly internal links. The root is a scalar; sum it over weight vectors to recover the entire surviving mode sum.

For axis sizes $N_X,N_Y,N_Z$, multiply over $O_{p'}$. Section 9 proves that a fixed $b=2^{10k_0}$ admits exact rank below $b^{2.251}$ for $(b,b,b)$ and below $b^{2.002}$ for $(b,b,b^{3/10})$. Dovetail over $k_0$, finite extension fields and candidate decompositions, comparing coefficients exactly and testing thresholds by integer powers. The existence proof makes this a fixed finite setup independent of the input.

The common finite coefficient extension $E_0/\mathbb F_2$ transfers the exact coefficient identities to $O_{p'}\otimes E_0$, over $\mathbb F_2$. Use its fixed basis containing 1 at constant overhead per ring operation; the result lies in the coordinate of 1. Permuting axes just relabels the tensor factors.

Let $e_L\ge e_M\ge e_S$ be the natural logs of the axis sizes. Pad the middle axis to $b^j$ for least suitable $j$, tile the largest with the same block side and pad its last tile. Pad the shortest to $b^{(3j+7t)/10}$ for least suitable $0\le t\le j$. Use $t$ square and $j-t$ thin levels of the fixed schedules. At depth $h$, every array has at most $b^{2(j-h)}$ entries. For each rank term sweep the fixed aligned block streams to stage the two linear input forms, recurse, then sweep the result and output blocks to add its contribution. Each rank is at least $b^2$ by flattening on the two long axes (Section 9). Hence at every layer the number of accessed records is bounded up to a constant by the product of all ranks; $j$ and the bit lengths of indices are polynomial in $s$.

Sort each input by its needed block layout using integer quotient and remainder. Per tile the scan, rewind and accumulation costs are at most a constant times the product of its two largest padded dimensions, covered by the rank product. If the long tiled axis is summed, retain the output tile and accumulate. Otherwise stream output tiles and rewind the shared input per tile. Sorting uses sequential merges of adjacent runs with stream roles exchanged and run lengths doubled each pass, $O(K\log(K+2))$ moves for $K$ records. Keys and counters are polynomial in $s,\ell$, so this only changes polynomial factors.

Writing $d_0=2.002$, $w_0=2.251$, the natural logarithm of the arithmetic charge is bounded up to polynomial accounting by one of
$$
 e_L+(d_0-1)e_M,\qquad
 e_L+\left(d_0-1-\tfrac3{10}c\right)e_M+c e_S,
 \qquad c=\frac{w_0-d_0}{7/10}.
$$
The first is the thin case $t=0$. In the mixed case, the sum of log ranks per block is at most $d_0 j\ln b+(w_0-d_0)t\ln b$. Substitute $j\ln b=e_M+O(1)$ and $t\ln b=(e_S-(3/10)e_M)/(7/10)+O(1)$, using the least-integer rounding. Tiling adds $e_L-e_M+O(1)$. The additive constants depend only on $b$.

Put $Z_\ast=\sum_{j\ge1}j^{-2}$ and $A_\beta=K_\beta/(4k_\beta)=262143/1048568$. For $Q M/D$ modes of each index, the log count of subsets with normalized weight (weight divided by $b_i$) at most $\mathcal W$ is at most
$$
 \theta\mathcal W+Q(M/D)\sum_j\ln(1+e^{-\theta w_j/b_i}).
$$
This follows by overcounting each eligible subset with the product exponential weight. Extend the normalized expression to all $j\ge0$ by its floor formula. Since $w_j/b_i\ge k_\beta j-O(1)$ uniformly, the sum is at most $(1+o(1))Z_\ast/(2k_\beta\theta)$ as $\theta\to0$. Indeed, the decreasing function $\ln(1+e^{-x})$ has integral $Z_\ast/2$ by subtracting the logarithm series at $x$ and $2x$. A Riemann sum at any slope $k_\beta-\varepsilon$ bounds the tail after a fixed head; then take $\varepsilon\to0$.

For generation use $\mathcal W=P^*$ and $Q=Q_{\rm tab}+o(1)$. The optimizing $\theta$ is of order $\sqrt u/D$ and tends uniformly to zero. Substitution yields $(\sqrt{A_\beta Q_{\rm tab}Z_\ast}+o(1))M/\sqrt u$. At a fixed exact link weight vector let $s_e=w_e/b_i$ be its normalized link weights, with sum below $P^*$. The log size of a link's domain is at most
$$
 2\sqrt{(M/D)Z_\ast/(2k_\beta)}\,(2/r)\sqrt{s_e}+o(M/\sqrt u).
$$
The optimizer tends uniformly to zero on weights above $\varepsilon P^*$ for fixed $\varepsilon>0$; below that cutoff the bound at $\varepsilon P^*$ gives $O(\sqrt\varepsilon M/\sqrt u)$, proving uniformity. Logs of axis sizes sum over their links.

For a given tree and one of its merges, form coefficient vectors $v$ indexed by the $\binom r2$ links. On its three disjoint axes assign the coefficients of any permutation of $(1,1.002,0)$ or $(1,6267/7000,249/700)$, scaled by $2/r$. A link outside the three axes has coefficient zero. The coefficients are precisely the two rectangular charges above, since $c=249/700$ and $d_0-1-(3/10)c=6267/7000$. Taking all permutations accounts for all possible orders of the axis logs and both shape regimes. The merge work is bounded in natural-log scale by
$$
 2\sqrt{(M/D)Z_\ast/(2k_\beta)}\max_v\sum_e v_e\sqrt{s_e}+o(M/\sqrt u).
$$
The vectors for a tree include all its merges.

At the root choose among five trees. Label the groups by the five residues modulo 5 and an extra symbol $\infty$. For each residue $j$, partition into the three pairs $\{\infty,j\},\{j-1,j+1\},\{j-2,j+2\}$. No two partitions share a pair: a finite pair has a unique midpoint modulo 5. Each pair is merged first, then the first two pairs together, then the third. Select the tree minimizing its maximum $\sum_e v_e\lceil\sqrt{s_e}\rceil$ using integer square comparisons with the divisor $b_i$. Rounding changes the objective by $O(1)$ at fixed $r$, a log cost $O(\sqrt{M/D})=o(M/\sqrt u)$.

Drop the scaling $2/r$ from each merge vector and call it $f$. The three axis coefficients each lie in $[0,C]$ with $C=1.002$ and sum to at most $S=2.251$. The last two merges are top merges. Their three part sizes are $(2,2,2)$ or $(2,4,0)$, giving squared norm at most $4\max(1+C^2,1+(6267/7000)^2+(249/700)^2,2C^2)$. An internal merge of a pair has axis sizes $1,4,4$. Its thin squared norm is at most $8C^2$, and its mixed squared norm at most $4+4(6267/7000)^2+(249/700)^2$. Thus each squared norm is below $8.033$.

For two top vectors from different trees the dot product is at most $S^2$. To count their overlaps, the $3$ by $3$ part intersection matrix has two ones and one zero per row and per column, since the partitions share no pair. Every $2$ by $2$ submatrix has one or two zeros, and a unique pair of ones in opposite corners. Thus each cross-part pair label of the first partition shares exactly one edge with each such label of the second. Each top vector's three pair coefficients sum to at most $S$: a merge of all three parts contributes its three axis coefficients, and a last merge contributes two copies of at most $C$ and zero.

For an internal vector from one tree, its two groups are in distinct parts of the other tree. Write $f_I,f_A,f_B$ for the coefficient on their edge, the edges from the first to the complement, and those from the second to the complement. Its three weight sums across the part pairs of the other partition are $f_I+f_A+f_B,2f_A,2f_B$, each at most $S$. Its dot product with a top vector is therefore at most $S^2$. Two internal vectors from different trees have group pairs either disjoint, with at most four edges in both supports, or meeting in one group. In the latter case, on their shared support each vector has four occurrences of its coefficient on the common group to its own complement, one on its pair, and one on its noncommon group to its own complement. The restriction has squared norm at most $4C^2+1.006$, by placing its largest coefficient on the four occurrences. Both $4C^2+1.006$ and $4C^2$ are below $S^2$. Cauchy–Schwarz bounds the dot product accordingly.

With $z_e=\sqrt{s_e/P^*}$, $\|z\|_2\le1$. Bound the minimum of the five tree maxima by their average and apply Cauchy–Schwarz to the five maximizing vectors. Their average has squared norm below $Q_0=(8.033+4(2.251)^2)/45$ after scaling by $2/6$. The root log local charge is $(\sqrt{A_\beta Q_0 Z_\ast}+o(1))M/\sqrt u$. Table and list work are covered by $Q_{\rm tab}(6)=5/9<Q_0$. At ordinary calls below depth one use naive streamed merges over all triples of axes. The three axis link counts total at most $r^2/3$ for any three-part partition, giving $Q_{\rm loc}\le4/3$ by Cauchy–Schwarz.

## 7. Total runtime and realization in TM2

At a leaf sum entries over edge bits. An active call sums its fixed-bit residual graphs. For each, the determinant block identity computes local values by smaller calls or by the pointwise batched procedure below; (21) recovers the residual contraction. The guard thus makes induction on the edge count valid. The root has precision 1 and its value lies in $R_\ell$. Testing zero decides the modular prefix query.

Section 1 gives $M\le(6+o(1))n$, degree eventually at most $\lceil s^{.5001}\rceil$ and polylogarithmic pair multiplicity. Use trial division when root conditions or $M\le7s$ fail, only finitely often. The interpolation and packing lists and counts of local substitutions are polynomial. Entry evaluation costs $\exp(O(s^{9/10}))\operatorname{poly}(s,\ell)$ since $B\le s^{.487}$ and the determinant size is at most $2B$.

### Batched calls at depth one

For a fixed root group and packet weight vector, the desired array has one private packet-domain index per corresponding old packet vertex. Let $L_{\rm ext}$ be the log of the product of these domain sizes, bounded by root generation. In the depth-one labeling, impose constraints per active coordinate and symbol on the sum of item weights $\lceil\log_2|\mathcal D|\rceil$ over those vertices. All are on the packet side and each symbol event has probability $1/r$. Weights are $O(B_{\rm root})$ as each packet has $O(B_{\rm root})$ modes. Rounding and concentration add $O(P_{\rm root}+B_{\rm root}\Lambda^2)+o(L_{\rm ext})=o(n/\sqrt\Lambda)$. Each new group thus carries private log mass at most $L_{\rm ext}/4+o(n/\sqrt\Lambda)$.

Sections 3–6 hold pointwise in the private tuple. A recipe and its private index move together to one new group, while new packet recipes use only their bits and new internal modes. Pruning fixes bits without altering index dependence. For each node, fixed-bit assignment and internal weight vector, form child tables over incident modes and the child's private variables. Each entry is an ordinary depth-two call with these indices fixed. The log entry count adds only that group’s private mass to ordinary generation. Domain lookup uses the suffix counts.

For each depth-one weight vector choose the merge order backwards by deleting a minimum-degree group in the remaining graph, with weights $\lceil\sqrt{s_e}\rceil$. Forward, merge an accumulated set of size $k-1$ with the next singleton; the $4-k$ previously deleted groups are exterior. Sum the shared $X$ axis and append the sides' private variables to $Y$ and $Z$. Use the rectangular schedules on the enlarged axes. Order the final array by the private tuple and accumulate the linear interpolation, bit and weight sums by sequential scans. A batched leaf or failed guard directly sums for each private tuple.

### Coefficient

Normalize log charges by $6\sqrt{A_\beta Z_\ast}\,n/\sqrt\Lambda$. The root local charge is below $\sqrt{Q_0/.1872}<1.8635$. The root external mass of one batched call is at most $\sqrt{(5/9)/.1872}<G=1.72271$. At depth one the internal coefficient per unit normalized link is at most $1/(6\sqrt{.1910})<D_1=.3814$, since the graph-size ratio is at most $1/3+o(1)$ and $2/r=1/2$.

For the $k$th merge, let $U$ and $V$ be the link sets inside the accumulated $k-1$ groups and inside the exterior, respectively. The five disjoint classes $X,Y,Z,U,V$ then have cardinalities
$$
 N=(k-1,(k-1)(4-k),4-k,(k-1)(k-2)/2,(4-k)(3-k)/2).
$$
Put $w_e=\sqrt{s_e/P^*}$, so $\sum_e w_e^2\le1$. Write $W$ for the vector of sums of $w_e$ in these classes. The backwards selection gives $W_X\le(2/k)(W_X+W_U)+o(1)$ by averaging degrees on the remaining $k$ groups. The total weight of edges left when $k$ groups remain is at least $k(k-1)/12$ times the original weight, since at each prior selection the minimum degree was at most $2/j$ of the weight on the $j$ groups then remaining and the products telescope. Hence $W_Y+W_Z+W_V\le f\sum W+o(1)$ for $f=1-k(k-1)/12$. These statements first hold exactly for the scaled rounded selection weights and then up to $o(1)$ for $w_e$, as $P^*\to\infty$ uniformly. Define $a=(1-2/k,0,0,-2/k,0)$ and $b=(-f,1-f,1-f,-f,1-f)$. The two inequalities are $a\cdot W,b\cdot W\le o(1)$.

For any of the twelve coefficient triples $(x,y,z)$ of Section 6, the external contribution is at most $E=G((k-1)y+z)/4$. With $c=(x,y,z,0,0)$ the internal contribution is at most
$$
 D_1\left(\sum_{j=1}^5N_j\max(0,c_j-xa_j-tb_j)^2\right)^{1/2}+o(1)
$$
for any fixed $t\ge0$. Subtracting the two constraint multiples changes the upper bound by at most $o(1)$; replacing negative coefficients by zero and applying Cauchy–Schwarz gives this form. The following rational witnesses give a combined charge below $1.8635$. Sort the twelve triples lexicographically. The digits give $4t$ in that order.

| $k$ | $4t$ | $R$ |
|---|---|---|
| 2 | 332200000000 | 1.574 |
| 3 | 443301000000 | 1.811 |
| 4 | 000000000000 | 1.8635 |

Substituting gives $E<R$ and $D_1^2\sum_j N_j\max(0,c_j-xa_j-tb_j)^2<(R-E)^2$. These are rational inequalities using only the five displayed class sizes, the indicated digits and the two triples from Section 6. The interpolation and accumulation cost is covered by the external output size.

For deeper descendants the depth-one generation charge including private choices is at most $G/4+(1/3)\sqrt{(3/4)/.1910}<1.093$. Tail generation and final local charges together are at most
$$
 \frac{1}{6\sqrt{.065}}\max\left(\frac{\sqrt{11/36}}{1-.264},\,\sqrt{4/3}\right)<.755.
$$
Indeed the ratio is $(1/6)\sqrt{5/2}+o(1)<.264$ eventually, and the geometric sum plus terminal local term is bounded by the indicated maximum. The root calls each batched group once per weight vector, so descendant costs have no additional root generation factor. Leaf work adds only lower-order direct work to the output or generation charge. All depth charges are at most $1.8635+o(1)$.

Summing the first 200 terms of $Z_\ast$ plus a tail bound $1/200$ gives $Z_\ast<1.645$; integrating the first six terms of $2/(1-x^2)$ to $x=1/3$ gives $\ln2>.69314$. The squared leading base-two coefficient is bounded by
$$
 6^2(262143/1048568)\cdot1.645\cdot1.8635^2/.69314^2 <10.345^2.
$$
The root packet-weight vectors and per-call orientation-pruning loops add $O(P_{\rm root}\Lambda+s\exp(-c\sqrt\Lambda)\log(\Lambda+2))=o(n/\sqrt\Lambda)$ to the log. The $O(\log\Lambda)$ depths and polynomial factors add $O(\Lambda\log(\Lambda+2))$ to the log. Leaf work adds $H=O(n/\Lambda^{11/20})=o(n/\sqrt\Lambda)$; entry routine cost adds $O(s^{9/10}+\log\ell)=o(n/\sqrt\Lambda)$. Prime tests, coefficient arithmetic and all modular passes add at most $O(n/\log(n+2))$ to the log. Prefix decisions and length slices account for a polynomial factor.

Use two finite-alphabet stacks for each logical stream, holding the nearest symbols on either side of its cursor at their tops. Each move transfers one symbol. The number of roles is fixed, including at most 66 link lists, group tables, matrix and graph scratch roles. Ring and control records have polynomial bit size in $s,\ell$.

Mark both cursor stacks at entry to a recursion frame. Operate above the marks, then erase the child's data and marks to restore the parent cursors without scanning parent records. Stage arguments and results in a fixed set of stacks with their own nested marks, copying arguments before hiding the parent and results before restoring it. The procedure charges these copies to the scans in the active frames. Erased data have at most the already charged write cost.

Graph arguments and control records have polynomial lengths. Stage the rank products using the same fixed streams, with all scans charged in Section 6. Clearing costs at most the writes. Since $\Lambda\ge L(n)$, the strict margin absorbs lower-order terms, and a fixed leading multiplier covers finite exceptions.

Simulate each work tape by two finite-alphabet stacks holding its left part and current/right part nearest first, with missing symbols blank. Each read, replacement or transfer uses a bounded number of TM2 push, pop, peek, load, branch and goto commands. Use Boolean start and output stacks with identity equivalences. Popping reads encodeNat least significant first, with 0 empty. Handle 0 and 1 as specified, and push the output most significant bit first. Clear other stacks and reset control before halt for Mathlib's haltList. Simulation and cleanup cost a constant times the charged steps. One machine works at all lengths, with the maximum actual time on canonical inputs at that length, or zero if none.

## 8. Strict comparison with the accepted level-3 bound

The accepted result 24fc4739-7b64-40d2-869f-b251f6e412b5 has exact bound $2^{O(n/L(n)^\gamma)}$ where $\gamma=\gamma_3=\log_2(12/11)/2$. The exponent coefficient in that class is arbitrary. Since $1<12/11<2$, $0<\gamma_3<1/2$. Hence $n/\sqrt{L(n)}=o(n/L(n)^{\gamma_3})$, and the new class is contained in the level-3 class. Take $g(n)=2^{n/L(n)^{\gamma_3}}$, which belongs to that earlier class. For each $f$ in the new class, some constant $A>0$ satisfies $f(n)/g(n)\le A2^{10.345n/\sqrt{L(n)}-n/L(n)^{\gamma_3}}$ for all large $n$. The exponent is eventually at most $-n/(2L(n)^{\gamma_3})$, which tends to minus infinity. Thus this one witness has a strict gap from every function in the new class.

## 9. Exact rank witnesses for the table products

Use ranks over the algebraic closure $E$ of $\mathbb F_2$, with one linear form per variable set in each rank term. The matrix tensor $M(a,b,c)=\sum_{i<a,j<b,k<c}x_{ij}y_{jk}z_{ki}$ encodes bilinear multiplication by its $z$ coefficients. Tensor products multiply dimensions and rank bounds. Zeroing variables restricts dimensions.

For $q\ge2$ put $X=\sum_{i=1}^q x_i$ and likewise $Y,Z$. The full Coppersmith–Winograd tensor is
$$
 T_q=\sum_{i=1}^q(x_0y_i z_i+x_i y_0z_i+x_i y_i z_0)
          +x_{q+1}y_0z_0+x_0y_{q+1}z_0+x_0y_0z_{q+1}.
$$
It is the degree-three coefficient, with all lower coefficients zero, of
$$
 \lambda\sum_{i=1}^q(x_0+\lambda x_i)(y_0+\lambda y_i)(z_0+\lambda z_i)
 -(x_0+\lambda^2X-\lambda^3x_{q+1})
  (y_0+\lambda^2Y-\lambda^3y_{q+1})
  (z_0+\lambda^2Z-\lambda^3z_{q+1})
 +(1-q\lambda)x_0y_0z_0.
$$
Expand to verify. Its degree is at most nine and each evaluation has rank at most $q+2$. Interpolating the coefficient of $\lambda^{3N}$ in its $N$th tensor power at $9N+1$ distinct $E$ points gives rank at most $(9N+1)(q+2)^N$ for $T_q^{\otimes N}$.

Partition each variable set into groups $0,1,2$ for singleton index 0, indices 1 to $q$, and singleton $q+1$. Each nonzero block triple has coordinate sum 2. Specify frequencies $A_i$ for the patterns with index 0 in set $i$ and 1 elsewhere, and $B_i$ for those with index 2 in set $i$ and 0 elsewhere. Take nonnegative rational frequencies with sum 1 and $N$ making the counts integral. Keep blocks in set $i$ having symbol frequencies $(1-p_{i1}-B_i,p_{i1},B_i)$ with $p_{i1}=\sum_{j\ne i}A_j$. These marginals force the triple type: every 2 fixes its corresponding $B_i$, and each $A_i$ is the total frequency of first-kind patterns minus $p_{i1}$. Each compatible triple is thus a copy of $M(q^{NA_X},q^{NA_Y},q^{NA_Z})$ up to axis permutation. The first-kind patterns are inner products of length $q$ and the second kind have all dimensions 1. Write $P_i$ for the multinomial count of blocks in set $i$, $E_0$ for the total number of triples, and $D=\max_i E_0/P_i$. Each block in set $i$ has degree $E_0/P_i$, since coordinate permutations are transitive at fixed symbol frequencies.

Choose odd $m=6D+1$. An AP-free set $S\subset\mathbb Z/m\mathbb Z$ of size $m\exp(-O(\sqrt{\ln m}))$ is constructed with $t=\lfloor\sqrt{\ln m}\rfloor$ and largest $b$ satisfying $(2b)^t\le m/2$. Encode the largest equal-squared-norm class in $\{0,\ldots,b-1\}^t$ in base $2b$. There are at most $1+t(b-1)^2$ norms. A relation $s_x+s_y=2s_z$ cannot wrap modulo $m$ or carry across base digits. The midpoint of two distinct equal-norm vectors has smaller norm, so only constant progressions occur. For large $m$, $b^t\ge(m/2)4^{-t}$ and $\ln b=O(\sqrt{\ln m})$, proving the size bound. Bounded $m$ use a singleton.

Use independent uniform weight vector $w$ and shifts $U,V$ in $\mathbb Z/m\mathbb Z$. Hash a block vector $I,J,K\in\{0,1,2\}^N$ by
$$
 h_X(I)=U+w\cdot I,\quad h_Y(J)=V+w\cdot J,\quad
 h_Z(K)=(U+V+w\cdot(2\mathbf1-K))/2.
$$
A surviving triple with all hashes in $S$ has equal hashes because $h_X+h_Y=2h_Z$. Conditioning on $w$, survival has probability $|S|/m^2$ by the two shifts. Two different triples sharing one block can survive together only if both differing blocks in at least one of the $X,Y$ sets share their hash; choose $Y$ for shared $X$, and $X$ for shared $Y$ or $Z$. This requires a nonzero linear relation on $w$ with at least one coefficient in $\{-2,-1,1,2\}$, all units since $m$ is odd. Its probability is $1/m$. Thus simultaneous survival has probability at most $|S|/m^3$.

Subtracting ordered pairs of intersecting surviving triples bounds the isolated count below. Each triple has at most $3(D-1)$ neighbors, so its expectation is at least $E_0|S|[1-3(D-1)/m]/m^2\ge E_0|S|/(2m^2)$. Some weights realize this bound. Retain only blocks of those isolated triples; any new surviving triple on them would share a block with one, contradicting isolation. Thus we obtain a direct sum with at least $\min_iP_i\exp(-O(\sqrt N))$ copies, by $m=O(D)$, $E_0/D=\min_iP_i$ and $\ln m=O(N)$.

For $\alpha=3/10$ let $R(b)=\operatorname{rank}M(b,b,b^\alpha)$ on tenth-power bases and $\omega=\inf_b\log_b R(b)$. Flattening on the variable set incident to both long axes gives $b^2$ independent rows with disjoint supports. If $h$ disjoint products at base $b_0$ have rank $R_0$, tensor $k$ copies to obtain $h^k$ simultaneous products of inner blocks of base $b_0^k$ with rank at most $R_0^k$. Use them to implement a rank-$R(b)^j$ outer algorithm on matrix blocks, where $j=\lfloor k\ln h/\ln R(b)\rfloor$. The ordered coefficient identities still hold on the blocks, with unused inner products given zero inputs. This gives $\omega(\ln b_0+(j/k)\ln b)\le\ln R_0$. Send $k$ to infinity and take bases with $\log_b R(b)\to\omega$, proving $\omega\ln b_0+\ln h\le\ln R_0$, also for $h=1$.

Take $A_X=A_Y=x$, $A_Z=\alpha x$ and $N$ through appropriate multiples making the base $q^{Nx}$ a tenth power when needed. A multinomial type of rational vector $p$ has at least $\exp(NH(p))/(N+1)^3$ words, where $H(p)=-\sum_{p_i>0}p_i\ln p_i$. In the multinomial distribution with parameter $p$, its empirical counts maximize the probability: moving a count from an excess coordinate to a deficient one multiplies the probability by $m_j p_i/((m_i+1)p_j)>1$ when $m_i<Np_i$, $m_j>Np_j$ and both probabilities are positive. A type using a zero probability coordinate has zero probability. At most $(N+1)^3$ count vectors occur, giving the bound. Substitute the extracted sum size and the exact rank bound, then divide by $N$ and let $N$ grow. This proves
$$
 \omega\le\frac{\ln(q+2)-\min_i H(p_i)}{x\ln q}.
$$
Take $q=7$, $x=773/2000$, $(B_X,B_Y,B_Z)=(0,0,2221/20000)$. The long and short marginals are $(9951,10049,0)/20000$ and $(2319,15460,2221)/20000$. For each $p$, $\ln9+\sum_{p_i>0}p_i\ln p_i<2.001x\ln7$. The two left sides are below $1.504090,1.504308$, and the right side exceeds $1.504940$. For rational verification reduce a logarithm to $k\ln2+\ln y$ with $1\le y<2$. With $t=(y-1)/(y+1)$ use the first 16 terms of $2\sum_{j\ge0}t^{2j+1}/(2j+1)$ and remainder bounded above by $2t^{33}/(33(1-t^2))$, by integrating the geometric series. Use the same bound at $y=2$ for $\ln2$.

### Square rank by polynomial packing

Here is a characteristic-two derivation of the square schedule, using the polynomial packing construction of Rafael Pass (arXiv:2610.28627v1). Work over the algebraic closure of the binary field. A packing applies separate linear input encodings, performs the stated source bilinear maps, and linearly decodes the outputs. For approximate packings use Laurent polynomial coefficients in an indeterminate $\epsilon$, with the composite decoded coefficients ordinary polynomials having the target as their constant term. Replacing a source by another packing is valid by using a sufficiently high power of $\epsilon$ for the inner error because the fixed outer encodings and decoding have only finitely many negative exponents. Independent coefficient directions can be tensored, since the maps and coefficient identities are linear on each of the three legs. Transposing a decoded identity as a trilinear form permutes its three legs, including the corresponding encodings and decoding adjoints, and preserves its error order.

For polynomial input length $a$ on the left write $F_b(A,P)=AP$ with right length $b$ and output length $s=a+b-1$. Let $M_b(A,Q)$ extract coefficients $a-1$ through $s-1$ of $AQ$, with right length $s$. Fix $c,t\ge1$ with $ct\ge s+b$. To pack $c+1$ full products on right inputs $P_1,\dots,P_{c+1}$ and one middle product on $Q$, with a common $A$, split $Q=\sum_{j=1}^c z^{(j-1)t}Q_j$ into blocks of length $t$. Form $c$ extended full products
$$
 W_j=A(P_j-z^tP_{j+1}+\epsilon z^b Q_j).
$$
The telescoped sum $\sum_j z^{(j-1)t}W_j$ is $AP_1-z^{ct}AP_{c+1}+\epsilon z^b AQ$. In positions $s$ through $s+b-1$ only the last summand contributes, yielding the desired middle product after division by $\epsilon$. The first $s$ positions of the sum give $AP_1$ modulo $\epsilon$. Repeatedly subtract $W_j$ from the recovered $AP_j$ and take positions $t$ through $t+s-1$ to get each next full product modulo $\epsilon$, with no divisions in this branch. For the dual identity interchange right and output legs and reverse the left coefficient order. The coefficient conditions show that this exchanges full and middle products, giving $c+1$ middle and one full from $c$ extended middle products. Both identities hold for arbitrary compatible matrix coefficients with only the stated ordered products.

Use $2d$ coefficient directions, $d$ of each encoding type, and let $F_{a,b}$ denote the map full in the first $d$, middle in the last $d$. Its left array has length $a$ in each direction. Tensor the same-left packings, acting independently on each fixed choice of the other coordinates and decoding in reverse order. This gives $u=c^{2d}$ sources of type $F_{a,b+t}$ to calculate the $(c+2)^{2d}$ targets with differing full/middle sets. For a target with $h$ middles in the first $d$ directions to have exactly $d$ fulls overall, the last $d$ must include $h$ fulls. There are $[\binom dh(c+1)^{d-h}]^2$ such targets. Their sum over $h$ is at least $(c+2)^{2d}/(d+1)$ by Cauchy–Schwarz. Keep $w=\lfloor(c+2)^{2d}/(d+1)\rfloor$ of these, setting discarded right inputs to zero. Concatenating the $u$ source right inputs in columns and splitting their outputs makes one source product with $u$ times the column width.

We need independent left inputs for those $w$ targets, and each target may now have $w$ times the column width. Split its right operand into $w$ equal-width blocks $B_{ij}$. Choose distinct scalars $a_i$ and distinct scalars $d_j$. Interpolate an array $A(v)$ of degree $<w$ taking the desired left input $A_i$ at $a_i$. For target $i$ interpolate $C_i(v)$ of degree $<w$ taking the values $B_{ij}$ at $d_j$. Use right array $C_i((v-a_i)/\epsilon)$, whose Laurent exponents are at least $-(w-1)$. For $2w-1$ distinct evaluation values of $v$, apply the same-left identity with its parameter replaced by $\epsilon^w$. The decoded error still has positive $\epsilon$ order because it is bilinear and only the right input has negative powers. The desired bilinear outputs are polynomials in $v$ of degree at most $2w-2$, so interpolate those coefficients with error still of positive order. Substitute $v=a_i+\epsilon d_j$ before reduction. The right array is exactly $B_{ij}$ and the left is $A_i$ modulo $\epsilon$. This recovers each block, with a regular decoded result. Each target can now rename its coefficient variables to give the same prescribed full set. In total $w$ independent targets of type $F_{a,b}$ with column width scaled by $w$ reduce to $2w-1$ sources of type $F_{a,b+t}$ at column scale $u$.

Use the tensor of this type with its two role permutations that move the column dimension to the row and inner dimensions, respectively. They are the trilinear input swap and the exchange of left input with output. This yields a map $G_{a,b}$, and the three reductions operate on independent block indices for rows, inner indices and columns. Explicitly, write each of the three matrix indices as a pair with its own block index of size $w$ on the target and $u$ on the source. The ordinary matrix coefficient equality for each index is independent, and the three polynomial coefficient factors are independent as well. Applying the three linear packings to these factors gives $w^3$ independent targets at each matrix side scaled by $w$, with $(2w-1)^3$ sources at each side scaled by $u$. For symmetry, reverse the output coefficient index in each full or middle direction. In trilinear coordinates the coefficient test is then $i+j+k=a+b-2$ in all directions, with lengths $a,b,s$ in the six orders, each repeated $d$ times. Hence $G_{a,b}$ and $G_{b,a}$ differ by coefficient permutations leaving the matrix indices fixed.

Take $c\to\infty$ through integers and $d=c^3$. Then $\ln(w/u)=2d\ln(1+2/c)-O(\ln d)=4c^2+O(c)$ and $R=\lfloor w/u\rfloor^2$ has $\ln R=8c^2+O(c)$. One round begins with $w^3$ targets at $a=b=L$ and matrix sides $w^2 R m$. Put $t=\lceil(3L-1)/(c-1)\rceil$, $L'=L+t$. The condition $ct\ge a+2b-1$ holds for $(a,b)=(L,L)$ and $(L',L)$. First use the three-direction reduction, so the new sides are $wu Rm$ with coefficient lengths $(L,L')$. Swap the two lengths. Split the fewer than $8w^3$ products into at most eight batches, pad each with zeros, and apply the same reduction again. The new lengths are $(L',L')$ and the sides $u^2 Rm\le w^2m$. Thus each round shrinks side by $R$, grows the number of batches by at most 64, and increases length by at most the recurrence $L'\le (1+3/(c-1))L+1$.

Start with a single nonzero product of side $w^2 R^k$ and $L=1$, where $G_{1,1}$ is ordinary matrix multiplication. After $k$ rounds the sizes of the matrix coefficients are fixed and the $6d$ polynomial directions have each length at most $2L_k$ with $L_k=O_c((1+3/(c-1))^k)$. Evaluate a product in one direction by interpolation at $O(L_k)$ distinct values, using transposition for a middle product. Tensor the evaluations over the directions and finish the fixed matrix sizes by elementary products. The number of rank terms is $O_c([64(1+3/(c-1))^{6d}]^k)$. The limiting exponent in $k$ is at most
$$
 \frac{\ln 64+6c^3\ln(1+3/(c-1))}{\ln R}=9/4+O(1/c).
$$
Choose fixed $c,k$ so the exponent of this one approximate square identity is strictly below $2.251$. For a fixed approximate identity of rank $r$ and decoded degree $J$, interpolate the $h$th tensor power at $Jh+1$ nonzero field points. Its constant coefficient is the exact identity and its rank is at most $(Jh+1)r^h$. For fixed large $h$ the exponent is still below $2.251$. All scalars used form a finite subset of the algebraic closure, hence lie in some finite binary extension.

For either shape choose a permitted base $b_*$ with rank exponent strictly below $2.251$ or $2.002$, as appropriate. For $b=2^{10j}$, tensor the witness to the least power $b_*^k\ge b$ and restrict to $b$. Since $b_*^k<b_* b$, the resulting exponent overhead vanishes as $j$ grows. Hence the same fixed large $b$ supports both witnesses of Section 6. Their finitely many coefficients lie in one finite binary extension.
