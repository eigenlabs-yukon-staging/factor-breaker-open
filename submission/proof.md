# Deterministic factoring with spectral merge schedules

Let $L(n)=\log_2(n+2)$ for the input length $n$ under Computability.encodeNat. We prove that one deterministic finite-alphabet Mathlib TM2 with this input and output encoding computes Nat.minFac in time at most $2^{(c_*+o(1))n/\sqrt{L(n)}}$, where
$$
 c_*=\frac{3\pi}{\ln 2}\sqrt{\frac{2\log_2(6)+1/6}{10}} .
$$
The time guarantee is a limsup upper bound with one machine for every accuracy in the exponent. All logs have base 2 except $\ln$.

We first build a family indexed by integers $j\ge1$. Using rational series for logarithms, compute rationals $r_j$ with $\log_2 6<r_j<\log_2 6+2^{-j-16}$. For example, reduce to $\ln 2$ and $\ln(3/2)$ and integrate the geometric series for $2/(1-x^2)$ with $x=(y-1)/(y+1)$ for each $\ln y$, giving increasing rational sums and geometric tail bounds. Choose root equal-coordinate cutoff $\xi_6=1/6+2^{-j-12}$, root active fraction $\eta_0=1/(2r_j+\xi_6+2^{-j-12})$, gap base $\beta=2^{j+20}$, and root grid denominator $K=10^6\cdot2^j$. The proof for each fixed index is uniform in input length. Section 7 combines the family into the stated machine.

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

Let $H=\lceil s/\lfloor\Lambda^{11/20}\rfloor\rceil$ and $v=\lceil\Lambda^{1/4}\rceil$, computed by integer power comparisons. Directly sum when $M\le H$. Use $r=6$ at the root, 4 at depth one and 12 later. Set $\eta_0$ as above, $\eta_1=.1910$, and $\eta_d=.077(8/25)^{d-2}$ at $d\ge2$. Put $u_d=\lfloor\eta_d\Lambda\rfloor$, $a_d=\sum_{k\le d}(u_k+v)$, $a_{-1}=0$. At depth $d$ use $u=u_d$, $a=a_d$, $B=2^a$, $\kappa=r^u$, $D_0=\kappa^2$. Label only slot bits $0$ through $u-1$, since only those valuation indices are used. Other slot bits are free copies. The shrink guard $(1001/1000)(2/r)$ gives active depth at most $(11/20)\log\Lambda/\log(6000/1001)+O(1)$, since the tail shrink is at most $1001/6000$. As $(6000/1001)^{10}>(25/8)^{11}$, $u\ge\sqrt\Lambda$ eventually uniformly, with total reserve $o(\Lambda)$.

Let $A_d=\sum_{k\le d}\eta_k$ and $A_\infty=\eta_0+.1910+.077/.68<.492$. Thus $B\le s^{.493}$ eventually. Take $\xi_6$ as above, $\xi_4=.251,\xi_{12}=.09$. The pair bound is $\lceil s^{.001}\rceil$ at the root. At later depths use its maximum with $2^{a_{d-1}-u_{d-1}+\lfloor\xi_{r_{d-1}}u_{d-1}\rfloor}$, proved by the child construction. Use $\log 6<2.585$, $\log12<3.585$ and $.1872<\eta_0<.1874$. The log bounds follow by integer powers and the bounds on $\eta_0$ by its rational definition and $2.5849<\log_2 6$. The degree error exponent is at most $.5001+\max(2.585(.1874),2(.1910),3.585(.077))<.985$. The pair error exponents at the first three depths are at most $5.17(.1874)+.001$, $4(.1910)+.167(.1874)$ and $7.17(.077)+.1874+.251(.1910)$. Subsequently use $3.585(.077)+A_\infty$. All are below $.970$. Thus both packing errors are $o(M)$ including polylog factors when $M>H$.

Section 3 bounds the rounding excess by $B(r^2/2)^u2^{\xi_r u}$. Leading exponents at the first three depths are at most $(2r_j+\xi_6)\eta_0<1$, $.1874+4.251(.1910)<1$ and $.1874+.1910+7.26(.077)<1$. Later use $A_\infty+6.26(.077)(8/25)<1$. All margins are positive for each fixed $j$. Test degree, pair multiplicity, $u\ge2$, $2B\le\Delta$, $MB^2+1\le2^e$ and the padding guards, using direct summation on finite exceptions.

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
The last error is uniform. Let $J_0$ be the maximum ordered class load, so $J_0\le(1+o(1))M/D_0$. The unordered descriptor of a class has $h$ equal coordinates. Under the uniform count of ordered classes, $h$ is binomial with parameters $u,1/r$. The fraction with $h>\xi_r u$ is at most $[z^{-\xi_r}(1+(z-1)/r)]^u$. At $r=4,12$ use $z=1001/1000,21/20$ respectively, with $(4001/4000)^{1000}<(1001/1000)^{251}$ and $(241/240)^{100}<(21/20)^9$. For $r=6$ put $z=1+d$ with $d=2^{-j-12}$. The log of the bracket is at most $d/6-(1/6+d)(d-d^2/2)<0$, using the integral bounds for $\ln(1+x)$. Since $u\ge\sqrt\Lambda$ and each class has at most $J_0$ edges, there are $O(M\exp(-c\sqrt\Lambda))$ edges in those descriptors for a fixed $c>0$.

Enumerate assignments to these edges, fixing their bits at both endpoint tensors and deleting them before deformation. Sum the results. This partitions the exact contraction, preserving creation precision by inserting fixed port bits into each original entry recipe. This uses polynomial work and storage per trial beyond its contraction. Keep the original $M$ as the size parameter in this call. Each trial retains $M-o(M)$ real edges.

Pack only descriptors with $h\le\xi_r u$. Such a descriptor has $2^{u-h}$ orientations. Pad its ordered classes to $J_0$ rounded up to a multiple of $2^{a-u+h}$, the number of slots per orientation in a packet. The active unequal-coordinate bits specify orientations, with 0 placing the smaller label on the row side. Equal and inactive bits are free copies. Use each real edge's slot at both ports. The number of retained descriptors is at most
$$
 2^{\xi_r u}\bigl(r(r-1)/2+r/2\bigr)^u
 =2^{\xi_r u}(r^2/2)^u.
$$
Indeed weighting each equal coordinate by $1/2$ gives a sum of $(r^2/2)^u$ over all descriptors, and each retained descriptor has weight at least $2^{-\xi_r u}$. The rounding excess is below $B$ times this bound. The base slots contribute at most $D_0J_0$ total, and at most $D_0J_0/r$ per active coordinate and symbol on each side. It follows that $PB=(1+o(1))M$, and each symbol count is at most $(1+o(1))M/r$. Check $PB\le(1001/1000)M$ and each per-symbol count at most $(1001/1000)M/r$. If they fail, directly sum the residual graph. The strict margins imply these exceptions only for finitely many root sizes.

## 4. Deforming the wire equalities

Use the gap base $\beta$ of the family member. For the current slot width $a$, put $b_i=\beta^{a-i}$ for $0\le i\le a$, $\sigma_0=0$ and $\sigma_{i+1}=\sigma_i+b_i$. Encode the binary digits $x_j$ of a slot as $\bar x=\sum_j x_j\tau^{\sigma_j}$. Set $S=\{\bar x:0\le x<2B\}$, $S_0=\{\bar x:0\le x<B\}$ and $\alpha=\tau^{\sigma_{a+1}}$. The least nonzero bit $i$ of a grid point is its valuation index, with actual valuation $\sigma_i$. The exponents are polynomial in $s$ since $a=O(\Lambda)$ and $\beta$ is fixed. Let $C(T)=\prod_{q\in S_0}(T-q)$ and set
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

For each $t$, interpolate $F(t+\alpha z)$ at $\lfloor PB^2/4\rfloor+1$ distinct constants from $\mathbb F_{2^e}$. Their pairwise differences are units even with the extra coefficient variable $Z$. There are enough points for large $s$ because $PB\le(1+o(1))M$ and $B\le s^{.493}$, so the degree bound is below $s^4-1$. The next section computes each local value by recursion.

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

We use exact coefficient identities over a common finite binary extension at a fixed base $b=2^{20k_0}$. Section 9 proves existence below exponents $2.001,2.084,2.251$ for shapes $(b,b,b^\alpha)$ at $\alpha=1/2,3/4,1$, and below $17822$ for $(b^{12921},b^{4672},b^{4308})$. It also proves the inequalities needed for the finite family of root identities below. Dovetail over bases, fields and decompositions for the entire finite family, comparing coefficients exactly and testing rational thresholds by integer powers. This fixed setup is independent of the input. Tensor the ring $O_{p'}$ over $\mathbb F_2$ with the fixed coefficient extension. A finite basis containing 1 adds constant overhead per ring operation and the result lies in the coordinate of 1.

Let $e_L\ge e_M\ge e_S$ be the natural logs of three axis sizes. For ordinary rectangular schedules, pad the middle axis to $b^j$ with $j$ least, and tile the largest with this side. If $e_S\le\frac12 j\ln b$, use $j$ thin levels. Otherwise mix two consecutive shapes whose short exponents enclose $e_S/(j\ln b)$, rounding the number of the wider levels up and padding the short axis to match. This changes the log charge by $O(1)$ since the shape spacings and $b$ are fixed. The charge including the largest-axis tiling is, according to the shape interval,
$$
 e_L+1.001e_M,qquad e_L+.835e_M+.332e_S,qquad e_L+.583e_M+.668e_S.
$$
The slopes are $(2.084-2.001)/(1/4)$ and $(2.251-2.084)/(1/4)$, and the middle-axis coefficient subtracts 1 for tiling. If all axes have size 1, multiply scalars. An additional schedule pads three prescribed axes to $(b^{12921j},b^{4672j},b^{4308j})$ for least feasible $j$, then applies $j$ levels of that identity.

For any fixed block schedule the three products of pairs of dimensions bound array sizes. Every exact identity has rank at least the maximum of these products by flattening. Thus at any depth the number of scanned records for all tensor-product rank terms is bounded by the full rank product, up to polynomial factors in the number of levels and record lengths. For each rank term sweep aligned arrays to form the two linear forms, recurse, then sweep to add its output contribution. Sorting into layouts uses integer block keys and sequential merging of adjacent runs, doubling run lengths at each pass, with $O(K'\log(K'+2))$ moves for $K'$ records. In a tiled product, retain and accumulate the output if the tiled axis is summed. Otherwise stream output tiles and rewind the shared input. Each tile's entire layout and rewind scans are charged to its product of ranks.

For the root use the family member’s grid denominator $K$. A finite set $\mathcal P$ contains triples $p$ on the grid $\{0,1/K,\dots,1\}^3$ satisfying
$$
 4\sum_i p_i^2+9\sum_i p_i\le27,\qquad
 \sum_i p_i\le9/4,\qquad p\cdot v\le169/36
 \quad\text{for each permutation }v\text{ of }(9/4,2,2).
$$
Section 9 proves these for all spectral coefficient triples, whose coordinatewise floors to the grid also qualify. For each shape $q\in\{1,\dots,K\}^3$ include a fixed exact identity for $(b^{q_1},b^{q_2},b^{q_3})$ with log base-$b$ rank below $\max_{p\in\mathcal P}p\cdot q+\sum_i q_i/K+1$. These finitely many rational thresholds are computed by enumeration. The nearest grid floors give the required asymptotic upper bounds with strict slack. Tensoring a witness at a smaller power-of-two base to the least power covering each common large base and restricting gives all fixed identities at the same base.

For three axis log sizes $e=(e_1,e_2,e_3)$ set $h$ to the least positive integer with the largest size at most $b^{Kh}$. Choose the least $q_i\ge1$ with axis size at most $b^{h q_i}$. Pad to these dimensions and use $h$ levels of its identity. Each rounded log increases by at most $h\ln b$, with $h\ln b\le \max_i e_i/K+O(1)$. The charge is at most $\max_{p\in\mathcal P}p\cdot e+8\max_i e_i/K+O(1)$ by the threshold and the three rounding errors. All comparisons use integer powers and all constants here are input-independent.

Put $Z_\ast=\sum_{j\ge1}j^{-2}$ and $A_\beta=K_\beta/(4k_\beta)=(2-\lambda)/(8(1-\lambda))$. For $Q M/D$ modes of each index, the log count of subsets with normalized weight (weight divided by $b_i$) at most $\mathcal W$ is at most
$$
 \theta\mathcal W+Q(M/D)\sum_j\ln(1+e^{-\theta w_j/b_i}).
$$
This follows by overcounting each eligible subset with the product exponential weight. Extend the normalized expression to all $j\ge0$ by its floor formula. Since $w_j/b_i\ge k_\beta j-O(1)$ uniformly, the sum is at most $(1+o(1))Z_\ast/(2k_\beta\theta)$ as $\theta\to0$. Indeed, the decreasing function $\ln(1+e^{-x})$ has integral $Z_\ast/2$ by subtracting the logarithm series at $x$ and $2x$. A Riemann sum at any slope $k_\beta-\varepsilon$ bounds the tail after a fixed head; then take $\varepsilon\to0$.

For generation use $\mathcal W=P^*$ and $Q=Q_{\rm tab}+o(1)$. The optimizing $\theta$ is of order $\sqrt u/D$ and tends uniformly to zero. Substitution yields $(\sqrt{A_\beta Q_{\rm tab}Z_\ast}+o(1))M/\sqrt u$. At a fixed exact link weight vector let $s_e=w_e/b_i$ be its normalized link weights, with sum below $P^*$. The log size of a link's domain is at most
$$
 2\sqrt{(M/D)Z_\ast/(2k_\beta)}\,(2/r)\sqrt{s_e}+o(M/\sqrt u).
$$
The optimizer tends uniformly to zero on weights above $\varepsilon P^*$ for fixed $\varepsilon>0$; below that cutoff the bound at $\varepsilon P^*$ gives $O(\sqrt\varepsilon M/\sqrt u)$, proving uniformity. Logs of axis sizes sum over their links.

For any root tree and merge, assign a triple $p\in\mathcal P$ to its three axes, constant on all links of each axis and zero on links outside them. Write $f$ for the resulting unscaled edge vector. The main spectral charge is its dot product with link logs maximized over $\mathcal P$. Choose among five trees. Label the groups by the five residues modulo 5 and $\infty$. For residue $j$, the parts are $\{\infty,j\},\{j-1,j+1\},\{j-2,j+2\}$. Distinct partitions share no part, since each finite pair has a unique midpoint. Merge each pair, then the first two parts, then the third. Choose the tree with smallest maximum score over its merges and the coefficient grid, using each link's $\lceil\log_b |\mathcal D|\rceil$ instead of its natural log divided by $\ln b$. The added score error after rescaling is $O(1)$ since there are fifteen links. Axis padding contributes separately at most $8/K$ times the largest log of a merge axis.

For the last two merges a vector is constant on each of the three pairs of parts. In the last merge the part coefficients are $(a,a,0)$ up to permutation, $0\le a\le1$. These satisfy all three defining inequalities of $\mathcal P$ as real inequalities. In the earlier merge the part coefficients are exactly the triple used. Its squared norm in either case is $4\sum_i p_i^2$ with $p$ denoting the part coefficients. Between distinct trees the part incidence matrix has one zero per row and column, and the others are ones. Each $2$ by $2$ submatrix has one occupied opposite-corner pair, so every pair of cross-part labels shares exactly one edge. Two such upper vectors have dot product equal to the product of their part-coefficient sums.

An internal vector on a pair has coefficients $(i,a,b)$ on the paired edge and from each endpoint to the complement. The endpoints lie in distinct parts of another partition. Its weight sums across the other partition's three part pairs are $(i+a+b,2a,2b)$ in some order. These are each at most $9/4$, so the dot product with an upper vector is at most $(9/4)$ times the upper vector's part sum. It is also at most $169/36$, since the weights are bounded by $(9/4,2,2)$ in that order. Thus an upper vector's Gram row against any one vector from each of the four other trees is at most $4\sum p_i^2+9\sum p_i\le27$.

Two internal vectors on disjoint pairs have overlap at most four edges. If their pairs meet at one endpoint and $a$ is this endpoint's coefficient, their shared dot product is $(3a+i)a'+a i'+b b'$. Let $H(v)$ be the sum of the two largest entries of a nonnegative triple plus one quarter of the smallest. This is the largest dot product against $[0,1]^3$ with coefficient sum at most $9/4$, by filling the largest entries first. The internal vector's Gram row is bounded by
$$
 i^2+4a^2+4b^2+4\max\{169/36,H(3a+i,a,b),H(3b+i,b,a)\}.
$$
It suffices to check the vertices of the cube cut by $i+a+b\le9/4$, since the displayed function is convex. The vertices are the seven binary triples other than $(1,1,1)$ and the three permutations of $(1,1,1/4)$, by intersecting the cutting plane with the cube edges. Substitution gives maxima $241/9$ and $3865/144$ on those lists, both below 27.

For $z_e=\sqrt{s_e/P^*}$, $\|z\|_2\le1$. The link-domain bound in this section bounds the main log charge by a common scalar times the dot product against $z$. Take the average of the five tree maxima and apply Cauchy–Schwarz to the average of their five maximizing vectors. The Gram row bounds give squared norm at most $27/5$ before the common $2/6$ link scale, and $Q_0=27/45$ after it. Thus root work before axis padding costs at most $(\sqrt{A_\beta Q_0 Z_\ast}+o(1))M/\sqrt u$. Table and listing costs are covered since $5/9<Q_0$. The largest root axis uses at most eight links. At ordinary calls below depth one use naive streamed triple products: the axis link count at most $r^2/3$ gives $Q_{\rm loc}\le4/3$.

## 7. Total runtime and realization in TM2

At a leaf sum entries over edge bits. An active call sums its fixed-bit residual graphs. For each, the determinant block identity computes local values by smaller calls or by the pointwise batched procedure below; (21) recovers the residual contraction. The guard thus makes induction on the edge count valid. The root has precision 1 and its value lies in $R_\ell$. Testing zero decides the modular prefix query.

Section 1 gives $M\le(6+o(1))n$, degree eventually at most $\lceil s^{.5001}\rceil$ and polylogarithmic pair multiplicity. Use trial division when root conditions or $M\le7s$ fail, only finitely often. The interpolation and packing lists and counts of local substitutions are polynomial. Entry evaluation costs $\exp(O(s^{9/10}))\operatorname{poly}(s,\ell)$ since $B\le s^{.493}$ and the determinant size is at most $2B$.

### Batched calls at depth one

For a fixed root group and packet weight vector, the desired array has one private packet-domain index per corresponding old packet vertex. Let $L_{\rm ext}$ be the log of the product of these domain sizes, bounded by root generation. In the depth-one labeling, impose constraints per active coordinate and symbol on the sum of item weights $\lceil\log_2|\mathcal D|\rceil$ over those vertices. All are on the packet side and each symbol event has probability $1/r$. Weights are $O(B_{\rm root})$ as each packet has $O(B_{\rm root})$ modes. Rounding and concentration add $O(P_{\rm root}+B_{\rm root}\Lambda^2)+o(L_{\rm ext})=o(n/\sqrt\Lambda)$. Each new group thus carries private log mass at most $L_{\rm ext}/4+o(n/\sqrt\Lambda)$.

Sections 3–6 hold pointwise in the private tuple. A recipe and its private index move together to one new group, while new packet recipes use only their bits and new internal modes. Pruning fixes bits without altering index dependence. For each node, fixed-bit assignment and internal weight vector, form child tables over incident modes and the child's private variables. Each entry is an ordinary depth-two call with these indices fixed. The log entry count adds only that group’s private mass to ordinary generation. Domain lookup uses the suffix counts.

For each depth-one weight vector choose the merge order backwards by deleting a minimum-degree group in the remaining graph, with weights $\lceil\sqrt{s_e}\rceil$. Forward, merge an accumulated set of size $k-1$ with the next singleton; the $4-k$ previously deleted groups are exterior. Sum the shared $X$ axis and append the sides' private variables to $Y$ and $Z$. Use the usual rectangular schedules except for the last merge, which places $Y,X,Z$ on the three axes of the further fixed shape of Section 6. Order the final array by the private tuple and accumulate the linear interpolation, bit and weight sums by sequential scans. A batched leaf or failed guard directly sums for each private tuple.

### Coefficient

Normalize log charges by $6\sqrt{A_\beta Z_\ast}\,n/\sqrt\Lambda$. The root local charge is at most $\sqrt{Q_0/\eta_0}+24/K+o(1)$. Each axis has normalized log at most $\sqrt{8/(9\cdot.1872)}+o(1)<3+o(1)$, so this includes the grid padding. The root external mass of one batched call is at most $\sqrt{(5/9)/\eta_0}<G=1.72271$. At depth one the internal coefficient per unit normalized link is at most $1/(6\sqrt{.1910})<D_1=.3814$, since the graph-size ratio is at most $1/3+o(1)$ and $2/r=1/2$.

For the $k$th merge, let $U$ and $V$ be the link sets inside the accumulated $k-1$ groups and inside the exterior, respectively. The five disjoint classes $X,Y,Z,U,V$ then have cardinalities
$$
 N=(k-1,(k-1)(4-k),4-k,(k-1)(k-2)/2,(4-k)(3-k)/2).
$$
Put $w_e=\sqrt{s_e/P^*}$, so $\sum_e w_e^2\le1$. Write $W$ for the vector of sums of $w_e$ in these classes. The backwards selection gives $W_X\le(2/k)(W_X+W_U)+o(1)$ by averaging degrees on the remaining $k$ groups. The total weight of edges left when $k$ groups remain is at least $k(k-1)/12$ times the original weight, since at each prior selection the minimum degree was at most $2/j$ of the weight on the $j$ groups then remaining and the products telescope. Hence $W_Y+W_Z+W_V\le f\sum W+o(1)$ for $f=1-k(k-1)/12$. These statements first hold exactly for the scaled rounded selection weights and then up to $o(1)$ for $w_e$, as $P^*\to\infty$ uniformly. Define $a=(1-2/k,0,0,-2/k,0)$ and $b=(-f,1-f,1-f,-f,1-f)$. The two inequalities are $a\cdot W,b\cdot W\le o(1)$.

For any of the eighteen permutations $(x,y,z)$ of $(1,1.001,0),(1,.835,.332),(1,.583,.668)$, the external contribution is at most $E=G((k-1)y+z)/4$. With $c=(x,y,z,0,0)$ the internal contribution is at most
$$
 D_1\left(\sum_{j=1}^5N_j\max(0,c_j-xa_j-tb_j)^2\right)^{1/2}+o(1)
$$
for any fixed $t\ge0$. Subtracting the two constraint multiples changes the upper bound by at most $o(1)$; replacing negative coefficients by zero and applying Cauchy–Schwarz gives this form. For the first two merges the rational witnesses give a combined charge below $1.7822$. Sort the eighteen triples lexicographically. The digits give $4t$ in that order.

| $k$ | $4t$ | $R$ |
|---|---|---|
| 2 | 332200000000000000 | 1.572 |
| 3 | 443322120100000000 | 1.769 |

Substituting gives $E<R$ and $D_1^2\sum_j N_j\max(0,c_j-xa_j-tb_j)^2<(R-E)^2$. These are rational inequalities using only the five displayed class sizes, the indicated digits and the three triples above. At the last merge $Y,Z$ contain only private variables, with log charges at most $3G/4<1.2921$ and $G/4<.4308$. The first degree constraint bounds $X$ by half the full link weight of the four groups, giving normalized charge at most $.3814\sqrt6/2<.4672$. Thus the further fixed shape of Section 6 has normalized work below $1.7822+o(1)$, by the padding rule and its rank bound. Interpolation and accumulation are covered by the external output size.

For deeper descendants the depth-one generation charge including private choices is at most $G/4+(1/3)\sqrt{(3/4)/.1910}<1.092$. Tail generation and final local charges together are at most
$$
 \frac{1}{6\sqrt{.077}}\max\left(\frac{\sqrt{11/36}}{1-.295},\,\sqrt{4/3}\right)<.694.
$$
Indeed the ratio is $(1/6)\sqrt{25/8}+o(1)<.295$ eventually, and the geometric sum plus terminal local term is bounded by the indicated maximum. The root calls each batched group once per weight vector, so descendant costs have no additional root generation factor. Leaf work adds only lower-order direct work to the output or generation charge. The root bound sets the largest charge because $\sqrt{.6/\eta_0}>1.786$ for $\eta_0<.1874$.

Thus the leading base-two coefficient bound for this member, using $\Lambda\ge L(n)$, is
$$
 c_j=\frac{6\sqrt{A_\beta Z_*}}{\ln 2}\left(\sqrt{.6/\eta_0}+24/K\right).
$$
The guard failures and all error estimates are for a fixed member and need no rate uniform in $j$.

The root packet-weight vectors and per-call orientation-pruning loops add $O(P_{\rm root}\Lambda+s\exp(-c\sqrt\Lambda)\log(\Lambda+2))=o(n/\sqrt\Lambda)$ to the log. The $O(\log\Lambda)$ depths and polynomial factors add $O(\Lambda\log(\Lambda+2))$ to the log. Leaf work adds $H=O(n/\Lambda^{11/20})=o(n/\sqrt\Lambda)$; entry routine cost adds $O(s^{9/10}+\log\ell)=o(n/\sqrt\Lambda)$. Prime tests, coefficient arithmetic and all modular passes add at most $O(n/\log(n+2))$ to the log. Prefix decisions and length slices account for a polynomial factor.

Use two finite-alphabet stacks for each logical stream, holding the nearest symbols on either side of its cursor at their tops. Each move transfers one symbol. The number of roles is fixed, including at most 66 link lists, group tables, matrix and graph scratch roles. Ring and control records have polynomial bit size in $s,\ell$.

Mark both cursor stacks at entry to a recursion frame. Operate above the marks, then erase the child's data and marks to restore the parent cursors without scanning parent records. Stage arguments and results in a fixed set of stacks with their own nested marks, copying arguments before hiding the parent and results before restoring it. The procedure charges these copies to the scans in the active frames. Erased data have at most the already charged write cost.

Graph arguments and control records have polynomial lengths. Stage the rank products using the same fixed streams, with all scans charged in Section 6. Clearing costs at most the writes.

Simulate each work tape by two finite-alphabet stacks holding its left part and current/right part nearest first, with missing symbols blank. Each read, replacement or transfer uses a bounded number of TM2 push, pop, peek, load, branch and goto commands. Use Boolean start and output stacks with identity equivalences. Popping reads encodeNat least significant first, with 0 empty. Handle 0 and 1 as specified, and push the output most significant bit first. Clear other stacks and reset control before halt for Mathlib's haltList. Simulation and cleanup cost a constant times the charged steps. Each fixed member works at all lengths.

### One uniform machine attaining the limiting bound

All parameters above are computable integers or rationals from $j$. Use the same finite program for all members, with their parameters represented in binary and their fixed rank identities produced by the stated terminating search. Neither the graph, the matrix layout nor the tape count uses a number of stream roles depending on $j$; polynomial, field, coefficient and rank data are represented in sequential records. The three axis and at most 66 link roles are absolute constants. For a fixed $j$, setup contributes an input-independent cost and the implementation just proved has worst-case time at most $2^{(c_j+o(1))n/\sqrt{L(n)}}$.

To remove dependence of the asymptotic thresholds on $j$, enumerate budgets $2^m$ for positive integers $m$. At budget $2^m$ run the family program separately for $j=1,\ldots,m$ on the same input, letting each run continue for at most $2^m$ native steps. Restart from its initial state each time. Return the first completed result. Every completed member is correct. The common sequential-stream machine can use a separate binary counter of length $O(m)$ for the cutoff, charging $O(m+1)$ per transition. Preserve one saved input copy and clear the timed run before starting the next one, with time $O(n+2^m(m+1))$ per trial. Thus all work through budget $2^m$ is at most $2^m\operatorname{poly}(n+m)$, including all initializations and cleanup. This machine halts since each fixed member does.

For any fixed $j$, once $m\ge j$ and $2^m$ bounds that member's time it must finish by budget $2^m$. Taking the least such power of two shows that the combined machine's leading limsup coefficient is at most $c_j$, since the polynomial overhead adds $O(\log(n+2))$ to the log for fixed $j$. This is true for every $j$. As $j\to\infty$, $\eta_0\to(2\log_2 6+1/6)^{-1}$, $K\to\infty$ and $A_\beta\to1/4$. With $Z_*=\pi^2/6$ the limit of $c_j$ is exactly $c_*$ above. This gives the claimed $2^{(c_*+o(1))n/\sqrt{L(n)}}$ upper bound for one machine, using its maximum actual time over each canonical input length. In particular $c_*<9.933$ by squaring with $\pi<3.141592654$, $\ln2>.6931471805$ and $\log_2 6<2.584963$. The arctangent bounds of Section 1 with 18 terms at $1/5$ and 8 terms at $1/239$ give the first inequality, and the logarithm series above at $2,3/2$ with 24 terms gives the other two.

## 8. Strict comparison with the accepted level-3 bound

The accepted result 24fc4739-7b64-40d2-869f-b251f6e412b5 has the exact class $2^{O(n/L(n)^\gamma)}$ with $\gamma=\log_2(12/11)/2<1/2$. Any function in the new class is eventually bounded by $2^{(c_*+1)n/\sqrt{L(n)}}$. Therefore the class is contained in the earlier class, and each function is little-o of the same $g(n)=2^{n/L(n)^\gamma}$ in the earlier class. Indeed $(c_*+1)n/\sqrt{L(n)}\le n/(2L(n)^\gamma)$ eventually.

## 9. Exact rank schedules from the polynomial tensor constraints

Use the algebraic closure $E$ of $\mathbb F_2$. We use Strassen's asymptotic spectrum duality theorem (*The asymptotic spectrum of tensors*, J. Reine Angew. Math. 384, 1988, Theorem 3.2). For a tensor $T$, $\inf_{j\ge1}\operatorname{rank}(T^{\otimes j})^{1/j}=\max_\phi\phi(T)$, where $\phi$ runs over normalized, restriction-monotone maps additive on direct sums and multiplicative on tensor products. Rank uses sums of pure tensors, so tensoring algorithms makes the infimum a limit. We derive the specific matrix bounds, following the polynomial argument of Amanov, van den Berg and Zuiddam (arXiv:2610.30054v1). A Laurent coefficient degeneration with regular image and target constant coefficient preserves $\phi$ inequalities: taking the $j$th tensor power and interpolating its decoded degree at $O(j)$ nonzero points gives a restriction of $O(j)$ direct copies. Taking $j$th roots eliminates this factor.

Write $P_{a,b}$ for polynomial multiplication of arrays of lengths $a,b$, with output length $a+b-1$. Its rank is at most $a+b-1$ by evaluation and interpolation. It is nondecreasing in each length under restriction by padding and discarding outputs. Fix a spectral point $\phi$. Let $p_i=\log_2\phi(D_i(2))$, where $D_i(v)$ has one-dimensional leg $i$ and is the identity pairing of dimension $v$ on the other two. Then $0\le p_i\le1$ by scalar restriction and rank, and $\phi(D_i(v))=v^{p_i}$ for each positive integer $v$. Indeed $D_i(v)\otimes D_i(w)=D_i(vw)$, and comparison of $v^k$ with the enclosing powers of 2 gives the equality as $k\to\infty$.

We need superadditivity on a partial direct sum, which shares leg 1 while its other two legs have disjoint sectors for each summand. Let $T$ be such a sum of $m$ summands $T_j$, and $p=p_1>0$. Tensor $T$ with $P_{m,m}$, whose coefficient locations have index $k=i+h$ with $0\le i,h<m$. On sector $j$ (indexed from zero) use degree weights $i^2$ on the first polynomial index, $j^2+2jh$ on the second, and $-2jk$ on the third. Multiplying coordinates by these powers of the formal parameter yields total degree $(i-j)^2$. At zero only $i=j$ remains, and relabeling $k=j+h$ separately in each sector gives $(\bigoplus_j T_j)\otimes D_1(m)$. Thus for $m$ isomorphic summands of value $v$ we have $(2m-1)\phi(T)\ge m^{1+p}v$, hence $\phi(T)\ge m^p v/2$. For arbitrary summands restrict $T^{\otimes N}$ to sequences of any fixed type $(n_1,\dots,n_m)$ in the second and third legs. Those summands are isomorphic by simultaneous factor permutations, with value $\prod_j\phi(T_j)^{n_j}$. Use the previous inequality, raise to $1/p$, and sum over at most $(N+1)^m$ types. The multinomial theorem and $N$th roots give
$$
 \phi(T)^{1/p}\ge\sum_j\phi(T_j)^{1/p}.
$$
This also applies after permuting the shared leg.

For a fixed $a$ consider $g(b)=\phi(P_{a,b})^{1/p_1}$ and $h(b)=\phi((23)P_{a,b})^{1/p_1}$ when $p_1>0$. They are positive, concave sequences. In fact the shared-left pair of length-$b$ products has invariant input subspace $(-zU,U)$ of arrays with $U$ of length $b-1$, with the corresponding invariant output subspace of the same form. The multiplication on these subspaces is $P_{a,b-1}$. On the quotients identify $(V,W)$ with $V+zW$, a surjection onto length $b+1$ on the right and $a+b$ on the output. Its kernel is exactly the stated subspace, and it commutes with multiplication by the shared left array. In bases of subspaces and complements the coefficient maps have triangular block form in the right and output legs. Scaling subspace coordinates against complement coordinates by opposite powers on the two legs kills the off-diagonal block and retains both diagonal maps. Thus the shared-left pair degenerates to $P_{a,b-1},P_{a,b+1}$ as a partial direct sum. Its original value is $2^{p_1}\phi(P_{a,b})$ since it is $P_{a,b}\otimes D_1(2)$. Superadditivity gives concavity; swapping right and output gives the same for $h$.

Also $g(3b+a-1)\ge2g(b)+h(b)$ and $h(3b+a-1)\ge2h(b)+g(b)$. To verify the underlying shared-left degeneration, put $s=a+b-1$, $t=s+b$ and encode two full right inputs of length $b$ and one middle right input of length $s$ by $V-z^tW+\epsilon z^bQ$. The resulting full source right length is $b+t=3b+a-1$. In its output the first $s$ coefficients give $AV$ modulo $\epsilon$, and the $s$ coefficients starting at $t$ give $-AW$ modulo $\epsilon$. Positions $s$ through $s+b-1$ contain only the shifted $\epsilon AQ$, giving coefficients $a-1$ through $s-1$ of $AQ$ after removing the factor. This middle map is $P_{a,b}$ with right and output exchanged, up to coefficient reversals, since its coefficient condition is $i+j=a-1+k$. All encodings and output maps act only on the last two legs. Applying superadditivity proves the inequalities.

The following growth calculation uses only those concavity and tripling inequalities. For integers $u,v,r,s\ge1$ set $m=\max(u+r,v+s)$ and $\lambda=(g(m)+h(m))/(2m+a-1)$. Every increment of either sequence before $m$ is at least $\lambda$, by concavity and averaging its later increments from $m$ to $3m+a-1$. With $A=g(u+r)$, $B=h(v+s)$ and $D=u+v+r+s+a-1$ this gives $A-g(u)\ge r\lambda$, $B-h(v)\ge s\lambda$ and $A+B\le\lambda D$. Weighted arithmetic-geometric mean and $1/A+1/B\ge4/(A+B)$ give
$$
 (g(u)/A)^{s/(r+s)}(h(v)/B)^{r/(r+s)}
 \le 1-\frac{4rs}{(r+s)D}.
$$

Fix positive integers $x_1,x_2,x_3$ and $S=\sum x_i$. For each permutation $\pi$ of the legs, let $\phi_\pi(T)=\phi(\pi T)$ and
$$
 G_n=\prod_{\pi}\phi_\pi(P_{nx_{\pi(1)},nx_{\pi(2)}})^{x_{\pi(3)}}\le(nS)^{2S}.
$$
Split $G_{n+1}/G_n$ by growing the first length and then the second. Since $P_{a,b}$ and $(12)P_{b,a}$ are isomorphic, reindex the first-length steps by $\pi\circ(12)$. This leaves two products of second-length growth factors, for fixed first length $a x_{\pi(1)}$ with $a=n,n+1$. In each product pair the permutations $\pi=(i,j,k)$ and $(i,k,j)$. Apply the growth calculation to the corresponding $g,h$ with fixed first length $a x_i$, starting lengths $nx_j,nx_k$, and increments $x_j,x_k$. The denominator $D$ is at most $(n+1)S$. Taking reciprocals and using $-\ln(1-y)\ge y$ yields a lower log growth of at least $4p_i x_jx_k/((n+1)S)$ for that pair. If $p_i=0$, the same bound is zero by monotonicity. Summing both products gives
$$
 \ln(G_{n+1}/G_n)\ge \frac{8}{(n+1)S}\sum_{i=1}^3 p_i\prod_{j\ne i}x_j.
$$
Sum in $n$, compare with the upper bound on $G_n$, and divide by $\ln n$ to obtain $4\sum_i p_i\prod_{j\ne i}x_j\le S^2$. Homogeneity and continuity extend it to positive real $x_i$.

For positive log axis lengths $l,m,s$, the matrix tensor is a tensor product of the three $D_i$ pairings and spectral log values are the corresponding weighted sums $lp_1+mp_2+sp_3$, after relabeling. Take $x_1=\sqrt{ms/l},x_2=\sqrt{ls/m},x_3=\sqrt{lm/s}$ to bound the sum by
$$
 F(l,m,s)=\frac{(lm+ls+ms)^2}{4lms}.
$$
For completeness, any spectral triple satisfies the three root grid conditions before taking floors. Put $q=\sum_i p_i$, which is at most $9/4$ by taking equal $x_i$. The linear conditions follow from $F(9/4,2,2)=169/36$ and permutation. For the squared condition suppose $q>0$ and take $x_i=(q-p_i)/(2q)$, which have sum 1. The quadratic spectral constraint then reads
$$
 q\sum_i p_i^2+3p_1p_2p_3\le q^2.
$$
Write $v_i=p_i-q/3$ and $D=\sum_i v_i^2$. The product $v_1v_2v_3$ is at least $-qD/18$. Indeed a negative product has one negative coordinate $-w$ for $w\le q/3$ and two nonnegative coordinates summing to $w$, with product at most $w^2/4\le D/6$. Expanding the product of the $p_i$ gives at least $q^3/27-2qD/9$. Substitution yields $D\le3q-4q^2/3$, hence $\sum_i p_i^2\le3q-q^2$. Therefore $4\sum_i p_i^2+9q\le21q-4q^2\le27$, using that this polynomial increases up to $9/4$. If $q=0$ it is immediate. Each of the three conditions is downward closed on nonnegative coordinates, as needed for floors.

It suffices to use rational fixed shapes with integer exponents by a common rescaling. For square axes the bound is $9/4$. The thin and intermediate values are $F(1,1,1/2)=2$ and $F(1,1,3/4)=25/12$. For the further integer triple $(12921,4672,4308)$ direct rational substitution gives $F<17822$. Applying spectral duality to the tensor with these axis powers of two gives exact rank below the thresholds of Section 6 on large fixed powers. Tensor and pad to find a common base $b=2^{20k}$ for all the shapes in Section 6, with coefficients in a finite binary extension. Every tensor rank here is for the matrix coefficient identity $\sum_{i,j,k}x_{ij} y_{jk} z_{ki}$, so a decomposition produces precisely the required bilinear schedule. Flattening on the leg incident to the two largest axes gives their product as a lower bound, since its rows have disjoint nonempty supports.
