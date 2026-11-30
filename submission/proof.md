# Deterministic factoring with geometrically spaced binary interpolation slots

Let $L(n)=\log_2(n+2)$, with $n$ the input length under Computability.encodeNat. We show that a single deterministic finite-alphabet Mathlib TM2 computes Nat.minFac on every natural input in time $O(2^{11.61 n/\sqrt{L(n)}})$. The encodings are both Computability.encodeNat. Here the exponent coefficient is the fixed decimal $11.61$, and the leading multiplicative constant is unrestricted. All logs have base 2 except the natural logarithm $\ln$.

Shunia (Hexagon 2610.00711v1) obtains the square-root-log rate from a Fourier reduction and the contraction in Appendix D of OpenAI’s October 25, 2026 ETH manuscript.

## 1. From a divisor-prefix query to a small-interaction network

For $N\ge2$ of length $n$, use $n$-bit fixed-width words for potential divisors, and at each prefix decide whether a divisor greater than 1 matches. Follow a 0 choice if it has an extension, otherwise 1. This finds the least divisor greater than 1, because these words are in numeric order and $N$ gives an initial witness. That divisor is prime, since every proper factor greater than 1 of a composite divisor would also divide $N$. Return 2 and 1 for inputs 0 and 1.

We use a weighted count to decide a prefix. Let $S_N$ be the set of eligible divisors for the prefix. With $h=\max(1,\lfloor\log_2(n)/2\rfloor)$, we have
$$
|S_N|\le K=2^{\lceil n/h\rceil+2^h\lceil\log_2(n+1)\rceil},
\qquad \log_2 K=O(n/\log(n+2)).
$$
Indeed each prime below $2^h$ gives at most $n+1$ exponent choices. For the other primes the sum of exponents is at most $n/h$, and every exponent $b$ contributes at most $2^b$ choices. A nonzero difference of two distinct elements has fewer than $n+1$ prime divisors, all at least 2. Thus at most $nK^2$ primes have a collision on $S_N$.

Enumerate the first $nK^2+1$ primes by deterministic trial division. The central binomial coefficient is at least $4^m/(2m+1)$, since the $2m+1$ binomial coefficients sum to $4^m$ and the middle one is maximal by their successive ratios. It is at most $(2m)^{\pi(2m)}$, since the exponent of prime $p$ in $\binom{2m}{m}$ is the sum of $\lfloor 2m/p^j\rfloor-2\lfloor m/p^j\rfloor$ over $j\ge1$, each summand at most 1. This gives $\pi(2m)=\Omega(m/\log(m+2))$. Thus the maximum prime $\ell$ enumerated and total work are $2^{O(n/\log(n+2))}$, using for example a cutoff quadratic in the number of requested primes for all sufficiently large $n$.

For each prime $\ell$ use the algebra $R_\ell=\mathbb F_2[Z]/(Z^\ell-1)$ and sum $Z^d$ over $d\in S_N$, with exponent reduced modulo $\ell$. An empty set gives zero for all primes, and a nonempty set gives a nonzero result for at least the collision-free prime, since the distinct monomials $1,\ldots,Z^{\ell-1}$ are a basis. The exponent weight splits as a product of the first operand's local digit weights. Hence this weighted count uses the same network graph, producing a tensor value in $R_\ell$ at each valid local assignment and zero on failure. Multiplication and addition in $R_\ell$ take polynomial time in $\ell$.

Partition each query into slices of exact positive operand lengths $i,j$ with $i+j\le n+1$. This inequality holds since $xy\ge2^{i+j-2}$ and $N<2^n$. At most $n^2$ slices suffice. Require the first operand length at least 2, excluding 1. Enforce the prefix and exact lengths in the local digit checks. Sum the slice values in $R_\ell$ for each prime.

Put $\lambda_0=\lfloor L(n)\rfloor$ and choose the least power of two $J\ge4$ with $J\lambda_0^2\ge n$. Write $J=A_1A_2$ for near-equal powers of two with $A_1\ge A_2$, and let $b=\lceil(n+1)/(J-1)\rceil$, $B=2^b$. The two base-$B$ digit arrays have lengths at most $\lceil i/b\rceil,\lceil j/b\rceil$, whose sum is at most $\lceil(i+j)/b\rceil+1\le J$. Pad both to $J$. Let $\omega=\cos(2\pi/J)+\mathbf i\sin(2\pi/J)$. Orthogonality $\sum_{u=0}^{J-1}\omega^{eu}=0$ for $e\not\equiv0\bmod J$ follows from the geometric sum formula. It gives inverse transform with $\omega^{-1}$ and normalization $1/J$; this inverse sends the coordinatewise product of forward transforms to cyclic convolution. The support length bound excludes wraparound, so the integer convolution has coefficients $\mathrm{coeff}_j$ with $0\le\mathrm{coeff}_j\le J(B-1)^2$.

Use exact signed dyadics with grids $t=2^{-p}$, $p=b+20\log_2 J+20$, and $\eta=2^{-10\log_2 J-10}$. Precompute dyadic $W_e$ within complex error $t^2$ of $\omega^e$, with subscripts modulo $J$. Compute $\pi/4=4\arctan(1/5)-\arctan(1/239)$: tangent addition gives tangent 1 and the angle is in $(0,\pi/2)$. Integration of the geometric series gives the arctangent series with error at most $|x|^{2s+1}$ after $s$ terms. Use $32p+100$ terms and the same Taylor degree for sine and cosine at the computed angles, bounded by 8. The dominating exponential terms $8^j/j!$ start at most $2^{48}$ at $j=16$ and subsequently decay by at least $1/2$ each step. Both the $\pi$ error and Taylor remainder are below $2^{-2p-20}$; angle propagation costs at most twice the $\pi$ error by the derivative bound. Rounding each component to mesh $2^{-2p-10}$ still gives total error below $t^2$. Rational powers and factorials have polynomial bit size and arithmetic cost.

Write a digit index as $r+A_1s_0$ and a transformed index as $k=u+A_2v$, for $r,v\in[0,A_1)$ and $u,s_0\in[0,A_2)$. Then
$$
 \omega^{(r+A_1s_0)(u+A_2v)}
   =\omega^{A_1s_0u}\omega^{r(u+A_2v)}.
$$
For each operand a first gate for each $r$ represents the partial transform values
$$
 F_{r,u}=\sum_{s_0=0}^{A_2-1} d_{r+A_1s_0}\omega^{A_1s_0u}.
$$
Since the digits are real, $F_{r,-u\bmod A_2}=\overline{F_{r,u}}$. Use a single middle gate per orbit of $u\mapsto -u\bmod A_2$, with the smaller orbit representative $u$. Each $F_{r,u}$ at a two-element orbit is sent as a pair of real dyadics on grid $t$, and at a singleton send only one real dyadic. The canonical value is computed by using $W_e$ in the displayed sum, retaining only the real part for a singleton, and rounding each retained component down to a multiple of $t$. Round down throughout with a fixed signed integer encoding, including a unique encoding for zero. Reconstruct the other orbit value by conjugation. The error of any reconstructed complex value is at most $JBt^2+2t<3t$, since the projection at a singleton cannot increase distance from the true real result. Its magnitude is at most $JB+1$. Thus $2b+O(\log J)$ bits per real field suffice, counting the sign, integer range and fractional grid.

A first gate reconstructs the tuple and applies its partial inverse with $W_e$ and normalization $1/A_2$. Round real parts to nearest integers with fixed tie-breaking. Error on canonical fields is at most $6t+JBt^2<1/4$. Check legal range, exact lengths, leading bits, prefix and padding, then re-encode those digits and compare every field. This forces image membership and gives unique decoded digits. The first operand contributes $Z^{v_r\bmod\ell}$ with $v_r$ its base-weighted local value, and the other contributes 1.

For its representative $u$, the middle gate computes all full transform values at $k=u+A_2v$ for both operands by summing the partial values multiplied by $W_{rk}$ over $r$. Each true full transform has magnitude at most $JB$, and each approximation has error at most $J(6t+JBt^2)\le7Jt$, with magnitude at most $2JB$. Products of approximations have error at most $21J^2Bt$. Let $P(k)$ be the exact product of the two full transforms. For each $r$, the middle gate then uses these products to approximate the inverse partial value
$$
 G_{r,u}=\sum_{v=0}^{A_1-1} P(u+A_2v)\omega^{-r(u+A_2v)} .
$$
The pointwise products of the true transforms obey $P(-k)=\overline{P(k)}$. Negation of $k$ permutes the summation indices for the opposite orbit, giving $G_{r,-u\bmod A_2}=\overline{G_{r,u}}$, and $G_{r,u}$ is real on singleton orbits. Using $W_e$ in the inverse factors, the unrounded error is at most
$J(42J^2Bt+J^2B^2t^2)\le43J^3Bt<\eta$.
Round each transmitted component down to grid $\eta$, retaining only a real part at a singleton, and require the outgoing fields to equal these deterministic results. The error is then at most $3\eta$. The true magnitude is at most $J^3B^2$, so $2b+O(\log J)$ bits per transmitted real field suffice. All approximations within a gate can be added and multiplied at their exact dyadic scales until the specified final rounding.

At $r$, reconstruct conjugate partners and round the real part of $(1/J)\sum_u G_{r,u}\omega^{-A_1s_0u}$ evaluated using the dyadics and $W_e$. Error is at most $6\eta+J^3B^2t^2<1/4$, so the result is the exact coefficient at $r+A_1s_0$.

Let $F_0$ be the largest power of two at most $\lfloor L(n)\rfloor$, capped at $A_1$. Compute it using the corresponding bit lengths. This power of two divides $A_1$. Merge $F_0$ neighboring final gates at a time, ordering them by the residue class $r$ in digit indices $r+A_1s$. Each resulting gate computes all coefficients in its union of intervals of length $F_0$ using the same inverse formulas. Within each interval, propagate the supplied incoming carry using quotient and remainder on dividing $c_j+\mathrm{coeff}_j$ by $B$, require every remainder to equal digit $j$ of $N$, and compare the final carry with the boundary field. Hardwire $c_0=c_J=0$. Because $B+(B-1)^2<B^2$, the carry bound $c_j<JB$ holds by induction, so $b+\log_2 J$ bits suffice per boundary field. Summing the carry equations weighted by $B^j$ telescopes to $xy=N$. For fixed operands, transform fields and then carries in increasing digit order are unique. Conversely a satisfying edge assignment decodes uniquely to the operands via the inverse first stages and must satisfy the product and slice constraints.

Put first and final gates on one side and middle gates on the other. Subdivide each carry bit with one equality vertex on the other side. For sufficiently large $n$, $F_0<A_1$ and consecutive intervals belong to different final gates; use trial division for the finite exceptions. Counting real fields, for each $r$ there are exactly $A_2$ first values per operand and exactly $A_2$ inverse partial values, because a two-element orbit uses two real fields and a singleton one. Thus the three sets of transform fields use $3J(2b+O(\log J))$ bit edges. Including carries, the graph has
$$
 3J(2b+O(\log J))+2(J/F_0-1)(b+\log_2 J)\le6n+o(n)
$$
bit edges. Indeed $J=\Theta(n/\log^2(n+2))$, $Jb\le n+O(n/J+J)$, and $F_0\to\infty$. Each first gate or final gate before merging has at most $O(A_2(b+\log J))$ incident bits. A middle gate receives from both operands and sends to all final gates, with at most two real fields per original gate pair, hence has at most $O(A_1(b+\log J))$ incident bits. Merging $F_0$ final gates and adding carries leaves maximum degree $O(F_0(A_1+A_2)(b+\log J))=O(\sqrt n(\log(n+2))^2)$ and parallel-edge multiplicity $O(F_0(b+\log J)+2)=O((\log(n+2))^3)$. A carry vertex has degree two. Graph construction and tensor predicates use polynomial bit time in $n,\ell$. Fourier operations are only an exact integer-arithmetic implementation of the local product check, separate from the characteristic-two coefficient ring used for the contraction.

## 2. Contraction goal and choice of parameters

We contract a bipartite graph with at most $Cs$ bit edges, maximum degree at most $\Delta=\lceil s^{5001/10000}\rceil$, a depth-dependent parallel-edge multiplicity bound given below, and polynomially many vertices, for $s=n+2$ in this application and a fixed $C$. Use $\Lambda=\lceil\log_2 s\rceil$ and $e=4\Lambda$. As coefficient field inside the ring use $\mathbb F_{2^e}$, constructed by enumerating degree-$e$ monic binary polynomials and testing divisibility by every monic polynomial through degree $\lfloor e/2\rfloor$. This costs polynomial time in $s$. To see existence, the distinct roots of $X^{2^e}-X$ form a field with $2^e$ elements by closure under addition, multiplication and nonzero inversion. Elements generating a proper subfield have degree $d\mid e$ with $d\le e/2$ and satisfy $X^{2^d}-X=0$. The sum of these root counts for $1\le d\le e/2$ is below $2^e$, so an element of degree $e$ exists.

Set $k=\mathbb F_{2^e}[Z]/(Z^\ell-1)\supset R_\ell$, $O=k[[\tau]]$, $O_p=O/(\tau^p)$. Formal identities may use $k((\tau))$. Divide only by scalar series: remove their known valuation and invert the remaining unit coefficient by coefficient by forcing its product to 1. Distinct $\mathbb F_{2^e}$ nodes have unit differences, allowing Lagrange interpolation in $O_p$. Coefficient arrays in $Z,\tau$ and the field basis give polynomial bit cost in $s,\ell$ for all polynomial precisions used below.

A call has a graph and target precision $p$. Each tensor is stored as an entry recipe tagged with its creation precision. Evaluate entries there and lift as the unique polynomial representative below that precision, then reduce at the requested precision. Precisions increase along descent, so these are also the prescribed coordinate lifts at each call.

Let $H=\lceil s/\lfloor\Lambda^{11/20}\rfloor\rceil$ and $v=\lceil\Lambda^{1/4}\rceil$, computed by integer power comparisons. Directly sum when $M\le H$. Use group counts $9,9,12,12,\ldots$. At the root set $Y=\eta_0=.1546$, $u_0=\lfloor Y\Lambda\rfloor$, $a_0=u_0+v$. For a root interpolation node of valuation index $i_0<u_0$, record $y=i_0/\Lambda$ and choose the depth-one values
$$
 \eta_1=.1307+.154 y,\qquad u_1=\lfloor\eta_1\Lambda\rfloor,\qquad
 a_1=a_0-i_0+u_1+v .
$$
At a depth-one node of valuation index $i_1<u_1$ record $z=i_1/\Lambda$ and use
$$
 \eta_2=.0983+.116 y+.132 z,\quad a_*=a_1-i_1,\qquad
 u_d=\lfloor\eta_2 2^{-(d-2)}\Lambda\rfloor,\quad
 a_d=a_*+\sum_{2\le k\le d}(u_k+v)\quad(d\ge2).
$$
In each call set $u=u_d$, $a=a_d$, $B=2^a$, $\kappa=r^u$, $D_0=\kappa^2$. Label only the active positions $0$ through $u-1$. The remaining $a-u$ bits are free copy indices. The shrink guard is $(1001/1000)(2/r)$, at most $1001/6000$ in the tail. Thus active depth is at most $(11/20)\log\Lambda/\log(6000/1001)+O(1)$. Since $(6000/1001)^{10}>2^{11}$, $u\ge\sqrt\Lambda$ eventually uniformly, and the reserves sum to $o(\Lambda)$.

The analysis uses the trapezoid $0\le y\le Y,\ 0\le z\le\eta_1(y)$. Put $A_1=Y-y+\eta_1$, $A_*=A_1-z$ and $A_\infty=A_*+2\eta_2$. They bound copy exponents up to uniform $o(1)$. Take $\xi_9=.12,\xi_{12}=.09$. The required pair bound is $\lceil s^{.001}\rceil$ at the root. At positive depths use its maximum with $2^{a_{d-1}-u_{d-1}+\lfloor\xi_{r_{d-1}}u_{d-1}\rfloor}$ based on the actual parent packet, proved below. Use $\log 9<3.170,\log12<3.585$ by integer powers. The degree exponent is at most $.5001+\max(3.170Y,3.170\eta_1,3.585\eta_2)<.994$. For pair errors at depths 0, 1, 2 use
$$
2(3.170)Y+.001,\quad 2(3.170)\eta_1+.12Y,\quad
2(3.585)\eta_2+Y-y+.12\eta_1;
$$
later use $3.585\eta_2+A_\infty$. These also dominate the alternatives using $.001$. The rounding exponents at depths 0, 1, 2 and later are bounded by $6.46Y$, $Y-y+6.46\eta_1$, $A_*+7.26\eta_2$, and $A_\infty+6.26\eta_2/2$, respectively. These come from Section 3's rounding bound. All displayed bounds are affine on the trapezoid, so their maxima are bounded at the four corners. Substitution gives $A_\infty<.483$, pair exponents below $.9992$ and rounding exponents below $.9995$. Since $2\eta_2>z$ we have $A_1<A_\infty$. Thus $B\le s^{.483}$ eventually and both degree and pair errors are $o(M)$, including polylog factors, since $M>H$. Test the degree and pair bounds, $u\ge2$, $2B\le\Delta$, $MB^2+1\le2^e$ and the padding guards, and revert to direct sum on failure. Uniform margins confine failures to finitely many root lengths.

## 3. Packing the edges by vertex labels and slot numbers

Label vertices by $\{0,\ldots,r-1\}^u$, with $\kappa=r^u$ possible labels. We bound the load of every ordered pair of endpoint labels by choosing the two sides' labels in sequence.

We first give a weighted labeling lemma. For a finite set of items, consider $L_0\ge1$ constraints. Each names a label from the $\kappa$ labels and weights $c_j$ on all items $j$, with $0\le c_j\le B_\ast$ integral and $B_\ast\ge1$. Each constraint can have its own $B_\ast$. We want to upper bound the sum $X$ of weights of items assigned its named label. Under independent uniform labels its mean is $\mu=\sum_j c_j/\kappa$. For a rational $0<\varepsilon\le1$, put $\lambda=\lceil\log_2(L_0+2)\rceil$ and in this constraint set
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
where the last bound uses $\ln z\ge\varepsilon/(8B_\ast)$ and the floor error at most 1. The whole initial potential is below 1. A conditional term is $z^{-h_\ast}$ times the product of $1+(z^{c_j}-1)\Pr(j\text{ gets the named label})$ over items, since the unassigned items are independent. The probabilities are $0,1,1/\kappa$, and the expected factors are exact rationals. Enumerate each next label and choose one minimizing the potential, which by averaging does not increase. At the end $X>h_\ast$ in any constraint would make its term exceed 1. All counts, weights and exponents in the application are polynomial in $s$, and rational multiplication and comparison have polynomial bit costs, including the lengths of products across the polynomially many constraints.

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
The last error is uniform. Let $J_0$ be the maximum ordered class load, so $J_0\le(1+o(1))M/D_0$. The unordered descriptor of a class has $h$ equal coordinates. Under the uniform count of ordered classes, $h$ is binomial with parameters $u,1/r$. The fraction with $h>\xi_r u$ is at most $[z^{-\xi_r}(1+(z-1)/r)]^u$. Use $z=11/10$ at $r=9$ and $21/20$ at $r=12$; the brackets are strictly below 1 since $(91/90)^{25}<(11/10)^3$ and $(241/240)^{100}<(21/20)^9$. Since $u\ge\sqrt\Lambda$ and each class has at most $J_0$ edges, there are $O(M\exp(-c\sqrt\Lambda))$ edges in those descriptors for a fixed $c>0$.

Enumerate assignments to these edges, fixing their bits at both endpoint tensors and deleting them before deformation. Sum the results. This partitions the exact contraction, preserving creation precision by inserting fixed port bits into each original entry recipe. This uses polynomial work and storage per trial beyond its contraction. Keep the original $M$ as the size parameter in this call. Each trial retains $M-o(M)$ real edges.

Pack only descriptors with $h\le\xi_r u$. Such a descriptor has $2^{u-h}$ orientations. Pad its ordered classes to $J_0$ rounded up to a multiple of $2^{a-u+h}$, the number of slots per orientation in a packet. The active unequal-coordinate bits specify orientations, with 0 placing the smaller label on the row side. Equal and inactive bits are free copies. Use each real edge's slot at both ports. The number of retained descriptors is at most
$$
 2^{\xi_r u}\bigl(r(r-1)/2+r/2\bigr)^u
 =2^{\xi_r u}(r^2/2)^u.
$$
Indeed weighting each equal coordinate by $1/2$ gives a sum of $(r^2/2)^u$ over all descriptors, and each retained descriptor has weight at least $2^{-\xi_r u}$. The rounding excess is below $B$ times this bound. The base slots contribute at most $D_0J_0$ total, and at most $D_0J_0/r$ per active coordinate and symbol on each side. It follows that $PB=(1+o(1))M$, and each symbol count is at most $(1+o(1))M/r$. Check $PB\le(1001/1000)M$ and each per-symbol count at most $(1001/1000)M/r$. If they fail, directly sum the residual graph. The strict margins imply these exceptions only for finitely many root sizes.

## 4. Deforming the wire equalities

Fix $\beta=256$. For the current slot width $a$, put $b_i=\beta^{a-i}$ for $0\le i\le a$, $\sigma_0=0$ and $\sigma_{i+1}=\sigma_i+b_i$. Encode the binary digits $x_j$ of a slot as $\bar x=\sum_j x_j\tau^{\sigma_j}$. Set $S=\{\bar x:0\le x<2B\}$, $S_0=\{\bar x:0\le x<B\}$ and $\alpha=\tau^{\sigma_{a+1}}$. The least nonzero bit $i$ of a grid point is its valuation index, with actual valuation $\sigma_i$. The exponents are polynomial in $s$ since $a=O(\Lambda)$ and $\beta$ is fixed. Let $C(T)=\prod_{q\in S_0}(T-q)$ and set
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

For $0\le l<u$ choose nonnegative integer slopes $d_l$. At the root and depth one respectively let $d_l=\lceil PB x(l/\Lambda)/(8\Lambda)\rceil$, using
$$
 x_0(y)=Y^{-1}-1.1Y+.0003+2.2y,\qquad
 x_1(y,z)=\eta_1(y)^{-1}+2.3(z-\eta_1(y)/2)+.001.
$$
At depth one the first argument $y$ stays fixed. At deeper calls take all $d_l=\lceil PB/(8(u-1))\rceil$. Define $m(i)=\sum_{i\le l<u}d_l$ and zero outside that support. Use nodes $t\ne0$ of valuation index $i$ with $m_t=m(i)>0$. With $D_t=B/2^i$ take
$$
 p_t=p+D_t\sum_{j=1}^{a-i}\frac{\sigma_{i+j}-\sigma_i}{2^j}\bigl(m(i)-m(i+j)\bigr)+8M b_i. \tag{20}
$$
The jet count is $B\sum_{l<u}(2-2^{-l})d_l$. At the first two depths its ratio to $PB^2/4$ is at least the integral of the displayed slope over $[0,\eta_d]$ plus $o(1)$ by the arithmetic series formula and $\sum_l2^{-l}=2$. The integrals equal $1+.0003Y$ and $1+.001\eta_1$, respectively. Below those depths the count exceeds $PB^2/4$ by $\sum_{l<u}(2-2^{-l})>2(u-1)$. In all schedules $m_t\le4M$ eventually from their bounded normalized slopes and $PB=(1+o(1))M$. Check jet count and this bound, using direct sum on failure. Set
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

For each $t$, interpolate $F(t+\alpha z)$ at $\lfloor PB^2/4\rfloor+1$ distinct constants from $\mathbb F_{2^e}$. Their pairwise differences are units even with the extra coefficient variable $Z$. There are enough points for large $s$ because $PB\le(1+o(1))M$ and $B\le s^{.483}$, so the degree bound is below $s^4-1$. The next section computes each local value by recursion.

Write $\lambda=1/(2\beta)$ and $K_\beta=(2-\lambda)/(1-\lambda)^2$. Divide the loss term of (20) by $D_t b_i$. Its coefficient on $d_{i+l}$ is at most $\sum_{j>l}2^{-j}\sum_{h<j}\beta^{-h}$. The sum of these coefficients over $l\ge0$ is
$$
 \sum_{j\ge1}j\,2^{-j}\sum_{h<j}\beta^{-h}
 =\sum_{h\ge0}(h+2)\lambda^h=K_\beta.
$$
Their first moment is finite by geometric decay. Thus at depths zero and one the affine slope formula bounds this loss by $D_t b_i[K_\beta PB x_d/(8\Lambda)+O(PB/\Lambda^2+1)]$. Below them use the constant slopes to get the corresponding bound with $x_d/\Lambda$ replaced by $1/u$. Set $U=\Lambda/x_d$ at the first two depths and $U=u$ later.

The inherited precision is bounded by $s\Lambda^{O(1)}$ times the largest previously used $D_t b_i=(2\beta)^{a-i}$. At the first transition the new $a-u=a_0-i_0+v$, and at the second $a-u=a_1-i_1+v$ with $a_1-i_1\ge a_0-i_0+v$. Subsequently the packet exponents increase and each new $a-u=a_{\rm parent}+v$. The largest earlier power is therefore smaller than the current $D_t b_i$ by at least $(2\beta)^v$. At the root $p=1$. Since $M>H$, the inherited term and $8M b_i$ are $o(MD_t b_i/U)$. Consequently the normalized precision has uniform bound
$$
 \frac{p_t}{b_i}\le P^*=(K_\beta/8+o(1))MD_t/U.
$$
The unnormalized precisions are polynomial since $(2\beta)^a=s^{O(1)}$.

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

For any specified mode subsets on one group's incident links, the child graph keeps each existing vertex in that group with all its real incident ports and creation-precision entry routine. Discard the old edges. In the new bipartition put every retained old vertex on one side and one new vertex per relevant packet on the other. For each original port in this group, place a bit edge between its retained vertex and its packet vertex. Its entry is the group's block determinant for the selected local bits and prescribed modes. Use zero for rectangular blocks. If the number of sourced modes exceeds the selected original columns, or the number of targeted modes exceeds the selected original rows, the block determinant is zero by its lower-right zero rectangle. Otherwise the block has size at most $2B$; evaluate it directly by the permutation formula in time $\exp(O(B\log B))$ times a polynomial in $s,\ell$, and in polynomial storage in $s,\ell$. Isolated scalar packet tensors implement blocks with no original ports. The real ports are exactly the same as in the prior grouping, so old degrees are preserved and every new packet vertex has degree at most $2B$. Each child has at most $(1+o(1))2M/r$ edges and at most $(1001/1000)(2/r)M$ for the certified padding bound.

A retained vertex has a fixed label and original side, so within any packet its label fixes the opposite label from the unordered descriptor. Its incident slots at that packet all have the same orientation, at most $2^{a-u+h}\le 2^{a-u+\lfloor\xi_r u\rfloor}$. This proves the parallel-edge bound for the next call.

For a fixed global mode subset, the sum over real bits in (19) therefore splits exactly into the product of the $r$ child contractions, by the packet block formula and the old tensors remaining within their groups. Summing these products over mode subsets of total weight below $p_t$ gives the local value.

At $p'=p_t$ enumerate exact weights $w_e$ for the at most 66 links with sum below $p'$, at most $(p'+1)^{66}$ vectors. For each link list its exact-weight subsets by traversing inclusion decisions, pruning excess weight and checking equality at leaves. Each visited prefix completes to a subset of weight at most $w_e$ by excluding all later items, so its total traversal costs at most a polynomial factor per such subset. Skip vectors with an empty list. Subset indices have polynomial bit length since the number of modes is polynomial.

Tabulate each group's child contraction over the Cartesian product of its incident lists. It depends only on those modes. The combined weight is below $p'$, and at most $r-1$ links are involved. Thus the per-index count used for branching and initial lists is $(Q_{\rm tab}+o(1))M/D$, $Q_{\rm tab}=4(r-1)/r^2$. Iterate lexicographically with one sequential stream per list and rewind inner loops. Each emitted cell costs polynomial bookkeeping, including rewinds since all lists are nonempty.

Use a binary tree on the groups. A node table sums its internal links and retains boundary indices. For sibling sets $A_0,B_0$ and exterior $C_0$, let $X_0,Y_0,Z_0$ be the links across $A_0B_0,A_0C_0,B_0C_0$, respectively. An axis index is a tuple from its link lists, the empty axis yielding a singleton. Merge as $U[y,z]=\sum_x A[x,y]B[x,z]$. This sums exactly the newly internal links. The root is a scalar; sum it over weight vectors to recover the entire surviving mode sum.

For axis sizes $N_X,N_Y,N_Z$, multiply over $O_{p'}$. Section 9 proves that a fixed $b=2^{10k_0}$ admits exact rank below $b^{2.389}$ for $(b,b,b)$ and below $b^{2.002}$ for $(b,b,b^{3/10})$. Dovetail over $k_0$, finite extension fields and candidate decompositions, comparing coefficients exactly and testing thresholds by integer powers. The existence proof makes this a fixed finite setup independent of the input.

The common finite coefficient extension $E_0/\mathbb F_2$ transfers the exact coefficient identities to $O_{p'}\otimes E_0$, over $\mathbb F_2$. Use its fixed basis containing 1 at constant overhead per ring operation; the result lies in the coordinate of 1. Permuting axes just relabels the tensor factors.

Let $e_L\ge e_M\ge e_S$ be the natural logs of the axis sizes. Pad the middle axis to $b^j$ for least suitable $j$, tile the largest with the same block side and pad its last tile. Pad the shortest to $b^{(3j+7t)/10}$ for least suitable $0\le t\le j$. Use $t$ square and $j-t$ thin levels of the fixed schedules. At depth $h$, every array has at most $b^{2(j-h)}$ entries. For each rank term sweep the fixed aligned block streams to stage the two linear input forms, recurse, then sweep the result and output blocks to add its contribution. Each rank is at least $b^2$ by flattening on the two long axes (Section 9). Hence at every layer the number of accessed records is bounded up to a constant by the product of all ranks; $j$ and the bit lengths of indices are polynomial in $s$.

Sort each input by its needed block layout using integer quotient and remainder. Per tile the scan, rewind and accumulation costs are at most a constant times the product of its two largest padded dimensions, covered by the rank product. If the long tiled axis is summed, retain the output tile and accumulate. Otherwise stream output tiles and rewind the shared input per tile. Sorting uses sequential merges of adjacent runs with stream roles exchanged and run lengths doubled each pass, $O(K\log(K+2))$ moves for $K$ records. Keys and counters are polynomial in $s,\ell$, so this only changes polynomial factors.

Writing $d_0=2.002$, $w_0=2.389$, the natural logarithm of the arithmetic charge is bounded up to polynomial accounting by one of
$$
 e_L+(d_0-1)e_M,\qquad
 e_L+\left(d_0-1-\tfrac3{10}c\right)e_M+c e_S,
 \qquad c=\frac{w_0-d_0}{7/10}.
$$
The first is the thin case $t=0$. In the mixed case, the sum of log ranks per block is at most $d_0 j\ln b+(w_0-d_0)t\ln b$. Substitute $j\ln b=e_M+O(1)$ and $t\ln b=(e_S-(3/10)e_M)/(7/10)+O(1)$, using the least-integer rounding. Tiling adds $e_L-e_M+O(1)$. The additive constants depend only on $b$.

Put $Z_\ast=\sum_{j\ge1}j^{-2}$ and $A_\beta=K_\beta/(4k_\beta)=1023/4088$. For $Q M/D$ modes of each index, the log count of subsets with normalized weight (weight divided by $b_i$) at most $\mathcal W$ is at most
$$
 \theta\mathcal W+Q(M/D)\sum_j\ln(1+e^{-\theta w_j/b_i}).
$$
This follows by overcounting each eligible subset with the product exponential weight. Extend the normalized expression to all $j\ge0$ by its floor formula. Since $w_j/b_i\ge k_\beta j-O(1)$ uniformly, the sum is at most $(1+o(1))Z_\ast/(2k_\beta\theta)$ as $\theta\to0$. Indeed, the decreasing function $\ln(1+e^{-x})$ has integral $Z_\ast/2$ by subtracting the logarithm series at $x$ and $2x$. A Riemann sum at any slope $k_\beta-\varepsilon$ bounds the tail after a fixed head; then take $\varepsilon\to0$.

For generation use $\mathcal W=P^*$ and $Q=Q_{\rm tab}+o(1)$. The optimizing $\theta$ is of order $\sqrt U/D$ and tends uniformly to zero. Substitution yields $(\sqrt{A_\beta Q_{\rm tab}Z_\ast}+o(1))M/\sqrt U$. At a fixed exact link weight vector let $s_e=w_e/b_i$ be its normalized link weights, with sum below $P^*$. The log size of a link's domain is at most
$$
 2\sqrt{(M/D)Z_\ast/(2k_\beta)}\,(2/r)\sqrt{s_e}+o(M/\sqrt U).
$$
The optimizer tends uniformly to zero on weights above $\varepsilon P^*$ for fixed $\varepsilon>0$; below that cutoff the bound at $\varepsilon P^*$ gives $O(\sqrt\varepsilon M/\sqrt U)$, proving uniformity. Logs of axis sizes sum over their links.

For a given tree and one of its merges, form coefficient vectors $v$ indexed by the $\binom r2$ links. On its three disjoint axes assign the coefficients of any permutation of $(1,1.002,0)$ or $(1,5853/7000,387/700)$, scaled by $2/r$. A link outside the three axes has coefficient zero. The coefficients are precisely the two rectangular charges above, since $c=387/700$ and $d_0-1-(3/10)c=5853/7000$. Taking all permutations accounts for all possible orders of the axis logs and both shape regimes. The merge work is bounded in natural-log scale by
$$
 2\sqrt{(M/D)Z_\ast/(2k_\beta)}\max_v\sum_e v_e\sqrt{s_e}+o(M/\sqrt U).
$$
The vectors for a tree include all its merges.

Choose among four trees. Arrange nine groups as the grid $\mathbb F_3^2$. Use the four partitions by the levels of the forms $x,y,x+y,x-y$. Each part has three groups and every pair of partitions has one grid group in each intersection. For $r=12$, add three named extra groups and put extra group $j$ in part $j$ of every partition. Then intersections have size two on the diagonal and one off it. For each partition, split each part recursively into halves differing in size by at most one, using a fixed order; merge the first two parts, then the third. Select the tree minimizing its maximum $\sum_e v_e\lceil\sqrt{s_e}\rceil$ using integer square comparisons with the divisor $b_i$. The rounding changes the objective by $O(1)$ at fixed $r$, a log cost $O(\sqrt{M/D})=o(M/\sqrt U)$.

Here is an analytic upper bound for that selection. Drop the scaling factor $2/r$ from each merge vector and call the resulting vector $f$. Its edge coefficients are nonnegative, at most $C=1.002$, and the three axis coefficients sum to at most $S=2.389$. The squared norm of a single $f$ is below $18.1$ for $r=9$ and $32.2$ for $r=12$. For the last two merges, the part sizes are $(r/3,r/3,r/3)$ or $(r/3,2r/3,0)$. Their norm bound is $(r^2/9)\max(1+C^2,1+(5853/7000)^2+(387/700)^2,2C^2)$. For an internal merge of total size $m\le r/3$, write the child sizes as $x\ge y$. The two largest axes have sizes $x(r-m),y(r-m)$ and sum at most $2r^2/9$. The third, $xy$, is at most $y(r-m)/2$. The thin coefficients give squared norm at most $C^2$ times the sum of the largest two. For the mixed case assign descending coefficients to descending axes to upper bound the squared norm. Then $(5853/7000)^2+(387/700)^2/2<1$ gives an upper bound of $2r^2/9$.

For vectors $f,g$ from different trees the inner product is below $11.42$ for $r=9$ and $21.14$ for $r=12$. The following counts verify it. Call the two final merges top merges. A top vector is constant on each pair of distinct partition parts, with the same coefficient on the two relevant pairs at the final merge and zero on the third. Its three pair coefficients have sum at most $S$ and squared sum below $2.009$. For two top vectors, each pair of parts crosses each pair in the other partition in exactly two edges at $r=9$, giving $2S^2$. At $r=12$ the count is five for the same pair label and three for different pair labels, by the intersection sizes. This gives $3S^2+2(2.009)$ by Cauchy–Schwarz.

For an internal vector, let $A,B$ be its children and $D_1$ their complement, with coefficients $f_I,f_A,f_B$ on $AB,AD_1,BD_1$. For its dot product with a top vector in another partition, group its edges by the other partition's three pair labels. At $r=9$ and $|A\cup B|\le2$ there are at most 11 edges crossing that partition: at most $2(9-2)+1$ if the size is two, less four same-part edges because the two vertices belong to distinct parts. For size one there are at most eight edges. For size three, one child is a singleton in one other part, and the other child has one group in each remaining part. The three weighted counts are $f_I+2f_A+2f_B$ twice and $4f_B$ once. Each is at most $2S$, so the dot product is at most $2S^2$. At $r=12$ an internal merge within a part has size two or four. Size two gives at most 21 edges. For size four, it has a $2+2$ split and the groups are distributed as $(2,1,1)$ across the other partition. If one child holds both repeated groups, the weighted counts are $2f_I+6f_A+2f_B$ twice and $6f_B$ once, after naming that child $A$. They are at most $2S+4C$. Otherwise the counts are $f_I+5f_A+3f_B$, $f_I+3f_A+5f_B$, and $f_I+3f_A+3f_B$, each at most $S+6C$. Multiplying these maxima by the top sum $S$, or using $21C^2$ for size two, gives the required bound.

For two internal vectors let their underlying sets be $U_1,U_2$. A shared-support edge meets both. If the sets are disjoint there are at most $(r/3)^2$ such edges. For $r=9$, if one has size at most two and they meet, there are at most $8+1\cdot2=10$ such edges. If both have size three and meet, the common group lies in one child of each merge. Let $m,n\in\{1,2\}$ be the sizes of the opposite child in the two merges, and name the first merge's common-group child $A$. In first-vector weights, the shared support contributes at most
$$
 (8+n-2m) f_A+2m f_B+m f_I.
$$
The coefficients count edges from the common group to four exterior groups and $n$ groups in the second set, internal edges from it to the opposite child, and edges between the two noncommon pairs. The displayed bound is at most $10C+2(S-2C)$ by placing the largest weights on the largest coefficients. Multiplying by $C$ bounds the dot product. For $r=12$, if the intersection has size one, at most $11+3^2=20$ edges are shared. If it has size two and either set has size two, at most 21 edges are shared. Otherwise both sets have size four with a $2+2$ split and two common groups. Denote the internal coefficient of a vector by $f_I$, and its external axis coefficients by $f_A,f_B$ (and similarly for $g$). There are six vertices outside the union, two noncommon vertices in each set, and two common.
- If both common groups lie in a single child for both merges, call those children $A$. The dot product equals $12f_Ag_A+4f_Ig_A+4f_Ag_I+4f_Bg_B$. Use $2ab\le a^2+b^2$ to bound it by $12C^2+4(2.009)$.
- If just the first merge has both in the same child, the dot is $(6f_A+2f_I+2f_B)(g_A+g_B)+2f_Ag_I$, at most $(4C+2S)2C+2C^2$. The reverse case is symmetric.
- When both splits separate the common groups, align child names on those groups. Edges to the six exterior vertices contribute $6(f_Ag_A+f_Bg_B)$. The common pair and edges between the remaining sets contribute together at most $(f_I+f_A+f_B)(g_I+g_A+g_B)$, by expanding and counting each type. Thus the dot is at most $12C^2+S^2$.

Together the cases give the bound $21.14$ at $r=12$: the largest top bound is $3S^2+2(2.009)<21.14$, while the three new expressions and $21C^2,(2S+4C)S,(S+6C)S$ are smaller. All comparisons are rational.

Now set $z_e=\sqrt{s_e/P^*}$, so $\|z\|_2\le1$. The smallest tree maximum is at most the average of the four maxima. Choose a maximizing vector in each tree and apply Cauchy–Schwarz. By the preceding norm and dot bounds, the squared norm of the average scaled vector is bounded by $(18.1+3(11.42))/81<.647$ for nine groups and $(32.2+3(21.14))/144<.665$ for twelve. Substitution into the log-merger estimate with $P^*=(K_\beta/8+o(1))MD/U$ gives local charge $(\sqrt{A_\beta Q_{\rm loc}Z_\ast}+o(1))M/\sqrt U$, with $Q_{\rm loc}(9)=.647,\ Q_{\rm loc}(12)=.665$. Both exceed their table generation constants, so local bookkeeping is covered. The child generation charge is still $(\sqrt{A_\beta Q_{\rm tab}Z_\ast}+o(1))M/\sqrt U$.

## 7. Total runtime and realization in TM2

At a leaf sum entries over edge bits. An active call sums its fixed-bit residual graphs. For each, the determinant block identity computes local values by smaller calls; (21) recovers the residual contraction. The guard thus makes induction on the edge count valid. The root has precision 1 and its value lies in $R_\ell$. Testing zero decides the modular prefix query.

Section 1 gives $M\le(6+o(1))n$, degree eventually at most $\lceil s^{.5001}\rceil$ and polylogarithmic pair multiplicity. Use trial division when root conditions or $M\le7s$ fail, only finitely often. The interpolation and packing lists and counts of local substitutions are polynomial. Entry evaluation costs $\exp(O(s^{9/10}))\operatorname{poly}(s,\ell)$ since $B\le s^{.483}$ and the determinant size is at most $2B$.

Normalize natural-log charges by $6\sqrt{A_\beta Z_\ast}\,n/\sqrt\Lambda$. The root local term is at most $\sqrt{.647 x_0}<2.089$. Put $g=\sqrt{32/81}$, $A=(2/9)g$ and $B_1=(4/81)\sqrt{.665}$. Root and depth-one generation terms are $g\sqrt{x_0}$ and $A\sqrt{x_1}$. The tail charge is at most $B_1/\sqrt{\eta_2}+o(1)$: its geometric ratio is $\sqrt2/6+o(1)$, and $\sqrt{11/36}/(1-.236)<\sqrt{.665}$. A partial geometric generation sum followed by a local term is a convex combination of the infinite generation sum and the first local term. Depth-one local cost is also bounded by $A\sqrt{x_1}+B_1/\sqrt{\eta_2}$: throughout the trapezoid, $\eta_2\le\eta_1<.155$, $x_1\le1/\eta_1+.18$, and
$$
(\sqrt{.647}-g)^2 x_1\eta_2<(.177)^2(1+.18(.155))<.181^2<(2/9)^2(.665).
$$
Thus it remains to bound $g\sqrt{x_0}+A\sqrt{x_1}+B_1/\sqrt{\eta_2}$ on the trapezoid.

For fixed $y$, the second $z$ derivative of the middle term is greater than $-.014$: use $A<.14$ and $x_1>6$ in $-A(2.3)^2/(4x_1^{3/2})$. The last term has second derivative greater than $.07$ by $3B_1(.132)^2/(4\eta_2^{5/2})$ with $B_1>.04$, $\eta_2<.14$. So the maximum occurs at $z=0$ or $z=\eta_1(y)$. On either resulting edge, $x_1=1/\eta_1\pm1.15\eta_1+.001$ has $6<x_1<8$, $|x_1'|<10$ and $x_1''>12$, since $.1307\le\eta_1<.155$. The middle term's second $y$ derivative exceeds $.06$ by $A(2x_1x_1''-(x_1')^2)/(4x_1^{3/2})$ and $A>.139$. The first term's derivative of order two is greater than $-.05$ by $x_0>6.29$ and $g<.63$. The last term is convex because its positive denominator base is affine on the edge. Thus the edges are convex and it suffices to check the four corners. Rational upper bounds for the three square-root terms, verified by squaring, are
$$
\begin{array}{c|ccc}
(y,z)&g\sqrt{x_0}&A\sqrt{x_1}&B_1/\sqrt{\eta_2}\\
(0,0)&1.57744&.38257&.12845\\
(0,\eta_1(0))&1.57744&.39016&.11847\\
(Y,0)&1.61947&.35046&.11812\\
(Y,\eta_1(Y))&1.61947&.36022&.10895
\end{array}
$$
Every sum is below $2.089$. There are only $O(\Lambda^2)$ possible pairs $(y,z)$. For a fixed pair, previous generation counts multiply and local work is charged once at the final depth. These charges therefore fit $2.089+o(1)$ after normalization, with leaf work lower order. The shrink perturbations are uniform and the tail ratio stays below one.

Summing the first 200 terms of $Z_\ast$ plus a tail bound $1/200$ gives $Z_\ast<1.645$; integrating the first six terms of $2/(1-x^2)$ to $x=1/3$ gives $\ln2>.69314$. The squared leading base-two coefficient is bounded by
$$
 6^2(1023/4088)\cdot1.645\cdot2.089^2/.69314^2 <11.61^2.
$$
The per-call orientation-pruning loops add $O(s\exp(-c\sqrt\Lambda)\log(\Lambda+2))=o(n/\sqrt\Lambda)$ to the log across all depths. The $O(\log\Lambda)$ depths and polynomial factors add $O(\Lambda\log(\Lambda+2))$ to the log. Leaf work adds $H=O(n/\Lambda^{11/20})=o(n/\sqrt\Lambda)$; entry routine cost adds $O(s^{9/10}+\log\ell)=o(n/\sqrt\Lambda)$. Prime tests, coefficient arithmetic and all modular passes add at most $O(n/\log(n+2))$ to the log. Prefix decisions and length slices account for a polynomial factor.

Use two finite-alphabet stacks for each logical stream, holding the nearest symbols on either side of its cursor at their tops. Each move transfers one symbol. The number of roles is fixed, including at most 66 link lists, group tables, matrix and graph scratch roles. Ring and control records have polynomial bit size in $s,\ell$.

Mark both cursor stacks at entry to a recursion frame. Operate above the marks, then erase the child's data and marks to restore the parent cursors without scanning parent records. Stage arguments and results in a fixed set of stacks with their own nested marks, copying arguments before hiding the parent and results before restoring it. The procedure charges these copies to the scans in the active frames. Erased data have at most the already charged write cost.

Graph arguments and control records have polynomial lengths. Stage the rank products using the same fixed streams, with all scans charged in Section 6. Clearing costs at most the writes. Since $\Lambda\ge L(n)$, the strict margin absorbs lower-order terms, and a fixed leading multiplier covers finite exceptions.

A work tape uses two stacks, one holding symbols left of its head nearest first and one holding the current and rightward symbols. Missing symbols are blanks. A transition uses a fixed number of TM2 push, pop, peek, load, branch and goto instructions to read, replace and transfer tops, with finite temporary control. Use Boolean start and output stacks with identity equivalences. Popping reads encodeNat least significant first with 0 empty. Return 2 and 1 on 0 and 1. Push canonical output bits most significant first to obtain the specified least-significant-first list. Clear the other stacks and reset state before halt to obtain Mathlib's haltList. Steps have constant simulation overhead and cleanup costs at most the writes. The same machine works at all lengths, with time function the maximum actual step count over canonical inputs of each length, or zero when none exist.

## 8. Strict comparison with the accepted level-3 bound

The accepted result 24fc4739-7b64-40d2-869f-b251f6e412b5 has exact bound $2^{O(n/L(n)^\gamma)}$ where $\gamma=\gamma_3=\log_2(12/11)/2$. The exponent coefficient in that class is arbitrary. Since $1<12/11<2$, $0<\gamma_3<1/2$. Hence $n/\sqrt{L(n)}=o(n/L(n)^{\gamma_3})$, and the new class is contained in the level-3 class. Take $g(n)=2^{n/L(n)^{\gamma_3}}$, which belongs to that earlier class. For each $f$ in the new class, some constant $A>0$ satisfies $f(n)/g(n)\le A2^{11.61n/\sqrt{L(n)}-n/L(n)^{\gamma_3}}$ for all large $n$. The exponent is eventually at most $-n/(2L(n)^{\gamma_3})$, which tends to minus infinity. Thus this one witness has a strict gap from every function in the new class.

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

For completeness, the rank of a direct sum of $h$ identical shape tensors bounds the exponent of the shape by the following argument. Fix $\alpha=1$ or $3/10$, restrict the bases $b\ge2$ to perfect tenth powers for $\alpha=3/10$, and write $R_\alpha(b)=\operatorname{rank} M(b,b,b^\alpha)$ and $\omega_\alpha=\inf_b\log_b R_\alpha(b)$. This exponent is positive: flattening on the variables incident to the two long axes gives $b^2$ independent rows, each supported on its own pair of remaining indices. Suppose a sum of $h$ disjoint copies at a fixed base $b_0$ has rank at most $R$. Tensor its algorithm $k$ times to get $h^k$ independent products of blocks at base $b_0^k$ with total rank at most $R^k$.

Choose any permitted $b$ with $\log_b R_\alpha(b)<\omega_\alpha+\epsilon$ for $\epsilon>0$. A product at base $b^j$ can be done in $R_\alpha(b)^j$ rank terms. Choose $j=\lfloor k\ln h/\ln R_\alpha(b)\rfloor$, so this many terms fit within the $h^k$ simultaneous products. Implement this outer multiplication with entries that are inner matrix blocks at base $b_0^k$. The outer algorithm first forms one linear combination of input $A$ blocks and one of input $B$ blocks for each rank term, multiplies the two inner blocks in that order, and forms linear combinations for the output. This procedure works on compatible rectangular blocks too: the identity follows coefficientwise for the ordered product of two input blocks, and their common shape is always $b_0^k$ by $b_0^k$ times $b_0^k$ by $(b_0^k)^\alpha$. Feed the pairs of inner operand matrices to the simultaneous algorithm. Unused products take zero inputs. Its output linear forms, combined with those of the outer algorithm, give a program for base $b_0^k b^j$ with rank at most $R^k$. Thus
$$
 \omega_\alpha(\ln b_0+ (j/k)\ln b)\le\ln R .
$$
Taking $k\to\infty$ and then $\epsilon\to0$ gives
$\omega_\alpha\ln b_0+\ln h\le\ln R$. This also covers $h=1$ with $j=0$.

Take $A_X=A_Y=x$, $A_Z=\alpha x$ and $N$ through appropriate multiples making the base $q^{Nx}$ a tenth power when needed. A multinomial type of rational vector $p$ has at least $\exp(NH(p))/(N+1)^3$ words, where $H(p)=-\sum_{p_i>0}p_i\ln p_i$. In the multinomial distribution with parameter $p$, its empirical counts maximize the probability: moving a count from an excess coordinate to a deficient one multiplies the probability by $m_j p_i/((m_i+1)p_j)>1$ when $m_i<Np_i$, $m_j>Np_j$ and both probabilities are positive. A type using a zero probability coordinate has zero probability. At most $(N+1)^3$ count vectors occur, giving the bound. Substitute the extracted sum size and the exact rank bound, then divide by $N$ and let $N$ grow. This proves
$$
 \omega_\alpha\le\frac{\ln(q+2)-\min_i H(p_i)}{x\ln q}.
$$
For the square use $q=6$, $x=127/400$, $B_i=19/1200$, giving marginal $(419,762,19)/1200$ and exponent below $2.388$. For the thin shape use $q=7$, $x=773/2000$, $(B_X,B_Y,B_Z)=(0,0,2221/20000)$. The long marginal is $(9951,10049,0)/20000$, the short $(2319,15460,2221)/20000$. The exponent is below $2.001$ for both entropies.

The finite logarithm comparisons can be checked as follows. For a positive rational $a=2^k y$, $1\le y<2$, use $\ln a=k\ln2+\ln y$. For $1\le y\le2$, put $t=(y-1)/(y+1)$. Sum $2\sum_{j=0}^{15}t^{2j+1}/(2j+1)$; the remainder is between 0 and $2t^{33}/[33(1-t^2)]$. This follows by integrating the geometric series. Let $L(a),U(a)$ be the resulting rational endpoints, with signs respected when multiplying by $k$. For each displayed marginal $p$ the rational comparison is $U(q+2)+\sum_{p_i>0}p_i U(p_i)<d x L(q)$, with $d=2.388$ or $2.001$. In the displayed order of the three marginals, the left sides of the comparisons are bounded above by $1.358035,1.504090,1.504308$, and the right sides are bounded below by $1.358494,1.504940,1.504940$. These decimal comparisons use the same rational series endpoints.

For either shape choose a permitted base $b_*$ with rank exponent strictly below $2.389$ or $2.002$, as appropriate. For $b=2^{10j}$, tensor the witness to the least power $b_*^k\ge b$ and restrict to $b$. Since $b_*^k<b_* b$, the resulting exponent overhead vanishes as $j$ grows. Hence the same fixed large $b$ supports both witnesses of Section 6. Their finitely many coefficients lie in one finite binary extension.
