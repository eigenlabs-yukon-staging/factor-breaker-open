# Deterministic factoring with analytic partition estimates

Let $L(n)=\log_2(n+2)$ for input bit length n and
$$
 \kappa=\frac{3\pi_{\rm c}}{10\ln2}\sqrt{30\log_2 6}.
$$
One uniform deterministic finite-alphabet Mathlib TM2 computes Nat.minFac using Computability.encodeNat input and output with time $2^{(\kappa+o(1))n/\sqrt{L(n)}}$. The class means the nonnegative functions f for which there is a real sequence $\varepsilon(n)\to0$ with $f(n)\le2^{(\kappa+\varepsilon(n))n/\sqrt{L(n)}}$ eventually. The machine outputs 2 on zero and 1 on one.

## 1. Divisor-prefix queries

For $N\ge2$, query exact first-factor lengths $2,\ldots,\lceil n/2\rceil$, then build the least first factor of the first successful length by high-bit prefix tests. If none succeeds, return N. Each query counts pairs $xy=N$ with the specified x length k and prefix and with y of at most $n-k+1$ bits, a bound implied by $x\ge2^{k-1}$. A composite has a factor at most $\sqrt N$. There are at most 2n queries. Handle zero and one separately with 2 and 1.

For integers $1\le v<2^n$, the divisor count is at most $2^{3n/\log_2 n}$ eventually: primes $\le\sqrt n$ contribute at most $\sqrt n\log_2(n+1)$ to its logarithm, and higher primes have sum of exponents at most $2n/\log_2 n$. For any nonempty query choose a valid first factor $x_0$. Among the moduli $q_*=1,\ldots,Q_*=2^{8\lceil n/\lfloor\log_2 n\rfloor\rceil}$ some modulus divides no other candidate difference $x-x_0$, since the union of their divisor sets has size at most $2^{6n/\log_2 n}$. Its bucket is odd. Compute all bucket parities over $\mathcal A=\mathbb F_2[Z]/(Z^{q_*}-1)$. A nonzero result certifies existence. There are $2^{O(n/\log n)}$.

## 2. A fused multiplication network

Take $\lambda=\lceil\log_2 n\rceil$ and the largest $m$ with $3^{2m}\lambda^{16}\le n$, and let $f_0=2m$, $J=3^{f_0}-1$, $a=3^m-1$, $b=3^m+1$. Thus $J=ab=\Theta(n/\lambda^{16})$ and $a,b=\Theta(\sqrt n/\lambda^8)$. Use trial division for the finitely many lengths with $m<1$. Set $w_0=\lceil(n+1)/(J-1)\rceil$, $B=2^{w_0}$. The operand digit counts $\lceil k/w_0\rceil$ and $\lceil(n-k+1)/w_0\rceil$ sum to at most J. Check padding, operand bounds and prefix locally.

Find g by lifting a monic degree-$f_0$ irreducible over $\mathbb F_3$ found by trial division. Let P be the least power of three above $2JB^2$ and $\mathcal S=(\mathbb Z/P\mathbb Z)[U]/(g)$. Find a residue-field generator by factoring J by trial division and testing powers $J/q$ for its prime divisors. Lift the generator to $\omega$ with $\omega^J=1$: at precision $3^j$ add $3^jc$ to cancel the next residual using the nonzero derivative. This simple-root lift is unique. Nonzero field residues lift to units, so J and all $1-\omega^k$ for $0<k<J$ are units. The geometric sum gives Fourier inversion. Since $3^{f_0}=O(n)$, all this takes polynomial time. Zero padding makes the cyclic convolution ordinary, with coefficients below P.

Lift cubing to an automorphism $\sigma$ by sending U to its simple-root lift of $U^3$ in g. Invertibility follows modulo three, and uniqueness gives $\sigma(\omega)=\omega^3$, relating transform positions $k$ and $3k$.

Use carries $c_0=c_J=0$, $0\le c_j\le J(B-1)$ and known target digits $d_j$. With convolution coefficients $a_j$, require $a_j+c_j=d_j+B c_{j+1}$ for $j<J$. The recurrence makes the carries unique from $c_0$. For a correct product it gives the known digits and final zero, and the carry bound follows from $a_j\le J(B-1)^2$. Conversely summing with weights $B^j$ telescopes to $xy=N$.

The recurrence residual has magnitude below $2JB^2<P$, so the equations hold over the integers if they hold modulo P. Write $\widehat f_k=\sum_{j<J}f_j\omega^{jk}$ for the invertible transform from above. It maps the cyclic shift $c_{j+1}$ to $\omega^{-k}\widehat c_k$ and maps convolution to a pointwise product. Fourier inversion gives the equivalent checks
$$
 \widehat x_k\widehat y_k=\widehat d_k+(B\omega^{-k}-1)\widehat c_k
 \qquad (0\le k<J)
$$
in the odd transform ring. Compute the transforms of d and powers of $\omega$ directly in polynomial time.

Use bipartite first gates $r<a$ and middle gates u for the multiplication-by-three orbits modulo b. For $j=r+as$, $k=u+bv$, the transform weight is $\omega^{asu+ru+brv}$. First gate r enumerates $x,y,c$ digits at positions $r+as$ with their local restrictions and sends each vector's sum against $\omega^{asu+ru}$ for each representative u. A valid assignment contributes $Z^{\sum_s x_{r+as}B^{r+as}\bmod q_*}$. Middle gate u uses the $\omega^{brv}$ weights to reconstruct all three transforms at $u+bv$ and applies the frequency checks. Multiplication by three on the residue modulo b reaches a checked frequency, and $\sigma$ preserves the equation. Each field uses $m_0=f_0\lceil\log_2 P\rceil$ bits, rejecting coordinates at least P. Summing the gate product over wire bits thus counts each valid factor pair once in its bucket, by uniqueness of its carry and transform fields.

Let $b'$ be the number of representative residues. All orbits divide $2m$ since $3^m\equiv-1\pmod b$. A shorter orbit of length d divides $2m$ and has $d=m$ or $d\le2m/3$. Fixed residues for $d=m$ number $\gcd(b,3^m-1)=2$, and for other d at most $3^d-1$. Thus at most $O(m3^{2m/3})$ residues have short orbits, giving $b'=(1+o(1))b/f_0$. Each gate pair uses $3m_0$ bits, so the root has $3m_0ab'=(6+o(1))n$ edges because $w_0J=(1+o(1))n$, $\log_2 P=2w_0+O(\log n)$ and $J\log n=o(n)$. Root degrees and local free digit bits are $O(\sqrt n\,\lambda^{10})$, allowing $2^{O(\sqrt n\,\lambda^{10})}\operatorname{poly}(n,q_*)$ entry time. The count ring is separate.

## 3. Deterministic contraction and the bit model

We specialize OpenAI's packet deformation to scalar coefficients. [Pinned Appendix D proof](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/quantitative-contraction.tex).

Simulate each fixed tape with two TM2 stacks for the symbols to either side of its head, nearest first, with the current cell on the right stack. Vacant tops read blank. A tape move replaces or pushes the written symbol and transfers the cell at the new head as needed, in boundedly many instructions. Pop input least significant bit first. Push the stripped output most significant bit first, clear work stacks, and halt with initial internal state in the Mathlib haltList configuration. This uses $O(n+\text{tape time})$ steps and identity Boolean encodings.

## 4. Proof of the contraction bound used in Section 3

Write $s=n$, $\lambda=\lceil\log_2 s\rceil$, and $H=\lceil s/\lfloor\lambda^{2/3}\rfloor\rceil$. Use trial division below the fixed threshold of validity.

### 4.1. Arithmetic and recursion parameters

Find a monic irreducible polynomial f of degree $e=4\lambda$ over $\mathbb F_2$ by testing for positive-degree monic divisors up to half the degree. Put $k=\mathbb F_2[U]/(f)$. The base coefficient ring at a call is
$$
 \mathcal R=k[Z,\pi_1,\ldots,\pi_d]/(Z^{q_*}-1,\pi_1^{p_1},\ldots,\pi_d^{p_d}),
$$
with exponents inherited from precisely its d ancestors. At the root extend $\mathcal A$ by scalars to k and use the same parity embedding. At this call let $\pi$ be a fresh indeterminate, $F=k(\pi)$, and $\mathcal O_p=\mathcal R[\pi]/(\pi^p)$. Use $\mathcal R\otimes_k F$ for local reconstruction. All Laurent scalars and all distinct constants of k used for interpolation act through the scalar copy. In particular inverses of nonzero rational scalars are valid even if $\mathcal R$ has zero divisors.

Child coefficient rings include the current $\pi$ at precision $p_t$. The reconstruction returns the original contraction in $\mathcal R$ by reduction modulo the fresh $\pi$. Thus every depth starts with precision one in its own interpolation variable. No coefficient precision in earlier variables enters the current marker budget. Earlier coefficient arrays are stored in the canonical truncated monomial basis, with no lifting through a larger exponent of any earlier variable.

The dimension $q_*\prod_i p_i$ over k for the dense arrays is $q_*s^{O(\log\lambda)}$ since $d=O(\log\lambda)$. Scalar rational arithmetic in the current variable and direct truncated arithmetic in the coefficient arrays cost $q_*^{O(1)}s^{O(\log\lambda)}$ bit time per local operation, including the field basis. The $2^e$ constants of k have pairwise unit differences for Lagrange interpolation. Isolated vertices multiply separately.

A call has M edges. If $M\le H$, sum its tensor products over the $2^M$ assignments. Otherwise at every depth use $r=6$. Let $u_d$ be the largest nonnegative integer with $6^{2u_d}\lambda^{200}\le s$, and let
$$
 \epsilon_*=\frac1{2\log_2 6},\qquad
 \tau=16\lceil\log_2(\lambda+2)\rceil,\qquad
 a=u_d+\tau,\qquad B=2^a,\qquad Q=6^{2u_d}.
$$
Then $u_d=(\epsilon_*+o(1))\lambda$, $T=6^{u_d}=\Theta(\sqrt s/\lambda^{100})$ and $Q=\Theta(s/\lambda^{200})$. Also $B<s^{.194}$ eventually and $2^\tau Q=o(H)$. The first edge reduction is $\rho=.333333335$ and yields $O(\log\lambda)$ depth as proved below. Direct enumeration covers the finitely many earlier lengths.

### 4.2. One-sided labeling and port packing

Put $T=r^{u_d}=\sqrt Q$ for the number of possible words. At the root assign both sides' gates across these words as evenly as possible. Each label-pair load is $N_{\xi,\eta}=3m_0 A_\xi U_\eta$ with $A_\xi=a_{\mathrm{FFT}}/T+O(1)$, $U_\eta=b'_{\mathrm{FFT}}/T+O(1)$, where $a_{\mathrm{FFT}},b'_{\mathrm{FFT}}$ denote the transform dimensions. Here $T/a_{\mathrm{FFT}}=O(\lambda^{-92})$ and $T/b'_{\mathrm{FFT}}=O(\lambda^{-91})$. Thus the relative deviation from $M/Q$ is uniformly $o(1)$ for all orientations.

Descendant packets have maximum degree $\Delta_{\rm new}\le2B$. There are no old degrees above $O(\sqrt{s}\lambda^{10}+B)$ since none increases when retained. For a parent packet, the old word on its side determines its orientation. Each orientation has at most $2^\tau$ ports per side, so the multiplicity between any old vertex and packet is at most $m_*=2^\tau$.

Sort the old vertices in decreasing degree, pad with degree-zero vertices, and partition into batches of T. Assign the T words bijectively within each batch. The spread of the total word loads is bounded by $\Delta_{\rm old}$ for any such assignment: the sum of the degree ranges within the disjoint sorted batches is at most the largest degree. Let $v_{\xi,w}$ be the multiplicity from word $\xi$ into packet w. With independent uniform permutations in the batches, for fixed $\xi,w$ it is a sum of independent nonnegative integers bounded by $m_*$, of total mean $\deg(w)/T<1$ eventually. Put $a_*=1+1/m_*$ and $J_*=32m_*\lambda$. For $0\le Y\le m_*$ the chord bound gives $\mathbb E a_*^Y\le1+2\mathbb E Y/m_*$. Also $\ln a_*\ge1/(2m_*)$. Thus $\mathbb E a_*^{v_{\xi,w}-J_*}\le e^{2-16\lambda}$. Summing over all words and packets gives less than one eventually, since each side has polynomially many vertices, in fact at most $2M$ nonisolated packets and $T\le\sqrt{s}$.

Fix the old permutations by successively trying the unused words for each vertex and choosing the least exact conditional expectation of the above potential sum. Each pair's term is a product over independent batches of averages over allowed placements of the word. Polynomially many powers of rational $a_*$ with polynomial exponents give polynomial bit time. The potential stays below one, hence $v_{\xi,w}<J_*$ everywhere.

Now choose the other-side words by independent uniform labels in a second conditional-expectation argument. For fixed $\xi,\eta$, $N_{\xi,\eta}$ is a sum of independent weights at most $J_*$, with mean $\mu=m_\xi/T$, where $m_\xi$ is the old load. Uniformly $\mu=(1+o(1))M/Q$ since $T\Delta_{\rm old}=o(M)$ and the old spread is bounded. Set $a'=1+1/(J_*\lambda^2)$, $\vartheta=\ln a'$, $U=\lceil(1+1/\lambda)\mu\rceil$, $L'=\lfloor(1-1/\lambda)\mu\rfloor$. For $0\le Y\le J_*$, the power series gives
$$
 \mathbb E e^{\pm\vartheta Y}\le 1\pm\vartheta\mathbb E Y+\vartheta^2J_*\mathbb E Y
$$
when $\vartheta J_*\le1/2$, by bounding the quadratic remainder and using $Y^2\le J_*Y$. Hence the expectation of $(a')^{N_{\xi,\eta}-U}+(a')^{L'-N_{\xi,\eta}}$ is at most $2e^{-\vartheta\mu/(2\lambda)}$ eventually. Since $\mu=\Omega(\lambda^{199})$, $Q=O(s)$, and $J_*=O(\lambda^{17})$, the sum of the bound over all Q pairs is below one. Fix the new labels by minimizing its conditional expectation exactly. Each term is a product of averages over the independent remaining words, so the work and integer bit lengths are polynomial in s. The final loads lie strictly between their two thresholds and are uniformly $(1+o(1))M/Q$.

Group labels by their unordered pairs in all coordinates. For one class let K be the span of the $\pi^j$ with equal labels (among $j<u_d$), and $k_C$ its orientation count. Here $k_C=2^{u_d}/|K|$. Round its maximum orientation load to a multiple of $2^{a-u_d}$ and pad each orientation to that load $P(\gamma)$. Split each orientation into $P(\gamma)/2^{a-u_d}$ equal chunks of size $2^{a-u_d}$. Each packet takes one chunk from every orientation, giving capacity $B_C=2^{a-u_d}k_C=B/|K|$. Slots use the retained binary coordinates, omitting those of K, and every orientation uses $2^{a-u_d}$ slots. A differing bit gives which symbol is on the row side, with the opposite convention on the column side.

The root per-orientation relative error is uniformly little-o of one by the two root label-count ratios. Thus at any depth the class maximum increases total padded load by $o(M)$ and rounding by at most $2^\tau Q=o(M)$. They also bound the L1 deviation.

Thus
$$
 \sum_\gamma P(\gamma)=(1+o(1))M,\qquad
 \sum_\gamma|P(\gamma)-M/Q|=o(M)
$$
hold uniformly. Padded slot capacities therefore sum to $(1+o(1))M$.

At a child, all retained vertices of one group comprise its old side, and new packet vertices comprise its new side. The latter have at most $2B$ ports and no old vertex gains degree. The regular-port marginal sum for any coordinate, symbol and side is at most $M/r+o(M)$ by the total label-load deviation above. Therefore the child edge count is at most $2M/r+o(M)<.333333335 M$ eventually. All bounds are uniform, since the active child inputs at each step of the induction have $M>H$.

### 4.3. An integral interpolation description

Use the additive slot grid S of binary polynomials in $\pi$ of degree below a. Write $\chi(T)=\prod_{s\in S}(T-s)$ and $\alpha=\pi^{2a+2}$. For a packet's omitted subspace K put $L_K(T)=\prod_{k\in K}(T-k)$. Adjoining independent v changes L to $L^2-L(v)L$, proving additivity. The image $S_C=L_K(S)$ has size $B_C$ and subspace polynomial $\chi_C$, with $\chi_C\circ L_K=\chi$ by their roots and degrees. Write $x'=L_K(x)$ for the retained slot x. Use
$$
 W_{xy}(T)=\frac{\chi(T)}{\chi'_C(0)(L_K(T)-y'+x')}.
$$
This is a polynomial since $y'-x'\in S_C$. At $t\in S$ it routes by the projected xor shift $L_K(t)$, using translation invariance of $\chi_C'$ at its roots; it is identity at zero.

For lifted tensor products A(Y), C(X), define
$$
 G(T)=\sum_{X,Y} A(Y)C(X)\prod_{\mathcal P}\det W(T)[Y_{\mathcal P},X_{\mathcal P}].
$$
Select real supports, with rectangular minor zero and empty minor one, so $G(0)$ gives the contraction. A square minor of order h has degree $hB-h^2|K|$: the Cauchy pivot product from 4.4 for arbitrary selected rows and columns has a constant difference-product numerator and all $h^2$ linear denominators in the projected parameter, each of degree $|K|$ in T.  Thus its degree is at most $BB_C/4$. By 4.2, $\deg G\le d_*=(B/4)\sum_{\mathcal P}B_C=(1+o(1))MB/4$ eventually.

At $t+\alpha z$ the projected perturbation $L_K(\alpha z)$ has valuation at least $2a+2+\nu(L_K'(0))$, larger than any nonzero image difference. Indeed in its product every nonzero kernel factor has unchanged valuation. The centered-factor argument therefore gives integral local coefficients: noncenter factors sum to $\nu(\chi_C'(0))$ and the perturbation covers the missing factor if it is noncenter. The ratio $\chi(T)/\chi_C'(0)$ has valuation at least $2a+2+\nu(L_K'(0))$. Scalar powers are removed before inversion.

At each nonzero t put $i=\nu(t)$, choose $g=\lceil(\sum_{\mathcal P}B_C)/(4(u_d-1))\rceil$, multiplicity $q_t=g\max(0,u_d-i)$, and $D_t=B/2^i$. For $0\le i<u_d$ there are exactly $B/2^{i+1}$ centers of valuation i in this residue grid. Hence the total degree of the Hermite constraints is
$$
 \sum_{t\ne0}q_t
 = (B/2)g\sum_{i=0}^{u_d-1}(u_d-i)2^{-i}
 = (B/2)g(2u_d-2+2^{1-u_d})>(B/4)\sum_{\mathcal P}B_C .
$$
The last inequality uses the chosen g. The geometric identity follows by summing the finite geometric series and its first moment. Thus the degree allowance exceeds $d_*$. Also $q_t\le gu_d\le 3M$ for $M\ge u_d\ge2$, by $g\le(\sum_{\mathcal P}B_C)/(4(u_d-1))+1$. The local precisions are
$$
 p_t=1+3gD_t+3M(2a+2)\qquad(q_t>0).
$$
We next show how these suffice to recover $G(0)$ in $\mathcal R$, when the coefficients of $G(t+\alpha z)$ are known modulo $\pi^{p_t}$ for all positive multiplicities.

Put $E_t(T)=\prod_{q\ne0,t}((T-q)/(t-q))^{q_q}$ over the grid. Hermite recovery is
$$
 G(0)=\sum_{t:q_t>0} E_t(0)
 \Big[G(t+\alpha z)/E_t(t+\alpha z)\Big]_{<q_t}\Big|_{z=-t/\alpha}.
$$
With $0,-t/\alpha$ replaced by $T,(T-t)/\alpha$, the right side has the prescribed jets, because the other terms vanish to the required order. Its degree is below $\sum q_t$, so it is the unique interpolant. Each local factor of the divisor is $1+\alpha z/(t-q)$ to a power, integral with constant one, so the quotient loses no precision.

For t of valuation i, the valuation of $E_t(0)$ is bounded below by $-3gD_t$. To see this, points q of smaller valuation contribute zero to the valuation difference $\nu(q)-\nu(t-q)$. For $1\le j\le a-1-i$, there are $D_t/2^{j+1}$ points q with valuation $i+j$, all having $\nu(t-q)=i$; likewise there are $D_t/2^{j+1}$ points with $\nu(t-q)=i+j$, all of valuation i. These counts follow from the complete residue grid. The other points contribute zero, so the exact sum is
$$
 (D_t/2)\sum_{j=1}^{a-1-i}\frac{j}{2^j}\bigl(q(i+j)-q(i)\bigr)\ge -(gD_t/2)\sum_{j\ge1}j^2/2^j=-3gD_t ,
$$
where $q(k)=g\max(0,u_d-k)$. Evaluating the truncated quotient at $-t/\alpha$ loses at most $3M(2a+2)$ additional powers of $\pi$. The stated precision covers the sum of those losses. Reconstruct in $\mathcal R\otimes_k F$ and take the constant term in the fresh scalar variable. Polynomial degrees and the lengths of common scalar denominators are polynomial in s. The result is correct modulo the fresh $\pi$, and $G(0)$ is constant in it because its input tensors are. The Hermite identity works over the coefficient ring after localization: the interpolation ideals for distinct centers are pairwise comaximal because their differences are invertible scalars. Interpolate local values at $d_*+1<s^4$ residue-distinct sample points.

For active t, $D_t\ge2^\tau$. The term $1+3M(2a+2)$ divided by $MD_t/u_d$ is $O(\lambda^2 2^{-\tau})=o(1)$. The true packing capacities give $g=(1/4+o(1))M/u_d$ and $p_t\le(3/4+o(1))MD_t/u_d$. Thus $p_t=s^{O(1)}$ uniformly, independent of inherited precision.

### 4.4. Recursive evaluation at each center

Fix a center t and a sample $T=t+\alpha z$ with $i=\nu(t)<u_d$, $D=B/2^i$. Group the old vertices by symbol i. At active i, omit crossing terms if $\pi^i\in K$, since that coordinate's labels are equal. Otherwise the projected shift at t flips retained bit i, so same-group entries are kept and crossing rows and columns have equal bit i. For a raw difference with first retained bit j its image valuation is $f(j)=\sum_{k\in K}\min(j,\nu(k))$, with $\nu(0)=\infty$. Increments $f(j)-f(j-1)$ equal $2^{m_j}$, where $m_j$ is the number of omitted positions at least j. This follows by counting kernel vectors with their lower j bits zero.

In each bit class use equal virtual row and column pivots in increasing retained slot order. For brevity write their projected values $z_l$, and $T'=L_K(T)$. The residual
$$
 C_b(x',y')=\frac1{T'+x'-y'}\prod_{l<b}
  \frac{(x'-z_l)(z_l-y')}{(T'+x'-z_l)(T'+z_l-y')}
$$
is updated by subtracting $C_b(x',z_b)C_b(z_b,y')/C_b(z_b,z_b)$. Cancel the common factors and expand to verify the step; distinct slots and nonzero denominators give nonzero pivots. The final residual is zero.

Let $L_i$ count retained lower residues and $C_i=2^{m_{i+1}}$. At pivot $b=nL_i+r$ the earlier count in each lower residue is n or $n+1$. Other residues have row-ratio valuation zero. Within one lower residue, pivot indices of the higher retained bits are consecutive from zero, so the row product valuation is at least
$$
 S(n)=\sum_{j=i+1}^a 2^{m_j}\left\lfloor n/2^{r_j}\right\rfloor,
$$
where $r_j$ counts retained positions strictly between i and j. Count matches of each low $r_j$-bit prefix and use the increment of f. The column has the same bound, with equality at the pivot on both sides. Thus $\nu(C_b(z_b,z_b))=-f(i)+2S(n)$ is a lower bound on every residual entry, and the normalized column factor $C_b(z_b,y')/C_b(z_b,z_b)$ is integral. Since $m_j-r_j=m_{i+1}-(j-i-1)$, the geometric sum gives $S(n)\ge2C_i n-aC_i-1$ (the finite tail is at most one since $n<B_C/(2L_i)$). Also $\nu(L_K'(0))-f(i)\ge-i$. Hence the row coefficient $(\chi(T)/\chi_C'(0)) C_b(x',z_b)$ has valuation at least $w(n)=\max(1,4C_i(n-a))$. Each marker scales this rank-one term, with source the column group and target the row group. Per packet there are $2L_i$ markers per n across the two bit classes. Formula evaluation uses polynomial scalar work and only inverses of units after extracting known powers.

For selected row and column supports in a packet, write the crossing sum as $\sum_j u_j v_j^{\mathsf T}$, where $u_j$ is supported in its target and $v_j$ in its source. Incorporate the valuation-bearing coefficient into $u_j$. In the determinant of the local matrix plus $\sum_j V_j u_jv_j^{\mathsf T}$, each marker degree is at most one since choosing two columns proportional to $u_j$ gives zero. For a subset S of selected markers, its coefficient is
$$
 \det\begin{pmatrix}A_0&U_S\\ V_S&0\end{pmatrix},
$$
where $A_0$ is the original same-group matrix, and $U_S,V_S$ collect the selected columns and rows. Indeed augment with bottom-right identity and top-right columns $V_j u_j$. Elimination of the bottom-left block gives the original determinant (signs coincide in characteristic two). Extract the marker product by selecting those columns at top, restricting to S and replacing their bottom-right diagonal by zero. A subset of weight at least $p_t$ vanishes because each selected column is divisible by its weight power.

Reorder augmented rows by original row group and auxiliary source, and columns by original column group and auxiliary target. All entries lie within their group blocks. Permutation signs are one in characteristic two. The expression is zero unless every block is square, otherwise it is the product of those determinants. For rectangular original supports at least one group block is rectangular, so the same rule applies. Thus for a subset tuple form one child per group, retaining its tensors via the constant-ring embedding. Give each packet vertex its group-block determinant as tensor entry, on its original group ports. This separates the groups exactly, and no other modes enter that child's entries.

Compute such determinants over the finite ring by a polynomial division-free routine: for a square matrix A with top-left entry a and remaining block C and off-diagonal vectors r,s, compute $\det(I+tA)=\det(I+tC)(1+ta-t^2r(I+tC)^{-1}s)$ as a formal truncated series. The inverse is a geometric sum in $-tC$. Recurse on C and take the degree-$\dim A$ coefficient. The identity follows by block elimination with an invertible series block. Entries use only stored packet data. A retained tensor uses its original entry routine and coefficient embedding.

### 4.5. Evaluating mode tuples with shared group tables

Partition the markers by their unordered source-target pair e. For a fixed coordinate and pair, exactly $2Q/r^2$ ordered labels carry that pair, so these packets have total capacity at most $(2/r^2+o(1))M$ by 4.2. The at most $a+1$ low values of n contribute $L_e$ markers on e in total. Over all packets their total is $O(M(a+1)2^{u_d-a})=o(M/\sqrt{u_d})$: the low count per packet divided by $B_C$ is at most $2(a+1)L_i/B_C\le2(a+1)2^{u_d-a}$. For the high modes, the spacing is $4C_i$ and $L_i/C_i=B_C/D$. Hence for any $\theta>0$, their logarithmic squarefree generating product is bounded by $\zeta(2)N_*/(8\theta)$ with $N_*=(4/r^2+o(1))M/D$. Indeed each packet contributes two directions and $L_i$ terms per positive index in a series of spacing $4C_i$, and the integral of $\log(1+e^{-x})$ is $\zeta(2)/2$, by integrating the absolutely summable alternating powers.


Enumerate vectors $(b_e)_e$ of nonnegative integers indexed by the $\binom r2=15$ pairs, with sum less than $p_t$. Their number is polynomial. A pair label encodes exactly the component of a mode tuple on e with total weight $b_e$. For each e compute the exact number $A_e$ of such components. For weights $w_1,\ldots,w_k$ on e, use the integer table counting suffix completions
$$
 C_{j,h}=C_{j+1,h}+C_{j+1,h-w_j},\qquad
 C_{k+1,h}=[h=0],
$$
where the second term is zero at negative remaining weight. Both branches advance to suffix $j+1$. Table size is polynomial. A component can be unranked from its index by comparing the index with $C_{j+1,h}$ and subtracting that block size exactly when taking the select branch. This uses polynomial bit time and space per label. If any $A_e$ vanishes, skip the vector. Otherwise give e width $c_e=\lceil\log_2 A_e\rceil$ and set every use of a label with index at least $A_e$ to weight zero.

For one budget vector, compute for each group g the table indexed by the labels of its $r-1$ incident pairs. Given a table key, unrank those labels to obtain all modes incident to g and compute the corresponding child contraction from 4.4. No mode off these pairs appears in the child's description or value. The network on the r group vertices with pair labels and these unary tables has value equal to the sum of products of children over all global tuples of precisely the specified pair weights. Each admissible tuple appears for exactly one budget vector. Summing the network values over the vectors therefore gives the interpolation value modulo $\pi^{p_t}$.

A valid subset label of weight $b_e$ contributes $e^{-\theta b_e}$ to the generating product. Thus for $b_e>0$ we have
$$
 A_e\le 2^{L_e}\exp(\theta b_e+\zeta(2)N_*/(8\theta)).
$$
For $b_e=0$ there is one label. Optimize at $\theta=\sqrt{\zeta(2)N_*/(8b_e)}$ in the positive case. For any set of k pairs, summing widths and using Cauchy–Schwarz and $\sum b_e<p_t\le(3/4+o(1))MD/u_d$ gives
$$
 \sum_{e\text{ in the set}} c_e
 \le k+\sum_e L_e+(\sqrt{k\,\Xi}+o(1))\,\frac{M}{\sqrt{u_d}},
 \qquad
 \Xi=\frac{3\zeta(2)}{2\,6^2(\ln2)^2}=\frac{\pi_{\mathrm c}^2}{4\,6^2(\ln2)^2}.
$$
Here $\pi_{\mathrm c}$ is the circle constant. Group key width is $(\sqrt{5\Xi}+o(1))M/\sqrt{u_d}+5$. For the vector w of all widths, the individual estimate and the Euclidean triangle inequality give $\|w\|_2\le(\sqrt{\Xi}+o(1))M/\sqrt{u_d}+\sqrt{15}$.

For a fixed integer log shape h with nonnegative components, Section 4.7 supplies rational bilinear certificates on axes $m^{h_i}$ with rank below $m^{\Phi(h)+\eta}$ for any fixed rational $\eta>0$. Search by enumerating dense arrays and testing the coefficient identities for matrix multiplication and the rank inequality exactly. Each reference search finishes, and the uniform budget below accounts for all searches performed on the input. Each evaluation multiplies input linear forms and applies output linear forms; clearing all three arrays by a common denominator E gives a block formula scaled by $E^3$. Lift to the integer polynomial ring modulo the monic lift $\widehat f$, $Z^{q_*}-1$, and the same powers of every formal variable. At depth j divide the returned coordinates exactly by $E^{3j}$ and reduce modulo two. Coefficient lengths are polynomial in the ring dimension and s: fixed linear combinations multiply magnitudes by a constant per level and the monic reduction of one leaf product has polynomial bit cost.

Use sequential scans of tagged blocks in recursive index order on a fixed number of tapes. Align the parent streams to form one child at a time and combine its output before preparing the next child. The input/output area at each node is at most the corresponding power of R by flattening, so the recursion costs $q_*^{O(1)}s^{O(\log\lambda)}R^j$ including scans. To tile a product with axes A,B,C using a fixed positive log shape h, use the smallest power S of m at least $\min(A^{1/h_1},B^{1/h_2},C^{1/h_3})$. Pad incomplete tiles with zeros. The $O(ABC/S^{\sum h_i})$ triples of blocks give exponent $x+y+z-(\sum h_i-\Phi(h)-\eta)\min(x/h_1,y/h_2,z/h_3)$ for log dimensions x,y,z. Implement each tile's requests by emitting entries tagged by source, sorting and merging with the operand streams, then sorting by tile and local index. After each local product emit destination tags and sort and sum by destination. The input and output areas required by the streams are bounded by the work, including logarithmically many sequential sorting passes.

### Three paired groups

Partition the six group vertices uniformly into three labeled pairs. Write $W=\sum_e w_e$, $I_i$ for the internal width, and $x_1,x_2,x_3$ for the three cross widths, indexed opposite the pairs. Put $S=\sum_i x_i$ and $D_X^2=\sum_i(x_i-S/3)^2$. Form each pair table across its bridge by a rectangular product, with exterior widths on the two sides. The pair tables have forms $A(a,b),B(a,c),C(b,c)$ in their three cross strings. Form $U(b,c)=\sum_a A(a,b)B(a,c)$ and sum $U(b,c)C(b,c)$. Thus the terminal exponent is $\Phi(x_1,x_2,x_3)$ up to rank slack and polynomial factors. Any pair can be the remaining C.

### Shape-sensitive multiplication

For sorted logarithmic dimensions $a\ge b\ge c\ge0$, Section 4.7 proves the asymptotic rank exponent bound
$$
 \Phi(a,b,c)=a+b+
 \begin{cases}
 0,&c\le ab/(a+b),\\
 [c(a+b)-ab]^2/(4abc),&c>ab/(a+b).
 \end{cases}
$$
Use the zero first branch at zero arguments. Extend by sorting. The angular support identity below gives homogeneity, coordinatewise monotonicity, convexity and 1-Lipschitz continuity in the $\ell_1$ norm.

Use rational rank certificates from Section 4.7. A fixed search program processes stages $j=1,2,\ldots$ in order. At stage j it uses integer $K_j=2^{j+4}$, and for each of its finitely many integer shapes $h=(h_1,h_2,h_3)$, $0\le h_i\le K_j$, $\max h_i=K_j$, enumerates base lengths $m^{h_i}$ and rational dense bilinear decompositions until it finds one with rank below $m^{\Phi(h)+1}$. Also do this for the fixed integer reference shapes of the listed pair tilings, with rank below $m^{\Phi(h)+1/j}$. Check the coefficient identities exactly and check the rational rank comparisons by integer powers. Every stage finishes by Section 4.7, so no nonuniform rank choice enters the algorithm.

On input length s, run this search from its start for $b(s)=\lfloor\log_2(\lambda+2)\rfloor$ elementary tape steps, including copying the completed stage certificates to a separate segment. Use the last completed stage $j(s)$; for lengths before the first completed stage use trial division. Each fixed stage eventually completes within this budget, so $j(s)\to\infty$. The bit length of all usable certificate data is at most b. In particular $K_j,m,R\le 2^{O(b)}$; denominators and coefficient bit lengths after clearing are at most $O(b^2)$. These bounds also cover the cost of parsing and copying them for each multiplication.

For a product with largest log dimension $A>0$, round each $K_j x_i/A$ upward and use the corresponding grid shape, with scalar multiplication if $A=0$. Pad to the least power $\ell$ for which $m^{K_j\ell}\ge2^A$. Since $\Phi$ is homogeneous, monotone and 1-Lipschitz in the three-axis $\ell_1$ norm, its exponent is at most
$$
 \Phi(x_1,x_2,x_3)+10A/K_j+O(K_j\log_2 m).
$$
For a fixed pair shape use its tiling bound with saving discounted by at most $1/j$, which adds at most $W/j+O(b+\lambda^{O(1)})$ to the exponent. Here W is the unscaled total width of the matching instance. All padding logarithms are $\lambda^{O(1)}$ uniformly. Formation or combination of one level adds $O(b^2)$ to coefficient bit lengths, from sums of at most b rational terms cleared to integers. The single leaf product multiplies polynomial-length integer arrays. Ancestor inputs have only $O(\log\lambda)$ packet layers, each with this same uniform cost. There are at most $O(A+1)$ such levels. The tape scan and integer lifting arguments above therefore multiply the actual rank cost by $q_*^{O(1)}s^{O(\log\lambda)}$, uniformly in the chosen stage. Thus each width-based rank use charges $o(1)$ times its total width and a polylogarithmic additive exponent.

### Selecting a matching by counting exceptional partitions

The terminal bound uses $a=3/4$. Square tiling gives $F_L=aS+(3/4)\max_i Y_i$, where $Y_i=S/3-x_i$ is the centered exterior sum at pair i. A second bound is $F_Q=aS+2D_X^2/S$, using zero at S=0. To prove it, write $p_i=\cos^2\theta_i$, $\sum\theta_i=\pi/2$, and $d_i=1-p_i$. Then $h=\sum d_i$ satisfies $h+2\sqrt{d_1d_2d_3}=1$ by the cosine identity for the complementary triangle angles. Hence $3/4\le h\le1$ by AM--GM. We claim $\sum d_i^2\le h^2/3+8h/3-2$. At $h=1$ use $\sum d_i^2\le1$ and at $h=3/4$ equality of the d's. Otherwise maximizing squared sum at the fixed sum and product has two equal d's: all are positive and the two constraint gradients are independent except when all equal. The multiplier equations $2d_i=\lambda_0+\mu_0/d_i$ give at most two distinct values. Write the single value as $v^2$, $0\le v\le1$, and the repeated one as $(1-v)/2$ by the sum/product relation. The claimed difference times six is $(1-v)(v-1/2)^2(4v+12)\ge0$. Thus with $\bar p=(\sum p_i)/3$ one has $\sum(p_i-\bar p)^2\le8(3/4-\bar p)$. Completing squares gives
$$
 \sum p_i x_i\le S\bar p+2D_X^2/S+(S/8)\sum(p_i-\bar p)^2\le(3/4)S+2D_X^2/S.
$$
Normalize $\|w\|_2=1$, put $t=\sum_e w_e/\sqrt{15}$ and $z=\sqrt{1-t^2}$. In the matching estimate below all width forms, including W, S, $x_i$, and $I_i$, are evaluated on $w/\sqrt{15}$. In particular $W=t$. Degree and residual squared norms are $z^2p,z^2q$ with $q=1-p$. Incidence satisfies $UU^{\mathsf T}=4I+\mathbf1\mathbf1^{\mathsf T}$; the centered adjacency eigenvalues are 2 and $-2$ in dimensions five and nine. A form with projection norms squared D,R has variance $z^2(Dp/5+Rq/9)/15$ under uniform relabeling: the covariance is invariant on equal, adjacent and disjoint edges, and its traces on the two subspaces are D,R. D is the sum of squares of centered vertex sums divided by four. R subtracts that and the constant projection from the squared coefficient norm. The centered S indicator is residual of squared norm $12/5$. A difference of two cross widths has projection norms squared $4,4$ (eight supported coefficients and centered vertex sums $+2$ on two, $-2$ on two). Thus $\mathbb E D_X^2=z^2V_X/15$, $V_X=(4/5)p+(4/9)q$, by the pair differences identity for three values.

Put $K=3/5$, $M=4/5$, $s_0=Mt$, $\delta=S-s_0$. Its mean is zero, variance $v_S=4z^2q/225$ and absolute support at most $D_S=z\sqrt{4q/25}$. Write $v_X=z^2V_X/15$.

For a pair with exterior width $E_i$, bridge $I_i$, and exterior difference $\Delta_i$, tile at $(2,h,2)$ for rational $1\le h\le2$. Its ideal exponent is $4+(h-1)^2/h$, hence the discount is $2-1/h$. Put $\alpha=(1-1/h)^2$ and $\beta=(2-1/h)/4$. The ideal bound is the maximum of $E_i+\alpha I_i$ and $(1-\beta)E_i+I_i+\beta|\Delta_i|$. With degree weights u put $U_i=u_j+u_k$ for pair i and let $J_i$ denote the residual part of $I_i-(W-S)/3$. Then $Y_i=2U_i-2J_i$, $I_i=(W-S)/3+2U_i-Y_i/2$ and $\Delta_i=4(u_j-u_k)$ by summing vertex incidences. Both alternatives have the form
$$
 c s_0+kW+c\delta+d U_i+rJ_i+\tau |\Delta_i|/4
$$
with rows $(c,k,d,r,\tau)$
$$
\begin{array}{c|ccccc}
E&(2-\alpha)/3&\alpha/3&2+\alpha&-2+\alpha&0\\
H&(1-2\beta)/3&1/3&3-2\beta&-1+2\beta&4\beta.
\end{array}
$$
The U and J vectors sum to zero. Their expected squared norms are $z^2p/75,z^2q/135$. For U use pair inclusion probabilities $2/6,2/(6\cdot5)$ with $\sum u_j^2=z^2p/60$. For J the unscaled residual norm of each coefficient is $1/3$ squared (raw $2/3$ minus degree $1/3$, constant zero). Mixed expectation is zero by invariance and orthogonality. The signed difference obeys $\mathbb E\sum_i(\Delta_i/4)^2=z^2p/50$. For each fixed pair index its signed mixed covariances with the other terms vanish by swapping the pair's vertices. Also $\mathbb E[\delta U_i]=\mathbb E[\delta J_i]=0$: symmetry in pair labels makes these expectations independent of i, and the corresponding vectors sum to zero.

For either row, let $b=K-cs_0-kW$. For $b>0$ the probability over matchings that some pair exceeds K is bounded by
$$
 (c\sqrt{v_S}+\sqrt{2v_C/3}+\tau\sqrt{z^2p/50})^2/b^2,
 \qquad v_C=z^2(d^2p/75+r^2q/135).
$$
Use Minkowski, the maximum of three zero-sum coordinates bounded by $\sqrt{2/3}$ times their joint norm, and the maximum absolute difference bounded by its joint norm. The signed centered scalar for either orientation at a uniformly selected pair has variance
$$v=c^2v_S+v_C/3+\tau^2 z^2p/150.$$
Cantelli bounds its upper tail by $v/(v+b^2)$, by applying Markov to the square shifted by $v/b$. For $\tau=0$ there are 15 possible pairs, otherwise 30 possible oriented pairs. Each occurs in three of the 15 matchings, and its scalar cost depends only on the pair, the sign and the full width vector, since $E_i$ sums all edges leaving that pair. Thus the number of excluded matchings is at most three times the floor of the orientation count times the Cantelli bound. Also the number is at most the floor of 15 times the first probability bound. It is zero if
$$
 z\big(\sqrt{(d^2/3+\tau^2/2)/15}\sqrt p+\sqrt{((12/5)c^2+r^2/3)/15}\sqrt q\big)\le b .
$$
The support inequality follows by projecting the degree coefficient, with values $d\pm\tau$ on the pair, and by residual orthogonality. The coefficient of $\delta$ is invariant under permutations of the three pairs. Its inner products with the three $J_i$ coefficients are equal by relabeling and sum to zero, so each is zero. If $b\le0$ use 15.

For row E the support of averages over several exceptional pairs yields a sharper union bound. Write $j$ for the size of a set of distinct exceptional edges and $s_2=\sum_v d_v^2$ for its squared degree sum. Centering the coefficients $d_v/j$ on vertices gives a squared degree projection $D=(s_2/j^2-2/3)/4$ for the average of its edge indicators. The residual square is $R=1/j-1/15-D$. The E form is the sum of the two vertex degrees plus $(\alpha-2)$ times the internal edge. Thus its centered degree coefficient is $dU_i$ and its residual coefficient is $r$ times that residual edge indicator. The support for a j-edge mean is
$$
 (4c/5+k)t+z\left(\sqrt{d^2D/15}\sqrt p+\sqrt{r^2R/15}\sqrt q\right).
$$
If it is at most K the set cannot be entirely exceptional. Check even $s_2$ from $2j$ to $j(j+1)$ with $D,R\ge0$, which covers every set since each edge pair meets at most once. There are $P_j=(j(j+1)-s_2)/2$ disjoint edge pairs. Among the matchings, the union of the exceptional edges has size at most $U_j=\min(15,3j-P_j+\lfloor P_j/3\rfloor)$. Indeed each edge occurs in three matchings, each disjoint pair in one, and each full matching triple accounts for three distinct disjoint pairs. There are no fourfold intersections. To certify E count e, bound the number of exceptional edges by $r_0\le5$, using Cantelli on the 15 pairs or ruling out every set of size $r_0+1\le5$ by support. For each $1\le j\le r_0$ rule out every allowed signature with $U_j>e$. The direct pair bounds remain available.

For $F_Q$, set $Q(s)=(K-as)s/2$. If $s_0-D_S\le S\le s_0+D_S$ and $S>0$, a violation implies $D_X^2>Q(S)$. The minimum of Q over $[\max(0,s_0-D_S),s_0+D_S]$ is at an endpoint. If it is positive, a bound on the violation probability is $v_X$ divided by that minimum. For a second bound let $A$ be the matchings violating $F_Q$ and write $u=\Pr(A)$, $\gamma=|as_0-K/2|$. For $0<u<1$ put $m=|\mathbb E[\delta{\bf1}_A]|$. Centering the indicator gives $m\le\sqrt{v_Su(1-u)}$. Cauchy--Schwarz on the complementary event gives $\mathbb E[\delta^2{\bf1}_A]\le v_S-m^2/(1-u)$. Summing the expanded cutoff inequality over A yields the necessary strict bound
$$
 uQ(s_0)<v_X+\max_{0\le m\le\sqrt{v_Su(1-u)}}
\{(a/2)(v_S-m^2/(1-u))+\gamma m\}.
$$
At the endpoint $m^2=v_Su(1-u)$, so $v_S-m^2/(1-u)=(1-u)v_S$. The maximum is $(a/2)(1-u)v_S+\gamma\sqrt{v_Su(1-u)}$ if $\gamma^2(1-u)\ge a^2v_Su$, and $(a/2)v_S+\gamma^2(1-u)/(2a)$ otherwise. At $u=1$ take $(a/2)v_S$. The maximum divided by u, plus $v_X/u$, is decreasing on both branches and continuous at their junction. Therefore testing this necessary inequality at $u=j/15$ bounds the number by $j-1$ when the test fails. Bound $v_X,v_S,\gamma$ upward and $Q(s_0)$ downward, since the maximum expression before division is monotone in the three positive arguments. The radical in the first branch can be tested exactly by squaring the nonnegative remaining difference after subtracting $v_X+(a/2)(1-u)v_S$. Take the smaller of this count and the endpoint test count.

For $F_L$, use the same pair variance argument with $c=a,k=0,d=3/2,r=-3/2,\tau=0$. The linear cost itself depends on the whole matching. Use the bound zero from support, the joint Markov bound, and three times Cantelli before flooring the number of matchings. These give the two formulas with variance $a^2v_S+3v_X/16$ and joint numerator $(a\sqrt{v_S}+(3/4)\sqrt{2v_X/3})^2$. With $h=1$ the E cost equals $E_i=S-x_i$, an output area bounded by the sum of the two largest triangle axes. The formula for $\Phi$ gives $\max_i E_i\le\Phi(x)\le\min(F_L,F_Q)$. The E test can therefore be omitted for this h. Otherwise combine the lesser terminal failure count with the E and H counts.

For $t\le.6$ direct enumeration fits $W=t\le K$. Otherwise use the explicit rectangles below. A row $i,I,j,J,H,T_0,v,e,h,g$ maps to endpoints $t=.6+.4i/256$, $T=.6+.4I/256$, $p=j/32$, $P=J/32$, with tiling $1+H/100$. The symbol $T_0$ selects the quadratic Q or linear L test. The next three integers sum to at most 14 exceptions. The last is the verification margin. Disjoint interiors and total grid area $256\cdot32$ give coverage.

To verify a box, enclose square roots at precision $10^{-9}$ outward, adding $10^{-9}$ to the floored positive radical for the upper root. Bound $z^2$ above at the lower t endpoint and maximize linear combinations of p and q at interval endpoints. Enclose $s_0$ by $[4t/5,4T/5]$ and W by $[t,T]$. For a residual support of the form $A\sqrt p+B\sqrt{1-p}$, round A and B upward, clamp $A^2/(A^2+B^2)$ to the p interval and evaluate there with upward roots. Write D for this last radial support. For comparing a complete linear cost to K, set $\ell=4c/5+k$ and maximize $\ell v+D\sqrt{1-v^2}$ for $v\in[t,T]$. Its stationary point is $\ell/\sqrt{\ell^2+D^2}$. If this lies inside the interval use the upper root $\sqrt{\ell^2+D^2}$; otherwise use the nearer endpoint, with the root rounded upward. The comparisons to the endpoints can use squares. If this upper cost is at most K, the exception count is zero. This rule also applies to $F_L$ with $c=a,k=0,d=3/2,r=-3/2,\tau=0$.

In the quadratic counts minimize Q and maximize the absolute drift at the stated interval endpoints as before. There is always the extra cap of 14 on the $F_Q$ count. Indeed $K\ge aM$, and $(aM^2/2)t\ge(4/75)(1+t)$ for $t\ge.6$. Thus for $t<1$, $Q(s_0)\ge(aM^2/2)t(1-t)\ge(4/75)(1-t^2)\ge v_X+(a/2)v_S$. The conditional test at $u=1$ rules out 15, and at $t=1$ the widths are equal so $F_Q\le K$. For the other tests use a lower cutoff rounded outwards, and default to count 15 if it is nonpositive. Divide support bounds by K and probability bounds by $(k+1)$ over the ensemble size to exclude k+1 violations. For pairs count them before taking their matching union. For $F_Q$ use $u=(v+1)/15$. Its support-cutoff Markov ratio is $v_X/(u\inf Q(S))$. The expanded first-branch ratio is $\gamma^2 v_Su(1-u)/G^2$ with $G=u\inf Q(s_0)-v_X-(a/2)(1-u)v_S\ge0$. If both are zero the strict necessary inequality fails. The second branch divides its upper right side by $u\inf Q(s_0)$. At $u=1$ the uniform test uses $(4/75)(1+t)/((aM^2/2)t)$. For the E set test take the maximum of its cardinality-test ratio and the support ratios for the forbidden signatures. Take the least applicable ratio for each count, zero for absorbed E. Skip nonpositive denominators except the explicit zero case. Because violations are strict, ratios at most one certify the counts. The tabulated g is $10^5$ minus the upper integer ceiling of $10^5$ times the largest of the three count-test ratios.

```text
0 64 0 16 0 Q 10 0 0 2212
0 32 16 32 54 L 8 6 0 15
32 64 16 24 20 L 8 6 0 49
32 64 24 32 60 L 8 6 0 86
64 96 0 16 0 Q 9 0 0 1522
64 72 16 24 25 Q 8 6 0 583
72 80 16 24 25 Q 8 6 0 535
80 88 16 24 25 Q 8 6 0 520
88 96 16 24 25 Q 8 6 0 520
64 80 24 32 60 L 8 6 0 89
80 88 24 32 58 L 8 6 0 78
88 96 24 28 42 Q 8 6 0 149
88 96 28 32 56 Q 8 6 0 65
96 128 0 16 0 Q 10 0 0 1343
96 104 16 20 10 Q 8 6 0 717
96 104 20 24 25 Q 8 6 0 538
104 112 16 20 10 Q 8 6 0 717
104 112 20 24 25 Q 8 6 0 592
96 104 24 28 40 Q 8 6 0 68
96 104 28 32 54 Q 8 6 0 80
104 112 24 28 38 Q 8 6 0 14
104 112 28 32 50 Q 8 6 0 1
112 120 16 20 10 Q 8 6 0 734
112 120 20 24 20 Q 8 6 0 28
120 128 16 20 10 Q 8 6 0 792
120 128 20 24 20 Q 8 6 0 156
112 120 24 28 38 Q 8 6 0 171
112 120 28 32 48 Q 8 6 0 68
120 128 24 28 36 Q 8 6 0 186
120 128 28 32 44 Q 8 6 0 27
128 160 0 16 0 Q 11 0 0 1362
128 136 16 20 10 Q 8 6 0 891
128 136 20 24 20 Q 8 6 0 329
136 140 16 20 5 Q 8 6 0 65
140 144 16 20 5 Q 8 6 0 153
136 140 20 24 20 Q 8 6 0 551
140 144 20 24 20 Q 8 6 0 681
128 132 24 28 33 Q 8 6 0 134
132 136 24 28 33 Q 8 6 0 273
128 136 28 32 42 Q 8 6 0 155
136 140 24 28 30 Q 8 6 0 108
140 144 24 28 30 Q 8 6 0 272
136 140 28 32 38 Q 8 6 0 159
140 144 28 32 36 Q 8 6 0 167
144 148 16 20 5 Q 8 6 0 256
148 152 16 20 5 Q 8 6 0 372
144 148 20 24 15 Q 8 6 0 71
148 152 20 24 15 Q 8 6 0 226
152 156 16 20 5 Q 8 6 0 502
156 160 16 18 0 Q 8 0 0 615
156 160 18 20 5 Q 8 6 0 649
152 156 20 24 15 Q 8 6 0 397
156 160 20 22 10 Q 8 6 0 633
156 160 22 24 15 Q 8 6 0 584
144 148 24 28 30 Q 8 6 0 450
148 152 24 28 25 Q 8 6 0 62
144 148 28 32 33 Q 8 6 0 86
148 152 28 32 30 Q 8 6 0 0
152 156 24 28 25 Q 8 6 0 267
156 160 24 26 20 Q 8 6 0 525
156 160 26 28 25 Q 8 6 0 489
152 156 28 32 30 Q 8 6 0 220
156 160 28 32 30 Q 8 6 0 457
160 192 0 16 0 Q 12 0 0 1916
160 164 16 18 0 Q 8 0 0 755
160 164 18 20 5 Q 8 6 0 811
164 168 16 18 0 Q 8 0 0 911
164 168 18 20 5 Q 8 6 0 813
160 164 20 22 10 Q 8 6 0 816
160 164 22 24 15 Q 8 6 0 757
164 168 20 22 5 Q 8 6 0 47
164 168 22 24 10 Q 8 6 0 158
168 176 16 20 0 Q 9 0 0 80
168 170 20 22 5 Q 8 6 0 264
170 172 20 22 5 Q 8 6 0 380
168 170 22 24 10 Q 8 6 0 395
170 172 22 24 10 Q 8 6 0 522
172 174 20 22 5 Q 8 6 0 502
174 176 20 22 5 Q 8 6 0 628
172 174 22 24 10 Q 8 6 0 653
174 176 22 24 10 Q 8 6 0 644
160 164 24 26 15 Q 8 6 0 3
160 164 26 28 20 Q 8 6 0 79
164 168 24 26 15 Q 8 6 0 240
164 168 26 28 20 Q 8 6 0 333
160 164 28 32 25 Q 8 6 0 170
164 168 28 32 25 Q 8 6 0 439
168 172 24 26 15 Q 8 6 0 497
168 172 26 28 20 Q 8 6 0 607
172 174 24 26 15 Q 8 6 0 698
174 176 24 26 10 Q 8 6 0 85
172 176 26 28 15 Q 8 6 0 173
168 172 28 32 20 Q 8 6 0 119
172 176 28 32 20 Q 8 6 0 425
176 184 16 20 0 Q 9 0 0 531
176 178 20 22 5 Q 8 6 0 733
178 180 20 21 0 Q 8 0 0 219
178 180 21 22 5 Q 8 6 0 898
176 178 22 24 10 Q 8 6 0 618
178 180 22 24 5 Q 8 6 0 124
180 182 20 21 0 Q 8 0 0 356
180 182 21 22 5 Q 8 6 0 1042
182 184 20 22 0 Q 9 0 0 96
180 182 22 23 5 Q 8 6 0 647
180 182 23 24 5 Q 8 6 0 277
182 184 22 23 5 Q 8 6 0 801
182 184 23 24 5 Q 8 6 0 436
184 192 16 20 0 Q 10 0 0 1071
184 188 20 22 0 Q 9 0 0 251
184 185 22 23 5 Q 8 6 0 962
185 186 22 23 5 Q 8 6 0 1045
184 186 23 24 5 Q 8 6 0 602
186 188 22 23 0 Q 9 0 0 44
186 187 23 24 5 Q 8 6 0 775
187 188 23 24 5 Q 8 6 0 864
188 192 20 22 0 Q 9 0 0 581
188 190 22 23 0 Q 9 0 0 218
188 189 23 24 5 Q 8 6 0 954
189 190 23 24 5 Q 8 6 0 1047
190 192 22 24 0 Q 9 0 0 64
176 178 24 26 10 Q 8 6 0 236
178 180 24 26 10 Q 8 6 0 393
176 180 26 28 15 Q 8 6 0 486
180 182 24 26 10 Q 8 6 0 556
182 184 24 26 10 Q 8 6 0 704
180 182 26 28 10 Q 8 6 0 8
182 184 26 28 10 Q 8 6 0 184
176 180 28 30 15 Q 8 6 0 106
176 180 30 32 15 Q 8 6 0 68
180 184 28 30 15 Q 8 6 0 453
180 184 30 32 15 Q 8 6 0 415
184 186 24 25 5 Q 8 6 0 268
184 186 25 26 10 Q 8 6 0 805
186 188 24 25 5 Q 8 6 0 445
186 188 25 26 5 Q 8 6 0 144
184 186 26 28 10 Q 8 6 0 367
186 188 26 28 10 Q 8 6 0 557
188 190 24 25 5 Q 8 6 0 455
188 190 25 26 5 Q 8 6 0 332
190 191 24 25 5 Q 8 6 0 821
191 192 24 25 5 Q 8 6 0 919
190 192 25 26 5 Q 8 6 0 528
188 190 26 28 10 Q 8 6 0 755
190 192 26 28 5 Q 8 6 0 43
184 188 28 30 10 Q 8 6 0 40
184 188 30 32 10 Q 8 6 0 16
188 190 28 30 10 Q 8 6 0 436
190 192 28 30 10 Q 8 6 0 645
188 192 30 32 10 Q 8 6 0 413
192 224 0 16 0 Q 14 0 0 3544
192 208 16 24 0 Q 12 0 0 257
192 193 24 25 5 Q 8 6 0 1020
193 194 24 25 0 Q 8 0 0 56
192 193 25 26 5 Q 8 6 0 731
193 194 25 26 5 Q 8 6 0 836
194 196 24 25 0 Q 9 0 0 159
194 195 25 26 5 Q 8 6 0 943
195 196 25 26 5 Q 8 6 0 1052
192 194 26 27 5 Q 8 6 0 474
192 194 27 28 5 Q 8 6 0 254
194 196 26 27 5 Q 8 6 0 690
194 196 27 28 5 Q 8 6 0 472
196 200 24 26 0 Q 9 0 0 106
196 197 26 27 5 Q 8 6 0 914
197 198 26 27 5 Q 8 6 0 1029
196 198 27 28 5 Q 8 6 0 700
198 200 26 27 0 Q 9 0 0 102
198 200 27 28 5 Q 8 6 0 937
192 194 28 30 10 Q 8 6 0 862
194 196 28 30 5 Q 8 6 0 201
192 196 30 32 10 Q 8 6 0 840
196 198 28 30 5 Q 8 6 0 433
198 200 28 30 5 Q 8 6 0 674
196 200 30 32 5 Q 8 6 0 422
200 208 24 28 0 Q 10 0 0 150
200 202 28 30 5 Q 8 6 0 925
202 204 28 30 0 Q 9 0 0 185
200 204 30 32 5 Q 8 6 0 914
204 208 28 32 0 Q 9 0 0 450
208 224 16 32 0 Q 13 0 0 1022
224 256 0 32 0 Q 14 0 0 3895
```

On the actual unscaled widths use direct index enumeration if $(\sum_e w_e)^2\le (27/5)\|w\|_2^2$. Otherwise try the finitely many listed h values and the 15 matchings, and minimize the rational maximum of the three pair bounds and $\min(F_L,F_Q)$. The ideal assembly cost is at most $K_0\|w\|_2$ with $K_0=(3/5)\sqrt{15}$. Include the uniform added rank slack $o(1)\|w\|_2$ and polylogarithmic padding exponent from the completed stage. The successful matching can use any of its pairs as C.

Store large tables in delimited tape segments and use bottom-up sequential merge sort with logarithmically many passes. Before a budget vector's child phase move heads to their segment ends, charged to the old or new segment. Completed tables stay idle and the current table is append-only. A child only appends, accesses and discards its own top segments. Thus it never scans ancestor streams. Do local joins after the child phase and discard the vector's streams. Keep polynomial-length counters and descriptions separately by depth.

### Joint evaluation of the first child table

A root packet vertex depends only on its incident markers in that packet, a local bag. Graph and ports are independent of the choices. Isolated root packets can keep their labels and contribute scalar entries. If the child has at most H edges, enumerate its internal assignments separately for each root table key.

Otherwise apply 4.1--4.5 with extra constraints on the new-side root packets. For each incident root pair e, attach weight $B_C$ at each packet of that pair at the fixed root coordinate, zero elsewhere. Its total $C_e=(2/r^2+o(1))M_0$, by 4.2. Require each coordinate and symbol of the new labels to receive at most $(1+1/\lambda)C_e/r+1$ of this weight. Under independent uniform words the mean is $C_e/r$ and every contribution is at most B. The potential with base $1+1/(B\lambda^2)$ has expectation $\exp(-\Omega(C_e/(B\lambda^3)))$. Add these $O(r^2u_d)$ potentials to the existing second-stage potential before fixing words. The sum is $o(1)$ and uses the same rational conditional products. The labeling is independent of array indices.

At a center of the joint call, a root bag goes wholly to the child group containing its root packet vertex. Those vertices are retained old vertices in the grandchildren, with their array entries specialized to the local root choices. Split each root pair budget $b_e$ into $r$ nonnegative sub-budgets according to this routing. With five root pairs, there are polynomially many splits. Count and unrank restricted subsets by suffix tables. Concatenation bijects with full root choices for that split, and ranking converts both ways.

For each split and current budget, form a grandchild table indexed by restricted root and incident current labels, evaluating entries by scalar recursion. The root generating function now uses capacity at most $(1/r+o(1))C_e$ per restricted root pair, the same root mode spacing and the same root precision. Thus the restricted root label width at any grandchild is at most $\sqrt{5/6}\sqrt\Xi R_0+o(R_0)$, by the 4.5 Cauchy--Schwarz estimate with at most five pairs and total root budget at most the root precision.

Interleave three schedules, using the first result. In units $\sqrt\Xi X$, the restricted root widths $e_j$ satisfy $e_j^2\le(5/6)b_j/p_{t_0}+o(1)$ by the restricted count, with total root sub-budget $b_j$ in j and root precision $p_{t_0}$. Thus $\sum_j e_j^2\le5/6+o(1)$ and $E=\sum_j e_j\le\sqrt5+o(1)$. All displayed clock bounds have slack to absorb the rank and width corrections. The full-key schedule costs at most $1.52+K_0\rho+o(1)<2.30$ when $E\le1.52$.

For $1.52<E\le2.175$ choose C to have the largest combined restricted root width b among the three pairs. Then $E/3\le b\le1.291$ and its complement has width $a=E-b\le1.45$. Prepare U and C, repeating the local clock over each half's own root choices, at a cost below $1.45+.779=2.229$ in normalized units. The two halves combine at exponent $\Phi(E-b,P,b)$ with $P<.779$ the exterior width of C, since it is an output area of the triangle product. The function is convex in b and monotone in all its individual axes. Check b at $E/3,1.291$ and then take $E=2.175$ in both formulas. The ideal rank exponents at shapes $(1.45,.779,.725)$ and $(.884,.779,1.291)$ are below $2.302$.

For the third schedule write $b_i$ for the root widths of the three pairs and $P_i=S-x_i$ for their output widths, all in the same normalized units. The last schedule chooses C minimizing $P_i-\frac25(b_i-E/3)$, by direct rational comparisons. Since $\sum_i b_i=E$, the chosen C satisfies $P\le\frac23 S+\frac25(b-E/3)$. The angular support bound gives $\Phi(x)\ge(3/4)S$ by the equal-angle triple. Hence $(2/3)S\le(8/9)K_0\rho+o(1)<.692$, so $P\le.692+\frac25(b-E/3)$ in the range under consideration. Put $h=b-E/3$. The root norm inequality gives $|h|\le \Delta(E):=\sqrt{2(5-E^2)}/3$: center the indicator of two vertices by subtracting $1/3$ and apply Cauchy--Schwarz to the centered root width vector.

For $E\ge2.175$, its final multiplication has exponent bounded by $\Phi(2E/3-h,.692+.4h,E/3+h)$. This is convex in h and increases with E for fixed h. For each row use E at its upper endpoint and $h=\pm$ its radius. The radius rounds $\Delta$ at the lower endpoint upward. Substitute in $\Phi$ to obtain the strict upper bound.

| E interval | radius | rank upper bound |
| --- | ---: | ---: |
| 2.175–2.185 | .244666 | 2.300521 |
| 2.185–2.195 | .223992 | 2.300054 |
| 2.195–2.205 | .201095 | 2.300393 |
| 2.205–2.215 | .175104 | 2.301451 |
| 2.215–2.225 | .144357 | 2.303129 |
| 2.225–2.235 | .104749 | 2.305268 |
| 2.235–2.236068 | .032575 | 2.299489 |

Form each pair table for its own keys. Each pair has restricted width at most $E/3+\Delta(E)\le2.175/3+\Delta(2.175)<.970$, since this expression decreases on $[2.175,\sqrt5]$. Forming its individual table, including expanding only the missing labels of its own pair, therefore costs below $.970+.779$. If the other two pair tables are $A(r_A,a',b')$ and $B(r_B,a',c')$, form $U(r_A,b',r_B,c')$ by multiplying along $a'$ once for all $r_A,r_B$. Here $r_A,r_B$ are the respective restricted key pairs and $a',b',c'$ are the triangle strings. The outer axes of this multiplication have log widths $Y=x_2+e_A$, $Z=x_3+e_B$, where $e_A,e_B$ are the pair root widths, and its inner axis has width $x=x_1$. The sum $Y+Z\le 2E/3+.692-.6h\le2E/3+.692+.6\Delta(E)<2.29$. The last expression decreases for $E\ge2.175$ by differentiating $\Delta$. Each $x_i\le2\rho+o(1)<.667$, by its four edge widths, and each two-axis sum $x_i+x_j<.779$ by the terminal rank. Thus
$$
 0\le x\le.667,\quad 0\le Y,Z\le1.637,\quad Y+Z\le2.29,\quad x+Y,x+Z\le1.749 .
$$
To verify its rank bound, the vertices, modulo interchange of Y and Z, are
$$
 (0,0,0),(0,1.637,0),(0,1.637,.653),(.112,1.637,0),(.112,1.637,.653),
 (.604,1.145,1.145),(.667,0,0),(.667,1.082,0),(.667,1.082,1.082).
$$
They follow by intersecting triples of boundary planes of the displayed inequalities and retaining feasible points. Convexity of $\Phi$ and exact substitution bound the rank below $2.292$. Contract U and C over their exterior tuple. Rerank by full keys and sum the disjoint budget splits before interpolation. Padded indices are zero. Stream costs are polynomial multiples of their areas. The joint exponent including rank slack is below $2.307$.

### 4.6. Total clock

For a call with M edges put $R=M/\sqrt{u_d}$. Child key width is $(\sqrt{5\Xi}+o(1))R$ and local assembly width $(K_0\sqrt\Xi+o(1))R$. Each child keeps $u_d$ and at most $\rho=.333333335$ of M. Thus an ordinary scalar call has structural exponent at most $(B_0\sqrt\Xi+o(1))R+H$, $B_0=\sqrt5/(1-\rho)>K_0$, by the ancestor geometric series plus local assembly or leaf enumeration. Across $O(\log\lambda)$ levels the polynomial centers, samples, budgets, arithmetic, coefficient arrays and scans contribute $O(\lambda(\log\lambda)^2+\log(q_*+1)\log\lambda)=o(s/\sqrt\lambda)$ uniformly. The initial gate computations and TM2 simulation are subleading.

Write $X=(6+o(1))s/\sqrt{\epsilon_*\lambda}$ with $R_0\le X$ and $R_1\le\rho X$. The now exact scaled matching clock has ideal width $K_0=(3/5)\sqrt{15}$; the chosen rank stage adds a uniform $o(1)$ in normalized units. Root assembly therefore costs exponent $(K_0\sqrt{\Xi}+o(1))X$. The joint first-child schedule fits $(2.307\sqrt{\Xi}+o(1))X$. Its grandchild calls have restricted root indices and the ordinary scalar cost below $2.04\sqrt{\Xi}X+o(X)$. A first child below H edges fits $(\sqrt{5\Xi}+o(1))X+H$. Since $H=o(X)$, the root controls. The resulting upper bound on the limiting coefficient is
$$
 \kappa=\frac{3\pi_{\mathrm c}}{10\ln 2}\sqrt{30\log_2 6},
$$
by the expressions for $K_0,\Xi,\epsilon_*$. The factor-query count and replacing $\lambda$ by $L(n)$ contribute lower-order terms. This yields a function $\varepsilon(n)\to0$ with the stated bound for the one uniform machine.

### 4.7. Rational rank for fixed shapes

Use [Strassen's spectrum theorem](https://doi.org/10.1515/crll.1988.384.102) over $\mathbb C$: asymptotic rank is the maximum over additive, multiplicative, restriction-monotone characters $\phi$. Degenerations also are monotone: interpolate the Nth tensor power using $O(N)$ evaluations after clearing Laurent powers, then take Nth roots. The length-k dot product $B_i(k)$ with scalar leg i has character $k^{p_i}$, $0\le p_i\le1$, by sandwiching powers of k between powers of two. Matrix multiplication is a product of three such tensors, one per index.

Use the argument of [Uznański](https://arxiv.org/html/2610.10494v2#S5). For matched sectors $T_h$ disjoint on the two legs other than i, $p_i>0$ gives $\phi(T)^{1/p_i}\ge\sum_h\phi(T_h)^{1/p_i}$. To separate m sectors, sum $2m$ copies indexed by $\ell$ with variable substitutions
$$
 x_a\mapsto\sum_g\zeta^{\ell g}X_{ag},\quad
 y_{hb}\mapsto\sum_u\zeta^{\ell(u-h)}Y_{hbu},\quad
 z_{hc}\mapsto(2m)^{-1}\sum_v\zeta^{-\ell v}Z_{hcv},
$$
where $g,u,v\in[1,m]$ and $\zeta$ has order $2m$. The sum retains $g+u=h+v$. Scale the new variables by parameter powers $g^2,2hu-h^2,-2hv$ respectively. The total power is $(g-h)^2$, so the limit $g=h,u=v$ gives $\bigoplus_h T_h\otimes B_i(m)$. In $T^{\otimes N}$ keep a fixed type $(n_h)$ on its unshared legs. Separation with $m'=\binom{N}{(n_h)}$ gives $2\phi(T)^N\ge(m')^{p_i}\prod_h\phi(T_h)^{n_h}$. Raise to $1/p_i$, sum over types, apply the multinomial theorem and take Nth roots.

Write $C_{ij}(r,s)$ for polynomial convolution on input legs i,j with lengths r,s. Its rank is $r+s-1$ by evaluation and output flattening. Let $f_{ij}=\phi(C_{ij})$. For two length-s inputs $a,b$, put $p=a+tb$, $h=b-p_st^{s-1}$ with $p_s=[t^s]p$. Their lengths are $s+1,s-1$. For a common length-r multiplier f the analogous change on the outputs gives $fp$ and $fh+p_st^{s-1}(f-f_{r-1}t^{r-1})$. Scaling h inversely and its output directly leaves convolutions of lengths $s+1,s-1$ in matched sectors. Their source is $C_{ij}(r,s)\otimes B_i(2)$, so $f_{ij}^{1/p_i}$ is discretely concave in s.

In $C_{ij}(r,3s+r-1)$ split the long input at s and $2s+r-1$, the output at $s+r-1$ and $2s+r-1$. Scale the middle input directly and output inversely. Only corresponding sectors survive. The outer two are $C_{ij}(r,s)$; middle indices $(r-1-u,s+u+v,s+r-1+v)$ give $C_{ik}(r,s)$ for the remaining leg k. Thus
$$
 f_{ij}(r,3s+r-1)^{1/p_i}\ge 2 f_{ij}(r,s)^{1/p_i}+f_{ik}(r,s)^{1/p_i}.
$$
Replication gives $f_{ij}(mr,ms)\ge m f_{ij}(r,s)$: expand length-m blocks in powers of $t^m-1$, give blocks of indices a,b,c weights $-a,-b,c$, retain output $c<r+s-1$, and take the limit of zero total weight. Only remainders with $a+b=c$ survive. Evaluate the remainders at the m roots of $t^m-1$ to separate the copies. Restriction from equal lengths then gives $f_{ij}\ge\min(r,s)$.

For rational lengths set $g(r,s)=\sup_q f(qr,qs)/q$ with integral arguments. Replication aligns any finite approximations at a common multiple scale. Hence concavity and the tripling inequality transfer, using $3s+r$ for the long length. Monotonicity and homogeneity extend g continuously to positive real lengths by multiplying both axes by $1\pm\delta$. Put $P_{ij}(t)=g_{ij}(1,t)^{1/p_i}$. The concave profiles are nondecreasing and satisfy $P_{ij}(3t+1)\ge2P_{ij}(t)+P_{ik}(t)$. Dividing by t gives a common limiting slope L. Iterating the summed inequality gives $P_{ij}(t)+P_{ik}(t)\le L(2t+1)$, with $L>0$ by positivity. The offsets above Lt are nonnegative and increasing by the secant bound. Thus $Lt\le P_{ij}(t)\le L(t+c_{ij})$ with $c_{ij}+c_{ik}\le1$ and $c_{ij}\ge0$.

If all $p_i>0$, differentiate $g_{ij}(r,s)=rP_{ij}(s/r)^{p_i}=sP_{ji}(r/s)^{p_j}$ at simultaneous differentiability ratios. Euler's identity and the secant lower bounds give $1\ge p_is/(s+c_{ij}r)+p_jr/(r+c_{ji}s)$, extending by continuity. Nonnegativity of the resulting quadratic in $r/s$ implies
$$
 \sqrt{c_{ij}c_{ji}}\ge(\sqrt{p_ip_j}-\sqrt{(1-p_i)(1-p_j)})_+.
$$
Indeed the coefficients are $c_{ij}(1-p_j),1+c_{ij}c_{ji}-p_i-p_j,c_{ji}(1-p_i)$ and the middle one is at least minus twice the geometric mean of the outer two. For $\theta_i=\arccos\sqrt{p_i}$, if their sum S is below $\pi/2$, all $p_i>0$ and the preceding bound is at least $\cos(\theta_i+\theta_j)$. For $x_i=\cos\theta_i$, product-to-sum gives $\sum_{j\ne i}\cos(\theta_i+\theta_j)x_j=x_i+\cos S\cos(\theta_j-\theta_k)>x_i$ with j,k the other indices. This contradicts $2\sum_{i<j}\sqrt{c_{ij}c_{ji}}x_ix_j\le\sum_i x_i^2$ by the offset row sums and AM--GM. Hence $S\ge\pi/2$.

Reduce angles to sum $\pi/2$. For positive weights $a_i$, planar unit vectors with consecutive turns $\pi-2\theta_i$ have pairwise inner products $-\cos(2\theta_i)$ opposite i. Squaring their weighted sum with lengths $\sqrt{a_ja_k/a_i}$ bounds $2\sum a_i\cos(2\theta_i)$ by $ab/c+ac/b+bc/a$. Hence the objective is at most $(a+b+c)/2+(ab/c+ac/b+bc/a)/4$. For sorted axes with $0\le c\le ab/(a+b)$, increase c to the threshold to get $a+b$ (b zero is immediate). Otherwise the reciprocal side lengths make a triangle and give equality. This is $\Phi$ in 4.5.

A complex rank formula for a rational tensor power solves rational polynomial equations. The weak Nullstellensatz supplies algebraic coefficients, lying in a finite extension K of $\mathbb Q$. Take tensor powers over K first, then replace each multiplication by at most $[K:\mathbb Q]^2$ rational rank terms using a basis, embedding and projection. Taking roots removes this factor, establishing the rational asymptotic rank bound.


## 5. Strict comparison

Exact accepted Level 3 entry 24fc4739-7b64-40d2-869f-b251f6e412b5 has bound $2^{O(n/L(n)^{\gamma_3})}$, where $\gamma_3=\log_2(12/11)/2<1/2$. For any f in the new class, its leading coefficient is bounded eventually by some absolute B because its additive term tends to zero. Then $B L(n)^{\gamma_3-1/2}\to0$, hence $f(n)\le2^{n/(2L(n)^{\gamma_3})}$ eventually. This proves containment in the prior class and the common prior witness $g(n)=2^{n/L(n)^{\gamma_3}}$ has $f(n)/g(n)\le2^{-n/(2L(n)^{\gamma_3})}\to0$. The claimed score is Level 4.
