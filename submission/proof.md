# Deterministic factoring with analytic partition estimates

Let $L(n)=\log_2(n+2)$ for input bit length n. One uniform deterministic finite-alphabet Mathlib TM2 computes Nat.minFac with time $O(2^{(12653/1000)n/\sqrt{L(n)}})$, with canonical Computability.encodeNat on input and output. The outer constant is absolute.

## 1. Divisor-prefix queries

For $N\ge2$, query exact first-factor lengths $2,\ldots,\lceil n/2\rceil$, then build the least first factor of the first successful length by high-bit prefix tests. If none succeeds, return N. Each query counts pairs $xy=N$ with the specified x length k and prefix and with y of at most $n-k+1$ bits, a bound implied by $x\ge2^{k-1}$. A composite has a factor at most $\sqrt N$. There are at most 2n queries. Handle zero and one separately with 2 and 1.

For integers $1\le v<2^n$, the divisor count is at most $2^{3n/\log_2 n}$ eventually: primes $\le\sqrt n$ contribute at most $\sqrt n\log_2(n+1)$ to its logarithm, and higher primes have sum of exponents at most $2n/\log_2 n$. For any nonempty query choose a valid first factor $x_0$. Among the moduli $q_*=1,\ldots,Q_*=2^{8\lceil n/\lfloor\log_2 n\rfloor\rceil}$ some modulus divides no other candidate difference $x-x_0$, since the union of their divisor sets has size at most $2^{6n/\log_2 n}$. Its bucket is odd. Compute all bucket parities over $\mathcal A=\mathbb F_2[Z]/(Z^{q_*}-1)$. A nonzero result certifies existence. There are $2^{O(n/\log n)}$.

## 2. A fused multiplication network

Take the largest $m$ with $(3^{2m})^{10000000}\le n^{9999999}$ and let $f_0=2m$, $J=3^{f_0}-1$, $a=3^m-1$, $b=3^m+1$. Thus $J=ab=\Theta(n^{.9999999})$ and $a,b=\Theta(n^{.49999995})$. Use trial division for the finitely many lengths with $m<1$. Set $w_0=\lceil(n+1)/(J-1)\rceil$, $B=2^{w_0}$. The operand digit counts $\lceil k/w_0\rceil$ and $\lceil(n-k+1)/w_0\rceil$ sum to at most J. Check padding, operand bounds and prefix locally.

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

Let $b'$ be the number of representative residues. All orbits divide $2m$ since $3^m\equiv-1\pmod b$. A shorter orbit of length d divides $2m$ and has $d=m$ or $d\le2m/3$. Fixed residues for $d=m$ number $\gcd(b,3^m-1)=2$, and for other d at most $3^d-1$. Thus at most $O(m3^{2m/3})$ residues have short orbits, giving $b'=(1+o(1))b/f_0$. Each gate pair uses $3m_0$ bits, so the root has $3m_0ab'=(6+o(1))n$ edges because $w_0J=(1+o(1))n$, $\log_2 P=2w_0+O(\log n)$ and $J\log n=o(n)$. Root degrees and local free digit bits are $O(n^{.5000001})$, allowing $2^{O(n^{.5000001})}\operatorname{poly}(n,q_*)$ entry time. The count ring is separate.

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

A call has M edges. If $M\le H$, sum its tensor products over the $2^M$ assignments. Otherwise at every depth use
$$
 r=8,\quad\epsilon=1666666/10000000,\quad
 u_d=\lfloor\epsilon\lambda\rfloor,\quad
 \tau=16\lceil\log_2(\lambda+2)\rceil,\quad
 a=u_d+\tau,\quad B=2^a,\quad Q=r^{2u_d}.
$$
$B=O(s^{.166668})$, $T=r^{u_d}=\Theta(s^{.4999998})$ and $Q=O(s^{.9999996})$ since $\log_2 8=3$. The child edge bound $.250000001M$ gives $O(\log\lambda)$ depth. These eventual estimates justify the inductions simultaneously. Direct enumeration covers earlier lengths.

### 4.2. One-sided labeling and port packing

Put $T=r^{u_d}=\sqrt Q$ for the number of possible words. At the root assign both sides' gates across these words as evenly as possible. Each label-pair load is $N_{\xi,\eta}=3m_0 A_\xi U_\eta$ with $A_\xi=a_{\mathrm{FFT}}/T+O(1)$, $U_\eta=b'_{\mathrm{FFT}}/T+O(1)$, where $a_{\mathrm{FFT}},b'_{\mathrm{FFT}}$ denote the transform dimensions. The absolute deviations from $M/Q$ are $O(s^{.5000001}/T+s^{.0000002})$, so their L1 sum is $O(Ts^{.5000001}+Qs^{.0000002})=o(M)$, since both powers have exponent below one.

Descendant packets have maximum degree $\Delta_{\rm new}\le2B$. There are no old degrees above $O(s^{.5000001}+B)$ since none increases when retained. For a parent packet, the old word on its side determines its orientation. Each orientation has at most $2^\tau$ ports per side, so the multiplicity between any old vertex and packet is at most $m_*=2^\tau$.

Sort the old vertices in decreasing degree, pad with degree-zero vertices, and partition into batches of T. Assign the T words bijectively within each batch. The spread of the total word loads is bounded by $\Delta_{\rm old}$ for any such assignment: the sum of the degree ranges within the disjoint sorted batches is at most the largest degree. Let $v_{\xi,w}$ be the multiplicity from word $\xi$ into packet w. With independent uniform permutations in the batches, for fixed $\xi,w$ it is a sum of independent nonnegative integers bounded by $m_*$, of total mean $\deg(w)/T<1$ eventually. Put $a_*=1+1/m_*$ and $J_*=32m_*\lambda$. For $0\le Y\le m_*$ the chord bound gives $\mathbb E a_*^Y\le1+2\mathbb E Y/m_*$. Also $\ln a_*\ge1/(2m_*)$. Thus $\mathbb E a_*^{v_{\xi,w}-J_*}\le e^{2-16\lambda}$. Summing over all words and packets gives less than one eventually, since each side has polynomially many vertices, in fact at most $2M$ nonisolated packets and $T\le\sqrt{s}$.

Fix the old permutations by successively trying the unused words for each vertex and choosing the least exact conditional expectation of the above potential sum. Each pair's term is a product over independent batches of averages over allowed placements of the word. Polynomially many powers of rational $a_*$ with polynomial exponents give polynomial bit time. The potential stays below one, hence $v_{\xi,w}<J_*$ everywhere.

Now choose the other-side words by independent uniform labels in a second conditional-expectation argument. For fixed $\xi,\eta$, $N_{\xi,\eta}$ is a sum of independent weights at most $J_*$, with mean $\mu=m_\xi/T$, where $m_\xi$ is the old load. Uniformly $\mu=(1+o(1))M/Q$ since $T\Delta_{\rm old}=o(M)$ and the old spread is bounded. Set $a'=1+1/(J_*\lambda^2)$, $\vartheta=\ln a'$, $U=\lceil(1+1/\lambda)\mu\rceil$, $L'=\lfloor(1-1/\lambda)\mu\rfloor$. For $0\le Y\le J_*$, the power series gives
$$
 \mathbb E e^{\pm\vartheta Y}\le 1\pm\vartheta\mathbb E Y+\vartheta^2J_*\mathbb E Y
$$
when $\vartheta J_*\le1/2$, by bounding the quadratic remainder and using $Y^2\le J_*Y$. Hence the expectation of $(a')^{N_{\xi,\eta}-U}+(a')^{L'-N_{\xi,\eta}}$ is at most $2e^{-\vartheta\mu/(2\lambda)}$ eventually. Since $Q=O(s^{.9999996})$, $M>H$, and $J_*$ is polynomial in $\lambda$, the sum of the bound over all Q pairs is below one. Fix the new labels by minimizing its conditional expectation exactly. Each term is a product of averages over the independent remaining words, so the work and integer bit lengths are polynomial in s. The final loads lie strictly between their two thresholds and are uniformly $(1+o(1))M/Q$.

Group labels by their unordered pairs in all coordinates. For one class let K be the span of the $\pi^j$ with equal labels (among $j<u_d$), and $k_C$ its orientation count. Here $k_C=2^{u_d}/|K|$. Round its maximum orientation load to a multiple of $2^{a-u_d}$ and pad each orientation to that load $P(\gamma)$. Split each orientation into $P(\gamma)/2^{a-u_d}$ equal chunks of size $2^{a-u_d}$. Each packet takes one chunk from every orientation, giving capacity $B_C=2^{a-u_d}k_C=B/|K|$. Slots use the retained binary coordinates, omitting those of K, and every orientation uses $2^{a-u_d}$ slots. A differing bit gives which symbol is on the row side, with the opposite convention on the column side.

The root per-orientation relative error is uniformly little-o of one by the two root exponent gaps. Thus at any depth the class maximum increases total padded load by $o(M)$ and rounding by at most $2^\tau Q=o(M)$. They also bound the L1 deviation.

Thus
$$
 \sum_\gamma P(\gamma)=(1+o(1))M,\qquad
 \sum_\gamma|P(\gamma)-M/Q|=o(M)
$$
hold uniformly. Padded slot capacities therefore sum to $(1+o(1))M$.

At a child, all retained vertices of one group comprise its old side, and new packet vertices comprise its new side. The latter have at most $2B$ ports and no old vertex gains degree. The regular-port marginal sum for any coordinate, symbol and side is at most $M/r+o(M)$ by the total label-load deviation above. Therefore the child edge count is at most $2M/r+o(M)<.250000001 M$ eventually. All bounds are uniform, since the active child inputs at each step of the induction have $M>H$.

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


Enumerate vectors $(b_e)_e$ of nonnegative integers indexed by the $\binom r2=28$ pairs, with sum less than $p_t$. Their number is polynomial. A pair label encodes exactly the component of a mode tuple on e with total weight $b_e$. For each e compute the exact number $A_e$ of such components. For weights $w_1,\ldots,w_k$ on e, use the integer table counting suffix completions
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
 \Xi=\frac{3\zeta(2)}{2\,8^2(\ln2)^2}=\frac{\pi_{\mathrm c}^2}{4\,8^2(\ln2)^2}.
$$
Here $\pi_{\mathrm c}$ is the circle constant. Group key width is $(\sqrt{7\Xi}+o(1))M/\sqrt{u_d}+7$. For the vector w of all widths, the individual estimate and the Euclidean triangle inequality give $\|w\|_2\le(\sqrt{\Xi}+o(1))M/\sqrt{u_d}+\sqrt{28}$.

For a fixed integer log shape h with nonnegative components, Section 4.7 supplies rational bilinear certificates on axes $m^{h_i}$ with rank below $m^{\Phi(h)+\eta}$ for any fixed rational $\eta>0$. Search by enumerating dense arrays and testing the coefficient identities for matrix multiplication and the rank inequality exactly. This costs a finite absolute constant per shape. Each evaluation multiplies input linear forms and applies output linear forms; clearing all three arrays by a common denominator E gives a block formula scaled by $E^3$. Lift to the integer polynomial ring modulo the monic lift $\widehat f$, $Z^{q_*}-1$, and the same powers of every formal variable. At depth j divide the returned coordinates exactly by $E^{3j}$ and reduce modulo two. Coefficient lengths are polynomial in the ring dimension and s: fixed linear combinations multiply magnitudes by a constant per level and the monic reduction of one leaf product has polynomial bit cost.

Use sequential scans of tagged blocks in recursive index order on a fixed number of tapes. Align the parent streams to form one child at a time and combine its output before preparing the next child. The input/output area at each node is at most the corresponding power of R by flattening, so the recursion costs $q_*^{O(1)}s^{O(\log\lambda)}R^j$ including scans. To tile a product with axes A,B,C using a fixed positive log shape h, use the smallest power S of m at least $\min(A^{1/h_1},B^{1/h_2},C^{1/h_3})$. Pad incomplete tiles with zeros. The $O(ABC/S^{\sum h_i})$ triples of blocks give exponent $x+y+z-(\sum h_i-\Phi(h)-\eta)\min(x/h_1,y/h_2,z/h_3)$ for log dimensions x,y,z. Implement each tile's requests by emitting entries tagged by source, sorting and merging with the operand streams, then sorting by tile and local index. After each local product emit destination tags and sort and sum by destination. The input and output areas required by the streams are bounded by the work, including logarithmically many sequential sorting passes. In particular shape $(2,1,2)$ with $\eta=.001$ costs exponent $x+y+z-.999\min(x/2,y,z/2)$ by the rank bound $\Phi(2,1,2)=4$.

### Four paired groups

Partition the eight group vertices uniformly into four labeled pairs. Write $W=\sum_e w_e$, $I_i$ for each pair's internal width, $X_{ij}$ for the six cross widths, $S=\sum_{i<j}X_{ij}$ and $D_X^2=\sum_{i<j}(X_{ij}-S/6)^2$. A pair's table can be formed by direct enumeration at exponent its incident width $E_i+I_i$, where $E_i=\sum_{j\ne i}X_{ij}$. Alternatively multiply across the internal bridge with the two exterior axes, using $\Phi$.

To finish the contraction, call the four tables A, B, C, D. Give the six cross-label strings names $a,b,c,d,e,f$ for pairs $12,13,14,23,24,34$. Form
$$
 U_{(b,c),(d,e)}=\sum_a A(a,b,c)B(a,d,e),
 \qquad
 V_{(b,d),(c,e)}=\sum_f C(b,d,f)D(c,e,f).
$$
Sum the products of U and V over the four exterior strings to finish, reordering indices before the sequential scan. For each perfect matching j write the paired widths as $m_j\pm d_j$, $e_j=m_j-S/6$, $D_j=|d_j|$. Then $\sum_j e_j=0$ and $D_X^2=2\sum_j(e_j^2+D_j^2)$. Use the rectangular products with the two edges of the chosen matching as summed directions. In either product, the maximum of its three cost expressions looks either to the discount on the summed axis or to the discount on an exterior axis. In the first case the cost is at most $S-2m_j+(1/1000)(m_j+D_j)$. In the second case, with $k,l$ the other matchings, the unused member of j has width at least $m_j-D_j$ and the discounted exterior axis uses one member of each of k and l, so the cost is at most $S-(m_j-D_j)-(999/2000)(m_k+m_l-D_k-D_l)$. Subtract $(4001/6000)S$: the respective deviations are
$$
 T_{1,j}=-(1999/1000)e_j+(1/1000)D_j,\qquad
 T_{2,j}=-(1001/2000)e_j+D_j+(999/2000)(D_k+D_l).
$$
For each j choose the greater of these deviations. Average the three selected expressions with weights proportional to the inverses of their (positive) coefficients on $-e_j$. The e terms cancel. If all three selected types are 1, each $D_i$ has coefficient $1/3000$. If all are 2, each has coefficient $1999/3000$. For one or two type-1 choices, the coefficient of each type-2 $D_i$ is $1999/3000$, and each type-1 coefficient is smaller by substitution of the two reciprocal weights. The average is at most $(1999/3000)\sum_jD_j$. In particular some matching has deviation at most $(1999/3000)\sqrt{3/2}D_X\le.817D_X$. The matching cost including the exterior sum is bounded by $F=(4001/6000)S+.817 D_X$.

### Shape-sensitive multiplication

For sorted logarithmic dimensions $a\ge b\ge c\ge0$, Section 4.7 proves the asymptotic rank exponent bound
$$
 \Phi(a,b,c)=a+b+
 \begin{cases}
 0,&c\le ab/(a+b),\\
 [c(a+b)-ab]^2/(4abc),&c>ab/(a+b).
 \end{cases}
$$
Use the zero first branch at zero arguments. Extend by sorting before evaluation. This gives a uniform tape algorithm for integer log dimensions $x,y,z$, with exponent at most $\Phi(x,y,z)+(10^{-6})\max(x,y,z)$ up to the coefficient-array operation and scan factors. The expression is homogeneous and 1-Lipschitz in the $\ell_1$ norm by the angular support identity below, whose coefficients lie in $[0,1]$.

With $K=2^{24}$ and $A=\max(x,y,z)>0$, take three grid integers $h_i=\lceil K x_i/A\rceil$, where $x_i$ are the three log dimensions. For each fixed shape h there is a fixed rational rank formula for block lengths $m^{h_i}$ with $R<m^{\Phi(h)+1}$, by the asymptotic rank result applied to the tensor with axes $2^{h_i}$ and then taking a sufficiently large power. Use the same finite certificate search, denominator clearing and tape recursion as above. The maximal input/output table area of the block is at most its rank by flattening, so its powers have the same rank bound times a polynomial factor. Pad to the smallest common power $j$ with $m^{Kj}\ge2^A$. The three padded dimensions dominate the desired ones and the exponent is at most $(\Phi(h)+1)A/K+O(1)\le\Phi(x,y,z)+10A/K+O(1)$. Here $10/K<10^{-6}$. All shapes and their searches are from one fixed finite grid, and the bound includes their fixed time and the tape scans. Zero axes are allowed, since a zero logarithmic dimension is an axis of length one. If A is zero use scalar multiplication.

For another terminal bound use the matching with largest mean $m_j$. Normalize $S=1$ and put $D=D_X/S$, $e=e_j/S\ge0$, and $d=D_j/S$. The two exterior axes have sum $P=2/3-2e$ and half-difference v. The other two matching mean errors sum to $-e$, and their difference errors give v as a signed sum, so $3e^2+2d^2+v^2\le D^2$. The inner axis is at most $y=1/6+e+d$. For $K'=P^2/4-v^2>0$ the angular estimate gives ideal cost at most
$$
 P+\frac{[y-K'/P]_+^2}{(1-4v^2/P^2)y}.
$$
Use the flat formula when $y\le K'/P$, and the unbranched angular upper bound otherwise.

Set $D_0=.17723$ and first suppose $D\le D_0$. For fixed D, $(D^2-3e^2)/P^2$ has derivative with sign that of $D^2-e$, hence is at most $(9/4)D^2/(1-3D^2)$ by substituting $e=D^2$. Thus the reciprocal of the denominator is at most $c_0(D)/(1+6e)$ with $c_0(D)=6(1-3D^2)/(1-12D^2)$. The numerator is at most $(1.5e+d+v^2/P)^2$. Since $4d+2e\le\sqrt{28/3}\,D<2/3$, the function $d+(D^2-3e^2-2d^2)/P$ is increasing over the permitted d interval. The squared bound is therefore at most $.5D^2+.75e^2+2.122eD$, by expanding the square at $d=\sqrt{(D^2-3e^2)/2}$.

Take $C_0=4.61$, $b_0=c_0(D_0)$ and $\Lambda=2.122b_0-2/D_0-6C_0D_0$. For $0<D\le D_0$, the function $2.122b_0-2/D-6C_0D$ increases and is at most $\Lambda$. After multiplying the desired excess bound $C_0D^2$ by $1+6e$ the difference, including the term $-2e$ from P, is at most
$$
 (b_0/2-C_0)D^2+\Lambda eD-(12-.75b_0)e^2\le0 .
$$
The last inequality is completing the square: $b_0/2+\Lambda^2/(4(12-.75b_0))<4.61$ by rational arithmetic. At $D=0$ the ideal cost is $2/3$. For $D>D_0$, $.817D<C_0D^2$ because $.817<C_0D_0$, so the earlier linear matching bound suffices. Restoring S and including the shape-grid slack proves a terminal estimate
$$
 F'=aS+C_0D_X^2/S,\qquad a=4001/6000.
$$
If S is zero the external axes are scalar. Both products and the final exterior sum fit this estimate.

### Selecting a partition

Use unit $\|w\|_2$, $t=W/\sqrt{28}$ and $z=\sqrt{1-t^2}$. The incidence matrix of the complete graph on eight vertices satisfies $UU^{\mathsf T}=6I+\mathbf1\mathbf1^{\mathsf T}$. Decompose w into its constant, degree (the $U^{\mathsf T}$ image of zero-sum vertex vectors), and residual (kernel of U) parts. The latter two have norms $z\sqrt p,z\sqrt{1-p}$, with p arbitrary if $z=0$. Under uniform relabeling, the variance for a linear form with squared coefficient projection norms D,R is $z^2(Dp/7+R(1-p)/20)$. Indeed its covariance has entries invariant on equal, adjacent and disjoint edges, hence is scalar on the two spaces since adjacency $U^{\mathsf T}U-2I$ has eigenvalues 4 and $-2$. Their dimensions are 7 and 20 and their covariance traces are D,R. For the projection compute D as the squared norm of centered vertex sums divided by 6, then subtract D and the squared constant projection from the squared coefficient norm.

Let $a=4001/6000$, $c_s=a-1/4$, $\mu=6/7$, $A=24a/\sqrt{28}$ and $b=(c_s\mu-1/4)\sqrt{28}>0$. The linear terminal estimate from the weighted matching argument is
$$
 F_L=aS+(2/3)\sum_{i=1}^3 |d_i|,
$$
where $d_i$ is half the difference of opposite cross widths of matching i. Each disjoint cross difference has projection norms squared $16/3,8/3$, giving
$$
 \mathbb EF_L\le A t+B(p)z,\qquad
 B(p)=\sqrt{(16/21)p+(2/15)(1-p)}.
$$
The centered S indicator is residual with squared norm $24/7$ and variance coefficient $6/35$.

For $t\le.55$ direct enumeration costs $W\le.55\sqrt{28}<3.039$.

For the intermediate range choose $\omega\in[0,1]$. The terminal cost of the best matching is at most $F_\omega=\omega F_L+(1-\omega)F_Q$, since it is at most each separately. Put $q=1-p$ and $s_-=(24/\sqrt{28})t-\sqrt{24/7}\sqrt q\,z$. The expected terminal estimate is
$$
 T_\omega=At+\omega B(p)z+
 (1-\omega)\frac{4.61((8/7)p+(3/5)q)z^2}{s_-}.
$$
For $\omega=1$ omit the denominator term. Otherwise use this only for $s_->0$. Here S has residual support $\sqrt{24/7}\sqrt q\,z$, and the cross norm moment follows from the adjacent and disjoint difference rows: their degree/residual squared projections are $(8/3,16/3)$ and $(16/3,8/3)$, respectively. Twelve adjacent and three disjoint differences divided by six give the stated moment.

For every pair $i$ use $Y_i=E_i-S/2$, $U_i$ the sum of the pair's two vertex weights u in $w^{\rm deg}_{jk}=u_j+u_k$, and $J_i$ the residual part of $I_i-(W-S)/4$. Then $Y_i=4U_i-2J_i$ and $E_i+I_i=S/4+W/4+Y_i/2+3U_i$ by summing the degrees of the pair vertices. Each $Y_i$ is a signed sum of the opposite differences $d_j$. The terminal linear correction $(2/3)\sum|d_j|$ thus dominates $(2/3)Y_i$ for all i.

A pair table's ideal rank cost is bounded by the smaller of its raw width $E_i+I_i$ and
$$
 \max(E_i,3E_i/4+I_i+|\Delta_i|/4),
$$
where $\Delta_i$ is the difference of the two exterior axis widths. The second bound is the $(2,1,2)$ tiling at ideal exponent four. Since the mutual edge cancels, $\Delta_i=6(u_{i_1}-u_{i_2})$ for the vertices of the pair. The second term inside the maximum is $S/8+W/4+Y_i/4+3U_i+|\Delta_i|/4$.

The differences from $F_\omega$ of the three pair expressions are each at most
$$
 -b_j t+c_j(\mu W-S)+d_j'U_i+r_j'J_i
                       +\tau_j|\Delta_i|/4 ,
$$
where the following columns give $(c_j,k_j,d_j',r_j',\tau_j)$, $b_j=(c_j\mu-k_j)\sqrt{28}$, and j names the expression:
$$
\begin{array}{c|ccccc}
R&a-1/4&1/4&5-8\omega/3&-1+4\omega/3&0\\
E&a-1/2&0&4-8\omega/3&-2+4\omega/3&0\\
H&a-1/8&1/4&4-8\omega/3&-1/2+4\omega/3&1
\end{array}
$$
Indeed discard the nonnegative quadratic terminal correction and subtract at least $(2\omega/3)Y_i$ from each expression. Each b is positive. The vectors of all U and J have zero sums and expected squared norms $z^2p/7,z^2q/10$. For U use inclusion probabilities $2/8,2/(8\cdot7)$ and $\sum u_i^2=z^2p/6$. For J each residual form has squared projection $1/2$ by subtracting the degree and constant projections. Their cross expectation vanishes by the invariant bilinear covariance on the degree and residual spaces. Also $\mathbb E\sum_i\Delta_i^2=(48/7)z^2p$, by the probability law for a uniform unordered pair. For vectors of length four and sum zero their maximum is at most $\sqrt{3/4}$ times their norm.

Write $c,k,d,r,\tau$ for a row's constants. It follows that the part after $-bt$, maximized over i, has $L^2$ norm bounded by $zC_j$ and upper support $zD_j$, where
$$
 C_j=c\sqrt{6q/35}+\sqrt{(3/4)(d^2p/7+r^2 q/10)}+\tau\sqrt{3p/7},\qquad
 D_j=\sqrt{d^2/4+3\tau/4}\sqrt p
            +(c\sqrt{24/7}+|r|/\sqrt2)\sqrt q .
$$
The norm uses Minkowski and the zero-sum maximum bound. For the degree support, $dU_i+\tau|\Delta_i|/4$ takes the larger of forms with two coefficients $d+3\tau/2,d-3\tau/2$. Their squared norm after centering and dividing by six is $d^2/4+3\tau/4$. For J use $|J_i|\le z\sqrt{q/2}$.

For variance bound v, upper support u and positive cutoff b' put
$$
 H(v,u,b')=\begin{cases}0&u\le b',\\
 v(u-b')/u^2&b'<u<2b',\\
 v/(4b')&u\ge2b'.\end{cases}
$$
This bounds the expected positive excess, by maximizing $(x-b')_+/x^2$ up to u. Put $H_j=H(z^2C_j^2,zD_j,b_jt)$. Using either the raw pair bounds for all pairs or the rank-tiling bounds for all pairs gives overall expected cost at most
$$
 T_\omega+\min(H_R,H_E+H_H).
$$

For $.55\le t\le.94$ the table gives closed rectangles in $(t,p)$. For each p interval bound B and $V_X=(8/7)p+(3/5)(1-p)$ by their larger endpoint. Bound each radical in $C_j$ separately by its larger endpoint value. For $D_j=a_1\sqrt p+a_2\sqrt{1-p}$ clamp $a_1^2/(a_1^2+a_2^2)$ to the p interval. Round roots outward to $10^{-10}$, with $M=24/\sqrt{28}$ and all cutoffs $b_j$ rounded down. Bound $D=\sqrt{24/7}\sqrt{1-p}$ using lower p. Use these constants below and put $s=z/t$.

The expected cost bound has denominator $\sqrt{1+s^2}$ and either of two numerators, formed by adding one raw or two tiling excess bounds to
$$
 A+\omega B s+K s^2/(M-Ds),\qquad K=(1-\omega)4.61 V_X .
$$
When $\omega=1$ omit the last term. Otherwise its denominator is positive throughout each used box. For the raw numerator add $H(C_R^2s^2,D_Rs,b_R)$; for the tiling numerator add the analogous E and H terms. Each added function is piecewise $0$, $C_j^2(D_js-b_j)/D_j^2$, or $C_j^2s^2/(4b_j)$, with breaks $b_j/D_j$ and $2b_j/D_j$. Subdivide the s interval at these breaks. On each segment the numerator is convex, since $(s^2/(M-Ds))''=2M^2/(M-Ds)^3$ and the excess term is affine or convex quadratic. Bound it by its endpoint chord $c+ds$. The divided chord is bounded at the endpoints and at $s=d/c$ if $c>0$ and this lies inside. Take the maximum over segments for each numerator and then the smaller of the two maxima. For the s interval from t endpoints, round its lower endpoint down and upper endpoint up. Every ceiling below is $10^5$ times an upper bound. The boxes' interiors are disjoint and their total area is $.39$, proving coverage, as can be checked on the displayed integer coordinates.

Columns give the endpoints of $256(t-.55)/.39$, $512p$, then $100\omega$ and the ceiling.

|t low|t high|p low|p high|mix|ceiling|
|---:|---:|---:|---:|---:|---:|
|0|128|0|256|100|283456|
|0|128|256|384|100|293409|
|0|128|384|416|100|293334|
|0|128|416|448|100|294140|
|0|128|448|512|100|296069|
|128|192|0|256|100|293283|
|128|192|256|384|100|299037|
|128|192|384|416|100|298044|
|128|192|416|448|100|299343|
|128|192|448|512|100|301834|
|192|208|496|504|64|302453|
|192|224|256|384|75|302930|
|192|224|384|416|70|303208|
|192|224|416|432|68|303406|
|192|224|432|448|64|303831|
|192|224|448|464|64|303843|
|192|224|464|468|60|303780|
|192|224|468|472|60|303776|
|192|224|472|480|60|303892|
|192|224|480|484|60|303782|
|192|224|484|488|60|303863|
|192|224|488|492|58|303757|
|192|224|492|496|58|303785|
|192|224|504|512|54|303782|
|192|256|0|256|52|302351|
|208|224|496|504|56|303735|
|224|228|452|456|60|303713|
|224|228|460|464|58|303741|
|224|228|464|472|58|303875|
|224|228|472|473|56|303726|
|224|228|473|474|56|303712|
|224|228|474|476|56|303728|
|224|228|476|480|56|303779|
|224|228|480|484|56|303857|
|224|228|484|488|54|303751|
|224|228|488|496|54|303877|
|224|228|496|504|50|303727|
|224|232|416|432|60|303751|
|224|232|432|440|58|303739|
|224|232|440|448|58|303865|
|224|232|448|452|56|303891|
|224|232|456|458|56|303848|
|224|232|458|460|56|303863|
|224|232|504|512|46|303535|
|224|240|256|384|58|303753|
|224|240|384|400|54|303509|
|224|240|400|416|54|303815|
|228|230|460|464|56|303803|
|228|230|464|468|56|303790|
|228|230|474|476|54|303747|
|228|230|476|480|54|303795|
|228|232|452|456|56|303819|
|228|232|468|472|54|303888|
|228|232|472|473|54|303883|
|228|232|473|474|52|303887|
|228|232|480|484|52|303869|
|228|232|484|488|50|303890|
|228|232|488|496|50|303864|
|228|232|496|504|48|303719|
|230|232|460|464|54|303871|
|230|232|464|468|54|303844|
|230|232|474|476|52|303798|
|230|232|476|480|52|303817|
|232|233|472|476|52|303841|
|232|234|448|452|54|303819|
|232|234|452|456|54|303818|
|232|234|460|462|52|303852|
|232|234|462|464|52|303839|
|232|234|464|468|52|303879|
|232|234|468|472|52|303884|
|232|234|476|480|50|303835|
|232|236|432|440|54|303863|
|232|236|440|444|54|303796|
|232|236|444|448|54|303882|
|232|236|456|458|52|303870|
|232|236|458|460|52|303873|
|232|236|480|484|48|303878|
|232|236|484|488|48|303889|
|232|236|488|496|46|303868|
|232|236|496|512|44|303825|
|232|240|416|424|52|303800|
|232|240|424|432|52|303895|
|233|234|472|476|50|303844|
|234|235|460|464|52|303847|
|234|236|448|452|52|303844|
|234|236|452|456|52|303841|
|234|236|464|468|50|303884|
|234|236|468|472|50|303868|
|234|236|472|476|48|303898|
|234|236|476|480|48|303822|
|235|236|460|464|50|303856|
|236|238|448|452|50|303840|
|236|238|452|456|50|303834|
|236|238|460|464|48|303893|
|236|238|464|468|48|303858|
|236|238|468|472|48|303838|
|236|240|432|440|50|303899|
|236|240|440|444|50|303827|
|236|240|444|448|50|303863|
|236|240|456|458|48|303862|
|236|240|458|460|48|303852|
|236|240|472|476|46|303864|
|236|240|476|480|44|303891|
|236|240|480|488|44|303899|
|236|240|488|496|40|303874|
|236|240|496|512|40|303671|
|238|240|448|452|48|303805|
|238|240|452|456|48|303796|
|238|240|460|464|46|303840|
|238|240|464|468|46|303802|
|238|240|468|472|46|303796|
|240|244|440|448|46|303842|
|240|244|448|452|44|303813|
|240|244|452|456|44|303804|
|240|244|456|464|44|303885|
|240|244|472|480|40|303869|
|240|244|480|488|40|303683|
|240|248|400|416|46|303732|
|240|248|424|432|44|303831|
|240|248|432|440|44|303883|
|240|248|464|468|40|303882|
|240|248|468|472|40|303833|
|240|248|488|496|35|303658|
|240|256|256|320|40|302124|
|240|256|320|384|40|303758|
|240|256|384|400|40|303658|
|240|256|416|424|40|303882|
|240|256|496|512|30|303711|
|244|248|440|448|40|303679|
|244|248|448|456|40|303668|
|244|248|456|464|40|303688|
|244|248|472|480|35|303577|
|244|248|480|488|35|303381|
|248|256|400|416|35|303323|
|248|256|424|432|35|303314|
|248|256|432|448|35|303517|
|248|256|448|456|30|303411|
|248|256|456|464|30|303365|
|248|256|464|480|30|303450|
|248|256|480|488|20|303227|
|248|256|488|496|20|302951|

For $t\ge.94$ use the quadratic terminal bound $F_Q\le aS+4.61D_X^2/S$. The adjacent cross differences have projection norms squared $8/3,16/3$; the disjoint ones have $16/3,8/3$. There are twelve adjacent and three disjoint in the variance sum for six values, divided by six. Thus $\mathbb E D_X^2\le (8/7)z^2$, and $S\ge(24/\sqrt{28})t-\sqrt{24/7}z=s_->0$. The expected terminal bound is at most
$$
 A t+(1-t)\frac{4.61(8/7)(1+t)}{s_-}\le A.
$$
The factor decreases with t by writing $(1+t)/s_-=((1+t)/t)/(24/\sqrt{28}-\sqrt{24/7}(z/t))$; at .94 it is less than 2.96, below A.

For a pair's own multiplication, order axes as its two external ones (each support size six) and bridge (support size one). Its angular vector $p$ lies in $[0,1]^3$, $\sum p_i\le9/4$, and $2p_i+2p_j+p_k\le4$ for each k, since $\sqrt{p_k}=\sin(\theta_i+\theta_j)\le\sin\theta_i+\sin\theta_j$. By three-plane intersections this polytope's vertices are the seven binary triples other than $(1,1,1)$ and the six permutations of $(1,3/4,1/2)$. For each vertex let $m=6p_1+6p_2+p_3$, $N=6p_1^2+6p_2^2+p_3^2$. Its value is at most $mt/\sqrt{28}+\sqrt{N-m^2/28}z$. This decreases for $t\ge.94$ since $m^2\le13N$. Substitution at .94 gives at most 3.0252 (largest at $(1,1,0)$). Convexity gives the same bound for all angular slopes. Thus every pair table fits in the high regime, and averaging the terminal bound selects a matching. No heavy-pair exception is needed.

Enumerate the finite groupings and matchings and take the smallest actual bound by rational comparisons. The above ideal exponents are at most 3.039. Grid errors are at most $10^{-6}W$ and the linear estimate includes its fixed tiling error. The resulting assembly cost is at most $3.03901\|w\|_2+O(1)$. In each grouping both halves contain four group vertices. For the direct branch form two half tables by enumeration using any 4+4 split at the same direct exponent.

Store large tables in delimited tape segments and use bottom-up sequential merge sort with logarithmically many passes. Before a budget vector's child phase move heads to their segment ends, charged to the old or new segment. Completed tables stay idle and the current table is append-only. A child only appends, accesses and discards its own top segments. Thus it never scans ancestor streams. Do local joins after the child phase and discard the vector's streams. Keep polynomial-length counters and descriptions separately by depth.

### Joint evaluation of the first child table

A root packet vertex depends only on its incident markers in that packet, a local bag. Graph and ports are independent of the choices. Isolated root packets can keep their labels and contribute scalar entries. If the child has at most H edges, enumerate its internal assignments separately for each root table key.

Otherwise apply 4.1--4.5 with extra constraints on the new-side root packets. For each incident root pair e, attach weight $B_C$ at each packet of that pair at the fixed root coordinate, zero elsewhere. Its total $C_e=(2/r^2+o(1))M_0$, by 4.2. Require each coordinate and symbol of the new labels to receive at most $(1+1/\lambda)C_e/r+1$ of this weight. Under independent uniform words the mean is $C_e/r$ and every contribution is at most B. The potential with base $1+1/(B\lambda^2)$ has expectation $\exp(-\Omega(C_e/(B\lambda^3)))$. Add these $O(r^2u_d)$ potentials to the existing second-stage potential before fixing words. The sum is $o(1)$ and uses the same rational conditional products. The labeling is independent of array indices.

At a center of the joint call, a root bag goes wholly to the child group containing its root packet vertex. Those vertices are retained old vertices in the grandchildren, with their array entries specialized to the local root choices. Split each root pair budget $b_e$ into $r$ nonnegative sub-budgets according to this routing. With seven root pairs, there are polynomially many splits. Count and unrank restricted subsets by suffix tables. Concatenation bijects with full root choices for that split, and ranking converts both ways.

For each split and current budget, form a grandchild table indexed by restricted root and incident current labels, evaluating entries by scalar recursion. The root generating function now uses capacity at most $(1/r+o(1))C_e$ per restricted root pair, the same root mode spacing and the same root precision. Thus the restricted root label width at any grandchild is at most $\sqrt{7/8}\sqrt\Xi R_0+o(R_0)$, by the 4.5 Cauchy--Schwarz estimate with at most seven pairs and total root budget at most the root precision.

Dovetail ordinary full-key assembly and the following two-half assembly, using the first completed result. In units $\sqrt\Xi X$, restricted root widths satisfy $\sum_j e_j^2\le7/8+o(1)$ by summing their squared bounds $(7/8)b_j/p_{t_0}+o(1)$, with $b_j$ the sum of root sub-budgets in j and $p_{t_0}$ root precision. Their sum E is at most $\sqrt7+o(1)$. If $E\le2.27$, full-key assembly costs exponent at most $2.27+3.03901\rho+o(1)<3.031$.

If $E>2.27$, both matched halves contain four vertices. Their widths a,b satisfy $|a-E/2|\le\sqrt{2(7/8-E^2/8+o(1))}$, giving $a,b>.45$ and $a,b<2$. Make each half table for its own root labels only, expanding the child rows over missing local labels and sorting by the half key. Cost exponent is at most own root width plus $3.03901\rho+o(1)$, below 2.77. Let P be the width of their common exterior edges, at most $3.03901\rho+o(1)<.760$. Compute the full table by a rectangular multiplication on log axes $(a,P,b)$. The fixed square shape has ideal exponent dimension-sum minus $(3/4)\min(a,P,b)$ by $\Phi(1,1,1)=9/4$ and tiling. If $E\le2.4$, this is at most $2.4+.760-.75\cdot.45<2.83$, since $P-.75\min(P,.45)$ is increasing. For $E>2.4$ the estimate gives $a,b>.64$, yielding at most $\sqrt7+.760-.75\cdot.64+o(1)<2.93$. A fixed error $10^{-6}$ times the largest axis fits both roundings. Thus joint assembly exponent is below 3.031. Rerank by full root keys and sum budgets before componentwise interpolation. The split is unique per key and center. Invalid padded indices are zero. Indexing, sorting and interpolation add polynomial overhead.

### 4.6. Total clock

For a call with M edges write $R=M/\sqrt{u_d}$. Child key width is $(\sqrt{7\Xi}+o(1))R$ and local assembly width $(3.03901\sqrt\Xi+o(1))R$. Each child keeps $u_d$ and at most $\rho=.250000001$ of M. Thus an ordinary scalar call has structural exponent at most $(B_0\sqrt\Xi+o(1))R+H$, where $B_0=\sqrt7/(1-\rho)>3.03901$, by summing the geometric widths on ancestor calls then the local assembly or leaf enumeration. Polynomial center, sample, budget and scan counts and coefficient-array costs over $O(\log\lambda)$ levels contribute $O(\lambda(\log\lambda)^2+\log(q_*+1)\log\lambda)=o(s/\sqrt\lambda)$ uniformly. Initial gate computations and TM2 simulation are subleading.

Let $X=(6+o(1))s/\sqrt{\epsilon\lambda}$ with $R_0\le X$ and $R_1\le\rho X$. Root assembly costs exponent $(3.03901\sqrt\Xi+o(1))X$. Joint first-child assembly and interpolation fit $3.031\sqrt\Xi X+o(X)$ by the two regimes. Grandchild computations add restricted root indices to the ordinary scalar clock including current incident indices, giving $(\sqrt{7/8}+\rho B_0)\sqrt\Xi X+o(X)$, below $1.82\sqrt\Xi X+o(X)$. A first child below H edges costs at most $(\sqrt{7\Xi}+o(1))X+H$. Since $H=o(s/\sqrt\lambda)$, the root dominates. Using $6\sqrt{\Xi/\epsilon}<4.16324$ from $\pi_{\mathrm c}<3.1415927$ and $\ln2>.69314718$ (alternating Machin and logarithm series), the coefficient is below $4.16324\cdot3.03901<12.652128$. Query counts and replacing $\lambda$ by $L(n)$ are subleading. The fixed coefficient $12.653$ therefore absorbs remaining terms and finite lengths.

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

Exact accepted Level 4 entry 40cca37e-2768-40b0-8fa8-119e80275586 proves $O(2^{(13011/1000)n/\sqrt{L(n)}})$. Write $f(n)\le A2^{(12653/1000)n/\sqrt{L(n)}}$ eventually for any function in the new class and its fixed constant A. The new constant $12.653$ is below the old $13.011$ by $179/500>0$, so containment holds. The common admissible old witness is $g(n)=2^{(13011/1000)n/\sqrt{L(n)}}$. Then $f(n)/g(n)\le A2^{-(179/500)n/\sqrt{L(n)}}\to0$. The claimed score is Level 5.
