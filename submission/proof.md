# Deterministic factoring with fresh interpolation variables

Let $L(n)=\log_2(n+2)$ for input bit length n. One uniform deterministic finite-alphabet Mathlib TM2 computes Nat.minFac with time $O(2^{(13319/1000)n/\sqrt{L(n)}})$, with canonical Computability.encodeNat on input and output. The coefficient 13319/1000 is fixed, and the outer multiplicative constant is absolute. We use a direct multiplication network and the quantitative Boolean contraction theorem.

## 1. Divisor-prefix queries

For $N\ge2$, query exact first-factor lengths $2,\ldots,\lceil n/2\rceil$, then build the least first factor of the first successful length by high-bit prefix tests. If none succeeds, return N. Each query counts pairs $xy=N$ with the specified x length k and prefix and with y of at most $n-k+1$ bits, a bound implied by $x\ge2^{k-1}$. A composite has a factor at most $\sqrt N$. There are at most 2n queries. Handle zero and one separately with 2 and 1.

We test existence with parity over residue buckets. Uniformly for integers $1\le v<2^n$, the divisor count is at most $2^{3n/\log_2 n}$ eventually: primes $\le\sqrt n$ contribute at most $\sqrt n\log_2(n+1)$ to its logarithm, and higher primes have sum of exponents at most $2n/\log_2 n$. For any nonempty query choose a valid first factor $x_0$. Among the moduli $q_*=1,\ldots,Q_*=2^{8\lceil n/\lfloor\log_2 n\rfloor\rceil}$ some modulus divides no other candidate difference $x-x_0$, since the union of their divisor sets has size at most $2^{6n/\log_2 n}$. Then its bucket is odd. Loop over these moduli, computing all bucket parities as the coefficients in $\mathcal A=\mathbb F_2[Z]/(Z^{q_*}-1)$. A nonzero result certifies existence. The loop count is $2^{O(n/\log n)}$.

## 2. A fused multiplication network

Take the largest $m$ with $(3^{2m})^{10000000}\le n^{9999999}$ and let $f_0=2m$, $J=3^{f_0}-1$, $a=3^m-1$, $b=3^m+1$. Thus $J=ab=\Theta(n^{.9999999})$ and $a,b=\Theta(n^{.49999995})$. Use trial division for the finitely many lengths with $m<1$. Set $w_0=\lceil(n+1)/(J-1)\rceil$, $B=2^{w_0}$. The operand digit counts $\lceil k/w_0\rceil$ and $\lceil(n-k+1)/w_0\rceil$ sum to at most J. Check padding, operand bounds and prefix locally.

Find a monic irreducible of degree $f_0$ over $\mathbb F_3$ by testing monic candidates for positive-degree divisors up to half their degree. Lift its coefficients to $\{0,1,2\}$ to get g. Let P be the least power of three above $2JB^2$ and $\mathcal S=(\mathbb Z/P\mathbb Z)[U]/(g)$. Find a residue-field generator by factoring J by trial division and testing powers $J/q$ for its prime divisors. Lift the generator to $\omega$ with $\omega^J=1$: at precision $3^j$ add $3^jc$ to cancel the next residual using the nonzero derivative. This simple-root lift is unique. Nonzero field residues lift to units, so J and all $1-\omega^k$ for $0<k<J$ are units. The geometric sum gives Fourier inversion. Since $3^{f_0}=O(n)$, all this takes polynomial time. Zero padding makes the cyclic convolution ordinary, with coefficients below P.

An automorphism $\sigma$ lifts cubing on the residue field: send U to the unique simple root of g lifting $U^3$ modulo three, using separability and the same digit recursion. Its basis matrix is invertible modulo three and hence modulo P. Uniqueness of the lifted root gives $\sigma(\omega)=\omega^3$, so every scalar transform at $3k$ is $\sigma$ of its value at k.

Use carries $c_0=c_J=0$, $0\le c_j\le J(B-1)$ and known target digits $d_j$. With convolution coefficients $a_j$, require $a_j+c_j=d_j+B c_{j+1}$ for $j<J$. The recurrence makes the carries unique from $c_0$. For a correct product it gives the known digits and final zero, and the carry bound follows from $a_j\le J(B-1)^2$. Conversely summing with weights $B^j$ telescopes to $xy=N$.

The recurrence residual has magnitude below $2JB^2<P$, so the equations hold over the integers if they hold modulo P. Write $\widehat f_k=\sum_{j<J}f_j\omega^{jk}$ for the invertible transform from above. It maps the cyclic shift $c_{j+1}$ to $\omega^{-k}\widehat c_k$ and maps convolution to a pointwise product. Thus the integer equations are equivalent to the frequency checks
$$
 \widehat x_k\widehat y_k=\widehat d_k+(B\omega^{-k}-1)\widehat c_k
 \qquad (0\le k<J)
$$
in the odd transform ring. This equivalence uses the invertibility of the whole transform and no division by the coefficient $B\omega^{-k}-1$. The transforms of $d$ and the powers of $\omega$ can be computed directly in polynomial binary time, including for each gate that uses them.

Use a bipartite graph with first gates $r<a$ and middle gates u for the multiplication-by-three orbits modulo b. For $j=r+as$, $k=u+bv$, the transform weight is $\omega^{asu+ru+brv}$. First gate r enumerates $x,y,c$ digits at positions $r+as$ with their local restrictions and sends each vector's sum against $\omega^{asu+ru}$ for each representative u. A valid assignment contributes $Z^{\sum_s x_{r+as}B^{r+as}\bmod q_*}$. Middle gate u uses the $\omega^{brv}$ weights to reconstruct all three transforms at $u+bv$ and applies the frequency checks. Multiplication by three on the residue modulo b reaches a checked frequency, and $\sigma$ preserves the equation. Each field uses $m_0=f_0\lceil\log_2 P\rceil$ bits, rejecting coordinates at least P. Summing the gate product over wire bits thus counts each valid factor pair once in its bucket, by uniqueness of its carry and transform fields.

Let $b'$ be the number of representative residues. All orbits divide $2m$ since $3^m\equiv-1\pmod b$. A shorter orbit of length d divides $2m$ and has $d=m$ or $d\le2m/3$. Fixed residues for $d=m$ number $\gcd(b,3^m-1)=2$, and for other d at most $3^d-1$. Thus at most $O(m3^{2m/3})$ residues have short orbits, giving $b'=(1+o(1))b/f_0$. Each gate pair uses $3m_0$ bits, so the root has $3m_0ab'=(6+o(1))n$ edges because $w_0J=(1+o(1))n$, $\log_2 P=2w_0+O(\log n)$ and $J\log n=o(n)$. Root degrees and local free digit bits are $O(n^{.5000001})$, allowing $2^{O(n^{.5000001})}\operatorname{poly}(n,q_*)$ entry time. The count ring is separate.

## 3. Deterministic contraction and the bit model

We specialize OpenAI's deterministic packet deformation and charge fixed-tape operations for the scalar case. [Pinned Appendix D proof](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/quantitative-contraction.tex).

Simulate each fixed tape with two TM2 stacks for the symbols to either side of its head, nearest first, with the current cell on the right stack. Vacant tops read blank. A tape move replaces or pushes the written symbol and transfers the cell at the new head as needed, in boundedly many instructions. Pop input least significant bit first. Push the stripped output most significant bit first, clear work stacks, and halt with initial internal state in the Mathlib haltList configuration. This uses $O(n+\text{tape time})$ steps and identity Boolean encodings.

## 4. Proof of the contraction bound used in Section 3

This is a reconstruction of the method in the cited Appendix D specialized to scalar coefficients and the present two-layer graph. Write $s=n$, $\lambda=\lceil\log_2 s\rceil$, and $H=\lceil s/\lfloor\lambda^{2/3}\rfloor\rceil$. All assertions below are for sufficiently large $s$. The finite set of earlier lengths can be handled by directly enumerating candidate factors.

### 4.1. Arithmetic and recursion parameters

Find a monic irreducible polynomial f of degree $e=4\lambda$ over $\mathbb F_2$ by testing for positive-degree monic divisors up to half the degree. Put $k=\mathbb F_2[U]/(f)$. The base coefficient ring at a call is
$$
 \mathcal R=k[Z,\pi_1,\ldots,\pi_d]/(Z^{q_*}-1,\pi_1^{p_1},\ldots,\pi_d^{p_d}),
$$
with exponents inherited from precisely its d ancestors. At the root extend $\mathcal A$ by scalars to k and use the same parity embedding. At this call let $\pi$ be a fresh indeterminate, $F=k(\pi)$, and $\mathcal O_p=\mathcal R[\pi]/(\pi^p)$. Use $\mathcal R\otimes_k F$ for local reconstruction. All Laurent scalars and all distinct constants of k used for interpolation act through the scalar copy. In particular inverses of nonzero rational scalars are valid even if $\mathcal R$ has zero divisors.

The input tensors belong to $\mathcal R$. Regard them as constant in the fresh $\pi$. After each sample the child coefficient ring includes the current $\pi$ at precision $p_t$. The reconstruction returns the original contraction in $\mathcal R$ by reduction modulo the fresh $\pi$. Thus every depth starts with precision one in its own interpolation variable. No coefficient precision in earlier variables enters the current marker budget. Earlier coefficient arrays are stored in the canonical truncated monomial basis, with no lifting through a larger exponent of any earlier variable.

All $p_i=s^{O(1)}$ with a uniform exponent, as shown below. The dimension $q_*\prod_i p_i$ over k for the dense arrays is $q_*s^{O(\log\lambda)}$ since $d=O(\log\lambda)$. Scalar rational arithmetic in the current variable and direct truncated arithmetic in the coefficient arrays cost $q_*^{O(1)}s^{O(\log\lambda)}$ bit time per local operation, including the field basis. The $2^e$ constants of k have pairwise unit differences for Lagrange interpolation. Isolated vertices multiply separately.

A call has M edges. If $M\le H$, sum its tensor products over the $2^M$ assignments. Otherwise at every depth use
$$
 r=10,\quad\epsilon=1505149/10000000,\quad
 u_d=\lfloor\epsilon\lambda\rfloor,\quad
 \tau=16\lceil\log_2(\lambda+2)\rceil,\quad
 a=u_d+\tau,\quad B=2^a,\quad Q=r^{2u_d}.
$$
We have $B=O(s^{.150516})$. The bound $\log_2 10<3.3219281$ follows from the logarithm series at $5/4$ and 2 using $10=8(5/4)$. Thus $T=r^{u_d}=\Theta(s^{\epsilon\log_2 10})$ up to the constant from $\lambda$ and its floor, and $T=O(s^{.4999997})$, $Q=O(s^{.9999994})$. The child edge bound below is $.200000001 M$, so active depth is $O(\log\lambda)$. These eventual estimates justify the inductions simultaneously. Direct enumeration covers earlier lengths.

### 4.2. One-sided labeling and port packing

Put $T=r^{u_d}=\sqrt Q$ for the number of possible words. At the root assign both sides' gates across these words as evenly as possible. Each label-pair load is $N_{\xi,\eta}=3m_0 A_\xi U_\eta$ with $A_\xi=a_{\mathrm{FFT}}/T+O(1)$, $U_\eta=b'_{\mathrm{FFT}}/T+O(1)$, where $a_{\mathrm{FFT}},b'_{\mathrm{FFT}}$ denote the transform dimensions. The absolute deviations from $M/Q$ are $O(s^{.5000001}/T+s^{.0000002})$, so their L1 sum is $O(Ts^{.5000001}+Qs^{.0000002})=o(M)$, since both powers have exponent below one.

In a descendant, the other side consists of packets from the parent, so its maximum degree is $\Delta_{\rm new}\le2B$. There are no old degrees above $O(s^{.5000001}+B)$ since none increases when retained. For a parent packet, the old word on its side determines its orientation. Each orientation has at most $2^\tau$ ports per side, so the multiplicity between any old vertex and packet is at most $m_*=2^\tau$.

Sort the old vertices in decreasing degree, pad with degree-zero vertices, and partition into batches of T. Assign the T words bijectively within each batch. The spread of the total word loads is bounded by $\Delta_{\rm old}$ for any such assignment: the sum of the degree ranges within the disjoint sorted batches is at most the largest degree. Let $v_{\xi,w}$ be the multiplicity from word $\xi$ into packet w. With independent uniform permutations in the batches, for fixed $\xi,w$ it is a sum of independent nonnegative integers bounded by $m_*$, of total mean $\deg(w)/T<1$ eventually. Put $a_*=1+1/m_*$ and $J_*=32m_*\lambda$. For $0\le Y\le m_*$ the chord bound gives $\mathbb E a_*^Y\le1+2\mathbb E Y/m_*$. Also $\ln a_*\ge1/(2m_*)$. Thus $\mathbb E a_*^{v_{\xi,w}-J_*}\le e^{2-16\lambda}$. Summing over all words and packets gives less than one eventually, since each side has polynomially many vertices, in fact at most $2M$ nonisolated packets and $T\le\sqrt{s}$.

Fix the old permutations by successively trying the unused words for each vertex and choosing the least exact conditional expectation of the above potential sum. Each pair's term is a product over independent batches of averages over allowed placements of the word. Polynomially many powers of rational $a_*$ with polynomial exponents give polynomial bit time. The resulting potential sum remains below one, so $v_{\xi,w}<J_*$ everywhere.

Now choose the other-side words by independent uniform labels in a second conditional-expectation argument. For fixed $\xi,\eta$, $N_{\xi,\eta}$ is a sum of independent weights at most $J_*$, with mean $\mu=m_\xi/T$, where $m_\xi$ is the old load. Uniformly $\mu=(1+o(1))M/Q$ since $T\Delta_{\rm old}=o(M)$ and the old spread is bounded. Set $a'=1+1/(J_*\lambda^2)$, $\vartheta=\ln a'$, $U=\lceil(1+1/\lambda)\mu\rceil$, $L'=\lfloor(1-1/\lambda)\mu\rfloor$. For $0\le Y\le J_*$, the power series gives
$$
 \mathbb E e^{\pm\vartheta Y}\le 1\pm\vartheta\mathbb E Y+\vartheta^2J_*\mathbb E Y
$$
when $\vartheta J_*\le1/2$, by bounding the quadratic remainder and using $Y^2\le J_*Y$. Hence the expectation of $(a')^{N_{\xi,\eta}-U}+(a')^{L'-N_{\xi,\eta}}$ is at most $2e^{-\vartheta\mu/(2\lambda)}$ eventually. Since $Q=O(s^{.9999994})$, $M>H$, and $J_*$ is polynomial in $\lambda$, the sum of the bound over all Q pairs is below one. Fix the new labels by minimizing its conditional expectation exactly. Each term is a product of averages over the independent remaining words, so the work and integer bit lengths are polynomial in s. The final loads lie strictly between their two thresholds and are uniformly $(1+o(1))M/Q$.

Group labels by their unordered pairs in all coordinates. For one class let K be the span of the $\pi^j$ with equal labels (among $j<u_d$), and $k_C$ its orientation count. Here $k_C=2^{u_d}/|K|$. Round its maximum orientation load to a multiple of $2^{a-u_d}$ and pad each orientation to that load $P(\gamma)$. Split each orientation into $P(\gamma)/2^{a-u_d}$ equal chunks of size $2^{a-u_d}$. Each packet takes one chunk from every orientation, giving capacity $B_C=2^{a-u_d}k_C=B/|K|$. Slots use the retained binary coordinates, omitting those of K, and every orientation uses $2^{a-u_d}$ slots. A differing bit gives which symbol is on the row side, with the opposite convention on the column side.

The root per-orientation relative error is uniformly little-o of one by the two root exponent gaps. Thus at any depth the class maximum increases total padded load by $o(M)$ and rounding by at most $2^\tau Q=o(M)$. The same estimates bound the L1 deviation from $M/Q$.

Consequently both
$$
 \sum_\gamma P(\gamma)=(1+o(1))M,\qquad
 \sum_\gamma|P(\gamma)-M/Q|=o(M)
$$
hold uniformly. Padded slot capacities therefore sum to $(1+o(1))M$.

At a child, all retained vertices of one group comprise its old side, and new packet vertices comprise its new side. The latter have at most $2B$ ports and no old vertex gains degree. The regular-port marginal sum for any coordinate, symbol and side is at most $M/r+o(M)$ by the total label-load deviation above. Therefore the child edge count is at most $2M/r+o(M)<.200000001 M$ eventually. All bounds are uniform, since the active child inputs at each step of the induction have $M>H$.

### 4.3. An integral interpolation description

Use the additive slot grid S of binary polynomials in $\pi$ of degree below a. Write $\chi(T)=\prod_{s\in S}(T-s)$ and $\alpha=\pi^{2a+2}$. For a packet's omitted subspace K put $L_K(T)=\prod_{k\in K}(T-k)$. This polynomial is additive: adjoining an independent v changes L to $L^2-L(v)L$. The image $S_C=L_K(S)$ has size $B_C$ and subspace polynomial $\chi_C$, with $\chi_C\circ L_K=\chi$ by their roots and degrees. Write $x'=L_K(x)$ for the retained slot x. In the packet use
$$
 W_{xy}(T)=\frac{\chi(T)}{\chi'_C(0)(L_K(T)-y'+x')}.
$$
This is a polynomial since $y'-x'\in S_C$. At $t\in S$ it routes by the projected xor shift $L_K(t)$, using translation invariance of $\chi_C'$ at its roots; it is identity at zero.

For lifted tensor products A(Y), C(X), define
$$
 G(T)=\sum_{X,Y} A(Y)C(X)\prod_{\mathcal P}\det W(T)[Y_{\mathcal P},X_{\mathcal P}].
$$
Select real supports, with rectangular minor zero and empty minor one, so $G(0)$ gives the contraction. A square minor of order h has degree $hB-h^2|K|$: the Cauchy pivot product from 4.4 for arbitrary selected rows and columns has a constant difference-product numerator and all $h^2$ linear denominators in the projected parameter, each of degree $|K|$ in T. These are exactly the diagonal pivot denominators and the two off-diagonal factors per pivot pair. Thus its degree is at most $BB_C/4$. By 4.2, $\deg G\le d_*=(B/4)\sum_{\mathcal P}B_C=(1+o(1))MB/4$ eventually.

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

For active t, $D_t\ge2^\tau$. The term $1+3M(2a+2)$ divided by $MD_t/u_d$ is $O(\lambda^2 2^{-\tau})=o(1)$. The true packing capacities give $g=(1/4+o(1))M/u_d$ and $p_t\le(3/4+o(1))MD_t/u_d$. All $p_t$ are polynomial in s uniformly. This proves the earlier algebra dimension bound. No inherited nilpotent precision contributes to this estimate.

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


Enumerate vectors $(b_e)_e$ of nonnegative integers indexed by the $\binom r2=45$ pairs, with sum less than $p_t$. This is a polynomial number of vectors since $p_t$ is polynomial and r is fixed. A pair label encodes exactly the component of a mode tuple on e with total weight $b_e$. For each e compute the exact number $A_e$ of such components. For weights $w_1,\ldots,w_k$ on e, use the integer table counting suffix completions
$$
 C_{j,h}=C_{j+1,h}+C_{j+1,h-w_j},\qquad
 C_{k+1,h}=[h=0],
$$
where the second term is zero at negative remaining weight. Both branches advance to suffix $j+1$, omitting marker j or selecting it once and deducting its weight. This table has polynomially many entries, each of polynomial bit length because all exponents are at most $p_t$ and k is polynomial. A component can be unranked from its index by comparing the index with $C_{j+1,h}$ and subtracting that block size exactly when taking the select branch. This uses polynomial bit time and space per label. If any $A_e$ vanishes, skip the vector. Otherwise give e width $c_e=\lceil\log_2 A_e\rceil$ and set every use of a label with index at least $A_e$ to weight zero.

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
 \Xi=\frac{3\zeta(2)}{2\,10^2(\ln2)^2}=\frac{\pi_{\mathrm c}^2}{4\,10^2(\ln2)^2}.
$$
Here $\pi_{\mathrm c}$ is the circle constant. For a group the preceding bound gives key width $(3\sqrt{\Xi}+o(1))M/\sqrt{u_d}+9$. For the vector w of all widths, the individual estimate and the Euclidean triangle inequality give $\|w\|_2\le(\sqrt{\Xi}+o(1))M/\sqrt{u_d}+\sqrt{45}$.

For a fixed integer log shape h with nonnegative components, Section 4.7 supplies rational bilinear certificates on axes $m^{h_i}$ with rank below $m^{\Phi(h)+\eta}$ for any fixed rational $\eta>0$. Search by enumerating dense arrays and testing the coefficient identities for matrix multiplication and the rank inequality exactly. This costs a finite absolute constant per shape. Each evaluation multiplies input linear forms and applies output linear forms; clearing all three arrays by a common denominator E gives a block formula scaled by $E^3$. Lift to the integer polynomial ring modulo the monic lift $\widehat f$, $Z^{q_*}-1$, and the same powers of every formal variable. At depth j divide the returned coordinates exactly by $E^{3j}$ and reduce modulo two. Coefficient lengths are polynomial in the ring dimension and s: fixed linear combinations multiply magnitudes by a constant per level and the monic reduction of one leaf product has polynomial bit cost.

Use sequential scans of tagged blocks in recursive index order on a fixed number of tapes. Align the parent streams to form one child at a time and combine its output before preparing the next child. The input/output area at each node is at most the corresponding power of R by flattening, so the recursion costs $q_*^{O(1)}s^{O(\log\lambda)}R^j$ including scans and the possible depth factor. To tile a product with axes A,B,C using a fixed positive log shape h, use the smallest power S of m at least $\min(A^{1/h_1},B^{1/h_2},C^{1/h_3})$. Pad incomplete tiles with zeros. The $O(ABC/S^{\sum h_i})$ triples of blocks give exponent $x+y+z-(\sum h_i-\Phi(h)-\eta)\min(x/h_1,y/h_2,z/h_3)$ for log dimensions x,y,z. Implement each tile's requests by emitting entries tagged by source, sorting and merging with the operand streams, then sorting by tile and local index. After each local product emit destination tags and sort and sum by destination. The input and output areas required by the streams are bounded by the work, including logarithmically many sequential sorting passes. In particular shape $(2,1,2)$ with $\eta=.001$ costs exponent $x+y+z-.999\min(x/2,y,z/2)$ by the rank bound $\Phi(2,1,2)=4$.

For an optional assembly method, add two scalar dummy vertices with pair widths zero and partition the twelve vertices into four triples. Let $W=\sum_e w_e$ over all widths, including those zeros. In a uniform labeled partition write $x_{ij}$ for the six cross widths, $I_i$ for the four internal widths, $S=\sum_{i<j}x_{ij}$, $\bar x=S/6$, and $\bar I=(W-S)/4$. Define $D_X^2=\sum_{i<j}(x_{ij}-\bar x)^2$ and $D_I^2=\sum_i(I_i-\bar I)^2$.

Build each set of three by separating one vertex from the other two, with the cheapest bridge of weight at most $2I_i/3$ by averaging the three choices. A two-vertex merge has raw exponent at most the widths of the 21 pairs incident to its vertices. The top merge exponent is at most its exterior width plus the bridge width. Three chosen cross widths differ from $S/2$ by at most $\sqrt{3/2}D_X$, and $I_i\le\bar I+\sqrt{3/4}D_I$. Therefore the largest top-merge exponent is at most
$$
 G=S/3+W/6+\sqrt{3/2}D_X+(2/3)\sqrt{3/4}D_I .
$$

To finish the contraction, call the four tables A, B, C, D. Give the six cross-label strings names $a,b,c,d,e,f$ for pairs $12,13,14,23,24,34$. Form
$$
 U_{(b,c),(d,e)}=\sum_a A(a,b,c)B(a,d,e),
 \qquad
 V_{(b,d),(c,e)}=\sum_f C(b,d,f)D(c,e,f).
$$
Sum the products of U and V over the four exterior strings to finish, reordering indices before the sequential scan. For each of the three possible perfect matchings j write the paired widths as $m_j\pm d_j$, $e_j=m_j-S/6$, $D_j=|d_j|$. Then $\sum_j e_j=0$ and $D_X^2=2\sum_j(e_j^2+D_j^2)$. Use the rectangular products with the two edges of the chosen matching as summed directions. In either product, the maximum of its three cost expressions looks either to the discount on the summed axis or to the discount on an exterior axis. In the first case the cost is at most $S-2m_j+(1/1000)(m_j+D_j)$. In the second case, with $k,l$ the other matchings, the unused member of j has width at least $m_j-D_j$ and the discounted exterior axis uses one member of each of k and l, so the cost is at most $S-(m_j-D_j)-(999/2000)(m_k+m_l-D_k-D_l)$. Subtract $(4001/6000)S$: the respective deviations are
$$
 T_{1,j}=-(1999/1000)e_j+(1/1000)D_j,\qquad
 T_{2,j}=-(1001/2000)e_j+D_j+(999/2000)(D_k+D_l).
$$
For each j choose the greater of these deviations. Average the three selected expressions with weights proportional to the inverses of their (positive) coefficients on $-e_j$. The e terms cancel. If all three selected types are 1, each $D_i$ has coefficient $1/3000$. If all are 2, each has coefficient $1999/3000$. For one or two type-1 choices, the coefficient of each type-2 $D_i$ is $1999/3000$, and each type-1 coefficient is smaller by substitution of the two reciprocal weights. Hence some matching has deviation at most $(1999/3000)\sqrt{3/2}D_X\le.817D_X$. The matching cost including the exterior sum is bounded by $F=(4001/6000)S+.817 D_X$.

### Shape-sensitive multiplication

For sorted logarithmic dimensions $a\ge b\ge c\ge0$, Section 4.7 proves the asymptotic rank exponent bound
$$
 \Phi(a,b,c)=a+b+
 \begin{cases}
 0,&c\le ab/(a+b),\\
 [c(a+b)-ab]^2/(4abc),&c>ab/(a+b).
 \end{cases}
$$
Use the zero first branch at zero arguments. Extend by sorting before evaluation. This gives a uniform tape algorithm for integer log dimensions $x,y,z$, with exponent at most $\Phi(x,y,z)+(10^{-6})\max(x,y,z)$ up to the coefficient-array operation and scan factors. Here is the required discretization. The expression is homogeneous, continuous, and $3$-Lipschitz in the $\ell_1$ norm. In the second branch $b/2\le c\le b$, $b-c\le b^2/(a+b)$. Differentiate the equivalent formula $(a+b+c)/2+(ab/c+ac/b+bc/a)/4$: the derivative in a is bounded in absolute value by $3$ since $b/c\le2$; in b use $0\le a/c-ac/b^2\le4$; in c use $0\le ab/c^2-a/b\le8$. The first branch is linear, the formulas agree on their interface, and continuity at the axes follows since the squared excess is at most $b^2/(2a)$ in the second branch. A line segment crosses only finitely many sorted and algebraic branch boundaries unless it lies on one, with the boundary case obtained by continuity. This proves the Lipschitz bound.

With $K=2^{24}$ and $A=\max(x,y,z)>0$, take three grid integers $h_i=\lceil K x_i/A\rceil$, where $x_i$ are the three log dimensions. For each fixed shape h there is a fixed rational rank formula for block lengths $m^{h_i}$ with $R<m^{\Phi(h)+1}$, by the asymptotic rank result applied to the tensor with axes $2^{h_i}$ and then taking a sufficiently large power. Use the same finite certificate search, denominator clearing and tape recursion as above. The maximal input/output table area of the block is at most its rank by flattening, so its powers have the same rank bound times a polynomial factor. Pad to the smallest common power $j$ with $m^{Kj}\ge2^A$. The three padded dimensions dominate the desired ones and the exponent is at most $(\Phi(h)+1)A/K+O(1)\le\Phi(x,y,z)+10A/K+O(1)$. Here $10/K<10^{-6}$. All shapes and their searches are from one fixed finite grid, and the bound includes their fixed time and the tape scans. Zero axes are allowed, since a zero logarithmic dimension is an axis of length one. If A is zero use scalar multiplication.

The following two assembly rules use the same nonnegative vector w of 45 pair widths. For the first, add two scalar vertices with all incident widths zero and use the preceding twelve-vertex rules. For the second, partition the ten vertices into ordered groups of sizes 3,2,3,2. In both rules a two-vertex merge costs at most the incident widths of that pair, including its mutual width. We handle those costs separately.

Write r=10 in the following edge-space notation. The incidence matrix U has $UU^{\mathsf T}=8I+\mathbf 1\mathbf 1^{\mathsf T}$. Decompose an edge vector orthogonally into its constant, degree and residual components, where degree means the image under $U^{\mathsf T}$ of zero-sum vertex vectors and residual means the kernel of U. Normalize $\|w\|_2=1$, and let $t=W/\sqrt{45}$, $z=\sqrt{1-t^2}$. Write $p\in[0,1]$ for the fraction of the centered squared norm $z^2$ in the degree component, taking p=0 if z=0. Under uniform relabeling the centered value of a linear form with component squared norms $D,R$ has variance $z^2(Dp/9+R(1-p)/35)$. Indeed the covariance is invariant on equal, adjacent and disjoint edge pairs. On the centered space the adjacency matrix $U^{\mathsf T}U-2I$ has eigenvalues 6 and $-2$, so the covariance is scalar on the two components. Its traces there are D and R, by linearity, because permutation preserves both norms. The dimensions are 9 and 35. Pointwise the centered value is at most $z(\sqrt{Dp}+\sqrt{R(1-p)})$ also in absolute value.

For the twelve-vertex rule let $t_{12}=\sqrt{45/66}\,t$. The squared degree and residual norms of the zero extension are $D_{12}=(4/5)pz^2+3t^2/10$ and $R_{12}=(1-(4/5)p)z^2+t^2/55$. Indeed its centered vertex degrees have squared norm $8pz^2+W^2/15$, and the degree projection divides by 10. Subtract the squared constant and degree projections from one to obtain the residual. The following table gives covariance entries for the centered cross indicator, the difference of two cross indicators sharing a set, the difference of disjoint cross indicators, and the difference of two internal indicators:
$$
\begin{array}{c|rrr}
 &\text{equal}&\text{adjacent}&\text{disjoint}\\\hline
S&18/121&-9/605&2/605\\
X_a&3/11&3/220&-2/165\\
X_d&3/11&3/55&-1/33\\
I&1/11&1/110&-1/165
\end{array}
$$
For each entry expand the product of the indicators on the two indicated edges. An assignment of symbols $s_0,\ldots,s_{k-1}$ to their k endpoints has probability $\prod_{j<k}(3-\#\{i<j:s_i=s_j\})/(12-j)$. On the twelve-vertex centered space adjacency eigenvalues are 8 and $-2$. Applying those eigenvalues and the identity for variance about the mean gives $\sigma_S^2=(2/11)R_{12}$, $\sigma_X^2=\mathbb E D_X^2=(81/55)D_{12}+(8/15)R_{12}$ and $\sigma_I^2=\mathbb E D_I^2=(18/55)D_{12}+R_{12}/10$. For the cross variance use twelve adjacent and three disjoint differences divided by six, and for the internal variance use six equivalent differences divided by four.

Here $G-F=V-\kappa W$ where $V=(2001/6000)((9/11)W-S)+(\sqrt{3/2}-.817)D_X+(2/3)\sqrt{3/4}D_I$ and $\kappa=(2001/6000)(9/11)-1/6$. Using $[v-b]_+\le v^2/(4b)$ for $b>0$, the normalised expected maximum is bounded by
$$
 E_{12}=\frac{36.009}{\sqrt{66}}t_{12}+.817\sigma_X+
 \frac{((2001/6000)\sigma_S+(\sqrt{3/2}-.817)\sigma_X+(2/3)\sqrt{3/4}\sigma_I)^2}{4\cdot.862\, t_{12}},
$$
since $\kappa\sqrt{66}>.862$. If $t\le.54$, direct contraction has exponent $W<3.8$ in the normalized units. For $.54\le t\le.65$, use $4.433t_{12}+.992\sqrt{1-t_{12}^2}+.968^2(1-t_{12}^2)/(4\cdot.862t_{12})$ by bounding the covariance norms by their larger eigenvalues. This increases on $[.44,.54]$ by differentiation and at .54 is below 3.59.

For the ten-vertex rule write $(A,B,C,D)$ for the groups. Let P be the total width connecting $A\cup B$ to $C\cup D$, and put $S_1=w(A,B)$, $S_2=w(C,D)$, $X_1=w(A,C\cup D)$, and $X_2=w(C,A\cup B)$. Here $w(I,J)$ sums the edge widths joining disjoint sets. As in the four-table contraction above, match A with B and C with D. The two matrix products have log axes $(X_j,S_j,P-X_j)$. Put $v_j=X_j-.6P$, $q_j=S_j-.24P+.2v_j$. Each product has ideal exponent at most $P+(4.5q_j^2+1.55v_j^2)/P$ when P is positive. If P is zero use the exact cost bounds for scalar exterior axes.

For the inequality divide by P and write $x=.6+v,z'=.4-v,y=S_j/P$, with $q=y-.24+.2v$. The shape $(15,6,10)$ with exponent 25 gives excess over one at most $\max(0,y-.4x,y-.6z')$ by tiling. The angular expression also bounds the excess by $[q+v^2]_+^2/(4xz'y)$ for positive x,z',y. The flat cost is one when $q+v^2\le0$. By Cauchy–Schwarz the angular bound is at most $4.5q^2+1.55v^2$ when $4xz'y\ge 2/9+(20/31)v^2$. If $q\le0$, use $[q+v^2]_+\le v^2$ to get the same bound when $v^2\le(31/5)xz'y$. For $y\ge1$ use $\Phi\le1+y$ and $q\ge y-.36$. The remaining interval boxes are checked below. $\Phi$ is coordinatewise nondecreasing: the derivative in any axis a on the angular branch is $1/2+(b/c+c/b-bc/a^2)/4\ge0$ since $1/a\le1/b+1/c$. The flat branch and continuity complete the monotonicity proof.

The explicit shape covering certificate has 12299 symbols in preorder. Four two-bit symbols per byte, low first, compressed with zlib and Base85-encoded. Symbol 3 splits the current box along the alternating coordinate. Other symbols certify a leaf. Symbols 0, 1 and 2 select the flat, angular Cauchy and interval-bound tests, respectively. The checker starts at the whole rectangle, consumes the specified tree and verifies every leaf.

```python
from base64 import b85decode
from zlib import decompress

certificate = (
    "c-oa#&2H2%5WXT_h4(??Q1#dY;#{es^ieo+u&|E^N44Jqi32@?l#x>Cp{ts1%=|favgxKAc9Yoi^"
    "UcgRW9I<jTXwDs@YjbhqzGW+kN^@S57`HPv-B1${@G}6J;adwNXuYy2PopYkpxIvgm9rlb135=Cp"
    "N<}L+WswCD=OILt6--H81W*U@_V!#oUP+{hTAO1eAezVB<Ce%hsnC305hQ;6ezA7Lp-r^pbCjf`V"
    "6RSFxx7Z$Q$O)T6F1xDdL7PQ2rWQ`M~ARTU&&r~+>3qh^D%RKteW9e%SQqtV^i`Xb*j3+%vJ6tP*"
    "(Pymj`SzTfMi{Uj#p$V#N6xEnGMF~*E=qGz+6|NBNu}a{0j2l608HazpAunUHm;|t=@fzOka{-O("
    "%vkmZsT*`%5a6e>sAI%KQwnBTRNB^f;xccxFvE6D;ph=zB_p>UmP8qnO7iC+k%p$4ohDVniqt}gK"
    "DVWAaHzp<&i<$9)@fZhF1FihNai7<dGQVGoWirU>7<woig9mYT)BE=(l&GhdqA8eyyZUVJaABJP!"
    "hi$pwx3QB1nE9N@%iX*{S-IjYIOcT3b2Z+TRL#t@&pDOCPse>qwH0rn&Rlbvih<5RogfpWwMM7D;"
    ";4VpCt!#GKEPegX0j&@`RsYu2m>V3)1jaQvBkdwL#k?Qc|W1M8Nh{~7j2p`bc#H;I^6<9IC=D&|T"
    "0n`kSpHPuq}<^W~NPUg@(?z%MqGOX50wrn%Dqhiuv!pYRj`Nv0&k%N$OqvTAz+!v&Yf~I_;DqD4Y"
    "oRPPFTFd1oVplm(=X=ltfs~#-Gp1mqN}IFdsNE!f75!>`M@d4_>6;$lAgW(Y0z;+TO=o$*fhcAKE"
    "oTNkpa$bdQ)w#deeGSY4*0-^@J8ae+N9N-mv~m`F+evoM<ZZdYZtxPlHsfSi+j?e+eW-cYi;6;f;"
    "NQ#wR|J!wCkBbP5THJ5=!F>jSf0EncqYvTFLn7F<j^O&bXgf``zVhj`9qH>&=xr%Ra%^o88CHyNj"
    "FMo88Iz9&bXAZ*%WXUq0rKU+#9_Pkx`ixI4cdA8v3$26SQb<*$d!AL*0(@cvIJ78lCC`Uj`u`K|"
)
packed = decompress(b85decode(certificate))
assert len(packed) == 3075
tags = [(packed[i//4] >> (2*(i%4))) & 3 for i in range(12299)]

from fractions import Fraction as F

def phi(a,b,c):
    a,b,c=sorted((a,b,c),reverse=True)
    if c == 0 or c*(a+b)<=a*b:
        return a+b
    return a+b+(c*(a+b)-a*b)**2/(4*a*b*c)

def square_min(l,u):
    return min(l*l,u*u) if l*u>0 else F(0)

def verify_shape():
    stack=[(-F(3,5),F(2,5),F(0),F(1),0)]
    count=depth=0
    for tag in tags:
        assert stack
        l,u,a,b,d=stack.pop()
        count+=1
        depth=max(depth,d)
        qlo,qhi=a-F(6,25)+l/5,b-F(6,25)+u/5
        flat = qhi+max(l*l,u*u)<=0
        x,z=F(3,5)+l,F(2,5)-u
        tile=max(0,b-2*x/5,b-3*z/5)
        rank=phi(F(3,5)+u,b,F(2,5)-l)-1
        p=x*z
        w=max(l*l,u*u)
        near = p>0 and a>0 and (4*p*a>=F(2,9)+F(20,31)*w or (qhi<=0 and w<=F(31,5)*p*a))
        # Alternative angular bound using the exact normalized exterior sum.
        if p>0 and a>0:
            rank=min(rank,max(0,qhi+max(l*l,u*u))**2/(4*p*a))
        bounded = min(tile,rank)<=F(9,2)*square_min(qlo,qhi)+F(31,20)*square_min(l,u)

        if tag == 0:
            assert flat
            continue
        if tag == 1:
            assert near
            continue
        if tag == 2:
            assert bounded
            continue
        assert tag == 3
        if d%2:
            m=(a+b)/2
            stack.extend([(l,u,a,m,d+1),(l,u,m,b,d+1)])
        else:
            m=(l+u)/2
            stack.extend([(l,m,a,b,d+1),(m,u,a,b,d+1)])
    assert not stack
    return count,depth
result = verify_shape()
assert result == (12299, 22)
print("shape", *result, "PASS")
```

Captured certificate verification using Python 3.12.3 with isolated mode, exit 0. The two integers are the number of boxes and maximum depth.

```text
shape 12299 22 PASS
```

For each triple designate one singleton and a pair. Let x,z' be their respective widths to the exterior of that triple and y the bridge to the singleton. Tiling $(3,6,2)$ of exponent 9 bounds the top merge by the maximum of $E=x+z'$, $A'=x/3+z'+y$, $B'=x+(2/3)z'+y$. The sum of the terminal products uses only the exterior axes and fits their costs. The larger ideal terminal cost is at most $P+J/P$ for each of the following quadratics J. One is $4.5(q_1^2+q_2^2)+1.55(v_1^2+v_2^2)$. Others replace $q_1^2+q_2^2$ in this expression by
$$
 (1+\eta)q_-^2+(1+1/\eta)q_+^2,\qquad q_\pm=(q_1\pm q_2)/2
$$
for any $\eta>0$, which dominates the maximum of the separate q squares by Cauchy–Schwarz. The expectation of the maximum of the terminal and triple costs is therefore bounded by
$$
 E_{10}=\mathbb E P+\min_J\mathbb E(J/P)+
 \sum_{\text{triples}}\mathbb E([E-P]_++[A'-P]_++[B'-P]_+).
$$

For each linear form C use its coefficient sum m, the centered projection norms squared D,R, and degree fourth moment bound k at unit degree norm. Its mean is $mt/\sqrt{45}$. Center its vertex sums to obtain g. Then $D=\sum g_i^2/8$, and subtract $D+m^2/45$ from the coefficient squared norm for R. The two halves are interchangeable, so use one representative for each corresponding repeated row. To obtain k, write the degree component as $U^{\mathsf T}u$ where $\sum u_i=0$, $\sum u_i^2=b=1/8$. Its evaluation is the inner product of u with the permuted g. In terms of $g_2=\sum g_i^2,g_4=\sum g_i^4,c=\sum u_i^4$, the expansion by multiplicity types of four coordinates yields
$$
 \frac{g_4c}{10}+\frac{4g_4c+3(g_2^2-g_4)(b^2-c)}{10\cdot9}
 +\frac{6(2g_4-g_2^2)(2c-b^2)}{10\cdot9\cdot8}
 +\frac{(3g_2^2-6g_4)(3b^2-6c)}{10\cdot9\cdot8\cdot7}.
$$
Maximize this affine expression at the endpoints of $[b^2/10,b^2]$. The residual fourth-root norm is at most $z\sqrt{1-p}(R/\sqrt{35})^{1/2}$ by the pointwise and variance bounds. Add this to $z\sqrt p\,k^{1/4}$ by the fourth-root norm triangle inequality.

For a centered variable V of variance at most v and upper support u, $\mathbb E[V-b]_+$ is zero if $u\le b$, and at most $(\sqrt{v+b^2}-b)/2$ by Cauchy–Schwarz. For $b<u\le b+\sqrt{b^2+v}$, bound it by $v(u-b)/(u^2+v)$. Indeed $(V-b)/(V+v/u)^2$ increases on $[b,u]$ under this inequality, so $(u-b)(V+v/u)^2/(u+v/u)^2$ majorizes the payoff.

Write $s_0=\mathbb E P$, $s_-=s_0-z(\sqrt{D_Pp}+\sqrt{R_P(1-p)})$. When $s_->0$, expand the reciprocal at $s_0$ and apply Cauchy–Schwarz:
$$
 \mathbb E(J/P)\le\min\left(\frac{\mathbb E J}{s_-},\frac{\mathbb E J}{s_0}
 +\frac{\|J\|_{L^2}\sqrt{\operatorname{Var}P}}{s_0s_-}\right).
$$
Use either $\sqrt{\mathbb E J\sup J}$ or the sum of the quadratic coefficients times the squared fourth-root norms as an upper bound on $\|J\|_{L^2}$. The data rows below are $P,q_1,v_1,q_-,q_+,E-P,A'-P,B'-P$. The exact check proves $\min(E_{12},E_{10})\le3.8$ on $.65\le t\le1$, $0\le p\le1$ by enclosing each term over the whole box. It only uses the ten-vertex bound when it has first certified $s_->0$.

The explicit expectation covering certificate has 1161 symbols in preorder. Same encoding. Symbol 3 splits the current box along the alternating coordinate. Other symbols certify a leaf. Symbol 0 selects the exact moment bound. The checker starts at the whole rectangle, consumes the specified tree and verifies every leaf.

```python
from base64 import b85decode
from zlib import decompress

certificate = (
    "c-k$GO9}uX3_}IC1+P+YEA;AxYzO8lJwU-pbwK>Ic`@B4_C#oEhOQ-h00F)sZ|za_R5ox<)a5oXF"
    "j>DCUnCLpiQfU6sEf(K&k{ZC(Qre^OfH@%=sLU#GO5R^n<T&r|CRFf0rS4;NZ&E(8dMLw6^8<gw%"
    "yI624Sql0HkjsTTVyKN{ens5RSMr3<hb4a^K#wrBa=(eRS@hjs"
)
packed = decompress(b85decode(certificate))
assert len(packed) == 291
tags = [(packed[i//4] >> (2*(i%4))) & 3 for i in range(1161)]

from fractions import Fraction as F
from math import isqrt

def root(x, upper=False):
    unit=10**10
    a=F(isqrt(x.numerator*unit**2//x.denominator),unit)
    return a+F(1,unit) if upper and x else a

def hi(x):
    return root(x,True)

def stop(v,u,b):
    if u<=b:
        return F(0)
    if u*u-2*b*u<=v:
        return v*(u-b)/(u*u+v)
    return (hi(v+b*b)-b)/2

# Sum of coefficients, squared degree norm, squared residual norm,
# upper fourth moment at unit degree norm.
rows=[
 (25,0,F(100,9),0),
 (0,F(9,5),F(147,25),F(99,875)),
 (0,F(15,4),F(9,4),F(145,336)),
 (0,F(9,5),F(33,25),F(99,875)),
 (0,0,F(114,25),0),
 (-4,F(21,5),F(103,9),0),
 (-F(20,3),F(227,36),F(3613,324),0),
 (-F(20,3),F(55,9),F(793,81),0),
]
choices=[[(9,1),(F(31,10),2)]]
for x in (F(1,5),F(1,3),F(1,2),F(1),F(2),F(4)):
    choices.append([(F(9,2)*(1+x),3),(F(9,2)*(1+1/x),4),(F(31,10),2)])

def bound(t,T,p,P):
    cap=F(19,5)
    z2=1-t*t
    t12=root(F(45,66))*t
    D12=F(4,5)*P*z2+F(3,10)*T*T
    R12=z2*(1-F(4,5)*p)+T*T/55
    sx=hi(F(2,11)*R12)
    dx=hi(F(81,55)*D12+F(8,15)*R12)
    di=hi(F(18,55)*D12+R12/10)
    v=F(2001,6000)*sx+(hi(F(3,2))-F(817,1000))*dx+hi(F(3,4))*2*di/3
    ans=F(36009,1000)*T*hi(F(45))/66+F(817,1000)*dx+v*v/(4*F(862,1000)*t12)
    if ans<=cap:
        return True

    z=hi(z2)
    dp,rp=hi(P),hi(1-p)
    data=[]
    for _,d,r,k in rows:
        variance=d*P/9+r*(1-p)/35
        sup=hi(d)*dp+hi(r)*rp
        fourth=hi(hi(F(k)))*dp+hi(hi(r/35)*hi(r))*rp
        data.append((variance,sup,fourth))
    s0=25*t/hi(F(45))
    smin=s0-z*data[0][1]
    if smin<=0:
        return False
    tail=0
    for j in range(5,8):
        m=rows[j][0]
        v,u,_=data[j]
        tail+=2*stop(z2*v,z*u,-m*t/hi(F(45)))
    for choice in choices:
        var=sum(c*data[j][0] for c,j in choice)
        sup=sum(c*data[j][1]**2 for c,j in choice)
        kth=sum(c*data[j][2]**2 for c,j in choice)
        second=min(hi(var*sup),kth)
        q=min(var*z2/smin,var*z2/s0+second*hi(data[0][0])*z**3/(s0*smin))
        if 25*T/root(F(45))+q+tail<=cap:
            return True
    return False

def certify():
    stack=[(F(65,100),F(1),F(0),F(1),0)]
    seen=height=0
    for tag in tags:
        assert stack
        t,T,p,P,d=stack.pop()
        seen+=1
        height=max(height,d)
        if tag == 0:
            assert bound(t,T,p,P)
            continue
        assert tag == 3
        if d%2:
            m=(p+P)/2
            stack.extend([(t,T,p,m,d+1),(t,T,m,P,d+1)])
        else:
            m=(t+T)/2
            stack.extend([(t,m,p,P,d+1),(m,T,p,P,d+1)])
    assert not stack
    return seen,height
result = certify()
assert result == (1161, 15)
print("expectation", *result, "PASS")
```

Captured certificate verification using Python 3.12.3 with isolated mode, exit 0. The two integers are the number of boxes and maximum depth.

```text
expectation 1161 15 PASS
```

A pair is heavy if its sum of incident widths exceeds $3.8\|w\|_2$. At most one pair is heavy: a pair support has size 17 and two such supports meet in at most 10, so the sum of two indicators has norm at most $\sqrt{54}<7.6$. A pair involving a dummy has support at most nine. If no pair is heavy, the expectation arguments also control all pair merges. In the heavy case place the endpoints in different triples A and C as their singletons, and match A with B and C with D. All pair merges avoid the heavy pair. For unit w let J be its 17-edge support and decompose $w=h\mathbf1_J/\sqrt{17}+v$ with $h>3.8/\sqrt{17}$ and $\|v\|_2=\sqrt{1-h^2}$. Both triple top products and both matched products have reference axes $(7,2,2)$ on $\mathbf1_J$, with rank exponent $r_0=64/7$. The triple top linear tiling forms have squared norms at most 23 by their support. For the matched products the axis supports are 15,6,10. The ideal discount $13/7$ divided by the discounted axis yields respective coefficients $36/49,1/14,1/14$. Thus the squared norms are at most $N_0=31-6(1-1/14^2)<25.031$. For either upper bound N the projection inequality gives $r_0 h/\sqrt{17}+\sqrt{N-r_0^2/17}\sqrt{1-h^2}$. It decreases for $h\ge3.8/\sqrt{17}$ since $r_0/\sqrt N<3.8$. Substitution at the lower endpoint gives a value below 3.785. When w is zero all axes are scalar.

Enumerate both finite partition families and choose the smallest actual exponent bound, using rational comparisons. For the ideal rank bounds use the grid and fixed tilings with extra exponent at most $10^{-6}\max(x,y,z)$, and the twelve-vertex linear estimate already includes its certificate slack. Thus the final assembly fits $3.80001\|w\|_2+O(1)$, including output and pair tables.

Store large tables in delimited tape segments and use bottom-up sequential merge sort with logarithmically many passes. Before a budget vector's child phase move heads to their segment ends, charged to the old or new segment. Completed tables stay idle and the current table is append-only. A child only appends, accesses and discards its own top segments. Thus it never scans ancestor streams. Do local joins after the child phase and discard the vector's streams. Keep polynomial-length counters and descriptions separately by depth.

### 4.6. Total clock

At an active call use $R_d=M/\sqrt{u_d}$. The child-call exponent is $(3\sqrt{\Xi}+o(1))R_d$, and the local assembly exponent $(3.80001\sqrt{\Xi}+o(1))R_d$. The product of polynomial center, sample and budget counts, coefficient-array costs, and scan factors over $O(\log\lambda)$ levels has exponent $O(\lambda(\log\lambda)^2+\log(q_*+1)\log\lambda)=o(s/\sqrt\lambda)$. The first gate computations and the exact TM2 simulation also have subleading cost. Each retained description embeds the prior ring into the current one without reevaluating other tensors.

Put $X=(6+o(1))s/\sqrt{\epsilon\lambda}$ and $\rho=.200000001$. Since the width stays fixed while each child reduces M by $\rho$, $R_d\le X\rho^d$. The sum of ancestor multiplicities plus local work is bounded by
$$
 \sqrt{\Xi}X\left(3\frac{1-\rho^d}{1-\rho}+3.80001\rho^d\right)+o(s/\sqrt\lambda).
$$
Here $3/(1-\rho)<3.80001$. A leaf adds only $H=o(s/\sqrt\lambda)$ after its multiplicities. Using $\sqrt{\Xi/\epsilon}<.584124$ from $\pi_{\mathrm c}<3.1415927$ and $\ln2>.69314718$, the active coefficient is below $6\cdot.584124\cdot3.80001<13.3181$, and the leaf coefficient is smaller. The rational bounds on pi and the logarithm follow from the alternating Machin formula and nine terms of $2\sum_{j\ge0}3^{-2j-1}/(2j+1)$. All residue moduli and queries, the change from $\lambda$ to $L(n)$ and finite lengths fit the stated coefficient 13.319 with an absolute outer constant.

### 4.7. Rank as a function of shape

We reconstruct the angular character bound of P. Uznański, *Rectangular matrix multiplication from polynomial products*, [arXiv:2610.10494v2](https://arxiv.org/abs/2610.10494v2), Proposition 5.2. The standard theorem used is Strassen's asymptotic spectrum theorem for three-factor tensors over $\mathbb C$, *The asymptotic spectrum of tensors*, J. Reine Angew. Math. 384 (1988), 102–152, [DOI 10.1515/crll.1988.384.102](https://doi.org/10.1515/crll.1988.384.102). It identifies asymptotic rank with the maximum of the tensor characters: these are functions $\phi$ which are additive under direct sum, multiplicative under tensor product, monotone under factorwise linear substitution, and one on a single scalar product. Over $\mathbb C$, each character is also monotone for polynomial degenerations obtained by Laurent substitutions with finite limit. For a degree-e polynomial degeneration, interpolate the Nth tensor power from $Ne+1$ distinct nonzero parameter values. This expresses that power of the limit as a restriction of a direct sum of $Ne+1$ copies of the original power. Take $N$-th roots and let N grow.

Write $B_i(k)$ for an oriented dot-product tensor of length k with scalar leg i. There is a $p_i\in[0,1]$ with $\phi(B_i(k))=k^{p_i}$, since tensor product multiplies its lengths, restriction is monotone in length, and $1\le\phi(B_i(2))\le2$. In detail, sandwich $k^N$ between adjacent powers of 2, apply multiplicativity, then take $N$-th roots. A matrix multiplication tensor $\langle a,b,c\rangle$ is, by writing its three index sums, $B_Y(a)\otimes B_Z(b)\otimes B_X(c)$ with the indicated legs $X,Y,Z$.

Let $C_{ij}(r,s)$ multiply polynomials of lengths r and s on legs i,j with coefficient outputs on the third leg. Its rank is $r+s-1$ by evaluating at that many distinct points and interpolating, with the matching lower bound from the independent output coefficients. We need the following operation on matched sectors: if a tensor is a sum of pieces $T_h$, $1\le h\le m$, with disjoint coordinates on the two legs other than i, then for $p_i>0$
$$
 \phi(T)^{1/p_i}\ge \sum_h\phi(T_h)^{1/p_i}.
$$
To prove it, first separate any such m sectors with the aid of $2m$ copies of T. For i the X leg, in copy $\ell=0,\ldots,2m-1$, replace each shared variable $x_a$ by $\sum_{g=1}^m\zeta^{\ell g}X_{ag}$, each $y_{hb}$ by $\sum_{u=1}^m\zeta^{\ell(u-h)}Y_{hbu}$, and each $z_{hc}$ by $(2m)^{-1}\sum_{v=1}^m\zeta^{-\ell v}Z_{hcv}$, using a primitive $2m$-th root $\zeta$. The geometric sum retains $g+u=h+v$. Scaling the three sets of variables by powers $g^2,2hu-h^2,-2hv$ gives total exponent $(g-h)^2$, so the zero-exponent terms have $g=h,u=v$. The limit is the independent sum of $T_h\otimes B_i(m)$. For the claimed inequality, take $T^{\otimes N}$ and keep words of each fixed type $(n_h)$ on its two unshared legs. With $m'=\binom{N}{(n_h)}$ sectors, the separation just proved gives $2\phi(T)^N\ge (m')^{p_i}\prod_h\phi(T_h)^{n_h}$. Raise to $1/p_i$, sum over the at most $(N+1)^m$ types and use the multinomial theorem. Taking $N$-th roots removes the polynomial factor.

There are two relevant polynomial splittings. For the first, in a pair of length-s inputs $a,b$, use coordinates $p=a+tb$, $h=b-p_s t^{s-1}$, where $p_s$ is the coefficient of $t^s$. This gives independent lengths $s+1,s-1$ when $s\ge2$. Applying the analogous coordinates to the outputs after multiplication by a length-r $f$ transforms the second output to $fh+p_s t^{s-1}(f-f_{r-1}t^{r-1})$. Scale h by the inverse of the degeneration parameter and its output by that parameter. The limit gives matched sectors $C_{ij}(r,s+1)$ and $C_{ij}(r,s-1)$ sharing i; the source is $C_{ij}(r,s)\otimes B_i(2)$. For the second, take $C_{ij}(r,3s+r-1)$. In the length-$3s+r-1$ input partition indices into $[0,s-1],[s,2s+r-2],[2s+r-1,3s+r-2]$, and on the output use $[0,s+r-2],[s+r-1,2s+r-2],[2s+r-1,3s+2r-3]$. Scale middle input by the parameter and middle output by its inverse. The outer indices have no contributions into a different output sector, and the crossing terms from the middle input vanish. The outer sectors both give $C_{ij}(r,s)$. In the middle write the three indices as $r-1-u,s+u+v,s+r-1+v$ with $0\le u<r,0\le v<s$; reversing the first coordinate gives $C_{ik}(r,s)$ where k is the other leg. These are matched sectors. Consequently, with $f_{ij}(r,s)=\phi(C_{ij}(r,s))$, the first splitting gives discrete concavity of $s\mapsto f_{ij}(r,s)^{1/p_i}$, and the second bounds $f_{ij}(r,3s+r-1)^{1/p_i}$ below by $2 f_{ij}(r,s)^{1/p_i}+f_{ik}(r,s)^{1/p_i}$.

Replication gives $f_{ij}(mr,ms)\ge m f_{ij}(r,s)$. Indeed expand the two input polynomials into blocks of degree less than m in powers of $P=t^m-1$. Each block product splits into its remainder and quotient modulo P. Give input blocks at indices a,b weights $-a,-b$ and output block c weight c, retaining $c<r+s-1$. In the limit only the remainders with $a+b=c$ survive. Evaluate the block coordinates at the m distinct roots of P; the invertible change of basis makes the result m independent copies of the smaller convolution. This also gives $f_{ij}(r,s)\ge \min(r,s)$ by restricting from the common square side.

On positive rational lengths define $g_{ij}(r,s)=\sup_q f_{ij}(qr,qs)/q$ over positive rational q with integral arguments. It lies between $\min(r,s)$ and $r+s$, is nondecreasing in each argument and is homogeneous of degree one. For finitely many pairs, approximations to their suprema can be transferred to a single common integer multiple of their scales without decreasing them, by replication. Therefore discrete concavity in s and the tripling bound transfer at this common scale to rational lengths, replacing $3s+r-1$ at the integral scale by $3s+r$ using monotonicity. Homogeneity and monotonicity extend g continuously to positive real arguments: if both coordinates change by relative factors in $[1-\delta,1+\delta]$ then g is squeezed by the same factors. Thus $P_{ij}(t)=g_{ij}(1,t)^{1/p_i}$ is concave, and satisfies $P_{ij}(3t+1)\ge2P_{ij}(t)+P_{ik}(t)$.

Concavity and monotonicity give finite nonnegative limiting slopes $L_{ij}=\lim_{t\to\infty}P_{ij}(t)/t$. Dividing the coupled tripling inequalities by t shows that the two slopes with fixed i coincide. For their sum $A(t)$ one has $A(3t+1)\ge3A(t)$. Iteration gives $A(t)\le L_i(2t+1)$ and $L_i>0$, where $L_i$ is their common slope. Every secant slope is at least $L_i$, so $P_{ij}(t)\ge L_i t$ using positivity at the lower endpoint as it tends to zero. The two nonnegative offsets $P_{ij}(t)/L_i-t$ and $P_{ik}(t)/L_i-t$ increase and sum to at most one. Their limits $c_{ij},c_{ik}$ obey $P_{ij}(t)\le L_i(t+c_{ij})$ and $c_{ij}+c_{ik}\le1$.

For $p_i,p_j>0$, differentiate the homogeneous $g=g_{ij}$ using $g(r,s)=rP_{ij}(s/r)^{p_i}=sP_{ji}(r/s)^{p_j}$ and the secant bounds. The identity $r\partial_rg+s\partial_sg=g$ yields
$$
 1\ge \frac{p_i s}{s+c_{ij}r}+\frac{p_j r}{r+c_{ji}s}.
$$
This holds where both concave profiles are differentiable at the two ratios, a dense set, hence everywhere by continuity of the right-hand side. Clearing the positive denominators gives a quadratic in $r/s$ with coefficients $c_{ij}(1-p_j),1+c_{ij}c_{ji}-p_i-p_j,c_{ji}(1-p_i)$. Its nonnegativity for positive arguments implies
$\sqrt{c_{ij}c_{ji}}\ge(\sqrt{p_i p_j}-\sqrt{(1-p_i)(1-p_j)})_+$, by completing the product bound on the middle coefficient.

Set $\theta_i=\arccos\sqrt{p_i}$. If some $p_i=0$, their sum is at least $\pi/2$. Otherwise suppose their sum $T$ were smaller than $\pi/2$. For nonnegative $x_i$, AM–GM and the c row sums give $2\sum_{i<j}\sqrt{c_{ij}c_{ji}}x_i x_j\le\sum_i x_i^2$. But for $x_i=\cos\theta_i>0$, the lower bound just proved gives $\sqrt{c_{ij}c_{ji}}\ge\cos(\theta_i+\theta_j)$. For fixed i, the sum of those cosine coefficients times the other two $x_j,x_k$ equals $x_i+\cos T\cos(\theta_j-\theta_k)>x_i$ by product-to-sum. Multiply by $x_i$ and sum to contradict AM–GM. Therefore $T\ge\pi/2$.

For sorted nonnegative log weights $a≥b≥c$, decrease the three angles until their sum is $\pi/2$, which only increases the weighted squared cosines. Their doubles $\beta_i$ sum to $\pi$. Three planar unit vectors with consecutive turns $\pi-\beta_i$ have pairwise inner products $-\cos\beta_i$ on the pair opposite i. For positive weights $a_i$, square their weighted sum using lengths $\sqrt{a_ja_k/a_i}$. Nonnegativity gives $2\sum_i a_i\cos\beta_i\le ab/c+ac/b+bc/a$. With $p_i=(1+\cos\beta_i)/2$ the weighted bound is $(a+b+c)/2+(ab/c+ac/b+bc/a)/4$, which equals $a+b+[c(a+b)-ab]^2/(4abc)$. If $0\le c\le ab/(a+b)$ and $b>0$, increase c to that threshold by monotonicity to obtain the bound $a+b$. When $b=0$ the bound is immediate. This is $\Phi$ in 4.5. The spectrum theorem therefore bounds asymptotic rank of $\langle2^a,2^b,2^c\rangle$ by $2^{\Phi(a,b,c)}$ for all nonnegative integer log dimensions, with any permutation of the legs.

A complex exact rank decomposition of a rational tensor power satisfies rational coefficient equations. The weak Nullstellensatz provides a solution over $\overline{\mathbb Q}$ since a certificate of inconsistency there would hold over $\mathbb C$. The entries lie in a fixed finite extension K. Tensor over K first and then replace each scalar multiplication by at most $[K:\mathbb Q]^2$ rational terms using a basis, rational embedding and projection. Taking roots removes this fixed factor, and taking the infimum over the initial complex powers proves the rational bound.

## 5. Strict comparison

Exact accepted Level 3 entry 24fc4739-7b64-40d2-869f-b251f6e412b5 has bound $2^{O(n/L(n)^{\gamma_3})}$ with $\gamma_3=\log_2(12/11)/2<1/2$. For an arbitrary f in the class proved here, take its fixed outer constant A so that $f(n)\le A2^{(13319/1000)n/\sqrt{L(n)}}$ eventually. Since $(13319/1000)L(n)^{\gamma_3-1/2}\to0$ and $\log_2(A)=o(n/L(n)^{\gamma_3})$, eventually $f(n)\le2^{n/(2L(n)^{\gamma_3})}$. This proves containment, and the single allowed prior witness $g(n)=2^{n/L(n)^{\gamma_3}}$ has $f(n)/g(n)\le2^{-n/(2L(n)^{\gamma_3})}\to0$. The claimed score is Level 4.
