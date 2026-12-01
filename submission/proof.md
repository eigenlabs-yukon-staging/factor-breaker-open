# Deterministic factoring with analytic partition estimates

Let $L(n)=\log_2(n+2)$ for input bit length n. One uniform deterministic finite-alphabet Mathlib TM2 computes Nat.minFac with time $O(2^{(6617/500)n/\sqrt{L(n)}})$, with canonical Computability.encodeNat on input and output. The outer constant is absolute.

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
in the odd transform ring. Compute the transforms of d and powers of $\omega$ directly in polynomial time.

Use a bipartite graph with first gates $r<a$ and middle gates u for the multiplication-by-three orbits modulo b. For $j=r+as$, $k=u+bv$, the transform weight is $\omega^{asu+ru+brv}$. First gate r enumerates $x,y,c$ digits at positions $r+as$ with their local restrictions and sends each vector's sum against $\omega^{asu+ru}$ for each representative u. A valid assignment contributes $Z^{\sum_s x_{r+as}B^{r+as}\bmod q_*}$. Middle gate u uses the $\omega^{brv}$ weights to reconstruct all three transforms at $u+bv$ and applies the frequency checks. Multiplication by three on the residue modulo b reaches a checked frequency, and $\sigma$ preserves the equation. Each field uses $m_0=f_0\lceil\log_2 P\rceil$ bits, rejecting coordinates at least P. Summing the gate product over wire bits thus counts each valid factor pair once in its bucket, by uniqueness of its carry and transform fields.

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

The root per-orientation relative error is uniformly little-o of one by the two root exponent gaps. Thus at any depth the class maximum increases total padded load by $o(M)$ and rounding by at most $2^\tau Q=o(M)$. They also bound the L1 deviation.

Thus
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

Use sequential scans of tagged blocks in recursive index order on a fixed number of tapes. Align the parent streams to form one child at a time and combine its output before preparing the next child. The input/output area at each node is at most the corresponding power of R by flattening, so the recursion costs $q_*^{O(1)}s^{O(\log\lambda)}R^j$ including scans. To tile a product with axes A,B,C using a fixed positive log shape h, use the smallest power S of m at least $\min(A^{1/h_1},B^{1/h_2},C^{1/h_3})$. Pad incomplete tiles with zeros. The $O(ABC/S^{\sum h_i})$ triples of blocks give exponent $x+y+z-(\sum h_i-\Phi(h)-\eta)\min(x/h_1,y/h_2,z/h_3)$ for log dimensions x,y,z. Implement each tile's requests by emitting entries tagged by source, sorting and merging with the operand streams, then sorting by tile and local index. After each local product emit destination tags and sort and sum by destination. The input and output areas required by the streams are bounded by the work, including logarithmically many sequential sorting passes. In particular shape $(2,1,2)$ with $\eta=.001$ costs exponent $x+y+z-.999\min(x/2,y,z/2)$ by the rank bound $\Phi(2,1,2)=4$.

For an optional assembly method, add two scalar dummy vertices with pair widths zero and partition the twelve vertices into four triples. Let $W=\sum_e w_e$ over all widths, including those zeros. In a uniform labeled partition write $x_{ij}$ for the six cross widths, $I_i$ for the four internal widths, $S=\sum_{i<j}x_{ij}$, $\bar x=S/6$, and $\bar I=(W-S)/4$. Define $D_X^2=\sum_{i<j}(x_{ij}-\bar x)^2$.

Build each set of three by separating one vertex from the other two, with the cheapest bridge of weight at most $2I_i/3$ by averaging the three choices. A two-vertex merge has raw exponent at most the widths of the 21 pairs incident to its vertices. The top exponent is at most its exterior width plus the bridge width.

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
Use the zero first branch at zero arguments. Extend by sorting before evaluation. This gives a uniform tape algorithm for integer log dimensions $x,y,z$, with exponent at most $\Phi(x,y,z)+(10^{-6})\max(x,y,z)$ up to the coefficient-array operation and scan factors. Here is the required discretization. The expression is homogeneous and 1-Lipschitz in the $\ell_1$ norm by the angular support identity below, whose coefficients lie in $[0,1]$.

With $K=2^{24}$ and $A=\max(x,y,z)>0$, take three grid integers $h_i=\lceil K x_i/A\rceil$, where $x_i$ are the three log dimensions. For each fixed shape h there is a fixed rational rank formula for block lengths $m^{h_i}$ with $R<m^{\Phi(h)+1}$, by the asymptotic rank result applied to the tensor with axes $2^{h_i}$ and then taking a sufficiently large power. Use the same finite certificate search, denominator clearing and tape recursion as above. The maximal input/output table area of the block is at most its rank by flattening, so its powers have the same rank bound times a polynomial factor. Pad to the smallest common power $j$ with $m^{Kj}\ge2^A$. The three padded dimensions dominate the desired ones and the exponent is at most $(\Phi(h)+1)A/K+O(1)\le\Phi(x,y,z)+10A/K+O(1)$. Here $10/K<10^{-6}$. All shapes and their searches are from one fixed finite grid, and the bound includes their fixed time and the tape scans. Zero axes are allowed, since a zero logarithmic dimension is an axis of length one. If A is zero use scalar multiplication.

The following two assembly rules use the same nonnegative vector w of 45 pair widths. For the first, add two scalar vertices with all incident widths zero and use the preceding twelve-vertex rules. For the second, partition the ten vertices into ordered groups of sizes 3,2,3,2. In both rules a two-vertex merge costs at most the incident widths of that pair, including its mutual width. We handle those costs separately.

Write r=10 in the following edge-space notation. The incidence matrix U has $UU^{\mathsf T}=8I+\mathbf 1\mathbf 1^{\mathsf T}$. Decompose an edge vector orthogonally into its constant, degree and residual components, where degree means the image under $U^{\mathsf T}$ of zero-sum vertex vectors and residual means the kernel of U. Normalize $\|w\|_2=1$, and let $t=W/\sqrt{45}$, $z=\sqrt{1-t^2}$. Write $p\in[0,1]$ for the fraction of the centered squared norm $z^2$ in the degree component, taking p=0 if z=0. Under uniform relabeling the centered value of a linear form with component squared norms $D,R$ has variance $z^2(Dp/9+R(1-p)/35)$. Indeed the covariance is invariant on equal, adjacent and disjoint edge pairs. On the centered space the adjacency matrix $U^{\mathsf T}U-2I$ has eigenvalues 6 and $-2$, so the covariance is scalar on the two components. Its traces there are D and R, by linearity, because permutation preserves both norms. The dimensions are 9 and 35. Pointwise the centered value is at most $z(\sqrt{Dp}+\sqrt{R(1-p)})$ also in absolute value.

For the twelve-vertex rule let $t_{12}=\sqrt{45/66}\,t$. The squared degree and residual norms of the zero extension are $D_{12}=(4/5)pz^2+3t^2/10$ and $R_{12}=(1-(4/5)p)z^2+t^2/55$. Indeed its centered vertex degrees have squared norm $8pz^2+W^2/15$, and the degree projection divides by 10. Subtract the squared constant and degree projections from one to obtain the residual. The following table gives covariance entries for the centered cross indicator, and the difference of disjoint cross indicators:
$$
\begin{array}{c|rrr}
 &\text{equal}&\text{adjacent}&\text{disjoint}\\\hline
S&18/121&-9/605&2/605\\
X_d&3/11&3/55&-1/33
\end{array}
$$
For each entry expand the product of the indicators on the two indicated edges. An assignment of symbols $s_0,\ldots,s_{k-1}$ to their k endpoints has probability $\prod_{j<k}(3-\#\{i<j:s_i=s_j\})/(12-j)$. On the twelve-vertex centered space adjacency eigenvalues are 8 and $-2$. The eigenvalues give $\sigma_S^2=(2/11)R_{12}$ and $\sigma_d^2=(54/55)D_{12}+(2/15)R_{12}$.

A joint top deviation gives a sharper bound than separate maxima of the exterior and interior deviations. Let $Y_j$ be the sum of the three exterior cross widths for triple j minus $S/2$. Write the twelve-vertex degree component as $u_i+u_k$ on edge $(i,k)$ with $\sum_i u_i=0$, and put $U_j=\sum_{i\in j}u_i$. Summing weighted degrees within triple j and removing the mean gives $Y_j+2(I_j-\bar I)=10U_j$. The three incident edges at each triple take one member of each perfect matching, so each $Y_j$ is a signed sum of the three $d_i$ and is at most $\sum_i D_i$. The top exponents are bounded by $S/3+W/6$ plus the maximum of $Y_j+(2/3)(I_j-\bar I)=(2/3)Y_j+(10/3)U_j$. The $U_j$ sum to zero, hence $\max_j U_j\le\sqrt{3/4}\|U\|_2$. In the difference with $F=(4001/6000)S+(2/3)\sum_iD_i$, the entire $Y$ term is absorbed. This F also bounds the matching cost by the weighted matching argument. Thus the top-minus-F difference is at most $V-\kappa W$ with
$$
 V=(2001/6000)((9/11)W-S)+(5/\sqrt3)\|U\|_2,qquad
 \kappa=(2001/6000)(9/11)-1/6.
$$
Uniform triple selection gives $\mathbb E\|U\|_2^2=(9/11)\sum_i u_i^2=(9/110)D_{12}$, from the pair inclusion probabilities $3/12,6/(12\cdot11)$ and the zero sum. The expected $(2/3)\sum_i D_i$ is at most $\sigma_d$, the square root of $(54/55)D_{12}+(2/15)R_{12}$, since $2D_i$ is an absolute disjoint difference. Since $\kappa\sqrt{66}>.862$, $[v-b]_+\le v^2/(4b)$ and the triangle inequality in $L^2$ bound the normalized expectation by
$$
 E_{12}=\frac{36.009}{\sqrt{66}}t_{12}+\sigma_d+
 \frac{((2001/6000)\sigma_S+\sqrt{15D_{12}/22})^2}{4\cdot.862\,t_{12}}.
$$
For $t\le.54$ direct contraction uses exponent $W\le.54\sqrt{45}<3.776$. For $.54\le t\le.70$, Cauchy--Schwarz and $D_{12}+R_{12}=1-t_{12}^2$ bound $E_{12}$ by $4.433t_{12}+.992\sqrt{1-t_{12}^2}+.968^2(1-t_{12}^2)/(4\cdot.862t_{12})$. It increases for $.44\le t_{12}\le.58$ by differentiation and at .58 is below 3.7.

On $.70\le t\le .86$ the twelve-vertex bound is increasing in t at fixed p. Each variance is affine separately in p and $t^2$, so its extrema occur at the corners. For $\sigma_S,\sigma_d,\sqrt{15D_{12}/22}$ respectively the lower bounds are $(.109,.462,.316)$, the upper bounds $(.308,.749,.616)$, and the absolute derivative bounds $(1.41,.96,.93)$ by differentiating the squared expressions. Thus the numerator before squaring in $E_{12}$ is at most .72 and its absolute derivative at most 1.41. The derivative of $E_{12}$ is greater than
$$
 3.65-.96-\frac{2(.72)(1.41)/.70+.72^2/.70^2}{2.84}>0.
$$
Use each radical's larger p-endpoint value at $t_0$.

For the ten-vertex rule write $(A,B,C,D)$ for the groups. Let P be the total width connecting $A\cup B$ to $C\cup D$, and put $S_1=w(A,B)$, $S_2=w(C,D)$, $X_1=w(A,C\cup D)$, and $X_2=w(C,A\cup B)$. Here $w(I,J)$ sums the edge widths joining disjoint sets. As in the four-table contraction above, match A with B and C with D. The two matrix products have log axes $(X_j,S_j,P-X_j)$. Put $v_j=X_j-.6P$, $q_j=S_j-.24P+.2v_j$. Each product has ideal exponent at most $P+(4.4q_j^2+1.65v_j^2)/P$ when P is positive. If P is zero use the exact cost bounds for scalar exterior axes.

For the quadratic estimate normalize P to one, and write the exterior axes as $x=.6+v,z'=.4-v$ and the inner axis as $y=.24-.2v+q$. The function $\Phi$ is the maximum of the linear forms with weights $p_i=\cos^2\theta_i$, $\theta_i\ge0$, $\sum\theta_i=\pi/2$. Indeed the flat branch is attained by two zero angles. In the angular branch the reciprocals of the axes are the sides of a strict triangle. Taking the doubles of the angles as its internal angles gives equality in the squared-vector estimate of Section 4.7.

Put $a=1-p_x,b=p_y,c=1-p_z$. For an angular form the excess over one equals $bq+(c-a-.2b)v-(.6a+.4c-.24b)$. Thus with $A=4.4,B=1.65$ it suffices to prove
$$
 .6a+.4c-.24b\ge b^2/(4A)+(c-a-.2b)^2/(4B)
$$
by completing squares. For $s=\sqrt a+\sqrt c>0$, let $\ell=\sqrt a/s$, $k=\ell(1-\ell)$, $u=\ell-.4$, $d=s^2$, and $w=1-b/d$. The identity $b=\sin^2(\theta_x+\theta_z)$ gives $b\ge a+c$, since $\cos(\theta_x+\theta_z)\ge0$. Also $b\le d(1-dk)$ by expanding the sine square and using $\sqrt{(1-a)(1-c)}\le1-(a+c)/2$. Hence $dk\le w\le2k$ and $d\le2$: for $k>0$ this follows from those inequalities, and for $k=0$ one of a,c is zero. The loss divided by d is $u^2+.24w$, and the two slopes divided by d are $1-w$ and $-2u+.2w$. The case $s=0$ gives zero loss and zero slopes.

Write $H=.2[-u]_++ .02k$. Then $(-2u+.2w)^2/4\le u^2+Hw$, since $w^2\le2kw$. As $.24-dH/B>0$, the desired difference divided by $d^2$ is at least
$$
 (1/d-1/B)u^2+(.24-dH/B)w/d-(1-w)^2/(4A).
$$
This expression increases in $w\le1$. Put $r=1-2k$, $x=rd\in[0,1]$, and $e=2\ell-1$. Improve the earlier sine-square bound using
$$
 \sqrt{(1-a)(1-c)}\le1-(a+c)/2-\frac{(a-c)^2}{8(1-(a+c)/2)}.
$$
This is $\sqrt{1-z}\le1-z/2$ with $z=(a-c)^2/(4(1-(a+c)/2)^2)$. It gives $w\ge xK/D$ for $D=2r^2(2-x)$ and $K=k[2r(2-x)+xe^2]$. Substitute the lower bound and multiply by $xD^2$ to obtain
$$
 P(x,\ell)=D^2u^2(r-x/B)+xDK(.24r-xH/B)-x(D-xK)^2/(4A).
$$
On each row below it is polynomial of degree at most $5$ in $x$ and $12$ in $\ell$. For the row $[l,h]$, expand $P(x,l+(h-l)y)=\sum_{i,j} a_{ij}x^iy^j$. Its coefficient on the product of Bernstein polynomials of degrees 5 and 12 with indices $e,f$ is
$$
 \sum_{i\le e, j\le f}a_{ij}\frac{\binom e i}{\binom5 i}\frac{\binom f j}{\binom{12}j}.
$$
This follows from the binomial theorem in each variable. The table gives the smallest coefficient in each row. All basis products are nonnegative on the unit square and their sum is one.

| $l$ | $h$ | Minimum coefficient |
|---:|---:|---:|
| 0 | 1/5 | 9659/15125000 |
| 1/5 | 3/10 | 1251180089/322265625000 |
| 3/10 | 2/5 | 0 |
| 2/5 | 1 | 0 |

For each triple designate one singleton and a pair. Let x,z' be their respective widths to the exterior of that triple and y the bridge to the singleton. Tiling $(3,6,2)$ of exponent 9 bounds the top merge by the maximum of $E=x+z'$, $A'=x/3+z'+y$, $B'=x+(2/3)z'+y$. The sum of the terminal products uses only the exterior axes and fits their costs. The larger ideal terminal cost is at most $P+J/P$ for each of the following quadratics J. One is $4.4(q_1^2+q_2^2)+1.65(v_1^2+v_2^2)$. Others replace $q_1^2+q_2^2$ in this expression by
$$
 (1+\eta)q_-^2+(1+1/\eta)q_+^2,\qquad q_\pm=(q_1\pm q_2)/2
$$
for any $\eta>0$, which dominates the maximum of the separate q squares by Cauchy–Schwarz. The expectation of the maximum of the terminal and triple costs is therefore bounded by
$$
 E_{10}=\mathbb E P+\min_J\mathbb E(J/P)+
 \sum_{\text{triples}}\mathbb E([E-P]_++[A'-P]_++[B'-P]_+).
$$

For each linear form C use its coefficient sum m, the centered projection norms squared D,R, and degree fourth moment bound k at unit degree norm. Its mean is $mt/\sqrt{45}$. Center its vertex sums to obtain g. Then $D=\sum g_i^2/8$, and subtract $D+m^2/45$ from the coefficient squared norm for R. Use one row for each pair of symmetric forms. To obtain k, write the degree component as $U^{\mathsf T}u$ where $\sum u_i=0$, $\sum u_i^2=b=1/8$. Its evaluation is the inner product of u with the permuted g. In terms of $g_2=\sum g_i^2,g_4=\sum g_i^4,c=\sum u_i^4$, the expansion by multiplicity types of four coordinates yields
$$
 \frac{g_4c}{10}+\frac{4g_4c+3(g_2^2-g_4)(b^2-c)}{10\cdot9}
 +\frac{6(2g_4-g_2^2)(2c-b^2)}{10\cdot9\cdot8}
 +\frac{(3g_2^2-6g_4)(3b^2-6c)}{10\cdot9\cdot8\cdot7}.
$$
Maximize this affine expression at the endpoints of $[b^2/10,b^2]$. The residual fourth-root norm is at most $z\sqrt{1-p}(R/\sqrt{35})^{1/2}$ by the pointwise and variance bounds. Add this to $z\sqrt p\,k^{1/4}$ by the fourth-root norm triangle inequality.

For centered V use $[V-b]_+\le V^2/(4b)$ for $b>0$. Write $A_0=25/\sqrt{45}$, $s_0=A_0t$ and $s_-=s_0-zA_P$, where $A_P$ is a bound on the normalized centered support of P. Expanding the reciprocal at $s_0$ and using Cauchy–Schwarz bounds $\mathbb E(J/P)$ by the minimum of $\mathbb E J/s_-$ and
$$
 \frac{\mathbb E J}{s_0}+\frac{\|J\|_{L^2}\sqrt{\operatorname{Var}P}}{s_0s_-}.
$$
The following coefficient data are obtained from the vertex-sum, norm and fourth-moment identities above. The two halves have identical corresponding data.
$$
\begin{array}{c|rrrr}
\text{form}&m&D&R&k\\\hline
P&25&0&100/9&0\\
q_1&0&9/5&147/25&99/875\\
v_1&0&15/4&9/4&145/336\\
q_-&0&9/5&33/25&99/875\\
q_+&0&0&114/25&0\\
E-P&-4&21/5&103/9&0\\
A'-P&-20/3&227/36&3613/324&0\\
B'-P&-20/3&55/9&793/81&0
\end{array}
$$

Here is a covering table for the degree fraction p. In a row with endpoints $l,u$ let $V_i$ be the larger of $D_i p/9+R_i(1-p)/35$ at the endpoints. For $a,b\ge0$ let $C(a,b)=\max_{p\in[l,u]}(\sqrt{ap}+\sqrt{b(1-p)})$, attained by clamping $a/(a+b)$ to $[l,u]$ by differentiation (zero when $a+b=0$). Set $A_i=C(D_i,R_i)$ and $B_i=C(\sqrt{k_i},R_i/\sqrt{35})$.
Use the row's quadratic coefficients $44/5,33/10$ on $q_1,v_1$ if $\eta=0$, accounting for both statistically identical halves. Otherwise use $w_-=(22/5)(1+\eta)$, $w_+=(22/5)(1+1/\eta)$, and $33/10$ on $q_-,q_+,v_1$. For $\eta=0$ write $w_-=w_+=44/5$. In all cases the quadratic itself is $J=w_-q_-^2+w_+q_+^2+(33/20)(v_1^2+v_2^2)$. The degree Gram matrix of $(q_-,q_+,v_-,v_+)$, where $v_\pm=(v_1\pm v_2)/\sqrt2$, is diagonal with entries $(9/5,0,15/4,15/4)$. The residual Gram matrix has two blocks $(q_-,v_-)$ and $(q_+,v_+)$ with respective diagonals $(33/25,9/4)$ and $(114/25,9/4)$, and off-diagonals of absolute value $3\sqrt2/5$. These are coefficient inner products with the constant and degree projections removed. Thus a pointwise bound on $J/z^2$ is $C(\Gamma_D,\Gamma_R)^2$, where $\Gamma_D=\max((9/5)w_-,99/16)$ and $\Gamma_R$ is the larger weighted block eigenvalue
$$
 \frac{a+b+\sqrt{(a-b)^2+4c}}2,\qquad
 (a,b,c)=(w R,297/80,297w/250),\quad
 (w,R)\in\{(w_-,33/25),(w_+,114/25)\}.
$$
For row coefficients $c_i$ let $J_1$ be the larger endpoint value of $\sum_i c_i(D_i p/9+R_i(1-p)/35)$ and $J_2=\min(\sqrt{J_1\min(\sum_i c_iA_i^2,C(\Gamma_D,\Gamma_R)^2)},\sum_i c_i B_i^2)$. These bound $\mathbb E J/z^2$ and $\|J\|_{L^2}/z^2$ respectively.

For the three centered top forms put $b_i=-m_i/\sqrt{45}$. The centered variable with second moment at most $z^2V_i$ has positive excess above $b_it$ bounded in expectation by
$$
 U_i(t)=\min\left\{\frac{z^2V_i}{4b_it},
 \begin{cases}
 (\sqrt{z^2V_i+b_i^2t^2}-b_it)/2,&V_i\le b_i^2,\\
 (1-t)V_i/(2b_i),&V_i>b_i^2.
 \end{cases}\right\}.
$$
The first bound is the quadratic inequality above. Cauchy--Schwarz applied to the absolute centered excess gives the square-root bound for either range. After division by $1-t$ it equals
$$
 \frac{V_i}{2(\sqrt{V_i(1-2x)+b_i^2x^2}+b_ix)},\qquad x=t/(1+t).
$$
The denominator is increasing in x when $V_i\le b_i^2$, and decreasing when $V_i>b_i^2$, by differentiation and the identity $b_i^2[V_i(1-2x)+b_i^2x^2]-(b_i^2x-V_i)^2=V_i(b_i^2-V_i)$. In the latter case take its limiting value at $t=1$, proving the second branch. Consequently $U_i(t)/(1-t)$ is nonincreasing in t. Any smaller positive $b_i$ can be used in all bounds, since the actual mean offset is then at least as large.

Set $g(t)=A_0t+K(t)$, $s_-=s_0-zA_P$, where
$$
 K(t)=\min\left(\frac{z^2J_1}{s_-},
 \frac{z^2J_1}{s_0}+\frac{z^3J_2\sqrt{V_P}}{s_0s_-}\right)
 +2\sum_{i\in\{E-P,A'-P,B'-P\}} U_i(t).
$$
Each row of the table gives integer upper bounds on $10^5g(t_0)$ and $10^5E_{12}(t_0)$, the latter uniform over the row. For reproducing the inequalities, bound square roots above or below by multiples of $10^{-10}$ using integer squaring, use a lower bound for $b_i$, and evaluate the square-root positive excess with upper radical and lower subtrahend. The largest possible $A_P$ is $10/3$; all rows have $s_->0$ at $t_0$. The min of the two positive reciprocal estimates uses both enclosing calculations. For fixed row, $K(t)/(1-t)$ decreases for $t\ge t_0$ because $(1+t)/t$ and $z/t$ decrease, $s_-$ increases, and the excess terms have the property just proved. Therefore $E_{10}\le A_0t+K(t_0)(1-t)/(1-t_0)\le3.776$: the affine expression at $t_0$ and 1 has both endpoint values at most 3.776.

| $64l$ | $64u$ | $10000t_0$ | $\eta$ | $10^5g$ | $10^5E_{12}$ |
|---:|---:|---:|---:|---:|---:|
|0|16|8534|0|375407|377573|
|16|24|8455|0|376040|377595|
|24|28|8413|0|376120|377574|
|28|32|8368|0|377479|377595|
|32|34|8346|0|377288|377584|
|34|35|8335|0|377164|377581|
|35|36|8323|1|377423|377577|
|36|37|8311|1/2|377414|377577|
|37|38|8299|1/2|377384|377580|
|38|39|8287|1/2|377351|377586|
|39|40|8275|1/2|377316|377595|
|40|41|8262|1/2|377291|377577|
|41|42|8250|1/2|377252|377591|
|42|43|8237|1/2|377222|377579|
|43|44|8225|1/2|377179|377599|
|44|45|8212|1/2|377145|377592|
|45|46|8199|1/2|377109|377589|
|46|48|8172|1/2|377592|377600|
|48|50|8145|1/2|377517|377586|
|50|52|8118|1/2|377438|377583|
|52|54|8091|1/3|377167|377590|
|54|56|8063|1/3|376749|377580|
|56|60|8003|1/3|377179|377582|
|60|64|7945|1/5|375899|377583|

Call a pair heavy when its incident width exceeds $c\|w\|_2$ for $c=3.776$. Two such 17-edge supports meet in at most 10 edges, so their indicators' sum has norm at most $\sqrt{54}<2c$, ruling out two heavy pairs. Dummy pairs have support at most nine. If no pair is heavy the preceding expectation covers the remaining costs. For the unique heavy pair, put its endpoints as the singletons of A and C. Choose which four of the eight remaining vertices lie on the A,B side to minimize P, and split into A,B,C,D as usual with those singletons. All pair merges avoid the heavy pair.

For unit w write $\mathbf1_J$ for the 17-edge heavy support indicator and $w=h\mathbf1_J/\sqrt{17}+v$ with $h>c/\sqrt{17}$ and $\|v\|_2=\sqrt{1-h^2}$. A linear form of reference value R on $\mathbf1_J$ and squared norm N costs at most
$$
 f(R,N,h)=Rh/\sqrt{17}+\sqrt{N-R^2/17}\sqrt{1-h^2}.
$$
This decreases above the heavy threshold whenever $R/\sqrt N<c$. For the mean of P over the four-of-eight choices the coefficients are 1 on the heavy edge, $1/2$ on its other incident edges, and $4/7$ on nonincident edges. So its reference value is 9, squared norm $99/7$, and its projection gives less than 3.23 by substituting $h=c/\sqrt{17}$. The minimum P is no larger.

Each triple top uses a tiling at its reference shape, a permutation of $(7,2,2)$. Its three ideal linear forms have reference value $64/7$ and squared norm at most 23, giving $f(64/7,23,c/\sqrt{17})<3.739$. Each terminal product instead uses the angular support. Order its axes by support sizes $15,10,6$, with corresponding reference values $7,2,2$. Its slope vector $p$ lies in the polytope $0\le p_i\le1$, $\sum_i p_i\le9/4$, $2p_i+2p_j+p_k\le4$ for each choice of k, and $7p_1+2p_2+2p_3\le64/7$. The sum bound is the angular rank formula at $(1,1,1)$. The paired constraints use $\sqrt{p_k}=\sin(\theta_i+\theta_j)\le\sin\theta_i+\sin\theta_j$ and Cauchy--Schwarz. The last is that formula at $(7,2,2)$. By intersecting three independent boundary planes and retaining feasible intersections, the vertices are
$$
\begin{gathered}
 (0,0,0),(0,0,1),(0,1,0),(0,1,1),(1,0,0),(1,0,1),(1,1,0),\\
 (1/2,3/4,1),(1/2,1,3/4),(3/4,1/2,1),(3/4,1,1/2),\\
 (13/14,1/2,23/28),(13/14,23/28,1/2),(1,1/7,13/14),(1,13/14,1/7).
\end{gathered}
$$
The form at $(1,1,0)$ is the chosen P. For each other vertex set $R=7p_1+2p_2+2p_3$, $N=15p_1^2+10p_2^2+6p_3^2$. Except at zero, $R/\sqrt N\le\sqrt{49/15+4/10+4/6}<c$. Substitution at $h=c/\sqrt{17}$ gives $f<3.774$ at each of the remaining vertices by direct square comparison. Thus every feasible angular linear form fits the cap by convexity of the polytope. When w is zero all axes are scalar.

Enumerate both finite partition families and choose the smallest actual exponent bound, using rational comparisons. For the ideal rank bounds use the grid and fixed tilings with extra exponent at most $10^{-6}\max(x,y,z)$, and the twelve-vertex linear estimate already includes its certificate slack. Thus the final assembly fits $3.77601\|w\|_2+O(1)$, including output and pair tables.

Store large tables in delimited tape segments and use bottom-up sequential merge sort with logarithmically many passes. Before a budget vector's child phase move heads to their segment ends, charged to the old or new segment. Completed tables stay idle and the current table is append-only. A child only appends, accesses and discards its own top segments. Thus it never scans ancestor streams. Do local joins after the child phase and discard the vector's streams. Keep polynomial-length counters and descriptions separately by depth.

### 4.6. Total clock

At an active call use $R_d=M/\sqrt{u_d}$. The child-call exponent is $(3\sqrt{\Xi}+o(1))R_d$, and the local assembly exponent $(3.77601\sqrt{\Xi}+o(1))R_d$. The product of polynomial center, sample and budget counts, coefficient-array costs, and scan factors over $O(\log\lambda)$ levels has exponent $O(\lambda(\log\lambda)^2+\log(q_*+1)\log\lambda)=o(s/\sqrt\lambda)$. The first gate computations and the exact TM2 simulation also have subleading cost. Each retained description embeds the prior ring into the current one without reevaluating other tensors.

Put $X=(6+o(1))s/\sqrt{\epsilon\lambda}$ and $\rho=.200000001$. Since the width stays fixed while each child reduces M by $\rho$, $R_d\le X\rho^d$. The sum of ancestor multiplicities plus local work is bounded by
$$
 \sqrt{\Xi}X\left(3\frac{1-\rho^d}{1-\rho}+3.77601\rho^d\right)+o(s/\sqrt\lambda).
$$
Here $3/(1-\rho)<3.77601$. A leaf adds only $H=o(s/\sqrt\lambda)$ after its multiplicities. Using $\sqrt{\Xi/\epsilon}<.584124$ from $\pi_{\mathrm c}<3.1415927$ and $\ln2>.69314718$, the active coefficient is below $6\cdot.584124\cdot3.77601<13.23395$, and the leaf coefficient is smaller. The rational bounds on pi and the logarithm follow from the alternating Machin formula and nine terms of $2\sum_{j\ge0}3^{-2j-1}/(2j+1)$. All residue moduli and queries, the change from $\lambda$ to $L(n)$ and finite lengths fit the stated coefficient 13.234 with an absolute outer constant.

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

Exact accepted Level 3 entry 24fc4739-7b64-40d2-869f-b251f6e412b5 has bound $2^{O(n/L(n)^{\gamma_3})}$ with $\gamma_3=\log_2(12/11)/2<1/2$. For an arbitrary f in the class proved here, take its fixed outer constant A so that $f(n)\le A2^{(6617/500)n/\sqrt{L(n)}}$ eventually. Since $(6617/500)L(n)^{\gamma_3-1/2}\to0$ and $\log_2(A)=o(n/L(n)^{\gamma_3})$, eventually $f(n)\le2^{n/(2L(n)^{\gamma_3})}$. This proves containment, and the single allowed prior witness $g(n)=2^{n/L(n)^{\gamma_3}}$ has $f(n)/g(n)\le2^{-n/(2L(n)^{\gamma_3})}\to0$. The claimed score is Level 4.
