# Deterministic factoring with analytic partition estimates

Let $L(n)=\log_2(n+2)$ for input bit length n. One uniform deterministic finite-alphabet Mathlib TM2 computes Nat.minFac with time $O(2^{(12187/1000)n/\sqrt{L(n)}})$, with canonical Computability.encodeNat on input and output. The outer constant is absolute.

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
 r=6,\quad\epsilon=1934263/10000000,\quad
 u_d=\lfloor\epsilon\lambda\rfloor,\quad
 \tau=16\lceil\log_2(\lambda+2)\rceil,\quad
 a=u_d+\tau,\quad B=2^a,\quad Q=r^{2u_d}.
$$
$B=O(s^{.193428})$ and $T=r^{u_d}=\Theta(s^{\epsilon\log_2 6})=O(s^{.49999974})$. Hence $Q=O(s^{.99999948})$. The bound $\log_2 6<2.58496251$ follows from the series for $\ln(3/2)$ and $\ln2$ since $6=4(3/2)$. The edge reduction $.333333335M$ gives $O(\log\lambda)$ depth. These eventual estimates justify the inductions simultaneously. Direct enumeration covers earlier lengths.

### 4.2. One-sided labeling and port packing

Put $T=r^{u_d}=\sqrt Q$ for the number of possible words. At the root assign both sides' gates across these words as evenly as possible. Each label-pair load is $N_{\xi,\eta}=3m_0 A_\xi U_\eta$ with $A_\xi=a_{\mathrm{FFT}}/T+O(1)$, $U_\eta=b'_{\mathrm{FFT}}/T+O(1)$, where $a_{\mathrm{FFT}},b'_{\mathrm{FFT}}$ denote the transform dimensions. The absolute deviations from $M/Q$ are $O(s^{.5000001}/T+s^{.0000002})$, so their L1 sum is $O(Ts^{.5000001}+Qs^{.0000002})=o(M)$, since both powers have exponent below one.

Descendant packets have maximum degree $\Delta_{\rm new}\le2B$. There are no old degrees above $O(s^{.5000001}+B)$ since none increases when retained. For a parent packet, the old word on its side determines its orientation. Each orientation has at most $2^\tau$ ports per side, so the multiplicity between any old vertex and packet is at most $m_*=2^\tau$.

Sort the old vertices in decreasing degree, pad with degree-zero vertices, and partition into batches of T. Assign the T words bijectively within each batch. The spread of the total word loads is bounded by $\Delta_{\rm old}$ for any such assignment: the sum of the degree ranges within the disjoint sorted batches is at most the largest degree. Let $v_{\xi,w}$ be the multiplicity from word $\xi$ into packet w. With independent uniform permutations in the batches, for fixed $\xi,w$ it is a sum of independent nonnegative integers bounded by $m_*$, of total mean $\deg(w)/T<1$ eventually. Put $a_*=1+1/m_*$ and $J_*=32m_*\lambda$. For $0\le Y\le m_*$ the chord bound gives $\mathbb E a_*^Y\le1+2\mathbb E Y/m_*$. Also $\ln a_*\ge1/(2m_*)$. Thus $\mathbb E a_*^{v_{\xi,w}-J_*}\le e^{2-16\lambda}$. Summing over all words and packets gives less than one eventually, since each side has polynomially many vertices, in fact at most $2M$ nonisolated packets and $T\le\sqrt{s}$.

Fix the old permutations by successively trying the unused words for each vertex and choosing the least exact conditional expectation of the above potential sum. Each pair's term is a product over independent batches of averages over allowed placements of the word. Polynomially many powers of rational $a_*$ with polynomial exponents give polynomial bit time. The potential stays below one, hence $v_{\xi,w}<J_*$ everywhere.

Now choose the other-side words by independent uniform labels in a second conditional-expectation argument. For fixed $\xi,\eta$, $N_{\xi,\eta}$ is a sum of independent weights at most $J_*$, with mean $\mu=m_\xi/T$, where $m_\xi$ is the old load. Uniformly $\mu=(1+o(1))M/Q$ since $T\Delta_{\rm old}=o(M)$ and the old spread is bounded. Set $a'=1+1/(J_*\lambda^2)$, $\vartheta=\ln a'$, $U=\lceil(1+1/\lambda)\mu\rceil$, $L'=\lfloor(1-1/\lambda)\mu\rfloor$. For $0\le Y\le J_*$, the power series gives
$$
 \mathbb E e^{\pm\vartheta Y}\le 1\pm\vartheta\mathbb E Y+\vartheta^2J_*\mathbb E Y
$$
when $\vartheta J_*\le1/2$, by bounding the quadratic remainder and using $Y^2\le J_*Y$. Hence the expectation of $(a')^{N_{\xi,\eta}-U}+(a')^{L'-N_{\xi,\eta}}$ is at most $2e^{-\vartheta\mu/(2\lambda)}$ eventually. Since $Q=O(s^{.99999948})$, $M>H$, and $J_*$ is polynomial in $\lambda$, the sum of the bound over all Q pairs is below one. Fix the new labels by minimizing its conditional expectation exactly. Each term is a product of averages over the independent remaining words, so the work and integer bit lengths are polynomial in s. The final loads lie strictly between their two thresholds and are uniformly $(1+o(1))M/Q$.

Group labels by their unordered pairs in all coordinates. For one class let K be the span of the $\pi^j$ with equal labels (among $j<u_d$), and $k_C$ its orientation count. Here $k_C=2^{u_d}/|K|$. Round its maximum orientation load to a multiple of $2^{a-u_d}$ and pad each orientation to that load $P(\gamma)$. Split each orientation into $P(\gamma)/2^{a-u_d}$ equal chunks of size $2^{a-u_d}$. Each packet takes one chunk from every orientation, giving capacity $B_C=2^{a-u_d}k_C=B/|K|$. Slots use the retained binary coordinates, omitting those of K, and every orientation uses $2^{a-u_d}$ slots. A differing bit gives which symbol is on the row side, with the opposite convention on the column side.

The root per-orientation relative error is uniformly little-o of one by the two root exponent gaps. Thus at any depth the class maximum increases total padded load by $o(M)$ and rounding by at most $2^\tau Q=o(M)$. They also bound the L1 deviation.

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

For a fixed integer log shape h with nonnegative components, Section 4.7 supplies rational bilinear certificates on axes $m^{h_i}$ with rank below $m^{\Phi(h)+\eta}$ for any fixed rational $\eta>0$. Search by enumerating dense arrays and testing the coefficient identities for matrix multiplication and the rank inequality exactly. This costs a finite absolute constant per shape. Each evaluation multiplies input linear forms and applies output linear forms; clearing all three arrays by a common denominator E gives a block formula scaled by $E^3$. Lift to the integer polynomial ring modulo the monic lift $\widehat f$, $Z^{q_*}-1$, and the same powers of every formal variable. At depth j divide the returned coordinates exactly by $E^{3j}$ and reduce modulo two. Coefficient lengths are polynomial in the ring dimension and s: fixed linear combinations multiply magnitudes by a constant per level and the monic reduction of one leaf product has polynomial bit cost.

Use sequential scans of tagged blocks in recursive index order on a fixed number of tapes. Align the parent streams to form one child at a time and combine its output before preparing the next child. The input/output area at each node is at most the corresponding power of R by flattening, so the recursion costs $q_*^{O(1)}s^{O(\log\lambda)}R^j$ including scans. To tile a product with axes A,B,C using a fixed positive log shape h, use the smallest power S of m at least $\min(A^{1/h_1},B^{1/h_2},C^{1/h_3})$. Pad incomplete tiles with zeros. The $O(ABC/S^{\sum h_i})$ triples of blocks give exponent $x+y+z-(\sum h_i-\Phi(h)-\eta)\min(x/h_1,y/h_2,z/h_3)$ for log dimensions x,y,z. Implement each tile's requests by emitting entries tagged by source, sorting and merging with the operand streams, then sorting by tile and local index. After each local product emit destination tags and sort and sum by destination. The input and output areas required by the streams are bounded by the work, including logarithmically many sequential sorting passes. In particular shape $(2,1,2)$ with $\eta=.001$ costs exponent $x+y+z-.999\min(x/2,y,z/2)$ by the rank bound $\Phi(2,1,2)=4$.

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
Use the zero first branch at zero arguments. Extend by sorting before evaluation. This gives a uniform tape algorithm for integer log dimensions $x,y,z$, with exponent at most $\Phi(x,y,z)+(10^{-6})\max(x,y,z)$ up to the coefficient-array operation and scan factors. The expression is homogeneous and 1-Lipschitz in the $\ell_1$ norm by the angular support identity below, whose coefficients lie in $[0,1]$.

With $K=2^{24}$ and $A=\max(x,y,z)>0$, take three grid integers $h_i=\lceil K x_i/A\rceil$, where $x_i$ are the three log dimensions. For each fixed shape h there is a fixed rational rank formula for block lengths $m^{h_i}$ with $R<m^{\Phi(h)+1}$, by the asymptotic rank result applied to the tensor with axes $2^{h_i}$ and then taking a sufficiently large power. Use the same finite certificate search, denominator clearing and tape recursion as above. The maximal input/output table area of the block is at most its rank by flattening, so its powers have the same rank bound times a polynomial factor. Pad to the smallest common power $j$ with $m^{Kj}\ge2^A$. The three padded dimensions dominate the desired ones and the exponent is at most $(\Phi(h)+1)A/K+O(1)\le\Phi(x,y,z)+10A/K+O(1)$. Here $10/K<10^{-6}$. All shapes and their searches are from one fixed finite grid, and the bound includes their fixed time and the tape scans. Zero axes are allowed, since a zero logarithmic dimension is an axis of length one. If A is zero use scalar multiplication.

### Selecting a matching by counting exceptional partitions

The terminal bound uses $a=.750001$. Square tiling gives $F_L=aS+(3/4)\max_i Y_i$, where $Y_i=S/3-x_i$ is the centered exterior sum at pair i. A second bound is $F_Q=aS+2D_X^2/S$, using zero at S=0. To prove it, write $p_i=\cos^2\theta_i$, $\sum\theta_i=\pi/2$, and $d_i=1-p_i$. Then $h=\sum d_i$ satisfies $h+2\sqrt{d_1d_2d_3}=1$ by the cosine identity for the complementary triangle angles. Hence $3/4\le h\le1$ by AM--GM. We claim $\sum d_i^2\le h^2/3+8h/3-2$. At $h=1$ use $\sum d_i^2\le1$ and at $h=3/4$ equality of the d's. Otherwise maximizing squared sum at the fixed sum and product has two equal d's: all are positive and the two constraint gradients are independent except when all equal. The multiplier equations $2d_i=\lambda_0+\mu_0/d_i$ give at most two distinct values. Write the single value as $v^2$, $0\le v\le1$, and the repeated one as $(1-v)/2$ by the sum/product relation. The claimed difference times six is $(1-v)(v-1/2)^2(4v+12)\ge0$. Thus with $\bar p=(\sum p_i)/3$ one has $\sum(p_i-\bar p)^2\le8(3/4-\bar p)$. Completing squares gives
$$
 \sum p_i x_i\le S\bar p+2D_X^2/S+(S/8)\sum(p_i-\bar p)^2\le(3/4)S+2D_X^2/S.
$$
Allowing the $10^{-6}S$ rank loss gives $F_Q$.

Normalize $\|w\|_2=1$, $t=W/\sqrt{15}$, $z=\sqrt{1-t^2}$. Degree and residual squared norms are $z^2p,z^2q$ with $q=1-p$. Incidence satisfies $UU^{\mathsf T}=4I+\mathbf1\mathbf1^{\mathsf T}$; the centered adjacency eigenvalues are 2 and $-2$ in dimensions five and nine. A form with projection norms squared D,R has variance $z^2(Dp/5+Rq/9)$ under uniform relabeling: the covariance is invariant on equal, adjacent and disjoint edges, and its traces on the two subspaces are D,R. D is the sum of squares of centered vertex sums divided by four. R subtracts that and the constant projection from the squared coefficient norm. The centered S indicator is residual of squared norm $12/5$. A difference of two cross widths has projection norms squared $4,4$ (eight supported coefficients and centered vertex sums $+2$ on two, $-2$ on two). Thus $\mathbb E D_X^2=z^2 V_X$, $V_X=(4/5)p+(4/9)q$, by the pair differences identity for three values.

Put $K=2.365$, $M=12/\sqrt{15}$, $s_0=Mt$, $\delta=S-s_0$. Its mean is zero, variance $v_S=4z^2q/15$ and absolute support at most $D_S=z\sqrt{12q/5}$. Write $v_X=z^2V_X$.

For a pair with exterior width $E_i$, bridge $I_i$, and exterior difference $\Delta_i$, tile at $(2,h,2)$ for rational $1\le h\le3/2$. Its ideal exponent is $4+(h-1)^2/h$, hence the discount is $2-1/h$. Put $\alpha=(1-1/h)^2$ and $\beta=(2-1/h)/4$. The ideal bound is the maximum of $E_i+\alpha I_i$ and $(1-\beta)E_i+I_i+\beta|\Delta_i|$. With degree weights u put $U_i=u_j+u_k$ for pair i and let $J_i$ denote the residual part of $I_i-(W-S)/3$. Then $Y_i=2U_i-2J_i$, $I_i=(W-S)/3+2U_i-Y_i/2$ and $\Delta_i=4(u_j-u_k)$ by summing vertex incidences. Both alternatives have the form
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
The U and J vectors sum to zero. Their expected squared norms are $z^2p/5,z^2q/9$. For U use pair inclusion probabilities $2/6,2/(6\cdot5)$ with $\sum u_j^2=z^2p/4$. For J the residual norm of each coefficient is $1/3$ squared (raw $2/3$ minus degree $1/3$, constant zero). Mixed expectation is zero by invariance and orthogonality. The signed difference obeys $\mathbb E\sum_i(\Delta_i/4)^2=3z^2p/10$. For each fixed pair index its signed mixed covariances with the other terms vanish by swapping the pair's vertices. Also $\mathbb E[\delta U_i]=\mathbb E[\delta J_i]=0$: symmetry in pair labels makes these expectations independent of i, and the corresponding vectors sum to zero.

For either row, let $b=K-cs_0-kW$. For $b>0$ the probability over matchings that some pair exceeds K is bounded by
$$
 (c\sqrt{v_S}+\sqrt{2v_C/3}+\tau\sqrt{3z^2p/10})^2/b^2,
 \qquad v_C=z^2(d^2p/5+r^2q/9).
$$
Use Minkowski, the maximum of three zero-sum coordinates bounded by $\sqrt{2/3}$ times their joint norm, and the maximum absolute difference bounded by its joint norm. The signed centered scalar for either orientation at a uniformly selected pair has variance
$$v=c^2v_S+v_C/3+\tau^2 z^2p/10.$$
Cantelli bounds its upper tail by $v/(v+b^2)$, by applying Markov to the square shifted by $v/b$. For $\tau=0$ there are 15 possible pairs, otherwise 30 possible oriented pairs. Each occurs in three of the 15 matchings, and its scalar cost depends only on the pair, the sign and the full width vector, since $E_i$ sums all edges leaving that pair. Thus the number of excluded matchings is at most three times the floor of the orientation count times the Cantelli bound. Also the number is at most the floor of 15 times the first probability bound. It is zero if
$$
 z\big(\sqrt{d^2/3+\tau^2/2}\sqrt p+(c\sqrt{12/5}+|r|/\sqrt3)\sqrt q\big)\le b .
$$
The support inequality follows by projecting the degree coefficient, with values $d\pm\tau$ on the pair, and by the residual triangle inequality. If $b\le0$ use 15.

For $F_Q$, set $Q(s)=(K-as)s/2$. If $s_0-D_S\le S\le s_0+D_S$ and $S>0$, a violation implies $D_X^2>Q(S)$. The minimum of Q over $[\max(0,s_0-D_S),s_0+D_S]$ is at an endpoint. If it is positive, a bound on the violation probability is $v_X$ divided by that minimum. A second bound when $Q(s_0)>0$ is
$$
 \frac{v_X+(a/2)v_S+|as_0-K/2|\sqrt{v_S}/2}{Q(s_0)} .
$$
Indeed expansion of Q gives the necessary inequality $D_X^2+(a/2)\delta^2+(as_0-K/2)\delta>Q(s_0)$. Replace the signed last term by its positive part. Its expectation is at most $|as_0-K/2|\sqrt{v_S}/2$ since $\delta$ has mean zero. Apply Markov.

For $F_L$, use the same pair variance argument with $c=a,k=0,d=3/2,r=-3/2,\tau=0$. The linear cost itself depends on the whole matching. Use the bound zero from support, the joint Markov bound, and three times Cantelli before flooring the number of matchings. These give the two formulas with variance $a^2v_S+3v_X/16$ and joint numerator $(a\sqrt{v_S}+(3/4)\sqrt{2v_X/3})^2$. If $h=1$ then the E cost is absorbed in $F_L$: with $m=\min x_i$, $F_L=S-(3/4)m+(a-.75)S$ and $\max E_i=S-m$. For arbitrary h use the smaller terminal failure count plus the E and H counts. For h=1 also use the linear count plus H.

If $t\le.61$, direct enumeration costs $W\le .61\sqrt{15}<K$. For the remaining domain the table gives rectangles, a rational tiling h, and integer bounds on the excluded matchings. Each row has entries $i,I,j,J,100h,N,Q_c,L_c,E_c,H_c$. Its endpoints are $t=.61+.39 i/512$, $T=.61+.39 I/512$, $p=j/512$, $P=J/512$. The last four columns bound the quadratic terminal, linear terminal, E and H counts. N is the smaller of 15 and $\min(Q_c,L_c)+E_c+H_c$, and additionally at most $L_c+H_c$ when h=1. Each N is at most 14, so at least one matching meets all the desired bounds.

To verify a row, enclose square roots at precision $10^{-9}$ outward; an upward root at a positive argument is $(1+\lfloor 10^9\sqrt x\rfloor)10^{-9}$. Use $z^2\le1-t^2$, $q\le1-p$, and maximize linear combinations of p and q at the p interval endpoints. Bound $s_0$ between $12t/\sqrt{15}_{\rm up}$ and $12T/\sqrt{15}_{\rm down}$ and W above by $T\sqrt{15}_{\rm up}$. In the arithmetic for the quadratic denominators take the smaller Q of the enclosed endpoints and bound the drift by its larger absolute endpoint value. For support of the form $A\sqrt p+B\sqrt{1-p}$ use the argmax $A^2/(A^2+B^2)$ clamped to $[p,P]$ after rounding A and B upward. All denominators with a nonpositive lower bound give the trivial count 15 for that test. Floor the individual bounds as above and include the trivial 15. The rectangle interiors are disjoint and their total integer grid area is $512^2$. The closed rectangles therefore cover the entire rectangular domain. The rows are:

```text
0 64 0 256 110 14 9 8 6 0
64 96 0 256 105 14 8 8 6 0
96 128 0 256 105 14 8 9 6 0
0 32 256 384 130 12 8 6 6 0
0 16 384 512 150 11 9 5 6 0
16 32 384 512 150 11 9 5 6 0
32 64 256 384 140 12 8 6 6 0
32 48 384 512 150 11 9 5 6 0
48 64 384 512 150 12 9 6 6 0
64 96 256 384 140 13 8 7 6 0
64 80 384 512 150 12 9 6 6 0
80 96 384 448 150 12 8 6 6 0
80 88 448 512 150 11 8 5 6 0
88 96 448 512 150 11 8 5 6 0
96 128 256 384 140 13 8 7 6 0
96 112 384 448 150 12 8 6 6 0
112 128 384 448 150 12 8 6 6 0
96 104 448 512 150 12 8 6 6 0
104 112 448 512 150 12 8 6 6 0
112 120 448 512 150 12 8 6 6 0
120 128 448 512 150 12 8 6 6 0
128 160 0 128 100 9 8 9 6 0
128 160 128 256 110 14 8 9 6 0
160 192 0 128 100 10 8 10 6 0
160 192 128 256 110 14 8 10 6 0
128 160 256 384 140 14 8 8 6 0
128 144 384 448 150 13 8 7 6 0
128 136 448 512 150 12 8 6 6 0
136 144 448 512 150 12 8 6 6 0
144 160 384 448 150 13 8 7 6 0
144 152 448 512 150 12 8 6 6 0
152 160 448 512 150 12 8 6 6 0
160 192 256 384 140 14 8 9 6 0
160 176 384 512 150 13 8 7 6 0
176 192 384 512 150 14 8 8 6 0
192 224 0 128 100 11 8 11 6 0
192 224 128 256 110 14 8 10 6 0
224 256 0 128 100 12 8 12 6 0
224 256 128 256 110 14 8 12 6 0
192 208 256 384 130 14 8 9 6 0
208 224 256 384 130 14 8 9 6 0
192 208 384 512 150 14 8 8 6 0
208 224 384 512 150 14 8 9 6 0
224 240 256 384 130 14 8 10 6 0
240 256 256 384 125 14 8 10 6 0
224 240 384 448 140 14 8 9 6 0
224 240 448 512 150 14 8 8 6 0
240 256 384 448 140 14 8 9 6 0
240 256 448 512 140 14 8 9 6 0
256 288 0 128 100 14 8 14 6 0
256 272 128 256 105 14 8 12 6 0
272 288 128 256 105 14 8 12 6 0
288 304 0 128 100 14 8 14 6 0
304 320 0 128 100 14 8 15 6 0
288 304 128 256 105 14 8 13 6 0
304 320 128 256 105 14 8 14 6 0
256 272 256 384 125 14 8 11 6 0
272 288 256 384 125 14 8 11 6 0
256 272 384 448 140 14 8 10 6 0
256 272 448 512 140 14 8 9 6 0
272 288 384 448 130 14 8 10 6 0
272 288 448 512 140 14 8 10 6 0
288 304 256 384 120 14 8 12 6 0
304 320 256 384 120 14 8 13 6 0
288 304 384 448 130 14 8 11 6 0
288 304 448 512 130 14 8 10 6 0
304 320 384 448 125 14 8 11 6 0
304 320 448 512 125 14 8 11 6 0
320 336 0 128 100 14 8 15 6 0
336 352 0 64 100 14 8 15 6 0
336 352 64 128 100 14 8 15 6 0
320 336 128 256 100 14 9 14 6 0
336 352 128 192 100 14 8 15 6 0
336 352 192 256 100 14 8 15 6 0
352 368 0 64 100 14 8 15 6 0
352 368 64 128 100 14 8 15 6 0
368 376 0 64 100 14 8 15 6 0
376 384 0 64 100 14 8 15 6 0
368 376 64 128 100 14 8 15 6 0
376 384 64 128 100 14 8 15 6 0
352 368 128 192 100 14 8 15 6 0
352 368 192 256 100 14 8 15 6 0
368 376 128 192 100 14 8 15 6 0
376 384 128 192 100 14 8 15 6 0
368 376 192 256 100 14 8 15 6 0
376 384 192 256 100 14 8 15 6 0
320 336 256 320 110 14 8 13 6 0
320 336 320 384 115 14 8 13 6 0
336 352 256 320 105 14 8 14 6 0
336 352 320 384 115 14 8 13 6 0
320 336 384 448 120 14 8 12 6 0
336 352 384 448 120 14 8 13 6 0
320 336 448 512 125 14 8 12 6 0
336 352 448 512 120 14 8 12 6 0
352 368 256 320 105 14 8 15 6 0
352 368 320 384 110 14 8 14 6 0
368 376 256 320 100 14 8 15 6 0
376 384 256 320 100 14 8 15 6 0
368 384 320 384 105 14 8 15 6 0
352 368 384 448 115 14 8 14 6 0
368 384 384 448 110 14 8 15 6 0
352 368 448 512 115 14 8 13 6 0
368 384 448 512 110 14 8 14 6 0
384 392 0 64 100 14 8 15 6 0
392 400 0 32 100 14 8 15 6 0
392 400 32 64 100 14 8 15 6 0
384 392 64 128 100 14 8 15 6 0
392 400 64 128 100 14 8 15 6 0
400 408 0 32 100 14 8 15 6 0
400 408 32 64 100 14 8 15 6 0
408 412 0 32 100 14 8 15 6 0
412 416 0 32 100 14 8 15 6 0
408 412 32 64 100 14 8 15 6 0
412 416 32 64 100 14 8 15 6 0
400 408 64 96 100 14 8 15 6 0
400 408 96 128 100 14 8 15 6 0
408 412 64 96 100 14 8 15 6 0
412 416 64 96 100 14 8 15 6 0
408 416 96 128 100 14 8 15 6 0
384 392 128 192 100 14 8 15 6 0
392 400 128 192 100 14 8 15 6 0
384 392 192 256 100 14 8 15 6 0
392 400 192 256 100 14 8 15 6 0
400 408 128 160 100 14 8 15 6 0
400 408 160 192 100 14 8 15 6 0
408 416 128 160 100 14 8 15 6 0
408 416 160 192 100 14 8 15 6 0
400 408 192 256 100 14 8 15 6 0
408 416 192 256 100 14 8 15 6 0
416 420 0 32 100 14 8 15 6 0
420 424 0 32 100 14 8 15 6 0
416 420 32 64 100 14 8 15 6 0
420 424 32 64 100 14 8 15 6 0
424 428 0 16 100 14 8 15 6 0
424 428 16 32 100 14 8 15 6 0
428 430 0 16 100 14 8 15 6 0
430 432 0 16 100 14 8 15 6 0
428 432 16 32 100 14 8 15 6 0
424 428 32 64 100 14 8 15 6 0
428 432 32 48 100 14 8 15 6 0
428 432 48 64 100 14 8 15 6 0
416 420 64 96 100 14 8 15 6 0
420 424 64 96 100 14 8 15 6 0
416 420 96 128 100 14 8 15 6 0
420 424 96 128 100 14 8 15 6 0
424 428 64 96 100 14 8 15 6 0
428 432 64 96 100 14 8 15 6 0
424 428 96 128 100 14 8 15 6 0
428 432 96 128 100 14 8 15 6 0
432 434 0 16 100 14 8 15 6 0
434 436 0 16 100 14 8 15 6 0
432 434 16 32 100 14 8 15 6 0
434 436 16 32 100 14 8 15 6 0
436 438 0 16 100 14 8 15 6 0
438 440 0 16 100 14 8 15 6 0
436 438 16 32 100 14 8 15 6 0
438 440 16 32 100 14 8 15 6 0
432 434 32 48 100 14 8 15 6 0
434 436 32 48 100 14 8 15 6 0
432 436 48 64 100 14 8 15 6 0
436 438 32 48 100 14 8 15 6 0
438 440 32 48 100 14 8 15 6 0
436 438 48 64 100 14 8 15 6 0
438 440 48 64 100 14 8 15 6 0
440 442 0 16 100 14 8 15 6 0
442 444 0 8 100 14 8 15 6 0
442 444 8 16 100 14 8 15 6 0
440 442 16 32 100 14 8 15 6 0
442 444 16 32 100 14 8 15 6 0
444 445 0 8 100 14 8 15 6 0
445 446 0 8 100 14 8 15 6 0
444 446 8 16 100 14 8 15 6 0
446 447 0 8 100 14 8 15 6 0
447 448 0 8 100 14 8 15 6 0
446 447 8 16 100 14 8 15 6 0
447 448 8 16 100 14 8 15 6 0
444 446 16 24 100 14 8 15 6 0
444 446 24 32 100 14 8 15 6 0
446 448 16 24 100 14 8 15 6 0
446 448 24 32 100 14 8 15 6 0
440 442 32 48 100 14 8 15 6 0
442 444 32 48 100 14 8 15 6 0
440 442 48 64 100 14 8 15 6 0
442 444 48 64 100 14 8 15 6 0
444 446 32 48 100 14 8 15 6 0
446 448 32 48 100 14 8 15 6 0
444 446 48 64 100 14 8 15 6 0
446 448 48 64 100 14 8 15 6 0
432 436 64 80 100 14 8 15 6 0
432 436 80 96 100 14 8 15 6 0
436 440 64 80 100 14 8 15 6 0
436 440 80 96 100 14 8 15 6 0
432 436 96 128 100 14 8 15 6 0
436 440 96 112 100 14 8 15 6 0
436 440 112 128 100 14 8 15 6 0
440 442 64 80 100 14 8 15 6 0
442 444 64 80 100 14 8 15 6 0
440 442 80 96 100 14 8 15 6 0
442 444 80 96 100 14 8 15 6 0
444 446 64 80 100 14 8 15 6 0
446 448 64 80 100 14 8 15 6 0
444 446 80 96 100 14 8 15 6 0
446 448 80 96 100 14 8 15 6 0
440 444 96 112 100 14 8 15 6 0
440 444 112 128 100 14 8 15 6 0
444 446 96 112 100 14 8 15 6 0
446 448 96 112 100 14 8 15 6 0
444 448 112 128 100 14 8 15 6 0
416 420 128 160 100 14 8 15 6 0
420 424 128 160 100 14 8 15 6 0
416 424 160 192 100 14 8 15 6 0
424 428 128 160 100 14 8 15 6 0
428 432 128 160 100 14 8 15 6 0
424 428 160 192 100 14 8 15 6 0
428 432 160 192 100 14 8 15 6 0
416 424 192 224 100 14 8 15 6 0
416 424 224 256 100 14 8 15 6 0
424 432 192 224 100 14 8 15 6 0
424 432 224 256 100 14 8 15 6 0
432 436 128 160 100 14 8 15 6 0
436 440 128 160 100 14 8 15 6 0
432 436 160 192 100 14 8 15 6 0
436 440 160 192 100 14 8 15 6 0
440 444 128 160 100 14 8 15 6 0
444 448 128 144 100 14 8 15 6 0
444 448 144 160 100 14 8 15 6 0
440 444 160 192 100 14 8 15 6 0
444 448 160 192 100 14 8 15 6 0
432 436 192 224 100 14 8 15 6 0
436 440 192 224 100 14 8 15 6 0
432 440 224 256 100 14 8 15 6 0
440 444 192 224 100 14 8 15 6 0
444 448 192 224 100 14 8 15 6 0
440 444 224 256 100 14 8 15 6 0
444 448 224 256 100 14 8 15 6 0
384 392 256 320 100 14 8 15 6 0
392 400 256 320 100 14 8 15 6 0
384 400 320 384 105 14 8 15 6 0
400 408 256 320 100 14 8 15 6 0
408 416 256 320 100 14 8 15 6 0
400 408 320 384 100 14 8 15 6 0
408 416 320 384 100 14 8 15 6 0
384 400 384 448 105 14 8 15 6 0
384 400 448 512 105 14 8 15 6 0
400 416 384 448 100 14 8 15 6 0
400 416 448 512 100 14 8 15 6 0
416 424 256 320 100 14 8 15 6 0
424 432 256 320 100 14 8 15 6 0
416 424 320 384 100 14 8 15 6 0
424 432 320 384 100 14 8 15 6 0
432 440 256 288 100 14 8 15 6 0
432 440 288 320 100 14 8 15 6 0
440 448 256 288 100 14 8 15 6 0
440 448 288 320 100 14 8 15 6 0
432 440 320 384 100 14 8 15 6 0
440 448 320 384 100 14 8 15 6 0
416 432 384 448 100 14 8 15 6 0
416 432 448 512 100 14 8 15 6 0
432 440 384 448 100 14 8 15 6 0
440 448 384 448 100 14 8 15 6 0
432 448 448 512 100 14 8 15 6 0
448 449 0 8 100 14 8 15 6 0
449 450 0 8 100 14 8 15 6 0
448 449 8 16 100 14 8 15 6 0
449 450 8 16 100 14 8 15 6 0
450 451 0 8 100 14 8 15 6 0
451 452 0 8 100 14 8 15 6 0
450 451 8 16 100 14 8 15 6 0
451 452 8 16 100 14 8 15 6 0
448 449 16 24 100 14 8 15 6 0
449 450 16 24 100 14 8 15 6 0
448 450 24 32 100 14 8 15 6 0
450 451 16 24 100 14 8 15 6 0
451 452 16 24 100 14 8 15 6 0
450 451 24 32 100 14 8 15 6 0
451 452 24 32 100 14 8 15 6 0
452 453 0 8 100 14 8 15 6 0
453 454 0 8 100 14 8 15 6 0
452 453 8 16 100 14 8 15 6 0
453 454 8 16 100 14 8 15 6 0
454 455 0 8 100 12 9 15 3 0
455 456 0 8 100 12 9 15 3 0
454 455 8 16 100 11 8 15 3 0
455 456 8 16 100 11 8 15 3 0
452 453 16 24 100 14 8 15 6 0
453 454 16 24 100 14 8 15 6 0
452 453 24 32 100 14 8 15 6 0
453 454 24 32 100 14 8 15 6 0
454 455 16 24 100 11 8 15 3 0
455 456 16 24 100 11 8 15 3 0
454 455 24 32 100 11 8 15 3 0
455 456 24 32 100 11 8 15 3 0
448 450 32 40 100 14 8 15 6 0
448 450 40 48 100 14 8 15 6 0
450 451 32 40 100 14 8 15 6 0
451 452 32 40 100 14 8 15 6 0
450 452 40 48 100 14 8 15 6 0
448 450 48 64 100 14 8 15 6 0
450 452 48 64 100 14 8 15 6 0
452 453 32 40 100 14 8 15 6 0
453 454 32 40 100 14 8 15 6 0
452 453 40 48 100 14 8 15 6 0
453 454 40 48 100 14 8 15 6 0
454 455 32 40 100 11 8 15 3 0
455 456 32 40 100 11 8 15 3 0
454 455 40 48 100 11 8 15 3 0
455 456 40 48 100 11 8 15 3 0
452 454 48 56 100 14 8 15 6 0
452 454 56 64 100 14 8 15 6 0
454 455 48 56 100 11 8 15 3 0
455 456 48 56 100 11 8 15 3 0
454 456 56 64 100 14 8 15 6 0
456 458 0 16 100 12 9 15 3 0
458 460 0 16 100 12 9 15 3 0
456 458 16 32 100 12 9 15 3 0
458 460 16 32 100 12 9 15 3 0
460 464 0 32 100 12 9 15 3 0
456 458 32 48 100 12 9 15 3 0
458 460 32 48 100 12 9 15 3 0
456 458 48 64 100 12 9 15 3 0
458 460 48 64 100 12 9 15 3 0
460 464 32 64 100 12 9 15 3 0
448 450 64 80 100 14 8 15 6 0
450 452 64 80 100 14 8 15 6 0
448 450 80 96 100 14 8 15 6 0
450 452 80 96 100 14 8 15 6 0
452 454 64 80 100 14 8 15 6 0
454 456 64 80 100 14 8 15 6 0
452 454 80 96 100 14 8 15 6 0
454 456 80 96 100 14 8 15 6 0
448 450 96 112 100 14 8 15 6 0
450 452 96 112 100 14 8 15 6 0
448 450 112 128 100 14 8 15 6 0
450 452 112 128 100 14 8 15 6 0
452 454 96 112 100 14 8 15 6 0
454 456 96 112 100 14 8 15 6 0
452 454 112 128 100 14 8 15 6 0
454 456 112 128 100 14 8 15 6 0
456 458 64 80 100 12 9 15 3 0
458 460 64 80 100 12 9 15 3 0
456 458 80 96 100 11 8 15 3 0
458 460 80 96 100 11 8 15 3 0
460 464 64 96 100 12 9 15 3 0
456 458 96 112 100 11 8 15 3 0
458 460 96 112 100 11 8 15 3 0
456 458 112 128 100 11 8 15 3 0
458 460 112 128 100 11 8 15 3 0
460 464 96 128 100 12 9 15 3 0
464 472 0 32 100 13 10 15 3 0
464 472 32 64 100 13 10 15 3 0
472 480 0 64 100 13 10 15 3 0
464 472 64 96 100 13 10 15 3 0
464 472 96 128 100 12 9 15 3 0
472 480 64 128 100 13 10 15 3 0
448 452 128 144 100 14 8 15 6 0
448 452 144 160 100 14 8 15 6 0
452 454 128 144 100 14 8 15 6 0
454 456 128 144 100 14 8 15 6 0
452 456 144 160 100 14 8 15 6 0
448 452 160 192 100 14 8 15 6 0
452 456 160 192 100 14 8 15 6 0
456 458 128 144 100 11 8 15 3 0
458 460 128 144 100 11 8 15 3 0
456 460 144 160 100 14 8 15 6 0
460 464 128 160 100 12 9 15 3 0
456 460 160 192 100 14 8 15 6 0
460 464 160 192 100 12 9 15 3 0
448 452 192 224 100 14 8 15 6 0
452 456 192 224 100 14 8 15 6 0
448 452 224 256 100 14 8 15 6 0
452 456 224 256 100 14 8 15 6 0
456 460 192 224 100 14 8 15 6 0
460 464 192 224 100 11 8 15 3 0
456 460 224 256 100 14 8 15 6 0
460 464 224 256 100 11 8 15 3 0
464 472 128 160 100 12 9 15 3 0
464 472 160 192 100 12 9 15 3 0
472 480 128 192 100 12 9 15 3 0
464 472 192 224 100 12 9 15 3 0
464 472 224 256 100 12 9 15 3 0
472 480 192 256 100 12 9 15 3 0
480 488 0 64 100 13 10 15 3 0
488 496 0 64 100 13 10 15 3 0
480 488 64 128 100 13 10 15 3 0
488 496 64 128 100 13 10 15 3 0
496 504 0 64 100 10 10 15 0 0
504 512 0 64 100 9 9 15 0 0
496 504 64 128 100 10 10 15 0 0
504 512 64 128 100 8 8 15 0 0
480 488 128 192 100 13 10 15 3 0
488 496 128 192 100 13 10 15 3 0
480 496 192 256 100 14 11 15 3 0
496 504 128 192 100 9 9 15 0 0
504 512 128 192 100 8 8 15 0 0
496 504 192 256 100 9 9 15 0 0
504 512 192 256 100 7 7 15 0 0
448 456 256 288 100 14 8 15 6 0
448 456 288 320 100 14 8 15 6 0
456 460 256 288 100 14 8 15 6 0
460 464 256 288 100 11 8 15 3 0
456 464 288 320 100 14 8 15 6 0
448 456 320 384 100 14 8 15 6 0
456 464 320 384 100 14 8 15 6 0
464 472 256 288 100 12 9 15 3 0
464 472 288 320 100 11 8 15 3 0
472 480 256 320 100 12 9 15 3 0
464 472 320 384 100 14 8 15 6 0
472 480 320 384 100 11 8 15 3 0
448 456 384 448 100 14 8 15 6 0
456 464 384 448 100 14 8 15 6 0
448 464 448 512 100 14 8 15 6 0
464 472 384 448 100 14 8 15 6 0
472 480 384 448 100 11 8 15 3 0
464 480 448 512 100 14 8 15 6 0
480 496 256 384 100 14 11 15 3 0
496 512 256 384 100 14 11 15 3 0
480 496 384 512 100 13 10 15 3 0
496 512 384 512 100 13 10 15 3 0```

Enumerate h and the 15 matchings and minimize the rational maximum of the three pair bounds and $\min(F_L,F_Q)$. The resulting assembly cost is at most $2.36501\|w\|_2+O(1)$ including rank slack $10^{-6}W$. The successful matching can use any of its pairs as C. In the direct enumeration regime form the two half tables for any such split by enumerating the local edges, with the same bound.

Store large tables in delimited tape segments and use bottom-up sequential merge sort with logarithmically many passes. Before a budget vector's child phase move heads to their segment ends, charged to the old or new segment. Completed tables stay idle and the current table is append-only. A child only appends, accesses and discards its own top segments. Thus it never scans ancestor streams. Do local joins after the child phase and discard the vector's streams. Keep polynomial-length counters and descriptions separately by depth.

### Joint evaluation of the first child table

A root packet vertex depends only on its incident markers in that packet, a local bag. Graph and ports are independent of the choices. Isolated root packets can keep their labels and contribute scalar entries. If the child has at most H edges, enumerate its internal assignments separately for each root table key.

Otherwise apply 4.1--4.5 with extra constraints on the new-side root packets. For each incident root pair e, attach weight $B_C$ at each packet of that pair at the fixed root coordinate, zero elsewhere. Its total $C_e=(2/r^2+o(1))M_0$, by 4.2. Require each coordinate and symbol of the new labels to receive at most $(1+1/\lambda)C_e/r+1$ of this weight. Under independent uniform words the mean is $C_e/r$ and every contribution is at most B. The potential with base $1+1/(B\lambda^2)$ has expectation $\exp(-\Omega(C_e/(B\lambda^3)))$. Add these $O(r^2u_d)$ potentials to the existing second-stage potential before fixing words. The sum is $o(1)$ and uses the same rational conditional products. The labeling is independent of array indices.

At a center of the joint call, a root bag goes wholly to the child group containing its root packet vertex. Those vertices are retained old vertices in the grandchildren, with their array entries specialized to the local root choices. Split each root pair budget $b_e$ into $r$ nonnegative sub-budgets according to this routing. With five root pairs, there are polynomially many splits. Count and unrank restricted subsets by suffix tables. Concatenation bijects with full root choices for that split, and ranking converts both ways.

For each split and current budget, form a grandchild table indexed by restricted root and incident current labels, evaluating entries by scalar recursion. The root generating function now uses capacity at most $(1/r+o(1))C_e$ per restricted root pair, the same root mode spacing and the same root precision. Thus the restricted root label width at any grandchild is at most $\sqrt{5/6}\sqrt\Xi R_0+o(R_0)$, by the 4.5 Cauchy--Schwarz estimate with at most five pairs and total root budget at most the root precision.

Interleave steps of full-key and two-half assembly, using the first result. In units $\sqrt\Xi X$, the restricted root widths $e_j$ satisfy $e_j^2\le(5/6)b_j/p_{t_0}+o(1)$ by the restricted count, with total root sub-budget $b_j$ in j and root precision $p_{t_0}$. Thus $\sum_j e_j^2\le5/6+o(1)$ and $E=\sum_j e_j\le\sqrt5+o(1)$. For $E\le1.57$, assembling separately for each full root key costs at most $1.57+2.36501\rho+o(1)<2.36$.

In the other regime take the pair C of largest restricted root width b among the three selected pairs. Its complement has width $a=E-b$, and $E/3\le b<1.291$ by the squared bound for two vertices. Also $a\le2E/3<1.491$. Construct the complementary table U from the other two pairs and the table C for their respective root keys. Expanding child rows only over missing local keys and sorting costs at most that half's width plus the local clock, less than 2.28. For direct enumeration use the same type of split with any pair grouping and enumerate local contributions. The common exterior width $P$ is bounded by the ordinary normalized clock $2.36501\rho+o(1)<.789$: in the triangle schedule it is an output area of its terminal multiplication. The two halves give the full output by a rectangular product on axes $(a,P,b)$.

For $E>1.57$, the endpoint values $b=E/3,1.291$ both give nonnegative axes. The function $\Phi(E-b,P,b)$ is convex in b by the angular support formula. Its bound at either endpoint with $P=.789$ increases with E by coordinatewise monotonicity. Using $E\le\sqrt5+o(1)$, the endpoint shapes fit $(1.491,.789,.746)$ and $(.946,.789,1.291)$. The ideal exponents are below $2.359$ and $2.314$ respectively by the exact formula. The rank slack fits within $2.36$. Rerank by full root keys and sum budgets before componentwise interpolation. The split is unique per key and center. Invalid padded indices are zero. Indexing, sorting and interpolation add polynomial overhead.

### 4.6. Total clock

For a call with M edges put $R=M/\sqrt{u_d}$. Child key width is $(\sqrt{5\Xi}+o(1))R$ and local assembly width $(2.36501\sqrt\Xi+o(1))R$. Each child keeps $u_d$ and at most $\rho=.333333335$ of M. Thus an ordinary scalar call has structural exponent at most $(B_0\sqrt\Xi+o(1))R+H$, $B_0=\sqrt5/(1-\rho)>2.36501$, by the ancestor geometric series plus local assembly or leaf enumeration. Across $O(\log\lambda)$ levels the polynomial centers, samples, budgets, arithmetic, coefficient arrays and scans contribute $O(\lambda(\log\lambda)^2+\log(q_*+1)\log\lambda)=o(s/\sqrt\lambda)$ uniformly. The initial gate computations and TM2 simulation are subleading.

Write $X=(6+o(1))s/\sqrt{\epsilon\lambda}$ with $R_0\le X$ and $R_1\le\rho X$. Root assembly costs exponent $(2.36501\sqrt\Xi+o(1))X$. Joint first-child assembly fits $2.36\sqrt\Xi X+o(X)$. Its grandchild computations add restricted root indices to the ordinary scalar clock, giving $(\sqrt{5/6}+\rho B_0)\sqrt\Xi X+o(X)$, below $2.04\sqrt\Xi X+o(X)$. A first child below H edges costs at most $(\sqrt{5\Xi}+o(1))X+H$. The root controls since $H=o(s/\sqrt\lambda)$. Using $6\sqrt{\Xi/\epsilon}<5.152722$ from $\pi_{\mathrm c}<3.1415927$ and $\ln2>.69314718$, the coefficient is below $5.152722\cdot2.36501<12.186240$. Query counts and replacing $\lambda$ by $L(n)$ are subleading. Thus $12.187$ absorbs all remaining and finite-length terms.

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

Exact accepted Level 4 entry 4bc002d4-e7f8-41a7-b8cf-13099bf3c717 proves $O(2^{(6173/500)n/\sqrt{L(n)}})$. For any f in the new class, fix A such that $f(n)\le A2^{(12187/1000)n/\sqrt{L(n)}}$ eventually. The coefficient gap is $159/1000>0$, which gives containment. The common allowed witness is $g(n)=2^{(6173/500)n/\sqrt{L(n)}}$. Then $f(n)/g(n)\le A2^{-(159/1000)n/\sqrt{L(n)}}\to0$. The claimed score is Level 5.
