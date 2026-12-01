# Deterministic factoring with analytic partition estimates

Let $L(n)=\log_2(n+2)$ for input bit length n. One uniform deterministic finite-alphabet Mathlib TM2 computes Nat.minFac with time $O(2^{(1543/125)n/\sqrt{L(n)}})$, with canonical Computability.encodeNat on input and output. The outer constant is absolute.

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

### Selecting the three pairs

The terminal bound uses $a=.750001$. Square tiling gives $F_L=aS+(3/4)\max_i Y_i$, where $Y_i= S/3-x_i$ is the centered exterior sum at pair i. A second bound is $F_Q=aS+2D_X^2/S$, using zero when S is zero. To prove it, write $p_i=\cos^2\theta_i$, $\sum\theta_i=\pi/2$, and $d_i=1-p_i$. Then $h=\sum d_i$ satisfies $h+2\sqrt{d_1d_2d_3}=1$ by the cosine identity for the complementary triangle angles. Hence $3/4\le h\le1$ by AM--GM. We claim $\sum d_i^2\le h^2/3+8h/3-2$. At $h=1$ use $\sum d_i^2\le1$ and at $h=3/4$ equality of the d's. Otherwise maximizing squared sum at the fixed sum and product has two equal d's: all are positive and the two constraint gradients are independent except when all equal. The multiplier equations $2d_i=\lambda_0+\mu_0/d_i$ give at most two distinct values. Write the single value as $v^2$, $0\le v\le1$, and the repeated one as $(1-v)/2$ by the sum/product relation. The claimed difference times six is $(1-v)(v-1/2)^2(4v+12)\ge0$. Thus with $\bar p=(\sum p_i)/3$ one has $\sum(p_i-\bar p)^2\le8(3/4-\bar p)$. Completing squares gives
$$
 \sum p_i x_i\le S\bar p+2D_X^2/S+(S/8)\sum(p_i-\bar p)^2\le(3/4)S+2D_X^2/S.
$$
Allowing the $10^{-6}S$ rank loss gives $F_Q$.

Normalize $\|w\|_2=1$, $t=W/\sqrt{15}$, $z=\sqrt{1-t^2}$. Degree and residual squared norms are $z^2p,z^2q$ with $q=1-p$. Incidence satisfies $UU^{\mathsf T}=4I+\mathbf1\mathbf1^{\mathsf T}$; the centered adjacency eigenvalues are 2 and $-2$ in dimensions five and nine. A form with projection norms squared D,R has variance $z^2(Dp/5+Rq/9)$ under uniform relabeling: the covariance is invariant on equal, adjacent and disjoint edges, and its traces on the two subspaces are D,R. D is the sum of squares of centered vertex sums divided by four. R subtracts that and the constant projection from the squared coefficient norm. The centered S indicator is residual of squared norm $12/5$. A difference of two cross widths has projection norms squared $4,4$ (eight supported coefficients and centered vertex sums $+2$ on two, $-2$ on two). Thus $\mathbb E D_X^2=z^2 V_X$, $V_X=(4/5)p+(4/9)q$, by the pair differences identity for three values.

Put $\mu=4/5$, $M=12/\sqrt{15}$, $A=aM$, $s_-=Mt-\sqrt{12/5}\sqrt q\,z$. For $\omega\in[0,1]$, the terminal cost is at most $F_\omega=\omega F_L+(1-\omega)F_Q$. Since the three centered Y sum to zero and their squared norm is $D_X^2$, their maximum is at most $\sqrt{2/3}D_X$. The terminal expectation for positive $s_-$ is therefore bounded by
$$
 T_\omega=A t+\omega Bz+(1-\omega)2V_X z^2/s_-,
 \qquad B=(3/4)\sqrt{2V_X/3}.
$$
Omit the reciprocal term for $\omega=1$.

For a pair with exterior width $E_i$, bridge $I_i$, and exterior difference $\Delta_i$, tile at $(2,h,2)$ for rational $1\le h\le3/2$. Its ideal exponent is $4+(h-1)^2/h$, hence the discount is $2-1/h$. Put $\alpha=(1-1/h)^2$, $\beta=(2-1/h)/4$. The pair exponent is at most
$$
 \max(E_i+\alpha I_i,(1-\beta)E_i+I_i+\beta|\Delta_i|).
$$
Indeed subtract the discount on the smallest axis divided by its reference dimension. With degree weights u put $U_i=u_j+u_k$ for pair i and let $J_i$ denote the residual part of $I_i-(W-S)/3$. Then $Y_i=E_i-2S/3=2U_i-2J_i$, $I_i=(W-S)/3+2U_i-Y_i/2$ and $\Delta_i=4(u_j-u_k)$ by summing vertex incidences. After subtracting $F_\omega$, the alternatives are bounded by
$$
 -bt+c(\mu W-S)+d U_i+r'J_i+\tau |\Delta_i|/4,
 \qquad b=(c\mu-k)\sqrt{15},
$$
with rows $(c,k,d,r',\tau)$
$$
\begin{array}{c|ccccc}
E&a-(2-\alpha)/3&\alpha/3&2+\alpha-3\omega/2&-2+\alpha+3\omega/2&0\\
H&a-(1-2\beta)/3&1/3&3-2\beta-3\omega/2&-1+2\beta+3\omega/2&4\beta .
\end{array}
$$
This discards the nonnegative quadratic terminal correction and subtracts at least $(3\omega/4)Y_i$. Both cutoffs are positive.

The U and J vectors each sum to zero and have expected squared norms $z^2p/5,z^2q/9$. For U use pair inclusion probabilities $2/6,2/(6\cdot5)$ and $\sum u_j^2=z^2p/4$. Each J coefficient has squared residual norm $1/3$ (raw norm $2/3$, degree $1/3$, constant zero), so its variance is $z^2q/27$. Mixed expectation is zero by invariance and orthogonality of the two eigenspaces. Also $\mathbb E\sum_i\Delta_i^2/16=(3/10)z^2p$ by the uniform pair law. Maximizing the excess over pairs, its part after $-bt$ has second moment at most $z^2 C_j^2$ and upper support $zD_j$, where for each row
$$
 C_j=c\sqrt{4q/15}+\sqrt{(2/3)(d^2p/5+(r')^2q/9)}+\tau\sqrt{3p/10},
 \qquad D_j=\sqrt{d^2/3+\tau^2/2}\sqrt p+(c\sqrt{12/5}+|r'|/\sqrt3)\sqrt q .
$$
The norm uses the zero-sum maximum bound and Minkowski. The degree support uses coefficients $d\pm\tau$ at the pair vertices, with squared norm after centering and dividing by four equal to $d^2/3+\tau^2/2$. Residual supports follow from the projection norms.

Define $H(v,u,b')$ to be $0$ for $u\le b'$, $v(u-b')/u^2$ for $b'<u<2b'$, and $v/(4b')$ otherwise. This bounds the expected positive excess over cutoff $b'>0$ for second moment at most v and upper support u, by maximizing $(x-b')_+/x^2$ over $x\le u$. The expected maximum of the terminal and pair costs is at most $T_\omega+\sum_{j=E,H}H(z^2C_j^2,zD_j,b_jt)$.

For $t\le.615$ direct enumeration costs $W\le.615\sqrt{15}<2.3955$. The table covers $[.615,1]\times[0,1]$. In each p interval bound $V_X$ and each radical in $C_j$ by its larger endpoint, and maximize $D_j=A_1\sqrt p+A_2\sqrt{1-p}$ by clamping $A_1^2/(A_1^2+A_2^2)$ to that interval. Enclose roots outward at $10^{-10}$, $M,b_j$ downward, and $D=\sqrt{12/5}\sqrt q$ upward. Use $s=z/t$ with outward t-endpoint bounds on s. The expression above has denominator $\sqrt{1+s^2}$ and numerator
$$
 A+\omega B s+(1-\omega)2V_X s^2/(M-Ds)+\sum_{j=E,H}H(C_j^2 s^2,D_j s,b_j).
$$
Omit the ratio when $\omega=1$. Otherwise the denominator is positive throughout the used row. Cut the s interval at $b_j/D_j,2b_j/D_j$. On each segment the hinge is zero, affine, or convex quadratic. Also $(s^2/(M-Ds))''=2M^2/(M-Ds)^3>0$. Bound the numerator by its chord $c_0+c_1s$. The divided chord is bounded at the endpoints and at $c_1/c_0$ if $c_0>0$ and this lies inside. Take the largest such bound. Each listed ceiling is $10^5$ times an upper bound. The boxes have disjoint interiors and total area $.385$, giving coverage of the closed domain from the listed integer coordinates.

Columns give endpoints of $64(t-.615)/.385$, $1024p$, then $10\omega$, $10h$, and the ceiling.

|t low|t high|p low|p high|mix|shape|ceiling|
|---:|---:|---:|---:|---:|---:|---:|
|0|16|800|832|10|11|236860|
|0|16|832|864|10|11|237205|
|0|16|864|896|10|11|237465|
|0|16|896|928|10|11|237617|
|0|16|928|960|10|11|237619|
|0|32|640|704|10|11|238648|
|0|32|704|768|10|11|239474|
|0|32|768|800|10|11|239427|
|0|32|960|992|10|12|239016|
|0|32|992|1024|10|12|237767|
|0|64|0|256|9|10|236054|
|0|64|256|512|10|12|238859|
|0|64|512|576|10|13|238619|
|0|64|576|640|10|12|239229|
|16|24|848|864|10|11|238236|
|16|24|864|880|10|11|238336|
|16|24|880|896|10|11|238413|
|16|24|896|912|10|11|238462|
|16|32|800|816|10|11|239295|
|16|32|816|832|10|11|239418|
|16|32|832|848|10|11|239523|
|16|32|912|928|10|12|239469|
|16|32|928|944|10|12|239296|
|16|32|944|960|10|12|239034|
|24|32|848|856|10|12|239419|
|24|32|856|864|10|12|239439|
|24|32|864|872|10|12|239451|
|24|32|872|880|10|12|239454|
|24|32|880|888|10|12|239448|
|24|32|888|896|10|12|239430|
|24|32|896|904|10|12|239401|
|24|32|904|912|10|12|239358|
|32|34|816|820|10|12|239420|
|32|34|820|824|10|12|239436|
|32|34|824|828|10|12|239452|
|32|34|828|832|10|12|239465|
|32|34|832|836|10|12|239477|
|32|34|836|840|10|12|239488|
|32|34|840|844|10|12|239497|
|32|34|844|848|10|12|239504|
|32|34|848|852|10|12|239509|
|32|34|852|856|10|12|239512|
|32|34|856|860|10|12|239513|
|32|34|860|864|10|12|239512|
|32|34|864|868|10|12|239508|
|32|36|776|784|10|12|239473|
|32|36|784|792|10|12|239516|
|32|36|792|796|10|12|239474|
|32|36|796|800|10|12|239492|
|32|36|800|804|10|12|239508|
|32|36|804|808|10|12|239523|
|32|36|808|812|10|12|239536|
|32|36|812|816|10|12|239548|
|32|36|868|872|10|12|239538|
|32|36|872|876|10|12|239523|
|32|36|876|880|10|12|239506|
|32|36|880|884|10|12|239487|
|32|36|884|888|10|12|239466|
|32|40|736|744|10|12|239412|
|32|40|744|752|10|12|239450|
|32|40|752|760|10|12|239486|
|32|40|760|768|10|12|239519|
|32|40|768|776|10|12|239549|
|32|40|888|896|10|12|239521|
|32|40|896|904|10|12|239468|
|32|40|904|912|10|12|239404|
|32|48|704|720|10|12|239378|
|32|48|720|736|10|12|239470|
|32|48|912|928|10|12|239489|
|32|48|928|944|10|12|239297|
|32|48|944|960|10|13|239024|
|32|64|640|672|10|12|239217|
|32|64|672|704|10|12|239449|
|32|64|960|1024|10|13|239532|
|34|35|838|840|10|12|239514|
|34|35|840|842|10|12|239516|
|34|36|816|818|10|12|239520|
|34|36|818|820|10|12|239525|
|34|36|820|822|10|12|239529|
|34|36|822|824|10|12|239533|
|34|36|824|826|10|12|239537|
|34|36|826|828|10|12|239540|
|34|36|828|830|10|12|239543|
|34|36|830|832|10|12|239545|
|34|36|832|834|10|12|239547|
|34|36|834|836|10|12|239549|
|34|36|836|838|10|12|239550|
|34|36|842|844|10|12|239550|
|34|36|844|846|10|12|239550|
|34|36|846|848|10|12|239548|
|34|36|848|850|10|12|239546|
|34|36|850|852|10|12|239544|
|34|36|852|854|10|12|239541|
|34|36|854|856|10|12|239538|
|34|36|856|858|10|12|239534|
|34|36|858|860|10|12|239530|
|34|36|860|862|10|12|239524|
|34|36|862|864|10|12|239519|
|34|36|864|866|10|12|239513|
|34|36|866|868|10|12|239507|
|35|36|838|839|10|12|239531|
|35|36|839|840|10|12|239531|
|35|36|840|841|10|12|239531|
|35|36|841|842|10|12|239531|
|36|37|812|814|10|12|239544|
|36|37|814|816|10|12|239547|
|36|37|816|817|10|12|239532|
|36|37|817|818|10|12|239533|
|36|37|818|819|10|12|239535|
|36|37|819|820|10|12|239536|
|36|37|820|821|10|12|239537|
|36|37|821|822|10|12|239538|
|36|37|822|823|10|12|239539|
|36|37|823|824|10|12|239540|
|36|37|824|825|10|12|239541|
|36|37|825|826|10|12|239542|
|36|37|826|827|10|12|239542|
|36|37|827|828|10|12|239543|
|36|37|828|829|10|12|239543|
|36|37|829|830|10|12|239543|
|36|37|830|831|10|12|239544|
|36|37|831|832|10|12|239544|
|36|37|832|833|10|12|239544|
|36|37|833|834|10|12|239543|
|36|37|834|835|10|12|239543|
|36|37|835|836|10|12|239543|
|36|37|836|837|10|12|239542|
|36|37|837|838|10|12|239542|
|36|37|838|839|10|12|239541|
|36|37|839|840|10|12|239541|
|36|37|840|841|10|12|239540|
|36|37|841|842|10|12|239539|
|36|37|842|843|10|12|239538|
|36|37|843|844|10|12|239537|
|36|37|844|845|10|12|239536|
|36|37|845|846|10|12|239535|
|36|37|846|847|10|12|239533|
|36|37|847|848|10|12|239532|
|36|38|796|798|10|12|239523|
|36|38|798|800|10|12|239527|
|36|38|800|802|10|12|239531|
|36|38|802|804|10|12|239535|
|36|38|804|806|10|12|239539|
|36|38|806|808|10|12|239542|
|36|38|808|810|10|12|239545|
|36|38|810|812|10|12|239548|
|36|38|848|850|10|12|239549|
|36|38|850|852|10|12|239546|
|36|38|852|854|10|12|239543|
|36|38|854|856|10|12|239539|
|36|38|856|858|10|12|239534|
|36|38|858|860|10|12|239530|
|36|38|860|862|10|12|239524|
|36|38|862|864|10|12|239519|
|36|40|776|780|10|12|239505|
|36|40|780|784|10|12|239517|
|36|40|784|788|10|12|239529|
|36|40|788|792|10|12|239540|
|36|40|792|796|10|12|239550|
|36|40|864|868|10|12|239550|
|36|40|868|872|10|13|239533|
|36|40|872|876|10|13|239512|
|36|40|876|880|10|13|239487|
|36|40|880|888|10|13|239533|
|37|38|812|813|10|12|239533|
|37|38|813|814|10|12|239534|
|37|38|814|815|10|12|239535|
|37|38|815|816|10|12|239536|
|37|38|816|817|10|12|239537|
|37|38|817|818|10|12|239538|
|37|38|818|819|10|12|239539|
|37|38|819|820|10|12|239540|
|37|38|820|821|10|12|239540|
|37|38|821|822|10|12|239541|
|37|38|822|823|10|12|239542|
|37|38|823|824|10|12|239542|
|37|38|824|825|10|12|239543|
|37|38|825|826|10|12|239543|
|37|38|826|827|10|12|239543|
|37|38|827|828|10|12|239544|
|37|38|828|829|10|12|239544|
|37|38|829|830|10|12|239544|
|37|38|830|831|10|12|239544|
|37|38|831|832|10|12|239544|
|37|38|832|833|10|12|239544|
|37|38|833|834|10|12|239543|
|37|38|834|835|10|12|239543|
|37|38|835|836|10|12|239543|
|37|38|836|837|10|12|239542|
|37|38|837|838|10|12|239542|
|37|38|838|839|10|12|239541|
|37|38|839|840|10|13|239540|
|37|38|840|841|10|13|239538|
|37|38|841|842|10|13|239536|
|37|38|842|843|10|13|239534|
|37|38|843|844|10|13|239531|
|37|38|844|846|10|13|239547|
|37|38|846|848|10|13|239542|
|38|40|796|798|10|12|239523|
|38|40|798|800|10|12|239528|
|38|40|800|802|10|12|239532|
|38|40|802|804|10|12|239535|
|38|40|804|806|10|12|239539|
|38|40|806|808|10|12|239542|
|38|40|808|810|10|13|239544|
|38|40|810|812|10|13|239545|
|38|40|812|814|10|13|239545|
|38|40|814|816|10|13|239545|
|38|40|816|818|10|13|239545|
|38|40|818|820|10|13|239544|
|38|40|820|822|10|13|239543|
|38|40|822|824|10|13|239541|
|38|40|824|826|10|13|239539|
|38|40|826|828|10|13|239536|
|38|40|828|830|10|13|239533|
|38|40|830|832|10|13|239530|
|38|40|832|834|10|13|239526|
|38|40|834|836|10|13|239521|
|38|40|836|838|10|13|239516|
|38|40|838|840|10|13|239511|
|38|40|840|844|10|13|239540|
|38|40|844|848|10|13|239526|
|38|40|848|852|10|13|239510|
|38|40|852|856|10|13|239492|
|38|40|856|860|10|13|239472|
|38|40|860|864|10|13|239449|
|40|48|736|752|10|13|239540|
|40|48|752|760|10|13|239460|
|40|48|760|768|10|13|239482|
|40|48|768|776|10|13|239500|
|40|48|776|784|10|13|239513|
|40|48|784|792|10|13|239521|
|40|48|792|800|10|13|239523|
|40|48|800|808|10|13|239520|
|40|48|808|816|10|13|239510|
|40|48|816|824|10|13|239494|
|40|48|824|832|10|13|239471|
|40|48|832|840|10|13|239440|
|40|48|840|848|10|13|239402|
|40|48|848|864|10|13|239479|
|40|48|864|880|10|13|239352|
|40|48|880|896|10|14|239170|
|40|48|896|912|10|14|238923|
|48|64|704|736|10|15|237997|
|48|64|736|768|9|15|237957|
|48|64|768|800|9|15|237818|
|48|64|800|832|9|15|237580|
|48|64|832|864|8|15|237547|
|48|64|864|896|8|15|237083|
|48|64|896|928|8|15|236957|
|48|64|928|960|7|15|236215|

Enumerate the finite pair partitions and select by rational cost bounds. All pair and terminal exponents fit $2.39551\|w\|_2+O(1)$ including grid slack $10^{-6}W$. The triangle contraction can assemble either selected pair as C against the other two. For direct enumeration form the two half tables by enumerating local edges in any such split with the same bound.

Store large tables in delimited tape segments and use bottom-up sequential merge sort with logarithmically many passes. Before a budget vector's child phase move heads to their segment ends, charged to the old or new segment. Completed tables stay idle and the current table is append-only. A child only appends, accesses and discards its own top segments. Thus it never scans ancestor streams. Do local joins after the child phase and discard the vector's streams. Keep polynomial-length counters and descriptions separately by depth.

### Joint evaluation of the first child table

A root packet vertex depends only on its incident markers in that packet, a local bag. Graph and ports are independent of the choices. Isolated root packets can keep their labels and contribute scalar entries. If the child has at most H edges, enumerate its internal assignments separately for each root table key.

Otherwise apply 4.1--4.5 with extra constraints on the new-side root packets. For each incident root pair e, attach weight $B_C$ at each packet of that pair at the fixed root coordinate, zero elsewhere. Its total $C_e=(2/r^2+o(1))M_0$, by 4.2. Require each coordinate and symbol of the new labels to receive at most $(1+1/\lambda)C_e/r+1$ of this weight. Under independent uniform words the mean is $C_e/r$ and every contribution is at most B. The potential with base $1+1/(B\lambda^2)$ has expectation $\exp(-\Omega(C_e/(B\lambda^3)))$. Add these $O(r^2u_d)$ potentials to the existing second-stage potential before fixing words. The sum is $o(1)$ and uses the same rational conditional products. The labeling is independent of array indices.

At a center of the joint call, a root bag goes wholly to the child group containing its root packet vertex. Those vertices are retained old vertices in the grandchildren, with their array entries specialized to the local root choices. Split each root pair budget $b_e$ into $r$ nonnegative sub-budgets according to this routing. With five root pairs, there are polynomially many splits. Count and unrank restricted subsets by suffix tables. Concatenation bijects with full root choices for that split, and ranking converts both ways.

For each split and current budget, form a grandchild table indexed by restricted root and incident current labels, evaluating entries by scalar recursion. The root generating function now uses capacity at most $(1/r+o(1))C_e$ per restricted root pair, the same root mode spacing and the same root precision. Thus the restricted root label width at any grandchild is at most $\sqrt{5/6}\sqrt\Xi R_0+o(R_0)$, by the 4.5 Cauchy--Schwarz estimate with at most five pairs and total root budget at most the root precision.

Interleave steps of full-key and two-half assembly, using the first result. In units $\sqrt\Xi X$, the restricted root widths $e_j$ satisfy $e_j^2\le(5/6)b_j/p_{t_0}+o(1)$ by the restricted count, with total root sub-budget $b_j$ in j and root precision $p_{t_0}$. Thus $\sum_j e_j^2\le5/6+o(1)$ and $E=\sum_j e_j\le\sqrt5+o(1)$. For $E\le1.595$, assembling separately for each full root key costs at most $1.595+2.39551\rho+o(1)<2.395$.

In the other regime take the pair C of largest restricted root width b among the three selected pairs. Its complement has width $a=E-b$, and $E/3\le b<1.291$ by the squared bound for two vertices. Also $a\le2E/3<1.491$. Construct the complementary table U from the other two pairs and the table C for their respective root keys. Expanding child rows only over missing local keys and sorting costs at most that half's width plus the local clock, less than 2.294. For direct enumeration use the same type of split with any pair grouping and enumerate local contributions. The common exterior width $P$ is bounded by the ordinary normalized clock $2.39551\rho+o(1)<.802$: in the triangle schedule it is an output area of its terminal multiplication. The two halves give the full output by a rectangular product on axes $(a,P,b)$.

For $1.595<E\le2.1$ put $m(E)=\min(E/3,E-1.291)$. Square tiling bounds the ideal exponent by $E+.802-.75\min(.802,m(E))$, which increases in E because m increases at slope at most 1. At 2.1 it is under 2.38. For $E>2.1$, $\Phi(E-b,P,b)$ is convex in b by the angular support formula, so bound it for $b=E/3,1.291$ and $P=.802$. At each endpoint the axes are nondecreasing in E. With $E\le\sqrt5+o(1)$ the two shapes fit $(1.491,.802,.746)$ and $(.946,.802,1.291)$, respectively. Both have $\Phi<2.37$ by the exact formula. Grid slack fits within 2.39. Rerank by full root keys and sum budgets before componentwise interpolation. The split is unique per key and center. Invalid padded indices are zero. Indexing, sorting and interpolation add polynomial overhead.

### 4.6. Total clock

For a call with M edges put $R=M/\sqrt{u_d}$. Child key width is $(\sqrt{5\Xi}+o(1))R$ and local assembly width $(2.39551\sqrt\Xi+o(1))R$. Each child keeps $u_d$ and at most $\rho=.333333335$ of M. Thus an ordinary scalar call has structural exponent at most $(B_0\sqrt\Xi+o(1))R+H$, $B_0=\sqrt5/(1-\rho)>2.39551$, by the ancestor geometric series plus local assembly or leaf enumeration. Across $O(\log\lambda)$ levels the polynomial centers, samples, budgets, arithmetic, coefficient arrays and scans contribute $O(\lambda(\log\lambda)^2+\log(q_*+1)\log\lambda)=o(s/\sqrt\lambda)$ uniformly. The initial gate computations and TM2 simulation are subleading.

Write $X=(6+o(1))s/\sqrt{\epsilon\lambda}$ with $R_0\le X$ and $R_1\le\rho X$. Root assembly costs exponent $(2.39551\sqrt\Xi+o(1))X$. Joint first-child assembly fits $2.395\sqrt\Xi X+o(X)$. Its grandchild computations add restricted root indices to the ordinary scalar clock, giving $(\sqrt{5/6}+\rho B_0)\sqrt\Xi X+o(X)$, below $2.04\sqrt\Xi X+o(X)$. A first child below H edges costs at most $(\sqrt{5\Xi}+o(1))X+H$. The root controls since $H=o(s/\sqrt\lambda)$. Using $6\sqrt{\Xi/\epsilon}<5.152722$ from $\pi_{\mathrm c}<3.1415927$ and $\ln2>.69314718$, the coefficient is below $5.152722\cdot2.39551<12.343398$. Query counts and replacing $\lambda$ by $L(n)$ are subleading. Thus $12.344$ absorbs all remaining and finite-length terms.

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

Exact accepted Level 4 entry 4bc002d4-e7f8-41a7-b8cf-13099bf3c717 proves $O(2^{(6173/500)n/\sqrt{L(n)}})$. Write $f(n)\le A2^{(1543/125)n/\sqrt{L(n)}}$ eventually for any function in the new class and its fixed constant A. The new constant $12.344$ is below the old $12.346$ by $1/500>0$, so containment holds. The common admissible old witness is $g(n)=2^{(6173/500)n/\sqrt{L(n)}}$. Then $f(n)/g(n)\le A2^{-(1/500)n/\sqrt{L(n)}}\to0$. The claimed score is Level 5.
