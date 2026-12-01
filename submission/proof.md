# Deterministic factoring with analytic partition estimates

Let $L(n)=\log_2(n+2)$ for input bit length n. One uniform deterministic finite-alphabet Mathlib TM2 computes Nat.minFac with time $O(2^{(5993/500)n/\sqrt{L(n)}})$, with canonical Computability.encodeNat on input and output. The outer constant is absolute.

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

Put $K=2.326$, $M=12/\sqrt{15}$, $s_0=Mt$, $\delta=S-s_0$. Its mean is zero, variance $v_S=4z^2q/15$ and absolute support at most $D_S=z\sqrt{12q/5}$. Write $v_X=z^2V_X$.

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
 z\big(\sqrt{d^2/3+\tau^2/2}\sqrt p+\sqrt{(12/5)c^2+r^2/3}\sqrt q\big)\le b .
$$
The support inequality follows by projecting the degree coefficient, with values $d\pm\tau$ on the pair, and by residual orthogonality. The coefficient of $\delta$ is invariant under permutations of the three pairs. Its inner products with the three $J_i$ coefficients are equal by relabeling and sum to zero, so each is zero. If $b\le0$ use 15.

For $F_Q$, set $Q(s)=(K-as)s/2$. If $s_0-D_S\le S\le s_0+D_S$ and $S>0$, a violation implies $D_X^2>Q(S)$. The minimum of Q over $[\max(0,s_0-D_S),s_0+D_S]$ is at an endpoint. If it is positive, a bound on the violation probability is $v_X$ divided by that minimum. For a second bound let $A$ be the matchings violating $F_Q$ and write $u=\Pr(A)$, $\gamma=|as_0-K/2|$. For $0<u<1$ put $m=|\mathbb E[\delta{\bf1}_A]|$. Centering the indicator gives $m\le\sqrt{v_Su(1-u)}$. Cauchy--Schwarz on the complementary event gives $\mathbb E[\delta^2{\bf1}_A]\le v_S-m^2/(1-u)$. Summing the expanded cutoff inequality over A yields the necessary strict bound
$$
 uQ(s_0)<v_X+\max_{0\le m\le\sqrt{v_Su(1-u)}}
\{(a/2)(v_S-m^2/(1-u))+\gamma m\}.
$$
At the endpoint $m^2=v_Su(1-u)$, so $v_S-m^2/(1-u)=(1-u)v_S$. The maximum is $(a/2)(1-u)v_S+\gamma\sqrt{v_Su(1-u)}$ if $\gamma^2(1-u)\ge a^2v_Su$, and $(a/2)v_S+\gamma^2(1-u)/(2a)$ otherwise. At $u=1$ take $(a/2)v_S$. The maximum divided by u, plus $v_X/u$, is decreasing on both branches and continuous at their junction. Therefore testing this necessary inequality at $u=j/15$ bounds the number by $j-1$ when the test fails. Bound $v_X,v_S,\gamma$ upward and $Q(s_0)$ downward, since the maximum expression before division is monotone in the three positive arguments. The radical in the first branch can be tested exactly by squaring the nonnegative remaining difference after subtracting $v_X+(a/2)(1-u)v_S$. Take the smaller of this count and the endpoint test count.

For $F_L$, use the same pair variance argument with $c=a,k=0,d=3/2,r=-3/2,\tau=0$. The linear cost itself depends on the whole matching. Use the bound zero from support, the joint Markov bound, and three times Cantelli before flooring the number of matchings. These give the two formulas with variance $a^2v_S+3v_X/16$ and joint numerator $(a\sqrt{v_S}+(3/4)\sqrt{2v_X/3})^2$. With $h=1$ the E cost equals $E_i=S-x_i$, an output area bounded by the sum of the two largest triangle axes. The formula for $\Phi$ gives $\max_i E_i\le\Phi(x)\le\min(F_L,F_Q)$. The E test can therefore be omitted for this h. Otherwise combine the lesser terminal failure count with the E and H counts.

For $t\le.600$, $W\le.600\sqrt{15}<K$. Use any three pairs and ordinary direct index enumeration within their pair and triangle products. Their ideal clock is at most W. The remaining domain is covered by the listed closed rectangles. Each row is $i,k,j,l,100(h-1)$. Its endpoints are $t=.600+.400i/512$, $T=.600+.400(i+2^k)/512$, $p=j/128$, $P=(j+2^l)/128$. Compute the counts for $F_Q,F_L,H$, and also E for $h>1$, using these enclosures. The terminal minimum plus the other counts is at most 14 on each row.

Enclose square roots outward at precision $10^{-9}$. At positive x use $(\lfloor10^9\sqrt x\rfloor+1)10^{-9}$ for the upper root, and use zero at zero. Bound $z^2$ above by $1-t^2$, q by $1-p$, and linear combinations of p and q by their endpoint maxima. Use $s_0$ enclosed between $12t/\sqrt{15}_{\rm up}$ and $12T/\sqrt{15}_{\rm down}$, and W at most $T\sqrt{15}_{\rm up}$. In the quadratic tests minimize Q at the enclosed endpoints and maximize the absolute drift there. For upper support $A\sqrt p+B\sqrt{1-p}$ maximize with the upward A and B, clamping $A^2/(A^2+B^2)$ to [p,P], then round the two roots up. Nonpositive cutoff lower bounds give the trivial count 15 for the corresponding test. Floor the individual probability bounds at the stated ensemble size, then apply the union factors. The interiors are disjoint and the total integer rectangle area is $512\cdot128$, certifying full coverage.

```text
0 6 0 6 0
64 5 0 6 0
96 5 0 6 0
0 6 64 5 40
64 6 64 5 50
0 5 96 5 90
32 5 96 5 100
64 4 96 5 75
80 4 96 5 80
96 4 96 5 80
112 4 96 4 52
112 4 112 4 80
128 5 0 6 0
160 5 0 5 0
160 5 32 5 5
128 4 64 5 30
144 4 64 5 30
128 4 96 4 52
128 3 112 4 70
136 3 112 4 70
144 4 96 4 52
144 3 112 4 65
152 3 112 4 65
160 4 64 5 30
176 4 64 5 30
160 4 96 4 52
160 3 112 4 65
168 3 112 3 58
168 3 120 3 65
176 4 96 4 52
176 3 112 3 58
176 3 120 3 65
184 3 112 3 56
184 2 120 3 56
188 2 120 3 56
192 5 0 5 0
192 5 32 5 5
224 5 0 5 0
224 4 32 5 0
240 4 32 5 0
192 4 64 5 30
208 4 64 4 15
208 4 80 4 30
192 4 96 4 50
192 3 112 3 56
192 2 120 3 56
196 2 120 3 56
200 3 112 3 54
200 2 120 3 54
204 2 120 3 54
208 3 96 4 42
216 3 96 4 42
208 3 112 3 52
208 2 120 3 54
212 2 120 3 52
216 2 112 3 48
220 2 112 3 48
216 2 120 3 52
220 2 120 3 50
224 4 64 4 15
224 4 80 4 30
240 4 64 4 15
240 4 80 4 30
224 3 96 4 42
232 3 96 4 40
224 2 112 3 46
228 2 112 3 46
224 2 120 2 50
224 2 124 2 50
228 2 120 2 48
228 2 124 2 50
232 2 112 3 46
236 2 112 3 44
232 2 120 2 48
232 2 124 2 48
236 2 120 2 48
236 1 124 2 46
238 1 124 2 46
240 3 96 4 38
248 3 96 3 30
248 3 104 3 38
240 2 112 3 44
244 2 112 3 44
240 2 120 2 46
240 2 124 2 46
244 2 120 2 46
244 1 124 2 44
246 1 124 2 44
248 2 112 3 42
252 2 112 2 38
252 2 116 2 42
248 2 120 2 44
248 1 124 2 44
250 1 124 2 42
252 1 120 2 42
254 1 120 2 42
252 1 124 2 42
254 1 124 2 42
256 5 0 5 0
256 4 32 5 0
272 4 32 5 0
288 5 0 5 0
288 4 32 5 0
304 4 32 5 0
256 4 64 4 10
256 3 80 4 25
264 3 80 4 20
272 4 64 4 10
272 3 80 4 20
280 3 80 4 20
256 3 96 3 30
256 3 104 3 36
264 3 96 3 30
264 2 104 3 33
268 2 104 3 33
256 2 112 3 40
260 2 112 2 36
260 2 116 2 40
256 2 120 2 42
256 1 124 2 42
258 1 124 2 40
260 1 120 2 40
262 1 120 2 40
260 1 124 2 40
262 1 124 2 40
264 2 112 2 36
264 2 116 2 38
268 2 112 2 36
268 2 116 2 38
264 1 120 2 40
266 1 120 2 38
264 1 124 2 40
266 1 124 2 38
268 1 120 2 38
270 1 120 2 38
268 1 124 2 38
270 1 124 2 38
272 3 96 3 30
272 2 104 3 33
276 2 104 3 30
280 3 96 3 25
280 2 104 3 30
284 2 104 3 30
272 2 112 2 36
272 1 116 2 36
274 1 116 2 36
276 2 112 2 33
276 2 116 2 36
272 1 120 2 38
274 1 120 2 36
272 1 124 1 38
272 1 126 1 36
274 1 124 2 36
276 1 120 2 36
278 1 120 2 36
276 1 124 2 36
278 1 124 2 36
280 2 112 2 33
280 1 116 2 36
282 1 116 2 33
284 2 112 2 33
284 1 116 2 33
286 1 116 2 33
280 1 120 2 36
282 1 120 1 36
282 1 122 1 36
280 1 124 1 36
280 1 126 1 36
282 1 124 1 36
282 1 126 1 36
284 1 120 1 33
284 1 122 1 36
286 1 120 2 33
284 1 124 1 36
284 1 126 1 33
286 1 124 2 33
288 3 64 4 10
296 3 64 4 10
288 3 80 3 15
288 3 88 3 20
296 3 80 3 15
296 3 88 3 20
304 3 64 4 5
312 3 64 4 5
304 3 80 3 10
312 3 80 3 10
304 3 88 3 15
312 3 88 3 15
288 3 96 3 25
288 2 104 3 30
292 2 104 2 25
292 2 108 2 30
296 2 96 3 25
300 2 96 3 20
296 2 104 2 25
296 2 108 2 30
300 2 104 3 25
288 2 112 2 30
288 1 116 2 33
290 1 116 2 33
292 2 112 2 30
292 1 116 2 33
294 1 116 2 30
288 1 120 2 33
290 1 120 2 33
288 1 124 2 33
290 1 124 1 33
290 1 126 1 33
292 1 120 1 33
292 1 122 1 33
294 1 120 1 33
294 1 122 1 33
292 1 124 1 33
292 1 126 1 33
294 1 124 1 33
294 0 126 1 30
295 0 126 1 30
296 2 112 2 30
296 1 116 2 30
298 1 116 2 30
300 1 112 2 30
302 1 112 2 30
300 1 116 2 30
302 1 116 2 30
296 1 120 1 30
296 0 122 1 30
297 0 122 1 30
298 1 120 2 30
296 0 124 1 30
297 0 124 1 30
296 1 126 1 30
298 1 124 2 30
300 1 120 2 30
302 1 120 1 30
302 1 122 1 30
300 1 124 1 30
300 1 126 1 30
302 1 124 1 30
302 1 126 1 30
304 2 96 3 20
308 2 96 3 20
312 2 96 3 20
316 2 96 3 20
304 2 104 3 25
308 2 104 2 25
308 2 108 2 25
312 2 104 2 20
312 2 108 2 25
316 2 104 2 20
316 2 108 2 25
304 1 112 2 30
306 1 112 2 25
304 1 116 2 30
306 1 116 1 30
306 1 118 1 30
308 1 112 2 25
310 1 112 2 25
308 1 116 1 30
308 1 118 1 30
310 1 116 1 25
310 0 118 1 30
311 0 118 1 25
312 2 112 2 25
312 1 116 1 25
312 0 118 1 25
313 0 118 1 25
314 1 116 2 25
316 1 112 2 25
318 1 112 2 25
316 1 116 2 25
318 1 116 2 25
304 1 120 1 30
304 1 122 1 30
306 1 120 1 30
306 1 122 1 30
304 1 124 1 30
304 1 126 1 30
306 0 124 1 30
307 0 124 1 30
306 0 126 1 30
307 0 126 1 30
308 1 120 1 30
308 0 122 1 30
309 0 122 1 30
310 0 120 1 30
311 0 120 1 30
310 0 122 1 30
311 0 122 1 30
308 0 124 1 30
309 0 124 1 30
308 0 126 1 30
309 0 126 1 30
310 0 124 1 30
311 0 124 0 30
311 0 125 0 30
310 0 126 0 30
310 0 127 0 25
311 0 126 1 25
312 0 120 1 30
313 0 120 1 25
312 0 122 0 30
312 0 123 0 30
313 0 122 0 30
313 0 123 0 30
314 0 120 1 25
315 0 120 1 25
314 0 122 1 25
315 0 122 1 25
312 0 124 0 30
312 0 125 0 30
313 0 124 0 30
313 0 125 0 25
312 0 126 1 25
313 0 126 1 25
314 0 124 1 25
315 0 124 1 25
314 1 126 1 25
316 1 120 2 25
318 1 120 2 25
316 1 124 2 25
318 1 124 2 25
320 5 0 6 0
352 5 0 6 0
320 3 64 3 0
320 3 72 3 5
328 3 64 3 0
328 3 72 3 5
320 3 80 3 10
320 2 88 3 15
324 2 88 3 15
328 3 80 3 10
328 2 88 3 10
332 2 88 3 10
336 3 64 3 0
336 3 72 3 5
344 3 64 3 0
344 2 72 3 0
348 2 72 3 0
336 2 80 3 5
340 2 80 3 5
336 2 88 3 10
340 2 88 3 10
344 2 80 3 5
348 2 80 3 5
344 2 88 3 10
348 2 88 3 10
320 2 96 3 20
324 2 96 3 20
320 2 104 2 20
320 1 108 2 20
322 1 108 2 20
324 2 104 2 20
324 2 108 2 20
328 2 96 3 15
332 2 96 3 15
328 2 104 2 20
328 2 108 2 20
332 2 104 2 20
332 2 108 2 20
320 1 112 2 25
322 1 112 2 25
320 1 116 2 25
322 1 116 2 25
324 1 112 2 25
326 1 112 2 25
324 1 116 1 25
324 1 118 1 25
326 1 116 1 25
326 1 118 1 25
320 1 120 2 25
322 1 120 1 25
322 1 122 1 25
320 1 124 1 25
320 1 126 1 25
322 1 124 1 25
322 1 126 1 25
324 1 120 1 25
324 1 122 1 25
326 1 120 1 25
326 1 122 1 25
324 1 124 1 25
324 1 126 1 25
326 1 124 1 25
326 0 126 1 25
327 0 126 1 25
328 1 112 2 20
330 1 112 2 20
328 1 116 1 25
328 1 118 1 25
330 1 116 1 20
330 1 118 1 25
332 2 112 2 20
332 1 116 2 20
334 1 116 2 20
328 1 120 1 25
328 0 122 1 25
329 0 122 1 25
330 0 120 1 25
331 0 120 1 25
330 0 122 1 25
331 0 122 1 25
328 0 124 1 25
329 0 124 1 25
328 0 126 1 25
329 0 126 1 25
330 0 124 1 25
331 0 124 1 25
330 0 126 1 20
331 0 126 1 20
332 0 120 1 20
333 0 120 1 20
332 0 122 1 20
333 0 122 1 20
334 1 120 2 20
332 0 124 1 20
333 0 124 1 20
332 1 126 1 20
334 1 124 2 20
336 2 96 3 15
340 2 96 3 15
336 2 104 2 15
336 2 108 2 20
340 2 104 2 15
340 1 108 2 15
342 1 108 2 15
344 2 96 3 15
348 2 96 2 10
348 2 100 2 15
344 2 104 2 15
344 2 108 2 15
348 2 104 2 15
348 2 108 2 15
336 1 112 2 20
338 1 112 2 20
336 1 116 2 20
338 1 116 2 20
340 1 112 2 20
342 1 112 2 20
340 1 116 2 20
342 1 116 2 20
336 1 120 2 20
338 1 120 2 20
336 1 124 2 20
338 1 124 2 20
340 1 120 2 20
342 1 120 2 20
340 1 124 2 20
342 1 124 2 20
344 1 112 2 20
346 1 112 2 20
344 1 116 2 20
346 1 116 2 20
348 1 112 2 15
350 1 112 2 15
348 1 116 2 20
350 1 116 2 15
344 1 120 2 20
346 1 120 2 20
344 1 124 2 20
346 1 124 1 20
346 1 126 1 20
348 1 120 1 20
348 1 122 1 20
350 1 120 1 20
350 1 122 1 20
348 1 124 1 20
348 1 126 1 20
350 1 124 1 20
350 1 126 1 15
352 3 64 4 0
360 3 64 4 0
352 2 80 3 5
356 2 80 3 5
352 2 88 3 10
356 2 88 3 10
360 2 80 3 5
364 2 80 2 0
364 2 84 2 5
360 2 88 3 5
364 2 88 3 5
368 4 64 4 0
368 2 80 3 0
372 2 80 3 0
368 2 88 2 5
368 2 92 2 5
372 2 88 2 5
372 2 92 2 5
376 3 80 3 0
376 2 88 2 0
376 2 92 2 5
380 2 88 2 0
380 1 92 2 0
382 1 92 2 0
352 2 96 3 10
356 2 96 3 10
352 2 104 2 15
352 2 108 2 15
356 2 104 2 15
356 2 108 2 15
360 2 96 3 10
364 2 96 3 10
360 2 104 2 10
360 2 108 2 15
364 2 104 3 10
352 2 112 2 15
352 1 116 2 15
354 1 116 2 15
356 2 112 2 15
356 2 116 2 15
352 1 120 2 15
354 1 120 2 15
352 1 124 2 15
354 1 124 2 15
356 2 120 2 15
356 2 124 2 15
360 2 112 2 15
360 2 116 2 15
364 2 112 2 15
364 1 116 2 15
366 1 116 2 15
360 2 120 2 15
360 1 124 2 15
362 1 124 2 15
364 1 120 2 15
366 1 120 2 15
364 1 124 2 15
366 1 124 2 15
368 2 96 3 10
372 2 96 3 10
368 2 104 3 10
372 2 104 3 10
376 2 96 2 5
376 2 100 2 5
380 2 96 2 5
380 2 100 2 5
376 2 104 3 10
380 2 104 3 10
368 2 112 2 10
368 1 116 2 10
370 1 116 2 10
372 2 112 3 10
368 1 120 2 15
370 1 120 2 10
368 1 124 2 10
370 1 124 2 10
372 2 120 2 10
372 2 124 2 10
376 2 112 3 10
380 2 112 3 10
376 2 120 3 10
380 2 120 3 10
384 5 0 6 0
416 5 0 6 0
384 4 64 4 0
384 3 80 3 0
384 2 88 3 0
388 2 88 3 0
392 3 80 4 0
400 4 64 5 0
416 5 64 5 0
384 2 96 2 5
384 2 100 2 5
388 2 96 2 0
388 2 100 2 5
384 2 104 3 5
388 2 104 3 5
392 2 96 2 0
392 1 100 2 0
394 1 100 2 0
396 2 96 3 0
392 2 104 2 5
392 2 108 2 5
396 2 104 2 5
396 2 108 2 5
384 2 112 3 10
388 2 112 3 5
384 2 120 3 10
388 2 120 3 5
392 2 112 3 5
396 2 112 3 5
392 2 120 3 5
396 2 120 3 5
400 3 96 3 0
400 2 104 3 0
404 2 104 3 0
408 3 96 4 0
400 2 112 3 5
404 2 112 3 0
400 2 120 3 5
404 2 120 3 0
408 3 112 4 0
416 4 96 5 0
432 4 96 5 0
448 5 0 6 0
480 4 0 5 0
496 3 0 4 0
504 2 0 3 0
508 1 0 2 0
510 1 0 2 0
508 1 4 2 0
510 1 4 2 0
504 2 8 3 0
508 1 8 2 0
510 1 8 2 0
508 1 12 2 0
510 1 12 2 0
496 3 16 4 0
504 2 16 3 0
508 1 16 2 0
510 1 16 2 0
508 1 20 2 0
510 1 20 2 0
504 2 24 3 0
508 1 24 2 0
510 1 24 2 0
508 1 28 2 0
510 1 28 2 0
480 4 32 5 0
496 3 32 4 0
504 2 32 3 0
508 1 32 2 0
510 1 32 2 0
508 1 36 2 0
510 1 36 2 0
504 2 40 3 0
508 1 40 2 0
510 1 40 2 0
508 1 44 2 0
510 1 44 2 0
496 3 48 4 0
504 2 48 3 0
508 1 48 2 0
510 1 48 2 0
508 1 52 2 0
510 1 52 2 0
504 2 56 3 0
508 1 56 2 0
510 1 56 2 0
508 1 60 2 0
510 1 60 2 0
448 5 64 6 0
480 4 64 5 0
496 3 64 4 0
504 2 64 3 0
508 1 64 2 0
510 1 64 2 0
508 1 68 2 0
510 1 68 2 0
504 2 72 3 0
508 1 72 2 0
510 1 72 2 0
508 1 76 2 0
510 1 76 2 0
496 3 80 4 0
504 2 80 3 0
508 1 80 2 0
510 1 80 2 0
508 1 84 2 0
510 1 84 2 0
504 2 88 3 0
508 1 88 2 0
510 1 88 2 0
508 1 92 2 0
510 1 92 2 0
480 4 96 5 0
496 3 96 4 0
504 2 96 3 0
508 1 96 2 0
510 1 96 2 0
508 1 100 2 0
510 1 100 2 0
504 2 104 3 0
508 1 104 2 0
510 1 104 2 0
508 1 108 2 0
510 1 108 2 0
496 3 112 4 0
504 2 112 3 0
508 1 112 2 0
510 1 112 2 0
508 1 116 2 0
510 1 116 2 0
504 2 120 3 0
508 1 120 2 0
510 1 120 2 0
508 1 124 2 0
510 1 124 2 0
```

Use direct index enumeration if $W^2\le K^2\|w\|_2^2$. Otherwise try the finitely many listed h values and the 15 matchings, and minimize the rational maximum of the three pair bounds and $\min(F_L,F_Q)$. The resulting assembly cost is at most $2.32601\|w\|_2+O(1)$ including rank slack $10^{-6}W$. The successful matching can use any of its pairs as C.

Store large tables in delimited tape segments and use bottom-up sequential merge sort with logarithmically many passes. Before a budget vector's child phase move heads to their segment ends, charged to the old or new segment. Completed tables stay idle and the current table is append-only. A child only appends, accesses and discards its own top segments. Thus it never scans ancestor streams. Do local joins after the child phase and discard the vector's streams. Keep polynomial-length counters and descriptions separately by depth.

### Joint evaluation of the first child table

A root packet vertex depends only on its incident markers in that packet, a local bag. Graph and ports are independent of the choices. Isolated root packets can keep their labels and contribute scalar entries. If the child has at most H edges, enumerate its internal assignments separately for each root table key.

Otherwise apply 4.1--4.5 with extra constraints on the new-side root packets. For each incident root pair e, attach weight $B_C$ at each packet of that pair at the fixed root coordinate, zero elsewhere. Its total $C_e=(2/r^2+o(1))M_0$, by 4.2. Require each coordinate and symbol of the new labels to receive at most $(1+1/\lambda)C_e/r+1$ of this weight. Under independent uniform words the mean is $C_e/r$ and every contribution is at most B. The potential with base $1+1/(B\lambda^2)$ has expectation $\exp(-\Omega(C_e/(B\lambda^3)))$. Add these $O(r^2u_d)$ potentials to the existing second-stage potential before fixing words. The sum is $o(1)$ and uses the same rational conditional products. The labeling is independent of array indices.

At a center of the joint call, a root bag goes wholly to the child group containing its root packet vertex. Those vertices are retained old vertices in the grandchildren, with their array entries specialized to the local root choices. Split each root pair budget $b_e$ into $r$ nonnegative sub-budgets according to this routing. With five root pairs, there are polynomially many splits. Count and unrank restricted subsets by suffix tables. Concatenation bijects with full root choices for that split, and ranking converts both ways.

For each split and current budget, form a grandchild table indexed by restricted root and incident current labels, evaluating entries by scalar recursion. The root generating function now uses capacity at most $(1/r+o(1))C_e$ per restricted root pair, the same root mode spacing and the same root precision. Thus the restricted root label width at any grandchild is at most $\sqrt{5/6}\sqrt\Xi R_0+o(R_0)$, by the 4.5 Cauchy--Schwarz estimate with at most five pairs and total root budget at most the root precision.

Interleave three schedules, using the first result. In units $\sqrt\Xi X$, the restricted root widths $e_j$ satisfy $e_j^2\le(5/6)b_j/p_{t_0}+o(1)$ by the restricted count, with total root sub-budget $b_j$ in j and root precision $p_{t_0}$. Thus $\sum_j e_j^2\le5/6+o(1)$ and $E=\sum_j e_j\le\sqrt5+o(1)$. All displayed clock bounds have slack to absorb the uniform $o(1)$ corrections. The full-key schedule costs at most $1.52+2.32601\rho+o(1)<2.30$ when $E\le1.52$.

For $1.52<E\le2.175$ choose C to have the largest combined restricted root width b among the three pairs. Then $E/3\le b\le1.291$ and its complement has width $a=E-b\le1.45$. Prepare U and C, repeating the local clock over each half's own root choices, at a cost below $1.45+.779=2.229$ in normalized units. The two halves combine at exponent $\Phi(E-b,P,b)$ with $P<.779$ the exterior width of C, since it is an output area of the triangle product. The function is convex in b and monotone in all its individual axes. Check b at $E/3,1.291$ and then take $E=2.175$ in both formulas. The ideal rank exponents at shapes $(1.45,.779,.725)$ and $(.884,.779,1.291)$ are below $2.302$.

For the third schedule write $b_i$ for the root widths of the three pairs and $P_i=S-x_i$ for their output widths, all in the same normalized units. The last schedule chooses C minimizing $P_i-\frac25(b_i-E/3)$, by direct rational comparisons. Since $\sum_i b_i=E$, the chosen C satisfies $P\le\frac23 S+\frac25(b-E/3)$. The angular support bound gives $\Phi(x)\ge(3/4)S$ by the equal-angle triple. Hence $(2/3)S\le(8/9)2.32601\rho+o(1)<.692$, so $P\le.692+\frac25(b-E/3)$ in the range under consideration. Put $h=b-E/3$. The root norm inequality gives $|h|\le \Delta(E):=\sqrt{2(5-E^2)}/3$: center the indicator of two vertices by subtracting $1/3$ and apply Cauchy--Schwarz to the centered root width vector.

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

For a call with M edges put $R=M/\sqrt{u_d}$. Child key width is $(\sqrt{5\Xi}+o(1))R$ and local assembly width $(2.32601\sqrt\Xi+o(1))R$. Each child keeps $u_d$ and at most $\rho=.333333335$ of M. Thus an ordinary scalar call has structural exponent at most $(B_0\sqrt\Xi+o(1))R+H$, $B_0=\sqrt5/(1-\rho)>2.32601$, by the ancestor geometric series plus local assembly or leaf enumeration. Across $O(\log\lambda)$ levels the polynomial centers, samples, budgets, arithmetic, coefficient arrays and scans contribute $O(\lambda(\log\lambda)^2+\log(q_*+1)\log\lambda)=o(s/\sqrt\lambda)$ uniformly. The initial gate computations and TM2 simulation are subleading.

Write $X=(6+o(1))s/\sqrt{\epsilon\lambda}$ with $R_0\le X$ and $R_1\le\rho X$. Root assembly costs exponent $(2.32601\sqrt\Xi+o(1))X$. Joint first-child assembly fits $2.307\sqrt\Xi X+o(X)$. Its grandchild computations add restricted root indices to the ordinary scalar clock, giving $(\sqrt{5/6}+\rho B_0)\sqrt\Xi X+o(X)$, below $2.04\sqrt\Xi X+o(X)$. A first child below H edges costs at most $(\sqrt{5\Xi}+o(1))X+H$. The root controls since $H=o(s/\sqrt\lambda)$. Using $6\sqrt{\Xi/\epsilon}<5.152722$ from $\pi_{\mathrm c}<3.1415927$ and $\ln2>.69314718$, the coefficient is below $5.152722\cdot2.32601<11.985283$. Query counts and replacing $\lambda$ by $L(n)$ are subleading. Thus $11.986$ absorbs all remaining and finite-length terms.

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

Exact accepted Level 3 entry 24fc4739-7b64-40d2-869f-b251f6e412b5 has bound $2^{O(n/L(n)^{\gamma_3})}$ with $\gamma_3=\log_2(12/11)/2<1/2$. For an arbitrary f in the class proved here, take its fixed outer constant A so that $f(n)\le A2^{(5993/500)n/\sqrt{L(n)}}$ eventually. Since $(5993/500)L(n)^{\gamma_3-1/2}\to0$ and $\log_2(A)=o(n/L(n)^{\gamma_3})$, eventually $f(n)\le2^{n/(2L(n)^{\gamma_3})}$. This proves containment, and the single allowed prior witness $g(n)=2^{n/L(n)^{\gamma_3}}$ has $f(n)/g(n)\le2^{-n/(2L(n)^{\gamma_3})}\to0$. The claimed score is Level 4.
