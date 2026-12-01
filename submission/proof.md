# Deterministic factoring with analytic partition estimates

For n the input bit length let $L(n)=\log_2(n+2)$, $\delta=10\cdot10^{-5}$, and
$$
 \kappa_1=\frac{\pi_{\rm c}}{2\ln2}\sqrt{30\log_2 6}\,(3/5-\delta).
$$
One uniform deterministic finite-alphabet Mathlib TM2 computes Nat.minFac on canonical binary input and output in time $2^{(\kappa_1+o(1))n/\sqrt{L(n)}}$, returning 2 and 1 at zero and one. Each allowed bound has a vanishing additive coefficient.

## 1. Divisor-prefix queries

For $N\ge2$, test lengths $k=2,\ldots,\lceil n/2\rceil$, then high prefixes at the first successful length to find its least factor. A composite has a factor at most $\sqrt N$; otherwise return N. Query $xy=N$ for prefix and length k, so $y<2^{n-k+1}$. At most 2n queries.

For $1\le v<2^n$ the divisor count is eventually at most $2^{3n/\log_2 n}$: primes at most $\sqrt n$ contribute at most $\sqrt n\log_2(n+1)$ to its binary logarithm, and the larger primes have total exponent below $2n/\log_2 n$. If any valid $x_0$ exists, the divisor sets of nonzero $|x-x_0|$ have union size at most $2^{6n/\log_2 n}$. Thus some modulus $q_*=1,\ldots,2^{8\lceil n/\lfloor\log_2n\rfloor\rceil}$ isolates $x_0$. Compute bucket parities in $\mathbb F_2[Z]/(Z^{q_*}-1)$. Nonzero parity detects a solution. There are $2^{O(n/\log n)}$.

## 2. A fused multiplication network

Take $\lambda=\lceil\log_2 n\rceil$ and the largest $m$ with $3^{2m}\lambda^{16}\le n$, and let $f_0=2m$, $J=3^{f_0}-1$, $a=3^m-1$, $b=3^m+1$. Thus $J=ab=\Theta(n/\lambda^{16})$ and $a,b=\Theta(\sqrt n/\lambda^8)$. Trial-divide if $m<1$. Set $w_0=\lceil(n+1)/(J-1)\rceil$, $B=2^{w_0}$. The operand digit counts $\lceil k/w_0\rceil$ and $\lceil(n-k+1)/w_0\rceil$ sum to at most J. Check padding, operand bounds and prefix locally.

Trial-find a monic degree-$f_0$ irreducible g over $\mathbb F_3$ and lift it. For the least power $P$ of three above $2JB^2$, work in $(\mathbb Z/P\mathbb Z)[U]/(g)$. Find a generator testing powers $J/q$ for prime $q\mid J$. Lift it to $\omega^J=1$ by canceling each successive residual with the nonzero derivative. J and $1-\omega^k$ ($0<k<J$) are units, giving Fourier inversion by geometric sums. Lift $U\mapsto U^3$ similarly to a g-root, giving an automorphism $\sigma$ since it is invertible modulo three. Uniqueness gives $\sigma(\omega)=\omega^3$. Since $3^{f_0}=O(n)$ this is polynomial. Padding prevents wraparound.

For known target digits $d_j$ and convolution digits $a_j$, require $c_0=c_J=0$, $0\le c_j\le J(B-1)$ and $a_j+c_j=d_j+Bc_{j+1}$ for $j<J$. Unique correct carries follow by recurrence and $a_j\le J(B-1)^2$. Conversely the recurrence telescopes with weights $B^j$ to $xy=N$.

Residual magnitude $<2JB^2<P$ makes each congruence exact. Transform $\widehat f_k=\sum_{j<J}f_j\omega^{jk}$. Shift gives $\omega^{-k}\widehat c_k$ and convolution gives pointwise products. Invertibility yields
$$
 \widehat x_k\widehat y_k=\widehat d_k+(B\omega^{-k}-1)\widehat c_k
 \qquad (0\le k<J)
$$
in the odd transform ring. Compute the transforms of d and powers of $\omega$ directly in polynomial time.

Use first gates $r<a$ and middle representatives u of multiplication-by-three orbits modulo b. With $j=r+as,k=u+bv$, the weight is $\omega^{asu+ru+brv}$. First gate r enumerates its $x,y,c$ digits with local restrictions and sends sums at $\omega^{asu+ru}$ for representative u. Its parity contribution is $Z^{\sum_s x_{r+as}B^{r+as}\bmod q_*}$. Gate u reconstructs the three transforms at $u+bv$ using $\omega^{brv}$ and tests the equations. Each omitted frequency is reached by multiplying by three from a checked residue and applying $\sigma$. Encode each wire field in $m_0=f_0\lceil\log_2P\rceil$ bits, excluding coordinates at least P. Carry and wire uniqueness count each valid factor pair once.

Let $b'$ be the number of representative residues. All orbits divide $2m$ since $3^m\equiv-1\pmod b$. A shorter orbit of length d divides $2m$ and has $d=m$ or $d\le2m/3$. Fixed residues for $d=m$ number $\gcd(b,3^m-1)=2$, and for other d at most $3^d-1$. Thus at most $O(m3^{2m/3})$ residues have short orbits, giving $b'=(1+o(1))b/f_0$. Each gate pair uses $3m_0$ bits, so the root has $3m_0ab'=(6+o(1))n$ edges because $w_0J=(1+o(1))n$, $\log_2 P=2w_0+O(\log n)$ and $J\log n=o(n)$. Degrees and local digit bits are $O(\sqrt n\,\lambda^{10})$, allowing $2^{O(\sqrt n\,\lambda^{10})}\operatorname{poly}(n,q_*)$ entry time.

## 3. Deterministic contraction and the bit model

We specialize OpenAI's packet deformation to scalar coefficients. [Pinned Appendix D proof](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/quantitative-contraction.tex).

Represent either side of each fixed tape head by a TM2 stack, nearest first, with the current cell on the right stack and vacant tops blank. Each tape step takes boundedly many stack operations. Pop input least significant bit first. Push stripped output most significant bit first, clear work stacks, and halt in the Mathlib haltList configuration with identity Boolean encodings.

## 4. Proof of the contraction bound used in Section 3

Write $s=n$, $\lambda=\lceil\log_2 s\rceil$, and $H=\lceil s/\lfloor\lambda^{2/3}\rfloor\rceil$. Use trial division below the fixed threshold of validity.

### 4.1. Arithmetic and recursion parameters

Find a monic irreducible binary f of degree $4\lambda$ by trial division and set $k=\mathbb F_2[U]/(f)$. At a call use
$$
 \mathcal R=k[Z,\pi_1,\ldots,\pi_d]/(Z^{q_*}-1,\pi_1^{p_1},\ldots,\pi_d^{p_d}),
$$
with ancestor precisions $p_i$. Extend its parity ring to k. The fresh $\pi$ gives $F=k(\pi)$ and the child truncation $\mathcal O_{p_t}=\mathcal R[\pi]/(\pi^{p_t})$. Reduction modulo the fresh variable returns the original contraction, so each level starts with precision one in its own variable. Scalar inverses remain valid by scalar extension despite zero divisors in the truncated ring. Distinct k constants differ by units. Dense coefficient dimension is $q_* s^{O(\log\lambda)}$ at depth $O(\log\lambda)$; polynomial-length rational and direct truncated arithmetic cost $q_*^{O(1)}s^{O(\log\lambda)}$ per operation. Multiply isolated vertices separately.

Write M for the edge count. At $M\le H$ sum the $2^M$ edge assignments. Otherwise $r=6$, $u_d$ is the largest $u\ge0$ with $6^{2u}\lambda^{200}\le s$, and
$$
 \epsilon_*=(2\log_2 6)^{-1},\quad
 \tau=16\lceil\log_2(\lambda+2)\rceil,\quad a=u_d+\tau,\quad B=2^a,\quad Q=6^{2u_d}.
$$
Thus $u_d=\epsilon_*\lambda-O(\log\lambda)$, $T=\sqrt Q=\Theta(\sqrt s/\lambda^{100})$, $B<s^{.194}$ and $2^\tau Q=o(H)$. Depth is $O(\log\lambda)$ by the reduction below. Trial divide small inputs.

### 4.2. One-sided labeling and port packing

Balance root words on each side. With word counts $A_\xi,U_\eta$ the load is $N_{\xi,\eta}=3m_0 A_\xi U_\eta$. Its relative error is $O(\lambda^{-91})$, since T divided by the two transform sizes $a,b'$ is $O(\lambda^{-92})$ and $O(\lambda^{-91})$, respectively. Descendant packet degree is at most $2B$, maximum old degree $\Delta_{\rm old}=O(\sqrt{s}\lambda^{10}+B)$, and old-to-packet multiplicity at most $m_*=2^\tau$ because the old word fixes orientation.

Pad sorted old degrees by zeros and batch them in sets of T. Assign a permutation of the words in each batch. The spread in final word loads is at most $\Delta_{\rm old}$ by telescoping the batch ranges. For word $\xi$ and packet w the multiplicity $v_{\xi,w}$ sums independent variables $0\le Y\le m_*$ with total mean $\deg(w)/T<1$. Put $a_*=1+1/m_*,\,J_*=32m_*\lambda$. Convex chord bounds give $\mathbb E a_*^Y\le1+2\mathbb E Y/m_*$, so $\mathbb E a_*^{v_{\xi,w}-J_*}\le e^{2-16\lambda}$. Summed over words and packets this is below one. Minimize the conditional sum of batch-average products over unused words. Thus $v_{\xi,w}<J_*$.

For packets choose independent uniform words provisionally. For any $(\xi,\eta)$, its load is a sum of independent $0\le Y\le J_*$ of total mean $\mu=m_\xi/T$, $m_\xi$ the old word load. Uniformly $\mu=(1+O(\lambda^{-89}))M/Q$ by $T\Delta_{\rm old}/M=O(\lambda^{-89})$. Set $a'=1+1/(J_*\lambda^2)$, $\vartheta=\ln a'$, $U=\lceil(1+1/\lambda)\mu\rceil$, $L'=\lfloor(1-1/\lambda)\mu\rfloor$. Taylor's bound at $\vartheta J_*\le1/2$ gives $\mathbb E e^{\pm\vartheta Y}\le1\pm\vartheta\mathbb E Y+\vartheta^2J_*\mathbb E Y$. The two-sided potential has expectation
$$
 \mathbb E[(a')^{N_{\xi,\eta}-U}+(a')^{L'-N_{\xi,\eta}}]\le2e^{-\vartheta\mu/(2\lambda)}.
$$
Its sum over $Q=O(s)$ is below one since $\mu=\Omega(\lambda^{199})$, $J_*=O(\lambda^{17})$. Fix packet words by conditional expectation. The rational potentials take polynomial bit time. All loads are $(1+O(1/\lambda))M/Q$.

Group ordered labels by unordered coordinate pairs. Let K be the span of $\pi^j$ at equal-label coordinates $j<u_d$; each class has $k_C=2^{u_d}/|K|$ orientations. Pad each orientation to the class maximum rounded up to a multiple of $2^\tau$, denoting padded loads $P(\gamma)$. A packet takes a $2^\tau$ chunk from each orientation, with capacity $B_C=B/|K|$. Its slot bits omit K, and differing coordinates use bit orientation with opposite row and column conventions. Padding and the rounding $O(2^\tau Q)$ give
$$
 \sum_\gamma P(\gamma)=(1+O(1/\lambda))M,\qquad
 \sum_\gamma|P(\gamma)-M/Q|=O(M/\lambda).
$$
These are also the total capacity and load deviation bounds. Every coordinate, symbol and side has at most $M/r+O(M/\lambda)$ ports. A child keeps its old vertices and new packets of degree at most $2B$. Old degrees can only decrease. Its edges number at most $2M/r+O(M/\lambda)<.333333335M$ eventually. This holds at all depths with $M>H$.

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
The sum and its first moment give the identity, and the choice of g ensures $\sum q_t>d_*$. Also $q_t\le gu_d\le 3M$ for $M\ge u_d\ge2$, by $g\le(\sum_{\mathcal P}B_C)/(4(u_d-1))+1$. Local precision is
$$
 p_t=1+3gD_t+3M(2a+2)\qquad(q_t>0).
$$
Recover $G(0)$ from the jets of $G(t+\alpha z)$ modulo $\pi^{p_t}$.

Put $E_t(T)=\prod_{q\ne0,t}((T-q)/(t-q))^{q_q}$ over the grid. Hermite recovery is
$$
 G(0)=\sum_{t:q_t>0} E_t(0)
 \Big[G(t+\alpha z)/E_t(t+\alpha z)\Big]_{<q_t}\Big|_{z=-t/\alpha}.
$$
Substitute $T,(T-t)/\alpha$ for $0,-t/\alpha$ to recover the unique degree-bounded polynomial with those jets. Other terms vanish at each center. The quotient is by unit power series factors $1+\alpha z/(t-q)$, so it loses no precision.

At valuation i, points q of smaller valuation have $\nu(q)=\nu(t-q)$. For each $1\le j<a-i$, there are $D_t/2^{j+1}$ points with $\nu(q)=i+j,\nu(t-q)=i$ and the same count with the roles reversed. Other differences vanish. Thus $\nu(E_t(0))$ is
$$
 (D_t/2)\sum_{j=1}^{a-1-i}j2^{-j}(q(i+j)-q(i))\ge -3gD_t,
 \qquad q(k)=g\max(0,u_d-k),
$$
using $\sum j^2/2^j=6$. Evaluation at $-t/\alpha$ loses at most $3M(2a+2)$ more powers, covered by $p_t$. Recover $G(0)$, constant in $\pi$, by the displayed identity over $\mathcal R\otimes_k F$. Center differences are units there. Degrees and scalar denominator lengths are polynomial. Use $d_*+1<s^4$ residue-distinct samples.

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

Order rows by original group and auxiliary source, columns by original group and auxiliary target. Entries lie within groups, with signs one. A nonsquare group forces zero; otherwise multiply determinants. This also gives zero for rectangular original supports, since their group sizes cannot all balance. Each child keeps its group's tensors and uses the corresponding packet block determinant on its original ports. Its only marker inputs are incident to that group.

Compute such determinants over the finite ring by a polynomial division-free routine: for a square matrix A with top-left entry a and remaining block C and off-diagonal vectors r,s, compute $\det(I+tA)=\det(I+tC)(1+ta-t^2r(I+tC)^{-1}s)$ as a formal truncated series. The inverse is a geometric sum in $-tC$. Recurse on C and take the degree-$\dim A$ coefficient. Block elimination proves the identity. Entries use only stored packet data. A retained tensor uses its original entry routine and coefficient embedding.

### 4.5. Evaluating mode tuples with shared group tables

Partition the markers by their unordered source-target pair e. For a fixed coordinate and pair, exactly $2Q/r^2$ ordered labels carry that pair, so these packets have total capacity at most $(2/r^2+o(1))M$ by 4.2. The at most $a+1$ low values of n contribute $L_e$ markers on e in total. Over all packets their total is $O(M(a+1)2^{u_d-a})=o(M/\sqrt{u_d})$: the low count per packet divided by $B_C$ is at most $2(a+1)L_i/B_C\le2(a+1)2^{u_d-a}$. For the high modes, the spacing is $4C_i$ and $L_i/C_i=B_C/D$. Hence for any $\theta>0$, their logarithmic squarefree generating product is bounded by $\zeta(2)N_*/(8\theta)$ with $N_*=(4/r^2+o(1))M/D$. Indeed each packet contributes two directions and $L_i$ terms per positive index in a series of spacing $4C_i$, and the integral of $\log(1+e^{-x})$ is $\zeta(2)/2$, by integrating the absolutely summable alternating powers.


Enumerate polynomially many budgets $b_e\ge0$ of sum below $p_t$ on the 15 pairs. Count $A_e$ subsets of weight $b_e$ to label each e. For weights $w_1,\ldots,w_k$ on e, use the integer table counting suffix completions
$$
 C_{j,h}=C_{j+1,h}+C_{j+1,h-w_j},\qquad
 C_{k+1,h}=[h=0],
$$
where the second term is zero at negative remaining weight. Both branches advance to suffix $j+1$. The polynomial table unranks by comparing the index with $C_{j+1,h}$, subtracting it on the select branch. If any $A_e$ vanishes, skip the vector. Otherwise give e width $c_e=\lceil\log_2 A_e\rceil$ and set every use of a label with index at least $A_e$ to weight zero.

For each group build a table on its incident pair labels. Unrank each key and evaluate its child from 4.4. Contract over shared pair labels. Each admissible tuple occurs at exactly one budget vector, so their sum is the interpolation value at the stated precision.

Each positive weight $b_e$ gives $A_e\le 2^{L_e}\exp(\theta b_e+\zeta(2)N_*/(8\theta))$. Optimize at $\theta=\sqrt{\zeta(2)N_*/(8b_e)}$; $b_e=0$ has one label.
For any set of k pairs, summing widths and using Cauchy–Schwarz and $\sum b_e<p_t\le(3/4+o(1))MD/u_d$ gives
$$
 \sum_{e\text{ in the set}} c_e
 \le k+\sum_e L_e+(\sqrt{k\,\Xi}+o(1))\,\frac{M}{\sqrt{u_d}},
 \qquad
 \Xi=\frac{3\zeta(2)}{2\,6^2(\ln2)^2}=\frac{\pi_{\mathrm c}^2}{4\,6^2(\ln2)^2}.
$$
Here $\pi_{\mathrm c}$ is the circle constant. Each group key has width $(\sqrt{5\Xi}+o(1))M/\sqrt{u_d}+5$. The individual bound and Euclidean triangle inequality give $\|w\|_2\le(\sqrt{\Xi}+o(1))M/\sqrt{u_d}+\sqrt{15}$.

For each fixed integer shape h, 4.7 supplies rational bilinear certificates on axes $m^{h_i}$ of rank below $m^{\Phi(h)+\eta}$ for rational $\eta>0$. Enumerate dense arrays and test their integer identities and rank exactly. For evaluation clear the three arrays by denominator E. Use the integer polynomial ring with the monic lifted field relation and unchanged Z and truncation relations. Divide the lifted depth-j output by $E^{3j}$ and reduce. Linear maps and monic reduction give polynomial bit lengths.

Scan tagged blocks in recursive index order on fixed tapes. Form one child and combine its output before the next. Flattening bounds each node area by its rank power, so rank depth j costs $q_*^{O(1)}s^{O(\log\lambda)}R^j$. For positive h and axes A,B,C take $S$ a power of m within factor m of $\min(A^{1/h_1},B^{1/h_2},C^{1/h_3})$, rounding up. The $O(ABC/S^{\sum h_i})$ padded block triples give exponent $x+y+z-(\sum h_i-\Phi(h)-\eta)\min(x/h_1,y/h_2,z/h_3)$ with log axes x,y,z, up to rounding. Sort operand requests by source and merge, then sort by tile and local index. Sort and sum outputs by destination. Areas fit the work times logarithmic sort overhead.

### Three paired groups

Take a uniform labeled pairing. Write $W=\sum_e w_e$, $I_i$ for the internal width, and $x_1,x_2,x_3$ for the three cross widths, indexed opposite the pairs. Put $S=\sum_i x_i$ and $D_X^2=\sum_i(x_i-S/3)^2$. Form each pair table across its bridge by a rectangular product, with exterior widths on the two sides. Pair tables have forms $A(a,b),B(a,c),C(b,c)$. Multiply A and B over a and dot with C. Any pair can be C. The exponent is $\Phi(x_1,x_2,x_3)$ plus slack.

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

Rank search processes stages $j=1,2,\ldots$ in order. At stage j it uses integer $K_j=2^{j+4}$, and for its integer shapes $h=(h_1,h_2,h_3)$, $0\le h_i\le K_j$, $\max h_i=K_j$, enumerates base lengths $m^{h_i}$ and rational dense bilinear decompositions until it finds one with rank below $m^{\Phi(h)+1}$. Also do this for the fixed integer reference shapes of the listed pair tilings, with rank below $m^{\Phi(h)+1/j}$. Check identities exactly and ranks by integer powers. Section 4.7 makes every stage finite.

On input length s, run this search from its start for $b(s)=\lfloor\log_2(\lambda+2)\rfloor$ elementary tape steps, including copying completed certificates. Use the last completed stage $j(s)\to\infty$, or trial divide before one exists. The bit length of all usable certificate data is at most b. In particular $K_j,m,R\le 2^{O(b)}$; denominators and coefficient bit lengths after clearing are at most $O(b^2)$.

For a product with largest log dimension $A>0$, round each $K_j x_i/A$ upward and use the corresponding grid shape, and scalar multiply at $A=0$. Pad to the least power $\ell$ for which $m^{K_j\ell}\ge2^A$. Since $\Phi$ is homogeneous, monotone and 1-Lipschitz in the three-axis $\ell_1$ norm, its exponent is at most
$$
 \Phi(x_1,x_2,x_3)+10A/K_j+O(K_j\log_2 m).
$$
For a fixed pair shape use its tiling bound with saving discounted by at most $1/j$, which adds at most $W/j+O(b+\lambda^{O(1)})$ to the exponent. Here W is the unscaled total width of the matching instance. All padding logarithms are $\lambda^{O(1)}$. Each level adds $O(b^2)$ coefficient bits from at most b cleared rational terms. Leaf products multiply polynomial-length integer arrays. There are $O(\log\lambda)$ packet layers. Rank depth is $O(A+1)$; scans and lifting multiply its cost by $q_*^{O(1)}s^{O(\log\lambda)}$, uniformly. Rank slack is $o(1)$ times width plus polylogarithms.

### Selecting a matching by counting exceptional partitions

Set $a=3/4$, $Y_i=S/3-x_i$. Square tiling gives $F_L=aS+(3/4)\max_iY_i$. For $p_i=\cos^2\theta_i$, $\sum\theta_i=\pi/2$, let $d_i=1-p_i$, $h=\sum d_i$. The complementary-angle cosine identity gives $h+2\sqrt{d_1d_2d_3}=1$; AM--GM gives $h\ge3/4$. To bound $\sum d_i^2\le h^2/3+8h/3-2$, the endpoints $h=1,3/4$ follow from $\sum d_i^2\le1$ and equality of the d's respectively. In the interior all d are positive, and the independent fixed sum/product constraints give $2d_i=\lambda+\mu/d_i$ at a maximum. Thus two equal; writing the other as $v^2$ leaves both equal to $(1-v)/2$. Six times the claimed difference is $(1-v)(v-1/2)^2(4v+12)\ge0$. This gives $F_Q=aS+2D_X^2/S$ by square completion (zero at S=0). Thus with $\bar p=(\sum p_i)/3$ one has $\sum(p_i-\bar p)^2\le8(3/4-\bar p)$. Completing squares gives
$$
 \sum p_i x_i\le S\bar p+2D_X^2/S+(S/8)\sum(p_i-\bar p)^2\le(3/4)S+2D_X^2/S.
$$
Multiply scalars for zero widths. Normalize $\|w\|_2=1$, $t=\sum w_e/\sqrt{15}$, $z=\sqrt{1-t^2}$. Use width forms on $w/\sqrt{15}$, so $W=t$. The degree and residual squared norms are $z^2p,z^2q$, $q=1-p$. Incidence satisfies $UU^\mathsf{T}=4I+\mathbf1\mathbf1^\mathsf{T}$; centered adjacency has eigenvalues 2 and -2 in dimensions five and nine. For projection squares D,R relabeling variance is $z^2(Dp/5+Rq/9)/15$, since the covariance is constant on equal, adjacent and disjoint edges with those traces. D is one fourth the centered vertex-sum squares. R subtracts D and the constant projection from the full square. The S indicator has residual square $12/5$. Cross-width differences have squares $4,4$, from eight coefficients and four vertex sums $\pm2$. By the three-differences identity, $\mathbb E D_X^2=z^2V_X/15$ with $V_X=(4/5)p+(4/9)q$.

Put $K=3/5-\delta$, $M=4/5$, $s_0=Mt$, $\sigma=S-s_0$. Its mean is zero, variance $v_S=4z^2q/225$ and absolute support at most $D_S=z\sqrt{4q/25}$. Write $v_X=z^2V_X/15$.

For a pair with exterior width $E_i$, bridge $I_i$, and exterior difference $\Delta_i$, tile at $(2,h,2)$ for rational $1\le h\le2$. Its ideal exponent is $4+(h-1)^2/h$, hence the discount is $2-1/h$. Put $\alpha=(1-1/h)^2$ and $\beta=(2-1/h)/4$. The ideal bound is the maximum of $E_i+\alpha I_i$ and $(1-\beta)E_i+I_i+\beta|\Delta_i|$. With degree weights u put $U_i=u_j+u_k$ for pair i and let $J_i$ denote the residual part of $I_i-(W-S)/3$. Then $Y_i=2U_i-2J_i$, $I_i=(W-S)/3+2U_i-Y_i/2$ and $\Delta_i=4(u_j-u_k)$ by summing vertex incidences. Both alternatives have the form
$$
 c s_0+kW+c\sigma+d U_i+rJ_i+\tau |\Delta_i|/4
$$
with rows $(c,k,d,r,\tau)$
$$
\begin{array}{c|ccccc}
E&(2-\alpha)/3&\alpha/3&2+\alpha&-2+\alpha&0\\
H&(1-2\beta)/3&1/3&3-2\beta&-1+2\beta&4\beta.
\end{array}
$$
The U and J vectors sum to zero. Their expected squared norms are $z^2p/75,z^2q/135$. For U use pair inclusion probabilities $2/6,2/(6\cdot5)$ with $\sum u_j^2=z^2p/60$. For J the unscaled residual norm of each coefficient is $1/3$ squared (raw $2/3$ minus degree $1/3$, constant zero). Mixed expectation is zero by invariance and orthogonality. The signed difference obeys $\mathbb E\sum_i(\Delta_i/4)^2=z^2p/50$. For each fixed pair index its signed mixed covariances with the other terms vanish by swapping the pair's vertices. Also $\mathbb E[\sigma U_i]=\mathbb E[\sigma J_i]=0$: symmetry in pair labels makes these expectations independent of i, and the corresponding vectors sum to zero.

For either row put $b=K-cs_0-kW$. For $b>0$ a matching has an excessive pair with probability at most
$$
 (c\sqrt{v_S}+\sqrt{2v_C/3}+\tau\sqrt{z^2p/50})^2/b^2,
 \qquad v_C=z^2(d^2p/75+r^2q/135).
$$
Use Minkowski, the maximum of three zero-sum coordinates bounded by $\sqrt{2/3}$ times their joint norm, and the maximum absolute difference bounded by its joint norm. A signed scalar at a random oriented pair has variance
$$v=c^2v_S+v_C/3+\tau^2 z^2p/150.$$
Shift by $v/b$ and apply square Markov for Cantelli $v/(v+b^2)$. Use 15 pairs if $\tau=0$, else 30 orientations. Each occurs in three of the 15 matchings, with cost determined by its pair, sign and widths since $E_i$ uses all outgoing edges. Thus the number of excluded matchings is at most three times the floor of the orientation count times the Cantelli bound. Also the number is at most the floor of 15 times the first probability bound. It is zero if
$$
 z\big(\sqrt{(d^2/3+\tau^2/2)/15}\sqrt p+\sqrt{((12/5)c^2+r^2/3)/15}\sqrt q\big)\le b .
$$
The support inequality follows by projecting the degree coefficient, with values $d\pm\tau$ on the pair, and by residual orthogonality. The coefficient of $\sigma$ is invariant under permutations of the three pairs. Its inner products with the three $J_i$ coefficients are equal by relabeling and sum to zero, so each is zero. If $b\le0$ use 15.

For j excessive edges with squared degree sum $s_2$, the projection squares of their mean indicator are $D=(s_2/j^2-2/3)/4$, $R=1/j-1/15-D$. Row E multiplies these projections by d and r, since its form is the two degrees plus $(\alpha-2)$ times the internal edge. The set requires
$$
 (4c/5+k)t+z(\sqrt{d^2D/15}\sqrt p+\sqrt{r^2R/15}\sqrt q)>K.
$$
Check even $2j\le s_2\le j(j+1)$ with $D,R\ge0$. There are $P_j=(j(j+1)-s_2)/2$ disjoint pairs. The exceptional matching union is at most $U_j=\min(15,3j-P_j+\lfloor P_j/3\rfloor)$: each edge occurs thrice, each disjoint pair once, and every triple uses three disjoint pairs. To certify count e, bound j by $r_0\le5$ using Cantelli or impossibility of size $r_0+1\le5$. Eliminate all signatures with $1\le j\le r_0$, $U_j>e$.

Put $Q(s)=(K-as)s/2$. A violation of $F_Q$ requires $D_X^2>Q(S)$. The minimum of Q on $[\max(0,s_0-D_S),s_0+D_S]$ is at an endpoint; if positive use Markov with mean $v_X$ and this cutoff. Alternatively let A be the failure event, $u=\Pr(A)$, $\gamma=|as_0-K/2|$, and $m=|\mathbb E[\sigma 1_A]|$. For $0<u<1$, covariance gives $m\le\sqrt{v_Su(1-u)}$; complementary Cauchy--Schwarz gives $\mathbb E[\sigma^21_A]\le v_S-m^2/(1-u)$. Expanding Q then requires
$$
 uQ(s_0)<v_X+\max_{0\le m\le\sqrt{v_Su(1-u)}}[(a/2)(v_S-m^2/(1-u))+\gamma m].
$$
The maximum is $(a/2)(1-u)v_S+\gamma\sqrt{v_Su(1-u)}$ when $\gamma^2(1-u)\ge a^2v_Su$, and $(a/2)v_S+\gamma^2(1-u)/(2a)$ otherwise; at $u=1$ use $(a/2)v_S$. The bound with $v_X$, divided by u, decreases continuously. Failure at $u=j/15$ excludes j failures. The undivided bound increases in $v_X,v_S,\gamma$, so use their upper bounds and the lower cutoff. Square nonnegative sides for radicals. Take the smaller count from both tests.

For $F_L$ use the same support, joint Markov and three times Cantelli with $(c,k,d,r,\tau)=(a,0,3/2,-3/2,0)$, flooring the matching count at the end since the cost depends on the full matching. The variance is $a^2v_S+3v_X/16$ and joint numerator $(a\sqrt{v_S}+(3/4)\sqrt{2v_X/3})^2$. For $h=1$, $E_i=S-x_i\le\Phi\le\min(F_L,F_Q)$ absorbs E. Combine the lesser terminal count with E and H.

Each line has a decimal tiling index H and consecutive rectangles. Each rectangle is six base-36 digits, fields $i,I,j,J$ of lengths 2,2,1,1, giving $t,T=K+(.95-K)(i,I)/256$, $p,P=(j,J)/32$ and $h=1+H/100$. Upper roots round outward at $10^{-9}$. Peak support uses the clamped maximizers of the two one-variable dot products. The special $u=1$ Q ratio follows by factoring $1-t'$ in $Q(s_0)$ and bounding the variance numerator by $(4/75)(1-t'^2)$ for $t'\in[t,T]$. The E signature test excludes every cardinality with excessive union. `choose` bounds each strict-failure count by the first threshold whose upper test ratio is at most one. At most 14 exceptions per rectangle suffice. The cell closures cover the domain.

```text
0 00740h40740i5b740k5k740l5r740m5x62mn61740o65740p68740q6a740r6c6gos6e740w
5 4k4rgk4r4wgk4w50gk4z54il5458il585cik585ckm5c5ekm5e5hkm5h5kkm5k5mkm5m5okm5m5omo5n5qlm5o5qmo5p5smn5q5slm5q5tno5r5uno5s5umn5u5wmn5u5wno5v5xmn5w5yno5w5yop5w5zpq5x5zno5x60pq5y60op5z60no6061no6062op6062pq6263op6264pq6264qs6364op6365pq6465op6466qr6466rt6467su6566pq6667pq6668qr6669rs666cuw6768pq676asu6869qr696aqs6a6crs6a6csu6b6guw6c6esu
10 3c3sgk3m40gk3w48gk464ggk5458kn585cmo5c5gmo5g5jmo5j5mmo5k5noq5n5qoq5q5soq5s5uoq5s5vqs5u5woq5v5yqs5w60su5y60qs5z66uw6062qs6064su
15 4k4qko4n4sko4r4wko4w50ko4z54lo5458nq575coq5c5goq5g5koq5g5kqs5k5oqs5l5uuw5o5sqs5o5ssv5r5wsu5s60uw
20 3p40ko4049ko484gko4g4kio545bqs5a5gqs5c5hsw5g5ksw5k5osw
25 1q2bgo282heo2g2ogo2o2wgo2w34go343cgo3c3pko4r4wos4w50os5054os5459sw585dsw
30 4c4jos4i4oos4o4sot4u50sw5056sw
33 4048os484cos4o4vsw
36 3s41os4g4osw
38 3c3kos3k3uos484gsw
40 333cns
42 2s34os4048sw
46 3s41sw
48 3k3ssw
50 3c3msw
54 2z3csw
56 2w34pw
58 001cew2n2yow
60 1b1xgw1x2oow
```

Save this checker as a Python file and pass this proof's filename. Its output is `150 8192 4 1054 [(9, 2), (14, 148)]`, giving counts, extreme margins and exception histogram.

```python
from collections import Counter
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
from sys import argv

K,A,M,INF=F('.5999'),F(3,4),F(4,5),F(1000)
def upper(x):
    return F(isqrt(x.numerator*10**18//x.denominator)+1,10**9) if x else F(0)

def variance(d,r,p,P):
    return max(d*p+r*(1-p),d*P+r*(1-P))

def support(a,b,p,P):
    if a+b==0: return F(0)
    x=min(P,max(p,a*a/(a*a+b*b)))
    return a*upper(x)+b*upper(1-x)

def peak(a,b,t,T):
    norm=a*a+b*b
    if norm*t*t>=a*a: x=t
    elif norm*T*T<=a*a: x=T
    else: return upper(norm)
    return a*x+b*upper(1-x*x)

def div(x,y):
    return x/y if y>0 else (F(0) if x==y==0 else INF)

def counts(t,T,p,P,tile):
    z=1-t*t
    S=M*T
    vs=F(4,225)*z*(1-p)
    vx=z*variance(F(4,75),F(4,135),p,P)
    dS=upper(F(4,25)*(1-p))*upper(z)
    drift=max(abs(A*s-K/2) for s in (M*t,S))
    cut=lambda s:(K-A*s)*s/2
    C=min(cut(M*t),cut(S))
    B=min(cut(max(0,M*t-dS)),cut(S+dS))
    lin=K-A*S
    lv=A*A*vs+F(3,16)*vx
    rad=support(upper(F(1,20)),upper((F(12,5)*A*A+F(3,4))/15),p,P)
    def terminal(n):
        u=F(n+1,15)
        out=[vx/(u*B) if B>0 else INF]
        if u==1:
            out.append(div(F(4,75)*(1+T),A*M*M*t/2-M*(A*M-K)/(2*(1-T))))
        if C>0:
            if drift*drift*(1-u)>=A*A*vs*u:
                g=u*C-vx-A*(1-u)*vs/2
                if g>=0: out.append(div(drift*drift*vs*u*(1-u),g*g))
            else: out.append((vx+A*vs/2+drift*drift*(1-u)/(2*A))/(u*C))
        if n==0: out.append(peak(A*M,rad,t,T)/K)
        if lin>0:
            out.extend(((A*upper(vs)+F(3,4)*upper(2*vx/3))**2/(lin*lin*u),
                        3*lv/((lv+lin*lin)*u)))
        return min(out)

    def pair(row,n,sets):
        c,k,d,r,j=row
        mean=c*M+k
        rad=support(upper((d*d/3+j*j/2)/15),upper((F(12,5)*c*c+r*r/3)/15),p,P)
        out=[peak(mean,rad,t,T)/K if n==0 else INF]
        b=K-mean*T
        if b<=0: return min(out)
        v=z*variance(d*d/75,r*r/135,p,P)
        var=c*c*vs+v/3+j*j*P*z/150
        mark=c*upper(vs)+upper(2*v/3)+j*upper(P*z/50)
        family=15 if j==0 else 30
        tail=family*var/(var+b*b)
        out.extend((15*mark*mark/((n+1)*b*b),tail/(n//3+1)))
        if sets:
            sig={}
            for m in range(1,6):
                sig[m]=[]
                for s2 in range(2*m,m*(m+1)+1,2):
                    D=(F(s2,m*m)-F(2,3))/4
                    R=F(1,m)-F(1,15)-D
                    if min(D,R)<0: continue
                    Pm=(m*(m+1)-s2)//2
                    U=min(15,3*m-Pm+Pm//3)
                    rad=support(upper(d*d*D/15),upper(r*r*R/15),p,P)
                    sig[m].append((U,peak(mean,rad,t,T)/K))
            for upto in range(6):
                cap=tail/(upto+1)
                if upto<5: cap=min(cap,max((v for _,v in sig[upto+1]),default=0))
                out.append(max([cap]+[v for i in range(1,upto+1) for u,v in sig[i] if u>n]))
        return min(out)

    def choose(test):
        for n in range(15):
            r=test(n)
            if r<=1: return n,r
        return 15,INF
    a=(1-1/tile)**2
    b=(2-1/tile)/4
    er=((2-a)/3,a/3,2+a,-2+a,F(0))
    hr=((1-2*b)/3,F(1,3),3-2*b,-1+2*b,4*b)
    return (choose(terminal),((0,F(0)) if tile==1 else choose(lambda n:pair(er,n,True))),
            choose(lambda n:pair(hr,n,False)))

proof=Path(argv[1]).read_text()
groups=proof.split('```text\n',1)[1].split('```',1)[0].splitlines()
rows=[]
for line in groups:
    H,boxes=line.split()
    assert len(boxes)%6==0
    rows.extend((boxes[i:i+6],H) for i in range(0,len(boxes),6))
seen=set()
hist=Counter()
margins=[]
for box,H in rows:
    i,I,j,J=(int(s,36) for s in (box[:2],box[2:4],box[4],box[5]))
    assert 0<=i<I<=256 and 0<=j<J<=32
    t,T=(K+(F('.95')-K)*F(x,256) for x in (i,I))
    result=counts(t,T,F(j,32),F(J,32),1+F(int(H),100))
    total=sum(n for n,_ in result)
    assert total<=14
    hist[total]+=1
    margins.append(10**5-(10**5*max(r for _,r in result)).__ceil__())
    seen.update((x,y) for x in range(i,I) for y in range(j,J))
assert len(seen)==8192
print(len(rows),len(seen),min(margins),max(margins),sorted(hist.items()))
```

At $t\le K$ enumerate; up to .95 minimize the rational maximum of the pair bounds and $\min(F_L,F_Q)$ over the listed h values and matchings. It gives ideal cost $K\sqrt{15}\|w\|_2$.

### Reducing the root clock near equal widths

Use [rank-or-swap interpolation](https://arxiv.org/html/2611.09764v1#S4) with [Fischer's trace swap](https://arxiv.org/abs/2611.03880). Merge two pairs and leave two singletons. Put $\mu=\sum w_e/15$, $v=\|w\|_2\sqrt{1-t^2}$. Diagonals x,y sum four and one widths. Cyclic widths $r_1,r_2,s_1,s_2$ each sum two. Order the opposite-side means $r\le s$ by reversing the singleton labels. Let $D=s-r$, $V=(r+s-4\mu)/2$, $e_r=(r_1-r_2)/2$, $e_s=(s_1-s_2)/2$. The layout term $B_0=x+y+r+s-9\mu$ has relabeling mean zero.

The two pair products have sparse shapes near $(4,4,1)\mu$ with cost exponent at most $8\mu+4v$. The trace shapes are $R_1\times S_1,S_1\times R_2,R_2\times S_2,S_2\times R_1$, with $R_i=2^{r_i},S_i=2^{s_i}$. Peel $m=\lfloor T\rfloor$ bits on both diagonals, $T=\mu/10$. Use direct contraction at bounded widths. At fixed suffixes put $U_{ij}=A_iB_j,V_{ij}=C_iD_j$ on the peeled strings. Use identity.

On a bit pair let P swap the two bits and put $C=I-P$. Then
$$
 \sum_{ij}\mathrm{tr}(U_{ij}V_{ij})=
 \sum_{ij}\mathrm{tr}(U_{ij}V_{ji})+
 \sum_{i<j}\mathrm{tr}((U_{ij}-U_{ji})(V_{ij}-V_{ji})).
$$
At a P slot stack A,C on their R rows and B,D on R columns; at a binary C slot concatenate the one difference on the S axes. Each removes one bit from both diagonals and adds one bit to the two chosen sides.

Let $W_{m-h}$ sum the products with h C slots and m-h P slots. In the tensor product of the orthogonal bit bases $(e_{00},e_{11},e_{01}+e_{10},e_{01}-e_{10})$, a vector with j antisymmetric slots has eigenvalue $(-1)^j(-2)^h\binom jh$ for $W_{m-h}$, from the polynomial $z^{m-j}(2-z)^j$. For a fixed rational profile $\theta$ set $d=\lfloor\theta m\rfloor$, and choose integer a so $[a,a+d]$ is centered at m/4 within one. The polynomial
$$
 Q(j)=(-1)^a\sum_{h=0}^d(-2)^h\binom{j-a}{h}
$$
equals $(-1)^j$ on the interval. By Vandermonde its coefficients in $(-2)^h\binom jh$ are $c_h=(-1)^a\sum_{i=0}^{d-h}(-2)^i\binom{-a}{i}$. Write $I=R+\sum_{h\le d}c_h W_{m-h}$. In the product basis R vanishes on central j; for any other vector b its rank-one coefficient is $(1-(-1)^jQ(j))/\|b\|_2^2$. With k off-diagonal slots the support size and squared norm of b are $2^k$. Pack b along both inner axes, absorb its signs in the inputs, then dot the outputs. Packed operands have area at most $2^{8\mu+5v+O(1)}$; at most $4^m$ terms give subleading copying. Flattening charges output scans. In the monic integer lift, retain exact rank outputs. Clear the common power-of-two denominator from the polynomial-bit operator coefficients, sum, divide exactly by the denominator (integral by the identity), and reduce modulo two.

Let $a_*=8.9919$, $t_f=1/10$, $G(a,b,c)=(c(a+b)-ab)_+^2/(4abc)$ on sorted axes. In R the two products have shapes $(x-T+r_1,y-T+r_2,s_1+k)$, $(x-T+r_2,y-T+r_1,s_2+k)$. In the word sum at $f=(m-h)/m\ge1-\theta$, use S as exterior sides. The shapes are $(x-fT+s_2,y-fT+s_1,r_2+fT)$ and the version interchanging side indices. The outer-axis sums are $x+y+r+s-D-2T$ and $x+y+r+s+D-2fT$, respectively.

Upper symmetric clocks in units $\mu$ are
$$
\begin{array}{c|cc}
\theta&R_\theta&B_\theta\\
.440&8.991865&8.991137\\
.433&8.992327&8.989577\\
.417&8.993360&8.985923\\
.378&8.995704&8.976400\\
.248&9.001908&8.937870\\
.117&9.005506&8.885706
\end{array}
$$
In R first consider off-diagonal fractions up to $4/5$. Interpolate the convex correction through $q=0,1/2,4/5$, with $g_q=G(5.9,2.9,2+.1q)$. The chord of slope b in the third axis has intercept $g_q-.1qb$ at its left endpoint and per-slot factor bounded by $L=1.0631,1.09306$ respectively, by comparing $L^{100000}>2^j$ for $j=8821,12834$ and $b<j/100000$. Enlarge each chord's positive weighted sum to all off-diagonal proportions. With generator $2+L+Ls$ for the antisymmetric count, use $s=p(2+L)/((1-p)L)$ at $p=1/4\mp\theta/2$ for
$$
 9+g_q-.1qb+.1[\log_2(2+L+Ls)-p\log_2 s-2].
$$
Maximize over chords and thresholds; rounding adds O(1). For words, the binomial point bound at $f_0=1-\theta$ gives affine log count $T[f\log_2(1/f_0)+(1-f)\log_2(1/\theta)]$. Its slope is negative. The rank clock also decreases by the bound below; use $f=f_0$. The symmetric bound is $9-2f_0t_f+G(6-f_0t_f,3-f_0t_f,2+f_0t_f)+t_f[-f_0\log_2 f_0-\theta\log_2\theta]$. Round positive logs up and subtracted logs down at $10^{-4}$, by comparing 10000th powers to powers of two. The intervals $[\max(0,(R_\theta-a_*)/.65),a_*-B_\theta]$ overlap and cover $[0,.105]$. Choose one containing $D/\mu$.

Let $\delta=10^{-4}$. Use the root contraction for $t\ge1-\eta$, with $\eta=.00016$ if the residual squared fraction $q>.023$ and $\eta=.000227$ otherwise. Then $e=v/\mu<.0694,.0826$ respectively. D is purely residual, so $D\le\sqrt{2q}v<.105\mu$. Axis deviations, including skew removal, are bounded by $(3.031,2.284,1.317)e$ in units $\mu$ by centered coefficient norms. The box is $[5.649,6.195]\times[2.711,3.134]\times[1.890,2.209]$. Symmetric u is at most 1.37. Its linear coefficient norm is below 14.5 since its uncentered square is at most $6(.945)^2+3(3.945)^2+2(8.890)^2$ and skew removal preserves the bound. The quadratic term is below $14e^2$. Thus $u_+<2.664$. Differentiating gives $|G_a|+|G_b|+|G_c|<2$, so the word clock decreases with f. Restoring D from zero in R changes G at slope
$$
 \frac{u_+(a+b-c)}{2abc}+\frac G2(1/a+1/b-1/c)<.35.
$$
For words the opposite change has nonpositive slope since $G_a,G_b\le0$, $G_c\ge0$. Hence the profile gives $a_*\mu+B_0$ plus zero-skew errors, with net skew $-.65D$ for R and at most $D$ for words. For off-diagonal proportion $z\ge4/5$, ignore the antisymmetric constraint. The count exponent per slot is at most $1+H_2(z)$, using binary entropy. Its slope is at most $-2$, and $G_c<2$ in the box; evaluate at $z=4/5$. At symmetry this is $8.8+.1(1+H_2(4/5))+g_{4/5}<a_*$; restore skew with the same derivative bound. A common zero-skew error over the three references suffices for R.

At zero skew the shape deviations are $(\Delta x+V\pm e_r,\Delta y+V\mp e_r,V\pm e_s)$ or exchanged. Taylor-expand G at the three R and six word references. Write the gradient $(g_a,g_b,g_c)$ and its sum $g_\Sigma$. Subtract the midpoint of the first and last R gradients from the core on $\Delta x,\Delta y,V$; the midpoint core and $B_0$ average to zero. The coefficient differences $(d_a,d_b,d_\Sigma)$ are bounded by $(.0046,.020,.017)$ in absolute value. Write p,q for the degree and residual squared fractions. On degree weights $u_i+u_j$, with $\sum u_i=0$, the core forms equal $(-2,1,1/2)$ times the singleton sum. Since $|-2d_a+d_b+d_\Sigma/2|<.0044$, its RMS excess is below $.0012\sqrt p v$. Residual RMS is below $.0094\sqrt q v$, by squared projections $(8/5,3/5,3/20)$ divided by 9. The two differential forms use $g_a-g_b,g_c$ on $e_r,e_s$, or exchanged. Their maximum absolute value is bounded by $(.197|e_r+e_s|+.092|e_r-e_s|)/2$, from the gradient sum and difference. These two side combinations have degree/residual projection squares $(1,1)$, $(2,0)$, by vertex sums.

In the degree component $e_r+e_s$ is the difference of disjoint pair sums and $e_r-e_s$ twice the singleton difference, up to signs. Sort the six weights. On each 4-subset $i<j<k<l$, the three pair comparisons have signed coefficient vectors $v_{kl,ij},v_{jl,ik},\pm v_{il,jk}$, where $v_{ab,cd}=e_a+e_b-e_c-e_d$ in vertex coordinates. Let C sum the first two and any sign of the third for each subset. The degree differential average is at most the norm of $.197 C_i/90+.092(2i-5)/15$, $0\le i<6$, times $\|u\|_2$. Its maximum squared norm divided by four is $5229221/1350000000<.06224^2$: enumerate the $2^{15}$ sign choices and maximize the sum of squares. Here the degree edge norm is $2\|u\|_2$. The residual adds at most $.197\sqrt q v/6<.03284\sqrt q v$. The resulting linear excess coefficient is $.06344\sqrt p+.04224\sqrt q<.0764$, and below .06912 for $q\le.023$ by monotonicity.

Zero-skew deviations are bounded by $(2.825,2.078,1.111)e$, using centered square $1+7/30$ for $V\pm e_i$. Put $J_e=\max(|e_r|,|e_s|)/\mu=(|e_r+e_s|+|e_r-e_s|)/(2\mu)$. Its RMS is below $(\sqrt{.2}+\sqrt{.4})e/2$. Each maximum absolute axis deviation is bounded pointwise by $|\Delta x+V|/\mu+J_e,|\Delta y+V|/\mu+J_e,|V|/\mu+J_e$, respectively. Applying the core RMS bounds $(.517,.259,.13)e$ and Minkowski gives $(1.195,.937,.678)e$ for the three maxima. Their first two sum to $B_0/\mu$, RMS below $1.036e$ and pointwise below $3.648e$. Hence $u''=2(\gamma(\alpha+\beta)-\alpha\beta)$ for deviations $\alpha,\beta,\gamma$ has expected absolute maximum below $3.65e^2$, pointwise below $20e^2$, and RMS below $8.55e^2$.

For every reference at once, the initial u' core coefficients on $\Delta x,\Delta y,V$ are $(c-b,c-a,2c)$ divided by $\mu$. At $(5.9,2.9,2.1)$ the degree/residual squared projections are $(1/300,25.686)$; the actual reference coefficients differ by at most $(.145,.145,.2)$. Subtract the same upper-endpoint linear form from all cores, and bound the residual pointwise by the weighted absolute core forms. Its RMS maximum is at most $(.026\sqrt p+1.69\sqrt q+.139)e$, using RMS norms $(.517,.259,.13)e$ of the core forms. The differential adds $(5.945\sqrt{p/5+q/9}+2.945\sqrt{2p/5})e$ by the side projections. Bound the four roots by $(x+r^2)/(2r)$ with $r=.87,.49,.423,.551$, respectively. Its bound is below $5.14e$ at both endpoints. Pointwise initial u' has norm below 10.8 by disjoint supports, with square bounded by $4(.945)^2+3.945^2+4.2^2/2+9+8.890^2$. Thus $u_+\le1.37+10.8e+10e^2$.

For $\ell=\ln(abc)$, the initial core coefficients are $(1/a,1/b,1/a+1/b+1/c)$, bounded by $(.17,.345,1.015)$. Its differential coefficients $1/a-1/b,1/c$ have absolute sum and difference at most $.331,.677$. Therefore initial RMS maximum is below $.60e$. For $q\le.023$, let U be the degree singleton sum divided by $\mu$. The degree parts of $\alpha,\beta$ are $\mp1.5U\pm(e_i)_{\rm deg}/\mu$. The RMS maxima are below $.937e$ from U's RMS and the sum of differential variances. Orthogonality gives the bound $\sqrt{1.5}e$ pointwise. The residual parts have RMS bounds $(.788,.625)\sqrt q e$ by the core projections and summed differential variances, and pointwise bounds $(2.825,2.078)\sqrt q e$. The sum $\alpha+\beta=B_0/\mu$ is residual with coefficient square $8/5$, giving RMS and pointwise bounds $(.422,1.265)\sqrt q e$. With $\gamma$ bounds, u'' has mean absolute maximum $2.27e^2$, pointwise $5.53e^2$, hence RMS $3.55e^2$ as upper bounds.

The initial u' degree core $(2b-a)U$ has RMS below $.026e$; its residual RMS is below $1.815\sqrt q e$ by the same coefficient differences. For $\ell'$, degree core $[1.5(1/b-1/a)+.5/c]U$ gives $.134e$, residual $.294\sqrt q e$. Include the earlier differential bounds for initial RMS $4.823e,.468e$.

On the positive branch
$$
 G''=\frac{2(u'^2+uu'')-4uu'\ell'+u^2((\ell')^2-\ell'')}{4abc}.
$$
In the two regimes, lower axes and upper bounds $U,Xe,Ye,Je^2$ on $u_+,\|u'\|_{\rm RMS},\|\ell'\|_{\rm RMS},|\ell''|$ are
$$
\begin{array}{c|ccc|rrrr}
e&a&b&c&U&X&Y&J\\
.0694&5.703&2.755&1.922&2.168&5.734&.680&1.149\\
.0826&5.666&2.728&1.908&2.331&5.117&.566&1.174
\end{array}
$$
J bounds the sum of squared deviations divided by squared lower axes and $e^2$. Add $Je$ and the appropriate u'' RMS coefficient times e to the initial estimates. For both regimes Cauchy--Schwarz bounds the mean maximum of $|G''|/e^2$ by
$$
 \frac{2(X^2+U M)+4UXY+U^2(Y^2+J)}{4abc}.
$$
Here $a,b,c$ are the lower axes and M bounds the mean maximum of $|u''|/e^2$, not its RMS. The rows with $M=3.65,2.27$ give values below $1.01804,.83138$, hence $1.020,.834$. Integrate (the flat branch has continuous $G'$), add the linear excess, and minimize over layouts $B_0$ plus the maximum correction change. This yields $a_*\mu+cv+o(\|w\|_2)$ with $c=.112,.1037$, including $v=0$. The clock $a_*t+c\sqrt{15(1-t^2)}$ decreases above $1-\eta$ by $15c^2(1-\eta)^2>2\eta a_*^2$. The positive gap satisfies $30\eta c^2<(9-15\delta-a_*(1-\eta))^2$, proving the $K_1=\sqrt{15}K$ bound.

For $.95\le t\le1-\eta$ use $h=1$ and minimize $\Phi$ over matchings. E is absorbed, and the H row is $(1/6,1/3,5/2,-1/2,1)$. Its support is at most $(7t+\sqrt{41}\sqrt{1-t^2})/15$, decreasing here and below .577 at .95. For $t\le.999677$ the $u=1$ quadratic test works since
$$
 Q(s_0)-v_X-(a/2)v_S\ge ((14t-4)/75)(1-t)-.4\delta t>0 .
$$
Here the first term is at least $.124(1-.999677)$.

Above .999677 put $m=S/3$, $d_i=x_i-m$, $D^2=\sum d_i^2$. Each $|d_i|\le\sqrt{8/45}\sqrt{1-t^2}$ by its centered coefficient norm, and $m\ge(4t/5-D_S)/3$, so $|d_i|\le m/24$. Indeed $D_S\le(2/5)\sqrt{1-t^2}$, and at .999677 use $\sqrt{1-t^2}<.02542$ and $\sqrt{8/45}<.422$. The sum of the cyclic ratios $x_jx_k/x_i$ is
$$
 S+\sum_i (3d_i^2-D^2/2)/(m+d_i).
$$
Expand $1/(m+d)=1/m-d/m^2+d^2/[m^2(m+d)]$. Then $|\sum d_i^3|\le(\max|d_i|)D^2/2$: for two same signs with magnitudes b,c use $|\sum d_i^3|=3bc(b+c)$ and $D^2=2(b^2+c^2+bc)$. Thus $\Phi\le aS+1.179D^2/S$ by $(3/4)(3/2+1/16+9/1104)<1.179$. For $q\le.023$ failure of all matchings implies $(K-as_0)s_0<1.179v_X+a v_S\le1.179(4/75)z^2$, with $z=\sqrt{1-t^2}$. The left minus right exceeds $.354(1-t)-.8\delta>0$.

For $q>.023$, the K6 matching hull consists of nonnegative degree-one weights with triangle sums at most one. At a tight triangle mix the nine once-crossing matchings by cut weights; degrees fix internal weights. Extremes with triangles slack are extreme for degrees alone. A leaf forces a single edge; excess edges give a kernel, leaving cycles. Even cycles perturb, and the only fractional extreme has two half-weight triangles, excluded here. The residual ball of radius $1/\sqrt{15}$ at the uniform point fits: edge and triangle projection squares are $3/5,9/10$, with slacks $1/5,2/5$. Some matching has $S\le s_0-z\sqrt q/15$. For it $D^2\le(4/15)z^2$, $S>.789$, giving $\Phi\le.6-.00758z+.099z^2$. The concave gain exceeds $\delta$ at both endpoints of $[.01788,.02542]$, containing z.

Ordinary calls keep the paired schedule and use the first $u=1$ bound with $\delta=0$ for $.95\le t<1$, and $F_Q=.6$ at one. They fit $K_0=(3/5)\sqrt{15}$. Only the root uses the tetrahedron. Tests of t and q use rational squared norms.

Use delimited tapes and mergesort, charging head travel to scanned segments. Children use top segments only; completed tables stay idle. Join locally, discard streams and keep polynomial counters.

### Joint evaluation of the first child table

A root packet vertex depends only on its incident markers in that packet, a local bag. Graph and ports are independent of the choices. Isolated root packets can keep their labels and contribute scalar entries. If the child has at most H edges, enumerate its internal assignments separately for each root table key.

Otherwise apply 4.1--4.5 with extra constraints on the new-side root packets. For each incident root pair e, attach weight $B_C$ at each packet of that pair at the fixed root coordinate, zero elsewhere. Its total $C_e=(2/r^2+o(1))M_0$, by 4.2. Require each coordinate and symbol of the new labels to receive at most $(1+1/\lambda)C_e/r+1$ of this weight. Under independent uniform words the mean is $C_e/r$ and every contribution is at most B. The potential with base $1+1/(B\lambda^2)$ has expectation $\exp(-\Omega(C_e/(B\lambda^3)))$. Add these $O(r^2u_d)$ potentials to the existing second-stage potential before fixing words. The sum is $o(1)$ and uses the same rational conditional products. The labeling is independent of array indices.

At a center of the joint call, a root bag goes wholly to the child group containing its root packet vertex. Those vertices are retained old vertices in the grandchildren, with their array entries specialized to the local root choices. Split each root pair budget $b_e$ into $r$ nonnegative sub-budgets according to this routing. With five root pairs, there are polynomially many splits. Suffix tables rank and unrank restricted subsets; concatenation bijects with full choices for that split.

For each split and current budget, form a grandchild table indexed by restricted root and incident current labels, evaluating entries by scalar recursion. The root generating function now uses capacity at most $(1/r+o(1))C_e$ per restricted root pair, the same root mode spacing and the same root precision. Thus the restricted root label width at any grandchild is at most $\sqrt{5/6}\sqrt\Xi R_0+o(R_0)$, by the 4.5 Cauchy--Schwarz estimate with at most five pairs and total root budget at most the root precision.

Interleave three schedules, using the first result. In units $\sqrt\Xi X$, the restricted root widths $e_j$ satisfy $e_j^2\le(5/6)b_j/p_{t_0}+o(1)$ by the restricted count, with total root sub-budget $b_j$ in j and root precision $p_{t_0}$. Thus $\sum_j e_j^2\le5/6+o(1)$ and $E=\sum_j e_j\le\sqrt5+o(1)$. Strict clock bounds absorb rank and width slack. The full-key schedule costs at most $1.52+K_0\rho+o(1)<2.30$ when $E\le1.52$.

For $1.52<E\le2.175$ choose C to have the largest combined restricted root width b among the three pairs. Then $E/3\le b\le1.291$ and its complement has width $a=E-b\le1.45$. Prepare U and C, repeating the local clock over each half's own root choices, at a cost below $1.45+.779=2.229$ in normalized units. The two halves combine at exponent $\Phi(E-b,P,b)$ with $P<.779$ the exterior width of C, since it is an output area of the triangle product. The function is convex in b and monotone in all its individual axes. Check b at $E/3,1.291$ and then take $E=2.175$ in both formulas. The ideal rank exponents at shapes $(1.45,.779,.725)$ and $(.884,.779,1.291)$ are below $2.302$.

For the third schedule write $b_i$ for the root widths of the three pairs and $P_i=S-x_i$ for their output widths, all in the same normalized units. The last schedule chooses C minimizing $P_i-\frac25(b_i-E/3)$, by rational comparison. Since $\sum_i b_i=E$, the chosen C satisfies $P\le\frac23 S+\frac25(b-E/3)$. The angular support bound gives $\Phi(x)\ge(3/4)S$ by the equal-angle triple. Hence $(2/3)S\le(8/9)K_0\rho+o(1)<.692$, so $P\le.692+\frac25(b-E/3)$ in the range under consideration. Put $h=b-E/3$. The root norm inequality gives $|h|\le \Delta(E):=\sqrt{2(5-E^2)}/3$: center the indicator of two vertices by subtracting $1/3$ and apply Cauchy--Schwarz to the centered root width vector.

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

Pair table key width is at most $E/3+\Delta(E)\le2.175/3+\Delta(2.175)<.970$, since this expression decreases on $[2.175,\sqrt5]$. Expanding only missing labels of that pair costs below $.970+.779$. If the other two pair tables are $A(r_A,a',b')$ and $B(r_B,a',c')$, form $U(r_A,b',r_B,c')$ by multiplying along $a'$ once for all $r_A,r_B$. Here $r_A,r_B$ are the respective restricted key pairs and $a',b',c'$ are the triangle strings. The outer axes of this multiplication have log widths $Y=x_2+e_A$, $Z=x_3+e_B$, where $e_A,e_B$ are the pair root widths, and its inner axis has width $x=x_1$. The sum $Y+Z\le 2E/3+.692-.6h\le2E/3+.692+.6\Delta(E)<2.29$. Its derivative is negative for $E\ge2.175$. Each $x_i\le2\rho+o(1)<.667$, by its four edge widths, and each two-axis sum $x_i+x_j<.779$ by the terminal rank. Thus
$$
 0\le x\le.667,\quad 0\le Y,Z\le1.637,\quad Y+Z\le2.29,\quad x+Y,x+Z\le1.749 .
$$
Vertices up to swapping Y and Z are
$$
 (0,0,0),(0,1.637,0),(0,1.637,.653),(.112,1.637,0),(.112,1.637,.653),
 (.604,1.145,1.145),(.667,0,0),(.667,1.082,0),(.667,1.082,1.082).
$$
They follow by intersecting triples of boundary planes of the displayed inequalities and retaining feasible points. Convexity of $\Phi$ and exact substitution bound the rank below $2.292$. Contract U and C over their exterior tuple. Rerank by full keys and sum the disjoint budget splits before interpolation. Padded indices are zero. Stream costs are polynomial multiples of their areas. The joint exponent including rank slack is below $2.307$.

### 4.6. Total clock

For a call with M edges put $R=M/\sqrt{u_d}$. Child key width is $(\sqrt{5\Xi}+o(1))R$ and local assembly width $(K_0\sqrt\Xi+o(1))R$. Each child keeps $u_d$ and at most $\rho=.333333335$ of M. Thus an ordinary scalar call has structural exponent at most $(B_0\sqrt\Xi+o(1))R+H$, $B_0=\sqrt5/(1-\rho)>K_0$, by the ancestor geometric series plus local assembly or leaf enumeration. Across $O(\log\lambda)$ levels the polynomial centers, samples, budgets, arithmetic, coefficient arrays and scans contribute $O(\lambda(\log\lambda)^2+\log(q_*+1)\log\lambda)=o(s/\sqrt\lambda)$ uniformly. Gates and TM2 simulation are subleading.

Here $X=(6+o(1))s/\sqrt{\epsilon_*\lambda}$ bounds $R_0$, and $R_1\le\rho X$. The root clock is $(K_1\sqrt\Xi+o(1))X$, since all three root ranges fit $K_1$. The paired schedule still gives joint coefficient below 2.307; grandchildren with restricted root indices fit $(\sqrt{5/6}+\rho B_0)\sqrt\Xi X+o(X)<2.04\sqrt\Xi X+o(X)$. A first child below H edges costs $\sqrt{5\Xi}X+H+o(X)$. The root dominates; $6K_1\sqrt{\Xi/\epsilon_*}=\kappa_1$. Factor queries and replacing $\lambda$ by $L(n)$ add lower-order terms.

### 4.7. Rational rank for fixed shapes

Use [Strassen's spectrum theorem](https://doi.org/10.1515/crll.1988.384.102) over $\mathbb C$: asymptotic rank is the maximum over additive, multiplicative, restriction-monotone characters $\phi$. Degenerations also are monotone: interpolate the Nth tensor power using $O(N)$ evaluations after clearing Laurent powers, then take Nth roots. The length-k dot product $B_i(k)$ with scalar leg i has character $k^{p_i}$, $0\le p_i\le1$, by sandwiching powers of k between powers of two. Matrix multiplication is a product of three such tensors, one per index.

Following [Uznański](https://arxiv.org/html/2610.10494v2#S5). For sectors $T_h$ disjoint on legs other than i and $p_i>0$, $\phi(T)^{1/p_i}\ge\sum_h\phi(T_h)^{1/p_i}$. To separate m sectors, sum $2m$ copies indexed by $\ell$ with variable substitutions
$$
 x_a\mapsto\sum_g\zeta^{\ell g}X_{ag},\quad
 y_{hb}\mapsto\sum_u\zeta^{\ell(u-h)}Y_{hbu},\quad
 z_{hc}\mapsto(2m)^{-1}\sum_v\zeta^{-\ell v}Z_{hcv},
$$
Take $g,u,v\in[1,m]$ and $\zeta$ of order $2m$. The sum retains $g+u=h+v$. Scale by powers $g^2,2hu-h^2,-2hv$. The power $(g-h)^2$ retains $g=h,u=v$, yielding $\bigoplus_h T_h\otimes B_i(m)$. In $T^{\otimes N}$ keep a fixed type $(n_h)$ on its unshared legs. Separation with $m'=\binom{N}{(n_h)}$ gives $2\phi(T)^N\ge(m')^{p_i}\prod_h\phi(T_h)^{n_h}$. Raise to $1/p_i$, sum multinomially and take Nth roots.

Write $C_{ij}(r,s)$ for polynomial convolution on input legs i,j with lengths r,s. Its rank is $r+s-1$ by evaluation and output flattening. Let $f_{ij}=\phi(C_{ij})$. For two length-s inputs $a,b$, put $p=a+tb$, $h=b-p_st^{s-1}$ with $p_s=[t^s]p$. Their lengths are $s+1,s-1$. For a common length-r multiplier f the analogous change on the outputs gives $fp$ and $fh+p_st^{s-1}(f-f_{r-1}t^{r-1})$. Scaling h inversely and its output directly leaves convolutions of lengths $s+1,s-1$ in matched sectors. Their source is $C_{ij}(r,s)\otimes B_i(2)$, so $f_{ij}^{1/p_i}$ is discretely concave in s.

In $C_{ij}(r,3s+r-1)$ split the long input at s and $2s+r-1$, the output at $s+r-1$ and $2s+r-1$. Scale the middle input directly and output inversely. Only corresponding sectors survive. The outer two are $C_{ij}(r,s)$; middle indices $(r-1-u,s+u+v,s+r-1+v)$ give $C_{ik}(r,s)$ for the remaining leg k. Thus
$$
 f_{ij}(r,3s+r-1)^{1/p_i}\ge 2 f_{ij}(r,s)^{1/p_i}+f_{ik}(r,s)^{1/p_i}.
$$
Replication gives $f_{ij}(mr,ms)\ge m f_{ij}(r,s)$: expand length-m blocks in powers of $t^m-1$, give blocks of indices a,b,c weights $-a,-b,c$, retain output $c<r+s-1$, and take the limit of zero total weight. Only remainders with $a+b=c$ survive. Evaluate the remainders at the m roots of $t^m-1$ to separate the copies. Restriction from equal lengths then gives $f_{ij}\ge\min(r,s)$.

For rational lengths set $g(r,s)=\sup_q f(qr,qs)/q$ with integral arguments. Replication aligns any finite approximations at a common multiple scale. Hence concavity and the tripling inequality transfer, using $3s+r$ for the long length. Extend g to real lengths by homogeneous monotone bracketing at factors $1\pm\delta$. Put $P_{ij}(t)=g_{ij}(1,t)^{1/p_i}$. The concave profiles are nondecreasing and satisfy $P_{ij}(3t+1)\ge2P_{ij}(t)+P_{ik}(t)$. Dividing by t gives a common limiting slope L. Iterating the summed inequality gives $P_{ij}(t)+P_{ik}(t)\le L(2t+1)$, with $L>0$ by positivity. The offsets above Lt are nonnegative and increasing by the secant bound. Thus $Lt\le P_{ij}(t)\le L(t+c_{ij})$ with $c_{ij}+c_{ik}\le1$ and $c_{ij}\ge0$.

For all $p_i>0$ differentiate $g_{ij}(r,s)=rP_{ij}(s/r)^{p_i}=sP_{ji}(r/s)^{p_j}$ where both profiles are differentiable. Euler's identity and the secant lower bounds give $1\ge p_is/(s+c_{ij}r)+p_jr/(r+c_{ji}s)$, extending by continuity. Nonnegativity of the resulting quadratic in $r/s$ implies
$$
 \sqrt{c_{ij}c_{ji}}\ge(\sqrt{p_ip_j}-\sqrt{(1-p_i)(1-p_j)})_+.
$$
The coefficients are $c_{ij}(1-p_j),1+c_{ij}c_{ji}-p_i-p_j,c_{ji}(1-p_i)$ and the middle one is at least minus twice the geometric mean of the outer two. For $\theta_i=\arccos\sqrt{p_i}$, if their sum S is below $\pi/2$, all $p_i>0$ and the preceding bound is at least $\cos(\theta_i+\theta_j)$. For $x_i=\cos\theta_i$, product-to-sum gives $\sum_{j\ne i}\cos(\theta_i+\theta_j)x_j=x_i+\cos S\cos(\theta_j-\theta_k)>x_i$ with j,k the other indices. Contradiction: $2\sum_{i<j}\sqrt{c_{ij}c_{ji}}x_ix_j\le\sum_i x_i^2$ by the offset row sums and AM--GM. Hence $S\ge\pi/2$.

Reduce angles to sum $\pi/2$. For positive weights $a_i$, planar unit vectors with consecutive turns $\pi-2\theta_i$ have pairwise inner products $-\cos(2\theta_i)$ opposite i. Squaring their weighted sum with lengths $\sqrt{a_ja_k/a_i}$ bounds $2\sum a_i\cos(2\theta_i)$ by $ab/c+ac/b+bc/a$. Hence the objective is at most $(a+b+c)/2+(ab/c+ac/b+bc/a)/4$. For sorted axes with $0\le c\le ab/(a+b)$, increase c to the threshold to get $a+b$ (b zero is immediate). Otherwise the reciprocal side lengths make a triangle and give equality. This is $\Phi$ in 4.5.

The weak Nullstellensatz gives a solution over a number field K. Tensor-power over K before descending. A basis and rational coordinate projection replace each K rank term by at most $[K:\mathbb Q]^2$ rational terms. Taking roots removes this fixed factor.

## 5. Strict comparison

Exact accepted Level 3 entry 24fc4739-7b64-40d2-869f-b251f6e412b5 has bound $2^{O(n/L(n)^{\gamma_3})}$, where $\gamma_3=\log_2(12/11)/2<1/2$. For any new f the bounded coefficient times $L(n)^{\gamma_3-1/2}$ tends to zero, so $f(n)\le2^{n/(2L(n)^{\gamma_3})}$ eventually. This gives containment and the common prior witness $g(n)=2^{n/L(n)^{\gamma_3}}$ has $f(n)/g(n)\le2^{-n/(2L(n)^{\gamma_3})}\to0$. Score Level 4.
