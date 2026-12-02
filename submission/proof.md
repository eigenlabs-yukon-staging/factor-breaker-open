# Deterministic factoring

For bit length n set $L(n)=\log_2(n+2)$, $\delta=.000382$, and
$$
 \kappa_1=\frac{\pi_{\rm c}}{2\ln2}\sqrt{30\log_2 6}\,(3/5-\delta).
$$
A deterministic finite-alphabet Mathlib TM2 computes Nat.minFac in canonical binary in time $2^{(\kappa_1+o(1))n/\sqrt{L(n)}}$, outputs 2,1 at 0,1.

## 1. Divisor-prefix queries

For $N\ge2$, test lengths $k=2,\ldots,\lceil n/2\rceil$, then descend prefixes to its least factor. A composite has a factor at most $\sqrt N$; otherwise return N. Query $xy=N$ for prefix and length k, so $y<2^{n-k+1}$.

For $1\le v<2^n$ the divisor count is eventually at most $2^{3n/\log_2 n}$: primes at most $\sqrt n$ contribute at most $\sqrt n\log_2(n+1)$ to its binary logarithm, and the larger primes have total exponent below $2n/\log_2 n$. If any valid $x_0$ exists, the divisor sets of nonzero $|x-x_0|$ have union size at most $2^{6n/\log_2 n}$. Thus some modulus $q_*=1,\ldots,2^{8\lceil n/\lfloor\log_2n\rfloor\rceil}$ isolates $x_0$. Compute bucket parities in $\mathbb F_2[Z]/(Z^{q_*}-1)$. Nonzero parity detects a solution. Subleading $2^{O(n/\log n)}$ trials.

## 2. A fused multiplication network

Take $\lambda=\lceil\log_2 n\rceil$ and the largest $m$ with $3^{2m}\lambda^{16}\le n$, and let $f_0=2m$, $J=3^{f_0}-1$, $a=3^m-1$, $b=3^m+1$. Thus $J=ab=\Theta(n/\lambda^{16})$ and $a,b=\Theta(\sqrt n/\lambda^8)$. Trial-divide if $m<1$. Set $w_0=\lceil(n+1)/(J-1)\rceil$, $B=2^{w_0}$. Digit counts $\lceil k/w_0\rceil$ and $\lceil(n-k+1)/w_0\rceil$ sum to at most J. Check padding, bounds and prefix locally.

Lift a monic degree-$f_0$ irreducible g found by trial division over $\mathbb F_3$. For the least power $P$ of three above $2JB^2$, work in $(\mathbb Z/P\mathbb Z)[U]/(g)$. Find a generator testing powers $J/q$ for prime $q\mid J$. Lift it to $\omega^J=1$ by canceling each successive residual with the nonzero derivative. J and $1-\omega^k$ ($0<k<J$) are units, giving Fourier inversion by geometric sums. Lift $U\mapsto U^3$ similarly to a g-root, giving an automorphism $\sigma$ since it is invertible modulo three. Uniqueness gives $\sigma(\omega)=\omega^3$. Since $3^{f_0}=O(n)$ this is polynomial. Padding prevents wraparound.

For target digits $d_j$ and convolution digits $a_j$, require $c_0=c_J=0$, $0\le c_j\le J(B-1)$ and $a_j+c_j=d_j+Bc_{j+1}$ for $j<J$. Carries are unique by recurrence and $a_j\le J(B-1)^2$. Conversely the recurrence telescopes with weights $B^j$ to $xy=N$.

Residual magnitude $<2JB^2<P$ makes each congruence exact. Transform $\widehat f_k=\sum_{j<J}f_j\omega^{jk}$. Shift gives $\omega^{-k}\widehat c_k$ and convolution gives pointwise products. Invertibility yields
$$
 \widehat x_k\widehat y_k=\widehat d_k+(B\omega^{-k}-1)\widehat c_k
 \qquad (0\le k<J)
$$
in the odd transform ring. Compute transforms of d and powers of $\omega$ in polynomial time.

Use first gates $r<a$ and middle orbit representatives u modulo b under multiplication by 3. With $j=r+as,k=u+bv$, the weight is $\omega^{asu+ru+brv}$. First gate r enumerates its $x,y,c$ digits with local restrictions and sends sums at $\omega^{asu+ru}$ for representative u. Its parity contribution is $Z^{\sum_s x_{r+as}B^{r+as}\bmod q_*}$. Gate u reconstructs the three transforms at $u+bv$ using $\omega^{brv}$ and tests the equations. Each omitted frequency is reached by multiplying by three from a checked residue and applying $\sigma$. Encode each wire field in $m_0=f_0\lceil\log_2P\rceil$ bits, excluding coordinates at least P. Carry and wire uniqueness count each valid factor pair once.

Let $b'$ be the number of representative residues. All orbits divide $2m$ since $3^m\equiv-1\pmod b$. A shorter orbit of length d divides $2m$ and has $d=m$ or $d\le2m/3$. Fixed residues for $d=m$ number $\gcd(b,3^m-1)=2$, and for other d at most $3^d-1$. Thus at most $O(m3^{2m/3})$ residues have short orbits, giving $b'=(1+o(1))b/f_0$. Each gate pair uses $3m_0$ bits, so the root has $3m_0ab'=(6+o(1))n$ edges because $w_0J=(1+o(1))n$, $\log_2 P=2w_0+O(\log n)$ and $J\log n=o(n)$. Degrees and local digit bits are $O(\sqrt n\,\lambda^{10})$, allowing $2^{O(\sqrt n\,\lambda^{10})}\operatorname{poly}(n,q_*)$ entry time.

## 3. Contraction and TM2

We specialize OpenAI's packet deformation to scalar coefficients. [Pinned Appendix D proof](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/quantitative-contraction.tex).

Represent either side of each fixed tape head by a TM2 stack, nearest first, with the current cell on the right stack and vacant tops blank. Each tape step takes boundedly many stack operations. Pop input least significant bit first. Push stripped output most significant bit first, clear work stacks, and halt in the Mathlib haltList configuration with identity Boolean encodings.

## 4. Contraction bound

Write $s=n$, $\lambda=\lceil\log_2 s\rceil$, and $H=\lceil s/\lfloor\lambda^{2/3}\rfloor\rceil$. Trial divide below the fixed threshold.

### 4.1. Arithmetic and recursion parameters

Find a monic irreducible binary f of degree $4\lambda$ by trial division and set $k=\mathbb F_2[U]/(f)$. At a call use
$$
 \mathcal R=k[Z,\pi_1,\ldots,\pi_d]/(Z^{q_*}-1,\pi_1^{p_1},\ldots,\pi_d^{p_d}),
$$
with ancestor precisions $p_i$. Extend its parity ring to k. The fresh $\pi$ gives $F=k(\pi)$ and the child truncation $\mathcal O_{p_t}=\mathcal R[\pi]/(\pi^{p_t})$. Reduction modulo the fresh variable returns the original contraction, so each level starts with precision one in its own variable. Scalar inverses remain valid by scalar extension despite zero divisors in the truncated ring. Distinct k constants differ by units. Dense coefficient dimension is $q_* s^{O(\log\lambda)}$ at depth $O(\log\lambda)$; polynomial-length rational and direct truncated arithmetic cost $q_*^{O(1)}s^{O(\log\lambda)}$ per operation. Multiply isolated vertices separately.

M counts edges. At $M\le H$ sum the $2^M$ edge assignments. Otherwise $r=6$, $u_d$ is the largest $u\ge0$ with $6^{2u}\lambda^{200}\le s$, and
$$
 \epsilon_*=(2\log_2 6)^{-1},\quad
 \tau=16\lceil\log_2(\lambda+2)\rceil,\quad a=u_d+\tau,\quad B=2^a,\quad Q=6^{2u_d}.
$$
Thus $u_d=\epsilon_*\lambda-O(\log\lambda)$, $T=\sqrt Q=\Theta(\sqrt s/\lambda^{100})$, $B<s^{.194}$ and $2^\tau Q=o(H)$. Depth is $O(\log\lambda)$ (§4.2). Trial divide small inputs.

### 4.2. One-sided labeling and port packing

Balance root words on each side. With word counts $A_\xi,U_\eta$ the load is $N_{\xi,\eta}=3m_0 A_\xi U_\eta$. Its relative error is $O(\lambda^{-91})$, since T divided by the two transform sizes $a,b'$ is $O(\lambda^{-92})$ and $O(\lambda^{-91})$, respectively. Descendant packet degree is at most $2B$, maximum old degree $\Delta_{\rm old}=O(\sqrt{s}\lambda^{10}+B)$, and old-to-packet multiplicity at most $m_*=2^\tau$ because the old word fixes orientation.

Pad sorted old degrees by zeros and batch them in sets of T. Assign a permutation of the words in each batch. The spread in final word loads is at most $\Delta_{\rm old}$ by telescoping the batch ranges. For word $\xi$ and packet w the multiplicity $v_{\xi,w}$ sums independent variables $0\le Y\le m_*$ with total mean $\deg(w)/T<1$. Put $a_*=1+1/m_*,\,J_*=32m_*\lambda$. Convex chord bounds give $\mathbb E a_*^Y\le1+2\mathbb E Y/m_*$, so $\mathbb E a_*^{v_{\xi,w}-J_*}\le e^{2-16\lambda}$. Sum over words and packets to get below one. Minimize the exact conditional sum of batch-average products over unused words. Hence $v_{\xi,w}<J_*$.

Initially sample packet words independently. For any $(\xi,\eta)$, its load is a sum of independent $0\le Y\le J_*$ of total mean $\mu=m_\xi/T$, $m_\xi$ the old word load. $\mu=(1+O(\lambda^{-89}))M/Q$ by $T\Delta_{\rm old}/M=O(\lambda^{-89})$. Set $a'=1+1/(J_*\lambda^2)$, $\vartheta=\ln a'$, $U=\lceil(1+1/\lambda)\mu\rceil$, $L'=\lfloor(1-1/\lambda)\mu\rfloor$. Taylor's bound at $\vartheta J_*\le1/2$ gives $\mathbb E e^{\pm\vartheta Y}\le1\pm\vartheta\mathbb E Y+\vartheta^2J_*\mathbb E Y$. The potential satisfies
$$
 \mathbb E[(a')^{N_{\xi,\eta}-U}+(a')^{L'-N_{\xi,\eta}}]\le2e^{-\vartheta\mu/(2\lambda)}.
$$
Its sum over $Q=O(s)$ is below one since $\mu=\Omega(\lambda^{199})$, $J_*=O(\lambda^{17})$. Fix packet words by conditional expectation with polynomial-bit rationals. All loads are $(1+O(1/\lambda))M/Q$.

Group ordered labels by unordered coordinate pairs. Let K be the span of $\pi^j$ at equal-label coordinates $j<u_d$; each class has $k_C=2^{u_d}/|K|$ orientations. Pad each orientation to the class maximum rounded up to a multiple of $2^\tau$, denoting padded loads $P(\gamma)$. A packet takes a $2^\tau$ chunk from each orientation, with capacity $B_C=B/|K|$. Its slot bits omit K, and differing coordinates use bit orientation with opposite row and column conventions. Padding and the rounding $O(2^\tau Q)$ give
$$
 \sum_\gamma P(\gamma)=(1+O(1/\lambda))M,\qquad
 \sum_\gamma|P(\gamma)-M/Q|=O(M/\lambda).
$$
These bound capacity and deviation. Every coordinate, symbol and side has at most $M/r+O(M/\lambda)$ ports. A child keeps its old vertices and new packets of degree at most $2B$. Old degrees can only decrease. Its edges number at most $2M/r+O(M/\lambda)<.333333335M$ eventually. At all depths use $M>H$.

### 4.3. An integral interpolation description

Use the additive slot grid S of binary polynomials in $\pi$ of degree below a. Write $\chi(T)=\prod_{s\in S}(T-s)$ and $\alpha=\pi^{2a+2}$. For a packet's omitted subspace K put $L_K(T)=\prod_{k\in K}(T-k)$. Adjoining independent v changes L to $L^2-L(v)L$, proving additivity. The image $S_C=L_K(S)$ has size $B_C$ and subspace polynomial $\chi_C$, with $\chi_C\circ L_K=\chi$ by their roots and degrees. Write $x'=L_K(x)$ for the retained slot x. Use
$$
 W_{xy}(T)=\frac{\chi(T)}{\chi'_C(0)(L_K(T)-y'+x')}.
$$
Polynomial since $y'-x'\in S_C$. At $t\in S$ it routes by the projected xor shift $L_K(t)$, using translation invariance of $\chi_C'$ at roots and identity at zero.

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
using $\sum j^2/2^j=6$. Evaluation at $-t/\alpha$ loses at most $3M(2a+2)$ more powers, covered by $p_t$. Recover $G(0)$, constant in $\pi$, by the identity over $\mathcal R\otimes_k F$. Center differences are units there. Degrees and scalar denominator lengths are polynomial. Use $d_*+1<s^4$ residue-distinct samples.

For active t, $D_t\ge2^\tau$. The term $1+3M(2a+2)$ divided by $MD_t/u_d$ is $O(\lambda^2 2^{-\tau})=o(1)$. The true packing capacities give $g=(1/4+o(1))M/u_d$ and $p_t\le(3/4+o(1))MD_t/u_d$. Thus $p_t=s^{O(1)}$ uniformly, independent of inherited precision.

### 4.4. Recursive evaluation at each center

At a center t and a sample $T=t+\alpha z$ with $i=\nu(t)<u_d$, $D=B/2^i$. Group the old vertices by symbol i. At active i, omit crossing terms if $\pi^i\in K$, since that coordinate's labels are equal. Otherwise the projected shift at t flips retained bit i, so same-group entries are kept and crossing rows and columns have equal bit i. For a raw difference with first retained bit j its image valuation is $f(j)=\sum_{k\in K}\min(j,\nu(k))$, with $\nu(0)=\infty$. Increments $f(j)-f(j-1)$ equal $2^{m_j}$, where $m_j$ is the number of omitted positions at least j. This follows by counting kernel vectors with their lower j bits zero.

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

Order rows by original group and auxiliary source, columns by original group and auxiliary target. Entries lie within groups, with signs one. A nonsquare group forces zero; otherwise multiply determinants. This also gives zero for rectangular original supports, since their group sizes cannot all balance. Each child keeps its group's tensors and uses the packet block determinant on its original ports. Its only marker inputs are incident to that group.

Compute such determinants over the finite ring by a polynomial division-free routine: for a square matrix A with top-left entry a and remaining block C and off-diagonal vectors r,s, compute $\det(I+tA)=\det(I+tC)(1+ta-t^2r(I+tC)^{-1}s)$ as a formal truncated series. The inverse is a geometric sum in $-tC$. Recurse on C and take the degree-$\dim A$ coefficient. Block elimination proves the identity. Entries use only stored packet data. A retained tensor uses its original entry routine and coefficient embedding.

### 4.5. Evaluating mode tuples with shared group tables

Partition the markers by their unordered source-target pair e. For a fixed coordinate and pair, exactly $2Q/r^2$ ordered labels carry that pair, so these packets have total capacity at most $(2/r^2+o(1))M$ by 4.2. The at most $a+1$ low values of n contribute $L_e$ markers on e in total. Over all packets their total is $O(M(a+1)2^{u_d-a})=o(M/\sqrt{u_d})$: the low count per packet divided by $B_C$ is at most $2(a+1)L_i/B_C\le2(a+1)2^{u_d-a}$. For the high modes, the spacing is $4C_i$ and $L_i/C_i=B_C/D$. Hence for any $\theta>0$, their logarithmic squarefree generating product is bounded by $\zeta(2)N_*/(8\theta)$ with $N_*=(4/r^2+o(1))M/D$. Indeed each packet contributes two directions and $L_i$ terms per positive index in a series of spacing $4C_i$, and the integral of $\log(1+e^{-x})$ is $\zeta(2)/2$, by integrating the absolutely summable alternating powers.


Enumerate polynomially many budgets $b_e\ge0$ of sum below $p_t$ on the 15 pairs. Count $A_e$ subsets of weight $b_e$ to label each e. For weights $w_1,\ldots,w_k$ on e, use the integer table counting suffix completions
$$
 C_{j,h}=C_{j+1,h}+C_{j+1,h-w_j},\qquad
 C_{k+1,h}=[h=0],
$$
where the second term is zero at negative remaining weight. Both branches advance to suffix $j+1$. The polynomial table unranks by comparing the index with $C_{j+1,h}$, subtracting it on the select branch. If any $A_e$ vanishes, skip the vector. Otherwise give e width $c_e=\lceil\log_2 A_e\rceil$ and set every use of a label with index at least $A_e$ to weight zero.

For each group build a table on its incident pair labels. Unrank each key and evaluate its child from 4.4. Contract over shared pair labels. Each tuple has one budget vector. Sum for the local interpolation value.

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

Scan tagged blocks in recursive index order on fixed tapes. Form one child and combine its output before the next. Flattening bounds each node area by its rank power, so rank depth j costs $q_*^{O(1)}s^{O(\log\lambda)}R^j$. For positive h and axes A,B,C take $S$ a power of m within factor m of $\min(A^{1/h_1},B^{1/h_2},C^{1/h_3})$, rounding up. The $O(ABC/S^{\sum h_i})$ padded block triples give exponent $x+y+z-(\sum h_i-\Phi(h)-\eta)\min(x/h_1,y/h_2,z/h_3)$ with log axes x,y,z, up to rounding. Sort operand requests by source and merge, then sort by tile and index. Sort and sum outputs by destination. Areas fit the work times logarithmic sort overhead.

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

Rank search processes stages $j=1,2,\ldots$ in order. At stage j it uses integer $K_j=2^{j+4}$, and for its integer shapes $h=(h_1,h_2,h_3)$, $0\le h_i\le K_j$, $\max h_i=K_j$, enumerates base lengths $m^{h_i}$ and rational dense bilinear decompositions until it finds one with rank below $m^{\Phi(h)+1}$. Also do this for fixed integer tile shapes, with rank below $m^{\Phi(h)+1/j}$. Check identities exactly and rank by integer powers. Section 4.7 makes every stage finite.

On input length s, run this search from its start for $b(s)=\lfloor\log_2(\lambda+2)\rfloor$ elementary tape steps, including copying completed certificates. Use the last completed stage $j(s)\to\infty$, or trial divide before one exists. Usable certificate data has at most b bits. In particular $K_j,m,R\le 2^{O(b)}$; denominators and coefficient bit lengths after clearing are at most $O(b^2)$.

For a product with largest log dimension $A>0$, round each $K_j x_i/A$ upward and use the grid shape, or scalar multiply at $A=0$. Pad to the least power $\ell$ for which $m^{K_j\ell}\ge2^A$. By homogeneity, monotonicity and the $\ell_1$ Lipschitz bound, the exponent is at most
$$
 \Phi(x_1,x_2,x_3)+10A/K_j+O(K_j\log_2 m).
$$
For a fixed pair shape use its tiling bound with saving discounted by at most $1/j$, which adds at most $W/j+O(b+\lambda^{O(1)})$ to the exponent. Here W is the unscaled total width of the matching instance. All padding logarithms are $\lambda^{O(1)}$. Each level adds $O(b^2)$ coefficient bits from at most b cleared rational terms. Leaf products multiply polynomial-length integer arrays. There are $O(\log\lambda)$ packet layers. Rank depth is $O(A+1)$; scans and lifting multiply its cost by $q_*^{O(1)}s^{O(\log\lambda)}$, uniformly. Rank slack is $o(1)$ times width plus polylogarithms.

### Selecting a matching

Set $a=3/4$, $Y_i=S/3-x_i$. For $p_i=\cos^2\theta_i$, $\sum\theta_i=\pi/2$, let $d_i=1-p_i$, $h=\sum d_i$. The complementary-angle cosine identity gives $h+2\sqrt{d_1d_2d_3}=1$; AM--GM gives $h\ge3/4$. To bound $\sum d_i^2\le h^2/3+8h/3-2$, the endpoints $h=1,3/4$ follow from $\sum d_i^2\le1$ and equality of the d's respectively. In the interior all d are positive, and the independent fixed sum/product constraints give $2d_i=\lambda+\mu/d_i$ at a maximum. Thus two equal; writing the other as $v^2$ leaves both equal to $(1-v)/2$. Six times the claimed difference is $(1-v)(v-1/2)^2(4v+12)\ge0$. This gives $F_Q=aS+2D_X^2/S$ by square completion (zero at S=0). Thus with $\bar p=(\sum p_i)/3$ one has $\sum(p_i-\bar p)^2\le8(3/4-\bar p)$. Completing squares gives
$$
 \sum p_i x_i\le S\bar p+2D_X^2/S+(S/8)\sum(p_i-\bar p)^2\le(3/4)S+2D_X^2/S.
$$
Multiply scalars for zero widths. Normalize $\|w\|_2=1$ with $t=\sum w_e/\sqrt{15}$, $z=\sqrt{1-t^2}$. Use width forms on $w/\sqrt{15}$, so $W=t$. Degree and residual squared norms are $z^2p,z^2q$, $q=1-p$. Incidence satisfies $UU^\mathsf{T}=4I+\mathbf1\mathbf1^\mathsf{T}$; centered adjacency has eigenvalues 2 and -2 in dimensions five and nine. For projection squares D,R relabeling variance is $z^2(Dp/5+Rq/9)/15$, since the covariance is constant on equal, adjacent and disjoint edges with those traces. D is one fourth the centered vertex-sum squares. R subtracts D and the constant projection from the full square. The S indicator has residual square $12/5$. Cross-width differences have squares $4,4$, from eight coefficients and four vertex sums $\pm2$. By the three-differences identity, $\mathbb E D_X^2=z^2V_X/15$ with $V_X=(4/5)p+(4/9)q$.

Put $K=3/5-\delta$, $M=4/5$, $s_0=Mt$, $\sigma=S-s_0$. Its mean is zero, variance $v_S=4z^2q/225$ and absolute support at most $D_S=z\sqrt{4q/25}$. Write $v_X=z^2V_X/15$.

For a pair with exterior sum $E_i=S-x_i$, bridge $I_i$, and side difference $\Delta_i$, tile at $(2,h,2)$, $x=1/h\in[1/2,1]$. Its ideal exponent is $4+(h-1)^2/h$, a discount of $2-x$. The packed pair bound is the maximum of $E_i+\alpha I_i$ and $H_i=(1-\beta)E_i+I_i+\beta|\Delta_i|$, where $\alpha=(1-x)^2,\beta=(2-x)/4$.

For degree sum $U_i$ on pair i and residual part $J_i$ of $I_i-(W-S)/3$, $Y_i=2U_i-2J_i$ and $I_i=(W-S)/3+2U_i-Y_i/2$. The side difference is four times the vertex difference in the pair. Thus H has terms in $(s_0,W,\sigma,U_i,J_i,|\Delta_i|/4)$ with coefficients $(x/6,1/3,x/6,2+x/2,-x/2,2-x)$. The degree coefficients use orthogonal sum and difference with squares $1/3,1/2$. Residual $J_i$ has square $1/3$ and is orthogonal to $\sigma$ by symmetry and $\sum J_i=0$, with $\sigma$ square $12/5$. Cauchy gives H support $\mu_x t+R_x z$ with
$$
 \mu_x=1/3+2x/15,\qquad R_x^2=((2+x/2)^2/3+(2-x)^2/2+3x^2/20)/15 .
$$
Fix $K_*=.599\le K$. The bridge satisfies $I_i\le1/\sqrt{15}<.2582$. Let $K'=K_*-\alpha(.2582)$ and $Q_{K'}(s)=(K'-as)s/2$. If every matching has $F_Q>K'$, averaging $Q_{K'}(S)<D_X^2$ gives $Q_{K'}(s_0)<v_X+(a/2)v_S\le(4/75)z^2$. The difference from $(4/75)z^2$ is the concave quadratic
$$
 G(t)=((14t-4)/75)(1-t)-.4(.6-K')t .
$$
Use rows
$$
\begin{array}{c|ccc}
t\text{ range}&x&\text{H cap}&\text{lower endpoint gap for }G\\
[.599,.77]&1/2&.59161&.00060\\
[.77,.87]&5/8&.59584&.00119\\
[.87,.95]&4/5&.59338&.00189
\end{array}
$$
For H the first cap uses $\mu_x^2+R_x^2$. On the last two ranges $R_x^2t^2>\mu_x^2(1-t^2)$ at the left endpoint, so the support decreases. Square at that endpoint to check each cap. The positive G endpoints ensure a matching with $F_Q\le K'$. Since $E_i\le\Phi\le F_Q$, all its first pair bounds fit $K_*$. Its H and final bounds fit as well.

Enumerate at $t\le K$. Up to .95 choose the row by squared comparisons and minimize the maximum of pair bounds and $F_Q$, giving clock $K\sqrt{15}\|w\|_2$. Include integer scalings of $(2,1/x,2)$ for the three fixed x in each rank stage. In the angular range write $Q=Q_K$.

### Reducing the root clock near equality

Merge two pairs using [rank-or-swap](https://arxiv.org/html/2611.09764v1#S4) and [Fischer swap](https://arxiv.org/abs/2611.03880). Put $\mu=\sum w_e/15$, $v=\|w\|_2\sqrt{1-t^2}$. Diagonals x,y sum four and one widths. Cyclic widths $r_1,r_2,s_1,s_2$ each sum two. Order side means $r\le s$ by reversing the singleton labels. Let $D=s-r$, $V=(r+s-4\mu)/2$, $e_r=(r_1-r_2)/2$, $e_s=(s_1-s_2)/2$. The layout term $B_0=x+y+r+s-9\mu$ has relabeling mean zero.

Pair products near $(4,4,1)\mu$ cost at most $8\mu+4v$. Trace shapes $R_1\times S_1,S_1\times R_2,R_2\times S_2,S_2\times R_1$, with $R_i=2^{r_i},S_i=2^{s_i}$. Peel $m=\lfloor T\rfloor$ bits on diagonals, $T=.079\mu$. Put $U_{ij}=A_iB_j,V_{ij}=C_iD_j$ on peeled strings.

For logs write $x=2^j y$, $1\le y<2$, and $w=(y-1)/(y+1)$. Put $L=2\sum_{i=0}^{17}w^{2i+1}/(2i+1)$ and $U=L+2w^{37}/(37(1-w^2))$. The tail gives $L\le\ln y\le U$. With $L_2,U_2$ from $y=2$, use $j+L/U_2$ and $j+U/L_2$ then round outward at $10^{-6}$. Round clocks up to $10^{-6}$. Minimum overlap $77/659000000$; last right endpoints .055310 and .120500. First starts at zero. Lower logs exceed slopes.

Let P swap a bit pair and $C=I-P$.
$$
 \sum_{ij}\mathrm{tr}(U_{ij}V_{ij})=
 \sum_{ij}\mathrm{tr}(U_{ij}V_{ji})+
 \sum_{i<j}\mathrm{tr}((U_{ij}-U_{ji})(V_{ij}-V_{ji})).
$$
A P slot stacks A,C on R rows and B,D on R columns; C concatenates on S. Move one diagonal bit to each chosen side.

Let $W_{m-h}$ sum the products with h C slots and m-h P slots. In the orthogonal tensor basis $(e_{00},e_{11},e_{01}+e_{10},e_{01}-e_{10})$, j antisymmetric slots give eigenvalue $(-1)^j(-2)^h\binom jh$ for $W_{m-h}$, from the polynomial $z^{m-j}(2-z)^j$. For profile $\theta$ set $d=\lfloor\theta m\rfloor$, and center $[a,a+d]$ at $c_\theta m$ within one using integer a.
$$
 Q(j)=(-1)^a\sum_{h=0}^d(-2)^h\binom{j-a}{h}
$$
equals $(-1)^j$ there. Vandermonde coefficients in $(-2)^h\binom jh$ are $c_h=(-1)^a\sum_{i=0}^{d-h}(-2)^i\binom{-a}{i}$. Write $I=R+\sum_{h\le d}c_h W_{m-h}$. R is zero centrally; elsewhere b has coefficient $(1-(-1)^jQ(j))/\|b\|_2^2$. With k off-diagonal slots b has support and squared norm $2^k$. Pack b on inner axes with signed inputs and dot outputs. Eight edges give log area $<8\mu+2v+O(1)$ by Cauchy. Packing replaces peeled bits. Copy and scan costs are subleading. Clear the polynomial-bit dyadic denominator in the monic lift, sum, divide exactly and reduce mod two.

Set $a_*=8.989752,t_f=.079$, $G(a,b,c)=(c(a+b)-ab)_+^2/(4abc)$ on sorted axes. R shapes $(x-T+r_1,y-T+r_2,s_1+k)$, $(x-T+r_2,y-T+r_1,s_2+k)$. For words at $f=(m-h)/m\ge1-\theta$, use S as exterior sides. Shapes: $(x-fT+s_2,y-fT+s_1,r_2+fT)$ and side reversal. Exterior sums: $x+y+r+s-D-2T$ and $x+y+r+s+D-2fT$, respectively.

Symmetric clocks per $\mu$
$$
\begin{array}{cc|cc}
10^6\theta&10^6c_\theta&10^6(R_\theta-9)&10^6(B_\theta-9)\\
425697&278919&-10248&-10254\\
425655&278914&-10245&-10262\\
425570&278905&-10239&-10277\\
425430&278890&-10229&-10303\\
425188&278863&-10212&-10347\\
424777&278818&-10183&-10422\\
424082&278742&-10134&-10549\\
422888&278611&-10050&-10769\\
420814&278386&-9905&-11151\\
417180&277995&-9653&-11826\\
410680&277308&-9209&-13048\\
398553&276072&-8403&-15378\\
374169&273761&-6868&-20271\\
315613&268975&-3643&-33179\\
195126&262064&1117&-65558\\
28915&258074&3918&-130748
\end{array}
$$
For R grades to .696 interpolate the convex correction through $q=0,.38,.66,.696$, with $g_q=G(5.921,2.921,2+.079q)$. For chord slope b, intercept $g_q-.079qb$, and per-slot factor $2^b$ bounded by $L=1.0461765,1.0659831,1.0753402$ respectively. Extend sums to all grades using $2+L+Ls$ for the antisymmetric count, use $s=p(2+L)/((1-p)L)$ at $p=c_\theta\mp\theta/2$ for
$$
 9+g_q-.079qb+.079[\log_2(2+L+Ls)-p\log_2 s-2].
$$
Maximize over chords and tails. For $f_0=1-\theta$ the log count bound is $T[f\log_2(1/f_0)+(1-f)\log_2(1/\theta)]$. Both costs decrease, so at $f_0$ the symmetric bound is $9-2f_0t_f+G(6-f_0t_f,3-f_0t_f,2+f_0t_f)+t_f[-f_0\log_2 f_0-\theta\log_2\theta]$. Intervals $[\max(0,(R_\theta-a_*)/.659),a_*-B_\theta]$ overlap and cover $[0,.1205]$. Take first covering $D/\mu$.

Let $\delta=.000382$. Use tetrahedron at $t\ge1-\eta$ and define $e=v/\mu$. Rows give the upper e, linear slope $\ell_0$ and curvature remainder $H_2$:
$$
\begin{array}{ccccc}
q_{\max}&\eta&e_{\max}&\ell_0&H_2\\
0.00117&0.0008662&0.16131&0.046843&0.18286\\
0.00155&0.0008456&0.15938&0.046873&0.183408\\
0.00207&0.0008225&0.15718&0.046908&0.184071\\
0.00284&0.000796&0.15463&0.046952&0.184964\\
0.00407&0.0007637&0.15146&0.047012&0.186208\\
0.00628&0.0007226&0.14732&0.0471&0.188114\\
0.01099&0.000667&0.14153&0.047246&0.191393\\
0.02433&0.000586&0.13265&0.047537&0.198071\\
0.09024&0.0004588&0.11737&0.048352&0.215679\\
0.12&0.0002192&0.08111&0.048611&0.212093\\
.23&.000218&.08090&.04940&.33821\\
1&.000157&.06864&.06022&.33821
\end{array}
$$
 D is purely residual, so $D\le\sqrt{2q}v<.1205\mu$. Axes sum 6,3,2 edges with centered squares $(3.6,2.4,26/15)$ and degree squares $(1.5,1.5,5/6)$ by vertex sums. Use split Cauchy with $q_{\max}$ for light rows, full squares for high. Deviations below $(.26,.23,.18)\mu$. Box $[5.6396,6.280]\times[2.6909,3.231]\times[1.8047,2.275]$. If $G>0$,
$$
 -G_a=\tfrac12-b/(4c)-c/(4b)+bc/(4a^2),\quad
 G_c=(a+b)^2/(4ab)-ab/(4c^2),
$$
and $-G_b$ swaps a,b. Nonnegative, decreasing in a,b and increasing in c since $c<b<a$ and $c^2(a^{-2}+b^{-2})<1$ on the box. At $(5.6396,2.6909,2.275)$ get half-sum $<.341$, $G_c<.413$. Restoring D in R adds at most .341D since a,b move by $-D/2$ and c by $D/2$.
Word clock decreases in f by $2(.341)<2$, and G decreases with D. At symmetric references use $a_*\mu+B_0$ plus errors, with skew $-.659D$ for R and at most $D$ for words. For $z\ge z_0=.696$ clip $j=z/2$ to each tail. Exponent $H_3(j,z-j,1-z)+1-z$, with $H_3(x)=-\sum x_i\log_2 x_i$. Derivative in z $\log_2((1-z)/(2(z-j)))$ for fixed j and $\log_2((1-z)/z)$ otherwise. Both below $-.413$ since $((1-z_0)/(2(z_0-.49177)))^{1000}<2^{-413}$. At $z_0$, $9-2t_f+g_{z_0}+t_f[H_3(j,z_0-j,1-z_0)+1-z_0]$, with upper logs, fits $R_\theta$ in tails; restore skew.

Zero-skew deviations $(\Delta x+V\pm e_r,\Delta y+V\mp e_r,V\pm e_s)$ or exchanged. Subtract the R midpoint gradient from the core, with zero mean as for $B_0$. Write $g_\Sigma=\sum g_i$. Differences $(d_a,d_b,d_\Sigma)$ below $(.00530,.02330,.02006)$. For fractions p,q degree core $(-2d_a+d_b+d_\Sigma/2)$ times the singleton sum, with magnitude below .002678. Singleton vertex sums give residual $V=-\Delta y/2$. Remove mean and vertex lifts for $\Delta x,\Delta y$ Gram $\frac15\left(\begin{smallmatrix}8&2\\2&3\end{smallmatrix}\right)$; average variance divides by 9. For $q\le.23$ the row caps give $D/\mu<.05530$, omitting the last profile. For $y_d=d_b-d_\Sigma/2$ obtain $|d_a-.155y_d|<.000140$ and $|y_d|<.03332$, or .019471 without the last profile. The light degree coefficient is $<.001342$. Gram bounds give excess RMS pairs $(.000694\sqrt p,.00977\sqrt q)$, $(.000348\sqrt p,.005729\sqrt q)$ in v units. The differential uses $g_a-g_b,g_c$ on $e_r,e_s$, or exchanged. Bound by $(b|e_r+e_s|+c|e_r-e_s|)/2$ for $(b,c)=(.171771,.080865)$ or $(.144072,.068353)$, by gradient sum and difference. Side projection squares are $(1,1)$, $(2,0)$, by vertex sums.

Center widths as $u_i+u_j+r_{ij}$, $\sum u_i=0$, with zero residual vertex sums, and put $h_{ij}=u_i+u_j-r_{ij}$, $\|h\|_2=v$. The side forms are $P=h_A-h_B$ for disjoint pairs and $Q=2(u_i-u_j)$ for the singleton pair, up to signs. Average over the 45 edges of the graph on pairs joined by disjointness. Orient from smaller h to larger h (resolve ties by index); $k_i=2d_<(i)-6$ at pair i, so $\sum |P|=\langle k,h\rangle$. For every cut of the graph at most 30 edges cross, since its edges partition into 15 triangles (the perfect matchings). Thus total positive k and total negative magnitude are each at most 30.

With at most four entries of magnitude 6 per sign, concentrate each even mass to get $\|k\|^2\le2(4\cdot36+16+4)=328$. Otherwise five extrema intersect, hence form a star, as a triangle excludes a fourth. Reverse to make them sinks. Each remaining pair sends three arrows to the star, leaving a cubic graph with indegree $d_i$ and $k_i=2d_i-6$. With at most three $d_i=3$, $\sum d_i^2=15+2n_2+6n_3\le39$ by $2n_2+3n_3\le15$, where $n_j$ counts indegree j. If four have indegree 3 they form a star on five vertices, so each other pair has at most one incoming arrow. Five sinks are impossible. Then $\|k\|^2\le180+4(39)=336$. This gives $\mathbb E|P|\le\sqrt{336}v/45<.40735v$; sorting vertices gives $\mathbb E|Q|<.55778\sqrt p v$. With the core obtain $.06022v$ by Cauchy. For $.12<q\le.23$ the light references give $.046299+.000348+.005729\sqrt{.23}<.04940$ instead.

Sort u and set $b_{ij}=2(i+j)-10$ for labels $0,\ldots,5$. Degree lift factor four gives $\mathbb E(B|P|+C|Q|)/2$ with coefficient $Bk/90+Cb/60$ on h. Then $\sum b_i^2=280$, $\langle k,b\rangle\le\sum_{i\sim j}|b_i-b_j|=272$ (unordered edges). Each 4-set contributes $4(d-a)+2|a+d-b-c|$ to this sum. Five sinks at v give cross at most $9\sum_{i\ni v} b_i+\sum_{i\sim j,\ i,j\not\ni v}|b_i-b_j|$, giving $-104,-12,64,136,204,256$ for the six v. Reflect for sources.

Four sinks at v lose their penalties $L_i=2\sum_{j\sim i}(b_j-b_i)_+$. Star sums less largest are $232,140,100,64,28,4$ by vertex; reflect for sources. With four of each sign, optimal centers 5 and 0 have additive losses since shared arrows agree with b. At 5 the deletion losses are $4,12,16,16,16$. If either includes $05$, combined loss is $\ge16$. Otherwise hub $05$ with three edges gives three triangles. Outside arrows cancel on nonhub vertices. Each triangle contributes $\le8$ nonhub squares, or $\le4$ if both hub arrows agree. Hub magnitude 4 needs two such triangles (6 excluded). Seven squares $\le32$, hence sum $\le320$ and cross $\le264$. At most three extrema in one sign gives its squares $\le156$.

Ordering by b gives indegree blocks $0;0;0,1;1,2;2,3,4;4,5;5,6;6;6$ by lower pairs and tied cliques. The square sum is 296. Cross $\ge268$ permits at most one unequal reversal (cost $\ge4$); ordered block indegrees imply a square increase $\le8$. For five sinks at 5, internal b order gives indegrees $0,0,0,1,1,2,2,3,3,3$, total squares 328 including the star. Unequal reversal gives cross $\le252$. Cross 264 means one reversal or two loss-4 reversals. Disjoint reversals add at most 16 squares. Opposite shared roles cancel there. Equal roles give tied b and distinct indegrees elsewhere, giving at most $24-8=16$. Thus squares $\le312$ there. Below 264 cross is $\le260$. Bounds $(304,272),(312,264),(320,260),(328,256),(336,252)$ give norm $<.046299$. Add core $(.000348\sqrt p+.005729\sqrt q)v$.

$V\pm e_i$ has two-edge coefficients $3/4,-1/4,1/4,1/4$. Diagonals are disjoint from these, so centered squares for $\alpha,\beta,\gamma$ are $3.1,1.9,37/30$. Pointwise caps $(1.761,1.379,1.111)e$. For RMS maxima add $(\sqrt{.2}+\sqrt{.4})e/2$ for $\max |e_i|/\mu$ to core RMS $(.517,.259,.13)e$, giving $(1.195,.937,.678)e$. As $\sigma=\alpha+\beta$ has residual square $8/5$, its RMS and pointwise caps are $(.422,1.265)\sqrt q e$. Thus $u''=2(\gamma\sigma-\alpha\beta)$ has mean absolute, pointwise and RMS maxima below $(2.82,7.68,4.66)e^2$.

Reference $u'$ core on $(\Delta x,\Delta y,V)/\mu$ has coefficients $(c-b,c-a,2c)$. At $(5.9,2.9,2.1)$ the degree/residual squared projections are $(1/300,25.686)$; references differ by at most $(.145,.145,.2)$. RMS maximum $(.026\sqrt p+1.69\sqrt q+.139)e$, using core RMS $(.517,.259,.13)e$. Add $(5.945\sqrt{p/5+q/9}+2.945\sqrt{2p/5})e$ by the side projections. Bound the four roots by $(x+r^2)/(2r)$ with $r=.87,.49,.423,.551$, in order. This is below $5.14e$ at endpoints. Pointwise u' norm below 10.8 by disjoint supports, with square at most $4(.945)^2+3.945^2+4.2^2/2+9+8.890^2$. Reference caps $U_0=1.0574,.8781$.

For $\ell=\ln(abc)$, initial core coefficients $(1/a,1/b,1/a+1/b+1/c)$, bounded by $(.171,.348,1.018)$. Its differential coefficients $1/a-1/b,1/c$ have absolute sum and difference at most $.331,.678$. Therefore initial RMS maximum is below $.602e$. Write U for the degree singleton sum over $\mu$. Degree axes are $\mp1.5U\pm(e_i)_{\rm deg}/\mu$. Set $J=(|P_D|+|Q_d|)/2$. The squared maximum has mean at most $2.25/15+.2575+1.5(.077+4.33/30)<.8601^2$ in units $pe^2$. Indeed, for ordered matching pair sums $A,B,C$ of sum zero and $d=C-A$, the product sum is $\sum A^2-3B^2+|B|d\le(2/\sqrt3)\sum A^2$ by Cauchy. Thus $\mathbb E|UP_D|<.077pv^2$ after undoing normalization. Also $|UQ_d|=2|u_i^2-u_j^2|$. Sorting the six squares gives coefficients $-5,-3,-1,1,3,5$. On the zero-sum space this diagonal is bounded by $4.33 I$ since $(5-4.33)\sum_{j=-5,-3,-1,1,3}(4.33-j)^{-1}<1$ using weighted Cauchy on the other coordinates. Divide by 30. Degree squares $1.5,1.5,5/6$ follow by orthogonality. Residual squares $1.6,.4,.4$. Side residuals agree up to sign.

If $G>0$
$$
 G''=\frac{2(u'^2+uu'')-4uu'\ell'+u^2((\ell')^2-\ell'')}{4abc}.
$$
High row: axes $\ge(5.7714,2.8039,1.905)$, RMS of $u',\ell'$ at most $Xe,Ye$, $u_+\le U$, $|\ell''|\le Je^2$, with $X=5.14+4.66ey,Y=.602+.678ey,U=1.0574+10.8ey+3.84e^2y^2,J=.678$. Integrate $[2(X^2+2.82U)+4UXY+U^2(Y^2+J)]/(4abc)$ against $1-y$ by $y^k\mapsto1/((k+1)(k+2))$. At $e=.0849$ gives remainder below .33821 for both high rows.

Light rows use $s=a+b$, $\sigma=\alpha+\beta$, $r=sc/(ab)$, $\lambda_r=\ln r$. For $r>1$,
$$
 G=\tfrac{s}{2}(\cosh\lambda_r-1),\quad
 G''=\sigma\sinh\lambda_r\lambda_r'+\tfrac{s}{2}[\cosh\lambda_r(\lambda_r')^2+\sinh\lambda_r\lambda_r''].
$$
For a light row let $r_q,p_q$ round $\sqrt{q_{\max}},\sqrt{1-q_{\max}}$ up to $10^{-6}$ and take e at its cap. Lower axes $a,b,c$ for arithmetic are $5.921-1.761e,2.921-1.379e,2-1.111e$. Use $S_0=8.842-1.265r_qe,S_1=8.909261+1.265r_qe$. For $r=1+u/(ab)>1$, $\sinh\lambda_r\le W/(ab)$ with $W=.8781+10.8ey+3.84e^2y^2$.
 Core coefficients $d_1=1/s-1/a,d_2=1/s-1/b,d_\Sigma=2/s+1/c-1/a-1/b$ give degree magnitude $<.016877$. On residuals the pair $(d_1,d_2-d_\Sigma/2)$ differs from $(-.05575,-.33254)$ by at most $(.00006,.00420)$ on low-q refs. By Gram the center RMS is below .097841; add $.00006(.422)+.00420(.259)$, for $(.016877(.259)\sqrt p+.09896\sqrt q)e$. Sum and difference coefficients below $A_d=.33674,B_d=.16328$, from $(1/b-1/a\pm1/c)/2$. Write $P_d,Q_d$ for the side sum and difference forms and $P_D$ for the degree part of $P_d$. For the moment $\mathbb E|P_D Q_d|$, use sorted vertex gaps $g_i=u_{i+1}-u_i$ and measure the squared degree norm by $g^{\mathsf T}Hg$, where $H_{ij}=2(\min(i,j)+1)(5-\max(i,j))/3$, $0\le i,j<5$, by centered step vectors and lift factor four. On $a<b<c<d$ with complement $x<y$, the two fixed-sign terms in the first factor sum to $v\cdot g=2(u_d-u_a)$; remaining term $p\cdot g=u_a+u_d-u_b-u_c$. Singleton factor $q\cdot g=2(u_y-u_x)\ge0$. Thus the total moment is bounded by $g^\mathsf T M g$, with
$$
 M=\tfrac1{90}\sum_{a<b<c<d}(vq^\mathsf T+qv^\mathsf T+\lambda pp^\mathsf T+qq^\mathsf T/\lambda)
$$
using weighted square completion. In lexicographic order take weights
$$
 (1.25,1.9,1.95,2.8,2.6,2.5,3,3,2.45,2.15,7.65,2.95,2.9,1.9,1.4).
$$
Writing $A=.215H-M$, gives the entrywise floor of $10^4A$ minus $5I$ as
$$
 \begin{pmatrix}
3626&404&-624&-537&-553\\
404&181&-246&-39&-523\\
-624&-246&2375&-219&-565\\
-537&-39&-219&181&412\\
-553&-523&-565&412&3562
\end{pmatrix}.
$$
Leading minors: $3626,493090,1005211910,58916133191,15895523008663$. Hence positive definite. Fractional errors <1 give a matrix bounded below by $-5I$ by the row-sum norm. Hence $A$ is positive definite and the degree moment is at most $.215\|w_D\|_2^2$. Residual adds at most $\sqrt{2pq/45}v^2$ by Cauchy--Schwarz, and $\mathbb E P_d^2\le(p/5+q/9)v^2$ and $\mathbb E Q_d^2\le(2p/5)v^2$. Thus squared RMS of $(A_d|P_d|+B_d|Q_d|)/v$ is bounded by $C_0-C_1q+C_2\sqrt{q(1-q)}$, where
$$
 C_0=A_d^2/5+2B_d^2/5+2A_dB_d(.215),\quad C_1=C_0-A_d^2/9,\quad C_2=2A_dB_d\sqrt{2/45}.
$$
Maximum on $[0,1]$ is $C_0-C_1/2+\sqrt{C_1^2+C_2^2}/2<.24461^2$. Sum the two caps for $A$.

For $\gamma$, the RMS square of $\max(|e_r|,|e_s|)$ in units $v^2$ is at most $.2575p+q/36+\sqrt{pq/90}$, by $P_d,Q_d$ moments. Its maximum is below $.51868^2$ by the Cauchy bound for $C_0,C_1,C_2$. $\mathrm{Var}(V)=v^2/60$ by the singleton form and Gram. Hence RMS below $(.51868+.12910)e<.6478e$.

For $\lambda_r''=P_+-P_-$ use mean and point caps $e^2(M_\pm,N_\pm)$, where $P_+=(\alpha/a)^2+(\beta/b)^2$, $P_-=(\gamma/c)^2+(\sigma/s)^2$.
Set $P=a^{-2},Q=b^{-2}$ and $F_{A,B,C}(q)=A(1-q)+Bq+2C\sqrt{q(1-q)}$. Use the following triples for $M_+,N_+$:
$$
\begin{split}
M:&\ (.8601^2(P+Q),(1.6P+.4Q)/9+J_0/3,.8601(J_0+(P+Q)/6)),\\
N:&\ (1.5(P+Q),[1.6P+.4Q+\sqrt{(1.6P-.4Q)^2+.16PQ}]/2,
\sqrt{1.5(1.6P^2+.4Q^2+.4PQ)}).
\end{split}
$$
Here $J_0=\sqrt{(1.35P^2+.15Q^2-.1PQ)/9}$. In residual units the two axes are $X\pm u,Y\mp u$, with core squares $1.35,.15$, inner product .05, and $u$ orthogonal of square $1/4$. Cauchy on $|u||PX-QY|$ and the opposed degree axes gives M. Residual Gram entries $1.6,.4,-.2$ give N by spectral and mixed norms. Round these and $\sqrt{q(1-q)}$ up at $10^{-7}$, and use the row end when $A\ge B$ and its lower derivative is positive. Else use $(A+B+\sqrt{(A-B)^2+4C^2})/2$ with upward rounding. At light row Q use local side RMS squares. For $J(q)=A(1-q)+Bq+C\sqrt{q(1-q)}$ with $A>B$, take the universal RMS cap u unless $C(1-2Q)/2>(A-B)\sqrt{Q(1-Q)}$. Then take $\min(u,\sqrt{J(Q)})$ by concavity and the derivative. Round roots up at $10^{-7}$ for the test and value. For the initial log derivative use $(A,B,C,u)=(C_0,A_d^2/9,C_2,.24461)$ and call it h. For the third axis use $(.2575,1/36,1/\sqrt{90},.51868)$ and add .1291, for $m_c$. Thus $M_-$ is the squared sum of $(m_c/c,.422r_q/S_0)$, and $N_-$ the squared sum of $(\min(\sqrt{37/30},.91288p_q+.63246r_q)/c,1.265r_q/S_0)$. Mixed point bounds increase to row ends. Use $J$ rounded up at $10^{-6}$ from $\sqrt{M_+N_++M_-N_-}$ since $(P_+-P_-)^2\le P_+^2+P_-^2$. Then $Y=A+Jey$ with $A=.016877(.259)p_q+.09896r_q+h$. Set $R=1+W(1)/(ab)$ and $\mathcal C=(R+1/R)/2$. Integrate
$$
 (W/(ab))(.422r_qY+S_1M_+/2)+(S_1/2)\mathcal C Y^2
$$
against $1-y$ and round up to $H_2$ at $10^{-6}$. Round $.046299+.000348p_q+.005729r_q$ similarly for $\ell_0$.

The flat branch preserves $G'$. Minimize $B_0$ plus the largest correction by rational comparison. Its mean bound gives $\mu(a_*+\ell_0e+H_2e^2)+o(\|w\|_2)$, also for $v=0$. In units $\|w\|_2/\sqrt{15}$ the leading cost is
$$
 f(e)=\frac{a_*+\ell_0 e+H_2e^2}{\sqrt{1+e^2/15}} .
$$
It increases up to the cap since its derivative sign is that of $\ell_0+(2H_2-a_*/15)e+H_2e^3/15$, positive by $\ell_0+\min(0,2H_2-a_*/15)e_{\max}>0$. For each row the normalization $e_{\max}^2(1-\eta)^2>15\eta(2-\eta)$ and squared inequality
$$
 (9-15\delta)^2(1+e_{\max}^2/15)-(a_*+\ell_0e_{\max}+H_2e_{\max}^2)^2>0
$$
hold, the latter with gap above $1.43\cdot10^{-5}$. Hence fit $K_1=\sqrt{15}K$.

For $.95\le t\le1-\eta$ set $h=1$ and minimize $\Phi$. The first pair bound is absorbed. H support $(7t+\sqrt{41}\sqrt{1-t^2})/15$ decreases from below .577. If $t\le.99884606$, the all-fail quadratic gap $((14t-4)/75)(1-t)-.4\delta t$ is positive by concavity and both endpoints.

For larger t set $z_* =.04803>z$, $m=S/3$, $d_i=x_i-m$ and $D^2=\sum d_i^2$. A centered unit contrast of the $x_i$ has total square 4 before normalization. Its vertex sums are $-2a_i$ twice each for contrast coefficients $a_i$, hence degree and residual squares 2 each. This gives $D^2\le(2/15)(\sqrt p+\sqrt q)^2z^2$ and $|d_i|\le\sqrt{4/45}(\sqrt p+\sqrt q)z$ by the centered coordinate indicator of square $2/3$. With $S\ge.8t-.4\sqrt qz$, at row end Q use $r$ below with $|d_i/m|\le r$ (bound $\sqrt p+\sqrt q$ by $\sqrt{1-Q}+\sqrt Q$ up to $Q=.23$, or $\sqrt2$ for $Q=1$).

Write $e_i=d_i/m,u=\sum e_i^2,v=e_1e_2e_3$. The cyclic ratio sum in units m minus three is $(3u/2+u^2/4-9v)/(1-u/2+v)$ by symmetric sums. The bound $\Phi\le S/2+\sum_i x_jx_k/(4x_i)$ gives a coefficient of $D^2/S$ at most $3/4$ times $(3/2+u/4-9v/u)/(1-u/2+v)$ (use equality at zero variance). Take the worse sign $v\le0$, with two nonnegative magnitudes summing to $s\le r$ and product $\tau s^2$, $0\le\tau\le1/4$. Then $u=2s^2(1-\tau),v=-\tau s^3$. The last ratio is
$$
 \frac{3/2+s^2(1-\tau)/2+(9/2)s\tau/(1-\tau)}{1-s^2(1-\tau)-\tau s^3}.
$$
For $0<s<.08$ the numerator is below 1.625 and its $\tau$ derivative exceeds $4.46s$. The denominator exceeds .993 and its derivative is at most $s^2$. Thus it increases to $\tau=1/4$, then in s to r. The row coefficient C rounds up $\frac34(3/2+3r^2/8+3r/2)/(1-3r^2/4-r^3/4)$. For $q\le.00117$ take $r=.055615,C=1.19126$. Failure of all gives $(K-as_0)s_0<Cv_X+a v_S\le C(4/75)z^2$. The concave gap $.48t(1-t)-.8\delta t-C(4/75)(1-t^2)$ is positive at $.99884606,1-.0008662$.

For $q>.00117$, the K6 matching hull has degree-one nonnegative weights with triangle sums $\le1$. At a tight triangle, cut weights mix the nine once-crossing matchings and fix internal weights. When triangles are slack, extreme degree solutions have forced leaf edges and odd cycles: excess edges or even cycles perturb. The two half-weight triangles violate the triangle bounds. The uniform residual ball of radius $1/\sqrt{15}$ fits by edge/triangle squares $3/5,9/10$, and slacks $1/5,2/5$. For $q\le.23$ set $R=w_R/\sqrt{15},r'=R/\|R\|_2$. Mix matchings with marginal $1/5+r'/\sqrt{15}$ from the residual ball. Mean S is $s_0-z\sqrt q/15$. Set $u'=u/\sqrt{15}$. For $g_{ij}=u_i'u_j'$, $s_k=\sum_i(u_i')^k$, vertex sums are $-(u_i')^2$, so subtract constant $s_2^2/60$ and degree $(s_4-s_2^2/6)/4$ from $(s_2^2-s_4)/2$ to get $\|g_R\|_2^2=(21/40)s_2^2-(3/4)s_4\le(2/5)s_2^2$. Here $s_2=pz^2/60$. Degree contrast square has uniform mean $(4/75)pz^2$ and incidence coefficient $8g$ by $D_D^2=4\sum_{ij\in M}(u_i'+u_j')^2$. Hence its mixture mean is below $.075108pz^2$.

The residual contrast square is $4\sum_{e\in M}R_e^2-(4/3)(\sum_{e\in M}R_e)^2$. Let $v=\max r_e'\le\sqrt{3/5}$. Other edges at each endpoint sum to $-v$, so their disjoint negative entries have square $\ge v^2/2$. Hence $\sum_e(r_e')^3\le v(1-v^2/2)\le(7/10)\sqrt{3/5}$. The first mean is at most $4(.2+.14)\|R\|_2^2$. Jensen gives subtraction $\ge(4/45)\|R\|_2^2$, yielding $(286/3375)qz^2$.

For the cross term write $U_e=u_i'+u_j'$. The degree contrast is $-2U_e$ and the residual contrast is $2(R_e-\overline R_M)$ by vertex sums. The cross term is $-8\sum_{e\in M}U_e R_e$. Its uniform mean vanishes. Its mixture mean has magnitude at most $8\|u'\|_2\|R\|_2\|l-\tfrac13\mathbf1\|_2/\sqrt{15}$ where $l_i=\sum_j (r_{ij}')^2$. The remaining $K_5$ must cancel the incident entries. The $K_5$ incidence product $3I+\mathbf1\mathbf1^\mathsf{T}$ forces remaining square at least $l_i/3$ by Cauchy against the sum-zero entries. Thus $l_i\le3/4$, $\sum l_i=2$ and $\sum l_i^2\le11/8$ by concentration. The cross mean is bounded by $.05795\sqrt{pq}z^2$ since $\|l-\mathbf1/3\|^2\le17/24$.

Average $aS+CD^2/S$ using the row lower S below $.8t-.4\sqrt q z$. A matching achieves this bound, at most $.6-bz+Lz^2$ with
$$
 L\ge C\bigl[.075108(1-Q)+(286/3375)Q+.05795\sqrt{Q(1-Q)}\bigr]/S_{\min}-.3.
$$
The bracket increases up to .23. For $q>.23$ use the ball's matching with $S\le s_0-z\sqrt q/15$. The function $aS+CD^2/S$ increases there by $S>.779,C<1.222,D^2\le(4/15)z^2,z<.049$. Thus use $L\ge(4/15)C/S_{\min}-.3$, with its lower S estimate.
$$
\begin{array}{ccccccc}
Q&r&C&S_{\min}&z_{\min}&b&L\\
0.00155&0.05589&1.1916&0.79832&0.0411155&0.00171026&-0.18446\\
0.00207&0.056214&1.19201&0.798202&0.04055025&0.0019685&-0.18387\\
0.00284&0.056623&1.19253&0.798053&0.03989193&0.00227486&-0.18311\\
0.00407&0.05717&1.19322&0.797851&0.0390745&0.00266458&-0.18209\\
0.00628&0.057963&1.19423&0.797554&0.03800891&0.00318982&-0.18059\\
0.01099&0.059251&1.19586&0.797062&0.03651787&0.00396232&-0.17808\\
0.02433&0.061721&1.19901&0.79608&0.03422946&0.00524166&-0.17307\\
0.09024&0.067919&1.20698&0.793305&0.03028843&0.00779903&-0.15914\\
0.12&0.069636&1.20921&0.792421&0.02093685&0.01501998&-0.15488\\
0.23&0.07381&1.21466&0.789863&0.02087947&0.0173205&-0.14358\\
1.0&0.077903&1.22005&0.795874&0.01771934&0.02397915&0.1088
\end{array}
$$
Lower q and eta give b and lower z. At endpoints through $z_*$, $bz-Lz^2-\delta>0$. It increases for negative L and is concave otherwise.

Ordinary calls use the paired schedule and first $u=1$ bound with $\delta=0$ for $.95\le t<1$, and $F_Q=.6$ at one. They fit $K_0=(3/5)\sqrt{15}$. Tetrahedron root-only; compare squared norms.

Use delimited tapes, mergesort and local joins. Keep completed tables idle and children on top, charging scans and polynomial-bit counters.

### Joint evaluation of the first child table

A root packet depends on its marker bag. Graph and ports are independent of the choices. Isolated root packets can keep their labels and contribute scalar entries. If the child has at most H edges, enumerate its internal assignments separately for each root table key.

Otherwise apply 4.1--4.5 with extra constraints on the new-side root packets. For each incident root pair e, attach weight $B_C$ at each packet of that pair at the fixed root coordinate, zero elsewhere. By 4.2 its total is $C_e=(2/r^2+o(1))M_0$. Require each coordinate and symbol of the new labels to receive at most $(1+1/\lambda)C_e/r+1$ of this weight. Under independent uniform words the mean is $C_e/r$ and every contribution is at most B. The potential with base $1+1/(B\lambda^2)$ has expectation $\exp(-\Omega(C_e/(B\lambda^3)))$. Join these $O(r^2u_d)$ potentials to the existing second-stage potential before fixing words. The sum is $o(1)$ and uses the same rational conditional products. The labeling is independent of array indices.

At each center, route a root bag to the group containing its packet vertex. Those vertices are retained old vertices in the grandchildren, with their array entries specialized to the local root choices. Split each root pair budget $b_e$ into $r$ nonnegative sub-budgets according to this routing. With five root pairs, there are polynomially many splits. Suffix tables rank and unrank restricted subsets, whose concatenation enumerates full choices bijectively.

For each split and current budget, form a grandchild table indexed by restricted root and incident current labels, evaluating entries by scalar recursion. The root generating function now uses capacity at most $(1/r+o(1))C_e$ per restricted root pair, root mode spacing and precision. Thus the restricted root label width at any grandchild is at most $\sqrt{5/6}\sqrt\Xi R_0+o(R_0)$, by the 4.5 Cauchy--Schwarz estimate with at most five pairs and total root budget at most the root precision.

Interleave three schedules. In units $\sqrt\Xi X$, the restricted root widths $e_j$ satisfy $e_j^2\le(5/6)b_j/p_{t_0}+o(1)$ by the restricted count, with total root sub-budget $b_j$ in j and root precision $p_{t_0}$. Thus $\sum_j e_j^2\le5/6+o(1)$ and $E=\sum_j e_j\le\sqrt5+o(1)$. Strict clock bounds absorb rank and width slack. Full keys cost $1.52+K_0\rho+o(1)<2.30$ when $E\le1.52$.

For $1.52<E\le2.175$ choose C to have the largest combined restricted root width b among the three pairs. Then $E/3\le b\le1.291$ and its complement has width $a=E-b\le1.45$. Prepare U and C, repeating the local clock over each half's own root choices, at a cost below $1.45+.779=2.229$ in normalized units. The two halves combine at exponent $\Phi(E-b,P,b)$ with $P<.779$ the exterior width of C, since it is an output area of the triangle product. The function is convex in b and monotone in all its individual axes. Use $b=E/3,1.291$ and $E=2.175$. The ideal rank exponents at shapes $(1.45,.779,.725)$ and $(.884,.779,1.291)$ are below $2.302$.

For the third schedule write $b_i$ for the root widths of the three pairs and $P_i=S-x_i$ for their output widths, all in the same normalized units. The last schedule chooses C minimizing $P_i-\frac25(b_i-E/3)$, by rational comparison. As $\sum_i b_i=E$, $P\le\frac23 S+\frac25(b-E/3)$. The angular support bound gives $\Phi(x)\ge(3/4)S$ by the equal-angle triple. Hence $(2/3)S\le(8/9)K_0\rho+o(1)<.692$, so $P\le.692+\frac25(b-E/3)$ in the range under consideration. Put $h=b-E/3$. The root norm inequality gives $|h|\le \Delta(E):=\sqrt{2(5-E^2)}/3$: center the indicator of two vertices by subtracting $1/3$ and apply Cauchy--Schwarz to the centered root width vector.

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

Pair table key width is at most $E/3+\Delta(E)\le2.175/3+\Delta(2.175)<.970$, by decrease on $[2.175,\sqrt5]$. Expanding only the missing labels of the pair costs below $.970+.779$. If the other two pair tables are $A(r_A,a',b')$ and $B(r_B,a',c')$, form $U(r_A,b',r_B,c')$ by multiplying along $a'$ once for all $r_A,r_B$. Here $r_A,r_B$ are the respective restricted key pairs and $a',b',c'$ are the triangle strings. The outer axes of this multiplication have log widths $Y=x_2+e_A$, $Z=x_3+e_B$, where $e_A,e_B$ are the pair root widths, and inner width is $x=x_1$. The sum $Y+Z\le 2E/3+.692-.6h\le2E/3+.692+.6\Delta(E)<2.29$. Its derivative is negative for $E\ge2.175$. Each $x_i\le2\rho+o(1)<.667$, by its four edge widths, and each two-axis sum $x_i+x_j<.779$ by the terminal rank. Thus
$$
 0\le x\le.667,\quad 0\le Y,Z\le1.637,\quad Y+Z\le2.29,\quad x+Y,x+Z\le1.749 .
$$
Put $m=\min(1.637,1.749-x)$. For $2m\ge2.29$ monotonicity and convexity on $Y+Z=2.29$ give $(x,m,2.29-m)$; otherwise use $(x,m,m)$. Convexity on pieces split at $.112,.604$ and monotonicity on the first piece reduce to $(.112,1.637,.653),(.604,1.145,1.145),(.667,1.082,1.082)$, with $\Phi<2.292$.
Contract U and C over their exterior tuple. Rerank by full keys and sum the disjoint budget splits before interpolation. Padded indices are zero. Stream costs are polynomial multiples of their areas. With rank slack the exponent is below $2.307$.

### 4.6. Total clock

For a call with M edges put $R=M/\sqrt{u_d}$. Child key width is $(\sqrt{5\Xi}+o(1))R$ and local assembly width $(K_0\sqrt\Xi+o(1))R$. Each child keeps $u_d$ and at most $\rho=.333333335$ of M. Thus an ordinary scalar call has structural exponent at most $(B_0\sqrt\Xi+o(1))R+H$, $B_0=\sqrt5/(1-\rho)>K_0$, by the ancestor geometric series plus local assembly or leaf enumeration. Across $O(\log\lambda)$ levels the polynomial centers, samples, budgets, arithmetic, coefficient arrays and scans contribute $O(\lambda(\log\lambda)^2+\log(q_*+1)\log\lambda)=o(s/\sqrt\lambda)$ uniformly. Gates and TM2 simulation are subleading.

Here $X=(6+o(1))s/\sqrt{\epsilon_*\lambda}$ bounds $R_0$, and $R_1\le\rho X$. The root clock is $(K_1\sqrt\Xi+o(1))X$, as root ranges fit $K_1$. The paired schedule still gives joint coefficient below 2.307; grandchildren with restricted root indices fit $(\sqrt{5/6}+\rho B_0)\sqrt\Xi X+o(X)<2.04\sqrt\Xi X+o(X)$. A first child below H edges costs $\sqrt{5\Xi}X+H+o(X)$. The root dominates; $6K_1\sqrt{\Xi/\epsilon_*}=\kappa_1$. Queries and replacing $\lambda$ by $L(n)$ add lower-order terms.

### 4.7. Rational shape rank

Use [Strassen's spectrum theorem](https://doi.org/10.1515/crll.1988.384.102) over $\mathbb C$: asymptotic rank is the maximum over additive, multiplicative, restriction-monotone characters $\phi$. Degenerations also are monotone: interpolate the Nth tensor power using $O(N)$ evaluations after clearing Laurent powers, then take Nth roots. The length-k dot product $B_i(k)$ with scalar leg i has character $k^{p_i}$, $0\le p_i\le1$, by sandwiching powers of k between powers of two. Matrix multiplication is a product of three such tensors, one per index.

Following [Uznański](https://arxiv.org/html/2610.10494v2#S5). For sectors $T_h$ disjoint on legs other than i and $p_i>0$, $\phi(T)^{1/p_i}\ge\sum_h\phi(T_h)^{1/p_i}$. To separate m sectors, sum $2m$ copies indexed by $\ell$ with variable substitutions
$$
 x_a\mapsto\sum_g\zeta^{\ell g}X_{ag},\quad
 y_{hb}\mapsto\sum_u\zeta^{\ell(u-h)}Y_{hbu},\quad
 z_{hc}\mapsto(2m)^{-1}\sum_v\zeta^{-\ell v}Z_{hcv},
$$
Use $g,u,v\in[1,m]$ and $\zeta$ of order $2m$. This retains $g+u=h+v$. Scale by powers $g^2,2hu-h^2,-2hv$ respectively. The power $(g-h)^2$ retains $g=h,u=v$, yielding $\bigoplus_h T_h\otimes B_i(m)$. In $T^{\otimes N}$ keep a fixed type $(n_h)$ on its unshared legs. Separation with $m'=\binom{N}{(n_h)}$ gives $2\phi(T)^N\ge(m')^{p_i}\prod_h\phi(T_h)^{n_h}$. Raise to $1/p_i$, sum multinomially and take Nth roots.

Write $C_{ij}(r,s)$ for polynomial convolution on input legs i,j with lengths r,s. Its rank is $r+s-1$ by evaluation and output flattening. Let $f_{ij}=\phi(C_{ij})$. For two length-s inputs $a,b$, put $p=a+tb$, $h=b-p_st^{s-1}$ with $p_s=[t^s]p$. Their lengths are $s+1,s-1$. For a common length-r multiplier f the analogous change on the outputs gives $fp$ and $fh+p_st^{s-1}(f-f_{r-1}t^{r-1})$. Scaling h inversely and its output directly leaves convolutions of lengths $s+1,s-1$ in matched sectors. Their source is $C_{ij}(r,s)\otimes B_i(2)$, so $f_{ij}^{1/p_i}$ is discretely concave in s.

In $C_{ij}(r,3s+r-1)$ split the long input at s and $2s+r-1$, the output at $s+r-1$ and $2s+r-1$. Scale the middle input directly and output inversely. Only corresponding sectors survive. The outer two are $C_{ij}(r,s)$; middle indices $(r-1-u,s+u+v,s+r-1+v)$ give $C_{ik}(r,s)$ for the remaining leg k. Thus
$$
 f_{ij}(r,3s+r-1)^{1/p_i}\ge 2 f_{ij}(r,s)^{1/p_i}+f_{ik}(r,s)^{1/p_i}.
$$
Replication gives $f_{ij}(mr,ms)\ge m f_{ij}(r,s)$: expand length-m blocks in powers of $t^m-1$, give blocks of indices a,b,c weights $-a,-b,c$, retain output $c<r+s-1$, and take the limit of zero total weight. Only remainders with $a+b=c$ survive. Evaluate the remainders at the m roots of $t^m-1$ to separate the copies. Restriction from equal lengths then gives $f_{ij}\ge\min(r,s)$.

For rational lengths set $g(r,s)=\sup_q f(qr,qs)/q$ with integral arguments. Replication aligns any finite approximations at a common multiple scale. Hence concavity and the tripling inequality transfer, using $3s+r$ for the long length. Extend g to real lengths by monotone homogeneous bracketing at factors $1\pm\delta$. Put $P_{ij}(t)=g_{ij}(1,t)^{1/p_i}$. The concave profiles are nondecreasing and satisfy $P_{ij}(3t+1)\ge2P_{ij}(t)+P_{ik}(t)$. Dividing by t gives a common limiting slope L. Iterating the summed inequality gives $P_{ij}(t)+P_{ik}(t)\le L(2t+1)$, with $L>0$ by positivity. The offsets above Lt are nonnegative and increasing by the secant bound. Thus $Lt\le P_{ij}(t)\le L(t+c_{ij})$ with $c_{ij}+c_{ik}\le1$ and $c_{ij}\ge0$.

For all $p_i>0$ differentiate $g_{ij}(r,s)=rP_{ij}(s/r)^{p_i}=sP_{ji}(r/s)^{p_j}$ where both profiles are differentiable. Euler's identity and the secant lower bounds give $1\ge p_is/(s+c_{ij}r)+p_jr/(r+c_{ji}s)$, extending by continuity. Nonnegativity of the resulting quadratic in $r/s$ implies
$$
 \sqrt{c_{ij}c_{ji}}\ge(\sqrt{p_ip_j}-\sqrt{(1-p_i)(1-p_j)})_+.
$$
The coefficients are $c_{ij}(1-p_j),1+c_{ij}c_{ji}-p_i-p_j,c_{ji}(1-p_i)$ and the middle one is at least minus twice the geometric mean of the outer two. For $\theta_i=\arccos\sqrt{p_i}$, if their sum S is below $\pi/2$, all $p_i>0$ and the preceding bound is at least $\cos(\theta_i+\theta_j)$. For $x_i=\cos\theta_i$, product-to-sum gives $\sum_{j\ne i}\cos(\theta_i+\theta_j)x_j=x_i+\cos S\cos(\theta_j-\theta_k)>x_i$ with j,k the other indices. Contradiction: $2\sum_{i<j}\sqrt{c_{ij}c_{ji}}x_ix_j\le\sum_i x_i^2$ by the offset row sums and AM--GM. Hence $S\ge\pi/2$.

Reduce angles to sum $\pi/2$. For positive $a_i$, planar unit vectors with consecutive turns $\pi-2\theta_i$ have pairwise inner products $-\cos(2\theta_i)$ opposite i. Squaring their weighted sum with lengths $\sqrt{a_ja_k/a_i}$ bounds $2\sum a_i\cos(2\theta_i)$ by $ab/c+ac/b+bc/a$. Hence the objective is at most $(a+b+c)/2+(ab/c+ac/b+bc/a)/4$. For sorted axes with $0\le c\le ab/(a+b)$, increase c to the threshold to get $a+b$ (b zero is immediate). Otherwise the reciprocal side lengths make a triangle and give equality. This is $\Phi$ in 4.5.

The weak Nullstellensatz gives a solution over a number field K. Tensor-power over K before descending. A basis and rational coordinate projection replace each K rank term by at most $[K:\mathbb Q]^2$ rational terms. Taking roots removes this fixed factor.

## 5. Strict comparison

Level 3 24fc4739-7b64-40d2-869f-b251f6e412b5 gives $2^{O(n/L(n)^{\gamma_3})}$, where $\gamma_3=\log_2(12/11)/2<1/2$. Since $L(n)^{\gamma_3-1/2}\to0$, $f(n)\le2^{n/(2L(n)^{\gamma_3})}$ eventually. Prior witness $g(n)=2^{n/L(n)^{\gamma_3}}$ has $f(n)/g(n)\le2^{-n/(2L(n)^{\gamma_3})}\to0$.
