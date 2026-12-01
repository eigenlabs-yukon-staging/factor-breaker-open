# Deterministic factoring with analytic partition estimates

For n the input bit length let $L(n)=\log_2(n+2)$, $\delta=3.7\cdot10^{-5}$, and
$$
 \kappa_1=\frac{\pi_{\rm c}}{2\ln2}\sqrt{30\log_2 6}\,(3/5-\delta).
$$
One uniform deterministic finite-alphabet Mathlib TM2 computes Nat.minFac on canonical binary input and output in time $2^{(\kappa_1+o(1))n/\sqrt{L(n)}}$, returning 2 and 1 at zero and one. Each allowed bound has a vanishing additive coefficient.

## 1. Divisor-prefix queries

For $N\ge2$, test lengths $k=2,\ldots,\lceil n/2\rceil$, then high prefixes at the first successful length to find its least factor. A composite has a factor at most $\sqrt N$; otherwise return N. Each query counts $xy=N$ with the given x length k and prefix, and y length at most $n-k+1$, since $x\ge2^{k-1}$. There are at most 2n queries.

For $1\le v<2^n$ the divisor count is eventually at most $2^{3n/\log_2 n}$: primes at most $\sqrt n$ contribute at most $\sqrt n\log_2(n+1)$ to its binary logarithm, and the larger primes have total exponent below $2n/\log_2 n$. If any valid $x_0$ exists, the divisor sets of nonzero $|x-x_0|$ have union size at most $2^{6n/\log_2 n}$. Thus some modulus $q_*=1,\ldots,2^{8\lceil n/\lfloor\log_2n\rfloor\rceil}$ isolates $x_0$. Compute bucket parities in $\mathbb F_2[Z]/(Z^{q_*}-1)$. A nonzero parity vector detects a solution. The number of moduli is $2^{O(n/\log n)}$.

## 2. A fused multiplication network

Take $\lambda=\lceil\log_2 n\rceil$ and the largest $m$ with $3^{2m}\lambda^{16}\le n$, and let $f_0=2m$, $J=3^{f_0}-1$, $a=3^m-1$, $b=3^m+1$. Thus $J=ab=\Theta(n/\lambda^{16})$ and $a,b=\Theta(\sqrt n/\lambda^8)$. Trial-divide if $m<1$. Set $w_0=\lceil(n+1)/(J-1)\rceil$, $B=2^{w_0}$. The operand digit counts $\lceil k/w_0\rceil$ and $\lceil(n-k+1)/w_0\rceil$ sum to at most J. Check padding, operand bounds and prefix locally.

Find monic irreducible g by trial division over $\mathbb F_3$ at degree $f_0$ and lift its coefficients. For the least power $P$ of three above $2JB^2$, work in $(\mathbb Z/P\mathbb Z)[U]/(g)$. Find a field generator by factoring J and testing powers $J/q$ for each prime $q\mid J$. Lift it to $\omega^J=1$ by canceling each successive residual with the nonzero derivative. This unique lift makes J and $1-\omega^k$ for $0<k<J$ units, so geometric sums give Fourier inversion. Lift $U\mapsto U^3$ similarly to a g-root, giving an automorphism $\sigma$ since it is invertible modulo three. Uniqueness gives $\sigma(\omega)=\omega^3$. These searches and lifts are polynomial since $3^{f_0}=O(n)$. Padding makes cyclic convolution ordinary.

For known target digits $d_j$ and convolution digits $a_j$, require $c_0=c_J=0$, $0\le c_j\le J(B-1)$ and $a_j+c_j=d_j+Bc_{j+1}$ for $j<J$. Unique correct carries follow by recurrence and $a_j\le J(B-1)^2$. Conversely the recurrence telescopes with weights $B^j$ to $xy=N$.

The recurrence residual has magnitude below $2JB^2<P$, so the equations hold over the integers if they hold modulo P. Write $\widehat f_k=\sum_{j<J}f_j\omega^{jk}$ for the invertible transform from above. It maps the cyclic shift $c_{j+1}$ to $\omega^{-k}\widehat c_k$ and maps convolution to a pointwise product. Fourier inversion gives the equivalent checks
$$
 \widehat x_k\widehat y_k=\widehat d_k+(B\omega^{-k}-1)\widehat c_k
 \qquad (0\le k<J)
$$
in the odd transform ring. Compute the transforms of d and powers of $\omega$ directly in polynomial time.

Use first gates $r<a$ and middle gates u for the three-multiplication orbits modulo b. With $j=r+as,k=u+bv$, the weight is $\omega^{asu+ru+brv}$. First gate r enumerates its $x,y,c$ digits with local restrictions and sends sums at $\omega^{asu+ru}$ for representative u. Its parity contribution is $Z^{\sum_s x_{r+as}B^{r+as}\bmod q_*}$. Gate u reconstructs the three transforms at $u+bv$ using $\omega^{brv}$ and tests the equations. Each omitted frequency is reached by multiplying by three from a checked residue and applying $\sigma$. Encode each wire field in $m_0=f_0\lceil\log_2P\rceil$ bits, excluding coordinates at least P. Carry and wire uniqueness count each valid factor pair once.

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
where the p_i come from its d ancestors. Extend its parity ring to k. The fresh $\pi$ gives $F=k(\pi)$ and the child truncation $\mathcal O_{p_t}=\mathcal R[\pi]/(\pi^{p_t})$. Reduction modulo the fresh variable returns the original contraction, so each level starts with precision one in its own variable. Scalar inverses remain valid by scalar extension despite zero divisors in the truncated ring. Distinct k constants give unit differences. Dense coefficient dimension is $q_* s^{O(\log\lambda)}$ at depth $O(\log\lambda)$; polynomial-length rational and direct truncated arithmetic cost $q_*^{O(1)}s^{O(\log\lambda)}$ per operation. Multiply isolated vertices separately.

Write M for the edge count. At $M\le H$ sum the $2^M$ edge assignments. Otherwise $r=6$, $u_d$ is the largest $u\ge0$ with $6^{2u}\lambda^{200}\le s$, and
$$
 \epsilon_*=(2\log_2 6)^{-1},\quad
 \tau=16\lceil\log_2(\lambda+2)\rceil,\quad a=u_d+\tau,\quad B=2^a,\quad Q=6^{2u_d}.
$$
Thus $u_d=\epsilon_*\lambda-O(\log\lambda)$, $T=\sqrt Q=\Theta(\sqrt s/\lambda^{100})$, $B<s^{.194}$ and $2^\tau Q=o(H)$. Depth is $O(\log\lambda)$ by the reduction below. Finitely many small inputs use trial division.

### 4.2. One-sided labeling and port packing

There are T words of length $u_d$. At the root assign both vertex sides evenly over the words. For word counts $A_\xi,U_\eta$ the load is $N_{\xi,\eta}=3m_0 A_\xi U_\eta$. Its relative error is $O(\lambda^{-91})$, since T divided by the two transform sizes $a,b'$ is $O(\lambda^{-92})$ and $O(\lambda^{-91})$, respectively. At a descendant packet degree is at most $2B$, maximum old degree $\Delta_{\rm old}=O(\sqrt{s}\lambda^{10}+B)$, and old-to-packet multiplicity at most $m_*=2^\tau$ because the old word fixes orientation.

Pad sorted old degrees by zeros and batch them in sets of T. Assign a permutation of the words in each batch. The spread in final word loads is at most $\Delta_{\rm old}$ by telescoping the batch ranges. For fixed word $\xi$ and packet w its multiplicity $v_{\xi,w}$ under independent permutations is a sum of independent variables $0\le Y\le m_*$ with total mean $\deg(w)/T<1$. Put $a_*=1+1/m_*,\,J_*=32m_*\lambda$. Convex chord bounds give $\mathbb E a_*^Y\le1+2\mathbb E Y/m_*$, so $\mathbb E a_*^{v_{\xi,w}-J_*}\le e^{2-16\lambda}$. The sum over words and packets is below one. Assign each vertex the unused word minimizing this exact conditional sum, whose terms are products of batch averages. Thus $v_{\xi,w}<J_*$.

For packets choose independent uniform words provisionally. For any $(\xi,\eta)$, its load is a sum of independent $0\le Y\le J_*$ of total mean $\mu=m_\xi/T$, $m_\xi$ the old word load. Uniformly $\mu=(1+O(\lambda^{-89}))M/Q$ by $T\Delta_{\rm old}/M=O(\lambda^{-89})$. Set $a'=1+1/(J_*\lambda^2)$, $\vartheta=\ln a'$, $U=\lceil(1+1/\lambda)\mu\rceil$, $L'=\lfloor(1-1/\lambda)\mu\rfloor$. Taylor's bound at $\vartheta J_*\le1/2$ gives $\mathbb E e^{\pm\vartheta Y}\le1\pm\vartheta\mathbb E Y+\vartheta^2J_*\mathbb E Y$. The two-sided potential has expectation
$$
 \mathbb E[(a')^{N_{\xi,\eta}-U}+(a')^{L'-N_{\xi,\eta}}]\le2e^{-\vartheta\mu/(2\lambda)}.
$$
Its sum over $Q=O(s)$ is below one since $\mu=\Omega(\lambda^{199})$, $J_*=O(\lambda^{17})$. Fix packet words by conditional expectation. Both potentials use exact rational products and polynomial bit time. All loads lie uniformly within relative $O(1/\lambda)$ of $M/Q$.

Group ordered labels by unordered coordinate pairs. Let K be the span of $\pi^j$ at equal-label coordinates $j<u_d$; each class has $k_C=2^{u_d}/|K|$ orientations. Pad each orientation to the class maximum rounded up to a multiple of $2^\tau$, denoting padded loads $P(\gamma)$. A packet takes a $2^\tau$ chunk from each orientation, with capacity $B_C=B/|K|$. Its slot bits omit K, and differing coordinates use bit orientation with opposite row and column conventions. Padding and the rounding $O(2^\tau Q)$ give
$$
 \sum_\gamma P(\gamma)=(1+O(1/\lambda))M,\qquad
 \sum_\gamma|P(\gamma)-M/Q|=O(M/\lambda).
$$
These are also the total capacity and load deviation bounds. Every coordinate, symbol and side has at most $M/r+O(M/\lambda)$ ports. A child keeps its old vertices and new packets of degree at most $2B$. Old degrees can only decrease. Its edges number at most $2M/r+O(M/\lambda)<.333333335M$ eventually. The same bounds apply at all depths with $M>H$.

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
The last inequality uses the chosen g. The geometric identity follows by summing the finite geometric series and its first moment. Hence it exceeds $d_*$. Also $q_t\le gu_d\le 3M$ for $M\ge u_d\ge2$, by $g\le(\sum_{\mathcal P}B_C)/(4(u_d-1))+1$. The local precisions are
$$
 p_t=1+3gD_t+3M(2a+2)\qquad(q_t>0).
$$
We next show how these suffice to recover $G(0)$ in $\mathcal R$, from the coefficients of $G(t+\alpha z)$ modulo $\pi^{p_t}$ for all positive multiplicities.

Put $E_t(T)=\prod_{q\ne0,t}((T-q)/(t-q))^{q_q}$ over the grid. Hermite recovery is
$$
 G(0)=\sum_{t:q_t>0} E_t(0)
 \Big[G(t+\alpha z)/E_t(t+\alpha z)\Big]_{<q_t}\Big|_{z=-t/\alpha}.
$$
Replacing $0,-t/\alpha$ by $T,(T-t)/\alpha$ gives the unique polynomial of degree below $\sum q_t$ with the prescribed jets: all other terms vanish at each center. The quotient is by unit power series factors $1+\alpha z/(t-q)$, so it loses no precision.

At valuation i, points q of smaller valuation have $\nu(q)=\nu(t-q)$. For each $1\le j<a-i$, there are $D_t/2^{j+1}$ points with $\nu(q)=i+j,\nu(t-q)=i$ and the same count with the roles reversed. Other differences vanish. Thus $\nu(E_t(0))$ is
$$
 (D_t/2)\sum_{j=1}^{a-1-i}j2^{-j}(q(i+j)-q(i))\ge -3gD_t,
 \qquad q(k)=g\max(0,u_d-k),
$$
using $\sum j^2/2^j=6$. Evaluation at $-t/\alpha$ loses at most $3M(2a+2)$ more powers, covered by $p_t$. Recover $G(0)$, constant in $\pi$, by the displayed identity over $\mathcal R\otimes_k F$. Hermite interpolation applies since distinct center differences are invertible there. Degrees and scalar denominator lengths are polynomial. To recover local polynomials use $d_*+1<s^4$ residue-distinct samples.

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


Enumerate vectors $(b_e)_e$ of nonnegative integers indexed by the $\binom r2=15$ pairs, with sum less than $p_t$. Their number is polynomial. A pair label encodes exactly the component of a mode tuple on e with total weight $b_e$. For each e compute the exact number $A_e$ of such components. For weights $w_1,\ldots,w_k$ on e, use the integer table counting suffix completions
$$
 C_{j,h}=C_{j+1,h}+C_{j+1,h-w_j},\qquad
 C_{k+1,h}=[h=0],
$$
where the second term is zero at negative remaining weight. Both branches advance to suffix $j+1$. Table size is polynomial. A component can be unranked from its index by comparing the index with $C_{j+1,h}$ and subtracting that block size exactly when taking the select branch. This uses polynomial bit time and space per label. If any $A_e$ vanishes, skip the vector. Otherwise give e width $c_e=\lceil\log_2 A_e\rceil$ and set every use of a label with index at least $A_e$ to weight zero.

For each group build a table on its incident pair labels. Unrank each key and evaluate its child from 4.4. Contract over shared pair labels. Each admissible tuple occurs at exactly one budget vector, so their sum is the interpolation value at the stated precision.

Each positive weight $b_e$ gives $A_e\le 2^{L_e}\exp(\theta b_e+\zeta(2)N_*/(8\theta))$. Optimize at $\theta=\sqrt{\zeta(2)N_*/(8b_e)}$; $b_e=0$ has one label.
For any set of k pairs, summing widths and using Cauchy–Schwarz and $\sum b_e<p_t\le(3/4+o(1))MD/u_d$ gives
$$
 \sum_{e\text{ in the set}} c_e
 \le k+\sum_e L_e+(\sqrt{k\,\Xi}+o(1))\,\frac{M}{\sqrt{u_d}},
 \qquad
 \Xi=\frac{3\zeta(2)}{2\,6^2(\ln2)^2}=\frac{\pi_{\mathrm c}^2}{4\,6^2(\ln2)^2}.
$$
Here $\pi_{\mathrm c}$ is the circle constant. Group key width is $(\sqrt{5\Xi}+o(1))M/\sqrt{u_d}+5$. For the vector w of all widths, the individual estimate and the Euclidean triangle inequality give $\|w\|_2\le(\sqrt{\Xi}+o(1))M/\sqrt{u_d}+\sqrt{15}$.

For each fixed integer shape h, 4.7 supplies rational bilinear certificates on axes $m^{h_i}$ of rank below $m^{\Phi(h)+\eta}$ for rational $\eta>0$. Enumerate dense arrays and test their integer identities and rank exactly. For evaluation clear the three arrays by denominator E. Use the integer polynomial ring with the monic lifted field relation and unchanged Z and truncation relations. A depth-j formula scales by $E^{3j}$: divide exactly and reduce modulo two. Fixed linear maps and monic leaf reduction keep coefficient lengths polynomial.

Scan tagged blocks in recursive index order on fixed tapes. Form one child and combine its output before the next. Flattening bounds each node area by its rank power, so rank depth j costs $q_*^{O(1)}s^{O(\log\lambda)}R^j$. For positive shape h and axes A,B,C take a power $S$ of m within factor m of $\min(A^{1/h_1},B^{1/h_2},C^{1/h_3})$, rounding up. The $O(ABC/S^{\sum h_i})$ padded block triples give exponent $x+y+z-(\sum h_i-\Phi(h)-\eta)\min(x/h_1,y/h_2,z/h_3)$ with log axes x,y,z, up to base-size rounding. Sort operand requests by source and merge, then sort by tile and local index. Sort and sum outputs by destination. Areas fit the work times logarithmic sort overhead.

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

A fixed rank-certificate search processes stages $j=1,2,\ldots$ in order. At stage j it uses integer $K_j=2^{j+4}$, and for its integer shapes $h=(h_1,h_2,h_3)$, $0\le h_i\le K_j$, $\max h_i=K_j$, enumerates base lengths $m^{h_i}$ and rational dense bilinear decompositions until it finds one with rank below $m^{\Phi(h)+1}$. Also do this for the fixed integer reference shapes of the listed pair tilings, with rank below $m^{\Phi(h)+1/j}$. Check the coefficient identities exactly and check the rational rank comparisons by integer powers. Section 4.7 makes every stage finite.

On input length s, run this search from its start for $b(s)=\lfloor\log_2(\lambda+2)\rfloor$ elementary tape steps, including copying the completed stage certificates to a separate segment. Use the last completed stage $j(s)$; for lengths before the first completed stage use trial division. Thus $j(s)\to\infty$. The bit length of all usable certificate data is at most b. In particular $K_j,m,R\le 2^{O(b)}$; denominators and coefficient bit lengths after clearing are at most $O(b^2)$.

For a product with largest log dimension $A>0$, round each $K_j x_i/A$ upward and use the corresponding grid shape, with scalar multiplication if $A=0$. Pad to the least power $\ell$ for which $m^{K_j\ell}\ge2^A$. Since $\Phi$ is homogeneous, monotone and 1-Lipschitz in the three-axis $\ell_1$ norm, its exponent is at most
$$
 \Phi(x_1,x_2,x_3)+10A/K_j+O(K_j\log_2 m).
$$
For a fixed pair shape use its tiling bound with saving discounted by at most $1/j$, which adds at most $W/j+O(b+\lambda^{O(1)})$ to the exponent. Here W is the unscaled total width of the matching instance. All padding logarithms are $\lambda^{O(1)}$. Each level adds $O(b^2)$ coefficient bits from at most b cleared rational terms. Leaf products multiply polynomial-length integer arrays. There are $O(\log\lambda)$ packet layers. There are at most $O(A+1)$ such levels. The tape scan and integer lifting arguments above therefore multiply the actual rank cost by $q_*^{O(1)}s^{O(\log\lambda)}$, uniformly. The rank slack is $o(1)$ times width plus polylogarithmic exponent.

### Selecting a matching by counting exceptional partitions

Set $a=3/4$, $Y_i=S/3-x_i$. Square tiling gives $F_L=aS+(3/4)\max_iY_i$. For $p_i=\cos^2\theta_i$, $\sum\theta_i=\pi/2$, let $d_i=1-p_i$, $h=\sum d_i$. The complementary-angle cosine identity gives $h+2\sqrt{d_1d_2d_3}=1$; AM--GM gives $h\ge3/4$. To bound $\sum d_i^2\le h^2/3+8h/3-2$, the endpoints $h=1,3/4$ follow from $\sum d_i^2\le1$ and equality of the d's respectively. In the interior all d are positive, and the independent fixed sum/product constraints give $2d_i=\lambda+\mu/d_i$ at a maximum. Thus two equal; writing the other as $v^2$ leaves both equal to $(1-v)/2$. Six times the claimed difference is $(1-v)(v-1/2)^2(4v+12)\ge0$. This gives $F_Q=aS+2D_X^2/S$ by the following square completion (zero at S=0). Thus with $\bar p=(\sum p_i)/3$ one has $\sum(p_i-\bar p)^2\le8(3/4-\bar p)$. Completing squares gives
$$
 \sum p_i x_i\le S\bar p+2D_X^2/S+(S/8)\sum(p_i-\bar p)^2\le(3/4)S+2D_X^2/S.
$$
For zero widths multiply scalars. Normalize $\|w\|_2=1$, $t=\sum w_e/\sqrt{15}$, $z=\sqrt{1-t^2}$. Evaluate all matching width forms on $w/\sqrt{15}$, so $W=t$. The degree and residual squared norms are $z^2p,z^2q$, $q=1-p$. Incidence satisfies $UU^\mathsf{T}=4I+\mathbf1\mathbf1^\mathsf{T}$; centered adjacency has eigenvalues 2 and -2 in dimensions five and nine. For form projection squares D,R, relabeling variance is $z^2(Dp/5+Rq/9)/15$, since the covariance is constant on equal, adjacent and disjoint edges with those traces. D is one fourth the centered vertex-sum squares. R subtracts D and the constant projection from the full square. The S indicator has residual square $12/5$. Cross-width differences have squares $4,4$, from eight coefficients and four vertex sums $\pm2$. By the three-differences identity, $\mathbb E D_X^2=z^2V_X/15$ with $V_X=(4/5)p+(4/9)q$.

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
The support inequality follows by projecting the degree coefficient, with values $d\pm\tau$ on the pair, and by residual orthogonality. The coefficient of $\sigma$ is invariant under permutations of the three pairs. Its inner products with the three $J_i$ coefficients are equal by relabeling and sum to zero, so each is zero. If $b\le0$ use 15.

For j exceptional edges with squared degree sum $s_2$, the projection squares of their mean indicator are $D=(s_2/j^2-2/3)/4$, $R=1/j-1/15-D$. Row E's degree and residual parts are d and r times those projections, since its form is the two degrees plus $(\alpha-2)$ times the internal edge. The set requires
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

The table covers $[K,.95]\times[0,1]$. A row $i,I,j,J,H,T_0,v,e,h,g$ maps to endpoints $t=K+(.95-K)i/256$, $T=K+(.95-K)I/256$, $p=j/32$, $P=J/32$, with tiling $1+H/100$. $T_0$ selects Q or L; $v+e+h\le14$; g is the margin. Merge t intervals stripwise: each of 32 p strips covers all 256 t cells.

Enclose radicals outward at $10^{-9}$ precision, adding $10^{-9}$ to the floored positive root for the upper root. Maximize $z^2$ at t, and linear p forms at endpoints. Enclose $s_0$ in $[4t/5,4T/5]$. For $A\sqrt p+B\sqrt{1-p}$ round A,B up and clamp $A^2/(A^2+B^2)$ to the interval; upward evaluation gives D. Maximize $\ell v+D\sqrt{1-v^2}$ for $\ell=4c/5+k$ on $[t,T]$: at its stationary point $\ell/\sqrt{\ell^2+D^2}$ use the upper root $\sqrt{\ell^2+D^2}$, otherwise the nearer endpoint with upward root. An upper cost at most K gives zero exceptions, including for the $F_L$ row.

In the quadratic counts minimize Q and maximize the absolute drift at the stated interval endpoints as before. At $u=1$, throughout a box $[t,T]$ with $T\le.95$, the ratio
$$\frac{(4/75)(1+T)}{(aM^2/2)t-(M/2)\delta/(1-T)}$$
bounds $(v_X+(a/2)v_S)/Q(s_0)$ by factoring $1-t'$ at any point $t'\in[t,T]$. A ratio at most one supplies terminal count 14. For the other tests use a lower cutoff rounded outwards, and default to count 15 if it is nonpositive. Divide support bounds by K and probability bounds by $(k+1)$ over the ensemble size to exclude k+1 violations. For pairs count them before taking their matching union. For $F_Q$ use $u=(v+1)/15$. Its support-cutoff Markov ratio is $v_X/(u\inf Q(S))$. The expanded first-branch ratio is $\gamma^2 v_Su(1-u)/G^2$ with $G=u\inf Q(s_0)-v_X-(a/2)(1-u)v_S\ge0$. If both are zero the strict necessary inequality fails. The second branch divides its upper right side by $u\inf Q(s_0)$. At $u=1$ also use the displayed box ratio. For the E set test take the maximum of its cardinality-test ratio and the support ratios for the forbidden signatures. Take the least applicable ratio for each count, zero for absorbed E. Skip nonpositive denominators except the explicit zero case. Because violations are strict, ratios at most one certify the counts. The tabulated g is $10^5$ minus the upper integer ceiling of $10^5$ times the largest of the three count-test ratios.

```text
0 37 10 32 54 L 8 6 0 4
0 256 0 17 0 Q 14 0 0 638
32 64 16 32 60 L 8 6 0 24
62 83 16 24 25 L 8 6 0 106
63 94 24 32 60 L 8 6 0 80
80 88 16 24 25 Q 8 6 0 544
80 96 24 32 58 L 8 6 0 5
85 96 16 24 25 Q 8 6 0 517
95 106 24 32 56 L 8 6 0 0
96 106 16 24 25 Q 8 6 0 513
104 112 16 24 25 Q 8 6 0 516
104 112 24 28 40 Q 8 6 0 6
106 120 28 32 54 L 8 6 0 8
108 120 24 28 40 Q 8 6 0 44
112 120 16 24 25 Q 8 6 0 542
120 128 17 24 25 Q 8 6 0 596
120 130 28 32 50 Q 8 6 0 17
120 131 24 28 38 Q 8 6 0 25
120 136 16 20 10 Q 8 6 0 711
128 136 24 28 38 Q 8 6 0 165
128 136 28 32 48 Q 8 6 0 62
128 137 18 24 20 Q 8 6 0 13
130 144 16 20 10 Q 8 6 0 737
135 144 24 28 36 Q 8 6 0 129
135 144 28 32 46 Q 8 6 0 103
136 145 19 24 20 Q 8 6 0 132
144 152 16 20 10 Q 8 6 0 856
144 152 19 24 20 Q 8 6 0 202
144 152 24 28 33 Q 8 6 0 63
144 153 28 32 42 Q 8 6 0 75
152 159 24 28 33 Q 8 6 0 303
152 160 20 24 20 Q 8 6 0 455
152 160 28 32 38 Q 8 6 0 25
152 161 16 20 5 Q 8 6 0 0
157 164 24 28 30 Q 8 6 0 156
160 165 20 25 20 Q 8 6 0 217
160 168 16 20 5 Q 8 6 0 147
160 168 28 32 36 Q 8 6 0 160
164 170 20 24 15 Q 8 6 0 46
164 170 24 28 30 Q 8 6 0 420
168 172 20 24 15 Q 8 6 0 180
168 172 24 28 25 Q 8 6 0 7
168 174 16 20 5 Q 8 6 0 335
168 175 28 32 33 Q 8 6 0 233
171 176 20 24 15 Q 8 6 0 287
171 176 24 28 25 Q 8 6 0 137
172 176 28 32 30 Q 8 6 0 129
172 177 16 20 5 Q 8 6 0 445
176 180 16 20 5 Q 8 6 0 567
176 180 20 24 15 Q 8 6 0 482
176 180 24 28 25 Q 8 6 0 370
176 182 28 32 30 Q 8 6 0 330
177 256 0 19 0 Q 14 0 0 21
179 184 18 21 5 Q 8 6 0 164
180 184 24 28 25 Q 8 6 0 570
180 185 21 24 15 Q 8 6 0 128
182 188 28 32 25 Q 8 6 0 115
184 188 19 22 10 Q 8 6 0 810
184 188 22 25 15 Q 8 6 0 429
184 189 25 28 20 Q 8 6 0 134
188 192 18 20 5 Q 8 6 0 807
188 192 20 22 5 Q 8 6 0 67
188 192 22 24 10 Q 8 6 0 180
188 192 23 26 15 Q 8 6 0 265
188 192 26 28 20 Q 8 6 0 359
188 193 28 32 25 Q 8 6 0 467
190 196 26 28 20 Q 8 6 0 478
191 256 0 20 0 Q 14 0 0 29
192 196 20 22 5 Q 8 6 0 258
192 196 22 24 10 Q 8 6 0 389
192 196 24 26 15 Q 8 6 0 491
192 196 28 32 20 Q 8 6 0 112
196 199 20 22 5 Q 8 6 0 464
196 199 22 24 10 Q 8 6 0 613
196 200 24 26 15 Q 8 6 0 676
196 200 28 32 20 Q 8 6 0 379
196 201 26 28 15 Q 8 6 0 128
198 200 20 22 5 Q 8 6 0 574
199 202 22 24 10 Q 8 6 0 628
200 202 20 22 5 Q 8 6 0 687
200 203 24 26 10 Q 8 6 0 153
200 204 26 28 15 Q 8 6 0 399
200 204 28 32 20 Q 8 6 0 662
200 256 0 21 0 Q 14 0 0 17
201 210 30 32 15 Q 8 6 0 51
202 204 20 22 5 Q 8 6 0 805
202 204 22 24 5 Q 8 6 0 25
202 208 28 30 15 Q 8 6 0 163
203 206 21 22 5 Q 8 6 0 865
203 206 24 26 10 Q 8 6 0 356
204 206 22 24 5 Q 8 6 0 155
204 208 26 28 15 Q 8 6 0 687
206 208 21 22 5 Q 8 6 0 1054
206 208 22 23 5 Q 8 6 0 659
206 208 24 26 10 Q 8 6 0 570
206 209 23 24 5 Q 8 6 0 290
207 256 0 22 0 Q 14 0 0 24
208 210 22 23 5 Q 8 6 0 795
208 210 23 24 5 Q 8 6 0 430
208 210 24 26 10 Q 8 6 0 700
208 211 26 28 10 Q 8 6 0 178
208 213 28 30 15 Q 8 6 0 629
208 216 30 32 15 Q 8 6 0 592
210 212 22 23 5 Q 8 6 0 935
210 212 23 24 5 Q 8 6 0 574
210 212 24 26 10 Q 8 6 0 690
211 214 26 28 10 Q 8 6 0 419
212 213 22 23 5 Q 8 6 0 1081
212 214 23 24 5 Q 8 6 0 724
212 214 24 25 5 Q 8 6 0 394
212 215 25 26 5 Q 8 6 0 91
212 216 28 30 10 Q 8 6 0 178
213 218 22 23 0 Q 9 0 0 70
213 220 30 32 10 Q 8 6 0 242
214 215 23 24 5 Q 8 6 0 880
214 216 24 25 5 Q 8 6 0 553
214 216 25 26 5 Q 8 6 0 254
214 216 26 28 10 Q 8 6 0 673
215 216 23 24 5 Q 8 6 0 959
216 217 23 24 5 Q 8 6 0 1040
216 218 24 25 5 Q 8 6 0 718
216 218 25 26 5 Q 8 6 0 423
216 218 26 28 10 Q 8 6 0 850
216 220 28 30 10 Q 8 6 0 533
217 256 0 24 0 Q 14 0 0 46
218 219 24 25 5 Q 8 6 0 888
218 220 25 26 5 Q 8 6 0 597
218 220 26 28 5 Q 8 6 0 114
219 220 24 25 5 Q 8 6 0 976
220 221 24 25 5 Q 8 6 0 1065
220 222 25 26 5 Q 8 6 0 172
220 222 26 27 5 Q 8 6 0 521
220 223 27 28 5 Q 8 6 0 301
220 223 28 30 5 Q 8 6 0 27
220 226 30 32 5 Q 8 6 0 15
221 224 24 25 0 Q 9 0 0 88
222 223 25 26 5 Q 8 6 0 964
222 224 26 27 5 Q 8 6 0 711
223 226 27 28 5 Q 8 6 0 459
223 226 28 30 5 Q 8 6 0 324
223 229 30 32 5 Q 8 6 0 313
223 256 0 26 0 Q 14 0 0 3
224 226 26 27 5 Q 8 6 0 833
226 228 26 27 0 Q 9 0 0 66
226 228 27 28 5 Q 8 6 0 900
226 228 28 30 5 Q 8 6 0 637
228 230 28 30 5 Q 8 6 0 855
228 232 24 28 0 Q 9 0 0 82
228 232 30 32 5 Q 8 6 0 844
230 256 0 32 0 Q 14 0 0 77
```

At $t\le K$ enumerate; up to .95 minimize the rational maximum of the pair bounds and $\min(F_L,F_Q)$ over the listed h values and matchings. It gives ideal cost $K\sqrt{15}\|w\|_2$.

### Reducing the root clock near equal widths

Use the scalar tetrahedron swap identity. [Fischer](https://arxiv.org/abs/2611.03880), [weighted graph tensors](https://arxiv.org/html/2611.37796v1#S8).
Merge two pairs, leaving two singletons. Put $\mu=\sum w_e/15$, $v=\|w\|_2\sqrt{1-t^2}$. The two diagonal log widths x,y sum four and one original edge widths, respectively. Write $r_1,r_2$ and $s_1,s_2$ for the opposite cyclic side logs, each a sum of two original widths, and $r,s$ for their respective means. Order $r\le s$ by reversing the cyclic labels if needed. The relabeling average of $x+y+r+s$ is $9\mu$ by its coefficient sum.

The paired preparations have shapes near $(4,4,1)\mu$, within the sparse branch with exponent at most $8\mu+4v$. Set $X=2^x,Y=2^y,R_i=2^{r_i},S_i=2^{s_i}$. Contract
$$
 \sum_{x',y'}\operatorname{tr}(A_{x'}B_{y'}C_{x'}D_{y'}),
 \quad A:R_1\times S_1,\ B:S_1\times R_2,\ C:R_2\times S_2,\ D:S_2\times R_1 .
$$
For fixed diagonal suffixes split leading radix $q_f=256$ digits. Write $U_{ij}=A_i B_j$, $V_{ij}=C_i D_j$, rectangular matrices of complementary shapes. Expansion gives
$$
 \sum_{ij}\operatorname{tr}(U_{ij}V_{ij})=
 \sum_{ij}\operatorname{tr}(U_{ij}V_{ji})+
 \sum_{i<j}\operatorname{tr}((U_{ij}-U_{ji})(V_{ij}-V_{ji})).
$$
Stack $A_i,C_j$ vertically along their own row axes and $B_j,D_i$ horizontally for a child enlarging both $R_i$ by $q_f$. For each of the 32640 unordered digit pairs, concatenate $[A_i,-A_j]$ and $[B_j;B_i]$ along $S_1$, with corresponding C,D factors along $S_2$, enlarging both $S_i$ by two. Both diagonal dimensions divide by $q_f$. Use $m=\lfloor T/8\rfloor$ steps with $T=121\mu/1024$; the peel is $T+O(1)$, changing the exponents by $O(1)$. At m=0 contract directly. Node areas stay at most the initial maximum, so all copying fits $2^{8\mu+5v+2T+O(1)}$ times polynomial factors.

For a single-branch fraction p the final side logs are $r_i'=r_i+Tp$, $s_i'=s_i+T(1-p)/8$, up to the rounding above. Use two products and a dot product. The first orientation has log shapes
$$
 (x-T+r_1',y-T+r_2',s_1'),\qquad(x-T+r_2',y-T+r_1',s_2').
$$
The second has $(x-T+s_2',y-T+s_1',r_2')$ and $(x-T+s_1',y-T+s_2',r_1')$. These are the products of the consecutive pairs AB,CD or BC,DA, grouping their exterior diagonal labels with the row and column axes. The binomial point probability at 1/9 bounds the sequence count by $9^{mp}(9/8)^{m(1-p)}$. Including 32640 choices per difference, its log is at most $b(p)+O(1)$ with $b(p)=(T/8)(3.17p+15.1643(1-p))$, using $9^{100}<2^{317}$, $36720^{10000}<2^{151643}$.

Use the first orientation up to $p_*=1/9+8(s-r)/(9T)$, the second above. Here $s-r<T$ in the range below. By convexity test both orientations at $p_*$, the first at p=0 and the second at p=1. At $p_*$ the means agree at $(r+8s+T)/9$; the outer-axis sum plus b differs from the symmetric value by $x+y+r+s-9\mu+(7+3.17-15.1643)(s-r)/9$.

Take $\eta_0=7.6\cdot10^{-5},\eta_1=8.6\cdot10^{-5}$, $\delta=3.7\cdot10^{-5}$. At $v=0$ use the symmetric clock below; otherwise $v>0$. For $t\ge1-\eta_1$ one has $v<.0509\mu$. The diagonal deviations and raw side deviations are bounded by $(1.713,.967,1.317)v$ by centered indicator norms. At $p_*$ the shifted side coefficients have squared norm $146/81$ and sum two: a shifted r side has coefficients $5/9,-4/9,4/9$ on sets of sizes 2,2,4, a shifted s side has $17/18,-1/18,1/18$. Thus its centered norm is also below 1.317. At p=0 and $p_*$ the axis deviations from the equal-width shapes are bounded by $(3.031,2.284,1.317)v$. In units $\mu$ these endpoint segments lie in $[5.727,6.050]\times[2.765,3.012]\times[1.946,2.082]$. For $G=u_+^2/(4abc)$, $u=c(a+b)-ab$, here $u_+<1.846$, and $(|G_a|,|G_b|,|G_c|)<(.038,.134,.287)$ by differentiating. The first cost increases on $[0,p_*]$, since its slope per T is at least $2+(3.17-15.1643)/8-.038-.134-.287/8>0$. Its p=0 endpoint is absorbed. The second cost decreases after $p_*$: the $\ell_1$ Lipschitz bound for $\Phi$ gives an increase at rate at most $(5/4)T$, less than the magnitude of b's negative slope.

At the switch expand G at the symmetric shape $(a_0,b_0,c_0)=(6-8t_f/9,3-8t_f/9,2+t_f/9)$, $t_f=121/1024$. Write its fixed rational gradient as $g_a,g_b,g_c$, sum $g_\Sigma$. Put $V=(r+s-4\mu)/2,\ D=s-r,\ e_r=(r_1-r_2)/2,\ e_s=(s_1-s_2)/2$. The linear correction in unscaled units is
$$
 g_a\Delta x+g_b\Delta y+g_\Sigma(V+7D/18)
 \ \pm(g_a-g_b)e_r\ \pm g_c e_s
$$
or with e roles exchanged. Here $(7+3.17-15.1643)/9+7g_\Sigma/18<0$. The signed linear layout and gradient terms average to zero under relabeling; ordering sides leaves x,y,V unchanged. For the two orientations the paired differential terms are $\pm A_e,\pm B_e$, with
$$
 A_e=(g_a-g_b)e_r+g_c e_s,\qquad B_e=(g_a-g_b)e_s+g_c e_r.
$$
The e forms have degree/residual squares $(.75,.25)$ each and mutual degree/residual products $(-1/4,1/4)$ from their vertex sums and disjoint edge supports. Thus before ordering, $e_r+e_s$ and $e_r-e_s$ have second moments at most $.2v^2,.4v^2$. Ordering preserves their absolute values. Using $\max(|A_e|,|B_e|)=(|A_e+B_e|+|A_e-B_e|)/2$, the mean differential cost is below $.0402v$ by evaluating the rational gradient and Cauchy--Schwarz.

For the remainder put $e=v/\mu$ and $\ell=\ln(abc)$. Use the $L^2$ norm over relabelings of the maximum absolute derivative among the four switch shapes. At the symmetric endpoint, for $u'$ or $\ell'$, the linear terms on $(\Delta x,\Delta y,V)$ have coefficients
$$
 (c_0-b_0,c_0-a_0,2c_0)\quad\text{or}\quad
 (1/a_0,1/b_0,1/a_0+1/b_0+1/c_0),
$$
respectively, times $1/\mu$. Their projection squares are bounded by $(.003678,26.254)$ and $(.087401,.039716)$: the three forms have coefficients 1 on four edges, 1 on one, and 1/4 on eight, on disjoint sets. Use vertex projections. The RMS signed cores are at most $(.028\sqrt p+1.709\sqrt q)e$ and $.133e$, with p,q the degree and residual fractions. The common shift is $V+7D/18$. The centered side-mean difference is purely residual with coefficient square 2, so these RMS additions are below $.74\sqrt q e$ and $.186e$.

The differential coefficients are $(a_0-b_0,a_0+b_0)$ and $(1/a_0-1/b_0,1/c_0)$. For coefficients A,B the RMS maximum of the two switched absolute forms is at most
$$
 \tfrac12\bigl(|A+B|\sqrt{.2}+|A-B|\sqrt{.4p}\bigr)e
$$
by the covariance calculation and Minkowski. These are at most $(2.637+1.832\sqrt p)e$ and $.286e$. Thus the initial RMS bounds are $5.72e,.605e$, using $2.637+\sqrt{1.86^2+2.449^2}<5.72$.

The axis deviation RMS maxima are $(1.379,1.121,.862)e$, using diagonal RMS $(.517,.259)e$, common shift $.314e$, and differential maximum $.548e$. These follow from projection squares $(4/3,8/5),(1/3,3/5),(1/12,3/20)$ for x,y,V, and the bound for D above. The first two deviations' sum cancels the differential, with RMS $1.404e$ and pointwise bound $4.146e$ since the common shifted mean has centered square $65/81-4/15$. In $u''=2(\alpha_3(\alpha_1+\alpha_2)-\alpha_1\alpha_2)$ for the axis deviations, this gives expected absolute maximum $<5.513e^2$, pointwise $<25e^2$, and RMS $<11.75e^2$. Also $|\ell''|\le1.43e^2$. For $q\le.01$ the initial u' RMS improves to $4.742e$ by $2.637+1.86+2.449(.1)<4.742$.

At symmetry the u' coefficient square is at most $4(c_0-b_0)^2+(c_0-a_0)^2+(2c_0)^2(65/81)+(a_0-b_0)^2+(a_0+b_0)^2<11.2^2$. Thus $u_+\le u_0+11.2e+12.5e^2$. On the positive branch
$$
 G''=\frac{2(u'^2+uu'')-4uu'\ell'+u^2((\ell')^2-\ell'')}{4abc}.
$$
For $t\ge1-\eta_i$, use the following upper bounds, restricting i=1 to $q\le.01$. The columns are e, u, RMS u' and $\ell'$ divided by e, remainder coefficient after integration, and total perturbation coefficient:
$$
\begin{array}{c|rrrrrr}
i&e&u&u'/e&\ell'/e&\mathrm{rem}&c_i\\
0&.0478&1.194&6.282&.674&.47&.0627\\
1&.0509&1.233&5.341&.678&.372&.0592
\end{array}
$$
Obtain the derivative columns by adding $11.75e$ and $1.43e$ to the initial RMS constants. Inserting these and the first moment bound for $|u''|$ into the formula by Cauchy--Schwarz gives the expected maximum of $|G''|$ divided by $e^2$ below .94 and .744. The flat branch has zero and continuous $G'$. Add .0402 to rem times the e bound for the last column.

Choose the layout minimizing the explicit max of both orientation clocks at $p_*$, at most their relabeling average. The symmetric clock there is below $8.997115\mu$. The costs are $8.99712\mu+c_i v+o(\|w\|_2)$; their normalized coefficients decrease for $t\ge1-\eta_i$ since $15c_i^2(1-\eta_i)^2>2\eta_i(8.99712)^2$. With $K_1=\sqrt{15}K$, test $30\eta_i c_i^2<(9-15\delta-8.99712(1-\eta_i))^2$, with positive gaps.

For the other $t\ge.95$ use $h=1$ and minimize $\Phi$ over matchings. E is absorbed, and the H row is $(1/6,1/3,5/2,-1/2,1)$. Its support is at most $(7t+\sqrt{41}\sqrt{1-t^2})/15$, decreasing here and below .577 at .95. For $t\le.99988$ the $u=1$ quadratic test works since
$$
 Q(s_0)-v_X-(a/2)v_S\ge ((14t-4)/75)(1-t)-.4\delta t>0 .
$$
Here the first term is at least $.124(1-.99988)$.

Above .99988 put $m=S/3$, $d_i=x_i-m$, $D^2=\sum d_i^2$. Each $|d_i|\le\sqrt{8/45}\sqrt{1-t^2}$ by its centered coefficient norm, and $m\ge(4t/5-D_S)/3$, so $|d_i|\le m/40$. Indeed $D_S\le(2/5)\sqrt{1-t^2}$, and at .99988 use $\sqrt{1-t^2}<.015492$ and $\sqrt{8/45}<.422$. The sum of the cyclic ratios $x_jx_k/x_i$ is
$$
 S+\sum_i (3d_i^2-D^2/2)/(m+d_i).
$$
Replacing denominators by m changes the latter sum by at most $(9/2)D^2/(39m)$. Thus the angular bound gives $\Phi\le aS+(5/4)D^2/S$, as $(3/4)(3/2+9/78)<5/4$. For $q\le.01$, failure of every matching requires $(K-as_0)s_0<(5/4)v_X+a v_S\le(5/4)(4/75)(1-t^2)$. The left minus right is at least $.346\eta_1-.8\delta>0$.

For the other residuals use the following matching support. The convex hull of K6 matching indicators is given by nonnegative weights, degree one and each triangle sum at most one. At a tight triangle the cut has mass one. Mix the nine matchings using one cut edge with their cut weights: the two internal pair marginals follow from the degrees and the two triangle sums one. An extreme with all triangles slack is extreme for the degree-only constraints by local perturbation. Positive degree-one components with a leaf are single edges. Others have minimum degree two; more edges than vertices give a kernel, and equality gives cycles. Even cycles admit alternating perturbations. Nonintegral extremes thus have two odd triangles at half-weights, violating the triangle constraints.

The uniform weights $1/5$ admit the residual ball of radius $1/\sqrt{15}$: the residual projection squares of one edge and a triangle are $3/5,9/10$, with slacks $1/5,2/5$. Hence some matching's internal sum implies $S\le s_0-z\sqrt q/15$ after the width normalization. Here $.0123<z<.015492$, since $t\le1-\eta_0$. For the selected matching $D^2\le(4/15)z^2$, $S>.793$, and $q>.01$. The quadratic cost is at most $.6-.005z+.121z^2$, using $.6(1-t)\ge.3z^2$. The concave gain exceeds $\delta$ at both endpoints.

Ordinary calls keep the paired schedule and use the first $u=1$ bound with $\delta=0$ for $.95\le t<1$, and $F_Q=.6$ at one. They fit $K_0=(3/5)\sqrt{15}$. Only the root uses the tetrahedron. Tests of t ranges compare the squares of nonnegative quantities.

Use delimited tape segments and sequential merge sort. Before a child phase move heads to segment ends, charged to the old or new segment. Keep completed tables idle and the current table append-only. Children append, access and discard only their top segments. Join locally after the child phase and discard the vector streams. Keep polynomial-length counters and descriptions by depth.

### Joint evaluation of the first child table

A root packet vertex depends only on its incident markers in that packet, a local bag. Graph and ports are independent of the choices. Isolated root packets can keep their labels and contribute scalar entries. If the child has at most H edges, enumerate its internal assignments separately for each root table key.

Otherwise apply 4.1--4.5 with extra constraints on the new-side root packets. For each incident root pair e, attach weight $B_C$ at each packet of that pair at the fixed root coordinate, zero elsewhere. Its total $C_e=(2/r^2+o(1))M_0$, by 4.2. Require each coordinate and symbol of the new labels to receive at most $(1+1/\lambda)C_e/r+1$ of this weight. Under independent uniform words the mean is $C_e/r$ and every contribution is at most B. The potential with base $1+1/(B\lambda^2)$ has expectation $\exp(-\Omega(C_e/(B\lambda^3)))$. Add these $O(r^2u_d)$ potentials to the existing second-stage potential before fixing words. The sum is $o(1)$ and uses the same rational conditional products. The labeling is independent of array indices.

At a center of the joint call, a root bag goes wholly to the child group containing its root packet vertex. Those vertices are retained old vertices in the grandchildren, with their array entries specialized to the local root choices. Split each root pair budget $b_e$ into $r$ nonnegative sub-budgets according to this routing. With five root pairs, there are polynomially many splits. Count and unrank restricted subsets by suffix tables. Concatenation bijects with full root choices for that split, and ranking converts both ways.

For each split and current budget, form a grandchild table indexed by restricted root and incident current labels, evaluating entries by scalar recursion. The root generating function now uses capacity at most $(1/r+o(1))C_e$ per restricted root pair, the same root mode spacing and the same root precision. Thus the restricted root label width at any grandchild is at most $\sqrt{5/6}\sqrt\Xi R_0+o(R_0)$, by the 4.5 Cauchy--Schwarz estimate with at most five pairs and total root budget at most the root precision.

Interleave three schedules, using the first result. In units $\sqrt\Xi X$, the restricted root widths $e_j$ satisfy $e_j^2\le(5/6)b_j/p_{t_0}+o(1)$ by the restricted count, with total root sub-budget $b_j$ in j and root precision $p_{t_0}$. Thus $\sum_j e_j^2\le5/6+o(1)$ and $E=\sum_j e_j\le\sqrt5+o(1)$. All displayed clock bounds have slack to absorb the rank and width corrections. The full-key schedule costs at most $1.52+K_0\rho+o(1)<2.30$ when $E\le1.52$.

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

Here $X=(6+o(1))s/\sqrt{\epsilon_*\lambda}$ bounds $R_0$, and $R_1\le\rho X$. The root clock is $(K_1\sqrt\Xi+o(1))X$, since all three root ranges fit $K_1$. The paired schedule still gives joint coefficient below 2.307; grandchildren with restricted root indices fit $(\sqrt{5/6}+\rho B_0)\sqrt\Xi X+o(X)<2.04\sqrt\Xi X+o(X)$. A first child below H edges is charged at most $\sqrt{5\Xi}X+H+o(X)$. Thus the root controls, and $6K_1\sqrt{\Xi/\epsilon_*}=\kappa_1$. Factor queries and replacing $\lambda$ by $L(n)$ add lower-order terms.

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

The rank equations have rational coefficients, so the weak Nullstellensatz gives a solution in a finite number field K. Tensor-power over K before descending. A basis and rational coordinate projection replace each K rank term by at most $[K:\mathbb Q]^2$ rational terms. Taking roots removes this fixed factor.

## 5. Strict comparison

Exact accepted Level 3 entry 24fc4739-7b64-40d2-869f-b251f6e412b5 has bound $2^{O(n/L(n)^{\gamma_3})}$, where $\gamma_3=\log_2(12/11)/2<1/2$. For any f in the new class, its leading coefficient is bounded eventually by some absolute B because its additive term tends to zero. Then $B L(n)^{\gamma_3-1/2}\to0$, hence $f(n)\le2^{n/(2L(n)^{\gamma_3})}$ eventually. This proves containment in the prior class and the common prior witness $g(n)=2^{n/L(n)^{\gamma_3}}$ has $f(n)/g(n)\le2^{-n/(2L(n)^{\gamma_3})}\to0$. The claimed score is Level 4.
