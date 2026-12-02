# Deterministic factoring

For bit length n set $L(n)=\log_2(n+2)$, $\delta=.000418$, and
$$
 \kappa_1=\frac{\pi_{\rm c}}{2\ln2}\sqrt{30\log_2 6}\,(3/5-\delta).
$$
A deterministic finite-alphabet Mathlib TM2 computes Nat.minFac in canonical binary in time $2^{(\kappa_1+o(1))n/\sqrt{L(n)}}$, outputs 2,1 at 0,1.

## 1. Divisor-prefix queries

For $N\ge2$, test increasing factor lengths $2\le k\le\lceil n/2\rceil$ and descend prefixes to the least factor. If none, return N. Query $xy=N$ with the prescribed x, $y<2^{n-k+1}$.

Split primes at $\sqrt n$ for $1\le v<2^n$ to get $\log_2\tau(v)\le\sqrt n\log_2(n+1)+2n/\log_2 n\le3n/\log_2 n$ eventually. A witness $x_0$ has at most $2^{6n/\log_2 n}$ moduli dividing some nonzero witness difference, by the divisor bound twice. Thus some $q_*\le2^{8\lceil n/\lfloor\log_2n\rfloor\rceil}$ isolates $x_0$. Test nonzero parity in $\mathbb F_2[Z]/(Z^{q_*}-1)$ for each modulus, with $2^{O(n/\log n)}$ trials.

## 2. A fused multiplication network

Set $\lambda=\lceil\log_2 n\rceil$, maximize m with $3^{2m}\lambda^{16}\le n$, and let $f_0=2m$, $J=3^{f_0}-1$, $a=3^m-1$, $b=3^m+1$. Thus $J=ab=\Theta(n/\lambda^{16})$ and $a,b=\Theta(\sqrt n/\lambda^8)$. Trial-divide if $m<1$. Set $w_0=\lceil(n+1)/(J-1)\rceil$, $B=2^{w_0}$. Digit counts $\lceil k/w_0\rceil$ and $\lceil(n-k+1)/w_0\rceil$ sum to at most J. Check padding, bounds and prefix locally.

Trial-find monic irreducible g of degree $f_0$ over $\mathbb F_3$ and work in $(\mathbb Z/P\mathbb Z)[U]/(g)$ for least power $P>2JB^2$ of 3. Find a generator by prime-divisor tests on J and Hensel-lift to $\omega^J=1$. J and $1-\omega^k$ for $0<k<J$ are units, so Fourier inversion holds. Lift $U^3$ to a g-root to obtain automorphism $\sigma$, invertible mod 3, with $\sigma(\omega)=\omega^3$ by uniqueness. Cost polynomial since $3^{f_0}=O(n)$. Padding prevents wraparound.

For target digits $d_j$ and convolution digits $a_j$, require $c_0=c_J=0$, $0\le c_j\le J(B-1)$ and $a_j+c_j=d_j+Bc_{j+1}$ for $j<J$. Carries are unique by $a_j\le J(B-1)^2$; telescoping gives $xy=N$.

Magnitude $<2JB^2<P$ makes congruences exact. Use $\widehat f_k=\sum_{j<J}f_j\omega^{jk}$. Shift gives $\omega^{-k}\widehat c_k$ and convolution gives pointwise products. Invertibility yields
$$
 \widehat x_k\widehat y_k=\widehat d_k+(B\omega^{-k}-1)\widehat c_k
 \qquad (0\le k<J)
$$
in the odd ring. Compute d transforms and powers in polynomial time.

First gates $r<a$ enumerate local $x,y,c$ digits. With $j=r+as,k=u+bv$, send sums at $\omega^{asu+ru}$ to middle orbit representative u modulo b under tripling. Parity is $Z^{\sum_s x_{r+as}B^{r+as}\bmod q_*}$. Gate u tests equations at $u+bv$ by weighting with $\omega^{brv}$. Tripling uses $\sigma$ for omitted frequencies. Wire fields have $m_0=f_0\lceil\log_2P\rceil$ bits, coordinates below P. Carries and wires are unique.

The b residues have orbits under tripling dividing $2m$. Short lengths d are m (2 fixed residues) or $d\le2m/3$ (at most $3^d-1$ each), so $b'=(1+o(1))b/f_0$ representatives. Thus $3m_0ab'=(6+o(1))n$ edges since $w_0J=(1+o(1))n$, $\log_2P=2w_0+O(\log n)$, $J\log n=o(n)$. Degrees and digit bits are $O(\sqrt n\,\lambda^{10})$, giving $2^{O(\sqrt n\,\lambda^{10})}\operatorname{poly}(n,q_*)$ entry time.

## 3. Contraction and TM2

Use scalar deformation from [Appendix D](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/quantitative-contraction.tex).

Use two TM2 stacks per tape, nearest first, current cell on the right and empty tops blank. Each step costs $O(1)$ operations. Pop low bits first and push canonical output high bits first. Clear work and halt in Mathlib haltList with identity Boolean encodings.

## 4. Contraction bound

Write $s=n$, $\lambda=\lceil\log_2 s\rceil$, and $H=\lceil s/\lfloor\lambda^{2/3}\rfloor\rceil$. Trial divide below the fixed threshold.

### 4.1. Arithmetic and recursion parameters

Find a monic irreducible binary f of degree $4\lambda$ by division. Set $k=\mathbb F_2[U]/(f)$. At a call use
$$
 \mathcal R=k[Z,\pi_1,\ldots,\pi_d]/(Z^{q_*}-1,\pi_1^{p_1},\ldots,\pi_d^{p_d}),
$$
with ancestor precisions $p_i$. Use scalar field $F=k(\pi)$ and child truncation $\mathcal O_{p_t}=\mathcal R[\pi]/(\pi^{p_t})$. Reduction at $\pi=0$ returns the original contraction, so start fresh precision one. Scalar extension preserves scalar inverses; distinct k constants differ by units. Coefficient dimension is $q_* s^{O(\log\lambda)}$ at depth $O(\log\lambda)$; exact rational and truncated arithmetic cost $q_*^{O(1)}s^{O(\log\lambda)}$ per operation. Multiply isolated vertices separately.

For $M\le H$ edges sum all $2^M$ assignments. Otherwise $r=6$ and maximize integer $u_d\ge0$ with $6^{2u_d}\lambda^{200}\le s$, and
$$
 \epsilon_*=(2\log_2 6)^{-1},\quad
 \tau=16\lceil\log_2(\lambda+2)\rceil,\quad a=u_d+\tau,\quad B=2^a,\quad Q=6^{2u_d}.
$$
Thus $u_d=\epsilon_*\lambda-O(\log\lambda)$, $T=\sqrt Q=\Theta(\sqrt s/\lambda^{100})$, $B<s^{.194}$ and $2^\tau Q=o(H)$. Depth $O(\log\lambda)$ follows from 4.2.

### 4.2. One-sided labeling and port packing

Balance root words on each side. For word counts $A_\xi,U_\eta$ load $3m_0 A_\xi U_\eta$ has relative error $O(\lambda^{-91})$, by $T/a=O(\lambda^{-92})$, $T/b'=O(\lambda^{-91})$. Packet degree $\le2B$, old degree $\Delta_{\rm old}=O(\sqrt{s}\lambda^{10}+B)$, and multiplicity $\le m_*=2^\tau$ (old word fixes orientation).

Pad sorted old degrees to T-batches and permute words within each. Telescoping ranges bounds load spread by $\Delta_{\rm old}$. Multiplicity $v_{\xi,w}$ sums independent $0\le Y\le m_*$ of total mean $\deg(w)/T<1$. Put $a_*=1+1/m_*,\,J_*=32m_*\lambda$. Convex chord bounds give $\mathbb E a_*^Y\le1+2\mathbb E Y/m_*$, so $\mathbb E a_*^{v_{\xi,w}-J_*}\le e^{2-16\lambda}$. Sum over words and packets to get below one. Minimize conditional batch-average products over unused words. Then $v_{\xi,w}<J_*$.

Sample packet words independently. Load $(\xi,\eta)$ sums $0\le Y\le J_*$ with mean $\mu=m_\xi/T$ for old load $m_\xi$. $\mu=(1+O(\lambda^{-89}))M/Q$ by $T\Delta_{\rm old}/M=O(\lambda^{-89})$. Set $a'=1+1/(J_*\lambda^2)$, $\vartheta=\ln a'$, $U=\lceil(1+1/\lambda)\mu\rceil$, $L'=\lfloor(1-1/\lambda)\mu\rfloor$. Taylor's bound at $\vartheta J_*\le1/2$ gives $\mathbb E e^{\pm\vartheta Y}\le1\pm\vartheta\mathbb E Y+\vartheta^2J_*\mathbb E Y$. The potential satisfies
$$
 \mathbb E[(a')^{N_{\xi,\eta}-U}+(a')^{L'-N_{\xi,\eta}}]\le2e^{-\vartheta\mu/(2\lambda)}.
$$
Over $Q=O(s)$ the sum is below one by $\mu=\Omega(\lambda^{199})$, $J_*=O(\lambda^{17})$. Polynomial-bit conditional expectations fix loads $(1+O(1/\lambda))M/Q$.

Group labels by unordered coordinate pairs. For span K of $\pi^j$ at equal-label $j<u_d$, each class has $k_C=2^{u_d}/|K|$ orientations. Pad each load to the class maximum rounded up to $2^\tau$ multiples, giving $P(\gamma)$. A packet takes $2^\tau$ slots per orientation, capacity $B_C=B/|K|$, omitting K and using opposite row/column bits on differing coordinates. Padding and $O(2^\tau Q)$ rounding give
$$
 \sum_\gamma P(\gamma)=(1+O(1/\lambda))M,\qquad
 \sum_\gamma|P(\gamma)-M/Q|=O(M/\lambda).
$$
Hence each coordinate, symbol and side has at most $M/r+O(M/\lambda)$ ports. Child packets have degree $\le2B$, old degrees decrease weakly, and child edges number at most $2M/r+O(M/\lambda)<.333333335M$ eventually. Use $M>H$ at each nonleaf.

### 4.3. An integral interpolation description

Let S be binary polynomials in $\pi$ of degree below a. Write $\chi(T)=\prod_{s\in S}(T-s)$ and $\alpha=\pi^{2a+2}$. For a packet's omitted subspace K put $L_K(T)=\prod_{k\in K}(T-k)$. Adjoining independent v changes L to $L^2-L(v)L$, proving additivity. The image $S_C=L_K(S)$ has size $B_C$ and subspace polynomial $\chi_C$, with $\chi_C\circ L_K=\chi$ by their roots and degrees. Write $x'=L_K(x)$ for the retained slot x. Use
$$
 W_{xy}(T)=\frac{\chi(T)}{\chi'_C(0)(L_K(T)-y'+x')}.
$$
Polynomial since $y'-x'\in S_C$. At $t\in S$ it routes by the projected xor shift $L_K(t)$, using translation invariance of $\chi_C'$ at roots and identity at zero.

For lifted tensor products A(Y), C(X), define
$$
 G(T)=\sum_{X,Y} A(Y)C(X)\prod_{\mathcal P}\det W(T)[Y_{\mathcal P},X_{\mathcal P}].
$$
Real supports give $G(0)$ as contraction (rectangular minors zero, empty one). A square minor of order h has degree $hB-h^2|K|\le BB_C/4$: its Cauchy product (4.4) has constant numerator and $h^2$ denominators of degree $|K|$. Thus $\deg G\le d_*=(B/4)\sum_{\mathcal P}B_C=(1+o(1))MB/4$.

At $t+\alpha z$, perturbation $L_K(\alpha z)$ has valuation $\ge2a+2+\nu(L_K'(0))$ since nonzero kernel factors retain valuation. This exceeds all nonzero image difference valuations. In $\chi(T)/\chi_C'(0)$, noncenter factors account for the derivative and the center factor for the perturbation. Dividing by $L_K(T)-y'+x'$ thus yields integral local W, also for the centered denominator by cancellation. Strip scalar powers before inversion.

At each nonzero t put $i=\nu(t)$, choose $g=\lceil(\sum_{\mathcal P}B_C)/(4(u_d-1))\rceil$, multiplicity $q_t=g\max(0,u_d-i)$, and $D_t=B/2^i$. For $0\le i<u_d$ there are exactly $B/2^{i+1}$ centers of valuation i in this residue grid. Hence the total degree of the Hermite constraints is
$$
 \sum_{t\ne0}q_t
 = (B/2)g\sum_{i=0}^{u_d-1}(u_d-i)2^{-i}
 = (B/2)g(2u_d-2+2^{1-u_d})>(B/4)\sum_{\mathcal P}B_C .
$$
Geometric sums give $\sum q_t>d_*$. The ceiling implies $q_t\le gu_d\le3M$ for $M\ge u_d\ge2$ eventually. Local precision
$$
 p_t=1+3gD_t+3M(2a+2)\qquad(q_t>0).
$$
For jets modulo $\pi^{p_t}$ put $E_t(T)=\prod_{q\ne0,t}((T-q)/(t-q))^{q_q}$. Hermite recovery:
$$
 G(0)=\sum_{t:q_t>0} E_t(0)
 \Big[G(t+\alpha z)/E_t(t+\alpha z)\Big]_{<q_t}\Big|_{z=-t/\alpha}.
$$
Substitute $T,(T-t)/\alpha$ for $0,-t/\alpha$. At each center all other terms vanish and the unique polynomial matches its jets. Unit factors $1+\alpha z/(t-q)$ lose no precision.

For $\nu(q)<i$, the valuations agree. For each $1\le j<a-i$, there are $D_t/2^{j+1}$ points with $\nu(q)=i+j,\nu(t-q)=i$ and the same count with the roles reversed. Other differences vanish. Thus $\nu(E_t(0))$ is
$$
 (D_t/2)\sum_{j=1}^{a-1-i}j2^{-j}(q(i+j)-q(i))\ge -3gD_t,
 \qquad q(k)=g\max(0,u_d-k),
$$
using $\sum j^2/2^j=6$. Evaluation at $-t/\alpha$ loses at most $3M(2a+2)$ more powers, covered by $p_t$. Recover $G(0)$, constant in $\pi$, by the identity over $\mathcal R\otimes_k F$. Center differences are units there. Degrees and scalar denominator lengths are polynomial. Use $d_*+1<s^4$ residue-distinct samples.

Since $D_t\ge2^\tau$, $(1+3M(2a+2))/(MD_t/u_d)=O(\lambda^2 2^{-\tau})=o(1)$. Capacities give $g=(1/4+o(1))M/u_d$ and $p_t\le(3/4+o(1))MD_t/u_d=s^{O(1)}$, independent of inherited precision.

### 4.4. Recursive evaluation at each center

For center t and sample $T=t+\alpha z$ with $i=\nu(t)<u_d$, $D=B/2^i$. Group the old vertices by symbol i. Skip crossings if $\pi^i\in K$ (equal labels). Otherwise shift at t flips retained bit i; keep same-group entries, with equal bit i at crossing slots. For a raw difference with first retained bit j its image valuation is $f(j)=\sum_{k\in K}\min(j,\nu(k))$, with $\nu(0)=\infty$. Increments $f(j)-f(j-1)$ equal $2^{m_j}$, where $m_j$ is the number of omitted positions at least j. This follows by counting kernel vectors with their lower j bits zero.

Each bit class uses equal row and column pivots in retained-slot order, with images $z_l$ and $T'=L_K(T)$. Residual
$$
 C_b(x',y')=\frac1{T'+x'-y'}\prod_{l<b}
  \frac{(x'-z_l)(z_l-y')}{(T'+x'-z_l)(T'+z_l-y')}
$$
is updated by subtracting $C_b(x',z_b)C_b(z_b,y')/C_b(z_b,z_b)$. Cancellation verifies the identity; distinct slots give nonzero pivots and final residual zero.

Let $L_i$ count retained lower residues and $C_i=2^{m_{i+1}}$. At $b=nL_i+r$ each lower residue has n or $n+1$ earlier pivots, indexed consecutively from zero by higher bits. Other residues give valuation zero. Thus the row product valuation is at least
$$
 S(n)=\sum_{j=i+1}^a 2^{m_j}\left\lfloor n/2^{r_j}\right\rfloor,
$$
where $r_j$ counts retained positions strictly between i and j. Count matches of each low $r_j$-bit prefix and use the increment of f. The column has that bound, with equality at the pivot on both sides. Thus $\nu(C_b(z_b,z_b))=-f(i)+2S(n)$ is a lower bound on every residual entry, and the normalized column factor $C_b(z_b,y')/C_b(z_b,z_b)$ is integral. Since $m_j-r_j=m_{i+1}-(j-i-1)$, the geometric sum gives $S(n)\ge2C_i n-aC_i-1$ (the finite tail is at most one since $n<B_C/(2L_i)$). Also $\nu(L_K'(0))-f(i)\ge-i$. Hence the row coefficient $(\chi(T)/\chi_C'(0)) C_b(x',z_b)$ has valuation at least $w(n)=\max(1,4C_i(n-a))$. Each marker scales this rank-one term, with source the column group and target the row group. Each packet has $2L_i$ markers per n. Evaluate in polynomial scalar work, extracting powers before unit inversions.

On selected supports the crossing sum is $\sum_j u_jv_j^{\mathsf T}$, with target column $u_j$ carrying valuation and source row $v_j$. Insert markers $V_j$. Each degree is at most one since proportional columns give zero. The subset S coefficient is
$$
 \det\begin{pmatrix}A_0&U_S\\ V_S&0\end{pmatrix},
$$
where $A_0$ is the original same-group matrix, and $U_S,V_S$ collect the selected columns and rows. Indeed augment with bottom-right identity and top-right columns $V_j u_j$. Elimination of the bottom-left block gives the original determinant (signs coincide in characteristic two). Extract the marker product by selecting those columns at top, restricting to S and replacing their bottom-right diagonal by zero. A subset of weight at least $p_t$ vanishes because each selected column is divisible by its weight power.

Order rows by original group/auxiliary source, columns by original group/auxiliary target. Multiply group determinants (sign one), zero for a nonsquare block, including rectangular original supports. Children retain group tensors and packet determinants on original ports with incident markers.

Compute such determinants over the finite ring by a polynomial division-free routine: for a square matrix A with top-left entry a and remaining block C and off-diagonal vectors r,s, compute $\det(I+tA)=\det(I+tC)(1+ta-t^2r(I+tC)^{-1}s)$ as a formal truncated series. The inverse is a geometric sum in $-tC$. Recurse on C and take the degree-$\dim A$ coefficient. Block elimination proves the identity. Entries use only stored packet data. A retained tensor uses its original entry routine and coefficient embedding.

### 4.5. Evaluating mode tuples with shared group tables

Partition the markers by their unordered source-target pair e. For a fixed coordinate and pair, exactly $2Q/r^2$ ordered labels carry that pair, so these packets have total capacity at most $(2/r^2+o(1))M$ by 4.2. The at most $a+1$ low values of n contribute $L_e$ markers on e in total. Over all packets their total is $O(M(a+1)2^{u_d-a})=o(M/\sqrt{u_d})$: the low count per packet divided by $B_C$ is at most $2(a+1)L_i/B_C\le2(a+1)2^{u_d-a}$. For the high modes, the spacing is $4C_i$ and $L_i/C_i=B_C/D$. Hence for any $\theta>0$, their logarithmic squarefree generating product is bounded by $\zeta(2)N_*/(8\theta)$ with $N_*=(4/r^2+o(1))M/D$. Indeed each packet contributes two directions and $L_i$ terms per positive index in a series of spacing $4C_i$, and the integral of $\log(1+e^{-x})$ is $\zeta(2)/2$, by integrating the absolutely summable alternating powers.


Enumerate budgets $b_e\ge0$ of sum below $p_t$ on 15 pairs (polynomially many). Label e by its $A_e$ weight-$b_e$ subsets. Count suffix completions
$$
 C_{j,h}=C_{j+1,h}+C_{j+1,h-w_j},\qquad
 C_{k+1,h}=[h=0],
$$
Negative remaining weight contributes zero. Unrank by comparing to $C_{j+1,h}$ and subtracting it on selection. Skip vectors with any $A_e=0$. Give e width $c_e=\lceil\log_2 A_e\rceil$ and set every use of a label with index at least $A_e$ to weight zero.

Tabulate per-group incident keys via unranking and 4.4. Contract shared labels and sum unique budgets.

Each positive weight $b_e$ gives $A_e\le 2^{L_e}\exp(\theta b_e+\zeta(2)N_*/(8\theta))$. Optimize at $\theta=\sqrt{\zeta(2)N_*/(8b_e)}$; $b_e=0$ has one label.
For any set of k pairs, summing widths and using Cauchy–Schwarz and $\sum b_e<p_t\le(3/4+o(1))MD/u_d$ gives
$$
 \sum_{e\text{ in the set}} c_e
 \le k+\sum_e L_e+(\sqrt{k\,\Xi}+o(1))\,\frac{M}{\sqrt{u_d}},
 \qquad
 \Xi=\frac{3\zeta(2)}{2\,6^2(\ln2)^2}=\frac{\pi_{\mathrm c}^2}{4\,6^2(\ln2)^2}.
$$
Here $\pi_{\mathrm c}$ is the circle constant. Each group key has width $(\sqrt{5\Xi}+o(1))M/\sqrt{u_d}+5$. The individual bound and Euclidean triangle inequality give $\|w\|_2\le(\sqrt{\Xi}+o(1))M/\sqrt{u_d}+\sqrt{15}$.

For each integer shape h, 4.7 gives rational certificates on $m^{h_i}$ of rank below $m^{\Phi(h)+\eta}$ for rational $\eta>0$. Enumerate arrays, checking identities and rank. For evaluation clear the three arrays by denominator E. Use integer lifts of the monic field, Z and truncation relations. Divide the lifted depth-j output by $E^{3j}$ and reduce. Linear maps and monic reduction give polynomial bit lengths.

Scan tagged blocks in recursive index order on fixed tapes. Form one child and combine its output before the next. Flattening bounds each node area by its rank power, so rank depth j costs $q_*^{O(1)}s^{O(\log\lambda)}R^j$. For positive h and axes A,B,C take $S$ a power of m within factor m of $\min(A^{1/h_1},B^{1/h_2},C^{1/h_3})$, rounding up. The $O(ABC/S^{\sum h_i})$ padded block triples give exponent $x+y+z-(\sum h_i-\Phi(h)-\eta)\min(x/h_1,y/h_2,z/h_3)$ with log axes x,y,z, up to rounding. Sort operand requests by source and merge, then sort by tile and index. Sort and sum outputs by destination. Areas fit the work times logarithmic sort overhead.

### Three paired groups

For a uniform pairing let $W=\sum_e w_e$, $I_i$ for the internal width, and $x_1,x_2,x_3$ for cross widths opposite the pairs. Put $S=\sum_i x_i$ and $D_X^2=\sum_i(x_i-S/3)^2$. Multiply across each bridge with exterior axes to get $A(a,b),B(a,c),C(b,c)$. Multiply A,B on a and dot C, with any pair as C. Cost exponent $\Phi(x_1,x_2,x_3)$ plus slack.

### Shape-sensitive multiplication

For sorted logarithmic dimensions $a\ge b\ge c\ge0$, 4.7 gives rank exponent
$$
 \Phi(a,b,c)=a+b+
 \begin{cases}
 0,&c\le ab/(a+b),\\
 [c(a+b)-ab]^2/(4abc),&c>ab/(a+b).
 \end{cases}
$$
Sort axes, using the first branch at zero. Angular support gives homogeneity, monotonicity, convexity and $\ell_1$ Lipschitz constant 1.

Rank stage j uses $K_j=2^{j+4}$. For integer shapes $h=(h_1,h_2,h_3)$, $0\le h_i\le K_j$, $\max h_i=K_j$, enumerates base lengths $m^{h_i}$ and rational dense bilinear decompositions until it finds one with rank below $m^{\Phi(h)+1}$. Fixed tile shapes use rank below $m^{\Phi(h)+1/j}$. Check identities and powers exactly. Stages terminate by 4.7.

At length s, search from start for $b(s)=\lfloor\log_2(\lambda+2)\rfloor$ elementary tape steps, including copying completed certificates. Use last completed $j(s)\to\infty$, otherwise trial divide. At most b usable bits, hence $K_j,m,R\le 2^{O(b)}$; denominators and coefficient bit lengths after clearing are at most $O(b^2)$.

For largest log axis $A>0$ round $K_j x_i/A$ upward to grid, scalar at $A=0$. Pad to the least power $\ell$ for which $m^{K_j\ell}\ge2^A$. Exponent is bounded by
$$
 \Phi(x_1,x_2,x_3)+10A/K_j+O(K_j\log_2 m).
$$
A fixed tiling loses $1/j$ of its saving, adding at most $W/j+O(b+\lambda^{O(1)})$ to the exponent. Here W is unscaled total width. Padding logs are $\lambda^{O(1)}$. Each level adds $O(b^2)$ coefficient bits from at most b cleared rational terms. Polynomial-bit leaves and $O(\log\lambda)$ packet layers. Rank depth is $O(A+1)$; scans and lifting multiply its cost by $q_*^{O(1)}s^{O(\log\lambda)}$, uniformly. Rank slack is $o(1)$ times width plus polylogarithms.

### Selecting a matching

Set $a=3/4$, $Y_i=S/3-x_i$. For $p_i=\cos^2\theta_i$, $\sum\theta_i=\pi/2$, let $d_i=1-p_i$, $h=\sum d_i$. The cosine identity gives $h+2\sqrt{d_1d_2d_3}=1$; AM--GM gives $h\ge3/4$. For $\sum d_i^2\le h^2/3+8h/3-2$, endpoints $h=1,3/4$ use total square $\le1$ and equal d. Interior sum and product constraints give $2d_i=\lambda+\mu/d_i$ at a maximum. Two equal. The other $v^2$ leaves both $(1-v)/2$. Six times the claimed difference is $(1-v)(v-1/2)^2(4v+12)\ge0$. Define $F_Q=aS+2D_X^2/S$ (zero at S=0). With $\bar p=(\sum p_i)/3$, $\sum(p_i-\bar p)^2\le8(3/4-\bar p)$. Completing squares gives
$$
 \sum p_i x_i\le S\bar p+2D_X^2/S+(S/8)\sum(p_i-\bar p)^2\le(3/4)S+2D_X^2/S.
$$
Multiply scalars for zero widths. Normalize $\|w\|_2=1$ with $t=\sum w_e/\sqrt{15}$, $z=\sqrt{1-t^2}$. Use width forms on $w/\sqrt{15}$, so $W=t$. Degree and residual squared norms are $z^2p,z^2q$, $q=1-p$. Incidence satisfies $UU^\mathsf{T}=4I+\mathbf1\mathbf1^\mathsf{T}$; centered adjacency has eigenvalues 2 and -2 in dimensions five and nine. For projection squares D,R relabeling variance is $z^2(Dp/5+Rq/9)/15$, since the covariance is constant on equal, adjacent and disjoint edges with those traces. D is one fourth the centered vertex-sum squares. R subtracts D and the constant projection from the full square. The S indicator has residual square $12/5$. Cross-width differences have squares $4,4$, from eight coefficients and four vertex sums $\pm2$. Hence $\mathbb E D_X^2=z^2V_X/15$ with $V_X=(4/5)p+(4/9)q$.

Put $K=3/5-\delta$, $M=4/5$, $s_0=Mt$, $\sigma=S-s_0$. Its mean is zero, variance $v_S=4z^2q/225$ and absolute support at most $D_S=z\sqrt{4q/25}$. Write $v_X=z^2V_X/15$.

For pair exterior $E_i=S-x_i$, bridge $I_i$ and side difference $\Delta_i$, tile $(2,h,2)$, $x=1/h\in[1/2,1]$. Its ideal exponent is $4+(h-1)^2/h$, a discount of $2-x$. The packed pair bound is the maximum of $E_i+\alpha I_i$ and $H_i=(1-\beta)E_i+I_i+\beta|\Delta_i|$, where $\alpha=(1-x)^2,\beta=(2-x)/4$.

For degree sum $U_i$ on pair i and residual part $J_i$ of $I_i-(W-S)/3$, $Y_i=2U_i-2J_i$ and $I_i=(W-S)/3+2U_i-Y_i/2$. The side difference is four times the vertex difference in the pair. Thus H has terms in $(s_0,W,\sigma,U_i,J_i,|\Delta_i|/4)$ with coefficients $(x/6,1/3,x/6,2+x/2,-x/2,2-x)$. The degree coefficients use orthogonal sum and difference with squares $1/3,1/2$. Residual $J_i$ has square $1/3$ and is orthogonal to $\sigma$ by symmetry and $\sum J_i=0$, with $\sigma$ square $12/5$. Cauchy gives H support $\mu_x t+R_x z$ with
$$
 \mu_x=1/3+2x/15,\qquad R_x^2=((2+x/2)^2/3+(2-x)^2/2+3x^2/20)/15 .
$$
Set $K_*=.599\le K$ and $I_i\le1/\sqrt{15}<.2582$. Set $K'=K_*-\alpha(.2582)$ and $Q_{K'}(s)=(K'-as)s/2$. If all $F_Q>K'$, averaging $Q_{K'}(S)<D_X^2$ gives $Q_{K'}(s_0)<v_X+(a/2)v_S\le(4/75)z^2$. Subtract $(4/75)z^2$ to get concave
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
First H cap uses $\mu_x^2+R_x^2$. Else $R_x^2t^2>\mu_x^2(1-t^2)$ at left, so square there and use decrease. Positive G gives $F_Q\le K'$. Since $E_i\le\Phi\le F_Q$, all its first pair bounds fit $K_*$. H and final fit.

Enumerate at $t\le K$. Up to .95 choose the row by squared comparisons and minimize maximum pair and $F_Q$ clocks to get $K\sqrt{15}\|w\|_2$. Include integer scalings of $(2,1/x,2)$ for the three fixed x in each rank stage. Write $Q=Q_K$.

### Reducing the root clock near equality

Merge two pairs using [rank-or-swap](https://arxiv.org/html/2611.09764v1#S4) and [Fischer swap](https://arxiv.org/abs/2611.03880). Put $\mu=\sum w_e/15$, $v=\|w\|_2\sqrt{1-t^2}$. Diagonals x,y sum four and one widths. Cyclic widths $r_1,r_2,s_1,s_2$ each sum two. Order side means $r\le s$ by reversing the singleton labels. Let $D=s-r$, $V=(r+s-4\mu)/2$, $e_r=(r_1-r_2)/2$, $e_s=(s_1-s_2)/2$. The layout term $B_0=x+y+r+s-9\mu$ has relabeling mean zero.

Pair products near $(4,4,1)\mu$ cost at most $8\mu+4v$. Trace shapes $R_1\times S_1,S_1\times R_2,R_2\times S_2,S_2\times R_1$, with $R_i=2^{r_i},S_i=2^{s_i}$. Peel $m=\lfloor T\rfloor$ bits on diagonals, $T=.079\mu$. Put $U_{ij}=A_iB_j,V_{ij}=C_iD_j$ on peeled strings.

For logs write $x=2^j y$, $1\le y<2$, and $w=(y-1)/(y+1)$. Put $L=2\sum_{i=0}^{17}w^{2i+1}/(2i+1)$ and $U=L+2w^{37}/(37(1-w^2))$. The tail gives $L\le\ln y\le U$. With $L_2,U_2$ from $y=2$, use $j+L/U_2$ and $j+U/L_2$ then round outward at $10^{-6}$. Round final discrete clocks up to $10^{-6}$. Lower logs exceed chord slopes.

Let P swap a bit pair and $C=I-P$.
$$
 \sum_{ij}\mathrm{tr}(U_{ij}V_{ij})=
 \sum_{ij}\mathrm{tr}(U_{ij}V_{ji})+
 \sum_{i<j}\mathrm{tr}((U_{ij}-U_{ji})(V_{ij}-V_{ji})).
$$
A P slot stacks A,C on R rows and B,D on R columns; C concatenates on S. Move one diagonal bit to each chosen side.

Let $W_{m-h}$ sum the products with h C slots and m-h P slots. In basis $(e_{00},e_{11},e_{01}+e_{10},e_{01}-e_{10})$, j antisymmetric slots give eigenvalue $(-1)^j(-2)^h\binom jh$ for $W_{m-h}$, from the polynomial $z^{m-j}(2-z)^j$. For profile $\theta$ set $d=\lfloor\theta m\rfloor$, and center $[a,a+d]$ at $c_\theta m$ within one using integer a.
$$
 Q(j)=(-1)^a\sum_{h=0}^d(-2)^h\binom{j-a}{h}
$$
equals $(-1)^j$ there. Vandermonde coefficients in $(-2)^h\binom jh$ are $c_h=(-1)^a\sum_{i=0}^{d-h}(-2)^i\binom{-a}{i}$. Write $I=R+\sum_{h\le d}c_h W_{m-h}$. R is zero centrally; elsewhere b has coefficient $(1-(-1)^jQ(j))/\|b\|_2^2$. With k off-diagonal slots b has support and squared norm $2^k$. Pack b on inner axes with signed inputs and dot outputs. Eight edges give log area $<8\mu+2v+O(1)$ by Cauchy. Packing replaces peeled bits. Copy and scan costs are subleading. Clear the polynomial-bit dyadic denominator in the monic lift, sum, divide exactly and reduce mod two.

Use $a_*=8.989752,t_f=.079$, $G=(c(a+b)-ab)_+^2/(4abc)$ on sorted axes. Shapes for R and words: $(x-T+r_1,y-T+r_2,s_1+k)$ and $(x-fT+s_2,y-fT+s_1,r_2+fT)$, plus side reversals. Exterior sums are $x+y+r+s-D-2T$ and $x+y+r+s+D-2fT$, $f=(m-h)/m\ge1-\theta$.

Cumulative increments from zero give $(640000d,10^8\theta,10^8c_\theta)$. Interpolate between knots for $d=D/\mu\le.05530$:
```
0 42572335 27892147  480 -489625 -53421  480 -486850 -52254
960 -965443 -101074  1920 -1897308 -187042  986 -679869 -63927
493 -377729 -34813  493 -374504 -34057  986 -739605 -65987
986 -727490 -63171  986 -715851 -60563  986 -704648 -58158
1972 -1377292 -109246  1972 -1337006 -100868  1972 -1299263 -93178
1972 -1263739 -86174  1972 -1230173 -79719  3944 -2366359 -142411
3944 -2250456 -122222  3944 -2143836 -104920  3944 -2044673 -89882
```
For R grades to .696 interpolate the convex correction through $q=0,.38,.66,.696$, with $g_q=G(5.921,2.921,2+.079q)$. For chord slope b, intercept $g_q-.079qb$, and per-slot factor $2^b$ bounded by $L=1.0461765,1.0659831,1.0753402$ respectively. Extend sums to all grades using $2+L+Ls$ for the antisymmetric count, use $s=p(2+L)/((1-p)L)$ at $p=c_\theta\mp\theta/2$ for
$$
 9+g_q-.079qb+.079[\log_2(2+L+Ls)-p\log_2 s-2].
$$
Maximize over chords and tails. For $f_0=1-\theta$ the log count bound is $T[f\log_2(1/f_0)+(1-f)\log_2(1/\theta)]$. Both costs decrease, so at $f_0$ the symmetric bound is $9-2f_0t_f+G(6-f_0t_f,3-f_0t_f,2+f_0t_f)+t_f[-f_0\log_2 f_0-\theta\log_2\theta]$. For $d>.05530$ use $(\theta,c_\theta)=(.07,.258502)$ with zero credit: $R_\theta\le9.003615,B_\theta\le8.889093$ covers through .1006. On the knots set $c_*=.196,d_*=.006$ and target $a_*-c_*\min(d,d_*)$. Fix each tail tilt s at the midpoint, making chord bounds affine on the segment. The clipped grade-.696 entropy is concave in p, with midpoint tangent slope $\log_2((.696-j)/j)$, zero when clipped. For words take the midpoint tangent in $\theta$ with slope $.079(2+G_a+G_b-G_c+\log_2((1-\theta)/\theta))$. For $x=.079(1-\theta)$, $G=D'^2/(4D)$ with $D=36-7x^2+x^3$. Differentiation using $D>35.9,|D'|<1.11,|D''|\le14,D'''=6$ gives $G_{xx}<3$. Entropy curvature $\le-4/\ln2$ makes the word clock concave. Evaluate midpoint bounds at both ends with signed outward logs, adding $-.659d$ for R or $d$ for words. Floors of $10^9$ times the least segment margins are $152,2809,7110,24747,354,2213,3300,1997,4352,6799,9320,3218,9082,15149,21440,27967,5466,20611,35960,51460$. Target affine since .006 is a knot.

Let $\delta=.000418$. Use tetrahedron at $t\ge1-\eta$ and define $e=v/\mu$. Cumulative increments from zero give $(10^5Q,10^7\eta,10^5e_{\max},10^6\ell_0,10^6H_2)$:
```
160 9439 16840 0 0  62 -653 -594 45238 171896
62 -439 -411 26 561  54 -294 -282 21 496
46 -210 -204 18 416  39 -156 -154 14 345
34 -120 -119 12 301  30 -99 -99 10 259
28 -82 -83 9 243  26 -75 -76 9 218
25 -66 -67 8 211  25 -61 -62 8 211
25 -60 -62 8 203  24 -58 -59 7 190
25 -53 -55 7 202  26 -55 -57 7 203
28 -55 -57 8 220  30 -58 -61 8 227
34 -59 -62 10 261  39 -66 -70 10 290
45 -72 -76 11 328  54 -81 -87 13 384
66 -92 -98 16 459  86 -107 -116 19 582
117 -132 -144 24 759  171 -165 -183 32 1054
274 -218 -245 44 1573  507 -304 -349 66 2607
1034 -463 -550 188 4465  3089 -679 -855 268 10266
5735 -1253 -1773 170 9931  12200 -1056 -1795 3111 25309
75800 -430 -860 8580 -8340
```
 D is purely residual, so $D\le\sqrt{2q}v<.1006\mu$. Axes sum 6,3,2 edges with centered squares $(3.6,2.4,26/15)$ and degree squares $(1.5,1.5,5/6)$ by vertex sums. Use split Cauchy with $q_{\max}$ for light rows, full squares for high. Deviations below $(.26,.23,.18)\mu$. Box $[5.6396,6.280]\times[2.6909,3.231]\times[1.8047,2.275]$. If $G>0$,
$$
 -G_a=\tfrac12-b/(4c)-c/(4b)+bc/(4a^2),\quad
 G_c=(a+b)^2/(4ab)-ab/(4c^2),
$$
and $-G_b$ swaps a,b. Nonnegative, decreasing in a,b and increasing in c since $c<b<a$ and $c^2(a^{-2}+b^{-2})<1$ on the box. At $(5.6396,2.6909,2.275)$ get half-sum $<.341$, $G_c<.413$. Restoring D in R adds at most .341D since a,b move by $-D/2$ and c by $D/2$.
Word clock decreases in f by $2(.341)<2$, and G decreases with D. At symmetric references use $a_*\mu+B_0$ plus errors, with skew $-.659D$ for R and at most $D$ for words. For $z\ge z_0=.696$ clip $j=z/2$ to each tail. Use exponent $H_3(j,z-j,1-z)+1-z$, with $H_3(x)=-\sum x_i\log_2 x_i$. Derivative in z $\log_2((1-z)/(2(z-j)))$ for fixed j and $\log_2((1-z)/z)$ otherwise. Both $<-.413$ by $((1-z_0)/(2(z_0-.49180)))^{1000}<2^{-413}$. At $z_0$, $9-2t_f+g_{z_0}+t_f[H_3(j,z_0-j,1-z_0)+1-z_0]$, with upper logs fits $R_\theta$; restore skew.

Zero-skew deviations $(\Delta x+V\pm e_r,\Delta y+V\mp e_r,V\pm e_s)$ or exchanged. Subtract $(\nabla G(5.921,2.921,2)+\nabla G(5.921,2.921,2+.079(.696)))/2$ from the core, with zero mean as for $B_0$. Write $g_\Sigma=\sum g_i$. Differences $(d_a,d_b,d_\Sigma)$ below $(.00530,.02330,.02006)$. For fractions p,q degree core $(-2d_a+d_b+d_\Sigma/2)$ times the singleton sum, with magnitude below .002678. Singleton vertex sums give residual $V=-\Delta y/2$. Remove mean and vertex lifts for $\Delta x,\Delta y$ Gram $\frac15\left(\begin{smallmatrix}8&2\\2&3\end{smallmatrix}\right)$; average variance divides by 9. For $y_d=d_b-d_\Sigma/2$ obtain $|d_a-.155y_d|<.000140$ and $|y_d|<.03332$, or .019471 without the last profile. The light degree coefficient is $<.001342$. Gram bounds give excess RMS pairs $(.000694\sqrt p,.00977\sqrt q)$, $(.000348\sqrt p,.00575\sqrt q)$ in v units. The differential uses $g_a-g_b,g_c$ on $e_r,e_s$, or exchanged. Bound by $(b|e_r+e_s|+c|e_r-e_s|)/2$ for $(b,c)=(.16464,.07772)$ or $1.0019(.144072,.068353)$ for light references, by gradient sum and difference. Side projection squares are $(1,1)$, $(2,0)$, by vertex sums. Continuous word references span $.19100616\le\theta\le.42572335$. Check value and gradient bounds on eight equal cells. Clear $4a^2b^2c^2$ for G gradients and $(a+b)abc$ for log-ratio gradients, or 1 for polynomial bounds. Substitute per cell $\theta=\theta_l+x(\theta_r-\theta_l)$. The inequality $P(x)>0$ has degree-six Bernstein coefficients $\sum_{i\le j}[x^i]P\binom ji/\binom6i$. Floors of $10^8$ times the least coefficient ratio by cell are $170,345,633,1033,1546,1768,1073,171$; on $[.27,.42572335]$ use $898,1203,1557,1961,1761,1300,839,171$.

Center widths as $u_i+u_j+r_{ij}$, $\sum u_i=0$, with zero residual vertex sums, and put $h_{ij}=u_i+u_j-r_{ij}$, $\|h\|_2=v$. The side forms are $P=h_A-h_B$ for disjoint pairs and $Q=2(u_i-u_j)$ for the singleton pair, up to signs. Average over the 45 edges of the graph on pairs joined by disjointness. Orient from smaller h to larger h (resolve ties by index); $k_i=2d_<(i)-6$ at pair i, so $\sum |P|=\langle k,h\rangle$. For every cut of the graph at most 30 edges cross, since its edges partition into 15 triangles (the perfect matchings). Thus total positive k and total negative magnitude are each at most 30.

With at most four entries of magnitude 6 per sign, concentrate each even mass to get $\|k\|^2\le2(4\cdot36+16+4)=328$. Otherwise five extrema intersect, hence form a star, as a triangle excludes a fourth. Reverse to make them sinks. Each remaining pair sends three arrows to the star, leaving a cubic graph with indegree $d_i$ and $k_i=2d_i-6$. With at most three $d_i=3$, $\sum d_i^2=15+2n_2+6n_3\le39$ by $2n_2+3n_3\le15$, where $n_j$ counts indegree j. If four have indegree 3 they form a star on five vertices, so each other pair has at most one incoming arrow. Five sinks are impossible. Then $\|k\|^2\le180+4(39)=336$. This gives $\mathbb E|P|\le\sqrt{336}v/45<.40735v$; sorting vertices gives $\mathbb E|Q|<.55778\sqrt p v$. With the core obtain $.05798v$ by Cauchy.

Sort u and set $b_{ij}=2(i+j)-10$ for labels $0,\ldots,5$. Degree lift factor four gives $\mathbb E(B|P|+C|Q|)/2$ with coefficient $Bk/90+Cb/60$ on h. Then $\sum b_i^2=280$, $\langle k,b\rangle\le\sum_{i\sim j}|b_i-b_j|=272$ (unordered edges). Each 4-set contributes $4(d-a)+2|a+d-b-c|$ to this sum. Five sinks at v give cross at most $9\sum_{i\ni v} b_i+\sum_{i\sim j,\ i,j\not\ni v}|b_i-b_j|$, giving $-104,-12,64,136,204,256$ for the six v. Reflect for sources.

Four sinks at v lose their penalties $L_i=2\sum_{j\sim i}(b_j-b_i)_+$. Star sums less largest are $232,140,100,64,28,4$ by vertex; reflect for sources. Four extrema per sign give additive losses at best centers 5 and 0, since shared arrows agree with b. At 5 the deletion losses are $4,12,16,16,16$. If either includes $05$, combined loss is $\ge16$. Otherwise hub $05$ with three edges gives three triangles. Outside arrows cancel on nonhub vertices. Each triangle contributes $\le8$ nonhub squares, or $\le4$ if both hub arrows agree. Hub magnitude 4 needs two such triangles (6 excluded). Seven squares $\le32$, hence sum $\le320$ and cross $\le264$. At most three extrema in one sign gives its squares $\le156$.

Ordering by b gives indegree blocks $0;0;0,1;1,2;2,3,4;4,5;5,6;6;6$ by lower pairs and tied cliques. The square sum is 296. Cross $\ge268$ permits at most one unequal reversal (cost $\ge4$); ordered block indegrees imply a square increase $\le8$. For five sinks at 5, internal b order gives indegrees $0,0,0,1,1,2,2,3,3,3$, total squares 328 including the star. Unequal reversal gives cross $\le252$. Cross 264 means one reversal or two loss-4 reversals. Disjoint reversals add at most 16 squares. Opposite shared roles cancel there. Equal roles give tied b and distinct indegrees elsewhere, giving at most $24-8=16$. Thus squares $\le312$ there. Below 264 cross is $\le260$. Bounds $(304,272),(312,264),(320,260),(328,256),(336,252)$ give norm $<.046299$. For the degree projection, rearrange a test vector v in b order and bound the k term by absolute differences. Fixed coefficients are $C(2i-5)/15$ plus the four-set contributions $2B(v_d-v_a)/90$. Clear denominator 15000000, giving first half $b_0=(-822005,-397155,-116377)$, antisymmetric. Four-set terms $|v_a+v_d-v_b-v_c|$ have scale $g=24012$. Equal signs use sums and opposite signs differences. Reflections give first halves
$$
 A=\begin{pmatrix}1&-1&-2\\1&-2&-1\\0&-1&-1\\1&-2&1\\0&-1&1\\1&-1&0\end{pmatrix},\quad
 B'=\begin{pmatrix}1&-1&0\\1&0&-1\\2&-1&-1\\1&0&-1\\2&-1&-1\\1&1&-2\end{pmatrix}.
$$
Put $T=((1,-1,0),(1,0,-1),(0,1,-1))$. For row subsets I maximize $X=\|b_0+g\sum_{i\in I}\pm A_i\|^2$. For multiset $V=T\cup\{B'_i:i\notin I\}$ maximize $Y=\|\sum_{v\in V}\operatorname{sgn}(h\cdot v)v\|^2$ over $h=100(v_3-v_2,v_1-v_3,v_2-v_1)\pm v$ for $v\in V$. The tests meet both sides of every boundary in the sum-zero plane up to sign, preserving nonzero projections on other lines. Maximizing $2(X+g^2Y)$ by $|I|=0,\ldots,6$ gives
$$
(1887665424742,1887665424742,1886957935174,1886957935174,
1887665424742,1886250445606,1885542956038).
$$
Divide its square root by 30000000 (degree norm $2\|v\|$) for cap $M=.045798$. For $L_0=.046299,q\le.02$, $M<L_0\sqrt p$, so the dot bound increases through M. Use $\min(L_0,M\sqrt p+\sqrt{L_0^2-M^2}\sqrt q)$. Scale light side bounds by $1.0019$ (nonnegative coefficients). Add core $(.000348\sqrt p+.00575\sqrt q)v$. For ten $3+3$ partitions P take the internal-edge indicator minus $(2/5)\mathbf1$, a residual vector $b_P$. Its half has Gram $I-\mathbf1\mathbf1^{\mathsf T}/10$ since distinct partitions share two internal edges. Thus $f_P=\langle b_P/2,w_R\rangle$ has mean zero and norm $\sqrt q v$. Each partition pair swaps singletons about complementary pairs, giving the 45 skews $|f_P-f_Q|$. The sorted-gap expansion has centered steps with difference-sum/norm ratio $\sqrt{10k(10-k)}\ge\sqrt{90}$. Hence total differences $\ge\sqrt{90q}v$ by the triangle inequality, and $\ge9D_{\max}$ by pairing both extremes with the interior. For cap $b=d_*\mu<D_{\max}$ scale by $b/D_{\max}$, giving sum $\ge9b$. Thus mean credit in v units is at least $c_*\min(.2108185\sqrt q,d_*/(5e_{\max}))$. Through .242, $D/\mu<.05530$. For $.12<q\le.242$ credit exceeds .0018, fitting .04940.

$V\pm e_i$ has two-edge coefficients $3/4,-1/4,1/4,1/4$. Diagonals are disjoint from these, so centered squares for $\alpha,\beta,\gamma$ are $3.1,1.9,37/30$. Pointwise caps $(1.761,1.379,1.111)e$. $\sigma=\alpha+\beta$ is residual, square $8/5$, giving RMS and point caps $(.422,1.265)\sqrt q e$. Thus $|u''|=2|\gamma\sigma-\alpha\beta|<7.68e^2$.

Pointwise $u'$ norm $<10.8$ by disjoint supports, with square at most $4(.945)^2+3.945^2+4.2^2/2+9+8.890^2$. Reference $u$ caps are .88250 for light references and 1.01239 including the final one.
 For singleton sum U the degree axes are bounded by $(3|U|+|P_D|+|Q_d|)/2$. For each of 45 layouts let $f(g)=(A P_D,B Q_d,C U)$ on the centered prefixes u of five gaps $g\ge0$. Take each singleton pair $i<j$ and each complementary pairing $ab|cd$, so $P_D=u_a+u_b-u_c-u_d,Q_d=2(u_j-u_i),U=u_i+u_j$. Use $(A,B,C;\rho)$
$$
 (.5,.5,1.5;.83341^2),\quad(.33674,.16328,.016877;.05796531),\quad(.5,.5,.5;.35557596).
$$
Bound mean $(\sum |f_i|)^2\le4\rho\|u\|^2$. For nonzero gaps normalize their sum; reversing and negating u gives $g_0\ge g_4$. Start rays $e_0,e_1,e_2,e_3,(e_0+e_4)/2$. For rays x,y use centered prefixes times six, $u_x,u_y$, and corresponding $f_x,f_y$. Set
$$
 D_{xy}=180\rho\langle u_x,u_y\rangle-\sum_{\rm layouts}[\langle f_x,f_y\rangle+\sum_{i<j}|f_{xi}f_{yj}+f_{xj}f_{yi}|].
$$
This quadratic lower-bounds the desired gap on nonnegative ray coefficients, by exact diagonal squares and triangle inequality termwise on absolute products. A digit $i(i-1)/2+j$ ($i>j$) branches in preorder, replacing ray i by midpoint of i,j in the first child and ray j in the second. These cones cover the parent. A,B,C,D,F leaves scale positive off-diagonal entries by $1,0,1/2,1/4,3/4$ respectively, then require positive pivots $d_{ii}$, updating $d_{jk}\leftarrow d_{jk}-d_{ji}d_{ik}/d_{ii}$. The removed part is nonnegative. G tests entrywise nonnegativity. Trees in triple order:
```
31047A8A6C9136ABBA13AB7BF38A6C7106GBBA910AB58C0B2A8AAA10AD58F60A27BAA920A7CBAA60B72A5AAC80B72B5BB5BB
B8A75AA9518A6A7AG8A6A7AA46ACA615A3B4BB85C3C94CA247ABBG32AB542C85AB7B9BG82BA7BA42BBA158472A103AB8BG85
ACC1A20BB5AC10AB2BB74BBA472AAAA85C32470BGBBG947AGA4CG3642706BGG0BBCDA54CB42BAA7A36A8A9A7AA8B46A7AA6B
958A6BA3DA75A3AA85A936AAA3AB5C31AAA7A8A6B47AB9B7BB47C8B9B06AB7AB9A8AA

31B827AAA2AA48270AAAB20A7AAB85B9147AAFAA5B9472ABABA

31048AA8AA74A3B9A8AB382BA6B7BB4827AAA72AA6B9BA8A9C6D7BA84CF742A8AA95AA8A6A9AA4620A74AAAA2708C3AC84AC
4AC829AA9AA95AAA75G9AA85G94AAG95A4AAA6A5927AAG8274AAGG724AAAA938B0ABB875ACA72CAA480FC7061AA8A9A6AA2A
8AB90A2470AAAAA0169A8AB8731AAA31AAA72AAC627AAA8270BABB720AAAA274801FAA01AAA819B6AAA951AAB1AA82461AAA
651AABA6140AABAA641AA1AAA716AAA8160ABBB610AAAA85B9AA9517AB8A7A6AAA714A5A9AA5A4A3A9AA1657AC47A9AB9A7A
A9580AA0A7C4B9BC4031BBB7BC30ABA850AA04AA4C3CA704AA4C3BAB56A9BB936A8A7AA48AAA63A5C47A2B9AAF85C402B9DB
F70BAB74CBB
```
The $(\mathrm{LDL},\mathrm{G})$ counts are $(174,11),(26,0),(250,6)$. Floors of $10^6$ times minimum pivots are $63802,15085,22388$; G minima floors $79989,1202817$ in trees one and three.  Degree squares $1.5,1.5,5/6$ follow by orthogonality. Residual squares $1.6,.4,.4$. Side residuals agree up to sign.

Set $s=a+b,\lambda_r=\ln(sc/(ab))$. For positive $\lambda_r$, $G=s(\cosh\lambda_r-1)/2$ and
$$
G''=\sigma\sinh\lambda_r\lambda_r'+s[\cosh\lambda_r(\lambda_r')^2+\sinh\lambda_r\lambda_r'']/2 .
$$
In light rows $r_q,p_q$ round $\sqrt{q_{\max}},\sqrt{1-q_{\max}}$ up to $10^{-6}$ and take e at its cap. Lower axes $a,b,c$ for arithmetic are $5.921-1.761e,2.921-1.379e,2-1.111e$. Use $S_0=8.842-1.265r_qe,S_1=8.909266+1.265r_qe$. $\sinh\lambda_r\le W/(ab)$ for $W=U_0+K_u ey+3.84e^2y^2$, $K_u=\min(10.8,8.9252p_q+7.922r_q)$.
For initial $u'$, degree core $(2b-a)U$ and the side is $(a-b)e_r+(a+b)e_s$ up to signs. Orthogonal degree forms $U,P_D,Q_d$ have squares $1/3,1,2$. Using $|2b-a|\le.079$, the degree norm squared is at most $.079^2/3+2(5.955)^2+2.955^2<8.9252^2$. The residual core $(c-b)\Delta x-a\Delta y$ is orthogonal to $P_R$, by swapping diagonal pairs. Its Gram gives full residual square at most $(8(.955)^2+4(5.955)(.955)+3(5.955)^2)/5+5.955^2<7.922^2$. The sum increases up to $q=.12$. For $2Qe_{\max}^2\le.03^2$ the knots give $\theta\ge.27$, so use $U_0=.875$ and side scale one, by the same Bernstein tests. Otherwise use .88250 and scale 1.0019.
 Core coefficients $d_1=1/s-1/a,d_2=1/s-1/b,d_\Sigma=2/s+1/c-1/a-1/b$ give degree magnitude $<.016877$. On residuals the pair $(d_1,d_2-d_\Sigma/2)$ differs from $(-.05575,-.33254)$ by at most $(.00006,.00422)$ on low-q refs. By Gram the center RMS is below .097841; add $.00006(.422)+.00422(.259)$, for $(.016877(.259)\sqrt p+.09896\sqrt q)e$. Sum and difference coefficients below $A_d=.33674,B_d=.16328$, from $(1/b-1/a\pm1/c)/2$. Write $P_d,Q_d$ for the side sum and difference forms and $P_D$ for the degree part of $P_d$. The second and third cone inequalities give degree means .05796531 and .35557596 in squared norm units. In the log derivative square $\mathbb E P_d^2\le(p/5+q/9)v^2$. Mixed absolute terms with $P_R$ add at most $2A_d(B_d\sqrt{2/5}+.016877\sqrt{1/15})\sqrt{pq}v^2/3$. Thus the initial RMS cap in e units is $.09896\sqrt q+\sqrt{J_L(q)}$, $J_L=.05796531p+(A_d^2/9)q+.02416111\sqrt{pq}$.
For $\gamma$, the maximum is $|V|+(|P_d|+|Q_d|)/2$, with $V_D=U/2$. Squared RMS coefficients for $(V_D,V_R,P_D/2,P_R/2,Q_d/2)$ are $(p/60,q/60,p/20,q/36,p/10)$ in $v^2$ units. Squaring separates degree/residual variances of V and $P_d$. Pure residual squared cap is $(\sqrt{1/60}+1/6)^2<.087478$. Cauchy on $(V_D,P_R/2),(V_R,P_D/2),(V_R,Q_d/2),(P_R/2,Q_d/2)$ and the factor two give mixed coefficient below .287828. Hence squared cap $J_C=.35557596p+.087478q+.287828\sqrt{pq}$.

For $\lambda_r''=P_+-P_-$ use mean and point caps $e^2(M_\pm,N_\pm)$, where $P_+=(\alpha/a)^2+(\beta/b)^2$, $P_-=(\gamma/c)^2+(\sigma/s)^2$.
Set $P=a^{-2},Q=b^{-2}$ and $F_{A,B,C}(q)=A(1-q)+Bq+2C\sqrt{q(1-q)}$. Use the following triples for $M_+,N_+$:
$$
\begin{split}
M:&\ (.83341^2(P+Q),(1.6P+.4Q)/9+J_0/3,.83341(J_0+(P+Q)/6)),\\
N:&\ (1.5(P+Q),[1.6P+.4Q+\sqrt{(1.6P-.4Q)^2+.16PQ}]/2,
\sqrt{1.5(1.6P^2+.4Q^2+.4PQ)}).
\end{split}
$$
Here $J_0=\sqrt{(1.35P^2+.15Q^2-.1PQ)/9}$. In residual units the two axes are $X\pm u,Y\mp u$, with core squares $1.35,.15$, inner product .05, and $u$ orthogonal of square $1/4$. Cauchy on $|u||PX-QY|$ and the opposed degree axes gives M. Residual Gram entries $1.6,.4,-.2$ give N by spectral and mixed norms. Round these and $\sqrt{q(1-q)}$ up at $10^{-7}$, and use the row end when $A\ge B$ and its lower derivative is positive. Else use $(A+B+\sqrt{(A-B)^2+4C^2})/2$ with upward rounding. At light row Q use local side RMS squares. For $J(q)=A(1-q)+Bq+C\sqrt{q(1-q)}$ with $A>B$, take the universal RMS cap u unless $C(1-2Q)/2>(A-B)\sqrt{Q(1-Q)}$. Then take $\min(u,\sqrt{J(Q)})$ by concavity and the derivative. Round roots up at $10^{-7}$ for the test and value. Apply this to $J_L,J_C$ with universal caps .247643,.64818, giving $h,m_c$. Thus $M_-$ is the squared sum of $(m_c/c,.422r_q/S_0)$, and $N_-$ the squared sum of $(\min(\sqrt{37/30},.91288p_q+.63246r_q)/c,1.265r_q/S_0)$. Mixed point bounds increase to row ends. Use $J$ rounded up at $10^{-6}$ from $\sqrt{M_+N_++M_-N_-}$ since $(P_+-P_-)^2\le P_+^2+P_-^2$. For light rows split $y\in[0,1]$ into 128 equal parts. On segment $i$ bound axes and $S_0,S_1$ at $e i/128$, then recompute $M_\pm,N_\pm,J_i$. Derivative norms still use full e. Keep $W(y)$ and the initial $A=.09896r_q+h$ from full e. Minkowski integration gives $Y_i=A+e[\sum_{j<i}J_j/128+J_i(y-(i-1)/128)]$. Set $R_i=1+W(i/128)/(ab)$ using segment lower a,b. Sum the integrals against $1-y$ on these segments of
$$
 (W/(ab))(.422r_qY_i+S_1M_+/2)+(S_1/2)((R_i+1/R_i)/2)Y_i^2.
$$
Integrate $y^k(1-y)$ by $y^{k+1}/(k+1)-y^{k+2}/(k+2)$. Round $H_2$ up at $10^{-6}$. Use $x=\sqrt q$, $y=\sqrt{1-q}$ for the light slope. Start from $L_0$ (or $\min(L_0,My+hx)$ for row $Q\le.02$, $h=U(L_0^2-M^2)$). Apply the side scale, add $.000348y+.00575x$, subtract $.196\min(.2108185x,.006/(5e_{\max}))$. Each branch decreases before saturation and increases after, using $x/\sqrt{1-x^2}\le\sqrt{.02/.98}$ for the M branch. Take the larger endpoint. Round roots up at $10^{-7}$ for cost and $\sqrt q$ down for credit, then round $\ell_0$ up at $10^{-6}$. Split first radial row at $Qj^2/144$, $j=0,\ldots,12$. Subrow increments for $(10^6\ell_0,10^6H_2)$ are
```
46147 163893  -97 693  -96 692  -98 690
-97 688  -99 687  -98 685  -100 683
-99 681  -101 679  -83 678  36 675
```

For $Q=.242,1$ use one interval, global $M_+,N_+$ caps, $m_c=.64818$ and $\sqrt{37/30}$ in $N_-$. Take $K_u=10.8$, $(U_0,A)=(.88250,.300),(1.01239,.291)$. The middle A follows from $.247643+.09896/2$. At the final reference, degree log coefficient $<.01832$ and second residual discrepancy $<.00492$ give $A\le\sqrt{J_L}+.09916\sqrt q+.0004\sqrt p$ with unchanged side caps. With $m=.05796531p+.01259932q+.02416111[pq+.48^2]/.96$, upper bound A by $(m+.231^2)/.462+.09916(q+.6^2)/1.2+.0004(p+.8^2)/1.6$. This quadratic has maximum $<.291$ by its vertex. Integration gives .23467,.22633.

The flat branch preserves $G'$. Minimize $B_0$ plus maximum correction by rational comparison. Its mean is at most $\mu(a_*+\ell_0e+H_2e^2)+o(\|w\|_2)$, also for $v=0$. In units $\|w\|_2/\sqrt{15}$ the leading cost is
$$
 f(e)=\frac{a_*+\ell_0 e+H_2e^2}{\sqrt{1+e^2/15}} .
$$
For each row $e_{\max}^2(1-\eta)^2>15\eta(2-\eta)$. Set $P(x)=(9-15\delta)^2(1+x^2/15)-(a_*+\ell_0x+H_2x^2)^2$. On $[l,r]=[0,e_{\max}]$ let $u_k=[y^k]P(l+(r-l)y)$. All five $\sum_{k\le j}u_k\binom jk/\binom4k$ exceed $4.05\cdot10^{-7}$ in the 44 tests. The degree-four Bernstein expansion proves $P>0$, fitting $K_1=\sqrt{15}K$.

For $.95\le t\le1-\eta$ set $h=1$ and minimize $\Phi$. First pair bound fits. H support $(7t+\sqrt{41}\sqrt{1-t^2})/15$ decreases from below .577. If $t\le0.99873731$, the all-fail quadratic gap $((14t-4)/75)(1-t)-.4\delta t$ is positive by concavity and its endpoints.

For larger t set $z_* =0.05024>z$, $m=S/3$, $d_i=x_i-m$ and $D^2=\sum d_i^2$. An $x_i$ unit contrast has square 4, vertex sums $-2a_i$ twice each, hence degree and residual squares 2 each. Thus $D^2\le(2/15)(\sqrt p+\sqrt q)^2z^2$ and $|d_i|\le\sqrt{4/45}(\sqrt p+\sqrt q)z$ using a contrast of square $2/3$. With $S\ge.8t-.4\sqrt qz$, at row end Q use $r$ below with $|d_i/m|\le r$ (bound $\sqrt p+\sqrt q$ by $\sqrt{1-Q}+\sqrt Q$ up to $Q=.242$, or $\sqrt2$ for $Q=1$).

Write $e_i=d_i/m,u=\sum e_i^2,v=e_1e_2e_3$. The cyclic ratio sum in units m minus three is $(3u/2+u^2/4-9v)/(1-u/2+v)$ by symmetric sums. The bound $\Phi\le S/2+\sum_i x_jx_k/(4x_i)$ gives a coefficient of $D^2/S$ at most $3/4$ times $(3/2+u/4-9v/u)/(1-u/2+v)$ (use equality at zero variance). Take the worse sign $v\le0$, with two nonnegative magnitudes summing to $s\le r$ and product $\tau s^2$, $0\le\tau\le1/4$. Then $u=2s^2(1-\tau),v=-\tau s^3$. The last ratio is
$$
 \frac{3/2+s^2(1-\tau)/2+(9/2)s\tau/(1-\tau)}{1-s^2(1-\tau)-\tau s^3}.
$$
For $0<s<.082$, numerator $<1.626$ has $\tau$ derivative $>4.459s$; denominator $>.993$ has derivative $\le s^2$. Maximize at $\tau=1/4,s=r$; C rounds up $\frac34(3/2+3r^2/8+3r/2)/(1-3r^2/4-r^3/4)$. For $q\le0.0016$ we instead average the signed cubic term. Take $r=0.058505$ and $d_0=1-r^2-r^3/4$. Since $\sum e_i=0$, the box $|e_i|\le r$ gives $u\le2r^2$ and $|v|\le r^3/4$. Numerator nonnegativity follows from $|v|\le ru/2$. Thus
$$
 S^2(\Phi-aS)\le[(9/8+3r^2/8)SD^2-(81/4)d_1d_2d_3]/d_0 .
$$
The degree contrasts are $-2U_i$, with U the three matched pair sums. Since $3\prod U_i=\sum U_i^3$ and each edge occurs in three matchings, $\mathbb E\prod (-2U_i)=-(16/15)\sum (u_i')^3$. On the unit zero-sum sphere the cubic maximum is $4/\sqrt{30}$: stationary points have two values, giving $|6-2k|/\sqrt{6k(6-k)}$. The uniform degree and residual contrast variances sum to $(4p/75)z^2$ and $(4q/135)z^2$, with coordinate caps $\sqrt{4p/45}z,\sqrt{4q/45}z$. Expand the cubic via $3\prod d_i=\sum d_i^3$. Cauchy on $D_i^2R_i$ and coordinate caps on other terms bound $-\mathbb E\prod d_i$ by $k_3z^3$, $k_3=.001677+.011853\sqrt Q+.008835Q+.002945Q\sqrt Q$, $Q=0.0016$.
Write $J=.4U(Q)z$ and $S_*=.8t_*$. Mean $(K-aS)S^2$ is $(K-as_0)s_0^2+(K-3as_0)v_S-a\mathbb E\sigma^3$. Use $|\sigma|\le J$, $v_S\le(4Q/225)z^2$, and $\mathbb E SD^2\le(s_0+J)(4/75)z^2$. Failure of all matchings gives after division by $s_0^2$ $K-as_0<c_{\rm avg}z^2$, with
$$
 c_{\rm avg}\le\frac{(9/8+3r^2/8)(S_*+J)(4/75)+(81/4)k_3z}{d_0 S_*^2}
     +\frac{(2.4a-K+aJ)(4Q/225)}{S_*^2}
$$
Round roots in $k_3$ up. The bound is $c_0+c_1z$, $c_1>0$. For $x=1-t$, $z=\sqrt{x(2-x)}$ implies $xz'\le z/2$, so $x(.6-2c_0-2c_1z)$ increases since $.6-2c_0-3c_1z_*>0$. At $x=0.0009439$, upward $z$ rounding gives $c_0+c_1z<0.078555807$ and $(.6-2(0.078555807))0.0009439>.000418$, a contradiction.

For $q>0.0016$ use the K6 matching polytope: weights $\ge0$, degrees one, triangle sums $\le1$. In a tight triangle the nine cross weights mix corresponding single-crossing matchings. If all triangles slack, extreme fractional components are odd cycles by alternating-cycle perturbations and dimension. Two half-triangles violate constraints. The residual ball radius $1/\sqrt{15}$ fits by edge/triangle squares $3/5,9/10$ and slacks $1/5,2/5$. Put $R=w_R/\sqrt{15}$ and $r'=R/\|R\|_2$. A mixture with marginal $1/5+\lambda r'$ has mean $S=s_0-\lambda\|R\|_2$. For $q\le.242$, set $m=-\min r'_e$. The successive cases, up to the listed m upper endpoints, give $(m,\lambda,\gamma,n)$:
```
.32 .42 0 .632456  .4 .42 .12913 .626569
.475 .42 .22691 .614097  .52 .38461538 .32144 .595045
.56 .35714285 .37971 .579586  .6 .33333333 .43267 .562849
.625 .32 .48691 .542798  .65 .3076923 .52157 .528292
.675 .29629629 .55693 .512  .7 .28571428 .5931 .493618
.72 .27777777 .63024 .47272  .74 .27027027 .66081 .453787
.757 .26420079 .69233 .432394  .77459667 .25819888 .72007 .411764
```
Each radius and the alternative .25819888 satisfy $\lambda m\le.2$ and $\lambda\sqrt{.9}\le.4$.
Set $u'=u/\sqrt{15}$, $s_j=\sum_i(u_i')^j$, $g_{ij}=u_i'u_j'$. Subtract constant square $s_2^2/60$ and degree square $(s_4-s_2^2/6)/4$ from $(s_2^2-s_4)/2$ to get $\|g_R\|^2=(21/40)s_2^2-(3/4)s_4$. On an edge achieving $-m$, let h be minus its normalized residual projection and $x=((u_i')^2+(u_j')^2)/s_2$. Since $g_R(e)=u_i'u_j'+((u_i')^2+(u_j')^2)/4-s_2/20$, $g_R\cdot h/s_2\le(.05+x/4)/\sqrt{.6}$. Cauchy in the two/four coordinates gives $\|g_R\|^2/s_2^2\le.4-(9/16)(x-1/3)^2$. Apply Cauchy to $r'-\gamma h$, then to $x-1/3$ and this norm bound. With $\rho=m_{\min}/\sqrt{.6}$ from the case's lower endpoint,
$$
 g_R\cdot r'/s_2\le 2\gamma/(15\sqrt{.6})+
 \sqrt{(2/5)(1+(32/27)\gamma^2-2\gamma\rho)}<n .
$$
When degree vanishes its contribution is zero. Since $D_D^2=4\sum_{ij\in M}(u_i'+u_j')^2$ and $s_2=pz^2/60$, the mixture degree mean is bounded by $A_p pz^2$, $A_p=4/75+(2/15)\lambda n$.
Residual square is $4\sum R_e^2-(4/3)(\sum R_e)^2$ on M. At maximum $r'_e=v\le\sqrt{.6}$ each endpoint has negative square sum $\ge v^2/4$ by zero vertex sums. Thus $\sum(r'_e)^3\le v(1-v^2/2)<.542218$. Jensen bounds the subtracted mean by $(4/3)\lambda^2\|R\|^2$ from below. The residual coefficient is $A_q=[4(.2+.542218\lambda)-(4/3)\lambda^2]/15$.
Cross term $-8\sum_{e\in M}(u_i'+u_j')R_e$ by vertex sums, with zero uniform mean. In the biased mean use $l_i=\sum_j(r'_{ij})^2$. The remaining $K_5$ must cancel the sum-zero incident entries, and its incidence product $3I+\mathbf1\mathbf1^\mathsf T$ forces remaining square at least $l_i/3$. Thus $l_i\le3/4$, $\sum l_i=2$, $\sum l_i^2\le11/8$. Cauchy with $\|l-\mathbf1/3\|^2\le17/24$ bounds the cross coefficient by $A_c=.05795\lambda(3.872984)$.
Average $aS+CD^2/S$ with lower S bound $S_{\min}$. At row end Q use
$$
 L\ge C[A_p(1-Q)+A_qQ+A_c\sqrt{Q(1-Q)}]/S_{\min}-.3,
 \qquad b\le .75\lambda\sqrt{q_{\rm low}/15}.
$$
Bracket increases to .242. For $q>.242$ take $S\le s_0-z\sqrt q/15$. Monotonicity in S uses $S>.7788,C<1.225,D^2\le(4/15)z^2,z<.05024$. Use $L\ge C D_*/S_{\min}-.3$: for $.242<q\le.30$ use $D_*=(2/15)(U(.30)+U(.70))^2$, then $4/15$. The respective lower bounds $b$ are $\sqrt{.242}/20,\sqrt{.30}/20$ rounded down.
Use $U(x)=\sqrt x$ rounded strictly up at $10^{-8}$, $t_*=0.99873731$. Take $F=U(Q)+U(1-Q)$ through .242 and $F=U(2)$ for 1. Use $r=3U(4/45)Fz_*/(.8t_*-.4U(Q)z_*)$ rounded strictly up at $10^{-6}$, and C rounded up at $10^{-5}$. Set $S_{\min}=.8t_*-.4U(Q)z_*$ down at $10^{-6}$, replacing $.4U(Q)z_*$ by $U(Q)z_*/15$ at 1. Round L strictly up at $10^{-5}$ and b, $\sqrt{\eta(2-\eta)}$ down at $10^{-8}$. At both endpoints through $z_*$, $bz-Lz^2-\delta>0$ for at least one radius per case through .242 and for the high row. Negative L is increasing, else use concavity.

Ordinary calls use the paired schedule and first $u=1$ bound with $\delta=0$ for $.95\le t<1$, and $F_Q=.6$ at one. They fit $K_0=(3/5)\sqrt{15}$. Tetrahedron root-only; compare squared norms.

Use delimited tapes, mergesort and local joins. Keep children on top and charge scans and polynomial-bit counters.

### Joint evaluation of the first child table

A root packet depends on its marker bag. Graph and ports are independent of the choices. Isolated root packets can keep their labels and contribute scalar entries. If the child has at most H edges, enumerate its internal assignments separately for each root table key.

In 4.1--4.5 attach each root pair e's $B_C$ to its packets at the fixed root coordinate, zero elsewhere. Total $C_e=(2/r^2+o(1))M_0$. Uniform new labels give mean $C_e/r$ per coordinate and symbol, each contribution $\le B$. Exceeding $(1+1/\lambda)C_e/r+1$ has potential with base $1+1/(B\lambda^2)$ of mean $\exp(-\Omega(C_e/(B\lambda^3)))$. Add the $O(r^2u_d)$ potentials before choosing words, sum $o(1)$ by the same rational conditional products. Ignore array indices.

Route root bags to their child packet group at the center. Grandchildren specialize to local root choices. Split each of five root pair budgets $b_e$ among r groups (polynomially many splits). Suffix tables rank and unrank restricted choices.

Tabulate restricted root and current labels per split by scalar recursion. The root generating function now uses capacity at most $(1/r+o(1))C_e$ per restricted root pair, root mode spacing and precision. Thus the restricted root label width at any grandchild is at most $\sqrt{5/6}\sqrt\Xi R_0+o(R_0)$, by the 4.5 Cauchy--Schwarz estimate with at most five pairs and total root budget at most the root precision.

Interleave three schedules. In units $\sqrt\Xi X$, the restricted root widths $e_j$ satisfy $e_j^2\le(5/6)b_j/p_{t_0}+o(1)$ by the restricted count, where $b_j$ is the root sub-budget and $p_{t_0}$ root precision. Thus $\sum_j e_j^2\le5/6+o(1)$ and $E=\sum_j e_j\le\sqrt5+o(1)$. Rank and width slack fit. Full keys cost $1.52+K_0\rho+o(1)<2.30$ when $E\le1.52$.

For $1.52<E\le2.175$ choose C with largest root width b, giving $E/3\le b\le1.291$ and $a=E-b\le1.45$. Prepare U,C on their root choices below $1.45+.779=2.229$. The combination costs $\Phi(E-b,P,b)$, with exterior output width $P<.779$. Convexity in b and increasing axes reduce to $E=2.175$, $b=E/3,1.291$: shapes $(1.45,.779,.725),(.884,.779,1.291)$ have exponents below $2.302$.

For the third schedule write $b_i$ for the root widths of the three pairs and $P_i=S-x_i$ for their output widths, all in the same normalized units. Choose C minimizing $P_i-\frac25(b_i-E/3)$ by rational comparison. Averaging gives $P\le(2/3)S+.4(b-E/3)$. Equal angles give $\Phi(x)\ge(3/4)S$, so $(2/3)S<.692$. Put $h=b-E/3$. The root norm gives $|h|\le \Delta(E):=\sqrt{2(5-E^2)}/3$: center the indicator of two vertices by subtracting $1/3$ and apply Cauchy--Schwarz to the centered root width vector.

The exponent $\Phi(2E/3-h,.692+.4h,E/3+h)$ is convex in h and increases with E. In each interval take upper E and signed radii (upper-rounded at lower E).

For successive endpoints $2.175,2.185,2.195,2.205,2.215,2.225,2.235,2.236068$, radii are $.244666,.223992,.201095,.175104,.144357,.104749,.032575$. Exponents are below $2.305269$.

Pair keys have width $E/3+\Delta(E)\le2.175/3+\Delta(2.175)<.970$ by decrease. Expanding missing labels costs below $.970+.779$. Form $U(r_A,b',r_B,c')$ by multiplying $A(r_A,a',b')$ and $B(r_B,a',c')$ along triangle string $a'$; $r_A,r_B$ are restricted key pairs. Outer widths $Y=x_2+e_A,Z=x_3+e_B$ sum to $\le2E/3+.692+.6\Delta(E)<2.29$ by decrease. Inner $x=x_1<.667$ by its four edge widths, while $x_i+x_j<.779$ by terminal rank. Hence
$$
 0\le x\le.667,\quad 0\le Y,Z\le1.637,\quad Y+Z\le2.29,\quad x+Y,x+Z\le1.749.
$$

Put $m=\min(1.637,1.749-x)$. For $2m\ge2.29$ monotonicity and convexity on $Y+Z=2.29$ give $(x,m,2.29-m)$; otherwise use $(x,m,m)$. Convexity on pieces split at $.112,.604$ and monotonicity on the first piece reduce to $(.112,1.637,.653),(.604,1.145,1.145),(.667,1.082,1.082)$, with $\Phi<2.292$.
Contract U and C over their exterior tuple. Rerank by full keys and sum the disjoint budget splits before interpolation. Padded indices are zero. Stream costs are polynomial multiples of their areas. With rank slack the exponent is below $2.307$.

### 4.6. Total clock

For a call with M edges put $R=M/\sqrt{u_d}$. Child key width is $(\sqrt{5\Xi}+o(1))R$ and local assembly width $(K_0\sqrt\Xi+o(1))R$. Each child keeps $u_d$ and at most $\rho=.333333335$ of M. Thus an ordinary scalar call has structural exponent at most $(B_0\sqrt\Xi+o(1))R+H$, $B_0=\sqrt5/(1-\rho)>K_0$, by the ancestor geometric series plus local assembly or leaf enumeration. Across $O(\log\lambda)$ levels the polynomial centers, samples, budgets, arithmetic, coefficient arrays and scans contribute $O(\lambda(\log\lambda)^2+\log(q_*+1)\log\lambda)=o(s/\sqrt\lambda)$ uniformly. Gates and TM2 simulation are subleading.

Here $X=(6+o(1))s/\sqrt{\epsilon_*\lambda}$ bounds $R_0$, and $R_1\le\rho X$. The root clock is $(K_1\sqrt\Xi+o(1))X$, by the root ranges. The paired schedule still gives joint coefficient below 2.307; grandchildren with restricted root indices fit $(\sqrt{5/6}+\rho B_0)\sqrt\Xi X+o(X)<2.04\sqrt\Xi X+o(X)$. A first child below H edges costs $\sqrt{5\Xi}X+H+o(X)$. The root dominates; $6K_1\sqrt{\Xi/\epsilon_*}=\kappa_1$. Queries and replacing $\lambda$ by $L(n)$ add lower-order terms.

### 4.7. Rational shape rank

Use [Strassen's spectrum theorem](https://doi.org/10.1515/crll.1988.384.102) over $\mathbb C$: asymptotic rank is the maximum over additive, multiplicative, restriction-monotone characters $\phi$. Degenerations also are monotone: interpolate the Nth tensor power using $O(N)$ evaluations after clearing Laurent powers and take Nth roots. The length-k dot product $B_i(k)$ with scalar leg i has character $k^{p_i}$, $0\le p_i\le1$, by sandwiching powers of k between powers of two. Matrix multiplication is a product of three such tensors, one per index.

Following [Uznański](https://arxiv.org/html/2610.10494v2#S5). For sectors $T_h$ disjoint on legs other than i and $p_i>0$, $\phi(T)^{1/p_i}\ge\sum_h\phi(T_h)^{1/p_i}$. To separate m sectors, sum $2m$ copies indexed by $\ell$ with variable substitutions
$$
 x_a\mapsto\sum_g\zeta^{\ell g}X_{ag},\quad
 y_{hb}\mapsto\sum_u\zeta^{\ell(u-h)}Y_{hbu},\quad
 z_{hc}\mapsto(2m)^{-1}\sum_v\zeta^{-\ell v}Z_{hcv},
$$
Use $g,u,v\in[1,m]$ and $\zeta$ of order $2m$. This retains $g+u=h+v$. Scale by powers $g^2,2hu-h^2,-2hv$ respectively. The power $(g-h)^2$ retains $g=h,u=v$, yielding $\bigoplus_h T_h\otimes B_i(m)$. In $T^{\otimes N}$ keep a fixed type $(n_h)$ on its unshared legs. Separation with $m'=\binom{N}{(n_h)}$ gives $2\phi(T)^N\ge(m')^{p_i}\prod_h\phi(T_h)^{n_h}$. Raise to $1/p_i$, sum multinomially and take Nth roots.

Write $C_{ij}(r,s)$ for polynomial convolution on input legs i,j with lengths r,s. Evaluation and flattening give rank $r+s-1$. Let $f_{ij}=\phi(C_{ij})$. For two length-s inputs $a,b$, put $p=a+tb$, $h=b-p_st^{s-1}$ with $p_s=[t^s]p$. Their lengths are $s+1,s-1$. For a common length-r multiplier f the analogous change on the outputs gives $fp$ and $fh+p_st^{s-1}(f-f_{r-1}t^{r-1})$. Scaling h inversely and its output directly leaves convolutions of lengths $s+1,s-1$ in matched sectors. Their source is $C_{ij}(r,s)\otimes B_i(2)$, so $f_{ij}^{1/p_i}$ is discretely concave in s.

In $C_{ij}(r,3s+r-1)$ split the long input at s and $2s+r-1$, the output at $s+r-1$ and $2s+r-1$. Scale the middle input directly and output inversely to keep matching sectors. Outer sectors are $C_{ij}(r,s)$; middle indices $(r-1-u,s+u+v,s+r-1+v)$ give $C_{ik}(r,s)$ for the remaining leg k. Thus
$$
 f_{ij}(r,3s+r-1)^{1/p_i}\ge 2 f_{ij}(r,s)^{1/p_i}+f_{ik}(r,s)^{1/p_i}.
$$
Replication gives $f_{ij}(mr,ms)\ge m f_{ij}(r,s)$: expand length-m blocks in powers of $t^m-1$, give blocks of indices a,b,c weights $-a,-b,c$, retain output $c<r+s-1$, and take the limit of zero total weight. Only remainders with $a+b=c$ survive. Evaluate the remainders at the m roots of $t^m-1$ to separate the copies. Restriction from equal lengths then gives $f_{ij}\ge\min(r,s)$.

For rational lengths set $g(r,s)=\sup_q f(qr,qs)/q$ over integral arguments. Replication aligns approximations at common multiples, so concavity and tripling transfer (long length $3s+r$). Extend by monotone homogeneous bracketing at factors $1\pm\delta$. The concave nondecreasing $P_{ij}(t)=g_{ij}(1,t)^{1/p_i}$ satisfy $P_{ij}(3t+1)\ge2P_{ij}(t)+P_{ik}(t)$. Divide by t for common limiting slope L. Iterate the sum bound to get $P_{ij}(t)+P_{ik}(t)\le L(2t+1)$, $L>0$. Secants give nonnegative increasing offsets above Lt, hence $Lt\le P_{ij}(t)\le L(t+c_{ij})$, $c_{ij}\ge0$, $c_{ij}+c_{ik}\le1$.

For all $p_i>0$ differentiate $g_{ij}(r,s)=rP_{ij}(s/r)^{p_i}=sP_{ji}(r/s)^{p_j}$ where both profiles are differentiable. Euler's identity and the secant lower bounds give $1\ge p_is/(s+c_{ij}r)+p_jr/(r+c_{ji}s)$, extending by continuity. Nonnegativity of the resulting quadratic in $r/s$ implies
$$
 \sqrt{c_{ij}c_{ji}}\ge(\sqrt{p_ip_j}-\sqrt{(1-p_i)(1-p_j)})_+.
$$
The coefficients are $c_{ij}(1-p_j),1+c_{ij}c_{ji}-p_i-p_j,c_{ji}(1-p_i)$ and the middle one is at least minus twice the geometric mean of the outer two. For $\theta_i=\arccos\sqrt{p_i}$, if their sum S is below $\pi/2$, all $p_i>0$ and this bound is at least $\cos(\theta_i+\theta_j)$. For $x_i=\cos\theta_i$, product-to-sum gives $\sum_{j\ne i}\cos(\theta_i+\theta_j)x_j=x_i+\cos S\cos(\theta_j-\theta_k)>x_i$ with j,k the other indices. Contradiction: $2\sum_{i<j}\sqrt{c_{ij}c_{ji}}x_ix_j\le\sum_i x_i^2$ by the offset row sums and AM--GM. Hence $S\ge\pi/2$.

Reduce the angle sum to $\pi/2$. Planar unit vectors with turns $\pi-2\theta_i$ have pairwise inner products $-\cos(2\theta_i)$ opposite i. Square their sum with lengths $\sqrt{a_ja_k/a_i}$ bounds $2\sum a_i\cos(2\theta_i)$ by $ab/c+ac/b+bc/a$. Objective at most $(a+b+c)/2+(ab/c+ac/b+bc/a)/4$. For sorted axes with $0\le c\le ab/(a+b)$, increase c to the threshold to get $a+b$ (b zero is immediate). Otherwise reciprocal sides form a triangle giving equality.

Nullstellensatz gives a solution over a number field K. Tensor-power over K before descending. Rational coordinates replace each K rank term by at most $[K:\mathbb Q]^2$ rational terms. Taking roots removes this fixed factor.

## 5. Strict comparison

Accepted Level 3 24fc4739-7b64-40d2-869f-b251f6e412b5 gives $2^{O(n/L^{\gamma_3})}$, $\gamma_3=\log_2(12/11)/2<1/2$. Every new f is eventually $\le2^{n/(2L^{\gamma_3})}$, hence in that class and little-o of its witness $2^{n/L^{\gamma_3}}$.
