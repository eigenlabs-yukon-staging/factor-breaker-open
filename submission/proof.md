# Deterministic factoring with analytic partition estimates

For n the input bit length let $L(n)=\log_2(n+2)$, $\delta=2\cdot10^{-8}$, and
$$
 \kappa_1=\frac{\pi_{\rm c}}{2\ln2}\sqrt{30\log_2 6}\,(3/5-\delta).
$$
One uniform deterministic finite-alphabet Mathlib TM2 computes Nat.minFac on canonical binary input and output in time $2^{(\kappa_1+o(1))n/\sqrt{L(n)}}$, returning 2 and 1 at zero and one. The class permits each eventual bound with a vanishing additive coefficient.

## 1. Divisor-prefix queries

For $N\ge2$, query exact first-factor lengths $2,\ldots,\lceil n/2\rceil$, then build the least first factor of the first successful length by high-bit prefix tests. If none succeeds, return N. Each query counts pairs $xy=N$ with the specified x length k and prefix and with y of at most $n-k+1$ bits, a bound implied by $x\ge2^{k-1}$. A composite has a factor at most $\sqrt N$. There are at most 2n queries.

For integers $1\le v<2^n$, the divisor count is at most $2^{3n/\log_2 n}$ eventually: primes $\le\sqrt n$ contribute at most $\sqrt n\log_2(n+1)$ to its logarithm, and higher primes have sum of exponents at most $2n/\log_2 n$. For any nonempty query choose a valid first factor $x_0$. Among the moduli $q_*=1,\ldots,Q_*=2^{8\lceil n/\lfloor\log_2 n\rfloor\rceil}$ some modulus divides no other candidate difference $x-x_0$, since the union of their divisor sets has size at most $2^{6n/\log_2 n}$. Its bucket is odd. Compute all bucket parities over $\mathcal A=\mathbb F_2[Z]/(Z^{q_*}-1)$. A nonzero result certifies existence. There are $2^{O(n/\log n)}$.

## 2. A fused multiplication network

Take $\lambda=\lceil\log_2 n\rceil$ and the largest $m$ with $3^{2m}\lambda^{16}\le n$, and let $f_0=2m$, $J=3^{f_0}-1$, $a=3^m-1$, $b=3^m+1$. Thus $J=ab=\Theta(n/\lambda^{16})$ and $a,b=\Theta(\sqrt n/\lambda^8)$. Use trial division for the finitely many lengths with $m<1$. Set $w_0=\lceil(n+1)/(J-1)\rceil$, $B=2^{w_0}$. The operand digit counts $\lceil k/w_0\rceil$ and $\lceil(n-k+1)/w_0\rceil$ sum to at most J. Check padding, operand bounds and prefix locally.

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

Let $b'$ be the number of representative residues. All orbits divide $2m$ since $3^m\equiv-1\pmod b$. A shorter orbit of length d divides $2m$ and has $d=m$ or $d\le2m/3$. Fixed residues for $d=m$ number $\gcd(b,3^m-1)=2$, and for other d at most $3^d-1$. Thus at most $O(m3^{2m/3})$ residues have short orbits, giving $b'=(1+o(1))b/f_0$. Each gate pair uses $3m_0$ bits, so the root has $3m_0ab'=(6+o(1))n$ edges because $w_0J=(1+o(1))n$, $\log_2 P=2w_0+O(\log n)$ and $J\log n=o(n)$. Root degrees and local free digit bits are $O(\sqrt n\,\lambda^{10})$, allowing $2^{O(\sqrt n\,\lambda^{10})}\operatorname{poly}(n,q_*)$ entry time. The count ring is separate.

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
where the p_i come from its d ancestors. The root extends its parity ring to k. The fresh $\pi$ gives $F=k(\pi)$ and the child truncation $\mathcal O_{p_t}=\mathcal R[\pi]/(\pi^{p_t})$. Reduction modulo the fresh variable returns the original contraction, so each level starts with precision one in its own variable. Scalar inverses remain valid by scalar extension despite zero divisors in the truncated ring. Distinct constants in k give unit interpolation differences. Dense coefficient dimension is $q_* s^{O(\log\lambda)}$ at depth $O(\log\lambda)$; polynomial-length rational and direct truncated arithmetic cost $q_*^{O(1)}s^{O(\log\lambda)}$ per operation. Multiply isolated vertices separately.

Write M for the edge count. At $M\le H$ sum the $2^M$ edge assignments. Otherwise $r=6$, $u_d$ is the largest $u\ge0$ with $6^{2u}\lambda^{200}\le s$, and
$$
 \epsilon_*=(2\log_2 6)^{-1},\quad
 \tau=16\lceil\log_2(\lambda+2)\rceil,\quad a=u_d+\tau,\quad B=2^a,\quad Q=6^{2u_d}.
$$
Thus $u_d=\epsilon_*\lambda-O(\log\lambda)$, $T=\sqrt Q=\Theta(\sqrt s/\lambda^{100})$, $B<s^{.194}$ and $2^\tau Q=o(H)$. Depth is $O(\log\lambda)$ by the reduction below. Finitely many small inputs use trial division.

### 4.2. One-sided labeling and port packing

There are T words of length $u_d$. At the root assign both vertex sides evenly over the words. For word counts $A_\xi,U_\eta$ the load is $N_{\xi,\eta}=3m_0 A_\xi U_\eta$. Its relative error from $M/Q$ is $O(\lambda^{-91})$, since T divided by the two transform sizes $a,b'$ is $O(\lambda^{-92})$ and $O(\lambda^{-91})$, respectively. At a descendant packet degree is at most $2B$, maximum old degree $\Delta_{\rm old}=O(\sqrt{s}\lambda^{10}+B)$, and old-to-packet multiplicity at most $m_*=2^\tau$ because the old word fixes orientation.

Pad sorted old degrees by zeros and batch them in sets of T. Assign a permutation of the words in each batch. The spread in final word loads is at most $\Delta_{\rm old}$ by telescoping the batch ranges. For fixed word $\xi$ and packet w its multiplicity $v_{\xi,w}$ under independent permutations is a sum of independent variables $0\le Y\le m_*$ with total mean $\deg(w)/T<1$. Put $a_*=1+1/m_*,\,J_*=32m_*\lambda$. Convex chord bounds give $\mathbb E a_*^Y\le1+2\mathbb E Y/m_*$, so $\mathbb E a_*^{v_{\xi,w}-J_*}\le e^{2-16\lambda}$. The sum over words and packets is below one. Assign each vertex the unused word minimizing this exact conditional sum, whose terms are products of batch averages. Thus $v_{\xi,w}<J_*$.

For packets choose independent uniform words provisionally. For any $(\xi,\eta)$, its load is a sum of independent $0\le Y\le J_*$ of total mean $\mu=m_\xi/T$, $m_\xi$ the old word load. Uniformly $\mu=(1+O(\lambda^{-89}))M/Q$ by $T\Delta_{\rm old}/M=O(\lambda^{-89})$. Set $a'=1+1/(J_*\lambda^2)$, $\vartheta=\ln a'$, $U=\lceil(1+1/\lambda)\mu\rceil$, $L'=\lfloor(1-1/\lambda)\mu\rfloor$. Taylor's bound at $\vartheta J_*\le1/2$ gives $\mathbb E e^{\pm\vartheta Y}\le1\pm\vartheta\mathbb E Y+\vartheta^2J_*\mathbb E Y$. The two-sided potential has expectation
$$
 \mathbb E[(a')^{N_{\xi,\eta}-U}+(a')^{L'-N_{\xi,\eta}}]\le2e^{-\vartheta\mu/(2\lambda)}.
$$
Its sum over $Q=O(s)$ is below one since $\mu=\Omega(\lambda^{199})$, $J_*=O(\lambda^{17})$. Fix packet words by conditional expectation. Independent averages factor exactly throughout both choices; integer powers of rational bases and all loops have polynomial bit cost. All loads lie uniformly within relative $O(1/\lambda)$ of $M/Q$.

Group ordered labels by unordered coordinate pairs. Let K be the span of $\pi^j$ at equal-label coordinates $j<u_d$; each class has $k_C=2^{u_d}/|K|$ orientations. Pad each orientation to the class maximum rounded up to a multiple of $2^\tau$, denoting padded loads $P(\gamma)$. A packet takes a $2^\tau$ chunk from each orientation, with capacity $B_C=B/|K|$. Its slot bits omit K, and differing coordinates use bit orientation with opposite row and column conventions. Padding and the rounding $O(2^\tau Q)$ give
$$
 \sum_\gamma P(\gamma)=(1+O(1/\lambda))M,\qquad
 \sum_\gamma|P(\gamma)-M/Q|=O(M/\lambda).
$$
These are also the total capacity and load deviation bounds. Every coordinate, symbol and side has at most $M/r+O(M/\lambda)$ ports. A child keeps one group's old vertices and makes new packet vertices of degree at most $2B$, with no increase in old degree. Its edges number at most $2M/r+O(M/\lambda)<.333333335M$ eventually. The same bounds apply at all depths with $M>H$.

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

For a fixed integer log shape h with nonnegative components, Section 4.7 supplies rational bilinear certificates on axes $m^{h_i}$ with rank below $m^{\Phi(h)+\eta}$ for any fixed rational $\eta>0$. Search by enumerating dense arrays and testing the coefficient identities for matrix multiplication and the rank inequality exactly. Each reference search finishes, and the uniform budget below accounts for all searches performed on the input. Each evaluation multiplies input linear forms and applies output linear forms; clearing all three arrays by a common denominator E gives a block formula scaled by $E^3$. Lift to the integer polynomial ring modulo the monic lift $\widehat f$, $Z^{q_*}-1$, and the same powers of every formal variable. At depth j divide the returned coordinates exactly by $E^{3j}$ and reduce modulo two. Coefficient lengths are polynomial in the ring dimension and s: fixed linear combinations multiply magnitudes by a constant per level and the monic reduction of one leaf product has polynomial bit cost.

Use sequential scans of tagged blocks in recursive index order on a fixed number of tapes. Align the parent streams to form one child at a time and combine its output before preparing the next child. The input/output area at each node is at most the corresponding power of R by flattening, so the recursion costs $q_*^{O(1)}s^{O(\log\lambda)}R^j$ including scans. To tile a product with axes A,B,C using a fixed positive log shape h, use the smallest power S of m at least $\min(A^{1/h_1},B^{1/h_2},C^{1/h_3})$. Pad incomplete tiles with zeros. The $O(ABC/S^{\sum h_i})$ triples of blocks give exponent $x+y+z-(\sum h_i-\Phi(h)-\eta)\min(x/h_1,y/h_2,z/h_3)$ for log dimensions x,y,z. Implement each tile's requests by emitting entries tagged by source, sorting and merging with the operand streams, then sorting by tile and local index. After each local product emit destination tags and sort and sum by destination. The input and output areas required by the streams are bounded by the work, including logarithmically many sequential sorting passes.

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

Use rational rank certificates from Section 4.7. A fixed search program processes stages $j=1,2,\ldots$ in order. At stage j it uses integer $K_j=2^{j+4}$, and for each of its finitely many integer shapes $h=(h_1,h_2,h_3)$, $0\le h_i\le K_j$, $\max h_i=K_j$, enumerates base lengths $m^{h_i}$ and rational dense bilinear decompositions until it finds one with rank below $m^{\Phi(h)+1}$. Also do this for the fixed integer reference shapes of the listed pair tilings, with rank below $m^{\Phi(h)+1/j}$. Check the coefficient identities exactly and check the rational rank comparisons by integer powers. Every stage finishes by Section 4.7, so no nonuniform rank choice enters the algorithm.

On input length s, run this search from its start for $b(s)=\lfloor\log_2(\lambda+2)\rfloor$ elementary tape steps, including copying the completed stage certificates to a separate segment. Use the last completed stage $j(s)$; for lengths before the first completed stage use trial division. Each fixed stage eventually completes within this budget, so $j(s)\to\infty$. The bit length of all usable certificate data is at most b. In particular $K_j,m,R\le 2^{O(b)}$; denominators and coefficient bit lengths after clearing are at most $O(b^2)$. These bounds also cover the cost of parsing and copying them for each multiplication.

For a product with largest log dimension $A>0$, round each $K_j x_i/A$ upward and use the corresponding grid shape, with scalar multiplication if $A=0$. Pad to the least power $\ell$ for which $m^{K_j\ell}\ge2^A$. Since $\Phi$ is homogeneous, monotone and 1-Lipschitz in the three-axis $\ell_1$ norm, its exponent is at most
$$
 \Phi(x_1,x_2,x_3)+10A/K_j+O(K_j\log_2 m).
$$
For a fixed pair shape use its tiling bound with saving discounted by at most $1/j$, which adds at most $W/j+O(b+\lambda^{O(1)})$ to the exponent. Here W is the unscaled total width of the matching instance. All padding logarithms are $\lambda^{O(1)}$ uniformly. Formation or combination of one level adds $O(b^2)$ to coefficient bit lengths, from sums of at most b rational terms cleared to integers. The single leaf product multiplies polynomial-length integer arrays. Ancestor inputs have only $O(\log\lambda)$ packet layers, each with this same uniform cost. There are at most $O(A+1)$ such levels. The tape scan and integer lifting arguments above therefore multiply the actual rank cost by $q_*^{O(1)}s^{O(\log\lambda)}$, uniformly in the chosen stage. Thus each width-based rank use charges $o(1)$ times its total width and a polylogarithmic additive exponent.

### Selecting a matching by counting exceptional partitions

The terminal bound uses $a=3/4$. Square tiling gives $F_L=aS+(3/4)\max_i Y_i$, where $Y_i=S/3-x_i$ is the centered exterior sum at pair i. A second bound is $F_Q=aS+2D_X^2/S$, using zero at S=0. To prove it, write $p_i=\cos^2\theta_i$, $\sum\theta_i=\pi/2$, and $d_i=1-p_i$. Then $h=\sum d_i$ satisfies $h+2\sqrt{d_1d_2d_3}=1$ by the cosine identity for the complementary triangle angles. Hence $3/4\le h\le1$ by AM--GM. We claim $\sum d_i^2\le h^2/3+8h/3-2$. At $h=1$ use $\sum d_i^2\le1$ and at $h=3/4$ equality of the d's. Otherwise maximizing squared sum at the fixed sum and product has two equal d's: all are positive and the two constraint gradients are independent except when all equal. The multiplier equations $2d_i=\lambda_0+\mu_0/d_i$ give at most two distinct values. Write the single value as $v^2$, $0\le v\le1$, and the repeated one as $(1-v)/2$ by the sum/product relation. The claimed difference times six is $(1-v)(v-1/2)^2(4v+12)\ge0$. Thus with $\bar p=(\sum p_i)/3$ one has $\sum(p_i-\bar p)^2\le8(3/4-\bar p)$. Completing squares gives
$$
 \sum p_i x_i\le S\bar p+2D_X^2/S+(S/8)\sum(p_i-\bar p)^2\le(3/4)S+2D_X^2/S.
$$
When all widths vanish, use the direct scalar product. Otherwise normalize $\|w\|_2=1$, put $t=\sum_e w_e/\sqrt{15}$ and $z=\sqrt{1-t^2}$. In the matching estimate below all width forms, including W, S, $x_i$, and $I_i$, are evaluated on $w/\sqrt{15}$. In particular $W=t$. Degree and residual squared norms are $z^2p,z^2q$ with $q=1-p$. Incidence satisfies $UU^{\mathsf T}=4I+\mathbf1\mathbf1^{\mathsf T}$; the centered adjacency eigenvalues are 2 and $-2$ in dimensions five and nine. A form with projection norms squared D,R has variance $z^2(Dp/5+Rq/9)/15$ under uniform relabeling: the covariance is invariant on equal, adjacent and disjoint edges, and its traces on the two subspaces are D,R. D is the sum of squares of centered vertex sums divided by four. R subtracts that and the constant projection from the squared coefficient norm. The centered S indicator is residual of squared norm $12/5$. A difference of two cross widths has projection norms squared $4,4$ (eight supported coefficients and centered vertex sums $+2$ on two, $-2$ on two). Thus $\mathbb E D_X^2=z^2V_X/15$, $V_X=(4/5)p+(4/9)q$, by the pair differences identity for three values.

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

For row E the support of averages over several exceptional pairs yields a sharper union bound. Write $j$ for the size of a set of distinct exceptional edges and $s_2=\sum_v d_v^2$ for its squared degree sum. Centering the coefficients $d_v/j$ on vertices gives a squared degree projection $D=(s_2/j^2-2/3)/4$ for the average of its edge indicators. The residual square is $R=1/j-1/15-D$. The E form is the sum of the two vertex degrees plus $(\alpha-2)$ times the internal edge. Thus its centered degree coefficient is $dU_i$ and its residual coefficient is $r$ times that residual edge indicator. The support for a j-edge mean is
$$
 (4c/5+k)t+z\left(\sqrt{d^2D/15}\sqrt p+\sqrt{r^2R/15}\sqrt q\right).
$$
If it is at most K the set cannot be entirely exceptional. Check even $s_2$ from $2j$ to $j(j+1)$ with $D,R\ge0$, which covers every set since each edge pair meets at most once. There are $P_j=(j(j+1)-s_2)/2$ disjoint edge pairs. Among the matchings, the union of the exceptional edges has size at most $U_j=\min(15,3j-P_j+\lfloor P_j/3\rfloor)$. Indeed each edge occurs in three matchings, each disjoint pair in one, and each full matching triple accounts for three distinct disjoint pairs. There are no fourfold intersections. To certify E count e, bound the number of exceptional edges by $r_0\le5$, using Cantelli on the 15 pairs or ruling out every set of size $r_0+1\le5$ by support. For each $1\le j\le r_0$ rule out every allowed signature with $U_j>e$. The direct pair bounds remain available.

For $F_Q$, set $Q(s)=(K-as)s/2$. If $s_0-D_S\le S\le s_0+D_S$ and $S>0$, a violation implies $D_X^2>Q(S)$. The minimum of Q over $[\max(0,s_0-D_S),s_0+D_S]$ is at an endpoint. If it is positive, a bound on the violation probability is $v_X$ divided by that minimum. For a second bound let $A$ be the matchings violating $F_Q$ and write $u=\Pr(A)$, $\gamma=|as_0-K/2|$. For $0<u<1$ put $m=|\mathbb E[\sigma{\bf1}_A]|$. Centering the indicator gives $m\le\sqrt{v_Su(1-u)}$. Cauchy--Schwarz on the complementary event gives $\mathbb E[\sigma^2{\bf1}_A]\le v_S-m^2/(1-u)$. Summing the expanded cutoff inequality over A yields the necessary strict bound
$$
 uQ(s_0)<v_X+\max_{0\le m\le\sqrt{v_Su(1-u)}}
\{(a/2)(v_S-m^2/(1-u))+\gamma m\}.
$$
At the endpoint $m^2=v_Su(1-u)$, so $v_S-m^2/(1-u)=(1-u)v_S$. The maximum is $(a/2)(1-u)v_S+\gamma\sqrt{v_Su(1-u)}$ if $\gamma^2(1-u)\ge a^2v_Su$, and $(a/2)v_S+\gamma^2(1-u)/(2a)$ otherwise. At $u=1$ take $(a/2)v_S$. The maximum divided by u, plus $v_X/u$, is decreasing on both branches and continuous at their junction. Therefore testing this necessary inequality at $u=j/15$ bounds the number by $j-1$ when the test fails. Bound $v_X,v_S,\gamma$ upward and $Q(s_0)$ downward, since the maximum expression before division is monotone in the three positive arguments. The radical in the first branch can be tested exactly by squaring the nonnegative remaining difference after subtracting $v_X+(a/2)(1-u)v_S$. Take the smaller of this count and the endpoint test count.

For $F_L$, use the same pair variance argument with $c=a,k=0,d=3/2,r=-3/2,\tau=0$. The linear cost itself depends on the whole matching. Use the bound zero from support, the joint Markov bound, and three times Cantelli before flooring the number of matchings. These give the two formulas with variance $a^2v_S+3v_X/16$ and joint numerator $(a\sqrt{v_S}+(3/4)\sqrt{2v_X/3})^2$. With $h=1$ the E cost equals $E_i=S-x_i$, an output area bounded by the sum of the two largest triangle axes. The formula for $\Phi$ gives $\max_i E_i\le\Phi(x)\le\min(F_L,F_Q)$. The E test can therefore be omitted for this h. Otherwise combine the lesser terminal failure count with the E and H counts.

The table covers $[K,.95]\times[0,1]$. Otherwise use the explicit rectangles below. A row $i,I,j,J,H,T_0,v,e,h,g$ maps to endpoints $t=K+(.95-K)i/256$, $T=K+(.95-K)I/256$, $p=j/32$, $P=J/32$, with tiling $1+H/100$. The symbol $T_0$ selects the quadratic Q or linear L test. The next three integers sum to at most 14 exceptions. The last is the verification margin. Disjoint interiors and total grid area $256\cdot32$ give coverage.

To verify a box, enclose square roots at precision $10^{-9}$ outward, adding $10^{-9}$ to the floored positive radical for the upper root. Bound $z^2$ above at the lower t endpoint and maximize linear combinations of p and q at interval endpoints. Enclose $s_0$ by $[4t/5,4T/5]$ and W by $[t,T]$. For a residual support of the form $A\sqrt p+B\sqrt{1-p}$, round A and B upward, clamp $A^2/(A^2+B^2)$ to the p interval and evaluate there with upward roots. Write D for this last radial support. For comparing a complete linear cost to K, set $\ell=4c/5+k$ and maximize $\ell v+D\sqrt{1-v^2}$ for $v\in[t,T]$. Its stationary point is $\ell/\sqrt{\ell^2+D^2}$. If this lies inside the interval use the upper root $\sqrt{\ell^2+D^2}$; otherwise use the nearer endpoint, with the root rounded upward. The comparisons to the endpoints can use squares. If this upper cost is at most K, the exception count is zero. This rule also applies to $F_L$ with $c=a,k=0,d=3/2,r=-3/2,\tau=0$.

In the quadratic counts minimize Q and maximize the absolute drift at the stated interval endpoints as before. At $u=1$, throughout a box $[t,T]$ with $T\le.95$, the ratio
$$\frac{(4/75)(1+T)}{(aM^2/2)t-(M/2)\delta/(1-T)}$$
bounds $(v_X+(a/2)v_S)/Q(s_0)$ by factoring $1-t'$ at any point $t'\in[t,T]$. A ratio at most one supplies terminal count 14. For the other tests use a lower cutoff rounded outwards, and default to count 15 if it is nonpositive. Divide support bounds by K and probability bounds by $(k+1)$ over the ensemble size to exclude k+1 violations. For pairs count them before taking their matching union. For $F_Q$ use $u=(v+1)/15$. Its support-cutoff Markov ratio is $v_X/(u\inf Q(S))$. The expanded first-branch ratio is $\gamma^2 v_Su(1-u)/G^2$ with $G=u\inf Q(s_0)-v_X-(a/2)(1-u)v_S\ge0$. If both are zero the strict necessary inequality fails. The second branch divides its upper right side by $u\inf Q(s_0)$. At $u=1$ also use the displayed box ratio. For the E set test take the maximum of its cardinality-test ratio and the support ratios for the forbidden signatures. Take the least applicable ratio for each count, zero for absorbed E. Skip nonpositive denominators except the explicit zero case. Because violations are strict, ratios at most one certify the counts. The tabulated g is $10^5$ minus the upper integer ceiling of $10^5$ times the largest of the three count-test ratios.

```text
0 32 16 32 54 L 7 6 0 72
0 256 0 16 0 Q 14 0 0 1343
32 64 16 32 58 L 8 6 0 1
64 80 16 24 25 L 8 6 0 600
64 80 24 32 60 L 8 6 0 86
80 88 16 24 25 Q 8 6 0 550
80 96 24 32 58 L 8 6 0 11
88 96 16 24 25 Q 8 6 0 523
96 104 16 24 25 Q 8 6 0 520
96 104 24 32 56 L 8 6 0 16
104 112 16 24 25 Q 8 6 0 522
104 112 24 28 40 Q 8 6 0 12
104 112 28 32 56 Q 8 6 0 108
112 120 16 24 25 Q 8 6 0 548
112 120 24 28 40 Q 8 6 0 94
112 120 28 32 52 Q 8 6 0 0
120 128 20 24 25 Q 8 6 0 602
120 128 24 28 38 Q 8 6 0 31
120 128 28 32 50 Q 8 6 0 23
120 136 16 20 10 Q 8 6 0 717
128 136 20 24 20 Q 8 6 0 28
128 136 24 28 38 Q 8 6 0 171
128 136 28 32 48 Q 8 6 0 68
136 144 16 20 10 Q 8 6 0 782
136 144 20 24 20 Q 8 6 0 138
136 144 24 28 36 Q 8 6 0 159
136 144 28 32 46 Q 8 6 0 137
144 152 16 20 10 Q 8 6 0 862
144 152 20 24 20 Q 8 6 0 282
144 152 24 28 33 Q 8 6 0 70
144 152 28 32 42 Q 8 6 0 82
152 156 24 28 33 Q 8 6 0 310
152 160 16 20 5 Q 8 6 0 6
152 160 20 24 20 Q 8 6 0 462
152 160 28 32 38 Q 8 6 0 32
156 160 24 28 30 Q 8 6 0 128
160 164 20 24 20 Q 8 6 0 681
160 164 24 28 30 Q 8 6 0 272
160 168 16 20 5 Q 8 6 0 153
160 168 28 32 36 Q 8 6 0 167
164 168 20 24 15 Q 8 6 0 53
164 168 24 28 30 Q 8 6 0 427
168 172 16 20 5 Q 8 6 0 341
168 172 20 24 15 Q 8 6 0 186
168 172 24 28 25 Q 8 6 0 13
168 172 28 32 33 Q 8 6 0 240
172 176 16 20 5 Q 8 6 0 452
172 176 20 24 15 Q 8 6 0 331
172 176 24 28 25 Q 8 6 0 188
172 176 28 32 30 Q 8 6 0 135
176 180 16 20 5 Q 8 6 0 573
176 180 20 24 15 Q 8 6 0 488
176 180 24 28 25 Q 8 6 0 376
176 180 28 32 30 Q 8 6 0 336
180 184 16 20 5 Q 8 6 0 87
180 184 20 22 10 Q 8 6 0 700
180 184 22 24 15 Q 8 6 0 658
180 184 24 28 25 Q 8 6 0 577
180 184 28 32 25 Q 8 6 0 11
184 188 18 20 5 Q 8 6 0 854
184 188 20 22 10 Q 8 6 0 816
184 188 22 24 15 Q 8 6 0 745
184 188 24 26 15 Q 8 6 0 61
184 188 26 28 20 Q 8 6 0 140
184 188 28 32 25 Q 8 6 0 235
184 192 16 18 0 Q 9 0 0 792
188 192 18 20 5 Q 8 6 0 813
188 192 20 22 5 Q 8 6 0 73
188 192 22 24 10 Q 8 6 0 186
188 192 24 26 15 Q 8 6 0 271
188 192 26 28 20 Q 8 6 0 366
188 192 28 32 25 Q 8 6 0 474
192 196 20 22 5 Q 8 6 0 264
192 196 22 24 10 Q 8 6 0 395
192 196 24 26 15 Q 8 6 0 497
192 196 26 28 20 Q 8 6 0 607
192 196 28 32 20 Q 8 6 0 119
192 224 16 20 0 Q 11 0 0 80
196 198 20 22 5 Q 8 6 0 471
196 198 22 24 10 Q 8 6 0 620
196 200 24 26 15 Q 8 6 0 682
196 200 26 28 15 Q 8 6 0 135
196 200 28 32 20 Q 8 6 0 385
198 200 20 22 5 Q 8 6 0 580
198 200 22 24 10 Q 8 6 0 658
200 202 20 22 5 Q 8 6 0 693
200 202 22 24 10 Q 8 6 0 634
200 202 24 26 10 Q 8 6 0 160
200 204 26 28 15 Q 8 6 0 405
200 204 28 32 20 Q 8 6 0 669
202 204 20 22 5 Q 8 6 0 811
202 204 22 24 5 Q 8 6 0 31
202 204 24 26 10 Q 8 6 0 294
204 206 21 22 5 Q 8 6 0 933
204 206 22 24 5 Q 8 6 0 162
204 206 24 26 10 Q 8 6 0 433
204 208 20 21 0 Q 9 0 0 253
204 208 26 28 15 Q 8 6 0 694
204 208 28 30 15 Q 8 6 0 320
204 208 30 32 15 Q 8 6 0 282
206 208 21 22 5 Q 8 6 0 1060
206 208 22 24 5 Q 8 6 0 296
206 208 24 26 10 Q 8 6 0 577
208 210 22 23 5 Q 8 6 0 801
208 210 23 24 5 Q 8 6 0 436
208 210 24 26 10 Q 8 6 0 706
208 210 26 28 10 Q 8 6 0 184
208 212 28 30 15 Q 8 6 0 636
208 216 30 32 15 Q 8 6 0 599
208 220 20 22 0 Q 10 0 0 96
210 212 22 23 5 Q 8 6 0 942
210 212 23 24 5 Q 8 6 0 581
210 212 24 26 10 Q 8 6 0 696
210 212 26 28 10 Q 8 6 0 344
212 214 23 24 5 Q 8 6 0 731
212 214 24 25 5 Q 8 6 0 400
212 214 25 26 5 Q 8 6 0 98
212 214 26 28 10 Q 8 6 0 509
212 216 28 30 10 Q 8 6 0 185
212 218 22 23 0 Q 9 0 0 2
214 216 23 24 5 Q 8 6 0 81
214 216 24 25 5 Q 8 6 0 559
214 216 25 26 5 Q 8 6 0 261
214 216 26 28 10 Q 8 6 0 680
216 217 23 24 5 Q 8 6 0 1047
216 218 24 25 5 Q 8 6 0 724
216 218 25 26 5 Q 8 6 0 429
216 218 26 28 10 Q 8 6 0 856
216 220 28 30 10 Q 8 6 0 539
216 220 30 32 10 Q 8 6 0 517
217 218 23 24 0 Q 8 0 0 52
218 219 24 25 5 Q 8 6 0 895
218 220 22 24 0 Q 9 0 0 136
218 220 25 26 5 Q 8 6 0 603
218 220 26 28 5 Q 8 6 0 121
219 220 24 25 5 Q 8 6 0 982
220 222 25 26 5 Q 8 6 0 679
220 222 26 27 5 Q 8 6 0 527
220 222 27 28 5 Q 8 6 0 307
220 222 28 30 5 Q 8 6 0 33
220 224 20 25 0 Q 9 0 0 4
220 224 30 32 5 Q 8 6 0 22
222 223 25 26 5 Q 8 6 0 970
222 224 26 27 5 Q 8 6 0 717
222 224 27 28 5 Q 8 6 0 500
222 224 28 30 5 Q 8 6 0 230
223 224 25 26 0 Q 8 0 0 10
224 226 26 27 5 Q 8 6 0 914
224 226 27 28 5 Q 8 6 0 700
224 226 28 30 5 Q 8 6 0 433
224 228 24 26 0 Q 9 0 0 106
224 228 30 32 5 Q 8 6 0 422
224 240 16 24 0 Q 11 0 0 668
226 228 26 27 0 Q 9 0 0 72
226 228 27 28 5 Q 8 6 0 907
226 228 28 30 5 Q 8 6 0 643
228 230 28 30 5 Q 8 6 0 861
228 232 24 28 0 Q 9 0 0 88
228 232 30 32 5 Q 8 6 0 850
230 232 28 30 0 Q 8 0 0 87
232 240 24 32 0 Q 10 0 0 314
240 256 16 32 0 Q 13 0 0 1327
```

At $t\le K$ enumerate; up to .95 minimize the rational maximum of the pair bounds and $\min(F_L,F_Q)$ over the listed h values and matchings. This gives ideal cost $K\sqrt{15}\|w\|_2$ up to the uniform vanishing rank slack. The other cases follow below.

### Reducing the root clock near equal widths

Use Fischer's swap identity for scalar tetrahedron contraction. [Fischer](https://arxiv.org/abs/2611.03880), [weighted graph tensors](https://arxiv.org/html/2611.37796v1#S8).

For equal edge widths w, pad dimensions with zeros to $N=q^{64d}$ for $q=256$ and least positive d with $N\ge 2^w$. Making two paired tables costs $N^{8+o(1)}$ by shape $(4,4,1)$. Keep two singletons. The four tensors form
$$
 P(X,Y,R,S)=\sum_{x,y}\operatorname{tr}(A_xB_yC_xD_y),
 \quad A_x,C_x:R\times S,\ B_y,D_y:S\times R,
$$
with $X=N^4,Y=N,R=S=N^2$, the two diagonal and alternating cyclic side dimensions. For each fixed suffix of x,y split their leading q-ary digits and write $U_{ij}=A_i B_j,V_{ij}=C_iD_j$. Expansion gives
$$
 \sum_{i,j}\operatorname{tr}(U_{ij}V_{ij})
 =\sum_{i,j}\operatorname{tr}(U_{ij}V_{ji})
 +\sum_{i<j}\operatorname{tr}((U_{ij}-U_{ji})(V_{ij}-V_{ji})).
$$
Stacking $A_i,C_j$ vertically and $B_j,D_i$ horizontally along R represents the first sum as one $P(X/q,Y/q,qR,S)$. Concatenating $[A_i,-A_j]$ with $[B_j;B_i]$ and doing the corresponding C,D concatenation gives $\binom q2$ children $P(X/q,Y/q,R,2S)$. Suffix indices are still summed. Use 7d levels. Each node's input area is at most $N^8$ since the diagonal reduction dominates its two side increases. The $O(q^{14d})$ nodes require $N^{8+7/32+o(1)}$ sequential copying and reindexing work.

At a leaf two products along S form arrays on axes XR,YR, followed by a scalar inner product. The other orientation exchanges R,S. Write $t_f=7/64$, p for the fraction of single branches, $x=t_f(1-p)$, $y=t_f-x/8$. In units $\log_2 N$ the respective shapes are $(6-x,3-x,2+x/8)$ and $(6-y,3-y,2+pt_f)$. For $c=8(6-t_f)(3-t_f)$, the $\Phi$ exponents are bounded by
$$
 f_R(p)=9-2x+((5+9/8)x)^2/c,\qquad
 f_S(p)=9-2y+(5y+9pt_f)^2/c.
$$
Indeed the correction's numerator root is $5z-z^2+v(9-2z)$ with $(z,v)=(x,x/8)$ or $(y,pt_f)$, and its denominator is at least c. Choose R for $p\le1/9$ and S otherwise.

Given k single branches in $m=7d$ levels, $p=k/m$. The probability of k successes in m trials with success probability 1/9 is at most one, so the binomial coefficient is at most $9^k(9/8)^{m-k}$. There are 32640 difference children per node. Thus the log count in units $\log_2 N$ is at most
$$
 b(p)=(t_f/8)(3.17p+15.165(1-p)).
$$
The two upper log bounds follow from $9^{100}<2^{317}$ and $36720^{1000}<2^{15165}$. The functions $f_R+b$ on $[0,1/9]$ and $f_S+b$ on $[1/9,1]$ are convex quadratics. At the common endpoint they agree. Their endpoint values at $0,1/9,1$ are, respectively,
$$
12843797979/1428377600,\quad520485771683/57849292800,\quad6314716351/714188800,
$$
all below 8.9973. The $m+1$ leaf classes and uniform rank slack give an overall clock $8.9973w+O(1)+o(w_{\max})$, including the preparations.

Put $\alpha=8.9973,\ \eta=6.5\cdot10^{-8},\ \delta=2\cdot10^{-8}$. Sort the unscaled widths in decreasing order $w_1,\ldots,w_{15}$ and set $a=w_9$. Fix the high $(w_e-a)_+$ bits of each label, then pad the remaining edge dimensions to $2^a$. With $J=\sum_e(w_e-a)_+$, there are $2^J$ slices. Each vertex has at most $2^{5a}$ local labels per slice. Emit slice requests and merge-join the group tables, then sort by slice, all in $2^{J+5a}$ times polynomial factors. Run the equal-width contraction per slice and add. Its ideal exponent is
$$
 J+\alpha a=\sum_{i=1}^8 w_i+(\alpha-8)w_9.
$$
The coefficient vector has sum $\alpha$ and squared norm $8+(\alpha-8)^2$. Cauchy--Schwarz on the centered widths gives this exponent at most
$$
 \frac{\|w\|_2}{\sqrt{15}}
 \big[\alpha t+\sqrt{15(8+(\alpha-8)^2)-\alpha^2}\sqrt{1-t^2}\big].
$$
It fits $K_1\|w\|_2$ for $t\ge1-\eta$, with $K_1=(3/5-\delta)\sqrt{15}$, since $2\eta[15(8+(\alpha-8)^2)-\alpha^2]<(9-15\delta-\alpha)^2$ and the gap is positive.

For $.95\le t\le1-\eta$ choose $h=1$. E is absorbed, and the H row is $(1/6,1/3,5/2,-1/2,1)$. Its support is at most $(7t+\sqrt{41}\sqrt{1-t^2})/15$, decreasing here and below .577 at .95. At $u=1$ the quadratic test rules out all fifteen exceptions, since
$$
 Q(s_0)-v_X-(a/2)v_S\ge ((14t-4)/75)(1-t)-.4\delta t
 \ge .124\eta-.4\delta>0 .
$$
Ordinary calls keep the paired schedule and use this argument with $\delta=0$ throughout $t\ge.95$, including equality at one where $F_Q=.6$. They fit $K_0=(3/5)\sqrt{15}$. Only the root uses the tetrahedron. Tests of t ranges compare the squares of nonnegative quantities.

Use delimited tape segments and sequential merge sort. Before a child phase move heads to segment ends, charged to the old or new segment. Keep completed tables idle and the current table append-only. Children append, access and discard only their top segments. Join locally after the child phase and discard the vector streams. Keep polynomial-length counters and descriptions by depth.

### Joint evaluation of the first child table

A root packet vertex depends only on its incident markers in that packet, a local bag. Graph and ports are independent of the choices. Isolated root packets can keep their labels and contribute scalar entries. If the child has at most H edges, enumerate its internal assignments separately for each root table key.

Otherwise apply 4.1--4.5 with extra constraints on the new-side root packets. For each incident root pair e, attach weight $B_C$ at each packet of that pair at the fixed root coordinate, zero elsewhere. Its total $C_e=(2/r^2+o(1))M_0$, by 4.2. Require each coordinate and symbol of the new labels to receive at most $(1+1/\lambda)C_e/r+1$ of this weight. Under independent uniform words the mean is $C_e/r$ and every contribution is at most B. The potential with base $1+1/(B\lambda^2)$ has expectation $\exp(-\Omega(C_e/(B\lambda^3)))$. Add these $O(r^2u_d)$ potentials to the existing second-stage potential before fixing words. The sum is $o(1)$ and uses the same rational conditional products. The labeling is independent of array indices.

At a center of the joint call, a root bag goes wholly to the child group containing its root packet vertex. Those vertices are retained old vertices in the grandchildren, with their array entries specialized to the local root choices. Split each root pair budget $b_e$ into $r$ nonnegative sub-budgets according to this routing. With five root pairs, there are polynomially many splits. Count and unrank restricted subsets by suffix tables. Concatenation bijects with full root choices for that split, and ranking converts both ways.

For each split and current budget, form a grandchild table indexed by restricted root and incident current labels, evaluating entries by scalar recursion. The root generating function now uses capacity at most $(1/r+o(1))C_e$ per restricted root pair, the same root mode spacing and the same root precision. Thus the restricted root label width at any grandchild is at most $\sqrt{5/6}\sqrt\Xi R_0+o(R_0)$, by the 4.5 Cauchy--Schwarz estimate with at most five pairs and total root budget at most the root precision.

Interleave three schedules, using the first result. In units $\sqrt\Xi X$, the restricted root widths $e_j$ satisfy $e_j^2\le(5/6)b_j/p_{t_0}+o(1)$ by the restricted count, with total root sub-budget $b_j$ in j and root precision $p_{t_0}$. Thus $\sum_j e_j^2\le5/6+o(1)$ and $E=\sum_j e_j\le\sqrt5+o(1)$. All displayed clock bounds have slack to absorb the rank and width corrections. The full-key schedule costs at most $1.52+K_0\rho+o(1)<2.30$ when $E\le1.52$.

For $1.52<E\le2.175$ choose C to have the largest combined restricted root width b among the three pairs. Then $E/3\le b\le1.291$ and its complement has width $a=E-b\le1.45$. Prepare U and C, repeating the local clock over each half's own root choices, at a cost below $1.45+.779=2.229$ in normalized units. The two halves combine at exponent $\Phi(E-b,P,b)$ with $P<.779$ the exterior width of C, since it is an output area of the triangle product. The function is convex in b and monotone in all its individual axes. Check b at $E/3,1.291$ and then take $E=2.175$ in both formulas. The ideal rank exponents at shapes $(1.45,.779,.725)$ and $(.884,.779,1.291)$ are below $2.302$.

For the third schedule write $b_i$ for the root widths of the three pairs and $P_i=S-x_i$ for their output widths, all in the same normalized units. The last schedule chooses C minimizing $P_i-\frac25(b_i-E/3)$, by direct rational comparisons. Since $\sum_i b_i=E$, the chosen C satisfies $P\le\frac23 S+\frac25(b-E/3)$. The angular support bound gives $\Phi(x)\ge(3/4)S$ by the equal-angle triple. Hence $(2/3)S\le(8/9)K_0\rho+o(1)<.692$, so $P\le.692+\frac25(b-E/3)$ in the range under consideration. Put $h=b-E/3$. The root norm inequality gives $|h|\le \Delta(E):=\sqrt{2(5-E^2)}/3$: center the indicator of two vertices by subtracting $1/3$ and apply Cauchy--Schwarz to the centered root width vector.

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

A complex rank formula for a rational tensor power solves rational polynomial equations. The weak Nullstellensatz supplies algebraic coefficients, lying in a finite extension K of $\mathbb Q$. Take tensor powers over K first, then replace each multiplication by at most $[K:\mathbb Q]^2$ rational rank terms using a basis, embedding and projection. Taking roots removes this factor, establishing the rational asymptotic rank bound.


## 5. Strict comparison

Exact accepted Level 3 entry 24fc4739-7b64-40d2-869f-b251f6e412b5 has bound $2^{O(n/L(n)^{\gamma_3})}$, where $\gamma_3=\log_2(12/11)/2<1/2$. For any f in the new class, its leading coefficient is bounded eventually by some absolute B because its additive term tends to zero. Then $B L(n)^{\gamma_3-1/2}\to0$, hence $f(n)\le2^{n/(2L(n)^{\gamma_3})}$ eventually. This proves containment in the prior class and the common prior witness $g(n)=2^{n/L(n)^{\gamma_3}}$ has $f(n)/g(n)\le2^{-n/(2L(n)^{\gamma_3})}\to0$. The claimed score is Level 4.
