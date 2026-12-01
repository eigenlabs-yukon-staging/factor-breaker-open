# Deterministic factoring with tightened quotient packet clocks

Let $L(n)=\log_2(n+2)$ for input bit length n. One uniform deterministic finite-alphabet Mathlib TM2 computes Nat.minFac with time $O(2^{(269/20)n/\sqrt{L(n)}})$, with canonical Computability.encodeNat on input and output. The coefficient 269/20 is fixed, and the outer multiplicative constant is absolute. We use a direct multiplication network and the quantitative Boolean contraction theorem.

## 1. Divisor-prefix queries

For $N\ge2$, query exact first-factor lengths $2,\ldots,\lceil n/2\rceil$, then build the least first factor of the first successful length by high-bit prefix tests. If none succeeds, return N. Each query counts pairs $xy=N$ with the specified x length k and prefix and with y of at most $n-k+1$ bits, a bound implied by $x\ge2^{k-1}$. A composite has a factor at most $\sqrt N$. There are at most 2n queries. Handle zero and one separately with 2 and 1.

We test existence with parity over residue buckets. Uniformly for integers $1\le v<2^n$, the divisor count is at most $2^{3n/\log_2 n}$ eventually: primes $\le\sqrt n$ contribute at most $\sqrt n\log_2(n+1)$ to its logarithm, and higher primes have sum of exponents at most $2n/\log_2 n$. For any nonempty query choose a valid first factor $x_0$. Among the moduli $q_*=1,\ldots,Q_*=2^{8\lceil n/\lfloor\log_2 n\rfloor\rceil}$ some modulus divides no other candidate difference $x-x_0$, since the union of their divisor sets has size at most $2^{6n/\log_2 n}$. Then its bucket is odd. Loop over these moduli, computing all bucket parities as the coefficients in $\mathcal A=\mathbb F_2[Z]/(Z^{q_*}-1)$. A nonzero result certifies existence. The loop count is $2^{O(n/\log n)}$.

## 2. A fused multiplication network

Take the largest $m$ with $(3^{2m})^{100000}\le n^{99999}$ and let $f_0=2m$, $J=3^{f_0}-1$, $a=3^m-1$, $b=3^m+1$. Thus $J=ab=\Theta(n^{.99999})$ and $a,b=\Theta(n^{.499995})$. Use trial division for the finitely many lengths with $m<1$. Set $w_0=\lceil(n+1)/(J-1)\rceil$, $B=2^{w_0}$. The operand digit counts $\lceil k/w_0\rceil$ and $\lceil(n-k+1)/w_0\rceil$ sum to at most J. Check padding, operand bounds and prefix locally.

Find a monic irreducible polynomial of degree $f_0$ over $\mathbb F_3$ by enumeration and divisibility tests. Lift it with coefficients in $\{0,1,2\}$ to a monic polynomial g. Let $P=3^\ell$ be the least such power above $2JB^2$, and let $\mathcal S=(\mathbb Z/P\mathbb Z)[U]/(g)$. Its coefficient basis injects the scalar residue ring. Find a generator of $\mathbb F_{3^{f_0}}^*$ by factoring J by trial division and testing powers $J/q$ for prime $q\mid J$. Lift it to a root $\omega$ of $X^J-1$ in $\mathcal S$: at precision $3^j$ replace x by $x+3^jc$, where c cancels the residual using the nonzero derivative modulo three. This simple-root lift is unique and uses polynomial work. Nonzero field residues lift to units, by the multiplication determinant or modular inverse lifting. Thus J and every $1-\omega^k$, $0<k<J$, are units, proving Fourier inversion by the geometric sum. Padded cyclic convolution is ordinary, and each coefficient is below P. Complete construction costs polynomial time since $3^{f_0}=O(n)$.

There is a scalar-fixing ring automorphism $\sigma$ lifting cubing on the residue field. Send U to the unique simple root of g lifting $U^3\pmod3$ by the same digit recursion, using separability over the finite field. Substitution gives a homomorphism whose coefficient matrix is invertible modulo three, hence invertible modulo P. Uniqueness of the lifted $J$-th root shows $\sigma(\omega)=\omega^3$. So every scalar-digit transform value at frequency $3k\bmod J$ is obtained by applying $\sigma$ to its value at k. The same relation holds for the frequency equations below, including the public target and its shift factor.

Introduce a length-J vector $c=(c_0,\ldots,c_{J-1})$ of integer carries, each in $0,\ldots,J(B-1)$, fixing $c_0=0$ and reading $c_J=c_0$. Here B is the digit base used only in this section. Let $d_j$ be digit j of the publicly known N, with zero high digits. The ordinary convolution coefficients $a_j$ give $xy=N$ exactly when the equalities
$$
 a_j+c_j=d_j+B c_{j+1}\qquad(0\le j<J)
$$
hold for some such vector. For given operand digits there is at most one vector, since each next carry is determined by the equation starting from $c_0=0$. Conversely the usual integer carry computation has $c_j\le J(B-1)$ by induction from $a_j\le J(B-1)^2$ and $(B-1)+(B-1)^2=B(B-1)$. If $xy=N<B^J$, it produces the stated digits and zero final carry. In the other direction, summing the equations weighted by $B^j$ telescopes and gives $xy=N$. This also proves uniqueness with the specified cyclic endpoint convention.

The recurrence residual has magnitude below $2JB^2<P$, so the equations hold over the integers if they hold modulo P. Write $\widehat f_k=\sum_{j<J}f_j\omega^{jk}$ for the invertible transform from above. It maps the cyclic shift $c_{j+1}$ to $\omega^{-k}\widehat c_k$ and maps convolution to a pointwise product. Thus the integer equations are equivalent to the frequency checks
$$
 \widehat x_k\widehat y_k=\widehat d_k+(B\omega^{-k}-1)\widehat c_k
 \qquad (0\le k<J)
$$
in the odd transform ring. This equivalence uses the invertibility of the whole transform and no division by the coefficient $B\omega^{-k}-1$. The transforms of $d$ and the powers of $\omega$ can be computed directly in polynomial binary time, including for each gate that uses them.

Make one gate per $r<a$ on the first side and one per representative u of the multiplication-by-three orbits modulo b on the second side of a bipartite graph. For $j=r+as$ and $k=u+bv$, using $0\le s,u<b$ and $0\le r,v<a$, the residue $\omega^{jk}$ is $\omega^{asu+ru+brv}$, since the omitted term is a multiple of J. The first gate r enumerates the digits of all three vectors $x,y,c$ at its own positions $r+as$, checking the operand bounds, prefix, top bit and padding, and checking the carry bound and the fixed $c_0$. For each vector it sums its digits against $\omega^{asu+ru}$ for each representative u and checks its outputs against the corresponding three fields on the $r,u$ wires. For each valid local choice the first gate adds $Z^{\sum_{j=r+as}x_jB^j\bmod q_*}$ in $\mathcal A$. Distinct first gates use disjoint digit variables. The middle gate u sums each family from its a inputs, multiplying the r-th partial field by $\omega^{brv}$ for every v to get all three transforms at $u+bv$. It checks the displayed frequency identity for these frequencies. Every omitted frequency maps to a checked frequency under a power of three on its residue modulo b, so the automorphism makes the check equivalent. A field uses $m_0=f_0\lceil\log_2 P\rceil$ bits, with canonical coordinates and zero gate contribution if any coordinate encodes a number at least P. Summing the product of the gate entries over all wire fields amounts by distributivity to summing over both operand and carry digits. Unique carries and fields give one term $Z^{x\bmod q_*}$ per factor pair, establishing the parity test.

Let $b'$ be the number of representative residues. All orbits divide $2m$ since $3^m\equiv-1\pmod b$. A shorter orbit of length d divides $2m$ and has $d=m$ or $d\le2m/3$. Fixed residues for $d=m$ number $\gcd(b,3^m-1)=2$, and for other d at most $3^d-1$. Thus at most $O(m3^{2m/3})$ residues have short orbits, giving $b'=(1+o(1))b/f_0$. Each gate pair uses $3m_0$ bits, so the root has $3m_0ab'=(6+o(1))n$ edges because $w_0J=(1+o(1))n$, $\log_2 P=2w_0+O(\log n)$ and $J\log n=o(n)$. Root degrees and local free digit bits are $O(n^{.500006})$, allowing $2^{O(n^{.500006})}\operatorname{poly}(n,q_*)$ entry time. The count ring is separate.

## 3. Deterministic contraction and the bit model

We specialize OpenAI's deterministic packet deformation and charge fixed-tape operations for the scalar case. [Pinned Appendix D proof](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/quantitative-contraction.tex).

Simulate each of the fixed tapes by two TM2 stacks, holding the symbols left of the head and those at or right of it, each nearest first. A vacant top reads blank. A right move replaces the current symbol and pushes it onto the left stack. A left move writes the current symbol and pushes the popped left symbol, or blank, onto the right stack as the new head. Stationary writes change the right top. These use a bounded number of instructions with finitely many labels and finite control. Pop the Boolean input in least-significant-bit order. Push the binary output most significant bit first after stripping high zeros. Empty work stacks, restore the initial internal state with load and halt in the Mathlib haltList configuration with identity Boolean encodings. I/O and cleanup take $O(n+\text{tape time})$ steps. Section 4 accounts for all tape accesses.

## 4. Proof of the contraction bound used in Section 3

This is a reconstruction of the method in the cited Appendix D specialized to scalar coefficients and the present two-layer graph. Write $s=n$, $\lambda=\lceil\log_2 s\rceil$, and $H=\lceil s/(10\lfloor\sqrt{\lambda}\rfloor)\rceil$. All assertions below are for sufficiently large $s$. The finite set of earlier lengths can be handled by directly enumerating candidate factors. The cutoff for the algorithm can equivalently be implemented by testing the relevant integer parameter inequalities and falling back to trial division if any fails.

### 4.1. Arithmetic and recursion parameters

Find a monic irreducible polynomial f of degree $e=4\lambda$ over $\mathbb F_2$ by enumeration and divisibility tests in $2^{O(e)}$ work. Put $k=\mathbb F_2[U]/(f)$, $F=k(\pi)$ and let $\mathcal O$ be its subring of nonnegative $\pi$-valuation. Use $\mathcal O_p=(k[\pi]/(\pi^p))[Z]/(Z^{q_*}-1)$. Scalar inverses in F and inverses of scalar units modulo $\pi^p$ use polynomial arithmetic, with truncated series inversion. The $2^e$ constants of k have pairwise unit differences for Lagrange interpolation. Every entry has a canonical coefficient lift in $k[\pi,Z]$, of degrees below p and $q_*$. All arithmetic on these coefficients costs $\operatorname{poly}(s,p,q_*)$ by dense operations. For Hermite recovery use $F[Z]/(Z^{q_*}-1)$.

A call has M edges and precision p. Preserve a tensor's canonical coordinate lift from its recorded creation precision, even if the working precision increases. Root entries have $p=1$ and use the bucket algebra $\mathcal A$. Isolated vertices multiply separately. Labels and nonzero-degree tensors are called old and new by side.

At a call with $M\le H$, enumerate the $2^M$ bit assignments and sum their tensor products in $\mathcal O_p$. Otherwise let $r=12$, $\epsilon=139465/1000000$ and set
$$
 u_d=\lfloor\epsilon\lambda2^{-d}\rfloor,\quad
 a_d=\sum_{j=0}^d(u_j+\tau),\quad \tau=16\lceil\log_2(\lambda+2)\rceil,\quad
 a_{-1}=0,\quad B_d=2^{a_d},\quad Q_d=r^{2u_d}.
$$
Every child has at most $(167/1000)M$ edges. All degrees are $O(s^{.500006})$ and the degree on the new side below the root is at most $2B$ from the parent. The weaker $M\le Cs4^{-d}$ and the active cutoff $M>H$ give $d\le(\log_2\lambda)/4+O(1)$. $\lambda2^{-d}\ge c\lambda^{3/4}$, so $u_d\to\infty$ uniformly and $u_d\le M$ eventually. In particular $u_d\ge(139464/1000000)\lambda2^{-d}$ eventually since $139465/1000000>139464/1000000$. Write $a=a_d$, $B=B_d$, $Q=Q_d$. The sum gives $a\le2\epsilon\lambda+O((\log(\lambda+2))^2)$, so $B=O(s^{.2791})$. Label words have only $u_d$ coordinates, since no active center uses any higher bit. Using $\log_2 12<358497/100000$ by $12^{100000}<2^{358497}$ gives $\epsilon\log_2 12<.49998$, hence $T=O(s^{.49998})$ and $Q=O(s^{.99996})$. The degree and packing estimates close inductively by the child edge count below.

### 4.2. One-sided labeling and port packing

Put $T=r^{u_d}=\sqrt Q$ for the number of possible words. At the root assign both sides' gates across these words as evenly as possible. Each label-pair load is $N_{\xi,\eta}=3m_0 A_\xi U_\eta$ with $A_\xi=a_{\mathrm{FFT}}/T+O(1)$, $U_\eta=b'_{\mathrm{FFT}}/T+O(1)$, where $a_{\mathrm{FFT}},b'_{\mathrm{FFT}}$ denote the transform dimensions. The absolute deviations from $M/Q$ are $O(s^{.500006}/T+s^{.000011})$, so their L1 sum is $O(Ts^{.500006}+Qs^{.000011})=o(M)$, since both powers have exponent below one.

For a nonroot call assign the labels of all old-side vertices by greedy minimum-load placement in the T words, with load equal to summed degree. Starting with zero loads, the spread is then at most the maximum degree $\Delta_{\rm old}=O(s^{.500006})$, since assigning a vertex only raises a minimum by at most that amount. Write $m_\xi$ for the final old-side load at word $\xi$. Choose labels on the other side by conditional expectation with respect to independent uniform words. The conditional mean $\bar N_{\xi,\eta}=m_\xi/T$ for the resulting pair count at the start of that process differs from $M/Q$ by at most $\Delta_{\rm old}/T$. Let $\Delta_{\rm new}$ be the maximum regular degree on the other side. If $v_{\xi,w}$ is the number of edges into an other-side vertex $w$ from old-side word $\xi$, independence gives
$$
 \mathbb E\sum_{\xi,\eta}(N_{\xi,\eta}-\bar N_{\xi,\eta})^2
 \le\sum_{\xi,w}v_{\xi,w}^2\le M\Delta_{\rm new}.
$$
Indeed $N_{\xi,\eta}=\sum_w v_{\xi,w}[\mathrm{word}(w)=\eta]$, so its variance is a sum of $v_{\xi,w}^2(1/T)(1-1/T)$, and summing over $\eta$ contributes at most one. Assign each remaining word by choosing the option that minimizes the conditional mean of this same sum of squares, leaving the previously fixed values unchanged. The current mean is the average over the options, so the resulting realized squared error V is at most $M\Delta_{\rm new}$. Exact evaluation is polynomial by expanding each squared load and enumerating pairs of weighted incidences. Each conditional probability is a rational with denominator at most $T^2$, and there are polynomially many words and pairs. In particular
$$
 \sum_\gamma|N_\gamma-M/Q|\ \le\ \sqrt{QV}+T\Delta_{\rm old}=o(M)
$$
Below the root $Q=O(s^{.49998})$ since $u_d\le\epsilon\lambda/2$, $\Delta_{\rm new}=O(s^{.2791})$, and $T\Delta_{\rm old}=O(s^{.999986})$.

Group labels by their unordered pairs in all coordinates. For one class let K be the span of the $\pi^j$ with equal labels (among $j<u_d$), and $k_C$ its orientation count. Here $k_C=2^{u_d}/|K|$. Round its maximum orientation load to a multiple of $2^{a-u_d}$ and pad each orientation to that load $P(\gamma)$. Split each orientation into $P(\gamma)/2^{a-u_d}$ equal chunks of size $2^{a-u_d}$. Each packet takes one chunk from every orientation, giving capacity $B_C=2^{a-u_d}k_C=B/|K|$. Slots use the retained binary coordinates, omitting those of K, and every orientation uses $2^{a-u_d}$ slots. A differing bit gives which symbol is on the row side, with the opposite convention on the column side.

Total rounding adds at most $2^{a-u_d}Q=o(M)$: at the root the factor apart from Q is $2^\tau$, and below the root use $B=O(s^{.2791})$ and $Q=O(s^{.49998})$. The class maxima add at most $O(Ts^{.500006}+Qs^{.000011})$ at the root. Below it they add at most $2\sqrt{2^{u_d}QV}+2T\Delta_{\rm old}$: within a class the largest centered difference from the mean is at most twice its Euclidean norm, and the squared class sizes sum to at most $2^{u_d}Q$. The per-orientation bias is at most $2\Delta_{\rm old}/T$. For descendants $2^{u_d}=O(s^{.07})$ and $\Delta_{\rm new}=O(s^{.2791})$, so $2^{u_d}Q\Delta_{\rm new}=O(s^{.84908})$. These errors are uniformly $o(M)$.

Consequently both
$$
 \sum_\gamma P(\gamma)=(1+o(1))M,\qquad
 \sum_\gamma|P(\gamma)-M/Q|=o(M)
$$
hold uniformly. Padded slot capacities therefore sum to $(1+o(1))M$.

At a child, all retained vertices of one group comprise its old side, and new packet vertices comprise its new side. The latter have at most $2B$ ports and no old vertex gains degree. The regular-port marginal sum for any coordinate, symbol and side is at most $M/r+o(M)$ by the total label-load deviation above. Therefore the child edge count is at most $2M/r+o(M)<(167/1000)M$ eventually. All bounds are uniform, since the active child inputs at each step of the induction have $M>H$.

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
Select real supports, with rectangular minor zero and empty minor one, so $G(0)$ gives the contraction. A square minor of order h has degree $hB-h^2|K|$: the Cauchy pivot product from 4.4 for arbitrary selected rows and columns has a constant difference-product numerator and all $h^2$ linear denominators in the projected parameter, each of degree $|K|$ in T. These are exactly the diagonal pivot denominators and the two off-diagonal factors per pivot pair. Thus its degree is at most $BB_C/4$. By 4.2, $\deg G\le d_*=(B/4)\sum_{\mathcal P}B_C\le(1000001/4000000)MB$ eventually.

At $t+\alpha z$ the projected perturbation $L_K(\alpha z)$ has valuation at least $2a+2+\nu(L_K'(0))$, larger than any nonzero image difference. Indeed in its product every nonzero kernel factor has unchanged valuation. The centered-factor argument therefore gives integral local coefficients: noncenter factors sum to $\nu(\chi_C'(0))$ and the perturbation covers the missing factor if it is noncenter. The ratio $\chi(T)/\chi_C'(0)$ has valuation at least $2a+2+\nu(L_K'(0))$. Scalar powers are removed before inversion.

At each nonzero t put $i=\nu(t)$, choose $g=\lceil1000001M/(4000000(u_d-1))\rceil$, multiplicity $q_t=g\max(0,u_d-i)$, and $D_t=B/2^i$. For $0\le i<u_d$ there are exactly $B/2^{i+1}$ centers of valuation i in this residue grid. Hence the total degree of the Hermite constraints is
$$
 \sum_{t\ne0}q_t
 = (B/2)g\sum_{i=0}^{u_d-1}(u_d-i)2^{-i}
 = (B/2)g(2u_d-2+2^{1-u_d})>(1000001/4000000)BM .
$$
The last inequality uses the chosen g. The geometric identity follows by summing the finite geometric series and its first moment. Thus the degree allowance exceeds $d_*$. Also $q_t\le gu_d\le 3M$ for $M\ge u_d\ge2$, by $g\le1000001M/(4000000(u_d-1))+1$. The local precisions are
$$
 p_t=p+3gD_t+3M(2a+2)\qquad(q_t>0).
$$
We next show how these suffice to recover $G(0)$ modulo $\pi^p$, when the coefficients of $G(t+\alpha z)$ are known modulo $\pi^{p_t}$ for all positive multiplicities.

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
where $q(k)=g\max(0,u_d-k)$. Evaluating the truncated quotient at $-t/\alpha$ loses at most $3M(2a+2)$ additional powers of $\pi$. The stated precision covers the sum of those losses. Perform reconstruction in $F[Z]/(Z^{q_*}-1)$ with $\operatorname{poly}(s,q_*)$ bit cost, since the displayed products and powers have polynomial size and degree and a product of all denominators has polynomial bit length. The result differs from $G(0)$ by an element of $\pi^p\mathcal O[Z]/(Z^{q_*}-1)$, so recover it by scalar Laurent division and truncation. Interpolate each local polynomial from $d_*+1<s^4$ residue-distinct points as above.

More precisely than a mere polynomial-in-s bound, for a depth-d call the input precision satisfies $p=O(s\lambda^2 2^{a_{d-1}})$ uniformly. The root has $p=1$ and $a_{-1}=0$. At later depths sum the at most $O(\log(\lambda+2))$ earlier increments $3gD_t+3M(2a+2)$. Here $g\le3M/u_d=O(s)$ when assigned, every earlier $D_t\le2^{a_{d-1}}$, and $a=O(\lambda)$ throughout. This proves the stated estimate using just $\log(\lambda+2)=O(\lambda)$.

For active t we have $i<u_d$, and in particular $D_t=B/2^i\ge2^{a_d-u_d}=2^{a_{d-1}+\tau}$. The ratio of the inherited precision to $MD_t/u_d$ is at most $O(\lambda^{7/2}2^{-\tau})$, since $M>H\ge s/(10\sqrt{\lambda})$ and $u_d=O(\lambda)$. The ratio of $3M(2a+2)$ to that same target is at most $O(\lambda^2 2^{-\tau})$. Both tend to zero uniformly by $2^\tau\ge(\lambda+2)^{16}$. Thus the leading precision still comes only from $3gD_t$, even though each increase in a now uses $u_d+\tau$ rather than $2u_d$. As $u_d\to\infty$ and $M/u_d\to\infty$ uniformly, $g=(1000001/4000000+o(1))M/u_d$ and eventually $p_t\le(750001/1000000)MD_t/u_d$. In particular the precisions remain polynomial in s.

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

Reorder augmented rows by original row group and auxiliary source, and columns by original column group and auxiliary target. All entries lie within their group blocks. Permutation signs are one in characteristic two. The expression is zero unless every block is square, otherwise it is the product of those determinants. For rectangular original supports at least one group block is rectangular, so the same rule applies. Thus for a subset tuple form one child per group, retaining its old tensors at their recorded lift. Give each packet vertex its group-block determinant as tensor entry, on its original group ports. This separates the groups exactly, and no other modes enter that child's entries.

Compute such determinants over the finite ring by a polynomial division-free routine: for a square matrix A with top-left entry a and remaining block C and off-diagonal vectors r,s, compute $\det(I+tA)=\det(I+tC)(1+ta-t^2r(I+tC)^{-1}s)$ as a formal truncated series. The inverse is a geometric sum in $-tC$. Recurse on C and take the degree-$\dim A$ coefficient. The identity follows by block elimination with an invertible series block. Entries use only stored packet data. A retained tensor uses its original entry routine and canonical lift.

### 4.5. Evaluating mode tuples with shared group tables

Partition the markers by their unordered source-target pair e. For a fixed coordinate and pair, exactly $2Q/r^2$ ordered labels carry that pair, so these packets have total capacity at most $(2/r^2+o(1))M$ by 4.2. The at most $a+1$ low values of n contribute $L_e$ markers on e in total. Over all packets their total is $O(M(a+1)2^{u_d-a})=o(M/\sqrt{u_d})$: the low count per packet divided by $B_C$ is at most $2(a+1)L_i/B_C\le2(a+1)2^{u_d-a}$. For the high modes, the spacing is $4C_i$ and $L_i/C_i=B_C/D$. Hence for any $\theta>0$, their logarithmic squarefree generating product is bounded by $1645N_*/(8000\theta)$ with $N_*=(4000001/(1000000r^2))M/D$. Indeed each packet contributes two directions and $L_i$ terms per positive index in a series of spacing $4C_i$, and the integral of $\log(1+e^{-x})$ is $\zeta(2)/2<1645/2000$. This integral follows by integrating its absolutely summable alternating powers, and the bound on $\zeta(2)$ uses 100 terms plus the integral tail.


Enumerate vectors $(b_e)_e$ of nonnegative integers indexed by the $\binom r2=66$ pairs, with sum less than $p_t$. This is a polynomial number of vectors since $p_t$ is polynomial and r is fixed. A pair label encodes exactly the component of a mode tuple on e with total weight $b_e$. For each e compute the exact number $A_e$ of such components. For weights $w_1,\ldots,w_k$ on e, use the integer table counting suffix completions
$$
 C_{j,h}=C_{j+1,h}+C_{j+1,h-w_j},\qquad
 C_{k+1,h}=[h=0],
$$
where the second term is zero at negative remaining weight. The two branches omit or select mode j. This table has polynomially many entries, each of polynomial bit length because all exponents are at most $p_t$ and k is polynomial. A component can be unranked from its index by choosing the zero or one branch according to the completion table. This uses polynomial bit time and space per label. If any $A_e$ vanishes, skip the vector. Otherwise give e width $c_e=\lceil\log_2 A_e\rceil$ and set every use of a label with index at least $A_e$ to weight zero.

For one budget vector, compute for each group g the table indexed by the labels of its $r-1$ incident pairs. Given a table key, unrank those labels to obtain all modes incident to g and compute the corresponding child contraction from 4.4. No mode off these pairs appears in the child's description or value. The network on the r group vertices with pair labels and these unary tables has value equal to the sum of products of children over all global tuples of precisely the specified pair weights. Each admissible tuple appears for exactly one budget vector. Summing the network values over the vectors therefore gives the interpolation value modulo $\pi^{p_t}$.

A valid subset label of weight $b_e$ contributes $e^{-\theta b_e}$ to the generating product. Thus for $b_e>0$ we have
$$
 A_e\le 2^{L_e}\exp(\theta b_e+1645N_*/(8000\theta)).
$$
For $b_e=0$ there is one label. Optimize at $\theta=\sqrt{1645N_*/(8000b_e)}$ in the positive case. For any set of k pairs, summing widths and using Cauchy–Schwarz and $\sum b_e<p_t\le(750001/1000000)MD/u_d$ gives
$$
 \sum_{e\text{ in the set}} c_e
 \le k+\sum_e L_e+\sqrt{k\,\Xi}\,\frac{M}{\sqrt{u_d}},
 \qquad
 \Xi=\frac{4(1645/1000)(4000001/1000000)(750001/1000000)}{8(693147/1000000)^2\,12^2}.
$$
Here $\ln 2>693147/1000000$, from the first eight terms of $2\sum_{j\ge0}(1/3)^{2j+1}/(2j+1)$, obtained by integrating $2/(1-z^2)$ from 0 to $1/3$. We have $11\Xi<(6264/10000)^2$ by rational arithmetic. The strict margin absorbs $\sum L_e=o(M/\sqrt{u_d})$, so each group key has width at most $11+(6264/10000)M/\sqrt{u_d}$.

For the r-vertex mode network we use an exact rectangular multiplication routine. Section 4.7 gives square rational asymptotic rank exponent at most $9/4$. In particular there is a fixed square certificate with side $m≥2$ and rank $R^{1000}<m^{2251}$. Its three rational coefficient arrays $\alpha,\beta,\eta$ satisfy
$$
 \sum_{a=1}^R\alpha_{a,i,j}\beta_{a,k,l}\eta_{a,u,v}
 =[i=u][l=v][j=k]
$$
for every six indices. In particular $R\ge m^2$ by flattening in the output index, since the different output entries have disjoint nonempty monomial supports. A deterministic finite search obtains the certificate by enumerating binary encodings of $m,R$ and the three arrays in length-then-lexicographic order and testing the integer inequality and all coefficient equalities. This search has finite absolute cost independent of n by the theorem. One can perform it afresh and charge its full constant time.

Multiply every coefficient array by its common positive denominator E. On dimensions $m^j$, block recursion gives $E^{3j}$ times the exact product by the coefficient identities. Lift to $\mathbb Z[U,\pi,Z]/(\widehat f,\pi^{p_t},Z^{q_*}-1)$ with monic integer lift $\widehat f$. Divide returned coordinates exactly by $E^{3j}$, then reduce modulo two. The dimensions have $j=O(n+1)$, fixed linear combinations multiply magnitudes by a constant per level, and one leaf polynomial product and monic reduction have polynomial bit cost. Thus all integer-coefficient lengths and arithmetic costs are polynomial in $n,q_*$.

Process each square recursion on a fixed number of tapes. Sort coordinate indices in recursive block order, interleaving their base-m digits from the most significant end. Each child operand is a fixed linear combination of parent blocks, obtained by aligned sequential scans. Compute one child, combine its returned entries into the current output with scans, then prepare the next one. Only the current node's delimited segments are accessed and large heads return to their segment ends before recursion. Work at each node is polynomial in $n,q_*$ times the square of its dimension, because m and R are constants. The recurrence with R children of dimension divided by m has total cost $\operatorname{poly}(n,q_*)S^{2251/1000}$ on square dimension S, including the possible extra logarithmic factor if $R=m^2$.

For a product with dimensions $A,B,C$ equal to powers of two (input shapes $A$-by-$B$ and $B$-by-$C$), tile all three by squares of side $S=m^j$, the smallest such power at least $\min(A,B,C)$. Pad incomplete tiles by zeros. There are $O(ABC/S^3)$ triples of blocks, since $S\le m\min(A,B,C)$. Their work, including all squared input and output tile volumes, is
$$
 \operatorname{poly}(n,q_*)\frac{ABC}{\min(A,B,C)^{749/1000}} .
$$
This bound also covers writing the padded inputs and outputs, since $A,B,C$ are each at least their minimum. Implement the tile requests as tagged streams: for each block triple request the entries of its two operands, sort by source key, merge with the source streams, then sort by triple and local index. Process the pairs of square operands in that order, and emit partial outputs tagged by destination and shared block index. Sort by destination and add all partial entries there. The number of records is polynomial in $n,q_*$ times the total squared tile volume, and bottom-up merge passes on fixed tapes cost polynomial per record, with record lengths and logarithms of stream sizes polynomial in $n,q_*$. No random access to the source matrices is charged as a single step.

For log dimensions $x,y,z$ this costs $\operatorname{poly}(n,q_*)2^{x+y+z-(749/1000)\min(x,y,z)}$.

For the final contraction, Section 4.7 supplies a fixed certificate for axes $m^2,m,m^2$ with $m$ a power of two and $m^4\le R<m^{4001/1000}$. Search, lift coefficients and scan blocks as above. At scale S the node scans $O(S^4)$ entries and recurses on R blocks at scale $S/m$. Tile axes $A,B,C$ by blocks $S^2,S,S^2$ using the least power S of m at least $\min(\sqrt A,B,\sqrt C)$. The $O(ABC/S^5)$ block triples cost $\operatorname{poly}(n,q_*)ABC/S^{999/1000}$ including requests and joins. For log dimensions $x,y,z$ the exponent is at most $x+y+z-(999/1000)\min(x/2,y,z/2)$, also bounding each input and output area.

We select an adaptive partition of the 12 mode groups into four sets of three. Let $w_e=c_e$ be the key widths on the 66 pairs and $W=\sum_e w_e$. As before the individual width estimates and the exact budget give $\|w\|_2\le(\sqrt{\Xi}+o(1))M/\sqrt{u_d}+\sqrt{66}$. In a uniform labeled partition write $x_{ij}$ for the six cross widths, $I_i$ for the four internal widths, $S=\sum_{i<j}x_{ij}$, $\bar x=S/6$, and $\bar I=(W-S)/4$. Define $D_X^2=\sum_{i<j}(x_{ij}-\bar x)^2$ and $D_I^2=\sum_i(I_i-\bar I)^2$.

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
Choose the matching minimizing its maximum of the two actual rectangular cost bounds. To bound this minimum, take a maximizing choice of type 1 or 2 in the upper deviations for each j. If all three choices have one type, average them equally. Otherwise assign total weight
$$
 \eta=\frac{(1001/2000)b}{(1999/1000)(3-b)+(1001/2000)b}
$$
to the b type-1 choices equally, and distribute $1-\eta$ equally over type 2. The e terms cancel because all three have equal weighted coefficients. For $b=1$ the coefficients of $D_i$ for types 1 and 2 are $3995003/8997000,1999/3000$, and for $b=2$ they are $999001/3000000,1999/3000$. Equal averages give $1999/3000$ for all of type 2 and $1/3000$ for all of type 1. Thus the average, and hence some chosen expression, is at most $(1999/3000)\sqrt{3/2}D_X\le(817/1000)D_X$, using Cauchy–Schwarz on the three $D_i$. The final two product costs and their entrywise sum have exponent at most
$$
 F=(4001/6000)S+(817/1000)D_X.
$$
All choices use exact comparisons before reordering the streams.

### Shape-sensitive multiplication

For sorted logarithmic dimensions $a\ge b\ge c\ge0$, Section 4.7 proves the asymptotic rank exponent bound
$$
 \Phi(a,b,c)=a+b+
 \begin{cases}
 0,&c\le ab/(a+b),\\
 [c(a+b)-ab]^2/(4abc),&c>ab/(a+b).
 \end{cases}
$$
Use the zero first branch at zero arguments. Extend by sorting before evaluation. This gives a uniform tape algorithm for integer log dimensions $x,y,z$, with exponent at most $\Phi(x,y,z)+(1/5000)\max(x,y,z)$ up to factors polynomial in $n,q_*$. Here is the required discretization. The expression is homogeneous, continuous, and $3$-Lipschitz in the $\ell_1$ norm. In the second branch $b/2\le c\le b$, $b-c\le b^2/(a+b)$. Differentiate the equivalent formula $(a+b+c)/2+(ab/c+ac/b+bc/a)/4$: the derivative in a is bounded in absolute value by $3$ since $b/c\le2$; in b use $0\le a/c-ac/b^2\le4$; in c use $0\le ab/c^2-a/b\le8$. The first branch is linear, the formulas agree on their interface, and continuity at the axes follows since the squared excess is at most $b^2/(2a)$ in the second branch. A line segment crosses only finitely many sorted and algebraic branch boundaries unless it lies on one, with the boundary case obtained by continuity. This proves the Lipschitz bound.

With $K=2^{18}$ and $A=\max(x,y,z)>0$, take three grid integers $h_i=\lceil K x_i/A\rceil$, where $x_i$ are the three log dimensions. For each fixed shape h there is a fixed rational rank formula for block lengths $m^{h_i}$ with $R<m^{\Phi(h)+1}$, by the asymptotic rank result applied to the tensor with axes $2^{h_i}$ and then taking a sufficiently large power. Use the same finite certificate search, denominator clearing and tape recursion as above. The maximal input/output table area of the block is at most its rank by flattening, so its powers have the same rank bound times a polynomial factor. Pad to the smallest common power $j$ with $m^{Kj}\ge2^A$. The three padded dimensions dominate the desired ones and the exponent is at most $(\Phi(h)+1)A/K+O(1)\le\Phi(x,y,z)+10A/K+O(1)$. Here $10/K<1/5000$. All shapes and their searches are from one fixed finite grid, and the bound includes their fixed time and the tape scans. Zero axes are allowed, since a zero logarithmic dimension is an axis of length one. If A is zero use scalar multiplication.

Use the matching with largest $m_j$ and normalize nonzero S to one. Put $D=D_X/S$, $e=e_j/S\ge0$, $d=D_j/S$, $P=2/3-2e$, and let $v$ be half the difference of the normalized exterior dimensions. The two other matchings supply the two signed deviations in v. Since their mean errors sum to $-e$, the norm identity gives $3e^2+2d^2+v^2\le D^2$. The inner width is at most $y=1/6+e+d$. If $K=P^2/4-v^2>0$, the angular character estimate gives cost exponent at most
$$
 P+\frac{[Py-K]_+^2}{4K y}.
$$
Indeed the unbranched angular upper bound holds in any order of the axes; when $y\le K/P$, raise it to $K/P$ by monotonicity to get cost P. For $D\le1/25$ use $P\ge.62$ and $1-4v^2/P^2\ge.983$. The excess over P is at most $6.7(1.5e+d+v^2/P)^2$. The function $d+(D^2-2d^2)/P$ increases on $[0,D/\sqrt2]$, so replace $d+v^2/P$ by $D/\sqrt2$. The terms involving e in the square after multiplying by 6.7 are at most $6.7 D(27/20+213/100)e<2e$ for $e>0$, using $e\le(3/5)D$; for $e=0$ they vanish. This gives cost at most $2/3+(37/10)D^2$.

For $1/25\le D\le409/1850$ the same bound follows from the exact box certificate below. Its three intervals enclose $D,e/D,d/D$. Discard a box if its lower endpoints already violate the norm. Otherwise $v^2\le u^2 R$. Here p and q bound P below and above, b bounds K below, m bounds $[Py-K]_+$ above, and $1/6+l(g+j)$ bounds y below. All endpoints are rational. The two children cover the box including its boundary. This check visits 4251 boxes, to depth 18.

```python
from fractions import Fraction as Q
stack = [(((Q(1,25), Q(409,1850)), (Q(0), Q(3,5)),
           (Q(0), Q(71,100))), 0)]
count = 0
while stack:
    box, level = stack.pop()
    count += 1
    (l,u), (g,h), (j,k) = box
    R = 1 - 3*g*g - 2*j*j
    if R < 0:
        continue
    p, q = Q(2,3)-2*u*h, Q(2,3)-2*l*g
    b = p*p/4-u*u*R
    m = q*u*(3*h/2+k)+u*u*R
    if b > 0 and m*m <= 4*b*(Q(1,6)+l*(g+j))*(2*l*g+Q(37,10)*l*l):
        continue
    assert level < 18
    i = level % 3
    x, y = box[i]
    mid = (x+y)/2
    for half in ((x,mid), (mid,y)):
        stack.append((box[:i]+(half,)+box[i+1:], level+1))
assert count == 4251
```

For $D>409/1850$ use the earlier fixed-shape matching bound, since $(37/10)D>817/1000$. Restoring the units and including the grid overhead, the new terminal estimate is $F'\le aS+(37/10)D_X^2/S$, with $a=2/3+1/5000$. For $S=0$ the final product has scalar axes. The branch comparison uses squared integers. The entrywise final sum fits the multiplication exponent.

Put $\mu_0=9/11$, the probability that a fixed pair is cross, and $w_e^\circ=w_e-W/66$. We use the exact covariance matrices for four functions on edges of an independent uniform labeled balanced partition. The functions are the centered cross indicator; the difference of the $12$ and $13$ cross indicators; the difference of the $12$ and $34$ cross indicators; and the difference of the internal indicators for sets 1 and 2. Their covariance entries are
$$
 \begin{array}{c|rrr}
 &\text{diagonal}&\text{shared endpoint}&\text{disjoint}\\\hline
 S   &18/121&-9/605&2/605\\
 X_a &3/11&3/220&-2/165\\
 X_d &3/11&3/55&-1/33\\
 I   &1/11&1/110&-1/165
 \end{array}
$$
For each entry use the first edge $(0,1)$ and the second respectively $(0,1),(0,2),(2,3)$. Sum the product of the two indicated indicator expressions over the $4^k$ assignments of their k distinct vertices to symbols, using probability for an ordered assignment $s_0,\ldots,s_{k-1}$ equal to $\prod_{\ell=0}^{k-1}(3-\#\{j<\ell:s_j=s_\ell\})/(12-\ell)$. This gives the displayed rational entries. Each covariance annihilates the constant edge vector, because the total of its defining function over all unordered edges is zero in every balanced partition.

On zero-sum edge vectors the adjacency matrix for sharing an endpoint has eigenvalues 8 and $-2$. Indeed the vertex-edge incidence matrix U satisfies $UU^\mathsf{T}=10I+\mathbf1\mathbf1^\mathsf{T}$, and adjacency is $U^\mathsf{T}U-2I$. Decompose into the image from zero-sum vertex vectors and the kernel of U, so the disjoint adjacency is $-I$ minus adjacency on both. A covariance row $(d,a,b)$ thus has eigenvalues $d-b+8(a-b)$ and $d-b-2(a-b)$. Substitution gives maximum eigenvalues $2/11,27/55,54/55,12/55$ for the four rows. For six numbers, sum of squares about their mean is $1/6$ of the sum of squared pair differences. The six cross indices have twelve overlapping pairs and three disjoint pairs, so
$$
 \mathbb E (S-\mu_0W)^2\le(2/11)\|w^\circ\|_2^2,\qquad
 \mathbb E D_X^2\le(81/55)\|w^\circ\|_2^2.
$$
The second constant is $2\cdot27/55+(1/2)\cdot54/55$. With four internal indices there are six pair differences, all equivalent, so $\mathbb E D_I^2\le(18/55)\|w^\circ\|_2^2$.

For $W>0$ put $t=W/(\sqrt{66}\|w\|_2)$, $z=\|w^\circ\|_2/\|w\|_2$, so $t^2+z^2=1$. The linear bound uses
$$
 \max(F,G)=F+[V-\kappa W]_+,\quad
 V=(4001/6000-1/3)(\mu_0W-S)+(\sqrt{3/2}-.817)D_X+(2/3)\sqrt{3/4}D_I ,
$$
with $\kappa=(4001/6000-1/3)\mu_0-1/6$. In the quadratic bound compare G with $aS$: change $4001/6000$ to a and $.817$ to zero. In both cases the mean leading term is bounded by $4.432624t\|w\|_2$ and $\kappa\sqrt{66}>.862$. By the covariance moments, the normalized V norms are bounded by $.968z$ and $1.960z$ respectively, and $.817\mathbb E D_X/\|w\|_2\le.992z$. The bound $\mathbb E[V-k]_+\le\min(\|V\|_{L^2},\|V\|_{L^2}^2/(4k))$ follows pointwise for positive k; use the first branch at zero.

For $t\ge.87$ use the quadratic terminal cost. Put $s_0=\mu_0W/\|w\|_2$, and $s_-=6.646t-3.134z>0$. Cauchy–Schwarz on the centered cross indicator gives $S/\|w\|_2\ge s_-$. The six centered widths have $D_X^2\le9\|w^\circ\|_2^2$, since the six disjoint cross edge indicators each have squared norm nine and centering projects orthogonally. Write $1/S=1/(\mu_0W)+(\mu_0W-S)/(S\mu_0W)$ and apply Cauchy–Schwarz to the correction. With the covariance bounds this gives
$$
 \frac{\mathbb E(D_X^2/S)}{\|w\|_2}
 \le\frac{(81/55)z^2}{6.646t}
     +\frac{1.553z^3}{(6.646t)s_-}.
$$
Use F below .87 and F' above. The following exact finite check bounds the normalized expected maximum by 4.43275 over the whole unit interval. In each closed interval $[l,u]$, use the upper endpoint for the leading term, the lower for thresholds and denominators, and round $z$ upwards. The positive tail bound is monotone in those directions.

```python
from fractions import Fraction as Q
from math import isqrt

def sqrt_up(x):
    scale=10**6
    return Q(isqrt(x.numerator*scale**2//x.denominator)+1,scale)

def tail(k,l,z):
    return min(l*z, (l*z)**2/(4*k)) if k else l*z

for j in range(50000):
    l,u=Q(j,50000),Q(j+1,50000)
    z=sqrt_up(1-l*l)
    k=Q(862,1000)*l
    base=Q(4432624,1000000)*u
    if j<43500:
        result=base+Q(992,1000)*z+tail(k,Q(968,1000),z)
    else:
        s=Q(6646,1000)*l
        low=s-Q(3134,1000)*z
        assert low>0
        q=Q(81,55)*z*z/s+Q(1553,1000)*z**3/(s*low)
        result=base+Q(37,10)*q+tail(k,Q(196,100),z)
    assert result < Q(443275,100000)
```


We also bound the two-vertex intermediates for the same choice. For an unordered pair of vertices let J be the 21 edges incident to either endpoint. Call the pair heavy if $\sum_{e\in J} w_e>4.43275\|w\|_2$. Two such pairs cannot exist: their supports intersect in at most 12 edges, so their union of indicator vectors, added with multiplicities, has squared norm at most 66. The sum of their widths would exceed $8.8655\|w\|_2>\sqrt{66}\|w\|_2$. With no heavy pair, the two-vertex costs for every partition fit 4.43275, and the expected maximum bound for G and the final cost selects a partition.

If there is one heavy pair, put its endpoints in different triples A,B and match A with B and C with D in the final contraction. To bound costs put $\|w\|_2=1$ and decompose w orthogonally as $t_0\mathbf1_J/\sqrt{21}+v$, where $t_0\le1$ and $\|v\|_2\le\sqrt{1-4.43275^2/21}<.255$. At the reference vector $\mathbf1_J$, the AB width is 5, AB-to-CD widths are all 3, and the CD width is zero. Every top merge with any bridge uses at most 29 pairs and has reference width at most 13, so its actual width is at most $13/\sqrt{21}+.255\sqrt{29}<4.43275$. No first pair inside a triple is heavy.

The AB product has reference axes of log widths $6,5,6$. These have $\Phi=12.8$. Fix a rational certificate of block shape $m^6,m^5,m^6$ with $R<m^{12.801}$ by Section 4.7. The same tiling argument gives exponent $x+y+z-4.199\min(x/6,y/5,z/6)$. Each of its three linear forms in the pair widths has coefficients in $[0,1]$, support at most 45, and value 12.801 at $\mathbf1_J$. Projecting each form orthogonally to $\mathbf1_J$ shows that its value at w is at most
$$
 12.801/\sqrt{21}+.255\sqrt{45-12.801^2/21}<4.43275 .
$$
The CD product uses the elementary exponent $x+y+z$, reference value 12 and at most 45 pairs, hence at most $12/\sqrt{21}+.255\sqrt{45}<4.43275$. The final entrywise sum fits. The selection is finite and uses squared integer or rational comparisons. If $W=0$ all axes are scalar. Since $\Xi(4.43275)^2<(83714/100000)^2$ with strict margin for the low modes, the total nonrecursive mode work has exponent $(83714/100000)M/\sqrt{u_d}+O(1)$.

Store large tables in delimited tape segments and use bottom-up sequential merge sort with logarithmically many passes. Before a budget vector's child phase move heads to their segment ends, charged to the old or new segment. Completed tables stay idle and the current table is append-only. A child only appends, accesses and discards its own top segments. Thus it never scans ancestor streams. Do local joins after the child phase and discard the vector's streams. Keep polynomial-length counters and descriptions separately by depth.

### 4.6. Total clock

At an active node let $R_d=M/\sqrt{u_d}$. Polynomially many centers, values, groups and budget vectors give $\operatorname{poly}(n,q_*)2^{(6264/10000)R_d}$ child calls via the key-width bound. Local work costs $\operatorname{poly}(n,q_*)2^{(83714/100000)R_d}$, times the entry evaluation cost. Entries cost $2^{O(s^{.500006})}\operatorname{poly}(n,q_*)$ even at a leaf, by local computation.

Set $X=(267775/100000)(6000001/1000000)s/\sqrt{\lambda}$ and $\rho=(167/1000)\sqrt2<237/1000$. For every active call $R_d\le X\rho^d$ using the edge decay from 4.2, the root edge count $3m_0ab'\le(6000001/1000000)s$ eventually, the floor bound on $u_d$, and $(267775/100000)^2>1000000/139464$. Thus the sum of the logarithm of call multiplicities above depth d and the local active-work logarithm at d is bounded, before subleading terms, by
$$
 \frac{6264}{10000}X\sum_{j<d}\rho^j+\frac{83714}{100000}X\rho^d
 \le \frac{83714}{100000}X.
$$
Here $6264/10000<(83714/100000)(1-\rho)$. At a leaf, the exponent is at most $(6264/10000)X/(1-\rho)+H+o(s/\sqrt\lambda)$ with $H\le(101/1000)s/\sqrt\lambda$ eventually. Both leading coefficients are below $1344995/100000$: the active bound uses $(83714/100000)(267775/100000)(6000001/1000000)$, and the leaf uses the same scale with factor $(6264/10000)/(763/1000)$ plus $101/1000$. All arithmetic, records and scans contribute at most $O((\lambda+\log(q_*+1))\log\lambda)+O(s^{.500006}\log\lambda)=o(s/\sqrt\lambda)$ more exponent bits. Hence each query eventually costs at most $2^{(1344995/100000)s/\sqrt\lambda}$. Since $L(n)/\lambda\to1$, the $2^{O(n/\log n)}$ residue moduli and at most $2n$ queries with TM2 simulation fit $O(2^{(269/20)n/\sqrt{L(n)}})$. The constant absorbs finite exceptional lengths.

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

For each exact complex rank decomposition of a rational tensor power, the weak Nullstellensatz solves its rational coefficient equations over $\overline{\mathbb Q}$, since an inconsistency there would persist over $\mathbb C$. The finitely many coefficients lie in a fixed finite extension K. Tensor this decomposition any number of times over K first. Then each multiplication in K costs at most $[K:\mathbb Q]^2$ scalar terms using basis multiplication, input embedding and projection onto the rational coordinate. Taking roots removes that constant, and infimizing over initial complex powers proves the rational asymptotic bound. Square and half-inner weights $(1,1,1)$ and $(2,2,1)$ give $9/4$ and $4$.

## 5. Strict comparison

Exact accepted Level 3 entry 24fc4739-7b64-40d2-869f-b251f6e412b5 has bound $2^{O(n/L(n)^{\gamma_3})}$ with $\gamma_3=\log_2(12/11)/2<1/2$. For an arbitrary f in the class proved here, take its fixed outer constant A so that $f(n)\le A2^{(269/20)n/\sqrt{L(n)}}$ eventually. Since $(269/20)L(n)^{\gamma_3-1/2}\to0$ and $\log_2(A)=o(n/L(n)^{\gamma_3})$, eventually $f(n)\le2^{n/(2L(n)^{\gamma_3})}$. This proves containment, and the single allowed prior witness $g(n)=2^{n/L(n)^{\gamma_3}}$ has $f(n)/g(n)\le2^{-n/(2L(n)^{\gamma_3})}\to0$. The claimed score is Level 4.
