# Deterministic factoring with Cauchy pivots and linear partition estimates

Let $L(n)=\log_2(n+2)$ for input bit length n. One uniform deterministic finite-alphabet Mathlib TM2 computes Nat.minFac with time $O(2^{56n/\sqrt{L(n)}})$, with canonical Computability.encodeNat on input and output. The coefficient 56 is fixed, and the outer multiplicative constant is absolute. We use a direct multiplication network and the quantitative Boolean contraction theorem.

## 1. Divisor-prefix queries

For $N≥2$ of length n, try factor lengths $k=2,\ldots,\lceil n/2\rceil$. For each k count pairs $xy=N$ with x of exactly k bits and y of at most $n-k+1$ bits. The latter bound holds for every divisor x of length k because $x≥2^{k-1}$ and $N<2^n$. A composite N has a proper factor $≤\sqrt N$, so at least one query succeeds, and if none succeeds return the prime N. At the first successful k, find the least such x by high-bit prefix tests within that length, retaining a zero next bit exactly when its count is positive. A positive count always leaves an extension. The least factor greater than one is prime. Every pair contributes at most one count for its x, so the ring $\mathcal R=\mathbb Z/(2^{n+1})\mathbb Z$ recovers the count exactly. The length and prefix tests together use at most 2n queries. Return 2 and 1 separately at inputs zero and one.

## 2. A fused multiplication network

Let $h_1=1+\lceil\log_2(n+2)\rceil$ and $b_{max}=\lfloor\log_2 h_1\rfloor$. Choose the least $J=2^\alpha3^\beta$ with $\alpha≥1$, $1≤\beta≤b_{max}$ and $h_1J^2≥(h_1+1)n$. Enumerate β and find each minimum α by integer tests. Then $J^2=(1+o(1))n$. Indeed $θ=\log_2 3$ is irrational by unique factorization. For any fixed $δ>0$, pigeonhole on fractional parts of $0,θ,\ldots,mθ$ with $m>1/δ$ gives a positive d whose distance $η$ from an integer is in $(0,δ)$. The first $1+\lfloor1/η\rfloor$ multiples of $dθ$ have circular gaps at most η, since they progress by $η$ or $-η$ modulo one. Translating all their indices by one makes the corresponding β positive. For sufficiently large n these finitely many β occur below $b_{max}$, and their powers of 3 are small enough that the restriction $\alpha≥1$ leaves the nearby choices. Thus the multiplicative gap is at most $2^δ$ eventually for each δ. The lower square threshold and $h_1\to\infty$ prove the claim. Split the factors of J into two integers a,b for the transform layout. Assign every prime factor 2 or 3 to the smaller product, so their ratio remains at most 3 and both are $O(\sqrt J)$. These operations use binary integers.

Let $w_0=\lceil(n+1)/(J-1)\rceil$ and $B=2^{w_0}$. For a query of length k, allocate $\lceil k/w_0\rceil$ potential digits to x and $\lceil(n-k+1)/w_0\rceil$ to y. Their sum is at most $\lceil(n+1)/w_0\rceil+1≤J$. Pad to J slots, with local bit checks for both bounds, the top bit of x and the queried prefix. Put $t=J$, $M=2^{2t}-2^t+1$, $\mathcal S=\mathbb Z/M\mathbb Z$ and $\omega=2^6$ there. The modulus is odd and prime to 3 since t is even; J is a unit. The factorization of $2^{3t}+1$ gives $2^{3t}=-1$ in the ring, hence $\omega^J=1$ and $\omega^{J/2}=-1$. Also $w=\omega^{J/3}=2^{2t}=2^t-1$ satisfies $1+w+w^2=0$.

For $0<k<J$, if the two-adic valuation v of k is below that of J, shifting $\sum_{j<J}\omega^{kj}$ by $J/2^{v+1}$ multiplies it by $-1$, so it vanishes. Otherwise use the three-adic valuation v of k, below that of J, and shift by $J/3^{v+1}$. This multiplies the same sum by w or $w^2$. Thus the sum equals each of its products by $w,w^2$, so three times the sum is zero. Invert 3 to conclude zero. These identities for $\omega$ and its inverse prove Fourier inversion after multiplying by $J^{-1}$. After pointwise products the inverse is cyclic convolution by the same identity. Padding makes it ordinary convolution, whose coefficients are at most $J(B-1)^2<M$ eventually since $w_0≤J(1-1/(h_1+1))+O(1)$ and $2w_0+\log_2 J<2J-1<\log_2 M$ eventually. An exact check may use trial division for the finitely many exceptional sizes. Hence canonical residues recover the actual coefficients.

Introduce a length-J vector $c=(c_0,\ldots,c_{J-1})$ of integer carries, each in $0,\ldots,J(B-1)$, fixing $c_0=0$ and reading $c_J=c_0$. Here B is the digit base used only in this section. Let $d_j$ be digit j of the publicly known N, with zero high digits. The ordinary convolution coefficients $a_j$ give $xy=N$ exactly when the equalities
$$
 a_j+c_j=d_j+B c_{j+1}\qquad(0\le j<J)
$$
hold for some such vector. For given operand digits there is at most one vector, since each next carry is determined by the equation starting from $c_0=0$. Conversely the usual integer carry computation has $c_j\le J(B-1)$ by induction from $a_j\le J(B-1)^2$ and $(B-1)+(B-1)^2=B(B-1)$. If $xy=N<B^J$, it produces the stated digits and zero final carry. In the other direction, summing the equations weighted by $B^j$ telescopes and gives $xy=N$. This also proves uniqueness with the specified cyclic endpoint convention.

The same equations hold over the integers if they hold modulo M. Indeed the absolute value of the difference between their two sides is below $2JB^2$, and eventually $2JB^2<M$ from $w_0\le J(1-1/(h_1+1))+O(1)$, which gives $2w_0+\log_2 J+1<2J-1<\log_2 M$. Exceptional smaller sizes may use trial division. Write $\widehat f_k=\sum_{j<J}f_j\omega^{jk}$ for the invertible transform from above. It maps the cyclic shift $c_{j+1}$ to $\omega^{-k}\widehat c_k$ and maps convolution to a pointwise product. Thus the integer equations are equivalent to the frequency checks
$$
 \widehat x_k\widehat y_k=\widehat d_k+(B\omega^{-k}-1)\widehat c_k
 \qquad (0\le k<J)
$$
in the odd transform ring. This equivalence uses the invertibility of the whole transform and no division by the coefficient $B\omega^{-k}-1$. The transforms of $d$ and the powers of $\omega$ can be computed directly in polynomial binary time, including for each gate that uses them.

Make one gate per $r<a$ on the first side and one per $u<b$ on the second side of a bipartite graph. For $j=r+as$ and $k=u+bv$, using $0\le s,u<b$ and $0\le r,v<a$, the residue $\omega^{jk}$ is $\omega^{asu+ru+brv}$, since the omitted term is a multiple of J. The first gate r enumerates the digits of all three vectors $x,y,c$ at its own positions $r+as$, checking the operand bounds, prefix, top bit and padding, and checking the carry bound and the fixed $c_0$. For each vector it sums its digits against $\omega^{asu+ru}$ for each u and checks its outputs against the corresponding three fields on the $r,u$ wires. The gate's entry is the number of local choices of these digits that pass its checks, computed modulo $2^{n+1}$. Distinct first gates use disjoint digit variables. The middle gate u sums each family from its a inputs, multiplying the r-th partial field by $\omega^{brv}$ for every v to get all three transforms at $u+bv$. It checks the displayed frequency identity for these frequencies. Each field has its unique canonical $2J$-bit representation in the transform ring. Summing the product of the gate entries over all wire fields amounts by distributivity to summing over both operand and carry digits. Every successful factor pair has its unique carries and transmitted fields, so the contraction in $\mathbb Z/2^{n+1}\mathbb Z$ has canonical residue the exact count, which is at most $2^n$.

The root is now a complete bipartite graph of two gate families with precisely $6J$ parallel Boolean edges at each pair, three fields of $2J$ bits each. There are $6J^2=(6+o(1))n$ edges and all degrees are $O(J^{3/2})=O(n^{3/4})$. An entry of an original gate costs $2^{O(J^{3/2})}$ bit time and polynomial space, since its possible free digits use at most $O(J^{3/2})$ bits altogether, and every validation and arithmetic operation on a choice costs polynomial time and space. The graph and gate descriptions are computed in polynomial time. The power-of-two count ring and the odd transform ring are separate.

## 3. Deterministic contraction and the bit model

We specialize OpenAI's deterministic packet deformation and charge fixed-tape operations for the scalar case. [Pinned Appendix D proof](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/quantitative-contraction.tex).

Simulate each of the fixed tapes by two TM2 stacks, holding the symbols left of the head and those at or right of it, each nearest first. A vacant top reads blank. A right move replaces the current symbol and pushes it onto the left stack. A left move writes the current symbol and pushes the popped left symbol, or blank, onto the right stack as the new head. Stationary writes change the right top. These use a bounded number of instructions with finitely many labels and finite control. Pop the Boolean input in least-significant-bit order. Push the binary output most significant bit first after stripping high zeros. Empty work stacks, restore the initial internal state with load and halt in the Mathlib haltList configuration with identity Boolean encodings. I/O and cleanup cost at most a polynomial multiple of tape time. Section 4 accounts for all tape accesses.

## 4. Proof of the contraction bound used in Section 3

This is a reconstruction of the method in the cited Appendix D specialized to scalar coefficients and the present two-layer graph. Write $s=n$, $\lambda=\lceil\log_2 s\rceil$, and $H=\lceil s/(2\lfloor\sqrt{\lambda}\rfloor)\rceil$. All assertions below are for sufficiently large $s$. The finite set of earlier lengths can be handled by directly enumerating candidate factors. The cutoff for the algorithm can equivalently be implemented by testing the relevant integer parameter inequalities and falling back to trial division if any fails.

### 4.1. Arithmetic and recursion parameters

Let $e=4\lambda$. Enumerate monic binary polynomials of degree e and test divisibility by all monic polynomials of positive degree at most $e/2$. Finite-field existence and $2^{O(e)}$ work give an irreducible. Lift its coefficients to an integer polynomial f and set
$$
 \mathcal O=\mathbb Z_{(2)}[U]/(f),\qquad F=\mathbb Q[U]/(f),\qquad \mathcal O_p=\mathcal O/(2^p).
$$
Here $\mathbb Z_{(2)}$ allows odd denominators and irreducible monic reduction makes F a field. In the degree-$e$ coefficient basis, the minimum coordinate valuation $\nu$ is additive on products by reduction of normalized factors to the field modulo two. An element of valuation zero is a unit, by the determinant of its multiplication matrix modulo two. Arithmetic in $\mathcal O_p$ uses monic reduction and lifts modular inverses by $x\gets x(2-ux)$. These operations have polynomial bit cost. The $2^e$ binary coordinate vectors give points with pairwise unit differences for Lagrange interpolation.

A call at depth d carries a bipartite tensor network with M edges, desired precision p, and tensor entries given by algorithms. The two sides are called old and new, including at the root where they are the first and middle gate families. Each tensor description records the precision at which it was created; later it supplies the canonical residues of the coordinates of precisely that original precision, evaluated from its original stored description. When the same tensor is reused at greater working precision, the same coordinate integers are used, without changing which lifts they represent in $\mathcal O$. This preserves the old contraction modulo the old precision. The root tensors have precision $n+1$, scalar residues computed by the gate procedures. Isolated vertices may be directly multiplied into the value of the remaining network. Their entry evaluation obeys the same cost bound as the other vertices below.

At a call with $M\le H$, enumerate the $2^M$ bit assignments and sum their tensor products in $\mathcal O_p$. Otherwise let $r=12$, $\epsilon=69732/1000000$ and set
$$
 u_d=\lfloor\epsilon\lambda2^{-d}\rfloor,\quad
 a_d=\sum_{j=0}^d(u_j+\tau),\quad \tau=16\lceil\log_2(\lambda+2)\rceil,\quad
 a_{-1}=0,\quad B_d=2^{a_d},\quad Q_d=r^{2u_d}.
$$
Every child has at most $(167/1000)M$ edges. All degrees are $O(s^{3/4})$ and the degree on the new side below the root is at most $2B$ from the parent. The weaker $M\le Cs4^{-d}$ and the active cutoff $M>H$ give $d\le(\log_2\lambda)/4+O(1)$. $\lambda2^{-d}\ge c\lambda^{3/4}$, so $u_d\to\infty$ uniformly and $u_d\le M$ eventually. In particular $u_d\ge(6973/100000)\lambda2^{-d}$ eventually since $69732/1000000>6973/100000$. Write $a=a_d$, $B=B_d$, $Q=Q_d$. The sum gives $a\le2\epsilon\lambda+O((\log(\lambda+2))^2)$, so $B=O(s^{.140})$. Label words have only $u_d$ coordinates, since no active center uses any higher bit. Using $\log_2 12<358497/100000$ by $12^{100000}<2^{358497}$ gives $\epsilon\log_2 12<.24999$, hence $T=O(s^{.24999})$ and $Q=O(s^{.49998})$. The degree and packing estimates close inductively by the child edge count below.

### 4.2. One-sided labeling and port packing

Put $T=r^{u_d}=\sqrt Q$ for the number of possible words. At the root assign both sides' gates across these words as evenly as possible. Each label-pair load is $N_{\xi,\eta}=6J A_\xi U_\eta$ with $A_\xi=a_{\mathrm{FFT}}/T+O(1)$, $U_\eta=b_{\mathrm{FFT}}/T+O(1)$, where $a_{\mathrm{FFT}},b_{\mathrm{FFT}}$ denote the transform dimensions. The absolute deviations from $M/Q$ are $O(s^{3/4}/T+s^{1/2})$, so their L1 sum is $O(Ts^{3/4}+Qs^{1/2})=o(M)$, since both powers have exponent below one.

For a nonroot call assign the labels of all old-side vertices by greedy minimum-load placement in the T words, with load equal to summed degree. Starting with zero loads, the spread is then at most the maximum degree $\Delta_{\rm old}=O(s^{3/4})$, since assigning a vertex only raises a minimum by at most that amount. Write $m_\xi$ for the final old-side load at word $\xi$. Choose labels on the other side by conditional expectation with respect to independent uniform words. The conditional mean $\bar N_{\xi,\eta}=m_\xi/T$ for the resulting pair count at the start of that process differs from $M/Q$ by at most $\Delta_{\rm old}/T$. Let $\Delta_{\rm new}$ be the maximum regular degree on the other side. If $v_{\xi,w}$ is the number of edges into an other-side vertex $w$ from old-side word $\xi$, independence gives
$$
 \mathbb E\sum_{\xi,\eta}(N_{\xi,\eta}-\bar N_{\xi,\eta})^2
 \le\sum_{\xi,w}v_{\xi,w}^2\le M\Delta_{\rm new}.
$$
Indeed $N_{\xi,\eta}=\sum_w v_{\xi,w}[\mathrm{word}(w)=\eta]$, so its variance is a sum of $v_{\xi,w}^2(1/T)(1-1/T)$, and summing over $\eta$ contributes at most one. Assign each remaining word by choosing the option that minimizes the conditional mean of this same sum of squares, leaving the previously fixed values unchanged. The current mean is the average over the options, so the resulting realized squared error V is at most $M\Delta_{\rm new}$. Exact evaluation is polynomial by expanding each squared load and enumerating pairs of weighted incidences. Each conditional probability is a rational with denominator at most $T^2$, and there are polynomially many words and pairs. In particular
$$
 \sum_\gamma|N_\gamma-M/Q|\ \le\ \sqrt{QV}+T\Delta_{\rm old}=o(M)
$$
since $B^2 Q=O(s^{.77998})$ and $T\Delta_{\rm old}=O(s^{.99999})$. All estimates are uniform on active calls since $M>H$.

Partition the Q ordered labels into their classes of unordered symbol pairs in all coordinates, each class having $k\le2^{u_d}\le B$ orientations. Within each class pad every orientation to its class maximum load rounded up to a multiple of B, denoting the resulting per-orientation load by $P(\gamma)$. At the root the total padding excess is bounded by $BQ+O(Ts^{3/4}+Q s^{1/2})=o(M)$, using the maximum-deviation bound above for every class. At a nonroot call the excess is bounded by
$$
 BQ+2\sqrt{BQ V}+2T\Delta_{\rm old}=o(M).
$$
For this estimate, within a class, the maximum-to-average difference of the deviations from $\bar N$ is at most twice the square root of the sum of their squares in that class. After multiplying by that class's k orientations and summing, apply Cauchy–Schwarz and $\sum k^2\le BQ$. The corresponding bias per orientation is at most $2\Delta_{\rm old}/T$. Rounding adds at most BQ. All three terms are $o(M)$ by the exponents already given. Consequently both
$$
 \sum_\gamma P(\gamma)=(1+o(1))M,\qquad
 \sum_\gamma|P(\gamma)-M/Q|=o(M)
$$
hold uniformly. Use $B/k$ slots per orientation in each packet of B slots, possible since every padded per-orientation count is a multiple of B. Each differing coordinate fixes which symbol is on the first side when the slot bit is zero, with the opposite convention on the second side. The equal-pair bits and all bits from $u_d$ to $a_d-1$ freely index those copies. Only coordinates below $u_d$ are used at any active center. Corresponding edge ends occupy the same slot. This packing preserves the complete port routing and has polynomial construction cost.

At a child, all retained vertices of one group comprise its old side, and new packet vertices comprise its new side. The latter have at most $2B$ ports and no old vertex gains degree. The regular-port marginal sum for any coordinate, symbol and side is at most $M/r+o(M)$ by the total label-load deviation above. Therefore the child edge count is at most $2M/r+o(M)<(167/1000)M$ eventually. All bounds are uniform, since the active child inputs at each step of the induction have $M>H$.

### 4.3. An integral interpolation description

Use $S=\{-B,\ldots,B-1\}$, $\chi(T)=\prod_{t\in S}(T-t)$ and $\alpha=2^{2a+2}$. Within one packet put
$$
 W_{xy}(T)=\frac{\chi(T)}{\chi'(0)(T-y+x)}
$$
for row and column slots x and y, restricted to real ports, and use zero between packets. The indicated linear factor cancels, so this is a degree-$2B-1$ polynomial. At zero the packet matrices are identities. Sum the contraction over weights $k=0,\ldots,M$ of the shared port vector. For $k>M/2$ complement both Boolean vectors and feed each original tensor the complemented tuple. In either case use $h=\min(k,M-k)$. Write A and C for the lifted row and column tensor products with this choice of inputs. Interpolate the slice
$$
 F_h(T)=\sum_{|Y|=|X|=h} A(Y)C(X)\prod_{x:Y_x=1}(W(T)X)_x .
$$
At zero the product checks containment of the one-support of Y in that of X, which is equality at equal weight. Thus each original assignment is counted once in its k slice. The degree is at most $h(2B-1)\le M(2B-1)/2$. No enumeration of all port assignments is needed. To evaluate a slice at a supplied T, temporarily drop the weight restrictions and multiply each old tensor entry by $U^{|Y_v|}$ or $V^{|X_v|}$ for the port tuple of its vertex. Compute the resulting scalar for $(M+1)^2$ pairs of interpolation points, unit-separated as in 4.1. Extract the coefficient of $U^hV^h$ by bivariate interpolation over $\mathcal O_{p_t}$, since both degrees are at most M. Each evaluation uses 4.4, with exactly the same child graph. Its row factor is 1 when $Y_x=0$, and $(W(T)X)_x$ otherwise. This changes no mode weights or sources.

At $t+\alpha z$ each noncenter numerator factor contributes $2^{\nu(t-q)}$, whose product for $q\ne t$ is the two-part of $\chi'(0)$ because S is a complete residue system modulo $2B$. If the canceled factor is not the center factor, the latter supplies $\alpha z$ and covers the missing valuation (at most a). Hence the W entries and the slice coefficients are integral. Compute them modulo the working precision by dividing out these known powers and inverting odd parts only. The raw, uncanceled ratio $\chi(T)/\chi'(0)$ uses all those factors and has valuation at least $2a+2$.

At each nonzero t put $i=\nu(t)$, choose $g=\lceil M/(2(u_d-1))\rceil$, multiplicity $q_t=g\max(0,u_d-i)$, and $D_t=B/2^i$. For $0\le i<u_d$ there are exactly $B/2^i$ centers of valuation i in this residue grid. Hence the total degree of the Hermite constraints is
$$
 \sum_{t\ne0}q_t
 =Bg\sum_{i=0}^{u_d-1}(u_d-i)2^{-i}
 =Bg(2u_d-2+2^{1-u_d})>BM .
$$
The last inequality uses the chosen g. The geometric identity follows by summing the finite geometric series and its first moment. Thus the degree allowance exceeds every slice degree. Also $q_t\le gu_d\le 3M$ for $M\ge u_d\ge2$, by $g\le M/(2(u_d-1))+1$. The local precisions are
$$
 p_t=p+6gD_t+3M(2a+2)\qquad(q_t>0).
$$
We next show how these suffice to recover $F_h(0)$ modulo $2^p$, when the coefficients of $F_h(t+\alpha z)$ are known modulo $2^{p_t}$ for all positive multiplicities.

Put $E_t(T)=\prod_{q\ne0,t}((T-q)/(t-q))^{q_q}$ over the grid. Hermite recovery is
$$
 F_h(0)=\sum_{t:q_t>0} E_t(0)
 \Big[F_h(t+\alpha z)/E_t(t+\alpha z)\Big]_{<q_t}\Big|_{z=-t/\alpha}.
$$
With $0,-t/\alpha$ replaced by $T,(T-t)/\alpha$, the right side has the prescribed jets, because the other terms vanish to the required order. Its degree is below $\sum q_t$, so it is the unique interpolant. Each local factor of the divisor is $1+\alpha z/(t-q)$ to a power, integral with constant one, so the quotient loses no precision.

For t of valuation i, the valuation of $E_t(0)$ is bounded below by $-6gD_t$. To see this, points q of smaller valuation contribute zero to the valuation difference $\nu(q)-\nu(t-q)$. For $1\le j\le a-i$, there are $D_t/2^j$ points q with valuation $i+j$, all having $\nu(t-q)=i$; likewise there are $D_t/2^j$ points with $\nu(t-q)=i+j$, all of valuation i. These counts follow from the complete residue grid. The other points contribute zero, so the exact sum is
$$
 D_t\sum_{j=1}^{a-i}\frac{j}{2^j}\bigl(q(i+j)-q(i)\bigr)\ge -gD_t\sum_{j\ge1}j^2/2^j=-6gD_t ,
$$
where $q(k)=g\max(0,u_d-k)$. Evaluating the truncated quotient at $-t/\alpha$ loses at most $3M(2a+2)$ additional powers of two. The stated precision covers the sum of those losses. Perform reconstruction in F with polynomial bit cost, since the displayed products and powers have polynomial size and degree and a product of all denominators has polynomial bit length. The result differs from $F_h(0)$ by an element of $2^p\mathcal O$, so cancel powers and reduce odd denominators. Interpolate each local polynomial from $h(2B-1)+1<s^4$ residue-distinct points as above.

More precisely than a mere polynomial-in-s bound, for a depth-d call the input precision satisfies $p=O(s\lambda^2 2^{a_{d-1}})$ uniformly. The root has $p=n+1$ and $a_{-1}=0$. At later depths sum the at most $O(\log(\lambda+2))$ earlier increments $6gD_t+3M(2a+2)$. Here $g\le3M/u_d=O(s)$ when assigned, every earlier $D_t\le2^{a_{d-1}}$, and $a=O(\lambda)$ throughout. This proves the stated estimate using just $\log(\lambda+2)=O(\lambda)$.

For active t we have $i<u_d$, and in particular $D_t=B/2^i\ge2^{a_d-u_d}=2^{a_{d-1}+\tau}$. The ratio of the inherited precision to $MD_t/u_d$ is at most $O(\lambda^{7/2}2^{-\tau})$, since $M>H\ge s/(2\sqrt{\lambda})$ and $u_d=O(\lambda)$. The ratio of $3M(2a+2)$ to that same target is at most $O(\lambda^2 2^{-\tau})$. Both tend to zero uniformly by $2^\tau\ge(\lambda+2)^{16}$. Thus the leading precision still comes only from $6gD_t$, even though each increase in a now uses $u_d+\tau$ rather than $2u_d$. As $u_d\to\infty$ and $M/u_d\to\infty$ uniformly, $g=(1+o(1))M/(2u_d)$ and eventually $p_t\le(3001/1000)MD_t/u_d$. In particular the precisions remain polynomial in s.

### 4.4. Recursive evaluation at each center

Fix a center t of positive multiplicity, put $i=\nu(t)<u_d$, $D=B/2^i$, and evaluate at one point $T=t+\alpha z$. Label each old vertex by its symbol at coordinate i, thereby giving r groups. The packet entries between ports in the same group are kept directly. The matrix at $t$ has no other entries: a surviving pair has $y-x=t$, an integer of valuation i, and therefore its two slot indices have opposite bits at i. The orientation convention for a differing symbol pair makes these ports members of the same group. A packet with equal symbols in that coordinate has only local entries.

For each packet with differing labels, consider one crossing submatrix on rows and columns whose bit i has the same fixed value. Use all $B/2$ slots with that bit as virtual pivot positions, even if their ports are padded. List them as $z_b=\eta 2^i+r+2^{i+1}n$, where $b=2^i n+r$, $0\le r<2^i$, and $\eta$ is the fixed bit. Use row and column pivot $z_b$ at step b. For any x,y in this submatrix, $\nu(T+x-y)=\min(i,\nu(x-y))$, with $\nu(0)=+\infty$. The Cauchy residual before pivot b is
$$
 C_b(x,y)=\frac1{T+x-y}\prod_{l<b}
  \frac{(x-z_l)(z_l-y)}{(T+x-z_l)(T+z_l-y)}.
$$
Subtract $C_b(x,z_b)C_b(z_b,y)/C_b(z_b,z_b)$ to get the next residual: cancel common row and column factors and cross multiply the four linear denominators. Each pivot is nonzero, and the last residual vanishes since every column is a pivot. Thus the entry of W is the sum of terms with row coefficient $(\chi(T)/\chi'(0))C_b(x,z_b)$ and column factor $C_b(z_b,y)/C_b(z_b,z_b)$.

For a fixed row x, in each ratio $(x-z_l)/(T+x-z_l)$ a different lower residue modulo $2^i$ contributes valuation zero. In x's own residue the numerator is a difference of multiples of $2^{i+1}$ and the denominator has valuation i. The earlier pivots in that residue have consecutive high indices starting at zero and their count is either $n$ or $n+1$. Consequently the product of the row ratios has valuation at least $n+\nu(n!)$: the product of that many consecutive integer differences is divisible by the corresponding factorial, or is zero. The column ratios have the same bound. At the pivot itself both bounds are equalities because its residue has precisely n earlier pivots and its high index is n. Hence
$$
 \nu(C_b(z_b,z_b))=-i+2(n+\nu(n!)),\qquad
 \nu(C_b(x,y))\ge-i+2(n+\nu(n!)).
$$
The normalized column factor is integral. The row coefficient gains at least $2a+2$ from $\chi(T)/\chi'(0)$. Since $n<2^{a-i-1}$ and $\nu(n!)=n-\operatorname{popcount}(n)$, its valuation is at least $4(n+1)$. Factor powers before inversion or coefficient reduction. Products over at most B positions have polynomial bit cost.

Introduce one variable per pivot and bit class, with weight $4(n+1)$, representing the sum of normalized column factors times real column bits. It is sourced in their group and affects only crossing rows in the other group. There are $2^{i+1}=2B/D$ such variables per weight per packet. The row factor is affine or one. Omit variables and then tuples at total weight at least $p_t$ by divisibility. Same-group entries still use W directly.

For each admissible tuple and each group g, form one child. Put all old vertices of group g on one side, keeping their port incidences within the child. Make one new vertex on the other side per packet, carrying the incidences for the real row and column ports of g in this packet. Give that packet tensor the coefficient of the target monomial in the product of affine factors for the row ports of g, keeping local column bits as arguments. Multiply this coefficient by $\prod_{Z:\,\mathrm{source}(Z)=g}L_Z(X)^{\beta_Z}$ for the packet's source variables. A positive exponent with no source column gives zero; the empty product is one. Distributivity gives the contraction at T modulo $2^{p_t}$ as the sum over admissible tuples of products of the r child contractions. Specifically, coefficients in the independent row factors separate by target group and packet, while every substituted variable depends only on source column bits in its packet. After this separation, the old tensors and the new packet tensors factor across groups, and all old port-bit assignments are summed exactly once in the group product. This argument proves exactness of the recursion by induction from the leaf contractions and Hermite recovery.

The size and degree bounds for children were established in 4.2. A packet tensor entry can be evaluated by enumerating term selection in the product of at most B row factors. There are only polynomially many candidate terms per factor, since all parameters and precisions are polynomial in s. For each selection check the exponent tuple and accumulate the coefficient in the finite ring. This costs $2^{O(B\log s)}$ bit time and polynomial space. The remaining powers are evaluated by repeated squaring. The packet entry uses its own creation data with no calls to old tensors. A retained tensor records one wrapper for its new bit complement, weight factor and creation precision. A chain of at most the recursion depth applies the wrappers with their recorded modular reductions and lifts around a single evaluation of its base entry. Each wrapper is polynomial work, so no exponential entry costs compose. The total number of vertices and descriptions along any path is polynomial, because there are polynomially many ports and packets generated at each of $O(\log\lambda)$ depths.

### 4.5. Evaluating mode tuples with shared group tables

Fix one interpolation center and value. Partition all modes by the unordered pair $e=\{g,h\}$ consisting of their source and target groups. Every mode has such a pair since local contributions do not use modes. The number of modes of each weight on a fixed pair is at most
$$
 N_*=\frac{40001}{10000r^2}\frac{M}{D}
$$
eventually, uniformly over every active call. To see this, in the packing write $P(\gamma)=P_{\mathcal C(\gamma)}$. We have
$$
 \sum_\gamma |P(\gamma)-M/Q|
 \le \sum_\gamma |N_\gamma-M/Q|+\sum_\gamma(P(\gamma)-N_\gamma)=o(M).
$$
Both terms are $o(M)$ by the real-load deviation and padding estimates in 4.2, which cover the root and every descendant. For a specific unordered pair of distinct symbols in coordinate i, exactly $2Q/r^2$ of the ordered label pairs carry those two symbols in that coordinate. Thus the packets with those symbols have at most $(2/r^2+o(1))M$ padded slots in total. Each packet has B slots and at most $2B/D$ variables per weight. Multiplying these bounds gives the asserted $N_*$.

Enumerate vectors $(b_e)_e$ of nonnegative integers indexed by the $\binom r2=66$ pairs, with sum less than $p_t$. This is a polynomial number of vectors since $p_t$ is polynomial and r is fixed. A pair label encodes exactly the component of a mode tuple on e with total weight $b_e$. For each e compute the exact number $A_e$ of such components. For weights $w_1,\ldots,w_k$ on e, use the integer table counting suffix completions
$$
 C_{j,h}=C_{j+1,h}+C_{j,h-w_j},\qquad
 C_{k+1,h}=[h=0],
$$
where the second term is zero at negative remaining weight. The first term sets exponent j to zero and the second removes one copy of its weight. This table has polynomially many entries, each of polynomial bit length because all exponents are at most $p_t$ and k is polynomial. A component can be unranked from its index by fixing each exponent in increasing order and skipping the block of $C_{j+1,h-mw_j}$ completions for each candidate exponent m until the index falls in the selected block. This uses polynomial bit time and space per label. If any $A_e$ vanishes, skip the vector. Otherwise give e width $c_e=\lceil\log_2 A_e\rceil$ and set every use of a label with index at least $A_e$ to weight zero.

For one budget vector, compute for each group g the table indexed by the labels of its $r-1$ incident pairs. Given a table key, unrank those labels to obtain all modes incident to g and compute the corresponding child contraction from 4.4. No mode off these pairs appears in the child's description or value. The network on the r group vertices with pair labels and these unary tables has value equal to the sum of products of children over all global tuples of precisely the specified pair weights. Each admissible tuple appears for exactly one budget vector. Summing the network values over the vectors therefore gives the interpolation value modulo $2^{p_t}$.

For a pair with $b_e>0$, the generating series at any $\theta>0$ bounds $A_e$ by
$$
 \exp\left(\theta b_e+N_*\sum_{j\ge1}-\ln(1-e^{-4\theta j})\right)
 \le \exp\left(\theta b_e+\frac{1645N_*}{4000\theta}\right).
$$
The bound on the logarithm sum follows by expansion into $\sum_{h\ge1}1/(h(e^{4\theta h}-1))$ and then $(1/4)\sum h^{-2}/\theta<1645/(4000\theta)$, bounding the tail after the first 100 terms by the integral $1/100$. The exact rational $\sum_{i=1}^{100}1/i^2+1/100$ is less than $1645/1000$ by integer addition and comparison. This check can use denominator $(100!)^2$. For $b_e=0$, $A_e=1$. Optimize at $\theta=\sqrt{1645N_*/(4000b_e)}$ in the positive case. For any set of k pairs, summing widths and using Cauchy–Schwarz and $\sum b_e<p_t\le(3001/1000)MD/u_d$ gives
$$
 \sum_{e\text{ in the set}} c_e
 \le k+\sqrt{k\,\Xi}\,\frac{M}{\sqrt{u_d}},
 \qquad
 \Xi=\frac{4(1645/1000)(40001/10000)(3001/1000)}{4(6931/10000)^2\,12^2}.
$$
Here $\ln 2>6931/10000$, from the first four terms of $2\sum_{j\ge0}(1/3)^{2j+1}/(2j+1)$, obtained by integrating $2/(1-z^2)$ from 0 to $1/3$. We have $11\Xi<(1773/1000)^2$ by rational arithmetic. Thus each group table key has width at most $11+(1773/1000)M/\sqrt{u_d}$.

For the r-vertex mode network we use an exact rectangular multiplication routine. Section 4.7 gives square rational asymptotic rank exponent at most $9/4$. In particular there is a fixed square certificate with side $m≥2$ and rank $R^{1000}<m^{2251}$. Its three rational coefficient arrays $\alpha,\beta,\eta$ satisfy
$$
 \sum_{a=1}^R\alpha_{a,i,j}\beta_{a,k,l}\eta_{a,u,v}
 =[i=u][l=v][j=k]
$$
for every six indices. In particular $R\ge m^2$ by flattening in the output index, since the different output entries have disjoint nonempty monomial supports. A deterministic finite search obtains the certificate by enumerating binary encodings of $m,R$ and the three arrays in length-then-lexicographic order and testing the integer inequality and all coefficient equalities. This search has finite absolute cost independent of n by the theorem. One can perform it afresh and charge its full constant time.

With a common positive denominator E, clear each array by multiplying by E. For a square of dimension $m^j$, recursively apply those three integer arrays to blocks, then the resulting output is $E^{3j}$ times the exact product. This follows by induction on j from the displayed coefficient identity and ordinary scalar multiplication at the leaf. Carry out this computation on integer polynomial-coordinate lifts in $\mathbb Z[U]/(f)$. This is the same algebra used for entries modulo $2^{p_t}$ in 4.1, with the reduction modulo $2^{p_t}$ deferred. Divide every coordinate result exactly by $E^{3j}$ and reduce it modulo $2^{p_t}$, recovering the correct matrix over $\mathcal O_{p_t}$ without using any inverse of E in that ring. All coefficient integers in the computation have polynomial bit length: $j=O(n+1)$, the fixed linear arrays at each level multiply the maximum magnitude by constants, and $p_t$ is polynomial. At the leaf a single coordinate-polynomial multiplication and monic reduction can increase bit length by at most a polynomial in $e+p_t+n$, since it operates on degree below $2e$ and uses binary integer coefficients for f. Modulus reduction at the end and exact division use polynomially many bit operations per entry.

Process each square recursion on a fixed number of tapes. Sort coordinate indices in recursive block order, interleaving their base-m digits from the most significant end. Each child operand is a fixed linear combination of parent blocks, obtained by aligned sequential scans. Compute one child, combine its returned entries into the current output with scans, then prepare the next one. Only the current node's delimited segments are accessed and large heads return to their segment ends before recursion. Work at each node is polynomial in n times the square of its dimension, because m and R are constants. The recurrence with R children of dimension divided by m has total cost $\operatorname{poly}(n)S^{2251/1000}$ on square dimension S, including the possible extra logarithmic factor if $R=m^2$.

For a product with dimensions $A,B,C$ equal to powers of two (input shapes $A$-by-$B$ and $B$-by-$C$), tile all three by squares of side $S=m^j$, the smallest such power at least $\min(A,B,C)$. Pad incomplete tiles by zeros. There are $O(ABC/S^3)$ triples of blocks, since $S\le m\min(A,B,C)$. Their work, including all squared input and output tile volumes, is
$$
 \operatorname{poly}(n)\frac{ABC}{\min(A,B,C)^{749/1000}} .
$$
This bound also covers writing the padded inputs and outputs, since $A,B,C$ are each at least their minimum. Implement the tile requests as tagged streams: for each block triple request the entries of its two operands, sort by source key, merge with the source streams, then sort by triple and local index. Process the pairs of square operands in that order, and emit partial outputs tagged by destination and shared block index. Sort by destination and add all partial entries there. The number of records is polynomial in n times the total squared tile volume, and bottom-up merge passes on fixed tapes cost polynomial per record, with all record lengths and logarithms of stream sizes polynomial. No random access to the source matrices is charged as a single step.

In logarithmic dimensions $x,y,z$, rectangular multiplication thus costs $\operatorname{poly}(n)2^{x+y+z-(749/1000)\min(x,y,z)}$. Each of x,y,z below is a sum of widths of a disjoint set of pairs. For sets with counts $k_1,k_2,k_3$, the weighted form of the Cauchy–Schwarz width bound gives logarithmic cost, up to a constant, at most
$$
 \sqrt{\Xi\bigl(k_1+k_2+k_3-(936999/1000000)\min(k_1,k_2,k_3)\bigr)}\ M/\sqrt{u_d}.
$$
In fact $x+y+z-(749/1000)\min(x,y,z)$ is the maximum of three linear combinations, each multiplying one coordinate by $251/1000$ and others by 1. For any such combination, sum the weighted $c_e$ bounds before Cauchy–Schwarz, so the sum of squared weights is the total count minus $936999/1000000$ of the discounted count. The additive ceilings cost at most the number of pairs. This estimate covers all table entry outputs as well.

For the final contraction, Section 4.7 supplies a fixed certificate for axes $m^2,m,m^2$ with $m$ a power of two and $m^4\le R<m^{4001/1000}$. Search, lift coefficients and scan blocks as above. At scale S the node scans $O(S^4)$ entries and recurses on R blocks at scale $S/m$. Tile axes $A,B,C$ by blocks $S^2,S,S^2$ using the least power S of m at least $\min(\sqrt A,B,\sqrt C)$. The $O(ABC/S^5)$ block triples cost $\operatorname{poly}(n)ABC/S^{999/1000}$ including requests and joins. For log dimensions $x,y,z$ the exponent is at most $x+y+z-(999/1000)\min(x/2,y,z/2)$, also bounding each input and output area.

We select an adaptive partition of the 12 mode groups into four sets of three. Let $w_e=c_e$ be the key widths on the 66 pairs and $W=\sum_e w_e$. As before the individual width estimates and the exact budget give $\|w\|_2\le\sqrt{\Xi}\,M/\sqrt{u_d}+\sqrt{66}$. In a uniform labeled partition write $x_{ij}$ for the six cross widths, $I_i$ for the four internal widths, $S=\sum_{i<j}x_{ij}$, $\bar x=S/6$, and $\bar I=(W-S)/4$. Define $D_X^2=\sum_{i<j}(x_{ij}-\bar x)^2$ and $D_I^2=\sum_i(I_i-\bar I)^2$.

Build each set of three by separating one vertex from the other two, with the cheapest bridge of weight at most $2I_i/3$ by averaging the three choices. The two-vertex product has pair counts ten, ten, one. By the weighted pair bound its exponent uses count $21-(936999/1000000)=20+(251/1000)^2$. The top merge exponent is at most its exterior width plus the bridge width. Three chosen cross widths differ from $S/2$ by at most $\sqrt{3/2}D_X$, and $I_i\le\bar I+\sqrt{3/4}D_I$. Therefore the largest top-merge exponent is at most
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

For positive W put $t=W/(\sqrt{66}\|w\|_2)$ and $z=\|w^\circ\|_2/\|w\|_2$, so $t^2+z^2=1$. Write $d_0=4001/6000-1/3$, $\kappa=d_0\mu_0-1/6$ and
$$
 V=d_0(\mu_0W-S)+(\sqrt{3/2}-817/1000)D_X+(2/3)\sqrt{3/4}D_I .
$$
Then $\max(F,G)=F+[V-\kappa W]_+$. The covariance bounds give $\|V\|_{L^2}\le(968/1000)\|w^\circ\|_2$ using the three coefficient bounds $1423/10000,495/1000,3303/10000$ (their sum is below $968/1000$). Also $(817/1000)\mathbb E D_X\le(992/1000)\|w^\circ\|_2$. The leading coefficient $A_0=(4001/6000)\mu_0\sqrt{66}$ lies in $(4432/1000,4433/1000)$ and $\kappa\sqrt{66}>862/1000$. Thus $[v-k]_+\le\min(|v|,v^2/(4k))$ gives normalized expectation at most
$$
 A_0t+(992/1000)z+\min((968/1000)z,(968/1000)^2z^2/[4\kappa\sqrt{66}\,t]).
$$
If $t\le7/10$, the first bound increases up to that endpoint (differentiate), where it is less than $4562/1000$ using $z<715/1000$. For $7/10\le t\le9/10$, $t\le1-z^2/2$ in the second bound gives $4433/1000+(992/1000)z-(1827/1000)z^2$ by rational substitution. Here $z>43/100$, so its maximum is bounded by evaluating at $43/100$. For $t\ge9/10$ the same bound has quadratic coefficient at least $1914/1000$. Completing the square gives at most $4433/1000+(992/1000)^2/(4(1914/1000))<4562/1000$. If W is zero all widths vanish. Therefore a balanced partition meets the stated bound simultaneously. Choose the least integer or rational time estimate over the finitely many partitions, matchings and minimum bridges. For two-vertex products the three dimensions use ten, ten and one pair widths. In the square tiling exponent one axis has coefficient $251/1000$, so Cauchy–Schwarz bounds this work by $(\sqrt{\Xi(20+(251/1000)^2)}+o(1))M/\sqrt{u_d}$. Thus the strict inequalities $\Xi(4562/1000)^2<(244/100)^2$ and $\Xi(20+(251/1000)^2)<(244/100)^2$ give a uniform local exponent $(244/100)M/\sqrt{u_d}+O(1)$.

Store large tables in delimited tape segments and use bottom-up sequential merge sort with logarithmically many passes. Before a budget vector's child phase move heads to their segment ends, charged to the old or new segment. Completed tables stay idle and the current table is append-only. A child only appends, accesses and discards its own top segments. Thus it never scans ancestor streams. Do local joins after the child phase and discard the vector's streams. Keep polynomial-length counters and descriptions separately by depth.

### 4.6. Total clock

At an active node let $R_d=M/\sqrt{u_d}$. Polynomially many slices, centers, T,U,V values, groups and budget vectors give $\operatorname{poly}(n)2^{(1773/1000)R_d}$ child calls via the key-width bound. Local work costs $\operatorname{poly}(n)2^{(244/100)R_d}$, times the entry evaluation cost. By 4.4 each entry uses only its polynomial description and costs $2^{O(B\log s+s^{3/4})}$ even at a leaf. Across $O(\log\lambda)$ depths these factors still contribute $o(s/\sqrt\lambda)$ exponent bits.

Set $X=(3788/1000)(600001/100000)s/\sqrt{\lambda}$ and $\rho=(167/1000)\sqrt2<237/1000$. For every active call $R_d\le X\rho^d$ using the edge decay from 4.2, the root edge count $6J^2\le(600001/100000)s$ eventually, the floor bound on $u_d$, and $(3788/1000)^2>100000/6973$. Thus the sum of the logarithm of call multiplicities above depth d and the local active-work logarithm at d is bounded, before subleading terms, by
$$
 \frac{1773}{1000}X\sum_{j<d}\rho^j+\frac{244}{100}X\rho^d
 \le \frac{244}{100}X.
$$
Here $1773/1000<(244/100)(1-\rho)$. At a leaf, the exponent is at most $(1773/1000)X/(1-\rho)+H+o(s/\sqrt\lambda)$ with $H\le(51/100)s/\sqrt\lambda$ eventually. Both leading coefficients are below $556/10$: the active bound uses $(244/100)(3788/1000)(600001/100000)$, and the leaf uses the same scale with factor $(1773/1000)/(763/1000)$ plus $51/100$. Depths and polynomial factors contribute $O(\lambda\log\lambda)$ more bits. Hence each query eventually costs at most $2^{(556/10)s/\sqrt\lambda}$. Since $L(n)/\lambda\to1$, at most $2n$ queries with TM2 simulation fit $O(2^{56n/\sqrt{L(n)}})$. The constant absorbs finite exceptional lengths.

### 4.7. Square and half-inner rank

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

Finally bound the weighted character values for dimensions $4,2,4$. For fixed $\theta$ at the coefficient-one leg, the other angles sum to at least $\pi/2-\theta$. Monotonicity of squared cosine permits decreasing them to equality. The sum of their squared cosines is then at most $1+\sin\theta$ by product-to-sum. Thus the sum of their twice-weighted parameters and the one remaining parameter is at most $2(1+\sin\theta)+\cos^2\theta=4-(1-\sin\theta)^2\le4$. This bounds $\phi(\langle 4,2,4\rangle)\le2^4$ for every character, with the legs permuted as appropriate. Strassen's theorem gives the same asymptotic rank upper bound over $\mathbb C$.

For square shape use $\beta_i=2\theta_i$ after decreasing the angles to make the three $\beta_i$ sum to $\pi$. Three planar unit vectors with consecutive turns $\pi-\beta_i$ have pairwise inner products $-\cos\beta_i$. The squared norm of their sum implies $\sum_i\cos\beta_i\le3/2$. Hence $\sum_i p_i=\sum_i(1+\cos\beta_i)/2\le9/4$, bounding the square exponent.

For these tensors the rational asymptotic rank has the same upper bound. For any fixed complex exact rank decomposition of a fixed tensor power, its coefficient identities are polynomial equations with rational coefficients. They have a solution over $\overline{\mathbb Q}$ by the weak Nullstellensatz, since they have a complex solution (a nonzero polynomial-combination certificate of inconsistency over $\overline{\mathbb Q}$ would also work over $\mathbb C$). Its finitely many entries lie in a finite extension K of $\mathbb Q$. Use tensor powers over that fixed K before replacing multiplications in K by a fixed basis multiplication formula over $\mathbb Q$ and projecting output onto the rational coordinate. This increases the rank by at most a fixed factor $[K:\mathbb Q]^2$ independent of how many times that decomposition is tensored. Taking roots removes this factor, and then taking the infimum over the initial complex tensor powers proves the rational bound. Tensor powers of the two shapes give the strict-slack rational certificates used above.

## 5. Strict comparison

Exact accepted Level 3 entry 24fc4739-7b64-40d2-869f-b251f6e412b5 has bound $2^{O(n/L(n)^{\gamma_3})}$ with $\gamma_3=\log_2(12/11)/2<1/2$. For an arbitrary f in the class proved here, take its fixed outer constant A so that $f(n)\le A2^{56n/\sqrt{L(n)}}$ eventually. Since $56L(n)^{\gamma_3-1/2}\to0$ and $\log_2(A)=o(n/L(n)^{\gamma_3})$, eventually $f(n)\le2^{n/(2L(n)^{\gamma_3})}$. This proves containment, and the single allowed prior witness $g(n)=2^{n/L(n)^{\gamma_3}}$ has $f(n)/g(n)\le2^{-n/(2L(n)^{\gamma_3})}\to0$. The claimed score is Level 4.
