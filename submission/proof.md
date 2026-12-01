# Deterministic factoring with a sharper adaptive partition bound

Let $L(n)=\log_2(n+2)$ for input bit length n. One uniform deterministic finite-alphabet Mathlib TM2 computes Nat.minFac with time $O(2^{185n/\sqrt{L(n)}})$, with canonical Computability.encodeNat on input and output. The coefficient 185 is fixed, and the outer multiplicative constant is absolute. We use a direct multiplication network and the quantitative Boolean contraction theorem.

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

The starting deformation method is Theorem D.1 of OpenAI, *The Exponential Time Hypothesis is False*, revised 25 October 2026, in the [pinned theorem source](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/quantitative-reduction.tex#L24) and the [pinned contraction proof](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/quantitative-contraction.tex). Its hypotheses for fixed positive constants $C,A,b$ are a bipartite Boolean bit-edge network with at most $Cs$ edges, degree at most $\lceil s^{9/10}\rceil$, polynomially many vertices, description length $\mathcal L$, entries in $(\mathbb Z/2^{P_0}\mathbb Z)[V]/(V^{\ell})$ with $1\le P_0,\ell\le Cs$, and uniform entry time $(s+\mathcal L)^b2^{A s^{9/10}}$ and space $(s+\mathcal L)^b$. The original theorem gives a deterministic bit algorithm of time $(s+\mathcal L)^{O(1)}2^{O(s/\sqrt{\log s})}$ and space $(s+\mathcal L)^{O(1)}$. Section 4 supplies a modified proof for this bipartite scalar case with $s=n$, $P_0=n+1$, and $\ell=1$. All root entries have time $2^{O(n^{3/4})}$, and all bit operations are charged. There are at most $2n$ length and prefix queries.

Section 4 bounds tape operations for the modified algorithm. Construction, arithmetic and description data have polynomial bit length, and large intermediate tables use sequential streams with charged sorting and joins. The program uses fixed tapes and binary counters, uniformly for every input. A finite set of exceptional lengths can use trial division.

For each tape use two TM2 stacks with a finite tape alphabet. One holds the symbols to the left of the head and the other holds the head symbol and the symbols to its right, each nearest first. An absent symbol reads blank. When writing and moving right, pop the old head if present and push the written symbol to the left stack. When writing and moving left, pop the old head if present, push its new symbol to the right stack, and then push the old nearest left symbol (or blank) to the right stack as the new head. Stationary writes only change the top of the right stack. Each tape transition is therefore simulated by a fixed bounded number of finite instructions. Tape controls and the few currently exposed symbols form a finite state, the instruction blocks use finitely many labels, and transition blocks end in goto or halt. Induction on transitions proves simulation with fixed time overhead. Use separate Boolean input and output stacks, pop the least-significant-bit-first input into the chosen binary tape representation, and push the output from most to least significant after discarding high zeros. Empty all work stacks, restore the initial internal state with load, and halt with the output stack alone. This is the Mathlib haltList configuration, and with identity Boolean encodings gives TM2ComputableInTime. I/O and cleanup are bounded by a polynomial multiple of the running time. Return 2 and 1 at zero and one.

## 4. Proof of the contraction bound used in Section 3

This is a reconstruction of the method in the cited Appendix D specialized to scalar coefficients and the present two-layer graph. Write $s=n$, $\lambda=\lceil\log_2 s\rceil$, and $H=\lceil s/\lfloor\sqrt{\lambda}\rfloor\rceil$. All assertions below are for sufficiently large $s$. The finite set of earlier lengths can be handled by directly enumerating candidate factors. The cutoff for the algorithm can equivalently be implemented by testing the relevant integer parameter inequalities and falling back to trial division if any fails.

### 4.1. Arithmetic and recursion parameters

Let $e=4\lambda$. Find an irreducible monic polynomial of degree e over $\mathbb F_2$ by enumerating the binary candidates and testing divisibility by all monic polynomials with degrees between 1 and $\lfloor e/2\rfloor$. There exists an irreducible of every positive degree by the finite-field existence theorem, and the enumeration costs $2^{O(e)}=\operatorname{poly}(s)$. Lift the same binary coefficients to a monic integer polynomial f and set
$$
 \mathcal O=\mathbb Z_{(2)}[U]/(f),\qquad F=\mathbb Q[U]/(f),\qquad \mathcal O_p=\mathcal O/(2^p).
$$
Here $\mathbb Z_{(2)}$ consists of rationals of odd denominator. The monic reduction of f is irreducible, so Gauss's lemma makes F a field. Use the basis $1,U,\ldots,U^{e-1}$ and coordinatewise divisibility by $2^j$. For a nonzero field element write $\nu$ for the minimum 2-adic valuation of its coordinates. It is additive on products: after removing the minimum powers of two, the reductions are nonzero in the field $\mathcal O/2\mathcal O$, whose product is nonzero. In particular any element of valuation zero is a unit in $\mathcal O$, since its multiplication matrix has determinant odd in $\mathbb Z_{(2)}$. In $\mathcal O_p$, multiply and reduce in the monic polynomial basis and invert units by solving modulo two and lifting an inverse via $x\gets x(2-ux)$. These operations and binary integer arithmetic cost polynomial bit time and space in $s+p$. The $2^e$ distinct binary coordinate vectors have unit pairwise differences. Degree-bounded polynomial interpolation over $\mathcal O_p$ at any number of distinct such points works by the product Lagrange formulas, computing only unit inverses.

A call at depth d carries a bipartite tensor network with M edges, desired precision p, and tensor entries given by algorithms. The two sides are called old and new, including at the root where they are the first and middle gate families. Each tensor description records the precision at which it was created; later it supplies the canonical residues of the coordinates of precisely that original precision, evaluated from its original stored description. When the same tensor is reused at greater working precision, the same coordinate integers are used, without changing which lifts they represent in $\mathcal O$. This preserves the old contraction modulo the old precision. The root tensors have precision $n+1$, scalar residues computed by the gate procedures. Isolated vertices may be directly multiplied into the value of the remaining network. Their entry evaluation obeys the same cost bound as the other vertices below.

At a call with $M\le H$, enumerate the $2^M$ bit assignments and sum their tensor products in $\mathcal O_p$. Otherwise let $r=18$, $\epsilon=551/10000$ and set
$$
 u_d=\lfloor\epsilon\lambda/13^d\rfloor,\quad
 a_d=\sum_{j=0}^d(u_j+\tau),\quad \tau=16\lceil\log_2(\lambda+2)\rceil,\quad
 a_{-1}=0,\quad B_d=2^{a_d},\quad Q_d=r^{2a_d}.
$$
Every child has at most $(1112/10000)M$ edges. All degrees are $O(s^{3/4})$ and the degree on the new side below the root is at most $2B$ from the parent. The weaker bound $M\le Cs8^{-d}$ and $M>H$ give $d\le(\log_2\lambda)/6+O(1)$. Thus $\lambda/13^d\ge c\lambda^{1/3}$ because $13<16$, and $u_d\to\infty$ uniformly with $u_d\le M$ eventually. In particular $u_d\ge(549/10000)\lambda/13^d$ eventually, since $551/10000>549/10000$ and floors lose at most one. Write $a=a_d$, $B=B_d$, $Q=Q_d$. The valuation budget gives $a\le(7163/120000)\lambda+O((\log(\lambda+2))^2)$. As $7163/120000<598/10000$ and $\log_2 18<417/100$ by $18^{100}<2^{417}$, $B=O(s^{598/10000})$ and $Q=O(s^{499/1000})$. These estimates and degree bounds close inductively with the edge count below.

### 4.2. One-sided labeling and port packing

Put $T=r^{a_d}=\sqrt Q$ for the number of possible words. At the root assign both sides' gates across these words as evenly as possible. Each label-pair load is $N_{\xi,\eta}=6J A_\xi U_\eta$ with $A_\xi=a_{\mathrm{FFT}}/T+O(1)$, $U_\eta=b_{\mathrm{FFT}}/T+O(1)$, where $a_{\mathrm{FFT}},b_{\mathrm{FFT}}$ denote the transform dimensions. The absolute deviations from $M/Q$ are $O(s^{3/4}/T+s^{1/2})$, so their L1 sum is $O(Ts^{3/4}+Qs^{1/2})=o(M)$, since the exponents of these terms are at most $.9995$ and $.999$ respectively.

For a nonroot call assign the labels of all old-side vertices by greedy minimum-load placement in the T words, with load equal to summed degree. Starting with zero loads, the spread is then at most the maximum degree $\Delta_{\rm old}=O(s^{3/4})$, since assigning a vertex only raises a minimum by at most that amount. Write $m_\xi$ for the final old-side load at word $\xi$. Choose labels on the other side by conditional expectation with respect to independent uniform words. The conditional mean $\bar N_{\xi,\eta}=m_\xi/T$ for the resulting pair count at the start of that process differs from $M/Q$ by at most $\Delta_{\rm old}/T$. Let $\Delta_{\rm new}$ be the maximum regular degree on the other side. If $v_{\xi,w}$ is the number of edges into an other-side vertex $w$ from old-side word $\xi$, independence gives
$$
 \mathbb E\sum_{\xi,\eta}(N_{\xi,\eta}-\bar N_{\xi,\eta})^2
 \le\sum_{\xi,w}v_{\xi,w}^2\le M\Delta_{\rm new}.
$$
Indeed $N_{\xi,\eta}=\sum_w v_{\xi,w}[\mathrm{word}(w)=\eta]$, so its variance is a sum of $v_{\xi,w}^2(1/T)(1-1/T)$, and summing over $\eta$ contributes at most one. Assign each remaining word by choosing the option that minimizes the conditional mean of this same sum of squares, leaving the previously fixed values unchanged. The current mean is the average over the options, so the resulting realized squared error V is at most $M\Delta_{\rm new}$. Exact evaluation is polynomial by expanding each squared load and enumerating pairs of weighted incidences. Each conditional probability is a rational with denominator at most $T^2$, and there are polynomially many words and pairs. In particular
$$
 \sum_\gamma|N_\gamma-M/Q|\ \le\ \sqrt{QV}+T\Delta_{\rm old}=o(M)
$$
since $\Delta_{\rm new}=O(s^{.0598})$, $BQ=O(s^{.5588})$, and $T\Delta_{\rm old}=O(s^{.9995})$. All estimates are uniform on active calls since $M>H$.

Partition the Q ordered labels into their classes of unordered symbol pairs in all coordinates, each class having $k\le B$ orientations. Within each class pad every orientation to its class maximum load rounded up to a multiple of B, denoting the resulting per-orientation load by $P(\gamma)$. At the root the total padding excess is bounded by $BQ+O(Ts^{3/4}+Q s^{1/2})=o(M)$, using the maximum-deviation bound above for every class. At a nonroot call the excess is bounded by
$$
 BQ+2\sqrt{BQ V}+2T\Delta_{\rm old}=o(M).
$$
For this estimate, within a class, the maximum-to-average difference of the deviations from $\bar N$ is at most twice the square root of the sum of their squares in that class. After multiplying by that class's k orientations and summing, apply Cauchy–Schwarz and $\sum k^2\le BQ$. The corresponding bias per orientation is at most $2\Delta_{\rm old}/T$. Rounding adds at most BQ. All three terms are $o(M)$ by the exponents already given. Consequently both
$$
 \sum_\gamma P(\gamma)=(1+o(1))M,\qquad
 \sum_\gamma|P(\gamma)-M/Q|=o(M)
$$
hold uniformly. Use $B/k$ slots per orientation in each packet of B slots, possible since every padded per-orientation count is a multiple of B. Each differing coordinate fixes which symbol is on the first side when the slot bit is zero, with the opposite convention on the second side. The slot's bits for equal coordinate pairs index copies. Corresponding edge ends occupy the same slot. This packing preserves the complete port routing and has polynomial construction cost.

At a child, all retained vertices of one group comprise its old side, and new packet vertices comprise its new side. The latter have at most $2B$ ports and no old vertex gains degree. The regular-port marginal sum for any coordinate, symbol and side is at most $M/r+o(M)$ by the total label-load deviation above. Therefore the child edge count is at most $2M/r+o(M)<(1112/10000)M$ eventually. All bounds are uniform, since the active child inputs at each step of the induction have $M>H$.

### 4.3. An integral interpolation description

Use $S=\{-B,\ldots,B-1\}$, $\chi(T)=\prod_{t\in S}(T-t)$ and $\alpha=2^{a+1}$. Within one packet put
$$
 W_{xy}(T)=\frac{\chi(T)}{\chi'(0)(T-y+x)}
$$
for row and column slots x and y, restricted to real ports, and use zero between packets. The indicated linear factor cancels, so this is a degree-$2B-1$ polynomial. At zero the matrix is identity on the original matched edge slots. Give each row and column port its own independent Boolean variable, respectively Y and X. If A(Y), B_0(X) are the products of lifted row and column tensors, the polynomial
$$
 F_0(T)=\sum_{X,Y} A(Y)B_0(X)
  \prod_{x}\bigl(Y_x(W(T)X)_x+(1-Y_x)(1-(W(T)X)_x)\bigr)
$$
has degree at most $M(2B-1)$; $F_0(0)$ is the original contraction of the lifted entries. The displayed expression defines the polynomial and will be evaluated at interpolation points by the recursive method below, using no enumeration of all these term assignments at an active node.

For every $t\in S$, $W_{xy}(t+\alpha z)$ has coefficients in $\mathcal O$. In the numerator, a factor for $q\ne t$ is divisible coefficientwise by $2^{\nu(t-q)}$, and the t factor is $\alpha z$. Because S is a complete residue system modulo $\alpha$, the valuations of the differences from t other than zero form the same multiset as the differences from zero. Their sum is $\nu(\chi'(0))$, and each is at most a. If the canceled factor is the t factor, divide all remaining factors by their respective powers of two. Otherwise the t factor remains and supplies more powers of two than the one omitted difference requires. In both cases divide by the odd part of $\chi'(0)$ using a unit inverse. This also gives a polynomial bit-time formula for residues $W_{xy}(t+\alpha z)$ at any supplied $z\in\mathcal O_p$: compute and reduce the products of the linear factors after the divisions. Thus $F_0(t+\alpha z)$ is an integral polynomial for all the local interpolation centers t.

At each nonzero t put $i=\nu(t)$, choose $h=\lceil M/(u_d-1)\rceil$, multiplicity $q_t=h\max(0,u_d-i)$, and $D_t=B/2^i$. For $0\le i<u_d$ there are exactly $B/2^i$ centers of valuation i in this residue grid. Hence the total degree of the Hermite constraints is
$$
 \sum_{t\ne0}q_t
 =Bh\sum_{i=0}^{u_d-1}(u_d-i)2^{-i}
 =Bh(2u_d-2+2^{1-u_d})>2BM .
$$
The last inequality uses the chosen h. The geometric identity follows by summing the finite geometric series and its first moment. Thus the degree allowance exceeds $M(2B-1)$. Also $q_t\le hu_d\le 3M$ for $M\ge u_d\ge2$, by $h\le M/(u_d-1)+1$. The local precisions are
$$
 p_t=p+6hD_t+3M(a+1)\qquad(q_t>0).
$$
We next show how these suffice to recover $F_0(0)$ modulo $2^p$, when the coefficients of $F_0(t+\alpha z)$ are known modulo $2^{p_t}$ for all positive multiplicities.

For each such t put $E_t(T)=\prod_{q\in S\setminus\{0,t\}}((T-q)/(t-q))^{q_q}$. By Hermite interpolation the answer over F is
$$
 F_0(0)=\sum_{t:q_t>0}E_t(0)
 \Big[F_0(t+\alpha z)/E_t(t+\alpha z)\Big]_{<q_t}\Big|_{z=-t/\alpha}.
$$
Indeed, with 0 replaced by T and $-t/\alpha$ replaced by $(T-t)/\alpha$, the corresponding polynomial has the specified jets at all the centers and degree below $\sum q_t$. The degree of the difference from $F_0$ is below that sum, while the product of all center powers divides it. Consequently the difference is zero. Each factor in $E_t(t+\alpha z)$ is a power of $1+\alpha z/(t-q)$, integral with unit constant, so forming the local truncated quotient loses no precision.

For t of valuation i, the valuation of $E_t(0)$ is bounded below by $-6hD_t$. To see this, points q of smaller valuation contribute zero to the valuation difference $\nu(q)-\nu(t-q)$. For $1\le j\le a-i$, there are $D_t/2^j$ points q with valuation $i+j$, all having $\nu(t-q)=i$; likewise there are $D_t/2^j$ points with $\nu(t-q)=i+j$, all of valuation i. These counts follow from the complete residue grid. The other points contribute zero, so the exact sum is
$$
 D_t\sum_{j=1}^{a-i}\frac{j}{2^j}\bigl(q(i+j)-q(i)\bigr)\ge -hD_t\sum_{j\ge1}j^2/2^j=-6hD_t ,
$$
where $q(k)=h\max(0,u_d-k)$. Evaluating the truncated quotient at $-t/\alpha$ loses at most $3M(a+1)$ additional powers of two. The stated precision covers the sum of those losses. The reconstruction may be evaluated over the rationals in the fixed coefficient basis: all multipliers have polynomially many numerator and denominator bits because the number of factors and exponents here is polynomial, and the same is true of a product of their denominators. The final sum is integral at 2 because it agrees modulo $2^p$ with the integral $F_0(0)$; cancel explicitly and reduce odd denominators modulo $2^p$. All recovery work is polynomial bit time and space. To obtain the center polynomials, evaluate each of them at $M(2B-1)+1< s^4$ residue-distinct points of $\mathcal O_{p_t}$ and interpolate by the previously described formula.

More precisely than a mere polynomial-in-s bound, for a depth-d call the input precision satisfies $p=O(s\lambda^2 2^{a_{d-1}})$ uniformly. The root has $p=n+1$ and $a_{-1}=0$. At later depths sum the at most $O(\log(\lambda+2))$ earlier increments $6h D_t+3M(a+1)$. Here $h\le3M/u_d=O(s)$ when assigned, every earlier $D_t\le2^{a_{d-1}}$, and $a=O(\lambda)$ throughout. This proves the stated estimate using just $\log(\lambda+2)=O(\lambda)$.

For active t we have $i<u_d$, and in particular $D_t=B/2^i\ge2^{a_d-u_d}=2^{a_{d-1}+\tau}$. The ratio of the inherited precision to $MD_t/u_d$ is at most $O(\lambda^{7/2}2^{-\tau})$, since $M>H\ge s/\sqrt{\lambda}$ and $u_d=O(\lambda)$. The ratio of $3M(a+1)$ to that same target is at most $O(\lambda^2 2^{-\tau})$. Both tend to zero uniformly by $2^\tau\ge(\lambda+2)^{16}$. Thus the leading precision still comes only from $6hD_t$, even though each increase in a now uses $u_d+\tau$ rather than $2u_d$. As $u_d\to\infty$ and $M/u_d\to\infty$ uniformly, $h=(1+o(1))M/u_d$ and eventually $p_t\le(601/100)MD_t/u_d$. In particular the precisions remain polynomial in s.

### 4.4. Recursive evaluation at each center

Fix a center t of positive multiplicity, put $i=\nu(t)<u_d$, $D=B/2^i$, and evaluate at one point $T=t+\alpha z$. Label each old vertex by its symbol at coordinate i, thereby giving r groups. The packet entries between ports in the same group are kept directly. The matrix at $t$ has no other entries: a surviving pair has $y-x=t$, an integer of valuation i, and therefore its two slot indices have opposite bits at i. The orientation convention for a differing symbol pair makes these ports members of the same group. A packet with equal symbols in that coordinate has only local entries.

For a packet with differing symbols, split the column slots into tiles $y=y_0+2^{i+1}j$, $0\le y_0<2^{i+1}$. All columns in one tile belong to one group, and a crossing row x has the same bit i as the tile. Consequently $t-y_0+x$ has valuation at most i. Otherwise $y_0\equiv x+2^i\pmod{2^{i+1}}$, contradicting the two equal bits. Adding $\alpha z$ preserves this valuation even in the extension field. As a result,
$$
 W_{xy}(T)\equiv
 \sum_{\substack{b\ge0\\b+1<p_t}}
 \frac{\chi(T)}{\chi'(0)(T-y_0+x)}
 \left(\frac{2^{i+1}}{T-y_0+x}\right)^b j^b
 \pmod {2^{p_t}}.
$$
The first prefactor has valuation at least $a+1-i\ge1$, by the difference valuations proved in 4.3. The parenthesized ratio has valuation at least one, so geometric series inversion of $1-2^{i+1}j/(T-y_0+x)$ is valid to this finite precision; every omitted term vanishes. There is no division by a nonunit in the finite ring: factor out the known powers of two before the modular inversion of the remaining unit. The normalized prefactor is computed as the product of the normalized factors of $\chi(T)$ times $2^{a+1-\nu(t-y_0+x)}z$ and unit inverses, using the locally canceled powers as in 4.3.

For each packet, tile and b introduce a variable $Z$ of weight $b+1$, representing $L_Z(X)=\sum_{\text{real }y\text{ in tile}} j^bX_y$ with $j^0=1$. Its source is the tile's column group and its target the other group in the packet. The contribution to every crossing row in the target group is the corresponding prefactor times Z. Every coefficient of Z is divisible by $2^{b+1}$. Each row factor in $F_0(T)$ is affine in the variables with its target. Across all packets there are at most $((10001/10000)M/B)2^{i+1}<(201/100)M/D$ such variables per weight. In the product of row factors, any mode exponent tuple $\beta$ of total weight $\sum_Z w_Z\beta_Z\ge p_t$ has zero coefficient modulo $2^{p_t}$. Hence the finite tuple enumeration need only visit smaller weights.

For each admissible tuple and each group g, form one child. Put all old vertices of group g on one side, keeping their port incidences within the child. Make one new vertex on the other side per packet, carrying the incidences for the real row and column ports of g in this packet. Give that packet tensor the coefficient of the target monomial in the product of affine factors for the row ports of g, keeping local column bits as arguments. Multiply this coefficient by $\prod_{Z:\,\mathrm{source}(Z)=g}L_Z(X)^{\beta_Z}$ for the packet's source variables. A positive exponent with no source column gives zero; the empty product is one. Distributivity gives the contraction at T modulo $2^{p_t}$ as the sum over admissible tuples of products of the r child contractions. Specifically, coefficients in the independent row factors separate by target group and packet, while every substituted variable depends only on source column bits in its packet. After this separation, the old tensors and the new packet tensors factor across groups, and all old port-bit assignments are summed exactly once in the group product. This argument proves exactness of the recursion by induction from the leaf contractions and Hermite recovery.

The size and degree bounds for children were established in 4.2. A packet tensor entry can be evaluated by enumerating term selection in the product of at most B row factors. There are only polynomially many candidate terms per factor, since all parameters and precisions are polynomial in s. For each selection check the exponent tuple and accumulate the coefficient in the finite ring. This costs $2^{O(B\log s)}$ bit time and polynomial space. The remaining powers are evaluated by repeated squaring. The entry routine uses the packet's creation-time data, row factors and precision, with no calls to old tensor entry routines. For a retained tensor keep its original description by reference and use the entrywise lifts specified in 4.1. This prevents an uncharged composition of entry costs along the recursion. The total number of vertices and descriptions along any path is polynomial, because there are polynomially many ports and packets generated at each of $O(\log\lambda)$ depths.

### 4.5. Evaluating mode tuples with shared group tables

Fix one interpolation center and value. Partition all modes by the unordered pair $e=\{g,h\}$ consisting of their source and target groups. Every mode has such a pair since local contributions do not use modes. The number of modes of any one weight on a fixed pair is at most
$$
 N_*=\frac{4001}{1000r^2}\frac{M}{D}
$$
eventually, uniformly over every active call. To see this, in the packing write $P(\gamma)=P_{\mathcal C(\gamma)}$. We have
$$
 \sum_\gamma |P(\gamma)-M/Q|
 \le \sum_\gamma |N_\gamma-M/Q|+\sum_\gamma(P(\gamma)-N_\gamma)=o(M).
$$
Both terms are $o(M)$ by the real-load deviation and padding estimates in 4.2, which cover the root and every descendant. For a specific unordered pair of distinct symbols in coordinate i, exactly $2Q/r^2$ of the ordered label pairs carry those two symbols in that coordinate. Thus the packets with those symbols have at most $(2/r^2+o(1))M$ padded slots in total. Each packet has B slots and at most $2B/D$ tiles, and each tile yields at most one variable per weight. Multiplying these bounds gives the asserted $N_*$.

Enumerate vectors $(b_e)_e$ of nonnegative integers indexed by the $\binom r2=153$ pairs, with sum less than $p_t$. This is a polynomial number of vectors since $p_t$ is polynomial and r is fixed. A pair label encodes exactly the component of a mode tuple on e with total weight $b_e$. For each e compute the exact number $A_e$ of such components. For weights $w_1,\ldots,w_k$ on e, use the integer table counting suffix completions
$$
 C_{j,h}=C_{j+1,h}+C_{j,h-w_j},\qquad
 C_{k+1,h}=[h=0],
$$
where the second term is zero at negative remaining weight. The first term sets exponent j to zero and the second removes one copy of its weight. This table has polynomially many entries, each of polynomial bit length because all exponents are at most $p_t$ and k is polynomial. A component can be unranked from its index by fixing each exponent in increasing order and skipping the block of $C_{j+1,h-mw_j}$ completions for each candidate exponent m until the index falls in the selected block. This uses polynomial bit time and space per label. If any $A_e$ vanishes, skip the vector. Otherwise give e width $c_e=\lceil\log_2 A_e\rceil$ and set every use of a label with index at least $A_e$ to weight zero.

For one budget vector, compute for each group g the table indexed by the labels of its $r-1$ incident pairs. Given a table key, unrank those labels to obtain all modes incident to g and compute the corresponding child contraction from 4.4. No mode off these pairs appears in the child's description or value. The network on the r group vertices with pair labels and these unary tables has value equal to the sum of products of children over all global tuples of precisely the specified pair weights. Each admissible tuple appears for exactly one budget vector. Summing the network values over the vectors therefore gives the interpolation value modulo $2^{p_t}$.

For a pair with $b_e>0$, the generating series at any $\theta>0$ bounds $A_e$ by
$$
 \exp\left(\theta b_e+N_*\sum_{j\ge1}-\ln(1-e^{-\theta j})\right)
 \le \exp\left(\theta b_e+\frac{33N_*}{20\theta}\right).
$$
The bound on the logarithm sum follows by expansion into $\sum_{h\ge1}1/(h(e^{\theta h}-1))$ and then $\sum h^{-2}/\theta<33/(20\theta)$, bounding the tail after the first ten terms by the integral from 10. For $b_e=0$, $A_e=1$. Optimize at $\theta=\sqrt{33N_*/(20b_e)}$ in the positive case. For any set of k pairs, summing widths and using Cauchy–Schwarz and $\sum b_e<p_t\le(601/100)MD/u_d$ gives
$$
 \sum_{e\text{ in the set}} c_e
 \le k+\sqrt{k\,\Xi}\,\frac{M}{\sqrt{u_d}},
 \qquad
 \Xi=\frac{4(33/20)(4001/1000)(601/100)}{(693/1000)^2\,18^2}.
$$
Here $\ln 2>693/1000$, from the first three terms of $2\sum_{j\ge0}(1/3)^{2j+1}/(2j+1)$, obtained by integrating $2/(1-z^2)$ from 0 to $1/3$. We have $17\Xi<(417/100)^2$ by rational arithmetic. Thus each group table key has width at most $17+(417/100)M/\sqrt{u_d}$.

For the r-vertex mode network we use an exact rectangular multiplication routine. The classical Coppersmith–Winograd bound over $\mathbb Q$ in bilinear rank form gives $\inf_{m\ge2}\log_m R_{\mathbb Q}(m)<2.376$, where $R_{\mathbb Q}(m)$ is the rank of the square $m$-by-$m$ matrix multiplication tensor. See D. Coppersmith and S. Winograd, *Matrix Multiplication via Arithmetic Progressions*, Journal of Symbolic Computation 9 (1990), 251–280, Sections 2 and 8, [DOI 10.1016/S0747-7171(08)80013-2](https://doi.org/10.1016/S0747-7171(08)80013-2). With base field $\mathbb Q$, the consequence used here is a fixed certificate with dimension $m\ge2$, rank $R$ and $R^5<m^{12}$. Its three rational coefficient arrays $\alpha,\beta,\eta$ satisfy
$$
 \sum_{a=1}^R\alpha_{a,i,j}\beta_{a,k,l}\eta_{a,u,v}
 =[i=u][l=v][j=k]
$$
for every six indices. In particular $R\ge m^2$ by flattening in the output index, since the different output entries have disjoint nonempty monomial supports. A deterministic finite search obtains the certificate by enumerating binary encodings of $m,R$ and the three arrays in length-then-lexicographic order and testing the integer inequality and all coefficient equalities. This search has finite absolute cost independent of n by the theorem. One can perform it afresh and charge its full constant time.

With a common positive denominator E, clear each array by multiplying by E. For a square of dimension $m^j$, recursively apply those three integer arrays to blocks, then the resulting output is $E^{3j}$ times the exact product. This follows by induction on j from the displayed coefficient identity and ordinary scalar multiplication at the leaf. Carry out this computation on integer polynomial-coordinate lifts in $\mathbb Z[U]/(f)$. This is the same algebra used for entries modulo $2^{p_t}$ in 4.1, with the reduction modulo $2^{p_t}$ deferred. Divide every coordinate result exactly by $E^{3j}$ and reduce it modulo $2^{p_t}$, recovering the correct matrix over $\mathcal O_{p_t}$ without using any inverse of E in that ring. All coefficient integers in the computation have polynomial bit length: $j=O(n+1)$, the fixed linear arrays at each level multiply the maximum magnitude by constants, and $p_t$ is polynomial. At the leaf a single coordinate-polynomial multiplication and monic reduction can increase bit length by at most a polynomial in $e+p_t+n$, since it operates on degree below $2e$ and uses binary integer coefficients for f. Modulus reduction at the end and exact division use polynomially many bit operations per entry.

Process each square recursion on a fixed number of tapes. Sort coordinate indices in recursive block order, interleaving their base-m digits from the most significant end. Each child operand is a fixed linear combination of parent blocks, obtained by aligned sequential scans. Compute one child, combine its returned entries into the current output with scans, then prepare the next one. Only the current node's delimited segments are accessed and large heads return to their segment ends before recursion. Work at each node is polynomial in n times the square of its dimension, because m and R are constants. The recurrence with R children of dimension divided by m has total cost $\operatorname{poly}(n)S^{12/5}$ on square dimension S, including the possible extra logarithmic factor if $R=m^2$.

For a product with dimensions $A,B,C$ equal to powers of two (input shapes $A$-by-$B$ and $B$-by-$C$), tile all three by squares of side $S=m^j$, the smallest such power at least $\min(A,B,C)$. Pad incomplete tiles by zeros. There are $O(ABC/S^3)$ triples of blocks, since $S\le m\min(A,B,C)$. Their work, including all squared input and output tile volumes, is
$$
 \operatorname{poly}(n)\frac{ABC}{\min(A,B,C)^{3/5}} .
$$
This bound also covers writing the padded inputs and outputs, since $A,B,C$ are each at least their minimum. Implement the tile requests as tagged streams: for each block triple request the entries of its two operands, sort by source key, merge with the source streams, then sort by triple and local index. Process the pairs of square operands in that order, and emit partial outputs tagged by destination and shared block index. Sort by destination and add all partial entries there. The number of records is polynomial in n times the total squared tile volume, and bottom-up merge passes on fixed tapes cost polynomial per record, with all record lengths and logarithms of stream sizes polynomial. No random access to the source matrices is charged as a single step.

In logarithmic dimensions $x,y,z$, rectangular multiplication thus costs $\operatorname{poly}(n)2^{x+y+z-(3/5)\min(x,y,z)}$. Each of x,y,z below is a sum of widths of a disjoint set of pairs. For sets with counts $k_1,k_2,k_3$, the weighted form of the Cauchy–Schwarz width bound gives logarithmic cost, up to a constant, at most
$$
 \sqrt{\Xi\bigl(k_1+k_2+k_3-(21/25)\min(k_1,k_2,k_3)\bigr)}\ M/\sqrt{u_d}.
$$
In fact $x+y+z-(3/5)\min(x,y,z)$ is the maximum of three linear combinations, each multiplying one coordinate by $2/5$ and others by 1. For any such combination, sum the weighted $c_e$ bounds before Cauchy–Schwarz, so the sum of squared weights is the total count minus $21/25$ of the discounted count. The additive ceilings cost at most the number of pairs. This estimate covers all table entry outputs as well.

We now select the terminal partition of the 18 mode groups using the actual key widths. Let $w_e=c_e$ and $W=\sum_e w_e$, summing over the 153 unordered pairs. The individual generating-series bounds and the pair-budget constraint give
$$
 \left(\sum_e w_e^2\right)^{1/2}\le \sqrt{\Xi}\,M/\sqrt{u_d}+\sqrt{153}.
$$
Indeed $c_e$ is bounded by one plus a common constant times $\sqrt{b_e}$, even for zero budgets, and the same use of $p_t$ and $\ln2$ as in the previous width calculation gives this bound by the Euclidean triangle inequality.

Consider a uniform labeled partition into three sets of six vertices. Let $x_1,x_2,x_3$ be the three cross widths, one for each unordered pair of sets, let $S=\sum_i x_i$, and let $I_i$ be the internal width of set i. Write $\bar x=S/3$, $\bar I=(W-S)/3$, $D_X^2=\sum_i(x_i-\bar x)^2$, and $D_I^2=\sum_i(I_i-\bar I)^2$. For any three numbers, the absolute deviation of one from their mean is at most $\sqrt{2/3}$ times the Euclidean norm of their deviations, by the zero-sum property.

To build each size-six table, split its set into halves of size three, using a split whose bridge width is at most $3I_i/5$. Such a split exists because a uniform split separates each of its internal pairs with probability $2\cdot3\cdot3/(6\cdot5)=3/5$, and this fixed finite choice is found by enumeration. Build the smaller-half tables first by recursively splitting until singletons. At a merge, the exterior keys of its two halves are separate, and the shared bridge is the summed matrix index, so the rectangular routine performs that exact contraction. For any subset of size at most three, the effective pair count for its merge from the rectangular bound is at most $3(18-3)+(4/25)2=1133/25$. For the top size-six merge, even the bound using the exterior width plus its whole bridge suffices. Across the three sets this bound is at most
$$
 \frac{2}{3}S+\frac{1}{5}(W-S)+\sqrt{\frac23}D_X+\frac35\sqrt{\frac23}D_I .
$$
Here the exterior width of a set is S minus the cross width of the other two, and the chosen bridge is at most $3I_i/5$.

Finally multiply two assembled tables over their shared cross string and pair the entries with the third table to sum the triangle. Its exponent is at most $S-(3/5)\min_i x_i\le(4/5)S+(3/5)\sqrt{2/3}D_X$. The exponent of the entrywise final sum is no larger. Put $\mu_0=12/17$, the probability that an unordered edge crosses the partition, so $\mathbb E S=\mu_0 W$. At $S=\mu_0 W$ the larger of the leading linear terms in the preceding two bounds is $(4/5)\mu_0 W$, since $\mu_0/3>1/5$. Both slopes in S have absolute value at most $4/5$. Thus their maximum for every partition is at most
$$
 (4/5)\mu_0 W+(4/5)|S-\mu_0 W|+\sqrt{2/3}D_X+(3/5)\sqrt{2/3}D_I.
$$

Here are exact second moments for the three fluctuation terms. Let $w^\circ_e=w_e-W/153$. For each edge e define three centered variables: its cross indicator minus $\mu_0$; the indicator of an edge between sets 1 and 2 minus the indicator of one between sets 1 and 3; and the internal indicator for set 1 minus the internal indicator for set 2. The three covariance matrices have diagonal, shared-one-endpoint, and disjoint entries respectively
$$
 \begin{array}{c|rrr}
       & \text{diagonal}&\text{shared endpoint}&\text{disjoint}\\ \hline
  S &60/289&-15/1156&1/578\\
  X &8/17&1/17&-1/51\\
  I &10/51&5/102&-1/68
 \end{array}
$$
These rational entries can be verified as follows. For each of the three functions, use edge $(0,1)$ and respectively edge $(0,1),(0,2),(2,3)$ for the three columns. Sum the product of its two indicator expressions over the $3^k$ possible assignments of the k distinct endpoint indices to symbols. An ordered assignment $j_0,\ldots,j_{k-1}$ is multiplied by $\prod_{\ell=0}^{k-1}(6-\#\{t<\ell:j_t=j_\ell\})/(18-\ell)$. This is the uniform balanced partition probability. All three row sums are zero, since these variables sum to zero across all edges for every partition.

For completeness their largest eigenvalues on edge vectors of zero sum are $4/17,\ 27/17,\ 75/68$, respectively. Let A be adjacency on edges sharing an endpoint and let U be the vertex by edge incidence matrix of the complete graph. Then $A=U^\mathsf{T}U-2I$ and $UU^\mathsf{T}=16I+\mathbf1\mathbf1^\mathsf{T}$. On the zero-sum edge subspace, A has possible eigenvalues 14 and $-2$: image vectors $U^\mathsf{T}z$ from zero-sum vertex vectors have the first value, and $\ker U$ has the second, with the two summands orthogonal and spanning. Disjoint adjacency on that subspace is $-I-A$. A covariance row with entries $d,a,b$ therefore has eigenvalues $d-b+14(a-b)$ and $d-b-2(a-b)$. Substitution of the displayed rational numbers gives the claimed maxima. Since the moments annihilate the constant vector, this bounds the three variances for the widths w by the corresponding maxima times $\sum_e(w_e^\circ)^2$. By exchangeability and $\sum (x_i-\bar x)^2=\tfrac13\sum_{i<j}(x_i-x_j)^2$, the latter X variance equals $\mathbb E D_X^2$; the same holds for I.

We bound the simultaneous maximum more sharply than by charging every fluctuation in both costs. From the previous upper bounds on the two costs, the maximum is bounded by
$$
 \frac45 S+\frac35\sqrt{\frac23}D_X+[V-\kappa W]_+,
 \qquad
 V=\frac{\mu_0W-S}{3}+\frac25\sqrt{\frac23}D_X+\frac35\sqrt{\frac23}D_I,
 \qquad \kappa=\mu_0/3-1/5=3/85.
$$
Indeed subtracting the final-operation upper bound from the group-assembly upper bound gives $W/5-S/3+(2/5)\sqrt{2/3}D_X+(3/5)\sqrt{2/3}D_I$. The expression $[x]_+=\max(x,0)$. The exact mean of S is $\mu_0 W$, and the preceding moments give
$$
 \frac35\sqrt{\frac23}\,\mathbb E D_X
 \le \frac{62}{100}\|w^\circ\|_2,\qquad
 (\mathbb E V^2)^{1/2}\le \frac{109}{100}\|w^\circ\|_2.
$$
For the second inequality, the three $L^2$ bounds before multiplying by $\|w^\circ\|_2$ are $(1/3)\sqrt{4/17}$, $(2/5)\sqrt{(2/3)(27/17)}$, and $(3/5)\sqrt{(2/3)(75/68)}$, at most $162/1000,412/1000,515/1000$ respectively by squaring. Their sum is below $109/100$.

If $W>0$, use both $[v-k]_+\le |v|$ and $[v-k]_+\le v^2/(4k)$ for $k=\kappa W>0$. The latter follows from $(v-2k)^2\ge0$ when $v\ge k$, and is automatic otherwise. Let $A=(4/5)\mu_0\sqrt{153}$, $K=\kappa\sqrt{153}$, $t=W/(\sqrt{153}\|w\|_2)$, and $z=\|w^\circ\|_2/\|w\|_2$. Then $t,z\ge0$ with $t^2+z^2=1$. The expected maximum divided by $\|w\|_2$ is at most
$$
 At+\frac{62}{100} z+
 \min\left(\frac{109}{100}z,\frac{(109/100)^2z^2}{4Kt}\right).
$$
If $W=0$, all widths vanish and the maximum is zero. The constants satisfy $698/100<A<699/100$, $K>43/100$, since $A^2=20736/425$ and $K^2=81/425$. If $t<4/5$, use the first term in the minimum. The upper bound $(699/100)t+(171/100)\sqrt{1-t^2}$ increases up to $4/5$, by differentiating and using $t/\sqrt{1-t^2}\le4/3$, and its value there is below $703/100$. If $t\ge4/5$, use the second term and $t=\sqrt{1-z^2}\le1-z^2/2$. The upper bound is at most
$$
 \frac{699}{100}+\frac{62}{100} z-\frac{13}{5}z^2
 \le\frac{699}{100}+\frac{(62/100)^2}{4(13/5)}<\frac{703}{100},
$$
because $698/200-(109/100)^2/(4(43/100)(4/5))>13/5$. Thus the expected maximum is at most $(703/100)\|w\|_2$. This proof uses a single maximum for each partition, so a partition simultaneously meeting all bounds exists. Find it by enumerating the fixed finite set of partitions and comparing the maximum of the exact upper bounds of the size-six merges and the final triangle. Each size-six set chooses a minimum bridge, and the comparisons can use integer fifths. Smaller merges obey the universal effective-pair bound above for every partition. Since $\Xi(703/100)^2<(71/10)^2$ and $\Xi(1133/25)<(71/10)^2$, all nonrecursive mode-table work fits exponent $(71/10)M/\sqrt{u_d}+O(1)$. The child call exponent is unchanged.

Outside recursion, keep all large streams on delimited tape segments. Bottom-up merge sort, as used by the tile operations, alternately splits runs onto two streams, merges corresponding runs by sequential copying, then doubles the run length; the number of passes is logarithmic in the number of records. The number of tapes does not depend on n. Before starting the child phase of a budget vector place each large-tape head at its current segment end, charged once to the previous vector or just begun segment. During child construction completed tables are idle and the table being written is append-only. Thus every child appends a fresh segment of each tape immediately, works only in those top segments and discards them on return without scanning any ancestor stream. After the last child call for the vector perform the local matrix and merge calculations, then discard that vector's streams. Store polynomial-length counters and descriptions separately for every active depth. This accounts for lookup, access, copying, and cleanup of all tables within the stated tape bound.

### 4.6. Total clock

At each active node put $R_d=M/\sqrt{u_d}$. There are only polynomially many interpolation centers, values, groups, and pair-weight budget vectors. The number of child calls is at most $\operatorname{poly}(n)2^{(417/100)R_d}$, by the key width bound for the group tables. Apart from gate-entry evaluations, all nonrecursive work is at most $\operatorname{poly}(n)2^{(71/10)R_d}$ tape steps. Polynomial constants here are uniform over calls. Entry evaluation in the contraction leaf and in constructing a packet uses only its own stored polynomial description as in 4.4, with at most $2^{O(B\log s+s^{3/4})}=2^{o(s/\sqrt{\lambda})}$ work uniformly across depths, including the original first-gate entries; if evaluating an entry during the nonrecursive work, this extra factor is also subleading even when accumulated across the $O(\log\lambda)$ depths.

Set $X=(428/100)(60001/10000)s/\sqrt{\lambda}$ and $\rho=(1112/10000)\sqrt{13}<402/1000$. For every active call $R_d\le X\rho^d$ using the edge decay from 4.2, the root edge count $6J^2\le(60001/10000)s$ eventually, the floor bound on $u_d$, and $(428/100)^2>10000/549$. Thus the sum of the logarithm of call multiplicities above depth d and the local active-work logarithm at d is bounded, before subleading terms, by
$$
 \frac{417}{100}X\sum_{j<d}\rho^j+\frac{71}{10}X\rho^d
 \le \frac{71}{10}X.
$$
Indeed $417/100 < (71/10)(1-\rho)$. At a leaf the corresponding bound is $ (417/100)X/(1-\rho) + H + o(s/\sqrt{\lambda})$, since the leaf enumerates all assignments of at most H edges. We have $H\le(101/100)s/\sqrt{\lambda}$ eventually; including the leaf contribution this exponent is below $183s/\sqrt{\lambda}$ eventually, since $(417/100)(428/100)(60001/10000)/(598/1000)+101/100<183$. The count of depths and accumulated polynomial factors add only $O(\lambda\log\lambda)$ exponent bits. Because $ (71/10)(428/100)(60001/10000)<183$, the total tape clock for one query is eventually at most $2^{184s/\sqrt{\lambda}}$, including all subleading factors. The ratio $L(n)/\lambda$ tends to one, and multiplying by at most $2n$ queries and applying the stack simulation gives the $O(2^{185n/\sqrt{L(n)}})$ worst-case bound with a fixed outer constant. Finite exceptional lengths fit the same constant.

## 5. Strict comparison

Exact accepted Level 3 entry 24fc4739-7b64-40d2-869f-b251f6e412b5 has bound $2^{O(n/L(n)^{\gamma_3})}$ with $\gamma_3=\log_2(12/11)/2<1/2$. For an arbitrary f in the class proved here, take its fixed outer constant A so that $f(n)\le A2^{185n/\sqrt{L(n)}}$ eventually. Since $185L(n)^{\gamma_3-1/2}\to0$ and $\log_2(A)=o(n/L(n)^{\gamma_3})$, eventually $f(n)\le2^{n/(2L(n)^{\gamma_3})}$. This proves containment, and the single allowed prior witness $g(n)=2^{n/L(n)^{\gamma_3}}$ has $f(n)/g(n)\le2^{-n/(2L(n)^{\gamma_3})}\to0$. The claimed score is Level 4.
