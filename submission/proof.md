# Deterministic factoring with the half-inner matrix rank bound

Let $L(n)=\log_2(n+2)$ for input bit length n. One uniform deterministic finite-alphabet Mathlib TM2 computes Nat.minFac with time $O(2^{174n/\sqrt{L(n)}})$, with canonical Computability.encodeNat on input and output. The coefficient 174 is fixed, and the outer multiplicative constant is absolute. We use a direct multiplication network and the quantitative Boolean contraction theorem.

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

At a call with $M\le H$, enumerate the $2^M$ bit assignments and sum their tensor products in $\mathcal O_p$. Otherwise let $r=20$, $\epsilon=5415/100000$ and set
$$
 u_d=\lfloor\epsilon\lambda(4/65)^d\rfloor,\quad
 a_d=\sum_{j=0}^d(u_j+\tau),\quad \tau=16\lceil\log_2(\lambda+2)\rceil,\quad
 a_{-1}=0,\quad B_d=2^{a_d},\quad Q_d=r^{2a_d}.
$$
Every child has at most $(1001/10000)M$ edges. All degrees are $O(s^{3/4})$ and the degree on the new side below the root is at most $2B$ from the parent. The weaker $M\le Cs8^{-d}$ and the active cutoff $M>H$ give $d\le(\log_2\lambda)/6+O(1)$. As $65/4<32$, $\lambda(4/65)^d\ge c\lambda^{1/6}$, so $u_d\to\infty$ uniformly and $u_d\le M$ eventually. In particular $u_d\ge(541/10000)\lambda(4/65)^d$ eventually since $5415/100000>541/10000$. Write $a=a_d$, $B=B_d$, $Q=Q_d$. The valuation budget gives $a\le(14079/244000)\lambda+O((\log(\lambda+2))^2)$. Since $14079/244000<5782/100000$ and $\log_2 20<4322/1000$ by $20^{500}<2^{2161}$, $B=O(s^{5782/100000})$ and $Q=O(s^{4998/10000})$. The degree and packing estimates close inductively by the child edge count below.

### 4.2. One-sided labeling and port packing

Put $T=r^{a_d}=\sqrt Q$ for the number of possible words. At the root assign both sides' gates across these words as evenly as possible. Each label-pair load is $N_{\xi,\eta}=6J A_\xi U_\eta$ with $A_\xi=a_{\mathrm{FFT}}/T+O(1)$, $U_\eta=b_{\mathrm{FFT}}/T+O(1)$, where $a_{\mathrm{FFT}},b_{\mathrm{FFT}}$ denote the transform dimensions. The absolute deviations from $M/Q$ are $O(s^{3/4}/T+s^{1/2})$, so their L1 sum is $O(Ts^{3/4}+Qs^{1/2})=o(M)$, since the exponents of these terms are at most $.9999$ and $.9998$ respectively.

For a nonroot call assign the labels of all old-side vertices by greedy minimum-load placement in the T words, with load equal to summed degree. Starting with zero loads, the spread is then at most the maximum degree $\Delta_{\rm old}=O(s^{3/4})$, since assigning a vertex only raises a minimum by at most that amount. Write $m_\xi$ for the final old-side load at word $\xi$. Choose labels on the other side by conditional expectation with respect to independent uniform words. The conditional mean $\bar N_{\xi,\eta}=m_\xi/T$ for the resulting pair count at the start of that process differs from $M/Q$ by at most $\Delta_{\rm old}/T$. Let $\Delta_{\rm new}$ be the maximum regular degree on the other side. If $v_{\xi,w}$ is the number of edges into an other-side vertex $w$ from old-side word $\xi$, independence gives
$$
 \mathbb E\sum_{\xi,\eta}(N_{\xi,\eta}-\bar N_{\xi,\eta})^2
 \le\sum_{\xi,w}v_{\xi,w}^2\le M\Delta_{\rm new}.
$$
Indeed $N_{\xi,\eta}=\sum_w v_{\xi,w}[\mathrm{word}(w)=\eta]$, so its variance is a sum of $v_{\xi,w}^2(1/T)(1-1/T)$, and summing over $\eta$ contributes at most one. Assign each remaining word by choosing the option that minimizes the conditional mean of this same sum of squares, leaving the previously fixed values unchanged. The current mean is the average over the options, so the resulting realized squared error V is at most $M\Delta_{\rm new}$. Exact evaluation is polynomial by expanding each squared load and enumerating pairs of weighted incidences. Each conditional probability is a rational with denominator at most $T^2$, and there are polynomially many words and pairs. In particular
$$
 \sum_\gamma|N_\gamma-M/Q|\ \le\ \sqrt{QV}+T\Delta_{\rm old}=o(M)
$$
since $\Delta_{\rm new}=O(s^{.05782})$, $BQ=O(s^{.55762})$, and $T\Delta_{\rm old}=O(s^{.9999})$. All estimates are uniform on active calls since $M>H$.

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

At a child, all retained vertices of one group comprise its old side, and new packet vertices comprise its new side. The latter have at most $2B$ ports and no old vertex gains degree. The regular-port marginal sum for any coordinate, symbol and side is at most $M/r+o(M)$ by the total label-load deviation above. Therefore the child edge count is at most $2M/r+o(M)<(1001/10000)M$ eventually. All bounds are uniform, since the active child inputs at each step of the induction have $M>H$.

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

For active t we have $i<u_d$, and in particular $D_t=B/2^i\ge2^{a_d-u_d}=2^{a_{d-1}+\tau}$. The ratio of the inherited precision to $MD_t/u_d$ is at most $O(\lambda^{7/2}2^{-\tau})$, since $M>H\ge s/\sqrt{\lambda}$ and $u_d=O(\lambda)$. The ratio of $3M(a+1)$ to that same target is at most $O(\lambda^2 2^{-\tau})$. Both tend to zero uniformly by $2^\tau\ge(\lambda+2)^{16}$. Thus the leading precision still comes only from $6hD_t$, even though each increase in a now uses $u_d+\tau$ rather than $2u_d$. As $u_d\to\infty$ and $M/u_d\to\infty$ uniformly, $h=(1+o(1))M/u_d$ and eventually $p_t\le(6001/1000)MD_t/u_d$. In particular the precisions remain polynomial in s.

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
 N_*=\frac{40001}{10000r^2}\frac{M}{D}
$$
eventually, uniformly over every active call. To see this, in the packing write $P(\gamma)=P_{\mathcal C(\gamma)}$. We have
$$
 \sum_\gamma |P(\gamma)-M/Q|
 \le \sum_\gamma |N_\gamma-M/Q|+\sum_\gamma(P(\gamma)-N_\gamma)=o(M).
$$
Both terms are $o(M)$ by the real-load deviation and padding estimates in 4.2, which cover the root and every descendant. For a specific unordered pair of distinct symbols in coordinate i, exactly $2Q/r^2$ of the ordered label pairs carry those two symbols in that coordinate. Thus the packets with those symbols have at most $(2/r^2+o(1))M$ padded slots in total. Each packet has B slots and at most $2B/D$ tiles, and each tile yields at most one variable per weight. Multiplying these bounds gives the asserted $N_*$.

Enumerate vectors $(b_e)_e$ of nonnegative integers indexed by the $\binom r2=190$ pairs, with sum less than $p_t$. This is a polynomial number of vectors since $p_t$ is polynomial and r is fixed. A pair label encodes exactly the component of a mode tuple on e with total weight $b_e$. For each e compute the exact number $A_e$ of such components. For weights $w_1,\ldots,w_k$ on e, use the integer table counting suffix completions
$$
 C_{j,h}=C_{j+1,h}+C_{j,h-w_j},\qquad
 C_{k+1,h}=[h=0],
$$
where the second term is zero at negative remaining weight. The first term sets exponent j to zero and the second removes one copy of its weight. This table has polynomially many entries, each of polynomial bit length because all exponents are at most $p_t$ and k is polynomial. A component can be unranked from its index by fixing each exponent in increasing order and skipping the block of $C_{j+1,h-mw_j}$ completions for each candidate exponent m until the index falls in the selected block. This uses polynomial bit time and space per label. If any $A_e$ vanishes, skip the vector. Otherwise give e width $c_e=\lceil\log_2 A_e\rceil$ and set every use of a label with index at least $A_e$ to weight zero.

For one budget vector, compute for each group g the table indexed by the labels of its $r-1$ incident pairs. Given a table key, unrank those labels to obtain all modes incident to g and compute the corresponding child contraction from 4.4. No mode off these pairs appears in the child's description or value. The network on the r group vertices with pair labels and these unary tables has value equal to the sum of products of children over all global tuples of precisely the specified pair weights. Each admissible tuple appears for exactly one budget vector. Summing the network values over the vectors therefore gives the interpolation value modulo $2^{p_t}$.

For a pair with $b_e>0$, the generating series at any $\theta>0$ bounds $A_e$ by
$$
 \exp\left(\theta b_e+N_*\sum_{j\ge1}-\ln(1-e^{-\theta j})\right)
 \le \exp\left(\theta b_e+\frac{1645N_*}{1000\theta}\right).
$$
The bound on the logarithm sum follows by expansion into $\sum_{h\ge1}1/(h(e^{\theta h}-1))$ and then $\sum h^{-2}/\theta<1645/(1000\theta)$, bounding the tail after the first 100 terms by the integral $1/100$. The exact rational $\sum_{i=1}^{100}1/i^2+1/100$ is less than $1645/1000$ by integer addition and comparison. This check can use denominator $(100!)^2$. For $b_e=0$, $A_e=1$. Optimize at $\theta=\sqrt{1645N_*/(1000b_e)}$ in the positive case. For any set of k pairs, summing widths and using Cauchy–Schwarz and $\sum b_e<p_t\le(6001/1000)MD/u_d$ gives
$$
 \sum_{e\text{ in the set}} c_e
 \le k+\sqrt{k\,\Xi}\,\frac{M}{\sqrt{u_d}},
 \qquad
 \Xi=\frac{4(1645/1000)(40001/10000)(6001/1000)}{(6931/10000)^2\,20^2}.
$$
Here $\ln 2>6931/10000$, from the first four terms of $2\sum_{j\ge0}(1/3)^{2j+1}/(2j+1)$, obtained by integrating $2/(1-z^2)$ from 0 to $1/3$. We have $19\Xi<(396/100)^2$ by rational arithmetic. Thus each group table key has width at most $19+(396/100)M/\sqrt{u_d}$.

For the r-vertex mode network we use an exact rectangular multiplication routine. The classical Coppersmith–Winograd bound over $\mathbb Q$ in bilinear rank form gives $\inf_{m\ge2}\log_m R_{\mathbb Q}(m)<2.376$, where $R_{\mathbb Q}(m)$ is the rank of the square $m$-by-$m$ matrix multiplication tensor. See D. Coppersmith and S. Winograd, *Matrix Multiplication via Arithmetic Progressions*, Journal of Symbolic Computation 9 (1990), 251–280, Sections 2 and 8, [DOI 10.1016/S0747-7171(08)80013-2](https://doi.org/10.1016/S0747-7171(08)80013-2). With base field $\mathbb Q$, the consequence used here is a fixed certificate with dimension $m\ge2$, rank $R$ and $R^{125}<m^{297}$. Its three rational coefficient arrays $\alpha,\beta,\eta$ satisfy
$$
 \sum_{a=1}^R\alpha_{a,i,j}\beta_{a,k,l}\eta_{a,u,v}
 =[i=u][l=v][j=k]
$$
for every six indices. In particular $R\ge m^2$ by flattening in the output index, since the different output entries have disjoint nonempty monomial supports. A deterministic finite search obtains the certificate by enumerating binary encodings of $m,R$ and the three arrays in length-then-lexicographic order and testing the integer inequality and all coefficient equalities. This search has finite absolute cost independent of n by the theorem. One can perform it afresh and charge its full constant time.

With a common positive denominator E, clear each array by multiplying by E. For a square of dimension $m^j$, recursively apply those three integer arrays to blocks, then the resulting output is $E^{3j}$ times the exact product. This follows by induction on j from the displayed coefficient identity and ordinary scalar multiplication at the leaf. Carry out this computation on integer polynomial-coordinate lifts in $\mathbb Z[U]/(f)$. This is the same algebra used for entries modulo $2^{p_t}$ in 4.1, with the reduction modulo $2^{p_t}$ deferred. Divide every coordinate result exactly by $E^{3j}$ and reduce it modulo $2^{p_t}$, recovering the correct matrix over $\mathcal O_{p_t}$ without using any inverse of E in that ring. All coefficient integers in the computation have polynomial bit length: $j=O(n+1)$, the fixed linear arrays at each level multiply the maximum magnitude by constants, and $p_t$ is polynomial. At the leaf a single coordinate-polynomial multiplication and monic reduction can increase bit length by at most a polynomial in $e+p_t+n$, since it operates on degree below $2e$ and uses binary integer coefficients for f. Modulus reduction at the end and exact division use polynomially many bit operations per entry.

Process each square recursion on a fixed number of tapes. Sort coordinate indices in recursive block order, interleaving their base-m digits from the most significant end. Each child operand is a fixed linear combination of parent blocks, obtained by aligned sequential scans. Compute one child, combine its returned entries into the current output with scans, then prepare the next one. Only the current node's delimited segments are accessed and large heads return to their segment ends before recursion. Work at each node is polynomial in n times the square of its dimension, because m and R are constants. The recurrence with R children of dimension divided by m has total cost $\operatorname{poly}(n)S^{297/125}$ on square dimension S, including the possible extra logarithmic factor if $R=m^2$.

For a product with dimensions $A,B,C$ equal to powers of two (input shapes $A$-by-$B$ and $B$-by-$C$), tile all three by squares of side $S=m^j$, the smallest such power at least $\min(A,B,C)$. Pad incomplete tiles by zeros. There are $O(ABC/S^3)$ triples of blocks, since $S\le m\min(A,B,C)$. Their work, including all squared input and output tile volumes, is
$$
 \operatorname{poly}(n)\frac{ABC}{\min(A,B,C)^{78/125}} .
$$
This bound also covers writing the padded inputs and outputs, since $A,B,C$ are each at least their minimum. Implement the tile requests as tagged streams: for each block triple request the entries of its two operands, sort by source key, merge with the source streams, then sort by triple and local index. Process the pairs of square operands in that order, and emit partial outputs tagged by destination and shared block index. Sort by destination and add all partial entries there. The number of records is polynomial in n times the total squared tile volume, and bottom-up merge passes on fixed tapes cost polynomial per record, with all record lengths and logarithms of stream sizes polynomial. No random access to the source matrices is charged as a single step.

In logarithmic dimensions $x,y,z$, rectangular multiplication thus costs $\operatorname{poly}(n)2^{x+y+z-(78/125)\min(x,y,z)}$. Each of x,y,z below is a sum of widths of a disjoint set of pairs. For sets with counts $k_1,k_2,k_3$, the weighted form of the Cauchy–Schwarz width bound gives logarithmic cost, up to a constant, at most
$$
 \sqrt{\Xi\bigl(k_1+k_2+k_3-(13416/15625)\min(k_1,k_2,k_3)\bigr)}\ M/\sqrt{u_d}.
$$
In fact $x+y+z-(78/125)\min(x,y,z)$ is the maximum of three linear combinations, each multiplying one coordinate by $47/125$ and others by 1. For any such combination, sum the weighted $c_e$ bounds before Cauchy–Schwarz, so the sum of squared weights is the total count minus $13416/15625$ of the discounted count. The additive ceilings cost at most the number of pairs. This estimate covers all table entry outputs as well.

For the final four-set contraction we also use a fixed exact rank certificate for shape $m^2$-by-$m$-by-$m^2$ with $R^{1000}<m^{4001}$. Section 4.7 proves the asymptotic rank of the $4$-by-$2$-by-$4$ shape is at most $2^4$ over $\mathbb Q$, which implies this strict-slack certificate for a large enough tensor power with $m=2^j$. Find it by the finite binary search already described, testing exact coefficient identities for these dimensions. We have $R\ge m^4$ by flattening the output entries. Its preprocessing cost is fixed and charged.

At recursive scale $S=m^j$, the three axes have lengths $S^2,S,S^2$. Apply the denominator clearing and aligned block scans already proved, using $m^2,m,m^2$ blocks on the respective axes. A node has at most a fixed multiple of $S^4$ entries to scan. The exact arithmetic, polynomial bit length and denominator recovery hold by the same coefficientwise integer identity, including over the polynomial-coordinate algebra before reduction. The recurrence has $R$ children with scale $S/m$, so the costs fit $\operatorname{poly}(n)S^{4001/1000}$. For arbitrary axes $A,B,C$, use the smallest $S=m^j$ at least $\min(\sqrt A,B,\sqrt C)$, tile using axes $S^2,S,S^2$, and pad incomplete blocks by zero. There are $O(ABC/S^5)$ triples because the smallest axis in the corresponding scale changes by only a fixed factor when rounded to S. Use the same tagged sequential block requests, joins and merging of output tiles; their squared volume is bounded by the multiplication clock. Thus for log dimensions $x,y,z$, the cost has exponent at most
$$
 x+y+z-(999/1000)\min(x/2,y,z/2).
$$
Output and input sizes are included, since subtracting this term leaves at least the sum of any two log dimensions.

We select an adaptive partition of the 20 mode groups into four sets of five. Let $w_e=c_e$ be the key widths on the 190 pairs and $W=\sum_e w_e$. As before the individual width estimates and the exact budget give $\|w\|_2\le\sqrt{\Xi}\,M/\sqrt{u_d}+\sqrt{190}$. In a uniform labeled partition write $x_{ij}$ for the six cross widths, $I_i$ for the four internal widths, $S=\sum_{i<j}x_{ij}$, $\bar x=S/6$, and $\bar I=(W-S)/4$. Define $D_X^2=\sum_{i<j}(x_{ij}-\bar x)^2$ and $D_I^2=\sum_i(I_i-\bar I)^2$.

Build each set of five by splitting into sizes two and three with a minimum-width bridge, whose width is at most $3I_i/5$ by averaging over all such splits. Recursively assemble the halves by the square-based rectangular routine. For a subset of size at most three, the weighted pair-count bound is at most $3(20-3)+(4/25)2<52$, using the square routine's discount, so these smaller merges cost at most $\sqrt{52\Xi} M/\sqrt{u_d}+O(1)$ in the exponent. The top merge for one set costs at most its exterior width plus its chosen bridge width, even ignoring the faster matrix savings. Each exterior width has three out of the six cross entries. Its difference from $S/2$ is at most $\sqrt{3/2}D_X$, by the centered norm of its indicator vector. Similarly $I_i\le\bar I+\sqrt{3/4}D_I$. Thus the maximum top merge exponent is at most
$$
 G=(7/20)S+(3/20)W+\sqrt{3/2}D_X+(3/5)\sqrt{3/4}D_I .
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

Put $\mu_0=15/19$, the probability that a fixed pair is cross, and $w_e^\circ=w_e-W/190$. We use the exact covariance matrices for four functions on edges of an independent uniform labeled balanced partition. The functions are the centered cross indicator; the difference of the $12$ and $13$ cross indicators; the difference of the $12$ and $34$ cross indicators; and the difference of the internal indicators for sets 1 and 2. Their covariance entries are
$$
 \begin{array}{c|rrr}
 &\text{diagonal}&\text{shared endpoint}&\text{disjoint}\\\hline
 S   &60/361&-10/1083&20/18411\\
 X_a &5/19&5/228&-20/2907\\
 X_d &5/19&10/171&-5/323\\
 I   &2/19&1/57&-14/2907
 \end{array}
$$
For each entry use the first edge $(0,1)$ and the second respectively $(0,1),(0,2),(2,3)$. Sum the product of the two indicated indicator expressions over the $4^k$ assignments of their k distinct vertices to symbols, using probability for an ordered assignment $s_0,\ldots,s_{k-1}$ equal to $\prod_{\ell=0}^{k-1}(5-\#\{j<\ell:s_j=s_\ell\})/(20-\ell)$. This gives the displayed rational entries. Each covariance annihilates the constant edge vector, because the total of its defining function over all unordered edges is zero in every balanced partition.

On zero-sum edge vectors the adjacency matrix for sharing an endpoint has eigenvalues 16 and $-2$. Indeed the vertex-edge incidence matrix U satisfies $UU^\mathsf{T}=18I+\mathbf1\mathbf1^\mathsf{T}$, and adjacency is $U^\mathsf{T}U-2I$. Decompose into the image from zero-sum vertex vectors and the kernel of U, so the disjoint adjacency is $-I$ minus adjacency on both. A covariance row $(d,a,b)$ thus has eigenvalues $d-b+16(a-b)$ and $d-b-2(a-b)$. Substitution gives maximum eigenvalues $60/323,125/171,250/171,80/171$ for the four rows. For six numbers, sum of squares about their mean is $1/6$ of the sum of squared pair differences. The six cross indices have twelve overlapping pairs and three disjoint pairs, so
$$
 \mathbb E (S-\mu_0W)^2\le(60/323)\|w^\circ\|_2^2,\qquad
 \mathbb E D_X^2\le(125/57)\|w^\circ\|_2^2.
$$
The second constant is $2\cdot125/171+(1/2)\cdot250/171$. With four internal indices there are six pair differences, all equivalent, so $\mathbb E D_I^2\le(40/57)\|w^\circ\|_2^2$.

Put $d_0=1901/6000$ and $\kappa=d_0\mu_0-3/20=761/7600$. Then $\max(F,G)=F+[V-\kappa W]_+$, where
$$
 V=d_0(\mu_0 W-S)+(\sqrt{3/2}-817/1000)D_X+(3/5)\sqrt{3/4}D_I .
$$
By the exact covariance bounds and the triangle inequality in $L^2$, the norm of V is at most $(1178/1000)\|w^\circ\|_2$, using respective rational bounds $137/1000,605/1000,436/1000$ for the three coefficients and $\sqrt{3/2}<1225/1000$. Likewise $(817/1000)\mathbb E D_X\le(121/100)\|w^\circ\|_2$. For positive W set $A_0=(4001/6000)\mu_0\sqrt{190}$, $K_0=\kappa\sqrt{190}$, $t=W/(\sqrt{190}\|w\|_2)$ and $z=\|w^\circ\|_2/\|w\|_2$. Then $t^2+z^2=1$ and the expected maximum divided by $\|w\|_2$ is at most
$$
 A_0t+(121/100)z+\min\left((1178/1000)z,\frac{(1178/1000)^2z^2}{4K_0t}\right),
$$
using $[v-k]_+\le |v|$ and $[v-k]_+\le v^2/(4k)$ for $k>0$. By squaring $7256/1000<A_0<7257/1000$ and $K_0>138/100$. For $t\le4/5$ the first branch is bounded by the endpoint value $(7257/1000)(4/5)+(2388/1000)(3/5)<737/100$, since the upper bound increases on that interval (differentiate and use $t/\sqrt{1-t^2}\le4/3$). For $t\ge4/5$, use $t\le1-z^2/2$ and the second branch. The result is at most $7257/1000+(121/100)z-(33/10)z^2\le7257/1000+(121/100)^2/(4(33/10))<737/100$, because $7256/2000-(1178/1000)^2/(4(138/100)(4/5))>33/10$. For zero widths the costs are zero. Hence choosing the best one of the fixed set of balanced partitions with its best matching and minimum bridges bounds the simultaneous exponent by $(737/100)\|w\|_2$. Smaller merges still have the universal $52$-pair bound. Rational inequalities $\Xi(737/100)^2<(669/100)^2$ and $52\Xi<(669/100)^2$ prove the nonrecursive exponent bound $(669/100)M/\sqrt{u_d}+O(1)$.

Outside recursion, keep all large streams on delimited tape segments. Bottom-up merge sort, as used by the tile operations, alternately splits runs onto two streams, merges corresponding runs by sequential copying, then doubles the run length; the number of passes is logarithmic in the number of records. The number of tapes does not depend on n. Before starting the child phase of a budget vector place each large-tape head at its current segment end, charged once to the previous vector or just begun segment. During child construction completed tables are idle and the table being written is append-only. Thus every child appends a fresh segment of each tape immediately, works only in those top segments and discards them on return without scanning any ancestor stream. After the last child call for the vector perform the local matrix and merge calculations, then discard that vector's streams. Store polynomial-length counters and descriptions separately for every active depth. This accounts for lookup, access, copying, and cleanup of all tables within the stated tape bound.

### 4.6. Total clock

At each active node put $R_d=M/\sqrt{u_d}$. There are only polynomially many interpolation centers, values, groups, and pair-weight budget vectors. The number of child calls is at most $\operatorname{poly}(n)2^{(396/100)R_d}$, by the key width bound for the group tables. Apart from gate-entry evaluations, all nonrecursive work is at most $\operatorname{poly}(n)2^{(669/100)R_d}$ tape steps. Polynomial constants here are uniform over calls. Entry evaluation in the contraction leaf and in constructing a packet uses only its own stored polynomial description as in 4.4, with at most $2^{O(B\log s+s^{3/4})}=2^{o(s/\sqrt{\lambda})}$ work uniformly across depths, including the original first-gate entries; if evaluating an entry during the nonrecursive work, this extra factor is also subleading even when accumulated across the $O(\log\lambda)$ depths.

Set $X=(43/10)(600001/100000)s/\sqrt{\lambda}$ and $\rho=(1001/10000)\sqrt{65/4}<405/1000$. For every active call $R_d\le X\rho^d$ using the edge decay from 4.2, the root edge count $6J^2\le(600001/100000)s$ eventually, the floor bound on $u_d$, and $(43/10)^2>10000/541$. Thus the sum of the logarithm of call multiplicities above depth d and the local active-work logarithm at d is bounded, before subleading terms, by
$$
 \frac{396}{100}X\sum_{j<d}\rho^j+\frac{669}{100}X\rho^d
 \le \frac{669}{100}X.
$$
Indeed $396/100 < (669/100)(1-\rho)$. At a leaf the corresponding bound is $ (396/100)X/(1-\rho) + H + o(s/\sqrt{\lambda})$, since the leaf enumerates all assignments of at most H edges. We have $H\le(101/100)s/\sqrt{\lambda}$ eventually; including the leaf contribution this exponent is below $(1733/10)s/\sqrt{\lambda}$ eventually, since $(396/100)(43/10)(600001/100000)/(595/1000)+101/100<(1733/10)$. The count of depths and accumulated polynomial factors add only $O(\lambda\log\lambda)$ exponent bits. Because $ (669/100)(43/10)(600001/100000)<(1733/10)$, the total tape clock for one query is eventually at most $2^{(1733/10)s/\sqrt{\lambda}}$, including all subleading factors. The ratio $L(n)/\lambda$ tends to one, and multiplying by at most $2n$ queries and applying the stack simulation gives the $O(2^{174n/\sqrt{L(n)}})$ worst-case bound with a fixed outer constant. Finite exceptional lengths fit the same constant.

### 4.7. The half-inner-dimension rank bound

Here is the argument for the only recent matrix rank premise used in the four-way assembly. It is the half-inner case of P. Uznański, *Rectangular matrix multiplication from polynomial products*, [arXiv:2610.10494v2](https://arxiv.org/abs/2610.10494v2), Proposition 5.2 and Corollary 1.2, reconstructed below. The standard theorem used is Strassen's asymptotic spectrum theorem for three-factor tensors over $\mathbb C$, *The asymptotic spectrum of tensors*, J. Reine Angew. Math. 384 (1988), 102–152, [DOI 10.1515/crll.1988.384.102](https://doi.org/10.1515/crll.1988.384.102). It identifies asymptotic rank with the maximum of the tensor characters: these are functions $\phi$ which are additive under direct sum, multiplicative under tensor product, monotone under factorwise linear substitution, and one on a single scalar product. Over $\mathbb C$, each character is also monotone for polynomial degenerations obtained by Laurent substitutions with finite limit. For a degree-e polynomial degeneration, interpolate the Nth tensor power from $Ne+1$ distinct nonzero parameter values. This expresses that power of the limit as a restriction of a direct sum of $Ne+1$ copies of the original power. Take $N$-th roots and let N grow.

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

For this tensor the rational asymptotic rank has the same upper bound. For any fixed complex exact rank decomposition of a fixed tensor power, its coefficient identities are polynomial equations with rational coefficients. They have a solution over $\overline{\mathbb Q}$ by the weak Nullstellensatz, since they have a complex solution (a nonzero polynomial-combination certificate of inconsistency over $\overline{\mathbb Q}$ would also work over $\mathbb C$). Its finitely many entries lie in a finite extension K of $\mathbb Q$. Use tensor powers over that fixed K before replacing multiplications in K by a fixed basis multiplication formula over $\mathbb Q$ and projecting output onto the rational coordinate. This increases the rank by at most a fixed factor $[K:\mathbb Q]^2$ independent of how many times that decomposition is tensored. Taking roots removes this factor, and then taking the infimum over the initial complex tensor powers proves the rational bound. Since $\langle4,2,4\rangle^{\otimes j}=\langle (2^j)^2,2^j,(2^j)^2\rangle$, this proves the existence of the rational certificate for the exponent threshold used above.

## 5. Strict comparison

Exact accepted Level 3 entry 24fc4739-7b64-40d2-869f-b251f6e412b5 has bound $2^{O(n/L(n)^{\gamma_3})}$ with $\gamma_3=\log_2(12/11)/2<1/2$. For an arbitrary f in the class proved here, take its fixed outer constant A so that $f(n)\le A2^{174n/\sqrt{L(n)}}$ eventually. Since $174L(n)^{\gamma_3-1/2}\to0$ and $\log_2(A)=o(n/L(n)^{\gamma_3})$, eventually $f(n)\le2^{n/(2L(n)^{\gamma_3})}$. This proves containment, and the single allowed prior witness $g(n)=2^{n/L(n)^{\gamma_3}}$ has $f(n)/g(n)\le2^{-n/(2L(n)^{\gamma_3})}\to0$. The claimed score is Level 4.
