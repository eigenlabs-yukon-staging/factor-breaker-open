# Deterministic factoring with binomial packet modes

Let $L(n)=\log_2(n+2)$ for input bit length n. One uniform deterministic finite-alphabet Mathlib TM2 computes Nat.minFac with time $O(2^{121n/\sqrt{L(n)}})$, with canonical Computability.encodeNat on input and output. The coefficient 121 is fixed, and the outer multiplicative constant is absolute. We use a direct multiplication network and the quantitative Boolean contraction theorem.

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

The starting deformation method is Theorem D.1 of OpenAI, *The Exponential Time Hypothesis is False*, revised 25 October 2026, in the [pinned theorem source](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/quantitative-reduction.tex#L24) and the [pinned contraction proof](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/quantitative-contraction.tex). Section 4 proves the scalar case for the present graph, charging every bit operation.

Simulate each of the fixed tapes by two TM2 stacks, holding the symbols left of the head and those at or right of it, each nearest first. A vacant top reads blank. A right move replaces the current symbol and pushes it onto the left stack. A left move writes the current symbol and pushes the popped left symbol, or blank, onto the right stack as the new head. Stationary writes change the right top. These use a bounded number of instructions with finitely many labels and finite control. Pop the Boolean input in least-significant-bit order. Push the binary output most significant bit first after stripping high zeros. Empty work stacks, restore the initial internal state with load and halt in the Mathlib haltList configuration with identity Boolean encodings. I/O and cleanup cost at most a polynomial multiple of tape time. Section 4 accounts for all tape accesses.

## 4. Proof of the contraction bound used in Section 3

This is a reconstruction of the method in the cited Appendix D specialized to scalar coefficients and the present two-layer graph. Write $s=n$, $\lambda=\lceil\log_2 s\rceil$, and $H=\lceil s/(2\lfloor\sqrt{\lambda}\rfloor)\rceil$. All assertions below are for sufficiently large $s$. The finite set of earlier lengths can be handled by directly enumerating candidate factors. The cutoff for the algorithm can equivalently be implemented by testing the relevant integer parameter inequalities and falling back to trial division if any fails.

### 4.1. Arithmetic and recursion parameters

Let $e=4\lambda$. Find an irreducible monic polynomial of degree e over $\mathbb F_2$ by enumerating the binary candidates and testing divisibility by all monic polynomials with degrees between 1 and $\lfloor e/2\rfloor$. There exists an irreducible of every positive degree by the finite-field existence theorem, and the enumeration costs $2^{O(e)}=\operatorname{poly}(s)$. Lift the same binary coefficients to a monic integer polynomial f and set
$$
 \mathcal O=\mathbb Z_{(2)}[U]/(f),\qquad F=\mathbb Q[U]/(f),\qquad \mathcal O_p=\mathcal O/(2^p).
$$
Here $\mathbb Z_{(2)}$ consists of rationals of odd denominator. The monic reduction of f is irreducible, so Gauss's lemma makes F a field. Use the basis $1,U,\ldots,U^{e-1}$ and coordinatewise divisibility by $2^j$. For a nonzero field element write $\nu$ for the minimum 2-adic valuation of its coordinates. It is additive on products: after removing the minimum powers of two, the reductions are nonzero in the field $\mathcal O/2\mathcal O$, whose product is nonzero. In particular any element of valuation zero is a unit in $\mathcal O$, since its multiplication matrix has determinant odd in $\mathbb Z_{(2)}$. In $\mathcal O_p$, multiply and reduce in the monic polynomial basis and invert units by solving modulo two and lifting an inverse via $x\gets x(2-ux)$. These operations and binary integer arithmetic cost polynomial bit time and space in $s+p$. The $2^e$ distinct binary coordinate vectors have unit pairwise differences. Degree-bounded polynomial interpolation over $\mathcal O_p$ at any number of distinct such points works by the product Lagrange formulas, computing only unit inverses.

A call at depth d carries a bipartite tensor network with M edges, desired precision p, and tensor entries given by algorithms. The two sides are called old and new, including at the root where they are the first and middle gate families. Each tensor description records the precision at which it was created; later it supplies the canonical residues of the coordinates of precisely that original precision, evaluated from its original stored description. When the same tensor is reused at greater working precision, the same coordinate integers are used, without changing which lifts they represent in $\mathcal O$. This preserves the old contraction modulo the old precision. The root tensors have precision $n+1$, scalar residues computed by the gate procedures. Isolated vertices may be directly multiplied into the value of the remaining network. Their entry evaluation obeys the same cost bound as the other vertices below.

At a call with $M\le H$, enumerate the $2^M$ bit assignments and sum their tensor products in $\mathcal O_p$. Otherwise let $r=20$, $\epsilon=5415/100000$ and set
$$
 u_d=\lfloor\epsilon\lambda16^{-d}\rfloor,\quad
 a_d=\sum_{j=0}^d(u_j+\tau),\quad \tau=16\lceil\log_2(\lambda+2)\rceil,\quad
 a_{-1}=0,\quad B_d=2^{a_d},\quad Q_d=r^{2a_d}.
$$
Every child has at most $(1001/10000)M$ edges. All degrees are $O(s^{3/4})$ and the degree on the new side below the root is at most $2B$ from the parent. The weaker $M\le Cs8^{-d}$ and the active cutoff $M>H$ give $d\le(\log_2\lambda)/6+O(1)$. $\lambda16^{-d}\ge c\lambda^{1/6}$, so $u_d\to\infty$ uniformly and $u_d\le M$ eventually. In particular $u_d\ge(541/10000)\lambda16^{-d}$ eventually since $5415/100000>541/10000$. Write $a=a_d$, $B=B_d$, $Q=Q_d$. The valuation budget gives $a\le(722/12500)\lambda+O((\log(\lambda+2))^2)$. Since $722/12500<5782/100000$ and $\log_2 20<4322/1000$ by $20^{500}<2^{2161}$, $B=O(s^{5782/100000})$ and $Q=O(s^{4998/10000})$. The degree and packing estimates close inductively by the child edge count below.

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

For active t we have $i<u_d$, and in particular $D_t=B/2^i\ge2^{a_d-u_d}=2^{a_{d-1}+\tau}$. The ratio of the inherited precision to $MD_t/u_d$ is at most $O(\lambda^{7/2}2^{-\tau})$, since $M>H\ge s/(2\sqrt{\lambda})$ and $u_d=O(\lambda)$. The ratio of $3M(a+1)$ to that same target is at most $O(\lambda^2 2^{-\tau})$. Both tend to zero uniformly by $2^\tau\ge(\lambda+2)^{16}$. Thus the leading precision still comes only from $6hD_t$, even though each increase in a now uses $u_d+\tau$ rather than $2u_d$. As $u_d\to\infty$ and $M/u_d\to\infty$ uniformly, $h=(1+o(1))M/u_d$ and eventually $p_t\le(6001/1000)MD_t/u_d$. In particular the precisions remain polynomial in s.

### 4.4. Recursive evaluation at each center

Fix a center t of positive multiplicity, put $i=\nu(t)<u_d$, $D=B/2^i$, and evaluate at one point $T=t+\alpha z$. Label each old vertex by its symbol at coordinate i, thereby giving r groups. The packet entries between ports in the same group are kept directly. The matrix at $t$ has no other entries: a surviving pair has $y-x=t$, an integer of valuation i, and therefore its two slot indices have opposite bits at i. The orientation convention for a differing symbol pair makes these ports members of the same group. A packet with equal symbols in that coordinate has only local entries.

For a packet with differing symbols, tile the columns as $y=y_0+H_0 j$ with $H_0=2^{i+1}$, $0\le y_0<H_0$, and $0\le j<D/2$. A crossing row x has the same bit i as $y_0$, so $t-y_0+x$ has valuation $v\le i$: valuation greater than i would give $y_0\equiv x+2^i\pmod{2^{i+1}}$. Write $A=T-y_0+x$. Each $A-H_0 h$ has valuation v. The Newton expansion is exact on this tile:
$$
 W_{xy}(T)=\frac{\chi(T)}{\chi'(0)}
 \sum_{b=0}^{D/2-1}\binom jb
 \frac{b!H_0^b}{\prod_{h=0}^b(A-H_0h)} .
$$
Indeed the b-th forward difference of $(A-H_0j)^{-1}$ at j is $b!H_0^b/\prod_{h=0}^b(A-H_0(j+h))$, by subtraction and induction. Inversion of the binomial difference formula recovers the sequence and terms with $b>j$ vanish. The first ratio has valuation at least $a+1$ by the center factorization in 4.3. Since $\nu(b!)=\sum_{k≥1}\lfloor b/2^k\rfloor=b-\operatorname{popcount}(b)$ and $\operatorname{popcount}(b)\le a-i-1$ on the tile, the coefficient of $\binom jb$ has valuation at least
$$
 a+1-v+b(i+1-v)+b-\operatorname{popcount}(b)\ge2b+2 .
$$
Compute it in the finite ring by factoring the known powers of two and inverting only odd parts, using the normalized center factors of 4.3. Products, factorials and binomial coefficients here have polynomial bit cost.

For each packet, tile and b use a variable Z of weight $2b+2$ representing $L_Z(X)=\sum_{\text{real }y\text{ in tile}}\binom jb X_y$. Its source is the tile's group and its target the other group of the packet. Its coefficient in each crossing row is the corresponding Newton coefficient. Each row is affine in its target variables. There is at most one variable per tile per even weight and none of odd weight. Omit variables of weight at least $p_t$, and discard all tuples with $\sum_Zw_Z\beta_Z\ge p_t$, since their coefficients vanish modulo $2^{p_t}$.

For each admissible tuple and each group g, form one child. Put all old vertices of group g on one side, keeping their port incidences within the child. Make one new vertex on the other side per packet, carrying the incidences for the real row and column ports of g in this packet. Give that packet tensor the coefficient of the target monomial in the product of affine factors for the row ports of g, keeping local column bits as arguments. Multiply this coefficient by $\prod_{Z:\,\mathrm{source}(Z)=g}L_Z(X)^{\beta_Z}$ for the packet's source variables. A positive exponent with no source column gives zero; the empty product is one. Distributivity gives the contraction at T modulo $2^{p_t}$ as the sum over admissible tuples of products of the r child contractions. Specifically, coefficients in the independent row factors separate by target group and packet, while every substituted variable depends only on source column bits in its packet. After this separation, the old tensors and the new packet tensors factor across groups, and all old port-bit assignments are summed exactly once in the group product. This argument proves exactness of the recursion by induction from the leaf contractions and Hermite recovery.

The size and degree bounds for children were established in 4.2. A packet tensor entry can be evaluated by enumerating term selection in the product of at most B row factors. There are only polynomially many candidate terms per factor, since all parameters and precisions are polynomial in s. For each selection check the exponent tuple and accumulate the coefficient in the finite ring. This costs $2^{O(B\log s)}$ bit time and polynomial space. The remaining powers are evaluated by repeated squaring. The entry routine uses the packet's creation-time data, row factors and precision, with no calls to old tensor entry routines. For a retained tensor keep its original description by reference and use the entrywise lifts specified in 4.1. This prevents an uncharged composition of entry costs along the recursion. The total number of vertices and descriptions along any path is polynomial, because there are polynomially many ports and packets generated at each of $O(\log\lambda)$ depths.

### 4.5. Evaluating mode tuples with shared group tables

Fix one interpolation center and value. Partition all modes by the unordered pair $e=\{g,h\}$ consisting of their source and target groups. Every mode has such a pair since local contributions do not use modes. The number of modes of each even weight on a fixed pair is at most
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
 \exp\left(\theta b_e+N_*\sum_{j\ge1}-\ln(1-e^{-2\theta j})\right)
 \le \exp\left(\theta b_e+\frac{1645N_*}{2000\theta}\right).
$$
The bound on the logarithm sum follows by expansion into $\sum_{h\ge1}1/(h(e^{2\theta h}-1))$ and then $\sum h^{-2}/(2\theta)<1645/(2000\theta)$, bounding the tail after the first 100 terms by the integral $1/100$. The exact rational $\sum_{i=1}^{100}1/i^2+1/100$ is less than $1645/1000$ by integer addition and comparison. This check can use denominator $(100!)^2$. For $b_e=0$, $A_e=1$. Optimize at $\theta=\sqrt{1645N_*/(2000b_e)}$ in the positive case. For any set of k pairs, summing widths and using Cauchy–Schwarz and $\sum b_e<p_t\le(6001/1000)MD/u_d$ gives
$$
 \sum_{e\text{ in the set}} c_e
 \le k+\sqrt{k\,\Xi}\,\frac{M}{\sqrt{u_d}},
 \qquad
 \Xi=\frac{4(1645/1000)(40001/10000)(6001/1000)}{2(6931/10000)^2\,20^2}.
$$
Here $\ln 2>6931/10000$, from the first four terms of $2\sum_{j\ge0}(1/3)^{2j+1}/(2j+1)$, obtained by integrating $2/(1-z^2)$ from 0 to $1/3$. We have $19\Xi<(2795/1000)^2$ by rational arithmetic. Thus each group table key has width at most $19+(2795/1000)M/\sqrt{u_d}$.

For the r-vertex mode network we use an exact rectangular multiplication routine. Section 4.7 gives square rational asymptotic rank exponent at most $9/4$. In particular there is a fixed square certificate with side $m≥2$ and rank $R^{125}<m^{297}$. Its three rational coefficient arrays $\alpha,\beta,\eta$ satisfy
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

For the final contraction, Section 4.7 supplies a fixed certificate for axes $m^2,m,m^2$ with $m$ a power of two and $m^4\le R<m^{4001/1000}$. Search, lift coefficients and scan blocks as above. At scale S the node scans $O(S^4)$ entries and recurses on R blocks at scale $S/m$. Tile axes $A,B,C$ by blocks $S^2,S,S^2$ using the least power S of m at least $\min(\sqrt A,B,\sqrt C)$. The $O(ABC/S^5)$ block triples cost $\operatorname{poly}(n)ABC/S^{999/1000}$ including requests and joins. For log dimensions $x,y,z$ the exponent is at most $x+y+z-(999/1000)\min(x/2,y,z/2)$, also bounding each input and output area.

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

### Shape-sensitive multiplication

For sorted logarithmic dimensions $a\ge b\ge c\ge0$, Section 4.7 proves the asymptotic rank exponent bound
\[
 \Phi(a,b,c)=a+b+
 \begin{cases}
 0,&c\le ab/(a+b),\\
 [c(a+b)-ab]^2/(4abc),&c>ab/(a+b).
 \end{cases}
\]
Use the zero first branch at zero arguments. Extend by sorting before evaluation. This gives a uniform tape algorithm for integer log dimensions $x,y,z$, with exponent at most $\Phi(x,y,z)+(1/5000)\max(x,y,z)$ up to polynomial factors. Here is the required discretization. The expression is homogeneous, continuous, and $3$-Lipschitz in the $\ell_1$ norm. In the second branch $b/2\le c\le b$, $b-c\le b^2/(a+b)$. Differentiate the equivalent formula $(a+b+c)/2+(ab/c+ac/b+bc/a)/4$: the derivative in a is bounded in absolute value by $3$ since $b/c\le2$; in b use $0\le a/c-ac/b^2\le4$; in c use $0\le ab/c^2-a/b\le8$. The first branch is linear, the formulas agree on their interface, and continuity at the axes follows since the squared excess is at most $b^2/(2a)$ in the second branch. A line segment crosses only finitely many sorted and algebraic branch boundaries unless it lies on one, with the boundary case obtained by continuity. This proves the Lipschitz bound.

With $K=2^{18}$ and $A=\max(x,y,z)>0$, take three grid integers $h_i=\lceil K x_i/A\rceil$, where $x_i$ are the three log dimensions. For each fixed shape h there is a fixed rational rank formula for block lengths $m^{h_i}$ with $R<m^{\Phi(h)+1}$, by the asymptotic rank result applied to the tensor with axes $2^{h_i}$ and then taking a sufficiently large power. Use the same finite certificate search, denominator clearing and tape recursion as above. The maximal input/output table area of the block is at most its rank by flattening, so its powers have the same rank bound times a polynomial factor. Pad to the smallest common power $j$ with $m^{Kj}\ge2^A$. The three padded dimensions dominate the desired ones and the exponent is at most $(\Phi(h)+1)A/K+O(1)\le\Phi(x,y,z)+10A/K+O(1)$. Here $10/K<1/5000$. All shapes and their searches are from one fixed finite grid, and the bound includes their fixed time and the tape scans. Zero axes are allowed, since a zero logarithmic dimension is an axis of length one. If A is zero use scalar multiplication.

For nearby cross widths there is a quadratic terminal penalty. Normalize by $S>0$, put $D=D_X$, and suppose $D\le S/14$. Use a matching j whose $m_j$ is largest, so its mean error $e=e_j\ge0$ and $e\le D/\sqrt3<(3/5)D$ unless $D=0$. In either final multiplication let $P=x+z=2S/3-2e$ be its outer width sum, $v=(x-z)/2$, and $y$ the inner width $m_j\pm d_j$. Each outer width is a sum of two cross entries, hence at least $S/3-\sqrt{4/3}D$, and $y\le S/6+D$ by the norm of a centered coordinate indicator. Thus the inner width is smallest, and all three widths are positive. We have $P\ge(29/50)S$, $v^2\le D^2-2D_j^2$, and $1-4v^2/P^2\ge939/1000$, using $D\le S/14$. The bound on $v$ follows since the two other matched pairs supply the two deviations whose signed sum is $v$. Put $q=(y-P/4+v^2/P)_+$. If $q>0$, then $xz=P^2/4-v^2$ and $y\ge P(1-4v^2/P^2)/4$. The excess in $\Phi(x,y,z)$ is consequently at most
\[
 4q^2/[P(1-4v^2/P^2)^2] \le (79/10)q^2/S.
\]
The same bound holds for $q=0$. We have $q\le(3/2)e+D/\sqrt2$: use $y-P/4\le(3/2)e+D_j$, and note that $u+(D^2-2u^2)/P$ increases on $0\le u\le D/\sqrt2$ since $4D/\sqrt2<P$. Its endpoint value bounds $D_j+v^2/P$. Expanding the square, the part linear or quadratic in e satisfies
\[
 \frac{79}{10}\left(\frac94 e^2+\frac{3}{\sqrt2}eD\right)/S
 \le \frac{79}{140}\left(\frac{27}{20}+\frac{213}{100}\right)e\le2e .
\]
This cancels the subtraction in $P=2S/3-2e$, leaving $\Phi(x,y,z)\le2S/3+4D^2/S$. The final entrywise sum fits the same bound. The grid overhead just proved is at most $S/5000$. For $D>S/14$, the earlier matcher using the fixed half-inner rank gives $F\le(4001/6000)S+(817/1000)D\le(2/3+1/5000)S+12D^2/S$. Thus for every partition with $S>0$ there is an executable choice satisfying
\[
 F'\le aS+12D_X^2/S,\qquad a=2/3+1/5000.
\]
Select the nearby case by comparing squared integers and otherwise use the fixed-shape matcher. Both costs can also be compared and the cheaper used. If $S=0$ the final product contracts scalars.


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

We compare the original linear terminal bound and the new quadratic bound together with G. Let $t=W/(\sqrt{190}\|w\|_2)$, $z=\|w^\circ\|_2/\|w\|_2$ for positive W, so $t^2+z^2=1$. For $t<19/20$ the original linear terminal clock gives the expectation estimate with leading coefficient $A_0=(4001/6000)\mu_0\sqrt{190}$ and positive part $V-\kappa W$ as follows. Here $d_0=1901/6000$, $\kappa=761/7600$, and
\[
 V=d_0(\mu_0W-S)+(\sqrt{3/2}-817/1000)D_X+(3/5)\sqrt{3/4}D_I.
\]
The moments above yield $\|V\|_{L^2}\le(1178/1000)\|w^\circ\|_2$, by summing bounds $137/1000,605/1000,436/1000$ for its three terms. Also $(817/1000)\mathbb E D_X\le(121/100)\|w^\circ\|_2$. Using $[v-k]_+\le |v|$ or $v^2/(4k)$ at $k=\kappa W>0$, the normalized expectation is at most
\[
 A_0t+(121/100)z+\min\left((1178/1000)z,\frac{(1178/1000)^2z^2}{4\kappa\sqrt{190}\,t}\right).
\]
We have $7256/1000<A_0<7257/1000$, $\kappa\sqrt{190}>138/100$. For $t\le4/5$ the first branch is at most its endpoint value, by the derivative of $ (7257/1000)t+(2388/1000)\sqrt{1-t^2}$, giving less than $7314/1000$. For $4/5\le t<19/20$ the second branch and $t\le1-z^2/2$ bound it by $7257/1000+(121/100)z-(33/10)z^2$. Here $z>312/1000$, and the last quadratic decreases on this range, giving a value less than $7314/1000$ at $312/1000$.

For $t\ge19/20$, use the quadratic width bound for the final clock. Deterministically
\[
 S\ge \mu_0 W-\sqrt{190\mu_0(1-\mu_0)}\,\|w^\circ\|_2\ge (17/2)\|w\|_2.
\]
The first inequality is Cauchy–Schwarz for the centered indicator of cross edges (exactly 150 such edges), and the second uses $t\ge19/20$, $z\le313/1000$. Therefore $\mathbb E(12D_X^2/S)\le[12(125/57)/(17/2)]z^2\|w\|_2$. The difference of G from $aS$ equals $V'-\kappa' W$, where $d'=a-7/20$, $\kappa'=d'\mu_0-3/20$ and $V'=d'(\mu_0W-S)+\sqrt{3/2}D_X+(3/5)\sqrt{3/4}D_I$. Its $L^2$ norm is at most $2388\|w^\circ\|_2/1000$ by the same three moments, using coefficients $137/1000,1815/1000,436/1000$. We have $\kappa'\sqrt{190}>138/100$ and $7256/1000<a\mu_0\sqrt{190}<7257/1000$ by squaring. Use $\max(F',G)\le aS+12D_X^2/S+[V'-\kappa' W]_+$ and the positive-part square bound. Its normalized expectation, using $t\le1-z^2/2$, is at most
\[
 \frac{7257}{1000}+
 \left(\frac{12(125/57)}{17/2}
       +\frac{(2388/1000)^2}{4(138/100)(19/20)}
       -\frac{7256}{2000}\right) z^2
 <\frac{7314}{1000},
\]
where the coefficient is positive and $z^2\le39/400$. Thus either way one balanced partition simultaneously meets the bound $ (7314/1000)\|w\|_2$. The zero-width case has scalar tables. Choose the best partition by exact rational comparisons of the upper clock exponents in the selected routines, including the minimum bridges. The small-subset bound is unchanged. Since $\Xi(7314/1000)^2<(4689/1000)^2$ and $52\Xi<(4689/1000)^2$, the nonrecursive cost fits $(4689/1000)M/\sqrt{u_d}+O(1)$ in its exponent. The key widths bound the child calls.


Store large tables in delimited tape segments and use bottom-up sequential merge sort with logarithmically many passes. Before a budget vector's child phase move heads to their segment ends, charged to the old or new segment. Completed tables stay idle and the current table is append-only. A child only appends, accesses and discards its own top segments. Thus it never scans ancestor streams. Do local joins after the child phase and discard the vector's streams. Keep polynomial-length counters and descriptions separately by depth.

### 4.6. Total clock

At an active node let $R_d=M/\sqrt{u_d}$. Polynomially many centers, values, groups and budget vectors give $\operatorname{poly}(n)2^{(2795/1000)R_d}$ child calls via the key-width bound. Local work costs $\operatorname{poly}(n)2^{(4689/1000)R_d}$, times the entry evaluation cost. By 4.4 each entry uses only its polynomial description and costs $2^{O(B\log s+s^{3/4})}$ even at a leaf. Across $O(\log\lambda)$ depths these factors still contribute $o(s/\sqrt\lambda)$ exponent bits.

Set $X=(43/10)(600001/100000)s/\sqrt{\lambda}$ and $\rho=(1001/10000)4<401/1000$. For every active call $R_d\le X\rho^d$ using the edge decay from 4.2, the root edge count $6J^2\le(600001/100000)s$ eventually, the floor bound on $u_d$, and $(43/10)^2>10000/541$. Thus the sum of the logarithm of call multiplicities above depth d and the local active-work logarithm at d is bounded, before subleading terms, by
$$
 \frac{2795}{1000}X\sum_{j<d}\rho^j+\frac{4689}{1000}X\rho^d
 \le \frac{4689}{1000}X.
$$
Here $2795/1000<(4689/1000)(1-\rho)$. At a leaf, the exponent is at most $(2795/1000)X/(1-\rho)+H+o(s/\sqrt\lambda)$ with $H\le(51/100)s/\sqrt\lambda$ eventually. Both leading coefficients are below $12099/100$: the active bound uses $(4689/1000)(43/10)(600001/100000)$, and the leaf uses the same scale with factor $(2795/1000)/(599/1000)$ plus $51/100$. Depths and polynomial factors contribute $O(\lambda\log\lambda)$ more bits. Hence each query eventually costs at most $2^{(12099/100)s/\sqrt\lambda}$. Since $L(n)/\lambda\to1$, at most $2n$ queries with TM2 simulation fit $O(2^{121n/\sqrt{L(n)}})$. The constant absorbs finite exceptional lengths.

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

Exact accepted Level 3 entry 24fc4739-7b64-40d2-869f-b251f6e412b5 has bound $2^{O(n/L(n)^{\gamma_3})}$ with $\gamma_3=\log_2(12/11)/2<1/2$. For an arbitrary f in the class proved here, take its fixed outer constant A so that $f(n)\le A2^{121n/\sqrt{L(n)}}$ eventually. Since $121L(n)^{\gamma_3-1/2}\to0$ and $\log_2(A)=o(n/L(n)^{\gamma_3})$, eventually $f(n)\le2^{n/(2L(n)^{\gamma_3})}$. This proves containment, and the single allowed prior witness $g(n)=2^{n/L(n)^{\gamma_3}}$ has $f(n)/g(n)\le2^{-n/(2L(n)^{\gamma_3})}\to0$. The claimed score is Level 4.
