# Deterministic factoring with a quantitative windowed Fourier bound

For input length $n$ under Computability.encodeNat put $L(n)=\log_2(n+2)$. One uniform deterministic finite-alphabet Mathlib TM2 computes Nat.minFac with this input and output encoding in time at most $2^{c_* n/\sqrt{L(n)}+O(a(n)n/\sqrt{L(n)})}$, where
$$
 c_*=\frac{2\pi}{\ln2}\sqrt{\frac{2\log_2 6}{10}}.
$$
The exponent is an eventual upper bound with one input-independent hidden constant. All logs are base 2 except $\ln$.

For the index $j_0$ use a rational $r_{j_0}\in(\log 6,\log 6+2^{-j_0-18})$ from the series $\ln y=2\sum_{v\ge0}((y-1)/(y+1))^{2v+1}/(2v+1)$ at $y=2,3/2$, with geometric tail. Put $\eta_0=(2r_{j_0}+2^{-j_0-14})^{-1}$, $\beta=2^{j_0+24}$, $\epsilon=2^{-j_0}/100000$ and $K=10^6 2^{j_0}$. Section 6 specifies a finite rational list of rank tests at a common base $b=2^{20k_0}$, and Section 9 proves that a passing certificate exists for each $j_0\ge1$.

Here is the numerical function used in the bound. Write $\Lambda=\lceil L(n)\rceil$, $h=\lfloor\Lambda^{1/10}\rfloor$. For each $1\le j_0\le\lfloor(\log\Lambda)/16\rfloor$, consider all binary strings of length at most $h$. A certificate encodes positive $k_0$, a monic irreducible binary polynomial of positive degree and a rank decomposition for every shape of Section 6 in lexicographic shape order (including its four fixed shapes first in listed order). Each integer $x\ge0$ is encoded by unary bit length $\lambda$ followed by a zero and the $\lambda$ binary digits of $x+1$. Polynomial bits and field coordinates use their specified lengths. Following the polynomial degree and its $d$ non-leading bits, each decomposition begins with its rank and then the dense vectors of its ordered pure tensors, in leg order and lexicographic coordinate order, with $d$ bits per field element. Require the exact identity, strict rank threshold and full consumption of the string. Define $q(n)$ as the largest index with a passing string, or $0$ if none. Thus $a(n)=2^{-q(n)}+\Lambda^{-1/100}$ is a specified function of $n$ alone.

The machine computes $q(n)$ and retains the first shortest passing certificate at that index. To verify a string first check that its degree, dimension and rank fit the bit budget, rejecting if the required dense record cannot fit. Then check coefficients by explicit sums and irreducibility by trial monic division through half the degree. The spectral grid constraints and rank tests use exact rational inequalities and integer powers, with $K=O(\Lambda^{1/16})$. The bounded selection and table verification take $2^{O(\Lambda^{1/10})}\operatorname{poly}(\Lambda)$ bit steps. All passing representation lengths, including the field degree and $\ln b$, are at most $O(h)$. Each fixed $j_0$ qualifies for all sufficiently large $n$, so $q(n)\to\infty$. If it is zero, use trial division, a finite-size case. Otherwise use index $j_0=q(n)$ throughout the computation.

Shunia (Hexagon 2610.00711v1) obtains the square-root-log rate from a Fourier reduction and the contraction in Appendix D of OpenAI’s October 25, 2026 ETH manuscript.

## 1. From a divisor-prefix query to a small-interaction network

Handle $N=0,1$ directly. For $N\ge2$ query whether a divisor $d\ge2$ with a requested length and bit prefix exists. Try lengths in increasing order and extend the prefix greedily, trying zero first. The least divisor found is prime. There are polynomially many queries. To detect a nonempty set $S_N$ of such divisors with binary coefficients, put $h=\max(1,\lfloor(\log n)/2\rfloor)$ and $K=2^{\lceil n/h\rceil+2^h\lceil\log(n+1)\rceil}$. Prime factors below $2^h$ have at most $n+1$ exponent choices each. The sum of exponents of larger primes is at most $n/h$, and each exponent $a$ gives at most $2^a$ choices. Thus $|S_N|\le K$ and $\log K=O(n/\log(n+2))$. At most $nK^2$ primes divide a nonzero pairwise difference. Enumerate $nK^2+1$ primes by trial division in $2^{O(n/\log(n+2))}$ time: $4^v/(2v+1)\le\binom{2v}{v}\le(2v)^{\pi(2v)}$ since every summand in the prime-power count of the exponent in the binomial is zero or one. A cutoff quadratic in the requested count suffices. In $R_\ell=\mathbb F_2[Z]/(Z^\ell-1)$ sum $Z^d$ over $d\in S_N$. A collision-free prime gives distinct basis terms. The exponent splits across operand digit blocks, and operations in $R_\ell$ cost polynomial time in $\ell$.

Use all length slices $i,j$ for $x,y$ with $i\ge2$, $j\ge1$, $i+j\le n+1$, since $xy=N<2^n$ implies this last inequality. Give each solution its first-operand weight and sum the slices in $R_\ell$. Let $J$ be the least power of two at least 4 with $J\lfloor L(n)\rfloor^2\ge n$. Set $b=\lceil(n+1)/(J-1)\rceil$, $B=2^b$ and pad the two base-$B$ digit arrays to length $J$. The sums of unpadded lengths are at most $\lceil(i+j)/b\rceil+1\le J$. Hence cyclic convolution is ordinary convolution. With $e(\alpha)=e^{2\pi\mathbf i\alpha}$, the geometric sum proves the Fourier inversion formula and identifies the transform of the convolution as $P(k)=\widehat x(k)\widehat y(k)$, where the forward transform uses $e(ks/J)$. The coefficients are integers in $[0,J(B-1)^2]$.

### Local Fourier reconstruction

Write $q_0=\log J$. Choose $m$ the least power of two with $m^2\ge Jq_0^8$. Eventually $m\mid J/2$ and $m=o(J)$. Partition the time indices and positive-half frequency indices $[0,J/2)$ into consecutive blocks of length $m$. Set $p=b+100q_0+100$, $d=2p$, $Q=\lfloor m/q_0\rfloor$, $T=m+2Q$, $H_0=\lfloor Q/d\rfloor$, $D_0=d(H_0-1)$. The following constructions are for large $n$, with $H_0\ge2$ and $T<J$. Trial division covers finite exceptions.

On the integer line let $w$ be the convolution of the indicator of $[-D_0,m-1]$ with $d$ copies of the uniform distribution on $[0,H_0-1]$. It takes values in $[0,1]$, equals one on $[0,m-1]$, and is supported in $[-Q,m+Q-1]$, a set of $T$ consecutive integers. For $t\in\mathbb Z/T$ put
$$
 C_t(\alpha)=T^{-1}\sum_s w(s)e((\alpha-t/T)s).
$$
By the geometric sum, on $[0,m-1]$ the sum of $C_t(\alpha)e(ts/T)$ over all $t$ equals $e(\alpha s)$. We have $|C_t|\le1$. Factoring the sum by convolution and using $|\sin\pi\theta|\ge 2\|\theta\|$ shows
$$
 |C_t(\alpha)|\le\min(1,(2H_0\|\alpha-t/T\|)^{-1})^d,
$$
where $\|\cdot\|$ is distance to the nearest integer and the bound is 1 when this distance is zero. For any consecutive block of $m$ arguments of the form $\alpha=\pm k/J$, retain precisely the modes $t$ with circular distance from $T\alpha$ at most $T/H_0$ for some argument in the block. Each omitted summand is bounded by $2^{-d}$, so the pointwise kernel error is at most $T2^{-d}$. The union of modes has size at most
$$
 Tm/J+2T/H_0+2=(1+o(1))m^2/J.
$$
Indeed $T/m\to1$, $T/H_0=O(dq_0)=O(q_0^3)$ since $b=O(q_0^2)$, and $m^2/J\ge q_0^8$. The sets are computed by rational comparisons. Consequently, to obtain $\sum_{s<m} a_s e(\alpha s)$ for any argument in a block it suffices to transmit the selected Fourier coefficients $A_t=\sum_{s<m}a_s e(ts/T)$ and use $\sum_t C_t(\alpha)A_t$; the truncation error is at most $m\max_s|a_s|T2^{-d}$.

Approximate each $e(a/c)$ to error $2^{-2d}$ by reducing the angle modulo $2\pi$ and using $64d+100$ terms in Machin's identity $\pi/4=4\arctan(1/5)-\arctan(1/239)$ and the sine and cosine Taylor expansions. The alternating arctangent error is at most the next term. For angles bounded by 8 the absolute Taylor majorant $8^v/v!$ is at most $2^{48}$ at $v=16$ and then decreases at least geometrically by $1/2$. Derivative bounds and rounding on mesh $2^{-2d-10}$ give the specified error. Use exact integer and half-integer roots. Compute $w$ by integer convolution with denominator $H_0^d$. Since its total weight is at most $T$, each $C_t$ inherits error at most $2^{-2d}$. Arithmetic before rounding uses exact rationals of polynomial bit size.

### Gates, canonical data and carries

Allocate first gates only for blocks meeting the operand's digit length. At start $a$ transmit the selected local $A_t$ for digits $d_{a+s}$ to each frequency block, rounding dyadic evaluations down on mesh $\delta=2^{-p}$. The error is at most $JB2^{-2d}+2\delta\le3\delta$, magnitude at most $JB+1$, and signed real fields need $2b+O(\log J)$ bits with unique zero. The centers $Tk/J$, $0\le k<J/2$, have spacing $T/J<1$ and reach $T/2-T/J$. Since $T/H_0>1$, the union includes all $0\le t\le\lfloor T/2\rfloor$. Read a predetermined copy of each and fill conjugates. The inverse $T$-DFT with dyadic roots has error at most $6\delta+2JB2^{-2d}<1/4$ on canonical inputs. Round the first $m$ real positions to nearest integers with fixed ties. Check digits, slice, prefix and padding, then re-encode and verify all fields including duplicates. This forces unique digits. Assign weight $Z^{v_a\bmod\ell}$ on the first operand for digit-block value $v_a$ including its place value $B^a$, and weight one on the second.

At a frequency block starting at $k_0$, reconstruct the contributions to $\widehat x(k),\widehat y(k)$ with the selected coefficients, use the phase $e(ak/J)$ for each time block, sum them and multiply the results. For canonical inputs each forward error is at most $J^5\delta$: each block contributes at most $J^2 B2^{-d}$ from discarded modes, $3J\delta$ from transmitted rounding and $O(J^3B2^{-2d})$ from roots. Hence the product error is at most $J^8 B\delta$, since each true transform has magnitude at most $JB$. Use $c(k)=2$ for $k>0$ and $c(0)=1$. For each output time block transmit selected partial-transform coefficients
$$
 V_t=\sum_{s<m} c(k_0+s)P(k_0+s)e(ts/T)
$$
using the products just computed and dyadic roots, then round the real components down on mesh $\varepsilon_0=2^{-20q_0-20}$. Select modes for arguments $-j/J$ over this output time block. The error relative to $V_t$ is at most $2J^9 B\delta+O(J^4B^2 2^{-2d})+2\varepsilon_0\le3\varepsilon_0$ eventually, and magnitude $O(J^3B^2)$ requires $2b+O(\log J)$ bits per real component. This gate checks that all outgoing components equal their deterministic computed values. A separate frequency gate for $k=J/2$ receives the exact signed local alternating sums of digits from first gates, which also check these outputs during re-encoding. It multiplies the operand sums and sends the exact product to each output gate. These fields need $O(b+\log J)$ bits.

At each final position $j$ reconstruct the inverse sum using $C_t(-j/J)$ and phases $e(-k_0j/J)$. Take the real part, add $(-1)^jP(J/2)$ and divide by $J$ by conjugacy. The kernel, root and rounding errors before division are at most $J^6B^2 2^{-d}+O(J^7B^2 2^{-2d})+6J^2\varepsilon_0<1/4$, with at most $J^2$ rounded terms. Nearest rounding recovers exact coefficients. Within a time block divide $c_j+\mathrm{coeff}_j$ by $B$, passing the quotient as carry and testing the remainder against digit $j$ of $N$. Compare the boundary carries with $c_0=c_J=0$. The inequality $B+(B-1)^2<B^2$ gives $c_j<JB$ inductively, so $b+q_0$ bits suffice. The checks telescope to $xy=N$ and every valid product fixes all fields and carries uniquely.

Use first and final gates on one side and frequency gates on the other. Subdivide each carry bit by one equality gate on the other side. For either transform direction the number of real components per time block is at most $2(J/(2m))(1+o(1))m^2/J=(1+o(1))m$. The combined number of active operand blocks is at most $(i+j)/(bm)+2$, and there are $J/m$ output time blocks. Thus the bit-edge count is at most
$$
 (1+o(1))(2b+O(\log J))m\big((i+j)/(bm)+2+J/m\big)
       +O((J/m)(b+\log J))\le (4+o(1))n.
$$
Here $Jb=n+o(n)$, $b=\Theta(q_0^2)$, and $mb=o(n)$. Each vertex has $O(m(b+\log J))$ incident bits and each pair has $O((m^2/J)(b+\log J))$ parallel edges, including the Nyquist and equality gates. In particular for large $n$ the degree is at most $\lceil\sqrt{n+2}\rceil\lceil L(n)\rceil^8$ and pair multiplicity at most $(\lceil L(n)\rceil+3)^{12}$. The whole graph has polynomial size and its entry recipes take polynomial time in $n,\ell$.

## 2. Contraction goal and choice of parameters

Contract a bipartite graph of $M\le Cs$ bits, degree at most $\Delta=\lceil\sqrt s\rceil\Lambda^8$ and the pair bound below, where $s=n+2$, $C$ is fixed and $\Lambda=\lceil\log s\rceil$. Set $e=4\Lambda$ and find a degree-$e$ irreducible binary polynomial by monic trial division through degree $\lfloor e/2\rfloor$, in polynomial time in $s$. The roots of $X^{2^e}-X$ are distinct and closed under field operations. Elements of proper subfields are covered by roots of $X^{2^d}-X$ for $1\le d\le e/2$, whose total root count is less than $2^e$. Thus the search succeeds.

Set $k=\mathbb F_{2^e}[Z]/(Z^\ell-1)\supset R_\ell$, $O=k[[\tau]]$, $O_p=O/(\tau^p)$. Formal identities may use $k((\tau))$. Divide only by scalar series: remove their known valuation and invert the remaining unit coefficient by coefficient by forcing its product to 1. Distinct $\mathbb F_{2^e}$ nodes have unit differences, allowing Lagrange interpolation in $O_p$. Coefficient arrays in $Z,\tau$ and the field basis give polynomial bit cost in $s,\ell$ and the precision.

Store each tensor as an entry recipe tagged with its creation precision. Evaluate there, lift its polynomial representative and reduce at the requested precision. Precisions increase along descent.

Let $H=\lceil s/\lfloor\Lambda^{11/20}\rfloor\rceil$ and $v=\lceil\Lambda^{1/4}\rceil$, computed by integer power comparisons. Directly sum when $M\le H$. Use $r=6$ at the root, 4 at depth one and 12 later. Set $\eta_0$ as above and $\eta_1=.1910$, and $\eta_d=.082(7/25)^{d-2}$ at $d\ge2$. Put $u_d=\lfloor\eta_d\Lambda\rfloor$, $a_d=\sum_{k\le d}(u_k+v)$, $a_{-1}=0$. At depth $d$ use $u=u_d$, $a=a_d$, $B=2^a$, $\kappa=r^u$, $D_0=\kappa^2$. Label only slot bits $0$ through $u-1$, since only those valuation indices are used. Other slot bits are free copies. The shrink guard $(1001/1000)(2/r)$ gives active depth at most $(11/20)\log\Lambda/\log(6000/1001)+O(1)$, since the tail shrink is at most $1001/6000$. As $(6000/1001)^{10}>(25/7)^{11}$, $u\ge\sqrt\Lambda$ eventually uniformly, with total reserve $o(\Lambda)$.

Let $A_\infty=\eta_0+.1910+.082/.72<.499$, so $B\le s^{.499}$ eventually. Take $\xi_6=.167,\xi_4=.251,\xi_{12}=.09$. The root pair multiplicity bound is $(\Lambda+3)^{12}$, sufficient by Section 1. At later depths use its maximum with $2^{a_{d-1}-u_{d-1}+\lfloor\xi_{r_{d-1}}u_{d-1}\rfloor}$, proved below. We have $.1934<\eta_0<.1935$ from $2.5849<\log 6<2.585$ and the defining rational bounds. With $\log12<3.585$, the exponent bound for the degree term is $.5+\max(r_{j_0}\eta_0,2(.1910),3.585(.082))<1$. The exponents for the pair terms are bounded by $2r_{j_0}\eta_0$, $4(.1910)+.167(.1935)$, $7.17(.082)+.1935+.251(.1910)$, and subsequently $3.585(.082)+A_\infty$. All are strictly below 1, so these errors including polylog factors are $o(M)$ for $M>H$.

The leaf copy count $C_0=2^{a-u}$ in the packing below satisfies $C_0r^{2u}=o(M)$. Its exponent bounds at successive depths are $2r_{j_0}\eta_0$, $.1935+4(.1910)$, $.1935+.1910+7.17(.082)$, and later $A_\infty+7.17(.082)(7/25)$, all strictly below 1. Test degree, pair multiplicity, $u\ge2$, $2B\le\Delta$, $MB^2+1\le2^e$ and the padding guards, using direct summation on failures, which occur only at finitely many root sizes.

## 3. Packing the edges by vertex labels and slot numbers

Label vertices by $\{0,\ldots,r-1\}^u$, with $\kappa=r^u$ possible labels. We bound the load of every ordered pair of endpoint labels by choosing the two sides' labels in sequence.

For $L_0\ge1$ constraints, each names a label subset and integer item weights $0\le c_j\le B_\ast$, with a positive upper bound allowed to vary by constraint. For independent uniform labels, let $X$ be the weight in that subset, with mean $\mu=\pi\sum_j c_j$ and label fraction $\pi$. For rational $0<\varepsilon\le1$ and $\lambda=\lceil\log(L_0+2)\rceil$ put
$$
 z=1+\frac{\varepsilon}{4B_\ast},\qquad
 h_\ast=\left\lfloor(1+\varepsilon)\mu+
                     64 B_\ast \lambda/\varepsilon\right\rfloor.
$$
Use the sum over constraints of $\mathbb E[z^{X-h_\ast}\mid\text{assigned labels}]$ as potential. By convexity, $z^{c_j}-1\le(c_j/B_\ast)(z^{B_\ast}-1)$. For $v_\ast=B_\ast\ln z\le\varepsilon/4$, use $e^{v_\ast}-1\le v_\ast+v_\ast^2$, which follows from the exponential series for $0\le v_\ast\le1$ and $\sum_{j\ge2}1/j!\le1$. The initial logarithm of the constraint's term is at most
$$
 -h_\ast\ln z+\frac{\mu}{B_\ast}(z^{B_\ast}-1)
 \le \big((1+\varepsilon/4)\mu-h_\ast\big)\ln z
 <-7\lambda,
$$
where the last bound uses $\ln z\ge\varepsilon/(8B_\ast)$ and the floor error at most 1. The initial potential is below 1. By independence each term is $z^{-h_\ast}$ times the product of $1+(z^{c_j}-1)p_j$, where conditional probabilities $p_j$ are $0,1,\pi$. Choose a minimizing label by exact comparison. Averaging keeps the potential below 1, so $X\le h_\ast$. The polynomial counts, weights and exponents give polynomial bit costs for these rational products.

First label the left vertices with $\varepsilon=1/\Lambda$. For each label $\alpha$, constrain the total degree $M_\alpha$ of left vertices with that label using the degree weights, bounded by $\Delta$. For each right vertex $b$ and each $\alpha$, constrain its edge count $d_{b,\alpha}$ into left vertices with that label, using the pairwise parallel-edge multiplicities bounded by $W_{\max}$. All constraint-count logs are $O(\Lambda)$. The lemma gives
$$
 M_\alpha\le(1+\varepsilon)M/\kappa+O(\Delta\Lambda^2),\qquad
 d_{b,\alpha}\le(1+\varepsilon)\deg(b)/\kappa+O(W_{\max}\Lambda^2).
$$
Next label right vertices, using the now fixed integer weights $d_{b,\alpha}$ for every ordered pair $(\alpha,\beta)$ with named label $\beta$. Their sum over $b$ is $M_\alpha$, and their maximum is $O(\Delta/\kappa+W_{\max}\Lambda^2)$. The same lemma gives the pair load
$$
 X_{\alpha,\beta}\le (1+\varepsilon)^2 M/\kappa^2
        +O(\Delta\Lambda^2/\kappa+W_{\max}\Lambda^4)
 \le (1+o(1))M/\kappa^2 .
$$
The last error is uniform. Let $J_0$ be the maximum ordered class load, so $J_0\le(1+o(1))M/D_0$. The unordered descriptor of a class has $h$ equal coordinates. Under the uniform count of ordered classes, $h$ is binomial with parameters $u,1/r$. The fraction with $h>\xi_r u$ is at most $[z^{-\xi_r}(1+(z-1)/r)]^u$. Use $z=1001/1000$ at $r=4,6$ and $21/20$ at $r=12$; the brackets are strictly below 1 since $(6001/6000)^{1000}<(1001/1000)^{167}$ and $(4001/4000)^{1000}<(1001/1000)^{251}$ and $(241/240)^{100}<(21/20)^9$. Since $u\ge\sqrt\Lambda$ and each class has at most $J_0$ edges, there are $O(M\exp(-c\sqrt\Lambda))$ edges in those descriptors for a fixed $c>0$.

Enumerate assignments to these edges, fixing their bits at both endpoint tensors and deleting them before deformation. Sum the results. This partitions the exact contraction, preserving creation precision by inserting fixed port bits into each original entry recipe. This uses polynomial work and storage per trial beyond its contraction. Keep the original $M$ as the size parameter in this call. Each trial retains $M-o(M)$ real edges.

Construct packets as binary trees of active slot coordinates read from the least significant bit upward, with $C_0$ copy slots at a leaf. For every ordered full label pair, including deleted classes, list the remaining real edges and fill to exactly $C_0 f_u$ using dummies, where $f_u=\lceil J_0/C_0\rceil$. Break each list into $f_u$ leaf records. Work upwards on prefixes of the two ordered label strings. At depth $j$, for each unordered pair $g<h$ of next symbols, pair corresponding records from the two orientations. Attach the $g,h$ row, column orientation below bit 0 and the $h,g$ orientation below bit 1. The two records may have different layouts below that bit. For equal symbols $g,g$, pair consecutive records in the same list and add a dummy record if one remains. Attach both below that node with the same symbol. Use each real edge's final slot at both its original ports.

For any prefix at level $j$, the record count is $f_j=\binom r2 f_{j+1}+r\lceil f_{j+1}/2\rceil$. All prefixes have the same counts. Put $d_0=r^2/2>1$. Since $d_0 f_{j+1}\le f_j\le d_0 f_{j+1}+r/2$, $f_0=d_0^u(f_u+O(1))$. The regular slots come from padding every ordered full class to $C_0f_u$, with count at most $D_0J_0+D_0 C_0=(1+o(1))M$. The extra dummy subtrees contribute $O(D_0 C_0)=o(M)$ slots. Choose arbitrary valid continuation labels inside those extra dummies. Thus $P=f_0$ packets have $PB=(1+o(1))M$ slots. By the uniform full class lengths, each symbol on either side of any active coordinate occupies at most $(1+o(1))M/r$ slots, and each ordered symbol pair at most $(1+o(1))M/r^2$. The additive $o(M)$ dummy excess is harmless in all these fixed-$r$ bounds. Check $PB\le(1001/1000)M$ and per-symbol slot counts at most $(1001/1000)M/r$. Enumerating the finite full label lists and creating these trees uses polynomial work. The guarded failures give direct summation and occur only at finitely many root sizes.

## 4. Deforming the wire equalities

Use the gap base $\beta$ of the chosen member. For the current slot width $a$, put $b_i=\beta^{a-i}$ for $0\le i\le a$, $\sigma_0=0$ and $\sigma_{i+1}=\sigma_i+b_i$. Encode the binary digits $x_j$ of a slot as $\bar x=\sum_j x_j\tau^{\sigma_j}$. Set $S=\{\bar x:0\le x<2B\}$, $S_0=\{\bar x:0\le x<B\}$ and $\alpha=\tau^{\sigma_{a+1}}$. The least nonzero bit $i$ of a grid point is its valuation index, with actual valuation $\sigma_i$. The exponents have logarithm $O(\Lambda\log\Lambda)$ by $a=O(\Lambda)$ and the index cap. Let $C(T)=\prod_{q\in S_0}(T-q)$ and set
$$
 W_{xy}(T)=\frac{C(T)}{C'(0)(T-\bar y+\bar x)}. \tag{18}
$$
The denominator's linear factor cancels since $S_0$ is additive, and $W(0)$ is the identity. For $t\in S$ there is a unique $q\in S_0$ with matching lower $a$ bits. For all $k\ne q$ in $S_0$, the valuations of $t-k$ are those of the nonzero grid points, by translation. Each such valuation is below $\sigma_a$. In $C(t+\alpha z)$ their powers cancel $v_\tau C'(0)$, and the factor for $q$ is divisible by $\tau^{\sigma_a}$. Omitting that factor still covers the powers in $C'(0)$; omitting any other loses less than $\sigma_a$. Thus $K=C(t+\alpha z)/C'(0)$ is divisible by $\tau^{\sigma_a}$ coefficientwise, and every local $W$ entry is integral. Scalar identities and divisions can be computed in $\mathbb F_{2^e}(\tau)$ or at sufficient finite precision.

Take independent bits $X,Y$ at the real column and row ports. The products $A(Y),B_1(X)$ of the tensor-entry lifts come from the two bipartite sides. For every packet, denote the selected rows and columns by $Y_P,X_P$ (those with bit one). Define
$$
 F(T)=\sum_{X,Y} A(Y)B_1(X)\prod_{\text{packets }P}
                       \det W[Y_P,X_P](T). \tag{19}
$$
A determinant of mismatched sizes is defined to be zero. An empty determinant is 1. At zero, the determinant of a minor of the identity is precisely the test that the selected subsets agree, so $F(0)$ gives the contraction. Local expansions are integral by the entrywise integrality.

For row and column subsets of the same size $j$, the degree of a packet determinant is at most $j(B-j)$, which is at most $B^2/4$. To see this, first use distinct indeterminates $u_r,v_c$. Multiply the determinant of $1/(u_r+v_c)$ by $\prod_{r,c}(u_r+v_c)$. The result is a polynomial of total degree at most $j^2-j$. It vanishes whenever two row indeterminates or two column indeterminates agree, so it is divisible by both Vandermonde products, whose combined degree is $j^2-j$. Their quotient is therefore a scalar. This argument works over the scalar field of characteristic two, where differences still give distinct prime factors in the polynomial ring. Now specialize $u_r=T+\bar x_r,v_c=\bar y_c$; the Vandermonde products are independent of $T$ and the denominator has degree $j^2$. Multiplication by $(C(T)/C'(0))^j$ accounts for all numerator factors of (18), giving degree at most $jB-j^2$ because the determinant is a polynomial. The assertion holds for $j=0$ by the empty determinant convention. With $P$ denoting the number of packets, the degree of $F$ is at most $PB^2/4$.

## 5. Recovering the contraction from tapered local data

Use slope $h=\lceil PB/(8(u-1))\rceil$ and multiplicities $m(i)=h\max(0,u-i)$. Use nonzero nodes $t$ of index $i$ with $m_t=m(i)>0$, and let $D_t=B/2^i$. Take
$$
 p_t=p+D_t\sum_{j=1}^{a-i}\frac{\sigma_{i+j}-\sigma_i}{2^j}\bigl(m(i)-m(i+j)\bigr)+8M b_i. \tag{20}
$$
The jet count is $Bh\sum_{l<u}(2-2^{-l})>PB^2/4$. Since $PB=(1+o(1))M$ and $u\to\infty$ uniformly, $h=(1+o(1))M/(8u)$ and $m_t\le4M$ eventually. Test these multiplicity conditions before use and directly sum on failure. Set

$$
 E_t(T)=\prod_{q\in S\setminus\{0,t\}}
                   ((T-q)/(t-q))^{m_q}.
$$
Over the Laurent series algebra we have an interpolation identity
$$
 F(0)=\sum_{t:m_t>0} E_t(0)
 \left[\frac{F(t+\alpha z)}{E_t(t+\alpha z)}\right]_{<m_t}
       \bigg|_{z=-t/\alpha}.
 \tag{21}
$$
To verify it, replace zero by an indeterminate $T$ at $E_t(0)$ and put $z=(T-t)/\alpha$. Each term agrees with $F$ through its own jet modulo $(T-t)^{m_t}$ and is zero modulo $(T-q)^{m_q}$ at each other node. The factors at distinct nodes are coprime, because their difference is a nonzero scalar with Laurent inverse. The total degree on both sides is below the sum of multiplicities, so the difference vanishes. The polynomial identity follows over the Laurent series algebra because the factors are monic and pairwise comaximal.

The reciprocal jet of $E_t(t+\alpha z)$ is integral since the factors are powers of $1+\alpha z/(t-q)$ with integral coefficient and constant 1. Invert it coefficientwise. The negative valuation of $E_t(0)$ is exactly the sum term in (20). Nodes $q$ of valuation index below $i$ contribute zero, and for $j>0$ there are $D_t/2^j$ nodes $q$ of index $i+j$, and equally many with $q$ of index $i$ but $t-q$ of index $i+j$. Their differences of valuations are respectively $\sigma_{i+j}-\sigma_i$ and its negative. This gives (20) and an integer formula for its sum. Substitution $z=-t/\alpha$ loses at most $m_t(\sigma_{a+1}-\sigma_i)\le8M b_i$ since $m_t\le4M$ and the decreasing gaps sum to at most $2b_i$ from $i$ onward. Thus (20) suffices for (21). Compute the products and scalar valuations explicitly and invert units at enough precision. The counts are polynomial in $s$ and degrees and precisions are $s^{O(\log\Lambda)}$.

For each $t$, interpolate $F(t+\alpha z)$ at $\lfloor PB^2/4\rfloor+1$ distinct constants from $\mathbb F_{2^e}$. Their pairwise differences are units even with the extra coefficient variable $Z$. There are enough points for large $s$ because $PB\le(1+o(1))M$ and $B\le s^{.499}$, so the degree bound is below $s^4-1$. The next section computes each local value by recursion.

Write $\lambda=1/(2\beta)$ and $K_\beta=(2-\lambda)/(1-\lambda)^2$. As $m(i)-m(i+j)\le jh$, the sum term in (20) is bounded by $D_t b_i h K_\beta$, using
$$
 \sum_{j\ge1}j\,2^{-j}\sum_{l<j}\beta^{-l}
 =\sum_{l\ge0}(l+2)\lambda^l=K_\beta.
$$
The inherited precision is bounded by $s\Lambda^{O(1)}(2\beta)^{a_{d-1}}$ since at each prior node $D_tb_i=(2\beta)^{a-i}\le(2\beta)^a$ and the exponents increase. At the root $p=1$. Since $a-u=a_{d-1}+v$, the new scale is larger by at least $(2\beta)^v$. Thus the inherited term and $8M b_i$ are $o(MD_t b_i/u)$ for active calls. We obtain $p_t/b_i\le P^*=(K_\beta/8+o(1))MD_t/u$ uniformly, with unnormalized precision $s^{O(\log\Lambda)}$.

## 6. Evaluating one local polynomial value

Fix $t$ with $m_t>0$ and a lift $\zeta$. Put $T=t+\alpha\zeta$ and $D=D_t=B/2^i$, where $i<u$ is the valuation index of $t$. A vertex belongs to its label at coordinate $i$. For each packet let $L$ retain the same-group entries of $W$ only. The off-group entries separate into blocks using the first $i$ bits of the row and column slots.

When the low $i$ bits agree, the two slots are at the same prefix at level $i$. Opposite bits $i$ give the same group by construction. Equal bits $i$ give one block in each direction if that prefix's two labels differ. Cancel the common low bits and bit $i$ in $T+\bar x+\bar y$. For prefixes that disagree earlier, let $j<i$ be the first differing bit. They lie in opposite children of one depth-$j$ prefix. Take the block for each order of those two children and remove the lower $j$ bits and bit $j$ from both coordinates, using parameter $T'=T+\tau^{\sigma_j}$. The first case has $j=i$ and $T'=T$. In both, $T'$ has valuation $\sigma_j$ and the remaining coordinates are the full binary tail grid on positions $j+1$ through $a-1$. Temporarily include all dummy tails. Entries in such a block are $K_0H_{xy}$ where $K_0=C(T)/C'(0)$ and $H_{xy}=1/(T'+x+y)$. For $j<i$, cut the block into off-group masks by retaining row and column coordinates for each ordered pair of distinct groups. This partitions all off-group entries.

Order the tail values as $\eta_b$ by their binary indices, with their lowest bit fastest. Perform symmetric elimination on the full tail matrix in this order. After $b$ pivots the residual is
$$
 H^{(b)}_{xy}=\frac{G_b(x)G_b(y)}{T'+x+y},\qquad
 G_b(x)=\prod_{h<b}\frac{x+\eta_h}{T'+x+\eta_h}.
$$
Indeed for $u=\eta_b$ the pivot is $P_b=G_b(u)^2/T'$. Subtract its rank-one update, using $(T'+x+u)(T'+y+u)-T'(T'+x+y)=(x+u)(y+u)$ in characteristic two. Thus $H=\sum_b P_bR_bR_b^{\mathsf T}$ with $R_b(x)=T'G_b(x)/(G_b(u)(T'+x+u))$ on remaining indices and zero before $b$.

For tail index $k\ge b$, each denominator in $G_b(\eta_k)$ has valuation $\sigma_j$. The numerator at offset $h<b$ instead has valuation $\sigma_{j+1+v_2(k-h)}$. Therefore
$$
 v_\tau G_b(\eta_k)\ge\sum_{l\ge0}b_{j+l}\lfloor b/2^l\rfloor.
$$
Any interval of $b$ positive integers contains at least $\lfloor b/2^l\rfloor$ multiples of $2^l$, and equality holds simultaneously at $k=b$. Only existing gaps enter. The formula for $R_b$ is thus integral since the remaining denominator also has valuation $\sigma_j$. As $v_\tau K_0\ge\sigma_a$, the weighted column factor $K_0P_b R_b(x)$ has valuation at least
$$
 w_{j,b}=b_j+2\sum_{l\ge0}b_{j+l}\lfloor b/2^l\rfloor.
$$
Use this positive integer as its mode weight. Restrict the two factors to the actual row and column masks and real slots. This gives $W=L+UV$ with one column and one row per surviving mode, assigned to its directed pair of groups. If $K_0=0$ omit its modes. Scalar divisions and products use time polynomial in $s,\ell,p_t$ and the scalar degrees. For $j=i$, $w_{i,b}/b_i\ge k_\beta b-O(1)$, $k_\beta=2/(1-\lambda)$, by replacing floors with their arguments. In all cases $w_{j,b}/b_i\ge\beta^{i-j}(1+2b)$.

For an unordered link the first case uses two modes per order for every depth-$i$ prefix carrying that pair. Those prefixes use $D$ slots each, so by the paired symbol bound their total per-order count is at most $(4/r^2+o(1))M/D$. For a fixed $j<i$ and a link, a depth-$j$ prefix contributes at most four modes per order, from two child orders and two directed label orders. Across packets there are at most $4P2^j=(4+o(1))(M/D)2^{j-i}$ such modes. The total mode count per packet is $O(B\Lambda)$, since a level has $2^j$ prefixes each with $O(B/2^j)$ modes at fixed $r$. Columns of total weight at least $p_t$ vanish modulo $\tau^{p_t}$.

Use each mode at most once in expanding a packet determinant. For equal-sized $Y_P,X_P$, the determinant identity over a ring of characteristic two is
$$
 \det W[Y_P,X_P]
 =\det\begin{pmatrix}L[Y_P,X_P]&U[Y_P,*]\\ V[*,X_P]&I\end{pmatrix}
 =\sum_{S_P}\det\begin{pmatrix}L[Y_P,X_P]&U[Y_P,S_P]\\ V[S_P,X_P]&0\end{pmatrix}.
$$
For the first equality subtract the lower block rows with coefficients $U$ from the upper rows. The upper left becomes $L-UV=L+UV$ and the upper right zero. The second uses column multilinearity in the mode columns, separating each into the top part and its identity entry. Expansion along the chosen identity columns eliminates the mode rows of the same indices. All permutation signs are 1 in characteristic two. Column divisibility bounds the surviving subsets by total mode weight below $p_t$ over all packets.

Permute rows and columns by group. Same-group entries are diagonal by group; each $V$ row goes to its source and $U$ column to its target. This gives independent group blocks. The determinant is their product if all are square, and zero otherwise because no permutation can match every row within its group. If original row and column totals differ, at least one group must also be rectangular, giving the required zero convention.

A child for one group and fixed incident modes retains that group's old vertex recipes at creation precision and discards the old edges. Its other bipartition side has a vertex per relevant packet. Each real old port becomes one bit edge from its old vertex to its packet. The new entry is the corresponding group block determinant, or zero for a rectangular block. The zero mode-mode rectangle also forces zero if the sourced modes outnumber original selected columns or targeted modes outnumber original selected rows. Otherwise the size is at most $2B$ and the permutation formula costs $\exp(O(B\log B))\operatorname{poly}(s,\ell,p_t)$ with storage polynomial in those parameters. Portless blocks are scalar tensors. Old degrees do not increase and new degrees are at most $2B$. The per-symbol slot bounds give child edge count at most $(1+o(1))2M/r$ and certified $(1001/1000)2M/r$.

For the child parallel-edge bound fix a vertex's side and full label. In a packet tree it can use only one child at a nonequal symbol pair. Every real path has at most $\lfloor\xi_r u\rfloor$ equal nodes by the conditioning. Restrict the tree to paths containing that vertex's real ports. It has at most $2^{\lfloor\xi_r u\rfloor}$ leaves, since each path has at most that many binary branch points (apply induction after the first branch). Each leaf has $C_0$ copies, giving the claimed bound.

For a fixed global mode subset, the sum over real bits in (19) therefore splits exactly into the product of the $r$ child contractions, by the packet block formula and the old tensors remaining within their groups. Summing these products over mode subsets of total weight below $p_t$ gives the local value.

At $p'=p_t$, enumerate exact link weights with sum below $p'$ for nonroot calls. List subsets by inclusion/exclusion traversal, pruning sums above the link's requested weight. Each visited prefix extends to some subset below that cutoff by excluding all later modes, giving polynomial work per subset of at most the requested weight. Skip any empty domain. At the root enumerate exact weights per packet and link, with total below $p'$. There are at most $(p'+1)^{66P}$ vectors, log $O(P\Lambda\log\Lambda)$ since $P=O(M/B)$ and $B\ge s^{.1934-o(1)}$. A packet-link domain consists of its mode subsets at the indicated weight. Count them by suffix and residual weight, adding the exclude and include counts, with empty suffix contributing one exactly at residual zero. The $O(B\Lambda(p'+1))$ counts of $O(B\Lambda)$ bits per packet-link give the sizes and unrank by comparison with the exclude count. Mixed-radix lookup costs polynomial work. Each root link domain is a product of its packet-link domains; either method injects link tuples into subsets of the indicated total weight.

One group has $Q_{\rm tab}(r)=4(r-1)/r^2$ in the per-index bound since it touches $r-1$ links. Ordinary groups form a table by calling the children over these incident index tuples, with one stream per link and polynomial overhead per emitted cell. At the root each group's table is computed by the batched procedure in Section 7 instead.

Use a binary tree on the groups. A node table sums its internal links and retains boundary indices. For sibling sets $A_0,B_0$ and exterior $C_0$, let $X_0,Y_0,Z_0$ be the links across $A_0B_0,A_0C_0,B_0C_0$, respectively. An axis index is a tuple from its link lists, the empty axis yielding a singleton. Merge as $U[y,z]=\sum_x A[x,y]B[x,z]$. This sums exactly the newly internal links. The root is a scalar; sum it over weight vectors to recover the entire surviving mode sum.

We use exact coefficient identities over a common finite binary extension at a fixed base $b=2^{20k_0}$. Section 9 proves existence below exponents $2.001,2.084,2.251$ for shapes $(b,b,b^\alpha)$ at $\alpha=1/2,3/4,1$, and below $17590$ for $(b^{12713},b^{4672},b^{4238})$. It also proves the inequalities needed for the finite family of root identities below. Use the certificate selected above. Tensor the ring $O_{p'}$ over $\mathbb F_2$ with the fixed coefficient extension. The basis containing 1 has degree at most $h$, with $\operatorname{poly}(h)$ overhead. Read the coordinate of 1.

Let $e_L\ge e_M\ge e_S$ be the natural logs of three axis sizes. For ordinary rectangular schedules, pad the middle axis to $b^j$ with $j$ least, and tile the largest with this side. If $e_S\le\frac12 j\ln b$, use $j$ thin levels. Otherwise mix two consecutive shapes whose short exponents enclose $e_S/(j\ln b)$, rounding the number of the wider levels up and padding the short axis to match. This changes the log charge by $O(\ln b)$. The charge including the largest-axis tiling is, according to the shape interval,
$$
 e_L+1.001e_M,qquad e_L+.835e_M+.332e_S,qquad e_L+.583e_M+.668e_S.
$$
The slopes are $(2.084-2.001)/(1/4)$ and $(2.251-2.084)/(1/4)$, and the middle-axis coefficient subtracts 1 for tiling. If all axes have size 1, multiply scalars. An additional schedule pads three prescribed axes to $(b^{12713j},b^{4672j},b^{4238j})$ for least feasible $j$, then applies $j$ levels of that identity.

Flattening bounds every exact rank below by each array size. Scans across all terms at any recursion level thus cost at most the full rank product times polynomial control and record factors. For each term scan to form input linear forms, recurse, then scan to add its output. Sort integer block keys by doubling sorted run lengths and merging sequentially, using $O(K'\log(K'+2))$ record moves. For a tiled axis either accumulate the output or stream output tiles and rewind the shared input. Charge all tile scans to its product of ranks.

For the root use the member’s grid denominator $K$. A finite set $\mathcal P$ contains triples $p$ on the grid $\{0,1/K,\dots,1\}^3$ satisfying
$$
 4\sum_i p_i^2+9\sum_i p_i\le27,\qquad
 \sum_i p_i\le9/4,\qquad p\cdot v\le169/36
 \quad\text{for each permutation }v\text{ of }(9/4,2,2).
$$
Section 9 proves these for all spectral coefficient triples, whose coordinatewise floors to the grid also qualify. For each shape $q\in\{1,\dots,K\}^3$ include a fixed exact identity for $(b^{q_1},b^{q_2},b^{q_3})$ with log base-$b$ rank below $\max_{p\in\mathcal P}p\cdot q+\sum_i q_i/K+1$. These finitely many rational thresholds are computed by enumeration. The nearest grid floors give the required asymptotic upper bounds with strict slack. Tensoring a witness at a smaller power-of-two base to the least power covering each common large base and restricting gives all fixed identities at the same base.

For three axis log sizes $e=(e_1,e_2,e_3)$ set $h$ to the least positive integer with the largest size at most $b^{Kh}$. Choose the least $q_i\ge1$ with axis size at most $b^{h q_i}$. Pad to these dimensions and use $h$ levels of its identity. Each rounded log increases by at most $h\ln b$, with $h\ln b\le \max_i e_i/K+\ln b$. The charge is at most $\max_{p\in\mathcal P}p\cdot e+8\max_i e_i/K+O(\ln b)$ by the threshold and rounding. Use integer power comparisons.

Put $Z_\ast=\sum_{j\ge1}j^{-2}$, $A_\beta=K_\beta/(4k_\beta)=(2-\lambda)/(8(1-\lambda))$ and $A'=A_\beta(1+\epsilon)$. For any collection of modes, log subset count at normalized cutoff $\mathcal W$ is bounded by
$$
 \theta\mathcal W+\sum_{\text{modes}}\ln(1+e^{-\theta w/b_i}).
$$
For the primary modes $w_{i,b}/b_i\ge k_\beta b-4$. Since $k_\beta\ge2$, discard at most the first two terms at cost $2\ln2$, then bound the rest by the decreasing-function integral plus its initial value. This bounds the sum by $Z_\ast/(2k_\beta\theta)+3\ln2$ for every $\theta>0$. The integral of $\ln(1+e^{-x})$ is $Z_\ast/2$ by integrating its alternating series.

For fixed $j<i$ the sum over orders is at most $1/(2\theta\beta^{i-j})$ since $\ln(1+e^{-x})\le e^{-x}$ and the geometric sum on $1+2b$ is $1/(2\sinh(\theta\beta^{i-j}))$. Consequently the extra total per link is at most $(2/(2\beta-1))(1+O(\Lambda^{-1}))M/(D\theta)$. Its coefficient is below $\epsilon(4/r^2)Z_\ast/(2k_\beta)$: at $\beta=2^{24}$ use $r\le12$, $Z_\ast>5/4$ and $k_\beta<2.01$, then $2/(2\beta-1)$ is at most $2^{-j_0}$ times its value at that base. We can therefore charge each link's full partition sum at most
$$
 (1+\epsilon+O(\Lambda^{-1}))\frac{4}{r^2}\frac{M}{D}\frac{Z_\ast}{2k_\beta\theta}+O(M/D).
$$
For a link of exact weight $w_e$ write $s_e=w_e/b_i$, with $\sum_e s_e\le P^*$. Choose $\theta$ to minimize the resulting sum of $\theta s_e$ and the inverse-$\theta$ term. The link log bound is
$$
 2\sqrt{(1+\epsilon+O(\Lambda^{-1}))(M/D) Z_\ast/(2k_\beta)}\,(2/r)\sqrt{s_e}+O(M/D).
$$
If $s_e=0$ only the empty subset survives. Combining $r-1$ links by Cauchy–Schwarz and using $P^*$ gives the generation bound $(\sqrt{A'Q_{\rm tab}Z_\ast}+o(1))M/\sqrt u$. Axis logs sum over their links.

For any root tree and merge, assign a triple $p\in\mathcal P$ to its three axes, constant on all links of each axis and zero on links outside them. Write $f$ for the resulting unscaled edge vector. The main spectral charge is its dot product with link logs maximized over $\mathcal P$. Choose among five trees. Label the groups by the five residues modulo 5 and $\infty$. For residue $j$, the parts are $\{\infty,j\},\{j-1,j+1\},\{j-2,j+2\}$. Distinct partitions share no part, since each finite pair has a unique midpoint. Merge each pair, then the first two parts, then the third. Choose the tree with smallest maximum score over its merges and the coefficient grid, using each link's $\lceil\log_b |\mathcal D|\rceil$ instead of its natural log divided by $\ln b$. The added score error is $O(\ln b)$ since there are fifteen links. Axis padding contributes separately at most $8/K$ times the largest log of a merge axis.

For the last two merges a vector is constant on each of the three pairs of parts. In the last merge the part coefficients are $(a,a,0)$ up to permutation, $0\le a\le1$. These satisfy all three defining inequalities of $\mathcal P$ as real inequalities. In the earlier merge the part coefficients are exactly the triple used. Its squared norm in either case is $4\sum_i p_i^2$ with $p$ denoting the part coefficients. Between distinct trees the part incidence matrix has one zero per row and column, and the others are ones. Each $2$ by $2$ submatrix has one occupied opposite-corner pair, so every pair of cross-part labels shares exactly one edge. Two such upper vectors have dot product equal to the product of their part-coefficient sums.

An internal vector on a pair has coefficients $(i,a,b)$ on the paired edge and from each endpoint to the complement. The endpoints lie in distinct parts of another partition. Its weight sums across the other partition's three part pairs are $(i+a+b,2a,2b)$ in some order. These are each at most $9/4$, so the dot product with an upper vector is at most $(9/4)$ times the upper vector's part sum. It is also at most $169/36$, since the weights are bounded by $(9/4,2,2)$ in that order. Thus an upper vector's Gram row against any one vector from each of the four other trees is at most $4\sum p_i^2+9\sum p_i\le27$.

Two internal vectors on disjoint pairs have overlap at most four edges. If their pairs meet at one endpoint and $a$ is this endpoint's coefficient, their shared dot product is $(3a+i)a'+a i'+b b'$. Let $H(v)$ be the sum of the two largest entries of a nonnegative triple plus one quarter of the smallest. This is the largest dot product against $[0,1]^3$ with coefficient sum at most $9/4$, by filling the largest entries first. The internal vector's Gram row is bounded by
$$
 i^2+4a^2+4b^2+4\max\{169/36,H(3a+i,a,b),H(3b+i,b,a)\}.
$$
It suffices to check the vertices of the cube cut by $i+a+b\le9/4$, since the displayed function is convex. The vertices are the seven binary triples other than $(1,1,1)$ and the three permutations of $(1,1,1/4)$, by intersecting the cutting plane with the cube edges. Substitution gives maxima $241/9$ and $3865/144$ on those lists, both below 27.

For $z_e=\sqrt{s_e/P^*}$, $\|z\|_2\le1$. The link-domain bound in this section bounds the main log charge by a common scalar times the dot product against $z$. Take the average of the five tree maxima and apply Cauchy–Schwarz to the average of their five maximizing vectors. The Gram row bounds give squared norm at most $27/5$ before the common $2/6$ link scale, and $Q_0=27/45$ after it. Thus root work before axis padding costs at most $(\sqrt{A' Q_0 Z_\ast}+o(1))M/\sqrt u$. Table and listing costs are covered since $5/9<Q_0$. The largest root axis uses at most eight links. At ordinary calls below depth one use naive streamed triple products: the axis link count at most $r^2/3$ gives $Q_{\rm loc}\le4/3$.

## 7. Total runtime and realization in TM2

Directly sum at leaves. Otherwise recurse on each fixed-bit residual via the determinant identity and recover it by (21). The shrink guard makes the edge-count induction valid. Root precision 1 gives the $R_\ell$ value for the modular prefix test.

Section 1 gives $M\le(4+o(1))n$, degree eventually at most $\lceil\sqrt s\rceil\Lambda^8$ and polylogarithmic pair multiplicity. Use trial division when root conditions or $M\le5s$ fail, only finitely often. Interpolation point and packing counts are polynomial in $s$. Entry evaluation costs $\exp(O(s^{9/10}))\operatorname{poly}(s,\ell,p_t)$ since $B\le s^{.499}$ and the determinant size is at most $2B$.

### Batched calls at depth one

For a fixed root group and packet-link weight vector, each private index is assigned to the one old packet vertex for its packet. Several indices may belong to the same vertex. Let $L_{\rm ext}$ be the log of the product of these domain sizes, bounded by root generation. In the depth-one labeling, impose constraints per active coordinate and symbol on the sum of item weights given by the sum of $\lceil\log_2|\mathcal D|\rceil$ for the indices at each such vertex. All are on the packet side and each symbol event has probability $1/r$. Weights are $O(B_{\rm root}\Lambda)$ by the packet mode bound. Rounding and concentration add $O(P_{\rm root}+B_{\rm root}\Lambda^3)+o(L_{\rm ext})=o(n/\sqrt\Lambda)$. Each new group thus carries private log mass at most $L_{\rm ext}/4+o(n/\sqrt\Lambda)$.

Sections 3–6 hold pointwise in the private tuple. A recipe and its private index move together to one new group, while new packet recipes use only their bits and new internal modes. Pruning fixes bits without altering index dependence. For each node, fixed-bit assignment and internal weight vector, form child tables over incident modes and the child's private variables. Each entry is an ordinary depth-two call with these indices fixed. The log entry count adds only that group’s private mass to ordinary generation. Domain lookup uses the suffix counts.

For each depth-one weight vector choose the merge order backwards by deleting a minimum-degree group in the remaining graph, with weights $\lceil\sqrt{s_e}\rceil$. Forward, merge an accumulated set of size $k-1$ with the next singleton; the $4-k$ previously deleted groups are exterior. Sum the shared $X$ axis and append the sides' private variables to $Y$ and $Z$. Use the usual rectangular schedules except for the last merge, which places $Y,X,Z$ on the three axes of the further fixed shape of Section 6. Order the final array by the private tuple and accumulate the linear interpolation, bit and weight sums by sequential scans. A batched leaf or failed guard directly sums for each private tuple.

### Coefficient

Normalize log charges by $4\sqrt{A' Z_\ast}\,n/\sqrt\Lambda$. The root local charge is at most $\sqrt{Q_0/\eta_0}+24/K+o(1)$. Each axis has normalized log at most $\sqrt{8/(9\cdot.1934)}+o(1)<3+o(1)$, so this includes the grid padding. The root external mass of one batched call is at most $\sqrt{(5/9)/\eta_0}<G=1.695$. At depth one the internal coefficient per unit normalized link is at most $1/(6\sqrt{.1910})<D_1=.3814$, since the graph-size ratio is at most $1/3+o(1)$ and $2/r=1/2$.

For the $k$th merge, let $U$ and $V$ be the link sets inside the accumulated $k-1$ groups and inside the exterior, respectively. The five disjoint classes $X,Y,Z,U,V$ then have cardinalities
$$
 N=(k-1,(k-1)(4-k),4-k,(k-1)(k-2)/2,(4-k)(3-k)/2).
$$
Put $w_e=\sqrt{s_e/P^*}$, so $\sum_e w_e^2\le1$. Write $W$ for the vector of sums of $w_e$ in these classes. The backwards selection gives $W_X\le(2/k)(W_X+W_U)+o(1)$ by averaging degrees on the remaining $k$ groups. The total weight of edges left when $k$ groups remain is at least $k(k-1)/12$ times the original weight, since at each prior selection the minimum degree was at most $2/j$ of the weight on the $j$ groups then remaining and the products telescope. Hence $W_Y+W_Z+W_V\le f\sum W+o(1)$ for $f=1-k(k-1)/12$. These statements first hold exactly for the scaled rounded selection weights and then up to $o(1)$ for $w_e$, as $P^*\to\infty$ uniformly. Define $a=(1-2/k,0,0,-2/k,0)$ and $b=(-f,1-f,1-f,-f,1-f)$. The two inequalities are $a\cdot W,b\cdot W\le o(1)$.

For any of the eighteen permutations $(x,y,z)$ of $(1,1.001,0),(1,.835,.332),(1,.583,.668)$, the external contribution is at most $E=G((k-1)y+z)/4$. With $c=(x,y,z,0,0)$ the internal contribution is at most
$$
 D_1\left(\sum_{j=1}^5N_j\max(0,c_j-xa_j-tb_j)^2\right)^{1/2}+o(1)
$$
for any fixed $t\ge0$. Subtracting the two constraint multiples changes the upper bound by at most $o(1)$; replacing negative coefficients by zero and applying Cauchy–Schwarz gives this form. For the first two merges the rational witnesses give a combined charge below $1.759$. Sort the eighteen triples lexicographically. The digits give $4t$ in that order.

| $k$ | $4t$ | $R$ |
|---|---|---|
| 2 | 332200000000000000 | 1.558 |
| 3 | 443322120100000000 | 1.749 |

Substituting gives $E<R$ and $D_1^2\sum_j N_j\max(0,c_j-xa_j-tb_j)^2<(R-E)^2$. These are rational inequalities using only the five displayed class sizes, the indicated digits and the three triples above. At the last merge $Y,Z$ contain only private variables, with log charges at most $3G/4<1.2713$ and $G/4<.4238$. The first degree constraint bounds $X$ by half the total link weight, with normalized charge at most $.3814\sqrt6/2<.4672$. Thus the further fixed shape of Section 6 has normalized work below $1.759+o(1)$, by the padding rule and its rank bound. Interpolation and accumulation are covered by the external output size.

For deeper descendants the depth-one generation charge including private choices is at most $G/4+(1/3)\sqrt{(3/4)/.1910}<1.085$. Tail generation and final local charges together are at most
$$
 \frac{1}{6\sqrt{.082}}\max\left(\frac{\sqrt{11/36}}{1-.315},\,\sqrt{4/3}\right)<.673.
$$
Indeed the ratio is $(1/6)\sqrt{25/7}+o(1)<.315$ eventually, and the geometric sum plus terminal local term is bounded by the indicated maximum. The root calls each batched group once per weight vector, so descendant costs have no additional root generation factor. Leaf work adds only lower-order direct work to the output or generation charge. The root bound sets the largest charge since $\sqrt{.6/\eta_0}>1.759$ for $\eta_0<.1935$.

At index $j_0$ the leading base-two charge is at most
$$
 c_{j_0}=\frac{4\sqrt{A'Z_\ast}}{\ln2}\left(\sqrt{.6/\eta_0}+24/K\right).
$$
Use two finite-alphabet stacks for each logical stream, holding the nearest symbols on either side of its cursor at their tops. Each move transfers one symbol. The number of roles is fixed, including at most 66 link lists, group tables, matrix and graph scratch roles. Record sizes are polynomial in control lengths, precision and $\ell$.

Frame marks on cursor stacks preserve the parent records without scans. Stage arguments before hiding the parent and results before restoring it in stacks with the same nested marks. Charge copies to active scans and erasures to writes. Rank products use the fixed streams and scan bounds of Section 6.

Simulate each work tape by two finite-alphabet stacks holding its left part and current/right part nearest first, with missing symbols blank. Each read, replacement or transfer uses a bounded number of TM2 push, pop, peek, load, branch and goto commands. Use Boolean start and output stacks with identity equivalences. Popping reads encodeNat least significant first, with 0 empty. Handle 0 and 1 as specified, and push the output most significant bit first. Clear other stacks and reset control before halt for Mathlib's haltList. Simulation and cleanup cost a constant times the charged steps. The same program works at every length.

### Uniform errors

The estimates apply uniformly to the selected indices. In the root degree, pair and copy exponent bounds the margin from 1 is at least $c2^{-j_0}$ for an absolute $c>0$ by the definition of $\eta_0$. All other margins are fixed. The $O(\Lambda^{1/4}\log\Lambda)$ copy reserves are absorbed by $c\Lambda 2^{-j_0}\ge c\Lambda^{15/16}$. Thus the additive packing errors of Section 3, after division by the main sizes, are exponentially small in a positive power of $\Lambda$, apart from the explicit $O(1/\Lambda)$ concentration factor. This gives $PB/M=1+O(1/\Lambda)$ and $(1+O(1/\Lambda))/r^2$ and $(1+O(1/\Lambda))/r$ slot fractions. The same relative error holds for the upper child size ratios and can accumulate by at most $O(\log\Lambda/\Lambda)$ on a path. Every active $u\ge\sqrt\Lambda$, so $u/(\eta_d\Lambda)=1+O(\Lambda^{-1/2})$. Also $D\ge 2^v$. In (20) the term $8Mb_i$ has relative size $O(\Lambda/2^v)$ and the inherited term has relative size $O(\Lambda^{O(1)}/(2\beta)^v)$; the ceiling and $u-1$ in $h$ contribute $O(1/u+\Lambda/M)$. Consequently the displayed $P^*$ has relative error $O(\Lambda^{-1/2})$ uniformly.

At depth one the private-mass error is bounded by $O(L_{\rm ext}/\Lambda+P_{\rm root}+B_{\rm root}\Lambda^3)$, and the rounded order incurs $O((P^*)^{-1/2})$ per link. The mode integral bound of Section 6 gives uniform relative multiplicative errors $O(\Lambda^{-1/2})$ and additive $O(M/D)$ per link in the charges at positive weight, with zero charge at weight zero. The additive errors are negligible compared with $M/(\sqrt u\Lambda^{1/100})$ because $D\ge2^v$. Grid padding and scan bounds have additive costs polynomial in $h,\Lambda$ in the log. The strict depth-one and tail numerical margins therefore still keep the root charge dominant.

In Section 1, $T/m=1+O(1/\Lambda)$, the relative mode-count overhead is $O((\log J)^{-5})$, $Jb=n+O(n/\Lambda^2)$ and the additive block and field costs give $M\le4n+O(n/\Lambda)$. The precisions and scalar degrees have log size $O(\Lambda\log\Lambda)$ since $\beta\le 2^{24}\Lambda^{1/16}$. All fixed-bit, weight-vector, interpolation and other traversal overheads on a path add at most
$$
 O(P_{\rm root}\Lambda\log\Lambda+
 s e^{-c\sqrt\Lambda}\log\Lambda+
 \Lambda(\log\Lambda)^2).
$$
Log arithmetic overhead, entry recursion and modular passes add at most $O((s^{9/10}+n/\Lambda)\log\Lambda)$, allowing a factor polynomial in the coefficient and control sizes per contraction depth. Direct leaves add $O(H)=O(n/\Lambda^{11/20})$. All these and the selection cost are $O(n/\Lambda^{1/2+1/100})$ in the log. These bounds are uniform in $j_0$. The guards hold for all sufficiently large $n$. On earlier guard failures correctness follows by direct summation or trial division.

Use the root coefficient $c_{j_0}$ above with $\Lambda\ge L(n)$. The explicit parameter formulas give $c_{j_0}=c_*+O(2^{-j_0})$, using $Z_\ast=\pi^2/6$. This proves the stated quantitative bound for the single machine that selects $q(n)$, with its selection cost included.

## 8. Strict comparison with the accepted level-3 bound

The accepted result 24fc4739-7b64-40d2-869f-b251f6e412b5 has exact class $2^{O(n/L(n)^\gamma)}$ with $\gamma=\log_2(12/11)/2<1/2$. Since $a(n)\to0$, each function in the new class is eventually at most $2^{(c_*+1)n/\sqrt{L(n)}}$, hence belongs to the old class and is little-o of the same old-class function $g(n)=2^{n/L(n)^\gamma}$. Indeed $(c_*+1)n/\sqrt{L(n)}\le n/(2L(n)^\gamma)$ eventually.

The quantitative class also strictly improves the bound $2^{(c_*+o(1))n/\sqrt{L(n)}}$. It lies in that class, and the single function with log base-two $c_*n/\sqrt{L(n)}+\sqrt{a(n)}\,n/\sqrt{L(n)}$ belongs to the old class and dominates every new function by little-o. For each fixed $C$, eventually $Ca(n)\le\sqrt{a(n)}/2$, and $n\sqrt{a(n)}/\sqrt{L(n)}\to\infty$ by the inverse-power term.

## 9. Exact rank schedules from the polynomial tensor constraints

Use the algebraic closure $E$ of $\mathbb F_2$. We use Strassen's asymptotic spectrum duality theorem (*The asymptotic spectrum of tensors*, J. Reine Angew. Math. 384, 1988, Theorem 3.2). For a tensor $T$, $\inf_{j\ge1}\operatorname{rank}(T^{\otimes j})^{1/j}=\max_\phi\phi(T)$, where $\phi$ runs over normalized, restriction-monotone maps additive on direct sums and multiplicative on tensor products. Rank uses sums of pure tensors, so tensoring algorithms makes the infimum a limit. We derive the specific matrix bounds, following the polynomial argument of Amanov, van den Berg and Zuiddam (arXiv:2610.30054v1). A Laurent coefficient degeneration with regular image and target constant coefficient preserves $\phi$ inequalities: taking the $j$th tensor power and interpolating its decoded degree at $O(j)$ nonzero points gives a restriction of $O(j)$ direct copies. Taking $j$th roots eliminates this factor.

Let $P_{a,b}$ multiply arrays of lengths $a,b$ with output length $a+b-1$. Evaluation and interpolation give rank at most $a+b-1$. It is monotone in each length by padding. Fix $\phi$ and put $p_i=\log_2\phi(D_i(2))$ for the dimension-$2$ pairing on the legs other than $i$. Scalar restriction and rank give $0\le p_i\le1$. Multiplicativity of pairings and bounding $v^k$ between consecutive powers of two give $\phi(D_i(v))=v^{p_i}$.

Let $T$ be a partial direct sum of $m$ tensors $T_j$, sharing leg 1 and disjoint on legs 2 and 3, with $p=p_1>0$. Tensor with $P_{m,m}$ on indices $k=i+h$. On sector $j$ use exponents $i^2$, $j^2+2jh$, $-2jk$ on the three legs. Their sum $(i-j)^2$ leaves only $i=j$ at parameter zero, giving $(\bigoplus_j T_j)\otimes D_1(m)$ by relabeling $k=j+h$. For isomorphic summands of value $v$ this gives $\phi(T)\ge m^p v/2$ from rank $2m-1$. For arbitrary summands restrict $T^{\otimes N}$ on legs 2 and 3 to a fixed type. Its summands are isomorphic by factor permutations, with value $\prod_j\phi(T_j)^{n_j}$. Raise the previous inequality to $1/p$, sum over at most $(N+1)^m$ types, use the multinomial theorem and take $N$th roots to get
$$
 \phi(T)^{1/p}\ge\sum_j\phi(T_j)^{1/p}.
$$
This also applies after permuting the shared leg.

For a fixed $a$ consider $g(b)=\phi(P_{a,b})^{1/p_1}$ and $h(b)=\phi((23)P_{a,b})^{1/p_1}$ when $p_1>0$. They are positive, concave sequences. In fact the shared-left pair of length-$b$ products has invariant input subspace $(-zU,U)$ of arrays with $U$ of length $b-1$, with the corresponding invariant output subspace of the same form. The multiplication on these subspaces is $P_{a,b-1}$. On the quotients identify $(V,W)$ with $V+zW$, a surjection onto length $b+1$ on the right and $a+b$ on the output. Its kernel is exactly the stated subspace, and it commutes with multiplication by the shared left array. In bases of subspaces and complements the coefficient maps have triangular block form in the right and output legs. Scaling subspace coordinates against complement coordinates by opposite powers on the two legs kills the off-diagonal block and retains both diagonal maps. Thus the shared-left pair degenerates to $P_{a,b-1},P_{a,b+1}$ as a partial direct sum. Its original value is $2^{p_1}\phi(P_{a,b})$ since it is $P_{a,b}\otimes D_1(2)$. Superadditivity gives concavity; swapping right and output gives the same for $h$.

Also $g(3b+a-1)\ge2g(b)+h(b)$ and $h(3b+a-1)\ge2h(b)+g(b)$. To verify the underlying shared-left degeneration, put $s=a+b-1$, $t=s+b$ and encode two full right inputs of length $b$ and one middle right input of length $s$ by $V-z^tW+\epsilon z^bQ$. The resulting full source right length is $b+t=3b+a-1$. In its output the first $s$ coefficients give $AV$ modulo $\epsilon$, and the $s$ coefficients starting at $t$ give $-AW$ modulo $\epsilon$. Positions $s$ through $s+b-1$ contain only the shifted $\epsilon AQ$, giving coefficients $a-1$ through $s-1$ of $AQ$ after removing the factor. This middle map is $P_{a,b}$ with right and output exchanged, up to coefficient reversals, since its coefficient condition is $i+j=a-1+k$. All encodings and output maps act only on the last two legs. Applying superadditivity proves the inequalities.

The following growth calculation uses only those concavity and tripling inequalities. For integers $u,v,r,s\ge1$ set $m=\max(u+r,v+s)$ and $\lambda=(g(m)+h(m))/(2m+a-1)$. Every increment of either sequence before $m$ is at least $\lambda$, by concavity and averaging its later increments from $m$ to $3m+a-1$. With $A=g(u+r)$, $B=h(v+s)$ and $D=u+v+r+s+a-1$ this gives $A-g(u)\ge r\lambda$, $B-h(v)\ge s\lambda$ and $A+B\le\lambda D$. Weighted arithmetic-geometric mean and $1/A+1/B\ge4/(A+B)$ give
$$
 (g(u)/A)^{s/(r+s)}(h(v)/B)^{r/(r+s)}
 \le 1-\frac{4rs}{(r+s)D}.
$$

Fix positive integers $x_1,x_2,x_3$ and $S=\sum x_i$. For each permutation $\pi$ of the legs, let $\phi_\pi(T)=\phi(\pi T)$ and
$$
 G_n=\prod_{\pi}\phi_\pi(P_{nx_{\pi(1)},nx_{\pi(2)}})^{x_{\pi(3)}}\le(nS)^{2S}.
$$
Split $G_{n+1}/G_n$ by growing the first length and then the second. Since $P_{a,b}$ and $(12)P_{b,a}$ are isomorphic, reindex the first-length steps by $\pi\circ(12)$. This leaves two products of second-length growth factors, for fixed first length $a x_{\pi(1)}$ with $a=n,n+1$. In each product pair the permutations $\pi=(i,j,k)$ and $(i,k,j)$. Apply the growth calculation to the corresponding $g,h$ with fixed first length $a x_i$, starting lengths $nx_j,nx_k$, and increments $x_j,x_k$. The denominator $D$ is at most $(n+1)S$. Taking reciprocals and using $-\ln(1-y)\ge y$ yields a lower log growth of at least $4p_i x_jx_k/((n+1)S)$ for that pair. If $p_i=0$, the same bound is zero by monotonicity. Summing both products gives
$$
 \ln(G_{n+1}/G_n)\ge \frac{8}{(n+1)S}\sum_{i=1}^3 p_i\prod_{j\ne i}x_j.
$$
Sum in $n$, compare with the upper bound on $G_n$, and divide by $\ln n$ to obtain $4\sum_i p_i\prod_{j\ne i}x_j\le S^2$. Homogeneity and continuity extend it to positive real $x_i$.

For positive log axis lengths $l,m,s$, the matrix tensor is a tensor product of the three $D_i$ pairings and spectral log values are the corresponding weighted sums $lp_1+mp_2+sp_3$, after relabeling. Take $x_1=\sqrt{ms/l},x_2=\sqrt{ls/m},x_3=\sqrt{lm/s}$ to bound the sum by
$$
 F(l,m,s)=\frac{(lm+ls+ms)^2}{4lms}.
$$
For completeness, any spectral triple satisfies the three root grid conditions before taking floors. Put $q=\sum_i p_i$, which is at most $9/4$ by taking equal $x_i$. The linear conditions follow from $F(9/4,2,2)=169/36$ and permutation. For the squared condition suppose $q>0$ and take $x_i=(q-p_i)/(2q)$, which have sum 1. The quadratic spectral constraint then reads
$$
 q\sum_i p_i^2+3p_1p_2p_3\le q^2.
$$
Write $v_i=p_i-q/3$ and $D=\sum_i v_i^2$. The product $v_1v_2v_3$ is at least $-qD/18$. Indeed a negative product has one negative coordinate $-w$ for $w\le q/3$ and two nonnegative coordinates summing to $w$, with product at most $w^2/4\le D/6$. Expanding the product of the $p_i$ gives at least $q^3/27-2qD/9$. Substitution yields $D\le3q-4q^2/3$, hence $\sum_i p_i^2\le3q-q^2$. Therefore $4\sum_i p_i^2+9q\le21q-4q^2\le27$, using that this polynomial increases up to $9/4$. If $q=0$ it is immediate. Each of the three conditions is downward closed on nonnegative coordinates, as needed for floors.

It suffices to use rational fixed shapes with integer exponents by a common rescaling. For square axes the bound is $9/4$. The thin and intermediate values are $F(1,1,1/2)=2$ and $F(1,1,3/4)=25/12$. For the further integer triple $(12713,4672,4238)$ direct rational substitution gives $F<17590$. Applying spectral duality to the tensor with these axis powers of two gives exact rank below the thresholds of Section 6 on large fixed powers. Tensor and pad to find a common base $b=2^{20k}$ for all the shapes in Section 6, with coefficients in a finite binary extension. Every tensor rank here is for the matrix coefficient identity $\sum_{i,j,k}x_{ij} y_{jk} z_{ki}$, so a decomposition produces precisely the required bilinear schedule. Flattening on the leg incident to the two largest axes gives their product as a lower bound, since its rows have disjoint nonempty supports.
