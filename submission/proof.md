# Deterministic factoring with short-residue Fourier fields and adaptive merge trees

Let $L(n)=\log_2(n+2)$, with $n$ the input length under Computability.encodeNat. We show that a single deterministic finite-alphabet Mathlib TM2 computes Nat.minFac on every natural input in time $O(2^{18.01 n/\sqrt{L(n)}})$. The encodings are both Computability.encodeNat. Here the exponent coefficient is the fixed decimal $18.01$, and the leading multiplicative constant is unrestricted. All logs have base 2 except the natural logarithm $\ln$.

Joseph M. Shunia's *An Improved Subexponential Bound for Deterministic Integer Factorization* (Hexagon 2610.00711v1) gives the square-root-log rate with an unspecified exponent coefficient by combining the Fourier multiplication reduction with the contraction algorithm of Appendix D of OpenAI's *The Exponential Time Hypothesis is False* (25 October 2026 revision). We provide a proof specialized to exact smallest-factor computation on TM2. The contraction algorithm and its nonstandard estimates are proved here for the specific coefficient rings needed in the application.

An exterior-power deformation with a precision obstruction is discussed in [A majority-state precision witness for the exterior Cauchy lift](https://github.com/1337isnot1337/integer-factoring/blob/1b331929bb774ae8dcb8f50cdd10a3243b7c649f/research/exterior-majority-precision-witness.md). Here the characteristic-two deformation, the modular weighted prefix queries, and the Cauchy minor-degree bound yield a fixed leading coefficient.

## 1. From a divisor-prefix query to a small-interaction network

For \(N\ge2\) of length \(n\), use \(n\)-bit fixed-width words for potential divisors, and at each prefix decide whether a divisor greater than 1 matches. Follow a 0 choice if it has an extension, otherwise 1. This finds the least divisor greater than 1, because these words are in numeric order and \(N\) gives an initial witness. That divisor is prime, since every proper factor greater than 1 of a composite divisor would also divide \(N\). Return 2 and 1 for inputs 0 and 1.

We use a weighted count to decide a prefix. Let \(S_N\) be the set of eligible divisors for the prefix. With \(h=\max(1,\lfloor\log_2(n)/2\rfloor)\), we have
\[
|S_N|\le K=2^{\lceil n/h\rceil+2^h\lceil\log_2(n+1)\rceil},
\qquad \log_2 K=O(n/\log(n+2)).
\]
Indeed each prime below \(2^h\) gives at most \(n+1\) exponent choices. For the other primes the sum of exponents is at most \(n/h\), and every exponent \(b\) contributes at most \(2^b\) choices. A nonzero difference of two distinct elements has fewer than \(n+1\) prime divisors, all at least 2. Thus at most \(nK^2\) primes have a collision on \(S_N\).

Enumerate the first \(nK^2+1\) primes by deterministic trial division. The central binomial coefficient is at least \(4^m/(2m+1)\), since the \(2m+1\) binomial coefficients sum to \(4^m\) and the middle one is maximal by their successive ratios. It is at most \((2m)^{\pi(2m)}\), since the exponent of prime \(p\) in \(\binom{2m}{m}\) is the sum of \(\lfloor 2m/p^j\rfloor-2\lfloor m/p^j\rfloor\) over \(j\ge1\), each summand at most 1. This gives \(\pi(2m)=\Omega(m/\log(m+2))\). Thus the maximum prime \(\ell\) enumerated and total work are \(2^{O(n/\log(n+2))}\), using for example a cutoff quadratic in the number of requested primes for all sufficiently large \(n\).

For each prime \(\ell\) use the algebra \(R_\ell=\mathbb F_2[Z]/(Z^\ell-1)\) and sum \(Z^d\) over \(d\in S_N\), with exponent reduced modulo \(\ell\). An empty set gives zero for all primes, and a nonempty set gives a nonzero result for at least the collision-free prime, since the distinct monomials \(1,\ldots,Z^{\ell-1}\) are a basis. The exponent weight splits as a product of the first operand's local digit weights. Hence this weighted count uses the same network graph, producing a tensor value in \(R_\ell\) at each valid local assignment and zero on failure. Multiplication and addition in \(R_\ell\) take polynomial time in \(\ell\).

Partition each query into slices of exact positive operand lengths \(i,j\) with \(i+j\le n+1\). This inequality holds since \(xy\ge2^{i+j-2}\) and \(N<2^n\). At most \(n^2\) slices suffice. Require the first operand length at least 2, excluding 1. Enforce the prefix and exact lengths in the local digit checks. Sum the slice values in \(R_\ell\) for each prime.

Put \(\lambda_0=\lfloor L(n)\rfloor\) and choose the least power of two \(J\ge4\) with \(J\lambda_0^2\ge n\). Write \(J=A_1A_2\) for near-equal powers of two with \(A_1\ge A_2\), and put \(b=\lceil(n+1)/(J-1)\rceil\), \(B=2^b\). The two arrays have lengths at most \(\lceil i/b\rceil,\lceil j/b\rceil\), whose sum is at most \(\lceil(i+j)/b\rceil+1\le J\). Pad each to \(J\). We construct a modulus \(Q>J(B-1)^2\) with a principal roots-of-unity transform of length \(J\) and field-record width \(w=\lceil\log_2 Q\rceil\le2b+O(\log n)\).

Let \(k=2b+\log_2 J+1\) and let \(H_3\) be the smallest power of 3 at least \(2k\). It has at least \(k\) units, since exactly one third of its residues are divisible by 3. For the first \(k\) unit residues \(c\) modulo \(H_3\), form the simultaneous congruences \(p\equiv1\pmod J\) and \(p\equiv c\pmod{H_3}\). The Chinese remainder theorem produces a unit class modulo \(JH_3\). Find the least prime in it by progression enumeration and deterministic trial division. Linnik's least-prime theorem states that there are absolute constants \(C_0,C_1\) with the least prime in any unit class modulo \(q\) at most \(C_0 q^{C_1}\). We use only the existence of a fixed exponent, as in Xylouris, [On Linnik's constant](https://arxiv.org/abs/0906.2749). Since \(H_3=O(k)=O(\log^2 n)\) for large \(n\), these searches and the prime sizes are polynomial in \(n\). Termination is by the theorem, so its constants need not be known to implement the enumeration. Distinct choices of \(c\) guarantee distinct primes. Stop and take their product \(Q\) as soon as it exceeds \(J(B-1)^2\). There are enough choices because \(2^k>J(B-1)^2\). The final multiplication increases \(\log Q\) by only \(O(\log n)\), establishing the bound on \(w\).

For each selected \(p\), find \(a\ne0\) with \(a^{(p-1)/2}\ne1\) by trying all residues: the degree of the polynomial \(X^{(p-1)/2}-1\) is below \(p-1\). Then \(\omega_p=a^{(p-1)/J}\) satisfies \(\omega_p^{J/2}=-1\) and \(\omega_p^J=1\), since an odd prime has only \(\pm1\) as roots of \(X^2-1\) and Fermat's theorem applies. CRT combines them as \(\omega\) modulo \(Q\). Work in \(\mathbb Z/Q\mathbb Z\) with canonical representatives of \(w\) bits. Both 2 and \(J\) are units. If \(0<k'<J\) has \(v_2(k')=v\), shifting the sum of \(\omega^{k'j}\) over \(j\bmod J\) by \(J/2^{v+1}\) multiplies it by \(-1\), so the sum is zero. The same holds with \(\omega^{-1}\). Thus the transform with \(\omega^{-1}\) and inverse scale \(J^{-1}\) inverts the forward transform and takes the coordinatewise product to cyclic convolution. The support bound above ensures ordinary convolution has no wrap. Each coefficient is at most \(J(B-1)^2<Q\), so its canonical residue is exactly the integer coefficient. All field-record arithmetic and the computation of \(\omega\) use polynomial bit time in \(n\).

Write the original digit index $j=r+A_1s$ and the transformed index $k=u+A_2v$, where $r,v\in[0,A_1)$ and $u,s\in[0,A_2)$. We have
$$
 \omega^{jk}=\omega^{ru}\omega^{A_1su}\omega^{A_2rv}.
$$
First, the $A_1$ input gates of each operand each compute, for every $u$, the sum in $s$ for their fixed $r$, multiplied by $\omega^{ru}$. Send each resulting value from that gate to middle gate $u$. The middle gate takes one value from every $r$ for each operand. For each $v$ it forms both full transforms at $u+A_2v$ using the last factor $\omega^{A_2rv}$ and multiplies their results. These intermediates stay local. The same middle gate performs the first stage of the inverse transform, with the roles of $A_1,A_2$ exchanged, and input index $k=u+A_2v$. Thus its sums now vary $v$ holding $u$ fixed, so all its inputs are available without wires. It sends one result to each of the $A_1$ final inverse gates, with the appropriate inverse twiddle. Each final inverse gate completes the sums in \(u\) and applies \(J^{-1}\). There are exactly \(2J\) residue fields between first and middle stages and \(J\) fields from middle to final inverse. Require every field to use the canonical \(w\)-bit residue. All inverse operations use \(\omega^{-1}\).

At the first gates verify digit restrictions by undoing the twiddle and inverting the transform on the \(A_2\) local digits via root \(\omega^{A_1}\), whose half-length power is \(-1\) when \(A_2\ge2\). The same orthogonality proves that this inverse recovers the unique digit tuple; for \(A_2=1\) the transform is the identity. Enforce the bound \(0\le d<B\) at every digit, the exact operand lengths including the leading bit and zeroes above it, and the required prefix. For the first operand a passing gate returns \(Z^{v\bmod\ell}\), where \(v\) is the integer sum of its digits with the corresponding base powers. Other passing gates return 1. No independent digit wires are needed.

Let \(F_0\) be the largest power of two at most \(\lfloor L(n)\rfloor\), capped at \(A_1\). Compute it using the corresponding bit lengths. This power of two divides \(A_1\). Merge \(F_0\) neighboring final gates at a time, ordering them by the residue class \(r\) in digit indices \(r+A_1s\). Each resulting gate computes all coefficients in its union of intervals of length \(F_0\) using the same inverse formulas. Within each interval, propagate the supplied incoming carry using quotient and remainder on dividing \(c_j+\mathrm{coeff}_j\) by \(B\), require every remainder to equal digit \(j\) of \(N\), and compare the final carry with the boundary field. Hardwire \(c_0=c_J=0\). Because \(B+(B-1)^2<B^2\), the carry bound \(c_j<JB\) holds by induction, so \(b+\log_2 J\) bits suffice per boundary field. Summing the carry equations weighted by \(B^j\) telescopes to \(xy=N\). For fixed operands, transform fields and then carries in increasing digit order are unique. Conversely a satisfying edge assignment decodes uniquely to the operands via the inverse first stages and must satisfy the product and slice constraints.

Put first and final gates on one side and middle gates on the other. Subdivide each carry bit with one equality vertex on the other side. For sufficiently large \(n\), \(F_0<A_1\) and consecutive intervals belong to different final gates. For any exceptional length use trial division if \(F_0\ge A_1\). The sliced construction therefore uses
\[
3Jw+2(J/F_0-1)(b+\log_2 J)\le 6n+o(n)
\]
bit edges. Indeed \(J=\Theta(n/\log^2(n+2))\), \(Jb\le n+O(n/J+J)\), \(Jw\le2Jb+O(J\log(n+2))\), and \(F_0\to\infty\). Its degrees are at most \(O(F_0(A_1+A_2)(w+b+\log_2 J))=O(\sqrt n(\log(n+2))^2)\). Between a first gate and a middle gate there is only one transform field, and between a middle gate and a merged final gate there are at most \(F_0\) of them. A carry equality vertex has degree two. Thus parallel-edge multiplicity is \(O(F_0w+2)=O((\log(n+2))^3)\). Graph construction and tensor predicates have polynomial bit cost in \(n,\ell\), with only the weighted entries depending on \(\ell\).

## 2. Contraction goal and choice of parameters

We contract a bipartite graph with at most \(Cs\) bit edges, maximum degree at most \(\Delta=\lceil s^{5001/10000}\rceil\), a depth-dependent parallel-edge multiplicity bound given below, and polynomially many vertices, for \(s=n+2\) in this application and a fixed \(C\). Use \(\Lambda=\lceil\log_2 s\rceil\) and \(e=4\Lambda\). As coefficient field inside the ring use \(\mathbb F_{2^e}\), constructed by enumerating degree-\(e\) monic binary polynomials and testing divisibility by every monic polynomial through degree \(\lfloor e/2\rfloor\). This costs polynomial time in \(s\). To see existence, the distinct roots of \(X^{2^e}-X\) form a field with \(2^e\) elements by closure under addition, multiplication and nonzero inversion. Elements generating a proper subfield have degree \(d\mid e\) with \(d\le e/2\) and satisfy \(X^{2^d}-X=0\). The sum of these root counts for \(1\le d\le e/2\) is below \(2^e\), so an element of degree \(e\) exists.

Let \(k=\mathbb F_{2^e}[Z]/(Z^\ell-1)\), with \(R_\ell\) embedded by extending the coefficient field. Let \(O=k[[\tau]]\) and \(O_p=O/(\tau^p)\). We calculate at finite precision using \(\tau\)-series and use \(k((\tau))\) for formal identities. Precision means the power of \(\tau\) through which coefficients are retained. All scalar divisions are by elements of the field \(\mathbb F_{2^e}((\tau))\) with explicit valuation. Remove the indicated power of \(\tau\) and use the inverse of the remaining unit, whose coefficients may be found successively by multiplication and choosing each coefficient to make the product 1. Interpolation in an auxiliary variable uses distinct field elements as nodes, whose pairwise differences are scalar units in every \(O_p\). Hence evaluation at \(D+1\) distinct such points recovers any polynomial of degree at most \(D\), by usual Lagrange polynomials, when \(D<2^e\). All these arithmetic operations on records of precision polynomial in \(s\) have bit cost polynomial in \(s,\ell\), using coefficient arrays in the field basis and variables \(Z,\tau\). The parameter \(\ell\) is bounded as above.

A contraction call receives a graph, tensor descriptions, and precision $p$. Each original or newly created tensor is tagged with its creation precision. To interpret its entry at a larger precision, evaluate it at creation precision, use its canonical polynomial representative of degree less than its creation precision, and then reduce if needed. For the deformation of a call, keep the same coordinate lifts as elements of $O$. Precisions will increase on every descent, so this rule is the canonical lift of the entry at the call's precision. It need not preserve operations, which is harmless: correctness of each call concerns the contraction of its specified entries.

Let \(H=\lceil s/\lfloor\Lambda^{11/20}\rfloor\rceil\) and \(v=\lceil\Lambda^{1/4}\rceil\). Compute these powers by comparing integer twentieth and fourth powers, respectively. If \(M\le H\), enumerate all edge assignments directly. Otherwise choose the depth parameters
\[
 r_0=12,\quad r_1=12,\quad r_d=6\ (d\ge2),\qquad
 \eta_0=.0972,\quad \eta_1=.0248,\quad
 \eta_d=.0251(10/27)^{d-2}\ (d\ge2).
\]
Set \(r=r_d\), \(u=u_d=\lfloor\eta_d\Lambda\rfloor\), \(a=a_d=\sum_{j\le d}(u_j+v)\), \(a_{-1}=0\), \(B=2^a\), \(\kappa=r^a\), and \(D_0=\kappa^2\). Labels are chosen anew at every call. The certified child shrink is \((1001/1000)(2/r)\), at most \(1001/3000\) in the tail, so active depth is at most \((11/20)\log\Lambda/\log(3000/1001)+O(1)\). Since \((3000/1001)^{10}>(27/10)^{11}\), unfloored \(u\) grows at least as \(\Lambda^{1/2+\epsilon}\) for some positive \(\epsilon\), uniformly. Eventually \(u\ge\Lambda^{1/2}\) and the total reserve \((d+1)v=o(\Lambda)\).

The leading upper bounds for \(a/\Lambda\) at the successive regimes are \(.0972\), \(.0972+.0248\), and \(.0972+.0248+.0251/(1-10/27)\). Each is below \(.163\), which gives \(B\le s^{.163}\) eventually. Moreover \(12^{200}<2^{717}\) and \(6^{1000}<2^{2585}\). Multiplying the first two upper bounds by \(1+2(717/200)\) and the third by \(1+2(2585/1000)\) gives values strictly below \(.9995\). The reserve from the \(v\) increments is \(o(\Lambda)\), uniformly. Consequently \(B\kappa^2\le s^{.9995}\) and \(\kappa\le s^{.49975}\) for all sufficiently large \(s\) at every active depth. Use \(W_{\max}=2B_d\) at depth \(d\). The Section 1 root multiplicity \(O((\log(n+2))^3)\) is below \(2B_0\) eventually. Every child has multiplicity at most \(2B_d\) by the explicit graph construction below, so the bound holds for deeper graphs since \(B_{d+1}\ge B_d\). Then \(W_{\max}\kappa^2\Lambda^4=o(M)\), \(B\kappa^2=o(M)\), and \(\Delta\kappa\Lambda^2=o(M)\), because \(M>H\) and \(.5001+.49975<1\). Test the degree and multiplicity bounds, \(u\ge2\), \(2B\le\Delta\), and \(MB^2+1\le2^e\), together with the padding test. If a test fails, use direct summation. These failures can only occur for finitely many root sizes by the uniform estimates and the enforced shrink.

## 3. Packing the edges by vertex labels and slot numbers

Label vertices by \(\{1,\ldots,r\}^a\), with \(\kappa=r^a\) possible labels. We bound the load of every ordered pair of endpoint labels by choosing the two sides' labels in sequence.

We first give a weighted labeling lemma. For a finite set of items, consider \(L_0\ge1\) constraints. Each names a label from the \(\kappa\) labels and weights \(c_j\) on all items \(j\), with \(0\le c_j\le B_\ast\) integral and \(B_\ast\ge1\). Each constraint can have its own \(B_\ast\). We want to upper bound the sum \(X\) of weights of items assigned its named label. Under independent uniform labels its mean is \(\mu=\sum_j c_j/\kappa\). For a rational \(0<\varepsilon\le1\), put \(\lambda=\lceil\log_2(L_0+2)\rceil\) and in this constraint set
\[
 z=1+\frac{\varepsilon}{4B_\ast},\qquad
 h_\ast=\left\lfloor(1+\varepsilon)\mu+
                     64 B_\ast \lambda/\varepsilon\right\rfloor.
\]
Use the sum over constraints of \(\mathbb E[z^{X-h_\ast}\mid\text{assigned labels}]\) as potential. By convexity, \(z^{c_j}-1\le(c_j/B_\ast)(z^{B_\ast}-1)\). For \(v_\ast=B_\ast\ln z\le\varepsilon/4\), use \(e^{v_\ast}-1\le v_\ast+v_\ast^2\), which follows from the exponential series for \(0\le v_\ast\le1\) and \(\sum_{j\ge2}1/j!\le1\). The initial logarithm of the constraint's term is at most
\[
 -h_\ast\ln z+\frac{\mu}{B_\ast}(z^{B_\ast}-1)
 \le \big((1+\varepsilon/4)\mu-h_\ast\big)\ln z
 <-7\lambda,
\]
where the last bound uses \(\ln z\ge\varepsilon/(8B_\ast)\) and the floor error at most 1. The whole initial potential is below 1. A conditional term is \(z^{-h_\ast}\) times the product of \(1+(z^{c_j}-1)\Pr(j\text{ gets the named label})\) over items, since the unassigned items are independent. The probabilities are \(0,1,1/\kappa\), and the expected factors are exact rationals. Enumerate each next label and choose one minimizing the potential, which by averaging does not increase. At the end \(X>h_\ast\) in any constraint would make its term exceed 1. All counts, weights and exponents in the application are polynomial in \(s\), and rational multiplication and comparison have polynomial bit costs, including the lengths of products across the polynomially many constraints.

First label the left vertices with \(\varepsilon=1/\Lambda\). For each label \(\alpha\), constrain the total degree \(M_\alpha\) of left vertices with that label using the degree weights, bounded by \(\Delta\). For each right vertex \(b\) and each \(\alpha\), constrain its edge count \(d_{b,\alpha}\) into left vertices with that label, using the pairwise parallel-edge multiplicities bounded by \(W_{\max}\). All constraint-count logs are \(O(\Lambda)\). The lemma gives
\[
 M_\alpha\le(1+\varepsilon)M/\kappa+O(\Delta\Lambda^2),\qquad
 d_{b,\alpha}\le(1+\varepsilon)\deg(b)/\kappa+O(W_{\max}\Lambda^2).
\]
Next label right vertices, using the now fixed integer weights \(d_{b,\alpha}\) for every ordered pair \((\alpha,\beta)\) with named label \(\beta\). Their sum over \(b\) is \(M_\alpha\), and their maximum is \(O(\Delta/\kappa+W_{\max}\Lambda^2)\). The same lemma gives the pair load
\[
 X_{\alpha,\beta}\le (1+\varepsilon)^2 M/\kappa^2
        +O(\Delta\Lambda^2/\kappa+W_{\max}\Lambda^4)
 \le (1+o(1))M/\kappa^2 .
\]
The last error is uniform by the inequalities of Section 2. Pad each ordered class to the same load \(J_{\rm pad}\), the largest class rounded up to a multiple of \(B\). Since \(B\kappa^2=o(M)\), \(J_{\rm pad}\le(1+o(1))M/D_0\). If the actual integer test \(J_{\rm pad}\le(1001/1000)M/D_0\) fails, directly sum the call. Group the ordered pair classes by their coordinatewise unordered pairs of symbols. If $a'$ coordinates have differing symbols, there are $2^{a'}$ orientations and hence that many padded ordered classes for this unordered description. Assemble packets of $B$ slots by taking $2^{a-a'}$ slots from every orientation class per packet. This uses all padded slots. Number slots $0,\dots,B-1$ so that bit $i$ specifies the orientation at each unequal coordinate and is a free copy bit at each equal coordinate. At unequal coordinates, bit zero assigns the smaller symbol to the row side, and bit one assigns it to the column side. A real edge occupies the same slot at its two ports. There are at most $(1+o(1))M/B$ packets. At every coordinate and every symbol, at most $(1+o(1))M/r$ real ports on each side belong to vertices carrying that symbol: on the padded list the count is exactly $J_{\rm pad}D_0/r$. All operations here use polynomial-sized lists.

## 4. Deforming the wire equalities

Write \(\bar x=\sum_{j\ge0}x_j\tau^j\) for the polynomial using the binary digits \(x_j\) of a slot. Put \(S=\{\bar x:0\le x<2B\}\), \(S_0=\{\bar x:0\le x<B\}\) and \(\alpha=\tau^{a+1}\). Let \(C(T)=\prod_{q\in S_0}(T-q)\). In each packet set
\[
 W_{xy}(T)=\frac{C(T)}{C'(0)(T-\bar y+\bar x)}. \tag{18}
\]
The factor in the denominator cancels, since \(\bar y-\bar x\in S_0\), and \(W(0)\) is the identity on the real slot indices. All formal rational scalar calculations may be made in \(\mathbb F_{2^e}(\tau)\) before reduction at precision. For any \(t\in S\) there is a unique \(q\in S_0\) congruent to \(t\bmod\tau^a\). The valuations of \(t-k\) over \(k\in S_0\setminus\{q\}\) equal those of the nonzero elements of \(S_0\), by translation in the binary polynomial ring. Thus their powers of \(\tau\) cancel the valuation of \(C'(0)\) and the remaining factor is divisible by \(\tau^a\). Removing the factor of \(q\) cancels all needed powers. Removing any other factor loses less than \(a\), still covered by the remaining one. Hence \(C(t+\alpha z)/C'(0)\) is divisible by \(\tau^a\) coefficientwise, and every \(W_{xy}(t+\alpha z)\) is integral.

Take independent bits \(X,Y\) at the real column and row ports. The products \(A(Y),B_1(X)\) of the tensor-entry lifts come from the two bipartite sides. For every packet, denote the selected rows and columns by \(Y_P,X_P\) (those with bit one). Define
\[
 F(T)=\sum_{X,Y} A(Y)B_1(X)\prod_{\text{packets }P}
                       \det W[Y_P,X_P](T). \tag{19}
\]
A determinant of mismatched sizes is defined to be zero. An empty determinant is 1. At zero, the determinant of a minor of the identity is precisely the test that the selected subsets agree, so \(F(0)\) gives the contraction. Local expansions are integral by the entrywise integrality.

For row and column subsets of the same size \(j\), the degree of a packet determinant is at most \(j(B-j)\), which is at most \(B^2/4\). To see this, first use distinct indeterminates \(u_r,v_c\). Multiply the determinant of \(1/(u_r+v_c)\) by \(\prod_{r,c}(u_r+v_c)\). The result is a polynomial of total degree at most \(j^2-j\). It vanishes whenever two row indeterminates or two column indeterminates agree, so it is divisible by both Vandermonde products, whose combined degree is \(j^2-j\). Their quotient is therefore a scalar. This argument works over the scalar field of characteristic two, where differences still give distinct prime factors in the polynomial ring. Now specialize \(u_r=T+\bar x_r,v_c=\bar y_c\); the Vandermonde products are independent of \(T\) and the denominator has degree \(j^2\). Multiplication by \((C(T)/C'(0))^j\) accounts for all numerator factors of (18), giving degree at most \(jB-j^2\) because the determinant is a polynomial. The assertion holds for \(j=0\) by the empty determinant convention. With \(P\) denoting the number of packets, the degree of \(F\) is at most \(PB^2/4\).

## 5. Recovering the contraction from tapered local data

For an active call with $u\ge2$ let $h=\lceil PB/(8(u-1))\rceil$. For $t\in S\setminus\{0\}$ with $i=v_\tau(t)$ put $m_t=m(i)=h\max(0,u-i)$, $D_t=B/2^i$. Use only nodes with $m_t>0$. Define their working precisions
$$
 p_t=p+6hD_t+4M(a+1).
 \tag{20}
$$
We prove that $F(0)\bmod \tau^p$ follows from the first $m_t$ coefficients of each $F(t+\alpha z)\bmod \tau^{p_t}$. There are $B/2^i$ nonzero nodes of valuation $i$ for $0\le i<u$. Thus the sum of multiplicities is $Bh\sum_{i=0}^{u-1}(u-i)/2^i=Bh(2u-2+2^{1-u})>PB^2/4$. Since $M\le PB\le(1+o(1))M$, $u\to\infty$ uniformly, and $u/M\to0$, $h=(1+o(1))M/(8u)$, and in particular $m_t\le4M$ eventually. Test this last inequality before using the recovery precision, and use direct summation at this call if it fails. Set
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

The local expansion $E_t(t+\alpha z)$ has constant coefficient 1 and integral coefficients, as it is a product of powers of $1+\alpha z/(t-q)$ with $v_\tau(t-q)\le a$. Its reciprocal jet is computed via formal multiplication by successive coefficients, using only integral operations. For the multiplier in (21) one has
$$
 v_\tau(E_t(0))=
 D_t\sum_{j=1}^{a-i}\frac{j}{2^j}\bigl(m(i+j)-m(i)\bigr)
 \ \ge -6hD_t.
 \tag{22}
$$
Indeed the valuation is the sum over $q\ne0,t$ of $m_q(v_\tau(q)-v_\tau(t-q))$. When $v_\tau(q)<i$ the difference is zero. When $v_\tau(q)=i+j$ for $j>0$ the difference is $j$; the complete binary polynomial grid gives $D_t/2^j$ of these points. When $v_\tau(t-q)=i+j$ for $j>0$, there are equally many points, all of valuation $i$, and the difference is $-j$. This exhausts the nonzero contributions and gives the equality. The taper yields $m(i+j)-m(i)\ge-hj$. The geometric series and twice differentiating its finite-power limit give $\sum_{j\ge1}j^2/2^j=6$, proving the bound. Substituting $-t/\alpha$ into a jet of degree less than $m_t\le4M$ can lose at most another $4M(a+1)$ orders of precision. Hence (20) suffices to recover (21) modulo $\tau^p$; any coefficientwise errors are in $\tau^p O$ after multiplying each term. Compute each scalar \(E_t(0)(-t/\alpha)^j\) by factoring the indicated powers of \(\tau\) from each polynomial numerator and denominator before reducing. Each unit factor is expanded to the required precision. Only polynomially many factors of polynomial length occur, and their total valuation and every precision needed are polynomial in \(s\). Coefficient errors are killed modulo \(\tau^p\). The sum lies in \(O\) because it equals \(F(0)\) to precision \(p\) in the Laurent series algebra.

For each \(t\), interpolate \(F(t+\alpha z)\) at \(\lfloor PB^2/4\rfloor+1\) distinct constants from \(\mathbb F_{2^e}\). Their pairwise differences are units even with the extra coefficient variable \(Z\). There are enough points for large \(s\) because \(PB\le(1+o(1))M\) and \(B\le s^{.163}\), so the degree bound is below \(s^4-1\). The next section computes each local value by recursion.

On any path, the precision of a call at depth $d$ satisfies
$$
 p\ \le\ s\,\Lambda^{O(1)}2^{a_{d-1}},\qquad
 p_t=O(MD_t/u)\quad\text{at all its active }t.
 \tag{23}
$$
For the first inequality, each earlier increment in (20) has $M\le Cs$, $D_t\le 2^{a_j}$, and $a_j,u_j\le\Lambda$. There are $O(\log\Lambda)$ earlier active calls and the sequence $a_j$ is increasing. This plus the initial $p_0\le Cs$ proves it. For the second, $i<u$ and $D_t\ge2^{a_d-u}=2^{a_{d-1}+v}$. Thus $p/(MD_t/u)$ is bounded by $(s/M)\Lambda^{O(1)}u\,2^{-v}$, tending to zero since $M>H$ and $v\ge\Lambda^{1/4}$. The term $4M(a+1)$ is $o(M D_t/u)$, since $(a+1)u/2^v\to0$ uniformly by $v\ge\Lambda^{1/4}$ and $a,u=O(\Lambda)$. The remaining term is \((3/4+o(1))MD_t/u\), so \(p_t=(3/4+o(1))MD_t/u\) uniformly. In particular all precisions are polynomial in $s$.

## 6. Evaluating one local polynomial value

Fix \(t\) with \(m_t>0\) and a field lift \(\zeta\). Put \(T=t+\alpha\zeta\), \(i=v_\tau(t)<u\), \(D=D_t\). A vertex is in the group specified by its label at coordinate \(i\). Put every same-group matrix entry into a matrix \(L\), and set the remaining entries of \(L\) to zero. Packets with equal label symbols at that coordinate have only same-group entries.

Consider a packet with differing labels at coordinate \(i\). Its two off-group directions are indexed by pairs of slots with the same bit \(i\), one direction for each bit value. Restore the dummy positions on each axis temporarily. In a direction, remove that fixed \(i\)th bit from both coordinates. It cancels in \(\bar y-\bar x\) since the field has characteristic two. Each direction therefore uses the same full matrix \(K H\), with \(K=C(T)/C'(0)\) and
\[
 H_{xy}=\frac1{T+x+y},
 \qquad
 \mathcal V=\{x\in S_0 : [\tau^i]x=0\},\qquad x,y\in\mathcal V.
\]
Since \(v_\tau(T)=i\), every denominator has valuation at most \(i\); the digits of \(x,y\) at \(i\) are both zero. Write the elements of \(\mathcal V\) as \(\eta_b\) for \(0\le b<B/2\), inserting a zero bit at position \(i\) in the binary representation of \(b\). The lower \(i\) bits run fastest. Let \(q_b=\lfloor b/2^i\rfloor\).

Perform exact symmetric elimination on \(H\) in the scalar Laurent field, using pivots in this order. After the first \(b\) pivots the residual matrix on the remaining indices is
\[
 H^{(b)}_{xy}=\frac{G_b(x)G_b(y)}{T+x+y},
 \qquad
 G_b(x)=\prod_{j<b}\frac{x+\eta_j}{T+x+\eta_j}. \tag{24}
\]
For \(b=0\) the formula defines \(H\). If \(u=\eta_b\), the pivot is \(P_b=G_b(u)^2/T\ne0\). Updating the residual entry by subtracting \(H^{(b)}_{xu}H^{(b)}_{uy}/P_b\) multiplies \(1/(T+x+y)\) by
\[
 \frac{(x+u)(y+u)}{(T+x+u)(T+y+u)}.
\]
Indeed \((T+x+u)(T+y+u)-T(T+x+y)=(x+u)(y+u)\) in characteristic two. This proves (24). Define \(R_b(x)=H^{(b)}_{xu}/P_b\) for remaining \(x\) and zero on earlier indices. Removing one pivot subtracts \(P_b R_b(x)R_b(y)\), which makes the entire removed row and column zero. Iterating gives \(H_{xy}=\sum_b P_bR_b(x)R_b(y)\).

We claim each \(R_b\) is integral. Fix a remaining index \(x\). A previous \(\eta_j\) with different lower \(i\) bits has \(v_\tau(x+\eta_j)<i\), so its numerator and denominator in \(G_b(x)\) have equal valuations. For prior positions with the same lower bits, the number \(q\) is \(q_b\) or \(q_b+1\), and their high indices are the consecutive integers \(0,\ldots,q-1\). Write \(k\ge q\) for the high index of \(x\). The product of these \(q\) factors in \(G_b(x)\) has valuation
\[
 q+\sum_{h=0}^{q-1}v_2(k-h)
 =q+v_2(q!)+v_2\binom{k}{q}
 \ge q_b+v_2(q_b!).
\]
Here an individual numerator has valuation \(i+1+v_2(k-h)\) because its least differing binary digit encodes the first nonzero power of \(\tau\); the denominator has valuation \(i\). For the pivot \(u=\eta_b\), \(q=k=q_b\), so equality holds in this lower bound. Consequently
\[
 v_\tau(R_b(x))=i-v_\tau(T+x+u)+v_\tau(G_b(x))-v_\tau(G_b(u))\ge0.
\]
Furthermore \(v_\tau(KP_b)\ge a-i+2q_b+2v_2(q_b!)\ge 1+2q_b+2v_2(q_b!)\). This also holds if \(K=0\) by omitting all modes of the zero block. Eliminating \(H\) before multiplying by \(K\) ensures the pivot divisions are defined.

Restrict the rank-one factors back to the real positions. Put their \(KP_b R_b(x)\) on the target rows in a column of \(U\), and \(R_b(y)\) on the source columns in a row of \(V\). Thus \(W=L+UV\) at working precision. A mode of index \(j=q_b\) has weight \(w_j=1+2j+2v_2(j!)\), since its column of \(U\) is divisible by \(\tau^{w_j}\). Omit modes with \(w_j\ge p_t\). For each \(j\) there are \(2^i\) modes per direction before restricting to real positions, so at most \(2^{i+1}\) per packet. All the scalar products, divisions and mode lists have polynomial size and cost in the parameters: they have polynomially many factors with polynomial degrees and valuations, and inverses are evaluated after removing the specified powers of \(\tau\). Additional working precision needed for scalar division is polynomial in \(s\).

A mode belongs to the unordered link formed by its source and target groups. For each link \(\{g,h\}\), the padded ordered classes whose symbols in coordinate \(i\) are \((g,h)\) or \((h,g)\) contain exactly \(2D_0J_{\rm pad}/r^2\) slots. Every packet formed from those classes lies entirely in that link. Thus each link has \(2D_0J_{\rm pad}/(r^2B)\) packets, with at most \(2^{i+1}\) modes of any given index \(j\) each. Therefore it has at most \((4+o(1))M/(r^2D)\) variables at any given index \(j\). A monomial of total weight at least \(p_t\) vanishes modulo \(\tau^{p_t}\), since every selected mode has a column divisible by \(\tau\) to its weight.

Use each mode at most once in expanding a packet determinant. For equal-sized \(Y_P,X_P\), the determinant identity over a ring of characteristic two is
\[
 \det W[Y_P,X_P]
 =\det\begin{pmatrix}L[Y_P,X_P]&U[Y_P,*]\\ V[*,X_P]&I\end{pmatrix}
 =\sum_{S_P}\det\begin{pmatrix}L[Y_P,X_P]&U[Y_P,S_P]\\ V[S_P,X_P]&0\end{pmatrix}.
\]
For the first equality subtract the lower block rows with coefficients \(U\) from the upper rows. The upper left becomes \(L-UV=L+UV\) and the upper right zero. The second uses column multilinearity in the mode columns, separating each into the top part and its identity entry. Expansion along the chosen identity columns eliminates the mode rows of the same indices. All permutation signs are 1 in characteristic two. Column divisibility bounds the surviving subsets by total mode weight below \(p_t\) over all packets.

For fixed chosen modes, reorder each packet's rows and columns by their groups. The \(L\) entries stay within one group. A \(V\) row stays in its source group and a \(U\) column in its target group. Thus the augmented matrix has a diagonal block for each group, with the original selected real rows and added sourced mode rows on one side, and original selected real columns and targeted mode columns on the other. Its determinant is the product of the block determinants if every block is square, or zero otherwise, since no permutation can match every row to a column in its own group otherwise. The same product convention gives zero for unequal original row and column totals: equality of all block sizes would force equality of these totals. This establishes the correct zero contribution without a cross-group test.

For any specified mode subsets on one group's incident links, the child graph keeps each existing vertex in that group with all its real incident ports and creation-precision entry routine. Discard the old edges. In the new bipartition put every retained old vertex on one side and one new vertex per relevant packet on the other. For each original port in this group, place a bit edge between its retained vertex and its packet vertex. Its entry is the group's block determinant for the selected local bits and prescribed modes. Use zero for rectangular blocks. If the number of sourced modes exceeds the selected original columns, or the number of targeted modes exceeds the selected original rows, the block determinant is zero by its lower-right zero rectangle. Otherwise the block has size at most \(2B\); evaluate it directly by the permutation formula in time \(\exp(O(B\log B))\) times a polynomial in \(s,\ell\), and in polynomial storage in \(s,\ell\). Isolated scalar packet tensors implement blocks with no original ports. The real ports are exactly the same as in the prior grouping, so old degrees are preserved and every new packet vertex has degree at most \(2B\). Every child edge has such a packet endpoint, so all child pair multiplicities are at most \(2B\). Each child has at most \(2D_0J_{\rm pad}/r=(1+o(1))\,2M/r\) edges and at most \((1001/1000)(2/r)M\) for the certified padding bound.

For a fixed global mode subset, the sum over real bits in (19) therefore splits exactly into the product of the \(r\) child contractions, by the packet block formula and the old tensors remaining within their groups. Summing these products over mode subsets of total weight below \(p_t\) gives the local value.

Put \(p'=p_t\). Enumerate an exact total weight \(w_e\) for each of the \(\binom r2\le66\) links \(e\), with sum below \(p'\). There are at most \((p'+1)^{66}\) vectors. For each link, list its mode subsets of exactly \(w_e\) in a fixed order, by considering inclusion bits one at a time, pruning branches where the weight exceeds \(w_e\), and filtering by equality at completion. Skip the weight vector if any list is empty. The number of visited states for a list is at most a polynomial factor times the count of subsets of weight at most \(w_e\), since unfinished subsets can choose no further modes. An index for a list element has polynomial bit length in \(s\), since the list is a subset of all binary choices over polynomially many modes.

For each group \(g\), tabulate its child graph contraction at precision \(p'\) for all choices of subsets on its incident links, iterating the dense Cartesian product of their lists in a specified lexicographic order. These are scalar entries in \(O_{p'}\). A child uses only those incident indices in its packet determinants. The combined boundary choices of a fixed child have total weight at most \(p'\), and there are \(r-1\le11\) incident links. The per-index mode count charged for table generation, including the initial link lists, is therefore at most \((Q_{\rm tab}+o(1))M/D\) with \(Q_{\rm tab}(r)=4(r-1)/r^2\). Bookkeeping and emitting one entry cost a polynomial factor in \(s,\ell\) beyond the child contraction itself. To iterate Cartesian products, give each input list its own sequential stream, one of at most 66 such roles. Rewinding inner loops and moving through initial entries cost at most a polynomial factor per emitted cell because no list is empty.

Choose a rooted binary tree of the \(r\) groups. Each node corresponds to the set of its descendant groups. Its table sums all links internal to that set and retains its boundary indices. For sibling sets \(A_0,B_0\), let \(C_0\) be all groups outside their union. Let \(X_0\) consist of links between \(A_0\) and \(B_0\), \(Y_0\) links from \(A_0\) to \(C_0\), and \(Z_0\) links from \(B_0\) to \(C_0\). Each index \(x,y,z\) is a tuple of choices from the stored lists for that link set, with the singleton empty tuple for an empty set. Combine the tables by \(U[y,z]=\sum_x A[x,y]B[x,z]\). This sums exactly the newly internal links. Induction on the binary tree proves that its root gives the total scalar. Sum those scalars over exact weight vectors. This reproduces the determinant-mode sum, since every subset of total weight below \(p'\) occurs once and higher-weight subsets are zero at this precision.

At a merge with set sizes \(x_0,y_0,z_0\), the three axes use \(a_X=x_0y_0\), \(a_Y=x_0z_0\), \(a_Z=y_0z_0\) links. Let \(N_X,N_Y,N_Z\) be the products of their domain sizes. The merge is a rectangular matrix product over the commutative ring \(O_{p'}\). We use two established exact tensor-rank upper bounds, stated here with slack. Over the algebraic closure of \(\mathbb F_2\), the square exponent is below \(2.373\), by Alman, Duan, Vassilevska Williams, Xu, Xu and Zhou, [More Asymmetry Yields Faster Matrix Multiplication](https://arxiv.org/abs/2404.16349v2), fourth-power bound \(2.371339\). The thin rectangular exponent for shape \((1,3/10,1)\) is at most \(2\), by the bound on the dual exponent from Vassilevska Williams, Xu, Xu and Zhou, [New Bounds for Matrix Multiplication: from Alpha to Omega](https://arxiv.org/abs/2307.07970v2), Table 1 and Section 3.4. Section 3.1 permits the coefficient field used here. Both are bounds in the exact matrix tensor-rank exponent model over a field, rather than merely bounds for an algorithm on a finite set of numerical inputs.

Consequently for some fixed \(b=2^{10k_0}\), \(k_0\ge1\), there are exact trilinear decompositions with ranks below \(b^{2.373}\) for shape \((b,b,b)\), and below \(b^{2.001}\) for shape \((b,b,b^{3/10})\). Indeed let the base be \(2^{10}\); the asymptotic rank is the limit of the \(j\)th roots of the exact ranks of its tensor powers. The strict bounds imply both finite inequalities for sufficiently large common \(k_0\). Each finite list of coefficients is contained in a finite extension \(E\) of \(\mathbb F_2\). A single fixed program can find the two identities by deterministic exhaustive search, dovetailing \(k_0\), the extension degree and all trilinear rank decompositions up to the indicated integer bounds. Test by exact comparison of every coefficient of the tensor. This terminates by the stated theorems after one fixed finite amount of work independent of \(n\). The rank limits are tested by raising both sides to integer powers. No external data depending on the length enter the algorithm.

Coefficientwise identities over \(E\) hold after extending scalars from \(O_{p'}\) to \(O_{p'}\otimes_{\mathbb F_2}E\). Arithmetic there uses a fixed-size coefficient basis of \(E\) over \(\mathbb F_2\); every ring computation has at most a constant overhead in the number of base-ring operations. Feed entries in the constant coordinate. The output product belongs to the original ring by the identities and can be read in the coordinate of 1. Permuting the three dimensions corresponds to relabeling the three sets of tensor variables, so it preserves decompositions and ranks, including when a padded dimension is an output axis.

Order the logs of the three cardinalities as \(e_L\ge e_M\ge e_S\). Take \(j\) the least nonnegative integer with \(b^j\ge N_M\). Pad the middle axis to \(b^j\), and tile the largest axis into blocks of that side, padding its last block. For the shortest axis pick the least integer \(t\in[0,j]\) with \(b^{(3j+7t)/10}\ge N_S\). The shape with two sides \(b^j\) and short side \(b^{(3j+7t)/10}\) is the product of \(t\) square levels and \(j-t\) thin levels of the fixed base schedules. This costs at most a polynomial factor in \(s,\ell\) times the product of the chosen ranks. In detail, at any level the two long remaining axes have common size \(b^{j-h}\), where \(h\) levels are already processed. All input and output arrays have at most \(b^{2(j-h)}\) entries. For each rank term, form its two block arrays entrywise by sweeping the fixed number of aligned block streams and applying that term’s linear forms. Stage them into the recursive multiplication, then sweep the returned array and the old output blocks to add this term with its fixed output coefficients. All these combinations and copies are sequential scans. Each rank is at least \(b^2\), since the flattening of a matrix multiplication tensor on any part has rank equal to the product of its two incident dimensions, and the largest such product is \(b^2\). Thus summing record movements across all levels is at most a factor \(O(j+1)\) times the product of ranks, with constants depending only on the fixed programs. Frame markers, described below, prevent access to suspended data. The bit lengths of every index and counter, including \(\log N_i\) and \(j\), are polynomial in \(s\).

Sort input streams \(A,B\) into the two needed axis-block orders using quotient and remainder of their indices. At most the longest axis is tiled, so for each tile the reading, writing, rewinding and accumulation costs are bounded by a fixed constant times the product of its two largest padded dimensions. If the long axis is the summation index, keep the single output block and accumulate across those tiles. Otherwise stream the successive output blocks, rewinding the shared input table between tiles. Use ordinary sequential merge sort, merging adjacent sorted runs with a fixed number of streams and doubling the run lengths each pass. It needs \(O(K\log(K+2))\) record moves for \(K\) records. Costs of those scans fit the product-rank charge, since it bounds every input and output tile size and \(\log K\) is polynomial in \(s\). This also covers calling the rank schedules for arbitrarily permuted axes and converting output to the next merge order.

Writing \(d_0=2.001\), \(w_0=2.373\), the base-two or natural-log arithmetic charge, in the same base as \(e_L,e_M,e_S\), is bounded up to polynomial accounting by one of
\[
 e_L+(d_0-1)e_M,\qquad
 e_L+\left(d_0-1-\tfrac3{10}c\right)e_M+c e_S,
 \qquad c=\frac{w_0-d_0}{7/10}.
\]
The first is the thin case \(t=0\). In the mixed case, the sum of log ranks per block is at most \(d_0 j\log b+(w_0-d_0)t\log b\). Substitute \(j\log b=e_M+O(1)\) and \(t\log b=(e_S-(3/10)e_M)/(7/10)+O(1)\), using the least-integer rounding. Tiling adds \(e_L-e_M+O(1)\). The additive constants depend only on \(b\).

For the exponent analysis put \(Z_\ast=\sum_{j\ge1}j^{-2}\). With \(Q M/D\) modes at each index, the count of subsets of weight at most \(\mathcal W\) has log at most
\[
 \theta\mathcal W+ Q(M/D)\sum_{j\ge0}\ln(1+e^{-\theta w_j}).
\]
The factor \(e^{\theta\mathcal W}\) and the independent included/excluded choices prove this inequality. As \(\theta\to0\), the sum is at most \((1+o(1))Z_\ast/(8\theta)\). Indeed \(w_j=1+2j+2v_2(j!)\) and \(v_2(j!)=j-s_2(j)\) from the sum of floors in binary. For any fixed \(\varepsilon>0\), beyond a finite head \(w_j\ge(4-\varepsilon)(j+1)\). The positive decreasing function \(x\mapsto\ln(1+e^{-x})\) has integral \(Z_\ast/2\), by subtracting the integrals of the positive negative-log series at \(x\) and \(2x\) term by term. Its integral divided by the step size \((4-\varepsilon)\theta\) bounds the tail. The finite head is \(O_\varepsilon(1)\). Taking the limsup and then \(\varepsilon\to0\) gives the stated upper bound.

In table generation use \(\mathcal W=p'\), \(Q=Q_{\rm tab}+o(1)\). The optimizing \(\theta\) is of order \(\sqrt u/D\), tending uniformly to zero since \(D\ge2^v\), \(p'=(3/4+o(1))MD/u\), and \(v\ge\Lambda^{1/4}\). This gives log branching charge \((\sqrt{3Q_{\rm tab}Z_\ast/8}+o(1))M/\sqrt u\).

At one exact weight vector, write its individual link weights as \(w_e\), with \(\sum_e w_e<p'\). For each link the same subset estimate, with \(Q=4/r^2\), bounds its log domain size by
\[
 2\sqrt{(M/D)Z_\ast/8}\,(2/r)\sqrt{w_e}+o(M/\sqrt u).
\]
This estimate is uniform: above any fixed fraction \(\varepsilon p'\) the optimizer tends uniformly to zero, and below that fraction the bound at \(\varepsilon p'\) has size \(O(\sqrt\varepsilon M/\sqrt u)\). Take the normalized upper limit and then \(\varepsilon\to0\). Each axis domain is a product, so its log is the sum of the logs of its link domains. This use of individual link weights remains valid across all merges. Empty axes have log size zero.

For a given tree and one of its merges, form coefficient vectors \(v\) indexed by the \(\binom r2\) links. On its three disjoint axes assign the coefficients of any permutation of \((1,1.001,0)\) or \((1,5891/7000,93/175)\), scaled by \(2/r\). A link outside the three axes has coefficient zero. For the thin and mixed work bounds derived above, the coefficient of the middle log is respectively \(d_0-1=1.001\) or \(d_0-1-(3/10)c=5891/7000\) with \(c=93/175\). Considering all permutations accounts for any order of the axis logarithms and whether the thin case applies. The merge work is bounded in natural-log scale by
\[
 2\sqrt{(M/D)Z_\ast/8}\max_v\sum_e v_e\sqrt{w_e}+o(M/\sqrt u).
\]
The vectors for a tree include all its merges.

Choose among three trees as follows. Use the default order of labels \(0,\ldots,r-1\) and two more orders defined below. For each order divide it into three consecutive equal parts. Within a part, split any ordered list of size \(m>1\) at position \(\lceil m/2\rceil\), using the first \(\lceil m/2\rceil\) groups as the first child, and recurse. Merge the first two parts, then merge their union with the third. To choose the tree for the current exact weight vector, compute for each tree the maximum of \(\sum_e v_e\lceil\sqrt{w_e}\rceil\) over its coefficient vectors, and choose a tree with smallest such maximum. Integer square roots and rational comparisons suffice. The ceilings change the objective by a bounded constant since \(r\) is fixed. The resulting log slack \(O(\sqrt{M/D})\) is \(o(M/\sqrt u)\) since \(u/(MD)\to0\).

For any nonnegative vector \(z\) with \(\sum z_e^2\le1\), the minimum over the three trees of \(\max_v v\cdot z\) is at most the average over the trees. Choose a maximizing vector for each tree. Cauchy–Schwarz bounds the average by \(\|(v_1+v_2+v_3)/3\|_2\). We bound the latter uniformly by \(\sqrt{Q_{\rm loc}(r)}\) by the finite calculation below. Apply this with \(z_e=\sqrt{w_e/p'}\). Substitute \(p'=(3/4+o(1))MD/u\) to get log local charge \((\sqrt{3Q_{\rm loc}(r)Z_\ast/8}+o(1))M/\sqrt u\). This also covers table and link bookkeeping, since \(Q_{\rm loc}\) exceeds \(Q_{\rm tab}(r)\) for both group counts. The log branching charge remains \((\sqrt{3Q_{\rm tab}(r)Z_\ast/8}+o(1))M/\sqrt u\). The number of weight vectors, interpolation points and merges is polynomial. Each packet routine uses only its own tensor data, so it does not call older entry routines.

For the finite calculation, the two extra label orders are the inverses of the following permutations, with each displayed tuple listing images of labels from zero upward:
\[
\begin{array}{c|l}
6 &(1,4,0,2,3,5),\quad (1,2,5,0,3,4)\\
12 &(8,6,3,5,0,10,11,7,1,2,4,9),\quad (10,2,7,9,0,11,4,5,6,8,3,1).
\end{array}
\]
Here is reproducible pseudocode for the integer calculation. In \(\mathrm{merges}(P)\), produce the two disjoint child lists \(A,B\) at each binary node of the tree for order \(P\) above. The ordering of these nodes is immaterial. For every node, \(C\) is the complement of \(A\cup B\) within the \(r\) groups. All integers can be manipulated exactly.

```text
edges = [(i,j) for 0 <= i < j < r]
types = all permutations of (7000,7007,0) and of (7000,5891,3720)
for each of the three orders P:
    vectors[P] = empty set
    for A,B in merges(P):
        C = all groups minus A and B
        for h in types:
            v = integer zero vector indexed by edges
            for each unordered edge e:
                if e meets both A and B: v[e] = h[0]
                if e meets both A and C: v[e] = h[1]
                if e meets both B and C: v[e] = h[2]
            insert v into vectors[P]

best = 0
for a in the first set, b in the second set, c in the third set:
    best = max(best, sum((a[e]+b[e]+c[e])^2 for e in edges))
```

Each set has 53 vectors at \(r=6\), and 125 at \(r=12\). For \(r=6\) the maximum is \(2826059298\), and for \(r=12\) it is \(10795420150\). Multiplying by \(4/(3r\cdot7000)^2\) gives upper bounds strictly below \(Q_{\rm loc}(6)=.713\) and \(Q_{\rm loc}(12)=.681\), respectively. For instance, to compute the maximum in the last loop one may precompute the three arrays of pairwise inner products and the individual squared norms, then add the three norms and twice the three inner products. This calculation involves only the displayed constant group counts and permutations.

## 7. Total runtime and realization in TM2

At a leaf, sum the lifted product of all vertex entries over edge assignments and reduce modulo \(\tau^p\). At an active call, the block determinant identity computes all requested local polynomial values from smaller graphs. Interpolation and (21) recover the answer modulo \(\tau^p\). Induction on the number of edges proves exactness. The root precision is \(p_0=1\); its output has coefficients in \(R_\ell\), since those are the coefficients of all original terms. Checking whether its coefficient array is zero decides the selected modular prefix count.

For the application, \(s=n+2\). The Section 1 bit graphs have \(M\le(6+o(1))n\) and degrees \(O(\sqrt n(\log(n+2))^2)\le\lceil s^{5001/10000}\rceil\) eventually. The parallel-edge bound also holds eventually by the preceding edge inventory. Use trial division if a graph fails the explicit structural conditions or the root bound \(M\le7s\), which occurs for at most finitely many lengths. Each interpolation unit and slot table has size polynomial in \(s,\ell\) and the number of local substitutions per call is polynomial in \(s\). Tensor entry cost is bounded by \(\exp(O(s^{9/10}))\) times \(\operatorname{poly}(s,\ell)\), by \(B\le s^{.163}\) and the determinant permutation evaluation.

Count the children generated at each depth separately from local work there. Use \(Q_{\rm tab}(12)=11/36\) and \(Q_{\rm tab}(6)=5/9\). The root graph has at most \((6+o(1))n\) edges; the first two shrink factors are \(1/6+o(1)\), and later ones are \(1/3+o(1)\). Errors in shrink and taper are uniform and tend to zero. Normalize the natural-log charges by \(6\sqrt{3Z_\ast/8}\,n/\sqrt\Lambda\). The root local charge is \(\sqrt{.681/.0972}<2.647\). The first generation charge is \(\sqrt{(11/36)/.0972}<1.7731\), and the depth-one local charge is \(\sqrt{.681/.0248}/6<.8734\). At a tail depth the depth-one generation charge is \(\sqrt{(11/36)/.0248}/6<.5851\), and the remaining terms contribute at most
\[
 \frac{1}{36\sqrt{.0251}}
       \max\left(\frac{\sqrt{5/9}}{1-\rho},\sqrt{.713}\right)+o(1)<.2892+o(1),
 \qquad \rho=\tfrac13\sqrt{27/10}<.548 .
\]
Indeed the tail sums a geometric sequence of generation charges before the final local charge, giving a convex combination of the infinite generation sum and the first local charge. The uniform errors perturb the geometric ratio by \(o(1)\), and it stays below one. At a leaf the charge is lower-order. All numerical inequalities follow by squaring the displayed positive rational bounds, including using \(.548\) for \(\rho\). The normalized log at each depth is below \(2.648+o(1)\). We have multiplied only the child-generation factors at earlier depths, then charged local work once per actual call at the final depth.

Summing the first 200 terms of \(Z_\ast\) plus a tail bound \(1/200\) gives \(Z_\ast<1.645\); integrating the first six terms of \(2/(1-x^2)\) to \(x=1/3\) gives \(\ln2>.69314\). The squared leading base-two coefficient is bounded by
\[
 6^2(3/8)\cdot1.645\cdot2.648^2/.69314^2 <18.01^2.
\]
The \(O(\log\Lambda)\) depths and polynomial factors add \(O(\Lambda\log(\Lambda+2))\) to the log. Leaf work adds \(H=O(n/\Lambda^{11/20})=o(n/\sqrt\Lambda)\); entry routine cost adds \(O(s^{9/10}+\log\ell)=o(n/\sqrt\Lambda)\). Prime tests, coefficient arithmetic and all modular passes add at most \(O(n/\log(n+2))\) to the log. Prefix decisions and length slices account for a polynomial factor.

The table algorithm can use exponentially many records, so we charge actual sequential movements. Give each streaming role two finite-alphabet stacks, whose tops are the symbols immediately left and right of its logical cursor. A sequential step transfers one symbol between the stacks. The number of roles is fixed: 66 domain lists, a fixed number of group tables, merge, block and scalar scratch streams, and graph control records. Structural graph information and scalar arithmetic buffers have polynomial size in \(s,\ell\). Ring elements are records of that bit size, with lengths and delimiters.

A nested call pushes a frame marker onto both stacks for each participating role. The child operates only above the markers and starts with empty cursors. At return it pops its own data and markers, restoring the suspended parent's exact cursors. Thus entering a nested call while a cursor points into a large table does not scan the remaining table. To pass data, use a fixed number of staging stacks: push a staging marker and copy the input records there before hiding the parent frame, then consume them into the new frame. Before leaving each child, stage the output similarly, restore the parent cursors and use the staged records. Staging stacks themselves support nested markers. The frame metadata includes the current algorithm instruction, integer loop counters and return state, all with polynomially many bits. The amount erased from a frame is at most the amount written while it was active. No array indexed by an arbitrary long address is accessed by a scan outside its prescribed stream.

Recursive graph inputs and outputs have polynomial bit size in \(s,\ell\). For the fixed rank programs, stage each linear combination and its returned block through the same frame mechanism. The number of streams involved is fixed once the block size and coefficient algorithms are chosen. Each node performs scans of its own input and output extents without accessing suspended graph tables. The sorting and table arithmetic accounts for all records locally moved across its sequential streams and address comparisons. Suspended parent streams never have to be accessed within the child's frame. Clearing all stacks costs linear time in the occupied symbols, at most the already charged bit cost of writes. Every scalar operation or metadata access incurs at most a polynomial factor in \(s,\ell\) per produced record. With \(\Lambda\ge L(n)\) the strict leading bound plus the lower-order terms is eventually below \(18.01n/\sqrt{L(n)}\); enlarge the universal leading multiplier for finite exceptional input lengths.

For the exact Mathlib model, simulate each work tape using two stacks over its finite alphabet. One stack has the symbols left of its head, nearest first. The other has the current and rightward symbols, also nearest first. Missing symbols are blanks. A tape transition reads the top symbols, writes the new top, and transfers one symbol between the stacks for each head motion. Every such transition uses a bounded finite sequence of Mathlib TM2 push, pop, peek, load, branch and goto instructions, with finite internal state holding the temporary symbols and control. The stack representation and the simulated tape configuration agree inductively. The start and output stacks use the Boolean alphabet and identity alphabet equivalences. Read the initial encodeNat bits by popping, preserving their least-significant-first order; $0$ is encoded by the empty list. Return 2 and 1 on the special inputs. For the ordinary output compute the canonical binary representation and push its bits most-significant first so the stack list is least-significant first without leading zero padding. Clear every other stack and reset the internal state to its initial value before halt, producing exactly Mathlib's haltList. Each simulated work-tape transition uses a constant number of stack-machine steps, and final cleanup uses the linear clearing procedure described above. The numeric estimate above absorbs these costs. The same finite program serves all input lengths. Its time function can be the maximum actual steps over canonical inputs of that length, or zero for a length with no such inputs. This yields the stated fixed-coefficient TM2ComputableInTime bound for Nat.minFac.

## 8. Strict comparison with the accepted level-3 bound

The accepted result 24fc4739-7b64-40d2-869f-b251f6e412b5 has exact bound $2^{O(n/L(n)^\gamma)}$ where $\gamma=\gamma_3=\log_2(12/11)/2$. The exponent coefficient in that class is arbitrary. Since $1<12/11<2$, $0<\gamma_3<1/2$. Hence $n/\sqrt{L(n)}=o(n/L(n)^{\gamma_3})$, and the new class is contained in the level-3 class. Take $g(n)=2^{n/L(n)^{\gamma_3}}$, which belongs to that earlier class. For each $f$ in the new class, some constant $A>0$ satisfies $f(n)/g(n)\le A2^{18.01n/\sqrt{L(n)}-n/L(n)^{\gamma_3}}$ for all large $n$. The exponent is eventually at most $-n/(2L(n)^{\gamma_3})$, which tends to minus infinity. Thus this one witness has a strict gap from every function in the new class.
