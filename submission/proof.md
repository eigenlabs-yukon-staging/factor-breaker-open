# Deterministic factoring with nonuniform packed groups

Let $L(n)=\log_2(n+2)$, with $n$ the input length under Computability.encodeNat. We show that a single deterministic finite-alphabet Mathlib TM2 computes Nat.minFac on every natural input in time $O(2^{26.9 n/\sqrt{L(n)}})$. The encodings are both Computability.encodeNat. Here the exponent coefficient is the fixed integer $26.9$, and the leading multiplicative constant is unrestricted. All logs have base 2 except the natural logarithm $\ln$.

Joseph M. Shunia's *An Improved Subexponential Bound for Deterministic Integer Factorization* (Hexagon 2610.00711v1) gives the square-root-log rate with an unspecified exponent coefficient by combining the Fourier multiplication reduction with the contraction algorithm of Appendix D of OpenAI's *The Exponential Time Hypothesis is False* (25 October 2026 revision). We provide a proof specialized to exact smallest-factor computation on TM2. The contraction algorithm and its nonstandard estimates are proved here for the specific coefficient rings needed in the application.

An exterior-power deformation with a precision obstruction is discussed in [A majority-state precision witness for the exterior Cauchy lift](https://github.com/1337isnot1337/integer-factoring/blob/1b331929bb774ae8dcb8f50cdd10a3243b7c649f/research/exterior-majority-precision-witness.md). Here the characteristic-two deformation, the modular weighted prefix queries, and the Cauchy minor-degree bound yield a fixed leading coefficient.

The note [Exact two-adic channels for Cauchy blocks](https://github.com/1337isnot1337/integer-factoring/blob/1b331929bb774ae8dcb8f50cdd10a3243b7c649f/research/cauchy-two-adic-smith.md) gives the four-slope Smith profile for a complete arithmetic tile. The proof below derives the symmetric factors for the entire off-group block over the binary polynomial coordinate ring.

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

Put \(\lambda_0=\lfloor L(n)\rfloor\) and choose the least power of 2, \(J\ge4\), with \(J^2\lambda_0^2\ge n\). Write \(J=A_1A_2\) with near-equal powers of two and \(A_1\ge A_2\). Let \(b=\lceil(n+1)/(J-1)\rceil\), \(B=2^b\). The operand digit arrays have lengths at most \(\lceil i/b\rceil,\lceil j/b\rceil\), whose sum is at most \(\lceil(i+j)/b\rceil+1\le J\). Pad each to \(J\). Let \(m\) be the least positive multiple of \(J/2\) not less than \(2b+\log_2 J+1\). Work modulo \(2^m+1\) with \(\omega=2^{2m/J}\). Then \(\omega^{J/2}=-1\), \(\omega^J=1\), and \(2\) is a unit. If \(0<k<J\) has \(v_2(k)=v\), shifting the sum of \(\omega^{kj}\) over \(j\bmod J\) by \(J/2^{v+1}\) multiplies it by \(-1\), so the sum vanishes. The same applies with \(\omega^{-1}\). This proves that the inverse transform using \(\omega^{-1}\) and multiplication by \(J^{-1}\) undoes the forward transform, and sends the coordinatewise product of forward transforms to cyclic convolution. Ordinary convolution already fits in \(J\) coefficients by the operand digit bound. Each coefficient is at most \(J(B-1)^2<2^m\), so the canonical residue determines it.

Write the original digit index $j=r+A_1s$ and the transformed index $k=u+A_2v$, where $r,v\in[0,A_1)$ and $u,s\in[0,A_2)$. We have
$$
 \omega^{jk}=\omega^{ru}\omega^{A_1su}\omega^{A_2rv}.
$$
First, the $A_1$ input gates of each operand each compute, for every $u$, the sum in $s$ for their fixed $r$, multiplied by $\omega^{ru}$. Send each resulting value from that gate to middle gate $u$. The middle gate takes one value from every $r$ for each operand. For each $v$ it forms both full transforms at $u+A_2v$ using the last factor $\omega^{A_2rv}$ and multiplies their results. These intermediates stay local. The same middle gate performs the first stage of the inverse transform, with the roles of $A_1,A_2$ exchanged, and input index $k=u+A_2v$. Thus its sums now vary $v$ holding $u$ fixed, so all its inputs are available without wires. It sends one result to each of the $A_1$ final inverse gates, with the appropriate inverse twiddle. Each final inverse gate completes the sums in \(u\) and applies \(J^{-1}\). There are exactly \(2J\) residue fields between first and middle stages and \(J\) fields from middle to final inverse. Require every field to use the canonical \(m+1\)-bit residue. All inverse operations use \(\omega^{-1}\).

At the first gates verify digit restrictions by undoing the twiddle and inverting the transform on the \(A_2\) local digits via root \(\omega^{A_1}\), whose half-length power is \(-1\) when \(A_2\ge2\). The same orthogonality proves that this inverse recovers the unique digit tuple; for \(A_2=1\) the transform is the identity. Enforce the bound \(0\le d<B\) at every digit, the exact operand lengths including the leading bit and zeroes above it, and the required prefix. For the first operand a passing gate returns \(Z^{v\bmod\ell}\), where \(v\) is the integer sum of its digits with the corresponding base powers. Other passing gates return 1. No independent digit wires are needed.

Let \(F_0\) be the largest power of two at most \(\lfloor L(n)\rfloor\), capped at \(A_1\). Compute it using the corresponding bit lengths. This power of two divides \(A_1\). Merge \(F_0\) neighboring final gates at a time, ordering them by the residue class \(r\) in digit indices \(r+A_1s\). Each resulting gate computes all coefficients in its union of intervals of length \(F_0\) using the same inverse formulas. Within each interval, propagate the supplied incoming carry using quotient and remainder on dividing \(c_j+\mathrm{coeff}_j\) by \(B\), require every remainder to equal digit \(j\) of \(N\), and compare the final carry with the boundary field. Hardwire \(c_0=c_J=0\). Because \(B+(B-1)^2<B^2\), the carry bound \(c_j<JB\) holds by induction, so \(b+\log_2 J\) bits suffice per boundary field. Summing the carry equations weighted by \(B^j\) telescopes to \(xy=N\). For fixed operands, transform fields and then carries in increasing digit order are unique. Conversely a satisfying edge assignment decodes uniquely to the operands via the inverse first stages and must satisfy the product and slice constraints.

Put first and final gates on one side and middle gates on the other. Subdivide each carry bit with one equality vertex on the other side. For sufficiently large \(n\), \(F_0<A_1\) and consecutive intervals belong to different final gates. For any exceptional length use trial division if \(F_0\ge A_1\). The sliced construction therefore uses
\[
3J(m+1)+2(J/F_0-1)(b+\log_2 J)\le 6n+o(n)
\]
bit edges: \(J=\Theta(\sqrt n/\log(n+2))\), \(Jb\le n+O(n/J+J)\), \(Jm\le 2Jb+J(\log_2 J+1)+J^2/2\), and \(F_0\to\infty\). Its degrees are at most \(O(F_0(A_1+A_2)(m+b+\log_2 J))=O(n^{3/4}(\log(n+2))^{3/2})\). Between a first gate and a middle gate there is only one transform field, and between a middle gate and a merged final gate there are at most \(F_0\) of them. A carry equality vertex has degree two. Thus parallel-edge multiplicity is at most \(O(F_0(m+1)+2)=O(\sqrt n(\log(n+2))^2)\). Graph construction and predicate computations have polynomial bit cost in \(n,\ell\), with only the weighted entries depending on \(\ell\).

## 2. Contraction goal and choice of parameters

We contract a bipartite graph with at most \(Cs\) bit edges, maximum degree at most \(\Delta=\lceil s^{7501/10000}\rceil\), parallel-edge multiplicity at most \(W_{\max}=\lceil s^{5002/10000}\rceil\), and polynomially many vertices, for \(s=n+2\) in this application and a fixed \(C\). Use \(\Lambda=\lceil\log_2 s\rceil\) and \(e=4\Lambda\). As coefficient field inside the ring use \(\mathbb F_{2^e}\), constructed by enumerating degree-\(e\) monic binary polynomials and testing divisibility by every monic polynomial through degree \(\lfloor e/2\rfloor\). This costs polynomial time in \(s\). To see existence, the distinct roots of \(X^{2^e}-X\) form a field with \(2^e\) elements by closure under addition, multiplication and nonzero inversion. Elements generating a proper subfield have degree \(d\mid e\) with \(d\le e/2\) and satisfy \(X^{2^d}-X=0\). The sum of these root counts for \(1\le d\le e/2\) is below \(2^e\), so an element of degree \(e\) exists.

Let \(k=\mathbb F_{2^e}[Z]/(Z^\ell-1)\), with \(R_\ell\) embedded by extending the coefficient field. Let \(O=k[[\tau]]\) and \(O_p=O/(\tau^p)\). We calculate at finite precision using \(\tau\)-series and use \(k((\tau))\) for formal identities. Precision means the power of \(\tau\) through which coefficients are retained. All scalar divisions are by elements of the field \(\mathbb F_{2^e}((\tau))\) with explicit valuation. Remove the indicated power of \(\tau\) and use the inverse of the remaining unit, whose coefficients may be found successively by multiplication and choosing each coefficient to make the product 1. Interpolation in an auxiliary variable uses distinct field elements as nodes, whose pairwise differences are scalar units in every \(O_p\). Hence evaluation at \(D+1\) distinct such points recovers any polynomial of degree at most \(D\), by usual Lagrange polynomials, when \(D<2^e\). All these arithmetic operations on records of precision polynomial in \(s\) have bit cost polynomial in \(s,\ell\), using coefficient arrays in the field basis and variables \(Z,\tau\). The parameter \(\ell\) is bounded as above.

A contraction call receives a graph, tensor descriptions, and precision $p$. Each original or newly created tensor is tagged with its creation precision. To interpret its entry at a larger precision, evaluate it at creation precision, use its canonical polynomial representative of degree less than its creation precision, and then reduce if needed. For the deformation of a call, keep the same coordinate lifts as elements of $O$. Precisions will increase on every descent, so this rule is the canonical lift of the entry at the call's precision. It need not preserve operations, which is harmless: correctness of each call concerns the contraction of its specified entries.

Let \(H=\lceil s/\lfloor\Lambda^{11/20}\rfloor\rceil\) and \(v=\lceil\Lambda^{1/4}\rceil\), computed by comparing integer twentieth and fourth powers, respectively. For \(M\le H\), enumerate all assignments. At active depth \(d\), choose
\[
 r_0=12,\quad r_1=8,\quad r_d=5\ (d\ge2),\qquad
 \eta_0=.06855,\quad \eta_1=.01059,\quad
 \eta_d=.01249(100/179)^{d-2}\ (d\ge2).
\]
Let \(p_g\) denote the probability of symbol \(g=1,\ldots,r_d\) for this call. At depth zero take \(p_6=p_7=19/300\) and the other ten probabilities \(131/1500\). At later depths use \(p_g=1/r_d\). All are fixed positive rationals with sum 1. Write \(r=r_d\), \(u=u_d=\lfloor\eta_d\Lambda\rfloor\), \(a=a_d=\sum_{j\le d}(u_j+v)\), \(a_{-1}=0\), \(B=2^a\), and \(\kappa=r^a\). The labels are assigned anew at each contraction call. Put \(U=\sum_{g,h}\max(p_g,p_h)\), equal to \(312/25,8,5\) at the three types of depth.

The certified child shrink is \((65/64)(2\max_g p_g)\), which is \(13/32\) in the tail. Hence active depth is at most \((11/20)\log\Lambda/\log(32/13)+O(1)\). Since \((32/13)^{10}>(179/100)^{11}\), the unfloored \(u\) grows at least as \(\Lambda^{1/2+\epsilon}\) for some fixed \(\epsilon>0\), uniformly. Thus \(u\ge\Lambda^{1/2}\) eventually and the reserve \((d+1)v=o(\Lambda)\). The leading upper bounds for \(a/\Lambda\) are \(.06855\) at depth zero, \(.06855+.01059\) at depth one, and \(.06855+.01059+.01249/(1-100/179)\) in the tail. They give \(B\le s^{.108}\) eventually. For the three \(U\) use \(\log_2(312/25)<3.642\), \(\log_2 8=3\), and \(\log_2 5<2.322\). The strict inequalities follow by raising the rational bases to power 500 and comparing to \(2^{1821}\) and \(2^{1161}\), respectively. Multiplying by the three bounds for \(a/\Lambda\) gives values strictly below \(.2498\). Thus \(U^a\le s^{.2498}\) eventually, and \(\kappa\le U^a\) since \(\sum_{g,h}\max(p_g,p_h)\ge r\).

Both \(.7501+.2498\) and \(.5002+2(.2498)\) are below 1. Thus \(\Delta U^a\Lambda^2=o(M)\), \(W_{\max}\kappa^2\Lambda^4=o(M)\), and \(B\kappa^2=o(M)\) using \(M>H\). Test \(u\ge2\), \(2B\le\min(\Delta,W_{\max})\), and \(MB^2+1\le2^e\), together with the padding tests below. All tests are computable by integer/rational operations at polynomial cost. If a test fails directly sum the call. The uniform bounds and the enforced graph shrink imply that such failures affect a finite range of root sizes.

## 3. Packing the edges by vertex labels and slot numbers

Label vertices by \(\{1,\ldots,r\}^a\), with \(\kappa=r^a\) possible labels. Use the probability \(\pi_\alpha=\prod_{i=0}^{a-1}p_{\alpha_i}\) for a label \(\alpha\). We bound the load of every ordered pair of endpoint labels by choosing the two sides' labels in sequence.

We first give a weighted labeling lemma. For a finite set of items, consider \(L_0\ge1\) constraints. Each names a label from the \(\kappa\) labels and weights \(c_j\) on all items \(j\), with \(0\le c_j\le B_\ast\) integral and \(B_\ast\ge1\). Each constraint can have its own \(B_\ast\). We want to upper bound the sum \(X\) of weights of items assigned its named label. Under independent labels with probabilities \(\pi_\alpha\), its mean is \(\mu=\pi_\alpha\sum_j c_j\) for the named label \(\alpha\). For a rational \(0<\varepsilon\le1\), put \(\lambda=\lceil\log_2(L_0+2)\rceil\) and in this constraint set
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
where the last bound uses \(\ln z\ge\varepsilon/(8B_\ast)\) and the floor error at most 1. The whole initial potential is below 1. A conditional term is \(z^{-h_\ast}\) times the product of \(1+(z^{c_j}-1)\Pr(j\text{ gets the named label})\) over items, since the unassigned items are independent. The probabilities are \(0,1,\pi_\alpha\), and the expected factors are exact rationals. Enumerate each next label and choose one minimizing the potential, which by averaging does not increase. At the end \(X>h_\ast\) in any constraint would make its term exceed 1. All counts, weights and exponents in the application are polynomial in \(s\), and rational multiplication and comparison have polynomial bit costs, including the lengths of products across the polynomially many constraints.

First label the left vertices with \(\varepsilon=1/\Lambda\). For each symbol vector \(\alpha\), use the degree of every left vertex as its weight in a constraint on total incident edges \(M_\alpha\). Its maximum item weight is \(\Delta\). For each right vertex \(b\) use the pairwise parallel counts as weights, bounded by \(W_{\max}\), in a constraint on the edge count \(d_{b,\alpha}\) into left vertices labeled \(\alpha\). The lemma gives
\[
 M_\alpha\le(1+\varepsilon)M\pi_\alpha+O(\Delta\Lambda^2),\qquad
 d_{b,\alpha}\le(1+\varepsilon)\deg(b)\pi_\alpha+O(W_{\max}\Lambda^2).
\]
Next choose labels on the right, with each ordered pair \((\alpha,\beta)\) imposing a constraint on the item weights \(d_{b,\alpha}\) for named label \(\beta\). Their sum is \(M_\alpha\) and their maximum is \(O(\Delta\pi_\alpha+W_{\max}\Lambda^2)\). The resulting pair load satisfies
\[
 X_{\alpha\beta}\le (1+\varepsilon)^2 M\pi_\alpha\pi_\beta
 +O\bigl(\Delta\Lambda^2(\pi_\alpha+\pi_\beta)+W_{\max}\Lambda^4\bigr).
\]
The logs of constraint counts in both stages are \(O(\Lambda)\) and all constants can be uniform. The exact rational potential uses fixed products of rational symbol probabilities at \(a=O(\Lambda)\), so all its arithmetic again has polynomial bit cost.

Group the ordered pair classes by their coordinatewise unordered descriptors \(\sigma\). Within a descriptor the product \(\pi_\alpha\pi_\beta\) is identical across orientations. Pad all those classes to a common \(J_\sigma\), the maximum class size in the descriptor rounded up to a multiple of \(B\), with unused slots. For any orientation \(\pi_\alpha+\pi_\beta\le2R_\sigma\) with \(R_\sigma=\prod_i\max(p_{\alpha_i},p_{\beta_i})\). Therefore each padded class has its ideal load \(M\pi_\alpha\pi_\beta\) times \((1+\varepsilon)^2\) as an upper bound plus an error \(O(\Delta\Lambda^2 R_\sigma+W_{\max}\Lambda^4+B)\). There is one such bound per ordered class. Summing \(R_\sigma\) over them gives \(U^a\) by multiplying sums across coordinates. Thus the total error is \(o(M)\) and the number of padded slots is between \(M\) and \((1+o(1))M\).

In descriptor \(\sigma\) with \(a'\) differing coordinates there are \(2^{a'}\) orientations. Make each packet of \(B\) slots using \(2^{a-a'}\) from every orientation class. The number of slots in each orientation is a multiple of \(B\), so all padded slots are used. In a differing coordinate, the corresponding slot bit chooses whether the row or column uses the smaller symbol. In an equal coordinate the bit counts independent copies. Real edges have the same slot at both ends, and unused positions are dummies. The total numbers of original or padded ports on either side bearing a particular \(g\) in any one coordinate are each at most \((p_g+o(1))M\), by summing ideal class masses and the same \(o(M)\) total error bound. For distinct \(g,h\), the total number of padded slots with that unordered pair in the coordinate is at most \((2p_gp_h+o(1))M\), by the same reasoning. The bound for total padding \(PB\le(65/64)M\), where \(P\) is the number of packets, and either-side port bounds \((65/64)p_g M\) can be checked by counting the constructed lists. If a test fails use direct summation. The tests hold eventually and give the certified shrink bound. All table lengths and parameter constructions in packing are polynomial in \(s\).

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

For each \(t\), interpolate \(F(t+\alpha z)\) at \(\lfloor PB^2/4\rfloor+1\) distinct constants from \(\mathbb F_{2^e}\). Their pairwise differences are units even with the extra coefficient variable \(Z\). There are enough points for large \(s\) because \(PB\le(1+o(1))M\) and \(B\le s^{.108}\), so the degree bound is below \(s^4-1\). The next section computes each local value by recursion.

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

Every mode belongs to the unordered link \(\{g,h\}\) of its source and target groups. At coordinate \(i\) the number of packets bearing that link is at most \((2p_gp_h+o(1))M/B\) by the slot count in Section 3. Each packet has at most \(2^{i+1}\) modes of any given index \(j\), so the link has at most \((4p_gp_h+o(1))M/D\) such modes. A total subset weight at least \(p_t\) vanishes modulo \(\tau^{p_t}\), since each selected \(U\) column is divisible by \(\tau\) to its weight.

Use each mode at most once in expanding a packet determinant. For equal-sized \(Y_P,X_P\), the determinant identity over a ring of characteristic two is
\[
 \det W[Y_P,X_P]
 =\det\begin{pmatrix}L[Y_P,X_P]&U[Y_P,*]\\ V[*,X_P]&I\end{pmatrix}
 =\sum_{S_P}\det\begin{pmatrix}L[Y_P,X_P]&U[Y_P,S_P]\\ V[S_P,X_P]&0\end{pmatrix}.
\]
For the first equality subtract the lower block rows with coefficients \(U\) from the upper rows. The upper left becomes \(L-UV=L+UV\) and the upper right zero. The second uses column multilinearity in the mode columns, separating each into the top part and its identity entry. Expansion along the chosen identity columns eliminates the mode rows of the same indices. All permutation signs are 1 in characteristic two. Column divisibility bounds the surviving subsets by total mode weight below \(p_t\) over all packets.

For fixed chosen modes, reorder each packet's rows and columns by their groups. The \(L\) entries stay within one group. A \(V\) row stays in its source group and a \(U\) column in its target group. Thus the augmented matrix has a diagonal block for each group, with the original selected real rows and added sourced mode rows on one side, and original selected real columns and targeted mode columns on the other. Its determinant is the product of the block determinants if every block is square, or zero otherwise, since no permutation can match every row to a column in its own group otherwise. The same product convention gives zero for unequal original row and column totals: equality of all block sizes would force equality of these totals. This establishes the correct zero contribution without a cross-group test.

For any specified mode subsets on one group's incident links, the child graph keeps each existing vertex in that group with all its real incident ports and creation-precision entry routine. Place one new vertex per relevant packet on the opposite bipartite side, with a bit edge for each original port in this group. Its entry is the group's block determinant for the selected local bits and prescribed modes. Use zero for rectangular blocks. If the number of sourced modes exceeds the selected original columns, or the number of targeted modes exceeds the selected original rows, the block determinant is zero by its lower-right zero rectangle. Otherwise the block has size at most \(2B\); evaluate it directly by the permutation formula in time \(\exp(O(B\log B))\) times a polynomial in \(s,\ell\), and in polynomial storage in \(s,\ell\). Isolated scalar packet tensors implement blocks with no original ports. The real ports are exactly the same as in the prior grouping, so old degrees are preserved and every new packet vertex has degree at most \(2B\). Every child edge has such a packet endpoint, so all child pair multiplicities are at most \(2B\). The group \(g\) child has at most \((2p_g+o(1))M\) edges and at most \((65/64)2p_g M\) by the certified port bound.

For a fixed global mode subset, the sum over real bits in (19) therefore splits exactly into the product of the \(r\) child contractions, by the packet block formula and the old tensors remaining within their groups. Summing these products over mode subsets of total weight below \(p_t\) gives the local value.

Put \(p'=p_t\). Enumerate an exact total weight \(w_e\) for each of the \(\binom r2\le66\) links \(e\), with sum below \(p'\). There are at most \((p'+1)^{66}\) vectors. For each link, list its mode subsets of exactly \(w_e\) in a fixed order, by considering inclusion bits one at a time, pruning branches where the weight exceeds \(w_e\), and filtering by equality at completion. Skip the weight vector if any list is empty. The number of visited states for a list is at most a polynomial factor times the count of subsets of weight at most \(w_e\), since unfinished subsets can choose no further modes. An index for a list element has polynomial bit length in \(s\), since the list is a subset of all binary choices over polynomially many modes.

For each group \(g\), tabulate its child graph contraction at precision \(p'\) for all choices of subsets on its incident links, iterating the dense Cartesian product of their lists in a specified lexicographic order. These are scalar entries in \(O_{p'}\). A child uses only those incident indices in its packet determinants. The combined boundary choices of a fixed child have total weight at most \(p'\), and there are \(r-1\le11\) incident links. The per-index mode count charged for table generation, including the initial link lists, is therefore at most \((Q_{\rm tab}+o(1))M/D\) with \(Q_{\rm tab}=\max_g 4p_g(1-p_g)\). Bookkeeping and emitting one entry cost a polynomial factor in \(s,\ell\) beyond the child contraction itself. To iterate Cartesian products, give each input list its own sequential stream, one of at most 66 such roles. Rewinding inner loops and moving through initial entries cost at most a polynomial factor per emitted cell because no list is empty.

Start with the first group's table and successively merge the accumulated groups \(S\) with the next group \(g\). Let \(X_0\) consist of links from \(S\) to \(g\), \(Y_0\) links from \(S\) to the still-outside groups, and \(Z_0\) links from \(g\) to those outside groups. Each index \(x,y,z\) is a tuple of choices from the stored lists for the corresponding link set, with singleton empty tuple for an empty set of links. The table \(A[x,y]\) for \(S\) and the singleton table \(B[x,z]\) combine to a new table \(U[y,z]=\sum_x A[x,y]B[x,z]\). This sums exactly all newly internal links and leaves the boundary choices fixed. Induction gives the total scalar at the final merge. Sum those scalars over exact weight vectors. This reproduces the determinant-mode sum, since every subset of total weight below \(p'\) occurs once and higher-weight subsets are zero at this precision.

For a merge with the enlarged set of size \(k\), let \(x_0=\sum_{g<k}p_g\), \(y_0=p_k\) and \(z_0=1-x_0-y_0\) be the masses of the accumulated groups, next singleton and outside groups, in increasing label order. The three axis link sets \(X_0,Y_0,Z_0\) have per-index mode constants \(Q_X=4x_0y_0\), \(Q_Y=4x_0z_0\) and \(Q_Z=4y_0z_0\) respectively. Let \(N_X,N_Y,N_Z\) be the products of their list sizes. Use blocks of size \(m\), the largest power of two at most \(\min(N_X,N_Y,N_Z)\), padding last blocks with zeros. The output is obtained by summing \(m\)-square products over \(X_0\)-blocks for each \(Y_0,Z_0\) pair of output blocks. Square multiplication in the coefficient ring \(O_{p'}\) uses seven-product division-free recursion. With \(a\) and \(b\) split into quadrants, take
\[
\begin{array}{ll}
 m_1=(a_{11}+a_{22})(b_{11}+b_{22}),&
 m_2=(a_{21}+a_{22})b_{11},\\
 m_3=a_{11}(b_{12}+b_{22}),&
 m_4=a_{22}(b_{21}+b_{11}),\\
 m_5=(a_{11}+a_{12})b_{22},&
 m_6=(a_{21}+a_{11})(b_{11}+b_{12}),\\
 m_7=(a_{12}+a_{22})(b_{21}+b_{22}).&
\end{array}
\]
Distributing products in characteristic two gives the output quadrants \(m_1+m_4+m_5+m_7,\ m_3+m_5,\ m_2+m_4,\ m_1+m_2+m_3+m_6\), respectively. The arithmetic and sequential block record work are \(O(m^\omega)\) with \(\omega=\log_2 7\). In fact each recursive product is prepared by extracting quadrants and taking linear combinations in \(O(m^2)\) sequential moves. Stage the result, sequentially add it to the indicated output quadrants, and release its scratch records before the next product. This gives \(7T(m/2)+O(m^2)\) record moves, using the stream frame mechanism in Section 7.

Sort \(A\) by \(Y_0,X_0\) block indices and \(B\) by \(Z_0,X_0\) block indices. Within a block the first input uses rows \(y\), columns \(x\), and the second rows \(x\), columns \(z\); the integer quotient and remainder modulo \(m\) of each key suffice to sort in these orders. For each fixed \(Y_0\)-block scan \(B\) over its \(Z_0,X_0\) block order. For each \(Y_0,Z_0\) pair scan the current row of \(A\) over \(X_0\), accumulating the corresponding output block, and rewind the current \(A\) row before the next \(Z_0\). Rewind the whole \(B\) stream once per \(Y_0\) block. Emit each output block once. There are \(O(N_XN_YN_Z/m^3)\) block triples, with copy and rewind record visits at most \(O(N_XN_YN_Z/m)\), so time is \(O(N_XN_YN_Z/m^{3-\omega})\) up to a polynomial factor in \(s,\ell\). Each input and output table size is at most that arithmetic bound, since its missing dimension is at least \(m\) and \(3-\omega<1\).

For sorting table records, first write length-one runs and merge adjacent sorted runs by sequential comparisons into alternating output streams. On the next pass exchange input and output roles and double run lengths. This uses a fixed number of streams and \(O(K\log(K+2))\) record accesses on \(K\) records, since each record is read and written at most a fixed number of times per pass. All keys, counters and record lengths are polynomially bounded in bits in \(s,\ell\). Axis ordering may change at the next merge, for which the same polynomial factor suffices. No random access is charged as a unit operation.

For the exponent analysis put \(Z_\ast=\sum_{j\ge1}j^{-2}\). With \(Q M/D\) modes at each index, the count of subsets of weight at most \(\mathcal W\) has log at most
\[
 \theta\mathcal W+ Q(M/D)\sum_{j\ge0}\ln(1+e^{-\theta w_j}).
\]
The factor \(e^{\theta\mathcal W}\) and the independent included/excluded choices prove this inequality. As \(\theta\to0\), the sum is at most \((1+o(1))Z_\ast/(8\theta)\). Indeed \(w_j=1+2j+2v_2(j!)\) and \(v_2(j!)=j-s_2(j)\) from the sum of floors in binary. For any fixed \(\varepsilon>0\), beyond a finite head \(w_j\ge(4-\varepsilon)(j+1)\). The positive decreasing function \(x\mapsto\ln(1+e^{-x})\) has integral \(Z_\ast/2\), by subtracting the integrals of the positive negative-log series at \(x\) and \(2x\) term by term. Its integral divided by the step size \((4-\varepsilon)\theta\) bounds the tail. The finite head is \(O_\varepsilon(1)\). Taking the limsup and then \(\varepsilon\to0\) gives the stated upper bound.

In table generation use \(\mathcal W=p'\), \(Q=Q_{\rm tab}+o(1)\). The optimizing \(\theta\) is of order \(\sqrt u/D\), tending uniformly to zero since \(D\ge2^v\), \(p'=(3/4+o(1))MD/u\), and \(v\ge\Lambda^{1/4}\). This gives log branching charge \((\sqrt{3Q_{\rm tab}Z_\ast/8}+o(1))M/\sqrt u\).

At a fixed merge and fixed exact link-weight vector let \(w_X,w_Y,w_Z\) be the sums of those weights within its three axes, and use \(Q_i\) as defined for those axes. For the nonempty axes the same subset bound gives \(e_i=\ln N_i\le 2\sqrt{Q_i(M/D) Z_\ast w_i/8}+o(M/\sqrt u)\) uniformly. For \(w_i\ge\varepsilon p'\) with any fixed \(\varepsilon>0\), this follows with the optimizer tending uniformly to zero. For smaller weights one can apply the bound at \(\varepsilon p'\), which gives \(O(\sqrt\varepsilon\,M/\sqrt u)\). Taking the normalized limsup then \(\varepsilon\to0\) gives uniformity. An axis with no links is a singleton and \(Q_i=w_i=e_i=0\).

The log of rectangular arithmetic work, up to an additive constant, is bounded by \(e_X+e_Y+e_Z-(3-\omega)\min(e_X,e_Y,e_Z)\). This is monotone in every coordinate, with coefficient \(\omega-2>0\) on the smallest and unit coefficients on the others. Insert the bounds and use Cauchy–Schwarz under \(w_X+w_Y+w_Z<p'\). Regardless of which dimension is smallest, the square of the resulting leading factor of \(2\sqrt{(M/D)Z_\ast p'/8}\) is bounded by
\[
 Q_{\rm merge}(k)
 =Q_X+Q_Y+Q_Z-
                     (1-(\omega-2)^2)\min(Q_X,Q_Y,Q_Z).
\]
The integer inequality \(7^{125}<2^{351}\) gives \(\omega<2.808\). Take \(Q_{\rm loc}\) as the maximum of the displayed expression over \(2\le k\le r\) with \(2.808\) in place of \(\omega\). It also bounds \(Q_{\rm tab}\) and thus the bookkeeping and initial lists. The log local work charge is at most \((\sqrt{3Q_{\rm loc}Z_\ast/8}+o(1))M/\sqrt u\), apart from polynomial factors and entry work. The log branching charge uses \(Q_{\rm tab}\). The number of weight vectors, interpolation points and merges is polynomial. Each packet routine uses only its own tensor data and calls no older entry routine.

## 7. Total runtime and realization in TM2

At a leaf, sum the lifted product of all vertex entries over edge assignments and reduce modulo \(\tau^p\). At an active call, the block determinant identity computes all requested local polynomial values from smaller graphs. Interpolation and (21) recover the answer modulo \(\tau^p\). Induction on the number of edges proves exactness. The root precision is \(p_0=1\); its output has coefficients in \(R_\ell\), since those are the coefficients of all original terms. Checking whether its coefficient array is zero decides the selected modular prefix count.

For the application, \(s=n+2\). The Section 1 bit graphs have \(M\le(6+o(1))n\) and degrees \(O(n^{3/4}(\log(n+2))^{3/2})\le\lceil s^{7501/10000}\rceil\) eventually. The parallel-edge bound also holds eventually by the preceding edge inventory. Use trial division if a graph fails the explicit structural conditions or the root bound \(M\le7s\), which occurs for at most finitely many lengths. Each interpolation unit and slot table has size polynomial in \(s,\ell\) and the number of local substitutions per call is polynomial in \(s\). Tensor entry cost is bounded by \(\exp(O(s^{9/10}))\) times \(\operatorname{poly}(s,\ell)\), by \(B\le s^{.108}\) and the determinant permutation evaluation.

Separate child-generation charges from local work as before. The root has at most \((6+o(1))n\) edges and its first two asymptotic shrink factors are at most \(\delta_0=2(131/1500)\) and \(1/4\), up to uniform \(o(1)\). The tail uses \(2/5+o(1)\). Write \(Q^{\rm tab}_d,Q^{\rm loc}_d\) for Section 6's constants at depths 0, 1 and tail, with \(\omega\) replaced by \(2.808\) for \(Q^{\rm loc}_d\). The three table constants are \(4(131/1500)(1-131/1500)\), \(7/16\), and \(16/25\). The local constants are computed from the exact rational \(p_g\) by taking the largest of the finitely many three-axis expressions, one for each \(k\) in the merge order.

Normalize natural-log charge by \(6\sqrt{3Z_\ast/8}\,n/\sqrt\Lambda\). At depth zero the leading bound is \(\sqrt{Q^{\rm loc}_0/\eta_0}\). At depth one it is
\[
 \sqrt{Q^{\rm tab}_0/\eta_0}+\delta_0\sqrt{Q^{\rm loc}_1/\eta_1}.
\]
The bound for every tail depth is at most
\[
 \sqrt{Q^{\rm tab}_0/\eta_0}+\delta_0\sqrt{Q^{\rm tab}_1/\eta_1}
 +\frac{\delta_0}{4\sqrt{.01249}}
       \max\left(\frac{\sqrt{Q^{\rm tab}_*}}{1-\rho},
                 \sqrt{Q^{\rm loc}_*}\right)+o(1),
 \qquad \rho=(2/5)\sqrt{179/100}.
\]
Indeed the tail generation factors form a geometric sum at ratio \(\rho\), followed by one local term at the same ratio raised to the tail depth. Their combination is a convex combination of the infinite generation sum and the one-step local bound. The same holds with tail ratio \(\rho+o(1)<1\) used uniformly for all relative coefficient errors, and with a lower-order local cost at a leaf. Multiplying the maximal child-generation bounds at all earlier depths and the maximal local bound at the final depth controls total time at that depth.

For direct rational checks, the root normalized bound is below \(3.9554\). The two depth-one terms are below \(2.15665\) and \(1.79873\). The initial two tail terms are below \(2.15665\) and \(1.12269\), with the remaining tail term below \(.6733\) using \(\rho<.5352\). These bounds follow by squaring with the indicated rational merge charges and cut-offs, including the coefficient \(\delta_0/4\) for the tail. All sums are below \(3.956\). Sum the first 200 terms of \(Z_\ast\) and bound the tail by \(1/200\) to get \(Z_\ast<1.645\). The first six terms of the integrated series for \(2/(1-x^2)\) at \(1/3\) give \(\ln2>.69314\). The squared leading base-two coefficient is consequently less than
\[
 6^2(3/8)\cdot1.645\cdot3.956^2/.69314^2 < (26.9)^2 .
\]
Depth contributes \(O(\Lambda\log(\Lambda+2))\) to the log of polynomial work factors. The leaf contributes at most \(H=O(n/\Lambda^{11/20})=o(n/\sqrt\Lambda)\) bits in the log. Entry work contributes \(O(s^{9/10}+\log\ell)=o(n/\sqrt\Lambda)\). Prime enumeration and all parity-ring operations add only \(O(n/\log(n+2))\) in the log, including all prefix decisions and operand slices.

The table algorithm can use exponentially many records, so we charge actual sequential movements. Give each streaming role two finite-alphabet stacks, whose tops are the symbols immediately left and right of its logical cursor. A sequential step transfers one symbol between the stacks. The number of roles is fixed: 66 domain lists, a fixed number of group tables, merge, block and scalar scratch streams, and graph control records. Structural graph information and scalar arithmetic buffers have polynomial size in \(s,\ell\). Ring elements are records of that bit size, with lengths and delimiters.

A nested call pushes a frame marker onto both stacks for each participating role. The child operates only above the markers and starts with empty cursors. At return it pops its own data and markers, restoring the suspended parent's exact cursors. Thus entering a nested call while a cursor points into a large table does not scan the remaining table. To pass data, use a fixed number of staging stacks: push a staging marker and copy the input records there before hiding the parent frame, then consume them into the new frame. Before leaving each child, stage the output similarly, restore the parent cursors and use the staged records. Staging stacks themselves support nested markers. The frame metadata includes the current algorithm instruction, integer loop counters and return state, all with polynomially many bits. The amount erased from a frame is at most the amount written while it was active. No array indexed by an arbitrary long address is accessed by a scan outside its prescribed stream.

Recursive graph inputs and outputs have polynomial bit size in \(s,\ell\). For the seven-product recursion stage and move its input and output quadrant streams within the same frame mechanism. Each square multiplication node of side \(m\) performs a bounded number of scans of \(O(m^2)\) records outside its seven recursive calls. The sorting and table arithmetic accounts for all records locally moved across its sequential streams and address comparisons. Suspended parent streams never have to be accessed within the child's frame. Clearing all stacks costs linear time in the occupied symbols, at most the already charged bit cost of writes. Every scalar operation or metadata access incurs at most a polynomial factor in \(s,\ell\) per produced record. With \(\Lambda\ge L(n)\) the strict leading bound plus the lower-order terms is eventually below \(26.9n/\sqrt{L(n)}\); enlarge the universal leading multiplier for finite exceptional input lengths.

For the exact Mathlib model, simulate each work tape using two stacks over its finite alphabet. One stack has the symbols left of its head, nearest first. The other has the current and rightward symbols, also nearest first. Missing symbols are blanks. A tape transition reads the top symbols, writes the new top, and transfers one symbol between the stacks for each head motion. Every such transition uses a bounded finite sequence of Mathlib TM2 push, pop, peek, load, branch and goto instructions, with finite internal state holding the temporary symbols and control. The stack representation and the simulated tape configuration agree inductively. The start and output stacks use the Boolean alphabet and identity alphabet equivalences. Read the initial encodeNat bits by popping, preserving their least-significant-first order; $0$ is encoded by the empty list. Return 2 and 1 on the special inputs. For the ordinary output compute the canonical binary representation and push its bits most-significant first so the stack list is least-significant first without leading zero padding. Clear every other stack and reset the internal state to its initial value before halt, producing exactly Mathlib's haltList. Each simulated work-tape transition uses a constant number of stack-machine steps, and final cleanup uses the linear clearing procedure described above. The numeric estimate above absorbs these costs. The same finite program serves all input lengths. Its time function can be the maximum actual steps over canonical inputs of that length, or zero for a length with no such inputs. This yields the stated fixed-coefficient TM2ComputableInTime bound for Nat.minFac.

## 8. Strict comparison with the accepted level-3 bound

The accepted result 24fc4739-7b64-40d2-869f-b251f6e412b5 has exact bound $2^{O(n/L(n)^\gamma)}$ where $\gamma=\gamma_3=\log_2(12/11)/2$. The exponent coefficient in that class is arbitrary. Since $1<12/11<2$, $0<\gamma_3<1/2$. Hence $n/\sqrt{L(n)}=o(n/L(n)^{\gamma_3})$, and the new class is contained in the level-3 class. Take $g(n)=2^{n/L(n)^{\gamma_3}}$, which belongs to that earlier class. For each $f$ in the new class, some constant $A>0$ satisfies $f(n)/g(n)\le A2^{26.9n/\sqrt{L(n)}-n/L(n)^{\gamma_3}}$ for all large $n$. The exponent is eventually at most $-n/(2L(n)^{\gamma_3})$, which tends to minus infinity. Thus this one witness has a strict gap from every function in the new class.
