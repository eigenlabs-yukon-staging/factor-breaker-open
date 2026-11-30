# Deterministic factoring with tighter determinant-mode scheduling

Let $L(n)=\log_2(n+2)$, with $n$ the input length under Computability.encodeNat. We show that a single deterministic finite-alphabet Mathlib TM2 computes Nat.minFac on every natural input in time $O(2^{128 n/\sqrt{L(n)}})$. The encodings are both Computability.encodeNat. Here the exponent coefficient is the fixed integer $128$, and the leading multiplicative constant is unrestricted. All logs have base 2 except the natural logarithm $\ln$.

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
bit edges: \(J=\Theta(\sqrt n/\log(n+2))\), \(Jb\le n+O(n/J+J)\), \(Jm\le 2Jb+J(\log_2 J+1)+J^2/2\), and \(F_0\to\infty\). Its degrees are at most \(O(F_0(A_1+A_2)(m+b+\log_2 J))=O(n^{3/4}(\log(n+2))^{3/2})\). Graph construction and predicate computations have polynomial bit cost in \(n,\ell\), with only the weighted entries depending on \(\ell\).

## 2. Contraction goal and choice of parameters

We contract a bipartite graph with at most \(Cs\) bit edges, maximum degree at most \(\Delta=\lceil s^{751/1000}\rceil\), and polynomially many vertices, for \(s=n+2\) in this application and a fixed \(C\). Use \(\Lambda=\lceil\log_2 s\rceil\) and \(e=4\Lambda\). As coefficient field inside the ring use \(\mathbb F_{2^e}\), constructed by enumerating degree-\(e\) monic binary polynomials and testing divisibility by every monic polynomial through degree \(\lfloor e/2\rfloor\). This costs polynomial time in \(s\). To see existence, the distinct roots of \(X^{2^e}-X\) form a field with \(2^e\) elements by closure under addition, multiplication and nonzero inversion. Elements generating a proper subfield have degree \(d\mid e\) with \(d\le e/2\) and satisfy \(X^{2^d}-X=0\). The sum of these root counts for \(1\le d\le e/2\) is below \(2^e\), so an element of degree \(e\) exists.

Let \(k=\mathbb F_{2^e}[Z]/(Z^\ell-1)\), with \(R_\ell\) embedded by extending the coefficient field. Let \(O=k[[\tau]]\) and \(O_p=O/(\tau^p)\). We calculate at finite precision using \(\tau\)-series and use \(k((\tau))\) for formal identities. Precision means the power of \(\tau\) through which coefficients are retained. All scalar divisions are by elements of the field \(\mathbb F_{2^e}((\tau))\) with explicit valuation. Remove the indicated power of \(\tau\) and use the inverse of the remaining unit, whose coefficients may be found successively by multiplication and choosing each coefficient to make the product 1. Interpolation in an auxiliary variable uses distinct field elements as nodes, whose pairwise differences are scalar units in every \(O_p\). Hence evaluation at \(D+1\) distinct such points recovers any polynomial of degree at most \(D\), by usual Lagrange polynomials, when \(D<2^e\). All these arithmetic operations on records of precision polynomial in \(s\) have bit cost polynomial in \(s,\ell\), using coefficient arrays in the field basis and variables \(Z,\tau\). The parameter \(\ell\) is bounded as above.

A contraction call receives a graph, tensor descriptions, and precision $p$. Each original or newly created tensor is tagged with its creation precision. To interpret its entry at a larger precision, evaluate it at creation precision, use its canonical polynomial representative of degree less than its creation precision, and then reduce if needed. For the deformation of a call, keep the same coordinate lifts as elements of $O$. Precisions will increase on every descent, so this rule is the canonical lift of the entry at the call's precision. It need not preserve operations, which is harmless: correctness of each call concerns the contraction of its specified entries.

Let $r=56,\ \eta=1/105$ and $H=\lceil s/\lfloor\Lambda^{3/5}\rfloor\rceil$. Find the inner floor by comparing fifth powers with $\Lambda^3$. If the call has $M\le H$ edges, enumerate its edge-bit assignments directly. At an active call at depth $d$ set
$$
 u_d=\lfloor\eta\Lambda/9^d\rfloor,\qquad
 a_d=2\sum_{j=0}^d u_j,\quad a_{-1}=0,\qquad
 B=2^{a_d},\quad D_0=r^{2a_d}.
 \tag{15}
$$
Use $a=a_d,u=u_d$ within a call. The child construction will reduce the number of edges to at most $\delta M$ with $\delta=65/1792$ and preserve the maximum degree bound. It follows inductively for active calls that $H<M\le Cs\delta^d$, so $d\le3(\log_2\Lambda)/(5\log_2(1/\delta))+O(1)$. For sufficiently large $s$, uniformly at such depths,
$$
 u=(1-o(1))\eta\Lambda/9^d,\qquad \Lambda^{3/5}\le u\le\min(a,M),\qquad
 a\le(9/4)\eta\Lambda,\qquad B\le s^{1/40},\quad D_0\le s^{4979/20000}.
$$
Indeed \(\delta<1/27\), so \(\log(1/\delta)>(3/2)\log 9\) and \(\Lambda/9^d\) grows at least as a constant times \(\Lambda^{1-(3/5)\log 9/\log(1/\delta)}\), with exponent strictly above \(3/5\). The floors lose at most 1 and the sum of \(9^{-j}\) is \(9/8\). Thus \(a\le(9/4)\eta\Lambda\). The integer inequality \(56^{1000}<2^{5808}\) proves \(\log_2 56<5808/1000\). Therefore \(2\log_2(r)a\le 2(9/4)(5808/1000)\Lambda/105<(4979/20000)\log_2 s\) eventually. Also \(a<(1/40)\log_2 s\) eventually. Since \(4979/20000+751/1000<1\), we have \(D_0\Delta=o(M)\), \(BD_0=o(M)\), and \(2B\le\Delta\) for large \(s\) at active calls, with polynomial margins, by \(M>H\). Test \(u\ge2,\ 2B\le\Delta,\ MB^2+1\le2^e\), which suffice for the indicated parameter bounds and interpolation together with the padding test. These tests cost polynomial time. Direct summation when one fails handles finite exceptional root sizes.

## 3. Packing the edges by vertex labels and slot numbers

Label each vertex from \(\{1,\dots,r\}^a\), defining \(D_0=r^{2a}\) ordered endpoint-label classes. We give a deterministic polynomial method to make every load at most \((1+\epsilon)M/D_0\) with \(\epsilon=1/\Lambda\).

First greedily assign edges to \(q=2\Delta\) matchings. Two endpoints jointly give at most \(2\Delta-2\) already-used colors, so some color is free. Empty matchings are permitted. If two matchings differ in size by at least two, their union is a collection of alternating paths and cycles, including length-two parallel edge cycles. A path has one more edge of the larger matching; swap its colors. This preserves proper coloring and lowers the integer sum of squared matching sizes, initially at most \(M^2\). Iterate until every size \(m_c\le M/q+1\).

For independent uniform vertex labels let \(X_{\rho,c}\) be the load of class \(\rho\) in matching \(c\). Use the sum over \(\rho,c\) of the conditional expectations of \(z^{X_{\rho,c}-\lfloor m_c/D_0\rfloor-K}/q\), where \(z=1+\epsilon/4\) and \(K=\lfloor\epsilon M/(2qD_0)\rfloor\). With no labels fixed, the expected factor \(z^{X_{\rho,c}}\) is \((1+(z-1)/D_0)^{m_c}\) by independence in the matching. The natural logarithm of each term before dividing by \(q\) is at most
\[
 \frac{(\epsilon/4)^2m_c}{2D_0}+\ln z-K\ln z
 \le -\frac{\epsilon^2 M}{32qD_0}+2
\]
using \(z-1-\ln z\le (z-1)^2/2\), \(\epsilon/8\le\ln z\le\epsilon/4\), and \(m_c\le M/q+1\). Because \(M/(qD_0)\) grows at least as a positive power of \(s\) and \(D_0\) is polynomially bounded, the total potential is less than 1 eventually.

For any partial assignment the expectations are products over matching edges of \(1+(z-1)\Pr(\rho\text{ on edge})\), times the indicated rational powers. Edge events in a matching use disjoint vertices, even after conditioning, and probabilities are \(0,1,r^{-a}\) or \(D_0^{-1}\). These rational products and comparisons have polynomial bit cost, since all counts and integer exponents are polynomial in \(s\). At each vertex pick a label minimizing the conditional potential. Averaging shows that the minimum is at most the old potential. If a completed class load exceeded \((1+\epsilon)M/D_0\), the average over matchings of the centered exponents in this class would exceed \(\epsilon M/(2qD_0)>0\). Arithmetic-geometric mean then makes this class's part of the potential exceed 1. This contradicts the starting bound, proving the simultaneous load limit.

Pad each class to the same load \(J_{\rm pad}\) by rounding the largest load up to a multiple of \(B\). Then \(J_{\rm pad}\le (1+\epsilon)M/D_0+B=(1+o(1))M/D_0\), uniformly over active calls. If the actual bound \(J_{\rm pad}\le(65/64)M/D_0\) fails, use direct summation at that call. Group the ordered pair classes by their coordinatewise unordered pairs of symbols. If $a'$ coordinates have differing symbols, there are $2^{a'}$ orientations and hence that many padded ordered classes for this unordered description. Assemble packets of $B$ slots by taking $2^{a-a'}$ slots from every orientation class per packet. This uses all padded slots. Number slots $0,\dots,B-1$ so that bit $i$ specifies the orientation at each unequal coordinate and is a free copy bit at each equal coordinate. At unequal coordinates, bit zero assigns the smaller symbol to the row side, and bit one assigns it to the column side. A real edge occupies the same slot at its two ports. There are at most $(1+o(1))M/B$ packets. At every coordinate and every symbol, at most $(1+o(1))M/r$ real ports on each side belong to vertices carrying that symbol: on the padded list the count is exactly $J_{\rm pad}D_0/r$. All operations here use polynomial-sized lists.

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

For each \(t\), interpolate \(F(t+\alpha z)\) at \(\lfloor PB^2/4\rfloor+1\) distinct constants from \(\mathbb F_{2^e}\). Their pairwise differences are units even with the extra coefficient variable \(Z\). There are enough points for large \(s\) because \(PB\le(1+o(1))M\) and \(B\le s^{1/40}\), so the degree bound is below \(s^4-1\). The next section computes each local value by recursion.

On any path, the precision of a call at depth $d$ satisfies
$$
 p\ \le\ s\,\Lambda^{O(1)}2^{a_{d-1}},\qquad
 p_t=O(MD_t/u)\quad\text{at all its active }t.
 \tag{23}
$$
For the first inequality, each earlier increment in (20) has $M\le Cs$, $D_t\le 2^{a_j}$, and $a_j,u_j\le\Lambda$. There are $O(\log\Lambda)$ earlier active calls and the sequence $a_j$ is increasing. This plus the initial $p_0\le Cs$ proves it. For the second, $i<u$ and $D_t\ge2^{a_d-u}=2^{a_{d-1}+u}$. Thus $p/(MD_t/u)$ is bounded by $(s/M)\Lambda^{O(1)}u\,2^{-u}$, tending to zero since $M>H$ and $u\ge\Lambda^{3/5}$. The term $4M(a+1)$ is $o(M D_t/u)$, since $(a+1)u/2^u\to0$ uniformly by $u\ge\Lambda^{3/5}$ and $a=O(\Lambda)$. The remaining term is \((3/4+o(1))MD_t/u\), so \(p_t=(3/4+o(1))MD_t/u\) uniformly. In particular all precisions are polynomial in $s$.

## 6. Evaluating one local polynomial value

Fix \(t\) with \(m_t>0\) and a field lift \(\zeta\). Put \(T=t+\alpha\zeta\), \(i=v_\tau(t)<u\), \(D=D_t\). A vertex is in the group specified by its label at coordinate \(i\). Put every same-group matrix entry into a matrix \(L\), and set the remaining entries of \(L\) to zero. Packets with equal label symbols at that coordinate have only same-group entries.

In a differing packet split column slots by their low \(i+1\) bits. A tile has slots \(y=y_0+2^{i+1}j\) for \(0\le y_0<2^{i+1}\) fixed. Its group is constant; an off-group row \(x\) has the same bit \(i\) as \(y_0\). As \(v_\tau(t)=i\), the valuation of \(T-\bar y_0+\bar x\) is at most \(i\), by the low bits and the unchanged \(i\)th bit of \(\bar y_0-\bar x\). It is the same after subtracting any multiple of \(\tau^{i+1}\). Write the off-group entry as \(f(\bar j)=K/(A-Q\bar j)\) with \(K=C(T)/C'(0)\), \(A=T-\bar y_0+\bar x\), \(Q=\tau^{i+1}\). We have \(v_\tau(K)\ge a\) and \(a\ge i+1\).

The following Newton expansion is exact:
\[
 \frac{K}{A-Q\bar j}
 =\sum_{b=0}^j
 \frac{KQ^b\prod_{h=0}^{b-1}(\bar j-\bar h)}
      {\prod_{h=0}^{b}(A-Q\bar h)}. \tag{24}
\]
For a general variable \(z\), the error after retaining terms through \(b\) is \(KQ^{b+1}\prod_{h=0}^{b}(z-\bar h)\big/\bigl((A-Qz)\prod_{h=0}^{b}(A-Q\bar h)\bigr)\). This follows by starting at \(b=0\) and subtracting the next term with its common denominator at each step. It is zero for \(z=\bar j,b=j\). A source coefficient is the product \(\prod_{h<b}(\bar j-\bar h)\) divided by \(\tau^{v_2(b!)}\). It is zero for \(j<b\); for \(j\ge b\) its integrality follows since \(v_\tau(\bar j-\bar h)=v_2(j-h)\) and the falling factorial is \(b!\binom jb\). The target coefficient is
\[
 \frac{K Q^b \tau^{v_2(b!)}}{\prod_{h=0}^b (A-Q\bar h)},
\]
which has valuation at least \(w_b=b+1+v_2(b!)\). Factor the powers of \(\tau\) out of these denominators and compute scalar unit inverses at the requested precision. Any extra precision needed before division is polynomial in \(s\).

Thus on the real packet indices \(W=L+UV\) modulo \(\tau^{p_t}\), with one column of \(U\) and row of \(V\) per pair of a tile and an index \(b\) up through the last tile offset with \(w_b<p_t\). The row of \(V\) contains the source coefficients on that tile and zero elsewhere. The column of \(U\) contains the weighted target coefficients in the target group and zero elsewhere. Every column of \(U\) is divisible by \(\tau^{w_b}\). The two groups are distinct; every mode is attached to a single ordered source and target pair in its packet.

A mode belongs to the unordered link formed by its source and target groups. For each link \(\{g,h\}\), the padded ordered classes whose symbols in coordinate \(i\) are \((g,h)\) or \((h,g)\) contain exactly \(2D_0J_{\rm pad}/r^2\) slots. Every packet formed from those classes lies entirely in that link. Thus each link has \(2D_0J_{\rm pad}/(r^2B)\) packets, with at most \(2^{i+1}\) tiles each. Therefore it has at most \((4+o(1))M/(r^2D)\) variables at any given index \(b\). A monomial of total weight at least \(p_t\) vanishes modulo \(\tau^{p_t}\), since every selected mode has a column divisible by \(\tau\) to its weight.

Use each mode at most once in expanding a packet determinant. For equal-sized \(Y_P,X_P\), the determinant identity over a ring of characteristic two is
\[
 \det W[Y_P,X_P]
 =\det\begin{pmatrix}L[Y_P,X_P]&U[Y_P,*]\\ V[*,X_P]&I\end{pmatrix}
 =\sum_{S_P}\det\begin{pmatrix}L[Y_P,X_P]&U[Y_P,S_P]\\ V[S_P,X_P]&0\end{pmatrix}.
\]
For the first equality subtract the lower block rows with coefficients \(U\) from the upper rows. The upper left becomes \(L-UV=L+UV\) and the upper right zero. The second uses column multilinearity in the mode columns, separating each into the top part and its identity entry. Expansion along the chosen identity columns eliminates the mode rows of the same indices. All permutation signs are 1 in characteristic two. Column divisibility bounds the surviving subsets by total mode weight below \(p_t\) over all packets.

For fixed chosen modes, reorder each packet's rows and columns by their groups. The \(L\) entries stay within one group. A \(V\) row stays in its source group and a \(U\) column in its target group. Thus the augmented matrix has a diagonal block for each group, with the original selected real rows and added sourced mode rows on one side, and original selected real columns and targeted mode columns on the other. Its determinant is the product of the block determinants if every block is square, or zero otherwise, since no permutation can match every row to a column in its own group otherwise. The same product convention gives zero for unequal original row and column totals: equality of all block sizes would force equality of these totals. This establishes the correct zero contribution without a cross-group test.

For any specified mode subsets on one group's incident links, the child graph keeps each existing vertex in that group with all its real incident ports and creation-precision entry routine. Place one new vertex per relevant packet on the opposite bipartite side, with a bit edge for each original port in this group. Its entry is the group's block determinant for the selected local bits and prescribed modes. Use zero for rectangular blocks. If the number of sourced modes exceeds the selected original columns, or the number of targeted modes exceeds the selected original rows, the block determinant is zero by its lower-right zero rectangle. Otherwise the block has size at most \(2B\); evaluate it directly by the permutation formula in time \(\exp(O(B\log B))\) times a polynomial in \(s,\ell\), and in polynomial storage in \(s,\ell\). Isolated scalar packet tensors implement blocks with no original ports. The real ports are exactly the same as in the prior grouping, so old degrees are preserved, new degrees are at most \(2B\), and each child has at most \(2D_0J_{\rm pad}/r=(1+o(1))M/28\) edges and at most \(\delta M\) for the certified padding bound.

For a fixed global mode subset, the sum over real bits in (19) therefore splits exactly into the product of the \(r\) child contractions, by the packet block formula and the old tensors remaining within their groups. Summing these products over mode subsets of total weight below \(p_t\) gives the local value.

To evaluate that sum efficiently, recursively split the \(r=56\) labels into halves differing in size by at most one, stopping at singletons. For a subtree with its incident boundary link indices fixed by ancestors, return a polynomial in one auxiliary variable \(\xi\) with coefficients in \(O_{p_t}\), truncated below its remaining weight budget. A term tracks the total weight of internal link indices in the exponent of \(\xi\) and the product of group values in its coefficient. At a singleton, return the child graph contraction as a constant. At an internal node, enumerate just the mode subsets on links crossing the two halves, and only tuples of weight \(w\) below the remaining budget. Pass these newly fixed indices to both halves and lower each budget by \(w\). Multiply the returned polynomials, shift by \(\xi^w\), truncate at the parent's budget, and accumulate. Induction on the number of groups proves the identity, since every internal tuple splits uniquely into crossing indices and each half's internal indices. Truncating the product accounts for both halves' weights together. At the root, start with budget \(p_t\) and evaluate the resulting polynomial at \(\xi=1\).

For each fixed location in the splitting tree, the sets of links crossed there and at its ancestors are disjoint, and every assignment along that path has total weight below \(p_t\). Starting with 56 labels, the maximal path uses crossing counts \(28^2,14^2,7^2,3\cdot4,2^2,1^2\), totaling 1046. At the split of size 7, choosing the size-4 child gives remaining charge \(2^2+1^2=5\), while the size-3 child gives \(1\cdot2+1^2=3\). All other relevant splits are equal on this path. Hence each such path accounts for at most \((4\cdot1046/56^2+o(1))M/D\) variables at any index \(b\). Polynomial arrays and link data have polynomial size and can be discarded as soon as a subtree is evaluated. Choosing the inclusion bit of each mode one at a time never visits more than polynomially many partial assignments per full retained tuple, since every partial tuple extends by zeroes. There are at most \(2r-1\) tree locations.

For a fixed location the retained tuple count thus has natural logarithm at most
\[
 \theta p_t+(4\cdot1046/56^2+o(1))(M/D)
                 \sum_{b\ge0}\ln(1+e^{-\theta w_b}).
\]
This is the product of the two choices (included or excluded) at \(e^{-\theta}\), times \(e^{\theta p_t}\) to enforce the weight budget. Put \(Z_\ast=\sum_{j\ge1} j^{-2}\). The sum of logarithms in the bound is at most \((1+o(1))Z_\ast/(4\theta)\) as \(\theta\to0\). Indeed \(v_2(b!)=b-s_2(b)\) by writing the sum of the floors in the binary digits of \(b\). For any fixed \(\varepsilon>0\), eventually \(w_b\ge(2-\varepsilon)(b+1)\). The contribution of the finitely many exceptions is \(O_\varepsilon(1)\). Because \(x\mapsto\ln(1+e^{-x})\) is positive and decreasing, the tail is bounded by its integral over \(x>0\) divided by \((2-\varepsilon)\theta\). That integral is \(Z_\ast/2\): use \(\ln(1+e^{-x})=\ln(1-e^{-2x})-\ln(1-e^{-x})\), and expand and integrate each positive negative-log series by monotone summation. Take the limsup and then send \(\varepsilon\) to zero. The ring coefficient variable \(Z\) is unrelated to \(Z_\ast\).

Take \(\theta=\sqrt{1046Z_\ast M/(56^2 D p_t)}\). It tends uniformly to zero because \(D\ge2^u\), \(p_t=(3/4+o(1))MD/u\), and \(u\) grows uniformly. The log state count is therefore at most \((\sqrt{3\cdot1046 Z_\ast/56^2}+o(1))M/\sqrt u\). Mode lists and precisions are polynomial in \(s\); the auxiliary polynomial arrays and tensor entries have polynomial size in \(s,\ell\), including the extra coefficient variable. Bookkeeping work per state is polynomial in \(s,\ell\), plus entry work and the designated child contractions. New packet descriptions store their own matrix data and prescribed modes. A retained tensor's routine is unchanged at creation precision, so a packet entry evaluation uses no older tensor entry routine.

## 7. Total runtime and realization in TM2

At a leaf, sum the lifted product of all vertex entries over edge assignments and reduce modulo \(\tau^p\). At an active call, the block determinant identity computes all requested local polynomial values from smaller graphs. Interpolation and (21) recover the answer modulo \(\tau^p\). Induction on the number of edges proves exactness. The root precision is \(p_0=1\); its output has coefficients in \(R_\ell\), since those are the coefficients of all original terms. Checking whether its coefficient array is zero decides the selected modular prefix count.

For the application, \(s=n+2\). The Section 1 bit graphs have \(M\le(6+o(1))n\) and degrees \(O(n^{3/4}(\log(n+2))^{3/2})\le\lceil s^{751/1000}\rceil\) eventually. Use trial division if a graph fails the explicit structural conditions or the root bound \(M\le7s\), which occurs for at most finitely many lengths. Each interpolation unit and slot table has size polynomial in \(s,\ell\) and the number of local substitutions per call is polynomial in \(s\). Tensor entry cost is bounded by \(\exp(O(s^{9/10}))\) times \(\operatorname{poly}(s,\ell)\), by \(B\le s^{1/40}\) and the determinant permutation evaluation.

A call of depth \(d\) incurs at most \((\sqrt{3\cdot1046 Z_\ast/56^2}+o(1))M/\sqrt u\) natural-log branching charge, uniformly, since selecting the interpolation node or field lift and choosing a splitting-tree location cost only a polynomial factor. Along a path, \(u=(1+o(1))\Lambda/(105\cdot9^d)\), and \(M\le(6+o(1))n((1+o(1))/28)^d\); all the relative errors may be bounded uniformly by quantities tending to zero. The ratio in the geometric sum tends to \(3/28\), so its sum is \(28/25+o(1)\). Converting to base two, the sum of branching logs is bounded by
\[
 \left(\frac{\sqrt{3\cdot1046 Z_\ast/56^2}\sqrt{105}\cdot6}{\ln 2}\cdot\frac{28}{25}+o(1)\right)
       \frac{n}{\sqrt{\Lambda}}.
\]
The first 20 terms of \(Z_\ast\), plus the bound \(1/20\) for the tail, give \(Z_\ast<1.65\). The first three terms of \(2\sum_{j\ge0}3^{-2j-1}/(2j+1)\), found by integrating \(2/(1-x^2)\) to \(x=1/3\), give \(\ln2>.693\). Squaring and using these rational bounds gives \(\frac{3\cdot1046}{56^2}\cdot1.65\cdot105\cdot6^2(28/25)^2/.693^2< (127.68)^2\). The total depth is \(O(\log\Lambda)\). Polynomial local branching factors and the number of possible depths together contribute \(O(\Lambda\log(\Lambda+2))\) in the log. Leaf enumeration adds at most \(H=O(n/\Lambda^{3/5})=o(n/\sqrt{\Lambda})\), and remaining per-entry work has log \(O(s^{9/10}+\log\ell)=o(n/\sqrt{\Lambda})\). The number of primes, their generation work and the bit cost of coefficient arrays each contribute at most \(O(n/\log(n+2))\) in the log. The \(n\) prefix decisions and \(n^2\) possible slices per prime add only a polynomial factor.

The depth-first implementation stores polynomially many records in \(s,\ell\), since each layer stores only its current graph, active mode set, partially summed arrays and current recursion stack with its outstanding accumulators. Every access can scan the entire occupied space on a fixed number of work tapes with finite alphabets, incurring a polynomial factor in \(s,\ell\), whose log is \(o(n/\sqrt{\Lambda})\). Ring operations on recorded words have the same scale. This implementation serves all inputs without length-specific constants or extra persistent data. With \(\Lambda\ge L(n)\), the displayed leading bound plus the lower-order charges is eventually below \(128n/\sqrt{L(n)}\). Enlarge the constant multiplier for the finite range of exceptional input lengths.

For the exact Mathlib model, simulate each work tape using two stacks over its finite alphabet. One stack has the symbols left of its head, nearest first. The other has the current and rightward symbols, also nearest first. Missing symbols are blanks. A tape transition reads the top symbols, writes the new top, and transfers one symbol between the stacks for each head motion. Every such transition uses a bounded finite sequence of Mathlib TM2 push, pop, peek, load, branch and goto instructions, with finite internal state holding the temporary symbols and control. The stack representation and the simulated tape configuration agree inductively. The start and output stacks use the Boolean alphabet and identity alphabet equivalences. Read the initial encodeNat bits by popping, preserving their least-significant-first order; $0$ is encoded by the empty list. Return 2 and 1 on the special inputs. For the ordinary output compute the canonical binary representation and push its bits most-significant first so the stack list is least-significant first without leading zero padding. Clear every other stack and reset the internal state to its initial value before halt, producing exactly Mathlib's haltList. Each simulated work-tape transition uses a constant number of stack-machine steps, and final cleanup costs polynomial time in the occupied space. The numeric estimate above absorbs these costs. The same finite program serves all input lengths. Its time function can be the maximum actual steps over canonical inputs of that length, or zero for a length with no such inputs. This yields the stated fixed-coefficient TM2ComputableInTime bound for Nat.minFac.

## 8. Strict comparison with the accepted level-4 bound

The accepted result 320d6d3d-f929-4005-b062-b46c4c39cad9 has exact bound $O(2^{136n/\sqrt{L(n)}})$, i.e. fixed exponent coefficient 136 with arbitrary fixed leading multiplier. Since $128<136$, every function in the new class $O(2^{128n/\sqrt{L(n)}})$ is also in the level-4 class. The function $g(n)=2^{136n/\sqrt{L(n)}}$ belongs to that prior class. For all sufficiently large $n$, each $f$ in the new class satisfies $f(n)/g(n)\le A2^{-8n/\sqrt{L(n)}}$ for some constant $A>0$. This tends to zero. The same witness proves a strict gap for every function allowed by the new class.
