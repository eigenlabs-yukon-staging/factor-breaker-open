# Deterministic factoring with row kernels and finite-difference modes

Let $L(n)=\log_2(n+2)$, with $n$ the input length under Computability.encodeNat. We show that a single deterministic finite-alphabet Mathlib TM2 computes Nat.minFac on every natural input in time $O(2^{512 n/\sqrt{L(n)}})$. The encodings are both Computability.encodeNat. Here the exponent coefficient is the fixed integer $512$, and the leading multiplicative constant is unrestricted. All logs have base 2 except the natural logarithm $\ln$.

Joseph M. Shunia's *An Improved Subexponential Bound for Deterministic Integer Factorization* (Hexagon 2610.00711v1) gives the square-root-log rate with an unspecified exponent coefficient by combining the Fourier multiplication reduction with the contraction algorithm of Appendix D of OpenAI's *The Exponential Time Hypothesis is False* (25 October 2026 revision). We provide a proof specialized to exact smallest-factor computation on TM2. The contraction algorithm and its nonstandard estimates are proved here for the specific coefficient rings needed in the application.

## 1. From a divisor-prefix query to a small-interaction network

For $N\ge2$ of length $n$, use $n$-bit fixed-width words for potential divisors. For each trial high-bit prefix, count pairs $0\le x,y<2^n$ with $xy=N$ and $x$ having that prefix. There is precisely one $y$ for each matching divisor. Subtract the known contribution of 1 if its word has the prefix. To find the least divisor greater than 1, try 0 at each next high-bit position and retain it exactly when the count after subtraction is positive. At the start $N$ is a witness, and at each stage a positive count ensures at least one extension. Numeric and lexicographic orders coincide for fixed-width words. The least divisor greater than 1 is prime, since any proper factor greater than 1 of a composite divisor also divides $N$. Handle $N=0,1$ separately by returning 2 and 1.

A Boolean tensor network has a multigraph with one Boolean variable on each edge and a predicate at each vertex, given its ordered list of incident bits. Its value is the number of edge assignments that pass all predicates. Distinct parallel edges have distinct arguments. We use the count ring $\mathcal R=\mathbb Z/(2^{n+1})\mathbb Z$. Its canonical residue is the exact count, since a divisor query counts at most $2^n$ pairs.

Partition each query into slices of exact positive operand lengths \(i,j\) with \(i+j\le n+1\). This inequality holds since \(xy\ge2^{i+j-2}\) and \(N<2^n\). At most \(n^2\) slices suffice. Enforce the prefix and exact lengths in the local digit checks; the sum of all slice counts gives the original count including any contribution of 1.

Put \(\ell=\lfloor L(n)\rfloor\) and choose the least power of 2, \(J\ge4\), with \(J^2\ell^2\ge n\). Write \(J=A_1A_2\) with near-equal powers of two and \(A_1\ge A_2\). Let \(b=\lceil(n+1)/(J-1)\rceil\), \(B=2^b\). The operand digit arrays have lengths at most \(\lceil i/b\rceil,\lceil j/b\rceil\), whose sum is at most \(\lceil(i+j)/b\rceil+1\le J\). Pad each to \(J\). Let \(m\) be the least positive multiple of \(J/2\) not less than \(2b+\log_2 J+1\). Work modulo \(2^m+1\) with \(\omega=2^{2m/J}\). Then \(\omega^{J/2}=-1\), \(\omega^J=1\), and \(2\) is a unit. If \(0<k<J\) has \(v_2(k)=v\), shifting the sum of \(\omega^{kj}\) over \(j\bmod J\) by \(J/2^{v+1}\) multiplies it by \(-1\), so the sum vanishes. The same applies with \(\omega^{-1}\). This proves that the inverse transform using \(\omega^{-1}\) and multiplication by \(J^{-1}\) undoes the forward transform, and sends the coordinatewise product of forward transforms to cyclic convolution. Ordinary convolution already fits in \(J\) coefficients by the operand digit bound. Each coefficient is at most \(J(B-1)^2<2^m\), so the canonical residue determines it.

Write the original digit index $j=r+A_1s$ and the transformed index $k=u+A_2v$, where $r,v\in[0,A_1)$ and $u,s\in[0,A_2)$. We have
$$
 \omega^{jk}=\omega^{ru}\omega^{A_1su}\omega^{A_2rv}.
$$
First, the $A_1$ input gates of each operand each compute, for every $u$, the sum in $s$ for their fixed $r$, multiplied by $\omega^{ru}$. Send each resulting value from that gate to middle gate $u$. The middle gate takes one value from every $r$ for each operand. For each $v$ it forms both full transforms at $u+A_2v$ using the last factor $\omega^{A_2rv}$ and multiplies their results. These intermediates stay local. The same middle gate performs the first stage of the inverse transform, with the roles of $A_1,A_2$ exchanged, and input index $k=u+A_2v$. Thus its sums now vary $v$ holding $u$ fixed, so all its inputs are available without wires. It sends one result to each of the $A_1$ final inverse gates, with the appropriate inverse twiddle. Each final inverse gate completes the sums in \(u\) and applies \(J^{-1}\). There are exactly \(2J\) residue fields between first and middle stages and \(J\) fields from middle to final inverse. Require every field to use the canonical \(m+1\)-bit residue. All inverse operations use \(\omega^{-1}\).

At the first gates verify digit restrictions by undoing the twiddle and inverting the transform on the \(A_2\) local digits via root \(\omega^{A_1}\), whose half-length power is \(-1\) when \(A_2\ge2\). The same orthogonality proves that this inverse recovers the unique digit tuple; for \(A_2=1\) the transform is the identity. Enforce the bound \(0\le d<B\) at every digit, the exact operand lengths including the leading bit and zeroes above it, and the required prefix. No independent digit wires are needed.

Let \(F_0\) be the largest power of two at most \(n^{1/200}\), capped at \(A_1\). It divides \(A_1\). Merge \(F_0\) neighboring final gates at a time, ordering them by the residue class \(r\) in digit indices \(r+A_1s\). Each resulting gate computes all coefficients in its union of intervals of length \(F_0\) using the same inverse formulas. Within each interval, propagate the supplied incoming carry using quotient and remainder on dividing \(c_j+\mathrm{coeff}_j\) by \(B\), require every remainder to equal digit \(j\) of \(N\), and compare the final carry with the boundary field. Hardwire \(c_0=c_J=0\). Because \(B+(B-1)^2<B^2\), the carry bound \(c_j<JB\) holds by induction, so \(b+\log_2 J\) bits suffice per boundary field. Summing the carry equations weighted by \(B^j\) telescopes to \(xy=N\). For fixed operands, transform fields and then carries in increasing digit order are unique. Conversely a satisfying edge assignment decodes uniquely to the operands via the inverse first stages and must satisfy the product and slice constraints.

Put first and final gates on one side and middle gates on the other. Subdivide each carry bit with one equality vertex on the other side. For sufficiently large \(n\), \(F_0<A_1\) and consecutive intervals belong to different final gates. For any exceptional length use trial division if \(F_0\ge A_1\). The sliced construction therefore uses
\[
3J(m+1)+2(J/F_0-1)(b+\log_2 J)\le 6n+o(n)
\]
bit edges: \(J=\Theta(\sqrt n/\log(n+2))\), \(Jb\le n+O(n/J+J)\), \(Jm\le 2Jb+J(\log_2 J+1)+J^2/2\), and \(F_0\to\infty\). Its degrees are at most \(O(F_0(A_1+A_2)(m+b+\log_2 J))=O(n^{151/200}\sqrt{\log(n+2)})\). Graph construction and every predicate have polynomial bit cost.

## 2. Contraction goal and choice of parameters

We need a deterministic algorithm for a bipartite Boolean tensor network with at most $Cs$ edges, maximum degree at most $\Delta=\lceil s^{19/25}\rceil$, and polynomially many vertices and bits of description. Here $C$ is fixed and $s$ is an integer size parameter with $s\ge2$. Its vertex entries are binary predicates or residues at precision $p_0\le Cs$; computing an original entry takes polynomial time in $s$. Our claim for this network is an output in $\mathbb Z/(2^{p_0})\mathbb Z$, in $2^{O(s/\sqrt{\log(s+2)})}$ bit operations. Later calls create new tensors as specified below.

Put $\Lambda=\lceil\log_2 s\rceil,\ e=4\Lambda$. Pick a monic degree-$e$ binary polynomial irreducible over $\mathbb F_2$ by trying all $2^e$ polynomials and testing divisibility by all monic binary polynomials of degrees 1 through $\lfloor e/2\rfloor$. The work is polynomial in $s$. Existence follows by splitting $X^{2^e}-X$ over $\mathbb F_2$. Its roots form a field of size $2^e$, since the polynomial has distinct roots and the root set is closed under addition, multiplication and nonzero inverses. The field generated by an element has degree $d\mid e$. For each possible $d$, its elements are among the $2^d$ roots of $X^{2^d}-X$. The sum of these bounds for $1\le d\le e/2$ is less than $2^e$; thus some element has degree $e$, giving an irreducible polynomial. Use the chosen polynomial's $0,1$ coefficients in the monic rational polynomial $f$.

Let $O=\mathbb Z_{(2)}[U]/(f)$, where $\mathbb Z_{(2)}$ is the ring of rationals of odd denominator. All coordinates use $1,U,\dots,U^{e-1}$. Let $O_p=O/(2^p)$, and use $\mathbb Q[U]/(f)$ for temporary rational expressions. In $O_p$ the coordinates are represented by their least nonnegative integer residues. An element with nonzero image in $O_1=\mathbb F_{2^e}$ has an inverse in each $O_p$: compute its inverse modulo 2 by polynomial division and lift via $z\gets z(2-xz)$, which squares the error $1-xz$. Polynomial multiplication, monic reduction and this lifting have bit complexity polynomial in $s,p$. Binary-coordinate representatives of the field elements yield up to $2^e$ interpolation nodes with invertible pairwise differences. Arbitrary degree-$D$ polynomials over $O_p$ with $D+1\le 2^e$ are recovered from that many values by the usual Lagrange basis, since each difference is a unit. Equivalently its evaluation matrix is Vandermonde with unit determinant.

A contraction call receives a graph, tensor descriptions, and precision $p$. Each original or newly created tensor is tagged with its creation precision. To interpret its entry at a larger precision, evaluate it at creation precision, use its canonical integer coordinates in the basis, and then reduce if needed. For the deformation of a call, keep the same coordinate lifts as elements of $O$. Precisions will increase on every descent, so this rule is the canonical lift of the entry at the call's precision. It need not preserve operations, which is harmless: correctness of each call concerns the contraction of its specified entries.

Let $r=32,\ \eta=1/120$ and $H=\lceil s/\lfloor\sqrt{\Lambda}\rfloor\rceil$. If the call has $M\le H$ edges, enumerate its edge-bit assignments directly. At an active call at depth $d$ set
$$
 u_d=\lfloor\eta\Lambda/4^d\rfloor,\qquad
 a_d=2\sum_{j=0}^d u_j,\quad a_{-1}=0,\qquad
 B=2^{a_d},\quad D_0=r^{2a_d}.
 \tag{15}
$$
Use $a=a_d,u=u_d$ within a call. The child construction will reduce the number of edges to at most $\delta M$ with $\delta=65/1024$ and preserve the maximum degree bound. It follows inductively for active calls that $H<M\le Cs\delta^d$, so $d\le(\log_2\Lambda)/(2\log_2(1/\delta))+O(1)$. For sufficiently large $s$, uniformly at such depths,
$$
 u=(1-o(1))\eta\Lambda/4^d,\qquad \Lambda^{2/3}\le u\le\min(a,M),\qquad
 a\le(8/3)\eta\Lambda,\qquad B\le s^{1/40},\quad D_0\le s^{23/100}.
$$
Indeed $\log_2(1/\delta)>3$, so $\Lambda/4^d$ grows at least as a constant times $\Lambda^{1-1/\log_2(1/\delta)}$ with exponent strictly above $2/3$. The floors lose at most 1 and the sum of $4^{-j}$ is $4/3$. The exponent in \(D_0\) is at most \(10(8/3)\eta\Lambda=(2/9)\Lambda\), below \((23/100)\log_2 s\) eventually. The exponent in \(B\) is at most \(\Lambda/45\), below \((1/40)\log_2 s\) eventually. Thus \(D_0\Delta=o(M)\), \(BD_0=o(M)\), and \(2B\le\Delta\) eventually at active calls, with polynomial margins in \(s\). These inequalities follow from \(M>H\) and \(\Delta=\lceil s^{19/25}\rceil\). Test in particular that $u\ge2$, $2B\le\Delta$, and $M(B-1)+1\le2^e$ for interpolation. All integer parameter and feasibility tests cost polynomial time; direct summation at a call violating the tests handles finite exceptional root sizes.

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

Put \(S=\{-B,-B+1,\dots,B-1\}\) and \(\alpha=2B\). For a real row slot \(x\), let \(S_x=\{-x,\ldots,B-1-x\}\) and \(C_x(T)=\prod_{k\in S_x}(T-k)\). For each real column \(y\) in the same packet set
\[
 W_{xy}(T)=\frac{C_x(T)}{C_x'(0)(T-y+x)}. \tag{18}
\]
Cancel the factor in the denominator, since \(y-x\in S_x\). Use zero between distinct packets. At zero the matrix is the identity on real positions: the factor \(T\) cancels exactly on equal slots and gives zero otherwise. Each entry has degree at most \(B-1\).

Take independent bits $Y$ and $X$ at the real row and column ports, respectively. Let $A(Y)$ and $B_1(X)$ be the corresponding products of lifted tensor entries. Put $l_0(z)=1-z,\ l_1(z)=z$. Define the polynomial
$$
 F(T)=\sum_{X,Y\in\{0,1\}^M} A(Y)B_1(X)
             \prod_{\text{row slots }x} l_{Y_x}\big((W(T)X)_x\big).
 \tag{19}
$$
A port index in (19) includes its packet. The degree is at most $M(B-1)$. At zero, $l_{Y_x}(X_x)=[Y_x=X_x]$, so $F(0)$ is the contraction of the lifts. Its residue modulo $2^p$ is the desired contraction of the call.

For \(t\in S\) there is one \(q\in S_x\) congruent to \(t\bmod B\). For \(k\ne q\) in \(S_x\), \(v_2(t-k)=v_2(q-k)<a\). These valuations form the same multiset as the valuations of nonzero \(k\in S_x\): both use all nonzero residues modulo \(B\), whose valuations are determined by the residues. The corresponding powers of two divide the factors \(t-k+\alpha z\) coefficientwise and cancel the power of two in \(C_x'(0)\). The remaining factor \(t-q+\alpha z\) is divisible by \(B\). Hence \(C_x(t+\alpha z)/C_x'(0)\) is divisible by \(2^a\). If the denominator factor in (18) is the factor for \(q\), its cancellation still leaves every factor counted against \(C_x'(0)\). Otherwise the power \(2^a\) restores the loss of removing a factor of valuation below \(a\). Thus \(W_{xy}(t+\alpha z)\) and \(F(t+\alpha z)\) have integral coefficients in \(O\). These polynomials can be evaluated modulo a chosen precision after factoring known powers of two and inverting the odd part of \(C_x'(0)\).

## 5. Recovering the contraction from tapered local data

For an active call with $u\ge2$ let $h=\lceil M/(2(u-1))\rceil$. For $t\in S\setminus\{0\}$ with $i=v_2(t)$ put $m_t=m(i)=h\max(0,u-i)$, $D_t=B/2^i$. Use only nodes with $m_t>0$. Define their working precisions
$$
 p_t=p+6hD_t+4M(a+1).
 \tag{20}
$$
We prove that $F(0)\bmod 2^p$ follows from the first $m_t$ coefficients of each $F(t+\alpha z)\bmod 2^{p_t}$. There are $B/2^i$ nonzero nodes of valuation $i$ for $0\le i<u$. Thus the sum of multiplicities is $Bh\sum_{i=0}^{u-1}(u-i)/2^i=Bh(2u-2+2^{1-u})\ge MB>M(B-1)$. As $u$ tends uniformly to infinity and $u/M$ tends to zero on active paths, $h=(1+o(1))M/(2u)$, and in particular $m_t\le4M$ eventually. Set
$$
 E_t(T)=\prod_{q\in S\setminus\{0,t\}}
                   ((T-q)/(t-q))^{m_q}.
$$
Over the rational coefficient algebra we have an interpolation identity
$$
 F(0)=\sum_{t:m_t>0} E_t(0)
 \left[\frac{F(t+\alpha z)}{E_t(t+\alpha z)}\right]_{<m_t}
       \bigg|_{z=-t/\alpha}.
 \tag{21}
$$
To verify it, replace zero by an indeterminate $T$ at $E_t(0)$ and put $z=(T-t)/\alpha$. Each term agrees with $F$ through its own jet modulo $(T-t)^{m_t}$ and is zero modulo $(T-q)^{m_q}$ at each other node. The factors at distinct nodes are coprime, because their difference is a nonzero rational unit. The total degree on both sides is below the sum of multiplicities, so the difference vanishes. This proves (21) even if the rational coefficient algebra is considered only as a vector space over $\mathbb Q$.

The local expansion $E_t(t+\alpha z)$ has constant coefficient 1 and integral coefficients, as it is a product of powers of $1+\alpha z/(t-q)$ with $v_2(t-q)\le a$. Its reciprocal jet is computed via formal multiplication by successive coefficients, using only integral operations. For the multiplier in (21) one has
$$
 v_2(E_t(0))=
 D_t\sum_{j=1}^{a-i}\frac{j}{2^j}\bigl(m(i+j)-m(i)\bigr)
 \ \ge -6hD_t.
 \tag{22}
$$
Indeed the valuation is the sum over $q\ne0,t$ of $m_q(v_2(q)-v_2(t-q))$. When $v_2(q)<i$ the difference is zero. When $v_2(q)=i+j$ for $j>0$ the difference is $j$; the complete residue grid gives $D_t/2^j$ of these points. When $v_2(t-q)=i+j$ for $j>0$, there are equally many points, all of valuation $i$, and the difference is $-j$. This exhausts the nonzero contributions and gives the equality. The taper yields $m(i+j)-m(i)\ge-hj$. The geometric series and twice differentiating its finite-power limit give $\sum_{j\ge1}j^2/2^j=6$, proving the bound. Substituting $-t/\alpha$ into a jet of degree less than $m_t\le4M$ can lose at most another $4M(a+1)$ bits of precision. Hence (20) suffices to recover (21) modulo $2^p$; any coefficientwise errors are in $2^p O$ after multiplying each term. To do this exactly, choose arbitrary canonical residues of all jet coefficients, multiply them by the rational scalars $E_t(0)(-t/\alpha)^k$, and sum. These rationals are products and quotients of polynomially many factors of $O(a+1)$ bits, since $m_t\le4M$, the grid size is $2B$, and $M,B$ are polynomial in $s$. A product of the polynomially many denominators has polynomial bit length and is a sufficient common denominator. The sum is integral in $O$ since it differs from $F(0)$ by an element of $2^p O$. Reduce its coordinates after cancellation.

To get the local coefficients, use $M(B-1)+1$ of the residue lifts from Section 2 and interpolate $F(t+\alpha z)$ modulo $2^{p_t}$; this many nodes are available since the degree bound is below $s^4$ for large $s$. The next section computes the values by recursion. On any path, the precision of a call at depth $d$ satisfies
$$
 p\ \le\ s\,\Lambda^{O(1)}2^{a_{d-1}},\qquad
 p_t=O(MD_t/u)\quad\text{at all its active }t.
 \tag{23}
$$
For the first inequality, each earlier increment in (20) has $M\le Cs$, $D_t\le 2^{a_j}$, and $a_j,u_j\le\Lambda$. There are $O(\log\Lambda)$ earlier active calls and the sequence $a_j$ is increasing. This plus the initial $p_0\le Cs$ proves it. For the second, $i<u$ and $D_t\ge2^{a_d-u}=2^{a_{d-1}+u}$. Thus $p/(MD_t/u)$ is bounded by $(s/M)\Lambda^{O(1)}u\,2^{-u}$, tending to zero since $M>H$ and $u\ge\Lambda^{2/3}$. The term $4M(a+1)$ is $o(M D_t/u)$, since $(a+1)u/2^u\to0$ uniformly by $u\ge\Lambda^{2/3}$ and $a=O(\Lambda)$. The remaining term is \((3+o(1))MD_t/u\), so \(p_t=(3+o(1))MD_t/u\) uniformly. In particular all precisions are polynomial in $s$.

## 6. Evaluating one local polynomial value

Fix \(t\) with \(m_t>0\) and one residue lift \(\zeta\), set \(T=t+\alpha\zeta\), \(i=v_2(t)<u\), and \(D=D_t\). A vertex is in the group given by its label in coordinate \(i\). Include every same-group entry in the local part of the row form, evaluated exactly modulo \(2^{p_t}\). Packets with equal symbols at coordinate \(i\) have only such entries.

In a packet with differing symbols, split the columns into tiles \(y=y_0+S_0j\), with \(S_0=2^{i+1}\), \(0\le y_0<S_0\). The group is constant within a tile. If row \(x\) is outside this group, \(x\) and \(y_0\) have the same bit \(i\). Then \(v_2(t-y_0+x)\le i\): otherwise adding \(t\) to \(x\) modulo \(2^{i+1}\) would give \(y_0\), which would flip bit \(i\). Write the off-group entry for that row and tile as \(f(j)=K/(A-S_0j)\), with \(K=C_x(T)/C_x'(0)\) and \(A=T-y_0+x\). These fractions are defined by factoring the same scalar power of two, at most \(2^i\), out of every denominator, leaving factors invertible at every required residue precision. The numerator has valuation at least \(a\ge i+1\).

Let \(\Delta_j\) denote forward difference in \(j\), without overloading the graph-degree parameter. There is an exact formula
\[
 \Delta_j^b f(j)=
 \frac{KS_0^b b!}{\prod_{k=0}^b (A-S_0(j+k))}. \tag{24}
\]
The case \(b=0\) holds by definition. For the induction, the difference of the fractions at \(j+1\) and \(j\) gives numerator factor \((b+1)S_0\) after taking the common denominator. Thus each difference at zero is divisible by \(2^{w_b}\), for \(w_b=b+1+v_2(b!)\). Newton's identity \(f(j)=\sum_{b=0}^j\binom{j}{b}\Delta_j^bf(0)\) follows by expanding each difference as the alternating binomial sum of \(f(k)\), and then using \((1-1)^{j-k}\). So one variable in each tile and index \(b\) represents \(\sum_{y\text{ real in tile}}\binom{j}{b}X_y\), with out-of-range binomials zero. Include only \(b\) no greater than the largest tile offset and \(w_b<p_t\). When a scalar division removes powers of two in (24), evaluate the numerator at working precision plus the sum of the removed valuations before cancellation; that extra precision is polynomial in \(s\). The variable is sourced in the column group and used only by rows in the other group of that packet. Its coefficient is the difference (24) at zero for that row and tile, computable by unit inversions and integer powers of two. Each row form is affine in the external variables, with a local part depending on retained bits.

For any \(b\) there are at most \(2(1+o(1))M/D\) variables, since each packet has at most \(2^{i+1}\) tiles and there are at most \((1+o(1))M/B\) packets. Coefficient divisibility permits only exponent tuples of total weight below \(p_t\). Their count has natural logarithm at most
\[
 \theta p_t+(2+o(1))(M/D)
                 \sum_{b\ge0}-\ln(1-e^{-\theta w_b})
\]
for \(\theta>0\), by the product of geometric generating series. For \(\theta\to0\) the sum is at most \((1+o(1))Z/(2\theta)\), where \(Z=\sum_{k\ge1} k^{-2}\). Indeed, \(v_2(b!)=\sum_{k\ge1}\lfloor b/2^k\rfloor=b-s_2(b)\), where \(s_2(b)\) is the binary digit sum. For any fixed \(\varepsilon>0\), all sufficiently large \(b\) have \(w_b\ge(2-\varepsilon)(b+1)\). Bound that tail by the infinite series with weights \((2-\varepsilon)(b+1)\). It is at most \(Z/((2-\varepsilon)\theta)\), by expanding the negative logarithm and using \(e^z-1\ge z\) for \(z=(2-\varepsilon)\theta k\). The finitely many other terms are \(O_\varepsilon(\log(1/\theta))\). Take the limsup after multiplying by \(2\theta\), then let \(\varepsilon\to0\).

Take \(\theta=\sqrt{(Z M)/(D p_t)}\) in this analysis. This tends uniformly to zero, since \(p_t=(3+o(1))MD/u\), \(D\ge 2^u\) and \(u\) tends uniformly to infinity. The count's natural logarithm is therefore at most \((2\sqrt{3Z}+o(1))M/\sqrt u\). The enumeration itself uses only integer weights and bounds: order the variables and choose exponents within the remaining weight budget. Every visited partial tuple extends by zeroes, so the number of visited states is polynomial in \(s\) per full tuple. All variable counts, bit lengths and the cost of each extension are polynomial in \(s\).

For each tuple and every group construct one child graph at precision $p_t$. Retain all existing vertices of that group on one side. They keep their original descriptions and coordinate lifts. On the opposite side create one vertex per relevant packet, connected to every retained real port of that packet. A packet entry takes the corresponding $X,Y$ indices. Form the product of the affine row factors for the packet's retained rows, using the coefficients in (24) where applicable, and extract the coefficient of its targeted variables with their prescribed exponents. Multiply this by the powers assigned by $\beta$ to all variables sourced in the packet's retained column group, substituting their linear forms in $X$. An empty row product equals 1, so a positive requested exponent there gives zero. A tile with no real columns has the zero linear form, with zeroth power 1. These conventions can also be implemented by isolated scalar packet tensors for any group that has no ports in a packet but a requested nonzero exponent affecting it.

For clarity, in (19) take the coefficient of each fixed tuple before substituting its variables. Each formal variable has a unique packet and target group, so coefficient extraction separates into the row products over packet and target group. After substitution, each power of a variable is a function of the bits of its source group and packet. Thus the original sum over $X,Y$ factors, for that tuple, as the product of the $r$ child contractions. Summing over the permitted tuples gives exactly $F(t+\alpha\zeta)\bmod 2^{p_t}$. Old vertex degrees are unchanged, and new vertices have at most $2B\le\Delta$ ports. By the port bound from packing, each child has at most $(1+o(1))M/16$ and also at most $\delta M$ edges. This proves the contraction invariant asserted in Section 2.

The entry routine for one new packet uses at most $B$ affine row factors, each with polynomially many summands. Enumerate choices of one summand per factor, and accumulate those whose exponents give the requested coefficient. This takes $\exp(O(B\log s))$ time and polynomial bit space; compute powers of sourced forms by repeated squaring. Every new tensor's stored description contains its own packet information, tuple, interpolation data and creation precision. Its entry routine depends only on that stored data and the given port bits. Retained old tensors evaluate at their own creation precisions and use their canonical lifts, so entry routines do not call one another along the recursion. The total size of new descriptions along a path is polynomial in $s$, since the depth is $O(\log\Lambda)$ and each call uses polynomially many vertices and stored data. Thus every entry evaluation at every precision has time at most $\exp(O(s^{9/10}))$, since $B\le s^{1/40}$.

## 7. Total runtime and realization in TM2

At the leaves the direct contraction is correct by its definition. At an active call the child identity computes the exact local values at their precisions, Lagrange interpolation recovers the jets, and (21) recovers the desired contraction. This yields correctness of all calls by induction. The root inputs have entries in the constant coordinate subring, and the contraction is a sum of products of these entries, so its final constant coordinate gives the desired base ring answer.

The number of interpolation nodes and residue lifts at a call is polynomial in $s$. Including all groups for every surviving tuple, the number of children of a call at depth $d$ is at most
$$
 s^{O(1)}
 \exp\!\left(O\!\left(\frac{s}{\sqrt{\Lambda}}
                         (2\delta)^d\right)\right)
$$
by $u=\Theta(\Lambda/4^d)$ and $M\le Cs\delta^d$. The products of these bounds along a path are at most $\exp(O(s/\sqrt{\Lambda}+\Lambda\log(\Lambda+2)))$ because the exponent terms sum geometrically; summing over the $O(\log\Lambda)$ possible depths leaves the same asymptotic bound. At a leaf there are at most $2^H$ assignments, each using polynomially many entry evaluations, so its cost is $\exp(O(H+s^{9/10}))=\exp(O(s/\sqrt{\Lambda}))$. All other packing, interpolation, coefficient recovery and list operations at a call take polynomial time per produced term, plus entry costs when needed. Multiplying the count of calls by the maximal costs gives $2^{O(s/\sqrt{\log(s+2)})}$. Description lengths and ring precisions throughout were polynomial in $s$. A depth-first traversal can store one partial sum per interpolation point, one current tuple and group product for its current value, and the data on the current path, all of polynomial size. Only the time estimate is used in our factoring claim.

For the application set \(s=n+2\), \(p_0=n+1\). The Section 1 graphs have degrees \(O(n^{151/200}\sqrt{\log(n+2)})\), eventually below \(\lceil s^{19/25}\rceil\), and \(M\le(6+o(1))n\) edges. Use trial division for computed cases violating the bound \(M\le 7s\) or the required degree or graph conditions. All such cases are in a finite range. The number of slices over all prefix queries adds only a polynomial factor.

The natural log of the tuple count at depth \(d\) is at most \((2\sqrt{3Z}+o(1))M/\sqrt u\). The uniform estimates are \(u=(1+o(1))\Lambda/(120\cdot4^d)\) and \(M\le(6+o(1))n((1+o(1))/16)^d\), where the errors in the depth factors may be bounded by the same fixed-in-\(d\) quantities tending to zero with \(s\). After converting to base two, the geometric sum of the log branching bounds along a path is at most
\[
 \left(\frac{2\sqrt{3Z}\sqrt{120}\cdot6}{\ln 2}\cdot\frac87+o(1)\right)
 \frac{n}{\sqrt{\Lambda}}.
\]
Here the ratio is eventually bounded away from 1 and tends to \(1/8\). The bound \(Z<1.65\) follows by summing the first 20 terms and bounding the rest by \(1/20\), and \(\ln 2>.693\) follows from the first three terms of \(2\sum_{j\ge0}3^{-2j-1}/(2j+1)\), obtained by integrating the series for \(2/(1-x^2)\) to \(x=1/3\). Squaring and using these rational bounds puts the leading coefficient below 483. The depth factor and polynomial branching factors add \(O(\Lambda\log(\Lambda+2))\) to the logarithm. Leaf enumeration adds at most \(H=(1+o(1))n/\sqrt{\Lambda}\) bits to it. The remaining per-entry work and polynomial work per call contribute \(o(n/\sqrt{\Lambda})\) in the logarithm, since the per-entry bound is \(\exp(O(s^{9/10}))\).

Use the depth-first polynomial-space implementation described above. On a fixed number of work tapes, store keys, current records, and field coordinates as binary strings with finite separators. Every access can scan the whole polynomial-size storage area, so the overhead per operation is a fixed polynomial in $s$. Discard a child's records after obtaining its answer, retaining only the parent data and the child's residue. Arithmetic on polynomial-length words and the bounded-cost TM2 simulation below introduce factors polynomial in $s$, whose logarithms are $o(s/\sqrt{\Lambda})$. With $s=n+2=(1+o(1))n$ and $\Lambda\ge L(n)$, the displayed bound plus all overhead is eventually below $512n/\sqrt{L(n)}$ in base-two logarithms. Enlarge the multiplicative constant for the finite exceptional sizes.

For the exact Mathlib model, simulate each work tape using two stacks over its finite alphabet. One stack has the symbols left of its head, nearest first. The other has the current and rightward symbols, also nearest first. Missing symbols are blanks. A tape transition reads the top symbols, writes the new top, and transfers one symbol between the stacks for each head motion. Every such transition uses a bounded finite sequence of Mathlib TM2 push, pop, peek, load, branch and goto instructions, with finite internal state holding the temporary symbols and control. The stack representation and the simulated tape configuration agree inductively. The start and output stacks use the Boolean alphabet and identity alphabet equivalences. Read the initial encodeNat bits by popping, preserving their least-significant-first order; $0$ is encoded by the empty list. Return 2 and 1 on the special inputs. For the ordinary output compute the canonical binary representation and push its bits most-significant first so the stack list is least-significant first without leading zero padding. Clear every other stack and reset the internal state to its initial value before halt, producing exactly Mathlib's haltList. Each simulated work-tape transition uses a constant number of stack-machine steps, and final cleanup is polynomial in the occupied space. The numeric estimate above absorbs these costs. The same finite program serves all input lengths. Its time function can be the maximum actual steps over canonical inputs of that length, or zero for a length with no such inputs. This yields the stated fixed-coefficient TM2ComputableInTime bound for Nat.minFac.

## 8. Strict comparison with the accepted level-3 bound

The accepted result 24fc4739-7b64-40d2-869f-b251f6e412b5 has exact bound $2^{O(n/L(n)^\gamma)}$ where $\gamma=\gamma_3=\log_2(12/11)/2$. The exponent coefficient in that class is arbitrary. Since $1<12/11<2$, $0<\gamma_3<1/2$. Hence $n/\sqrt{L(n)}=o(n/L(n)^{\gamma_3})$, and the new class is contained in the level-3 class. Take $g(n)=2^{n/L(n)^{\gamma_3}}$, which belongs to that earlier class. For each $f$ in the new class, some constant $A>0$ satisfies $f(n)/g(n)\le A2^{512n/\sqrt{L(n)}-n/L(n)^{\gamma_3}}$ for all large $n$. The exponent is eventually at most $-n/(2L(n)^{\gamma_3})$, which tends to minus infinity. Thus this one witness has a strict gap from every function in the new class.
