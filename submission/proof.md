# An explicit exponent for deterministic factoring

Let $L(n)=\log_2(n+2)$, with $n$ the input length under Computability.encodeNat. We show that a single deterministic finite-alphabet Mathlib TM2 computes Nat.minFac on every natural input in time $O(2^{2^{31} n/\sqrt{L(n)}})$. The encodings are both Computability.encodeNat. Here the exponent coefficient is the fixed integer $2^{31}$, and the leading multiplicative constant is unrestricted. All logs have base 2 except the natural logarithm $\ln$.

Joseph M. Shunia's *An Improved Subexponential Bound for Deterministic Integer Factorization* (Hexagon 2610.00711v1) gives the square-root-log rate with an unspecified exponent coefficient by combining the Fourier multiplication reduction with the contraction algorithm of Appendix D of OpenAI's *The Exponential Time Hypothesis is False* (25 October 2026 revision). We provide a proof specialized to exact smallest-factor computation on TM2. The contraction algorithm and its nonstandard estimates are proved here for the specific coefficient rings needed in the application.

## 1. From a divisor-prefix query to a small-interaction network

For $N\ge2$ of length $n$, use $n$-bit fixed-width words for potential divisors. For each trial high-bit prefix, count pairs $0\le x,y<2^n$ with $xy=N$ and $x$ having that prefix. There is precisely one $y$ for each matching divisor. Subtract the known contribution of 1 if its word has the prefix. To find the least divisor greater than 1, try 0 at each next high-bit position and retain it exactly when the count after subtraction is positive. At the start $N$ is a witness, and at each stage a positive count ensures at least one extension. Numeric and lexicographic orders coincide for fixed-width words. The least divisor greater than 1 is prime, since any proper factor greater than 1 of a composite divisor also divides $N$. Handle $N=0,1$ separately by returning 2 and 1.

A Boolean tensor network has a multigraph with one Boolean variable on each edge and a predicate at each vertex, given its ordered list of incident bits. Its value is the number of edge assignments that pass all predicates. Distinct parallel edges have distinct arguments. We use the count ring $\mathcal R=\mathbb Z/(2^{n+1})\mathbb Z$. Its canonical residue is the exact count, since a divisor query counts at most $2^n$ pairs.

We construct gates of total incident width $O(n)$, with large gates in $O(n^{1/4})$-sized collections. Let $A$ be the least power of two at least 2 with $A^4/2\ge n$, set $J=A^2$ and let $B=2^J$ be a digit base. The two inputs have $J/2$ potentially nonzero digits and are padded with zero digits to length $J$. On the $J/2$ digits enforce the $n$-bit limits and the divisor's trial prefix bit-by-bit locally. For the convolution use $\mathcal S=\mathbb Z/(2^{4J}+1)\mathbb Z$, a different ring from $\mathcal R$, and $\omega=2^8$ in $\mathcal S$. We have $\omega^J=1$ and $\omega^{J/2}=-1$. If $0<a<J$, write $a=2^v u$ with $u$ odd. Shifting the sum $\sum_{j<J}\omega^{aj}$ cyclically by $J/2^{v+1}$ multiplies it by $-1$, so this sum is zero because 2 is a unit. The same identity holds for $\omega^{-1}$. The unnormalized transforms with $\omega,\omega^{-1}$ therefore multiply to $J$ times the identity by expanding the sums; $J$, a power of 2, is invertible. If $\widehat x_k=\sum_j x_j\omega^{jk}$ and $\widehat y_k=\sum_j y_j\omega^{jk}$, the inverse transform of $\widehat x_k\widehat y_k$ equals the cyclic convolution by expanding the two sums and applying the same orthogonality identity. Both inputs vanish above index $J/2-1$, so their ordinary convolution already fits in $J$ coefficients. Each ordinary nonnegative convolution coefficient is at most $J(B-1)^2<2^{4J}$. It is thus recovered as the canonical residue.

Each transform uses two layers of $A$ gates with $A$ fields per gate. Write $j=r+As,\ k=u+Av$ with all four indices in $[0,A)$. Then $\omega^{jk}=\omega^{ru}(\omega^A)^{us+rv}$. One gate for each $r$ forms the sums in $s$ for all $u$ and applies $\omega^{ru}$. One gate for each $u$ receives one field from each $r$ and takes the sums in $r$ for all $v$. This gives exactly the stated transform. Use this layout for each forward transform and for the inverse with $\omega^{-1}$ and final multiplication by $J^{-1}$. Place $A$ gates between forward and inverse transforms, each doing $A$ pointwise multiplications, with the wire from each output $u+Av$ going to its appropriate inverse input. The first gates of the forward transforms hold the corresponding operand digits as their free fields, apply the bit constraints above, and have no input wires. All arithmetic inside a gate involves only polynomially many operations on $O(J)$-bit residues. Roots, inverse $J$ and all wire endpoints can be computed from $A$ using modular multiplication and the explicit inverse of 2.

Put one carry gate at each index $j<J$, with the coefficient and incoming carry as its setting fields, a local check that $(c_j+\mathrm{coeff}_j)\bmod B$ is digit $j$ of $N$, and outgoing carry $\lfloor(c_j+\mathrm{coeff}_j)/B\rfloor$. The initial carry is zero and the final carry must be zero. In the correct setting each carry is less than $2^{4J}$ by induction. If $c_j,\mathrm{coeff}_j<2^{4J}$ then their sum divided by $B\ge 2$ is less than $2^{4J}$. One may enforce these bounds in the unary weights. Carry propagation represents the exact integer $\sum_j\mathrm{coeff}_j B^j$, as follows by telescoping $c_j+\mathrm{coeff}_j=(\text{digit }j)+B c_{j+1}$ after multiplication by $B^j$ and summation. Thus the digit checks and final carry check are equivalent to the product $N$. In all computational gates a setting consists of the incoming fields and any free input digit fields. Outgoing fields are deterministic functions and unary checks reject invalid encodings. The directed wires go forward through the transform and carry stages. For any choices of operand digits there is precisely one assignment of all input fields obeying the wires, by evaluation in forward order. It has weight 1 exactly when the prescribed constraints hold. Therefore the value of the network is the desired count in $\mathcal R$.

To make this a Boolean tensor graph, give each wire field one edge per bit, add a separate leaf with predicate 1 and one edge for each free digit bit, and use a predicate at each gate that checks incoming field encodings, its outgoing computed fields, and the local constraints. The same acyclic uniqueness proof applies. Each collection of transform or pointwise gates has $A$ members, with $O(AJ)$ incident bits per gate. There are $J$ carry gates with $O(J)$ incident bits each. Together with the free digit ports there are $O(A^2J+J^2)=O(n)$ edges and maximum degree $O(AJ)=O(n^{3/4})$. The network description, construction, and evaluating any one predicate all have polynomial bit cost. Subdivide every original bit-edge with a new vertex whose two-bit predicate is equality. The graph is then bipartite, and each old satisfying assignment has exactly one extension, enforcing the same bit on both subdivided edges. Edge count doubles and maximum degree increases at most to 2 if it was smaller.

## 2. Contraction goal and choice of parameters

We need a deterministic algorithm for a bipartite Boolean tensor network with at most $Cs$ edges, maximum degree at most $\Delta=\lceil s^{9/10}\rceil$, and polynomially many vertices and bits of description. Here $C$ is fixed and $s$ is an integer size parameter. Its vertex entries are binary predicates or residues at precision $p_0\le Cs$; computing an original entry takes polynomial time in $s$. Our claim for this network is an output in $\mathbb Z/(2^{p_0})\mathbb Z$, in $2^{O(s/\sqrt{\log(s+2)})}$ bit operations. Later calls create new tensors as specified below.

Put $\Lambda=\lceil\log_2 s\rceil,\ e=4\Lambda$. Pick a monic degree-$e$ binary polynomial irreducible over $\mathbb F_2$ by trying all $2^e$ polynomials and testing divisibility by all monic binary polynomials of degrees 1 through $\lfloor e/2\rfloor$. The work is polynomial in $s$. Existence follows by splitting $X^{2^e}-X$ over $\mathbb F_2$. Its roots form a field of size $2^e$, since the polynomial has distinct roots and the root set is closed under addition, multiplication and nonzero inverses. The field generated by an element has degree $d\mid e$. For each possible $d$, its elements are among the $2^d$ roots of $X^{2^d}-X$. The sum of these bounds for $1\le d\le e/2$ is less than $2^e$; thus some element has degree $e$, giving an irreducible polynomial. Use the chosen polynomial's $0,1$ coefficients in the monic rational polynomial $f$.

Let $O=\mathbb Z_{(2)}[U]/(f)$, where $\mathbb Z_{(2)}$ is the ring of rationals of odd denominator. All coordinates use $1,U,\dots,U^{e-1}$. Let $O_p=O/(2^p)$, and use $\mathbb Q[U]/(f)$ for temporary rational expressions. In $O_p$ the coordinates are represented by their least nonnegative integer residues. An element with nonzero image in $O_1=\mathbb F_{2^e}$ has an inverse in each $O_p$: compute its inverse modulo 2 by polynomial division and lift via $z\gets z(2-xz)$, which squares the error $1-xz$. Polynomial multiplication, monic reduction and this lifting have bit complexity polynomial in $s,p$. Binary-coordinate representatives of the field elements yield up to $2^e$ interpolation nodes with invertible pairwise differences. Arbitrary degree-$D$ polynomials over $O_p$ with $D+1\le 2^e$ are recovered from that many values by the usual Lagrange basis, since each difference is a unit. Equivalently its evaluation matrix is Vandermonde with unit determinant.

A contraction call receives a graph, tensor descriptions, and precision $p$. Each original or newly created tensor is tagged with its creation precision. To interpret its entry at a larger precision, evaluate it at creation precision, use its canonical integer coordinates in the basis, and then reduce if needed. For the deformation of a call, keep the same coordinate lifts as elements of $O$. Precisions will increase on every descent, so this rule is the canonical lift of the entry at the call's precision. It need not preserve operations, which is harmless: correctness of each call concerns the contraction of its specified entries.

Let $r=64,\ \eta=1/(128\cdot1024)$ and $H=\lceil s/\lfloor\sqrt{\Lambda}\rfloor\rceil$. If the call has $M\le H$ edges, enumerate its edge-bit assignments directly. At an active call at depth $d$ set
$$
 u_d=\lfloor\eta\Lambda/2^d\rfloor,\qquad
 a_d=2\sum_{j=0}^d u_j,\quad a_{-1}=0,\qquad
 B=2^{a_d},\quad D_0=r^{2a_d}.
 \tag{15}
$$
Use $a=a_d,u=u_d$ within a call. The child construction will reduce the number of edges to less than $M/8$ and preserve the maximum degree bound. It follows inductively for active calls that $H<M\le Cs8^{-d}$, so $d\le(\log_2\Lambda)/6+O(1)$. For sufficiently large $s$, uniformly at such depths,
$$
 u=\Theta(\Lambda/2^d),\qquad \Lambda^{4/5}\le u\le\min(a,M),\qquad
 a\le4\eta\Lambda,\qquad B,D_0\le s^{1/1000}.
$$
Indeed $\Lambda/2^d$ is bounded below by a constant multiple of $\Lambda^{5/6}$, the floors lose at most 1, and $2\log_2 r=12$ times $4\eta$ is below $1/1000$. In particular
$$
 M\ge 2D_0^2\Delta,\qquad M\ge BD_0,\qquad 2B\le\Delta .
 \tag{16}
$$
The right-hand sides in the first two inequalities are $O(s^{9/10+2/1000})$ and $O(s^{2/1000})$, both $o(H)$. All these integer parameter and feasibility tests are computable with polynomial bit cost. At a call where the required tests fail, direct summation still gives the correct answer. For sufficiently large $s$, they will never fail along a path satisfying the contraction invariant, as shown by the bounds below. Thus this fallback affects only a finite range of root sizes.

## 3. Packing the edges by vertex labels and slot numbers

Label vertices on both bipartite sides by vectors in $\{1,\dots,r\}^a$. Each ordered row-label and column-label pair is a class of edges, among $D_0=r^{2a}$ possible classes. Write $X_\rho$ for each class's load. There is a polynomial-time choice of labels with
$$
 \sum_\rho (X_\rho-M/D_0)^2\le 2M\Delta .
 \tag{17}
$$
To prove it, assign labels independently and uniformly for the existence calculation. The expected left side is the sum over ordered pairs of edges of their probabilities of landing in the same class minus $1/D_0$. Disjoint edge pairs have independent labels and contribute zero. For each first edge at most $2\Delta$ edges meet either endpoint, including itself, and each such contribution is at most 1. Now fix the vertices' labels one at a time, preferring a choice that does not increase the conditional expectation. The current conditional expectation is an average over the next label. For each candidate label it is computable exactly in polynomial time by considering all edge pairs: at most four vertex labels occur in one pair, so enumerate the unfixed labels on those vertices. The number $r^a$ of possible labels is polynomial in $s$ and all counts and rational arithmetic have polynomial bit length. This gives (17) deterministically.

Pad each class to the same load $J_{\rm pad}$ by unused slots, taking the largest load rounded up to a multiple of $B$. Equations (16)–(17) give
$$
 J_{\rm pad}\le M/D_0+\sqrt{2M\Delta}+B\le3M/D_0.
$$
Group the ordered pair classes by their coordinatewise unordered pairs of symbols. If $a'$ coordinates have differing symbols, there are $2^{a'}$ orientations and hence that many padded ordered classes for this unordered description. Assemble packets of $B$ slots by taking $2^{a-a'}$ slots from every orientation class per packet. This uses all padded slots. Number slots $0,\dots,B-1$ so that bit $i$ specifies the orientation at each unequal coordinate and is a free copy bit at each equal coordinate. At unequal coordinates, bit zero assigns the smaller symbol to the row side, and bit one assigns it to the column side. A real edge occupies the same slot at its two ports. There are at most $3M/B$ packets. At every coordinate and every symbol, at most $3M/r$ real ports on each side belong to vertices carrying that symbol: on the padded list the count is exactly $J_{\rm pad}D_0/r$. All operations here use polynomial-sized lists.

## 4. Deforming the wire equalities

Put $S=\{-B,-B+1,\dots,B-1\}$, $C(T)=\prod_{j\in S}(T-j)$, and $\alpha=2B$. For real row slot $x$ and column slot $y$ in the same packet let
$$
 W_{xy}(T)=\frac{C(T)}{C'(0)(T-y+x)}.
 \tag{18}
$$
Cancel the factor in the denominator first, since $y-x\in S$. Use zero between different packets. At $T=0$ the matrix is the identity on real edge positions, because the factor $T$ cancels exactly on equal slots and gives zero at the others.

Take independent bits $Y$ and $X$ at the real row and column ports, respectively. Let $A(Y)$ and $B_1(X)$ be the corresponding products of lifted tensor entries. Put $l_0(z)=1-z,\ l_1(z)=z$. Define the polynomial
$$
 F(T)=\sum_{X,Y\in\{0,1\}^M} A(Y)B_1(X)
             \prod_{\text{row slots }x} l_{Y_x}\big((W(T)X)_x\big).
 \tag{19}
$$
A port index in (19) includes its packet. The degree is at most $M(2B-1)$. At zero, $l_{Y_x}(X_x)=[Y_x=X_x]$, so $F(0)$ is the contraction of the lifts. Its residue modulo $2^p$ is the desired contraction of the call.

For each $t\in S$, all coefficients of $W_{xy}(t+\alpha z)$ are integral in $O$. In fact $S$ is a complete residue system modulo $2B=2^{a+1}$, and the nonzero differences $t-j$, $j\ne t$ in $S$, have the same distribution of 2-adic valuations for every $t$, all at most $a$. Thus $C'(0)$ and $C'(t)$ have the same power of 2. Write $C(t+\alpha z)$ as $\alpha z\prod_{j\ne t}(t-j+\alpha z)$. For $j\ne t$, each factor is coefficientwise divisible by $2^{v_2(t-j)}$. Canceling those powers against $C'(0)$ shows that $C(t+\alpha z)/C'(0)$ is divisible by $2^{a+1}$. If the factor removed in (18) is $\alpha z$, the other powers cancel the denominator exactly. Otherwise the factor removed would have contributed $v_2(t-y+x)\le a$, and the remaining $\alpha z$ makes up this loss. This proves integrality and the same for $F(t+\alpha z)$. All displayed factors divided by their known powers of two have integral coefficients, and the odd denominator part is a unit; evaluating the resulting polynomials modulo a chosen precision costs polynomially many operations.

## 5. Recovering the contraction from tapered local data

For an active call let $h=\lceil 3M/u\rceil$. For $t\in S\setminus\{0\}$ with $i=v_2(t)$ put $m_t=m(i)=h\max(0,u-i)$, $D_t=B/2^i$. Use only nodes with $m_t>0$. Define their working precisions
$$
 p_t=p+8hD_t+8M(a+1).
 \tag{20}
$$
We prove that $F(0)\bmod 2^p$ follows from the first $m_t$ coefficients of each $F(t+\alpha z)\bmod 2^{p_t}$. There are $B$ odd integers in $S$, each with multiplicity $hu$, so the sum of multiplicities is at least $3MB>M(2B-1)$. Also $h\le4M/u$, so $m_t\le4M$. Set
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

To get the local coefficients, use $M(2B-1)+1$ of the residue lifts from Section 2 and interpolate $F(t+\alpha z)$ modulo $2^{p_t}$; this many nodes are available since the degree bound is below $s^4$ for large $s$. The next section computes the values by recursion. On any path, the precision of a call at depth $d$ satisfies
$$
 p\ \le\ s\,\Lambda^{O(1)}2^{a_{d-1}},\qquad
 p_t=O(MD_t/u)\quad\text{at all its active }t.
 \tag{23}
$$
For the first inequality, each earlier increment in (20) has $M\le Cs$, $D_t\le 2^{a_j}$, and $a_j,u_j\le\Lambda$. There are $O(\log\Lambda)$ earlier active calls and the sequence $a_j$ is increasing. This plus the initial $p_0\le Cs$ proves it. For the second, $i<u$ and $D_t\ge2^{a_d-u}=2^{a_{d-1}+u}$. Thus $p/(MD_t/u)$ is bounded by $(s/M)\Lambda^{O(1)}u\,2^{-u}$, tending to zero since $M>H$ and $u\ge\Lambda^{4/5}$. The term $8M(a+1)$ is also $O(M D_t/u)$, as $D_t\ge2^u$ and $a=O(\Lambda)$. The remaining term has the bound since $h\le4M/u$. In particular all precisions are polynomial in $s$.

## 6. Evaluating one local polynomial value

Fix $t$ with $m_t>0$ and one residue lift $\zeta$. Put $T=t+\alpha\zeta,\ i=v_2(t)<u,\ D=D_t$ and work modulo $2^{p_t}$. Put each vertex into the group named by its label in coordinate $i$. A row port and a column port in the same group contribute their exact matrix entry $W_{xy}(T)$ to the local part of the row form. At $T=t$, a nonzero entry requires $y-x=t$, and addition by $t$ flips bit $i$. If a packet has two differing symbols at coordinate $i$, the orientation convention makes the row and column symbols equal just when those bits differ. Thus all nonzero entries at $T=t$ are local. Packets with equal symbols at coordinate $i$ have only local entries even at $T=t+\alpha\zeta$.

For a packet with two different symbols at this coordinate, split the columns into tiles $y=y_0+2^{i+1}j,\ 0\le y_0<2^{i+1}$. The group is constant on each tile. For a row $x$ outside that group, $x$ and $y_0$ have the same bit $i$. Then $v_2(t-y_0+x)\le i$, since otherwise $y_0=x+t$ modulo $2^{i+1}$ would flip that bit. The same power of 2 can be factored out of $T-y_0+x$, leaving a unit in $O_{p_t}$. As shown in Section 4, $C(T)/C'(0)$ is divisible by $2^{a+1}$. Consequently the geometric identity
$$
 W_{xy}(T)\equiv \sum_{b\ge0,\ b+1<p_t}
 \frac{C(T)}{C'(0)(T-y_0+x)}
 \left(\frac{2^{i+1}}{T-y_0+x}\right)^b j^b
 \pmod{2^{p_t}}
 \tag{24}
$$
uses only integral coefficients, each term's coefficient divisible by $2^{b+1}$. The first factor has at least one power of two, and the ratio also has at least one, so all omitted terms vanish at the working precision. The identity follows by multiplying the finite geometric sum by $1-2^{i+1}j/(T-y_0+x)$. Computation uses the known scalar powers of two and inverses of units after factoring.

For each packet, tile, and index $b$ in (24), use a formal variable $Z$ of weight $b+1$ standing for $\sum_{y\ {\rm real\ in\ tile}}j^b X_y$, with $j^0=1$ including $j=0$. It depends only on the tile's column group and is used only by row ports of the other group in that packet. The local entries and (24) express every row form as an affine expression in the targeted $Z$'s. The number of these variables at each particular weight is at most $ (3M/B)2^{i+1}=6M/D$. Since each variable's coefficient is divisible by two to its weight, the coefficient of a monomial with exponent tuple $\beta$ in the product of row factors is divisible by $2^{\sum_Z (b_Z+1)\beta_Z}$. Only tuples of total weight below $p_t$ can contribute.

There are at most $\exp(O(\sqrt{M p_t/D}))=\exp(O(M/\sqrt u))$ surviving tuples. For any real $\theta>0$, their number is at most
$$
 \exp\!\left(\theta p_t+\frac{6M}{D}
                    \sum_{j\ge1}-\ln(1-e^{-\theta j})\right).
$$
This is the product of geometric generating series evaluated at $e^{-\theta}$, with the factor $e^{\theta p_t}$ to bound the count below the budget. The sum of negative logarithms expands to $\sum_{k\ge1}1/(k(e^{\theta k}-1))$, which is at most $\theta^{-1}\sum_{k\ge1}1/k^2$ by $e^x\ge1+x$. Take $\theta=\sqrt{M/(D p_t)}$ and use (23). The number of possible variables, weights and the bit lengths of indices are polynomial in $s$. A deterministic enumeration orders the variables and chooses each exponent within the remaining budget. Every visited partial tuple has a full extension by setting the remaining exponents to zero. There are therefore at most the full tuple count times the number of variables plus one partial states. The work per partial state is polynomial in $s$.

For each tuple and every group construct one child graph at precision $p_t$. Retain all existing vertices of that group on one side. They keep their original descriptions and coordinate lifts. On the opposite side create one vertex per relevant packet, connected to every retained real port of that packet. A packet entry takes the corresponding $X,Y$ indices. Form the product of the affine row factors for the packet's retained rows, using (24) where applicable, and extract the coefficient of its targeted variables with their prescribed exponents. Multiply this by the powers assigned by $\beta$ to all variables sourced in the packet's retained column group, substituting their linear forms in $X$. An empty row product equals 1, so a positive requested exponent there gives zero. A tile with no real columns has the zero linear form, with zeroth power 1. These conventions can also be implemented by isolated scalar packet tensors for any group that has no ports in a packet but a requested nonzero exponent affecting it.

For clarity, in (19) take the coefficient of each fixed tuple before substituting its variables. Each formal variable has a unique packet and target group, so coefficient extraction separates into the row products over packet and target group. After substitution, each power of a variable is a function of the bits of its source group and packet. Thus the original sum over $X,Y$ factors, for that tuple, as the product of the $r$ child contractions. Summing over the permitted tuples gives exactly $F(t+\alpha\zeta)\bmod 2^{p_t}$. Old vertex degrees are unchanged, and new vertices have at most $2B\le\Delta$ ports. By the port bound from packing, each child has at most $6M/r<M/8$ edges. This proves the contraction invariant asserted in Section 2.

The entry routine for one new packet uses at most $B$ affine row factors, each with polynomially many summands. Enumerate choices of one summand per factor, and accumulate those whose exponents give the requested coefficient. This takes $\exp(O(B\log s))$ time and polynomial bit space; compute powers of sourced forms by repeated squaring. Every new tensor's stored description contains its own packet information, tuple, interpolation data and creation precision. Its entry routine depends only on that stored data and the given port bits. Retained old tensors evaluate at their own creation precisions and use their canonical lifts, so entry routines do not call one another along the recursion. The total size of new descriptions along a path is polynomial in $s$, since the depth is $O(\log\Lambda)$ and each call uses polynomially many vertices and stored data. Thus every entry evaluation at every precision has time at most $\exp(O(s^{9/10}))$, since $B\le s^{1/1000}$.

## 7. Total runtime and realization in TM2

At the leaves the direct contraction is correct by its definition. At an active call the child identity computes the exact local values at their precisions, Lagrange interpolation recovers the jets, and (21) recovers the desired contraction. This yields correctness of all calls by induction. The root inputs have entries in the constant coordinate subring, and the contraction is a sum of products of these entries, so its final constant coordinate gives the desired base ring answer.

The number of interpolation nodes and residue lifts at a call is polynomial in $s$. Including all groups for every surviving tuple, the number of children of a call at depth $d$ is at most
$$
 s^{O(1)}
 \exp\!\left(O\!\left(\frac{s}{\sqrt{\Lambda}}
                         \left(\frac{\sqrt2}{8}\right)^d\right)\right)
$$
by $u=\Theta(\Lambda/2^d)$ and $M\le Cs8^{-d}$. The products of these bounds along a path are at most $\exp(O(s/\sqrt{\Lambda}+\Lambda\log(\Lambda+2)))$ because the exponent terms sum geometrically; summing over the $O(\log\Lambda)$ possible depths leaves the same asymptotic bound. At a leaf there are at most $2^H$ assignments, each using polynomially many entry evaluations, so its cost is $\exp(O(H+s^{9/10}))=\exp(O(s/\sqrt{\Lambda}))$. All other packing, interpolation, coefficient recovery and list operations at a call take polynomial time per produced term, plus entry costs when needed. Multiplying the count of calls by the maximal costs gives $2^{O(s/\sqrt{\log(s+2)})}$. Description lengths and ring precisions throughout were polynomial in $s$. A depth-first traversal can store one partial sum per interpolation point, one current tuple and group product for its current value, and the data on the current path, all of polynomial size. Only the time estimate is used in our factoring claim.

Apply the algorithm to Section 1 with $s=n+2$ and $p_0=n+1$, increasing a fixed constant $C$ to cover the linear edge and scalar bounds. Its maximum degree $O(n^{3/4})$ is at most $\lceil s^{9/10}\rceil$ for sufficiently large $n$; for parameters failing the condition use ordinary trial division until the first divisor is found. This handles a finite range. The full algorithm makes at most $n$ prefix queries and polynomial additional work, all within $2^{O(n/\sqrt{L(n)})}$.

The following numeric accounting gives the asserted fixed exponent coefficient. First use $C=4096$ above for the multiplication networks. Indeed the power of two $A$ used there satisfies $A^4\le32n$ for $n\ge2$. With $J=A^2$, the numbers of field wires are at most $4J$ for the two forward transforms up to the pointwise gates, $J$ for the pointwise outputs, $J$ between inverse layers, $J$ from the inverse to the carry gates, and $J$ for the carry chain. Each has width at most $4J+1\le5J$. There are at most $J^2$ free input bit wires. Subdivision thus gives at most $82J^2\le2624n<4096s$ edges. Vertex degrees obey the earlier bound.

For sufficiently large $s$ the two ratios in (23) show $p\le MD_t/u$ and $8M(a+1)\le MD_t/u$, uniformly over paths. With $h\le4M/u$, this gives $p_t\le34MD_t/u$. In the generating estimate take $\theta=\sqrt{M/(Dp_t)}$ and use $\sum_{k\ge1} k^{-2}\le2$. Then the natural logarithm of the tuple count is at most $13\sqrt{Mp_t/D}<80M/\sqrt u$. Since $u\ge\eta\Lambda/2^{d+1}$ for sufficiently large $s$, $\eta=2^{-17}$ gives a base-two logarithm at most
$$
 160\cdot512\,M\,2^{d/2}/\sqrt{\Lambda}.
$$
Summing along a path with $M\le 4096s\,8^{-d}$ costs at most
$$
 2\cdot160\cdot512\cdot4096\,s/\sqrt{\Lambda}
 =671088640\,s/\sqrt{\Lambda}
$$
in the logarithm, since the ratio $\sqrt2/8$ is below $1/2$. The logarithms of the polynomial branching factors, total depth factor, and per-call entry work excluding leaf enumeration are together $o(s/\sqrt{\Lambda})$. The leaf uses at most $H\le2s/\sqrt{\Lambda}$ assignment bits eventually. The prefix-query factor $n$ and the polynomial input work add $O(\log(n+2))$ in the logarithm.

Use the depth-first polynomial-space implementation described above. On a fixed number of work tapes, store keys, current records, and field coordinates as binary strings with finite separators. Every access can scan the whole polynomial-size storage area, so the overhead per operation is a fixed polynomial in $s$. Discard a child's records after obtaining its answer, retaining only the parent data and the child's residue. Arithmetic on polynomial-length words and the bounded-cost TM2 simulation below introduce factors polynomial in $s$, whose logarithms are $o(s/\sqrt{\Lambda})$. With $s=n+2\le 2n$ and $\Lambda\ge L(n)$, the displayed bound plus all overhead is eventually below $2^{31}n/\sqrt{L(n)}$ in base-two logarithms. Enlarge the multiplicative constant for the finite exceptional sizes.

For the exact Mathlib model, simulate each work tape using two stacks over its finite alphabet. One stack has the symbols left of its head, nearest first. The other has the current and rightward symbols, also nearest first. Missing symbols are blanks. A tape transition reads the top symbols, writes the new top, and transfers one symbol between the stacks for each head motion. Every such transition uses a bounded finite sequence of Mathlib TM2 push, pop, peek, load, branch and goto instructions, with finite internal state holding the temporary symbols and control. The stack representation and the simulated tape configuration agree inductively. The start and output stacks use the Boolean alphabet and identity alphabet equivalences. Read the initial encodeNat bits by popping, preserving their least-significant-first order; $0$ is encoded by the empty list. Return 2 and 1 on the special inputs. For the ordinary output compute the canonical binary representation and push its bits most-significant first so the stack list is least-significant first without leading zero padding. Clear every other stack and reset the internal state to its initial value before halt, producing exactly Mathlib's haltList. Each simulated work-tape transition uses a constant number of stack-machine steps, and final cleanup is polynomial in the occupied space. The numeric estimate above absorbs these costs. The same finite program serves all input lengths. Its time function can be the maximum actual steps over canonical inputs of that length, or zero for a length with no such inputs. This yields the stated fixed-coefficient TM2ComputableInTime bound for Nat.minFac.

## 8. Strict class comparison

The accepted result a0a3b116-e3a1-4dfb-80ad-46142c480013 has bound $2^{O(n/\sqrt{L(n)})}$. Its exponent coefficient is an arbitrary fixed positive constant. Every runtime function in the new class $O(2^{2^{31} n/\sqrt{L(n)}})$ is therefore in that earlier class. The function $g(n)=2^{(2^{31}+1)n/\sqrt{L(n)}}$ belongs to the earlier class. For every $f$ in the new class, there is a fixed $A>0$ such that eventually $f(n)/g(n)\le A 2^{-n/\sqrt{L(n)}}\to0$. This supplies one gap witness valid for the entire new class.
