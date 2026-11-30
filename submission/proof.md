# Factoring

Put $L_n=(n+2)\ln2,H_n=\ln L_n,D_n=(L_n/H_n)^{1/3}$. Time is $O(\exp(E_{\min}(L_n)+41D_nH_n))$.

Return 2 on empty input and 1 on 1. Use AKS, even splits and binary power tests through exponent n. Verify splits and recurse to the least prime leaf. Set $L=\ln N,H=\ln L,D=(L/H)^{1/3},T=D^2H$. Guard divisions, rank and sizes; trial-divide on failure (eventually excluded). Use two nearest-first stacks per tape. Read LSB first, push MSB first, haltList.

## Splitting with a known order multiple

Split exact powers. Adapt Cogentic 1.2(a), 4a7bc8ab. For odd N, $M=2^t v$, v odd, and $p-1\mid M$ for all $p\mid N$, test $\gcd(z,N)$ and $\gcd(z^{2^jv}-1,N)$ for $0\le j\le t$. Without splits the last gcd is N for units, and reduction mod p preserves the two-power orders by odd kernels. The orders agree, since mixed signs split N. If valuations $v_2(p-1)$ differ, use the quadratic character at an unknown maximal-valuation q. Otherwise use the product of two different factors' quadratic characters, with modulus q their product. A negative sign forces a split.

For dyadic $L\le\ln q<2L$ put $K=\lfloor\sqrt L\rfloor$, $u=\lfloor\sqrt L/(100\log_2 L)\rfloor$, $X=q^{1/3}$, $Y=\lfloor X^{1/u}\rfloor$. Enumerate scales with test limit $2^{\lceil2000\sqrt L\log_2 L\rceil}\ge Y$ eventually. For $q_i=-1$ and the first K primes, their absolute product P has $\ln P=(1/2+o(1))\sqrt L\ln L$. Trial-divide first through $2^{\lceil10000\sqrt{n+2}\log_2(n+2)\rceil}$ capped at $N-1$, making short test norms coprime to N.

Without a split select $\zeta=q_*^v$ of maximal two-order $2^r$. Recover $q_i^v=\zeta^{m_i}$ by low-to-high bit lifting: a successive power isolates a uniform sign, or splits by mixed signs. For $i\ne *$, $d_i=q_iq_*^{\delta_i}$ with $\delta_i=m_i\bmod2$ has root $d_i^{(v+1)/2}\zeta^{-(m_i+\delta_i)/2}$ modulo N. Independent squareclasses give compatible radical products (remove repeated primes) for quadratic fields $F_b$ indexed by nonzero binary vectors b and their biquadratic composita $E_{b,c}$. Signed conjugate sums show that 2 or 4 times the ring of integers lies in the respective radical span, so evaluate with these denominators inverted. The radical bases bound discriminants by $4P$ and $256P^3$.

Enumerate ideal Hermite bases of determinant $\le Z$, with Z the rounded $\sqrt{4P}Y$ or $4096P^{9/2}$ in quadratic or biquadratic fields. Check closure. Use characteristic polynomials and Hermite reduction on the 256 quarter-radical residue classes for integral bases. Imaginary quadratic norm ellipses enumerate generators and units in $\mathrm{poly}(Z,D)$.

For real D remove content. Closure gives $I(a,b)=a\mathbb Z+(b+\sqrt D)\mathbb Z/2$. Multiply by $\rho=(\sqrt D-b)/(2a)$ to obtain $I(a',-b)$, $a'=|D-b^2|/(4a)$. Center b mod $2a$ for $a>\sqrt D$ to shrink fourfold. Otherwise normalize $\sqrt D-2a<b<\sqrt D$. If $2a>\sqrt D+b$, then $|b|<\sqrt D$ and $2a'<\sqrt D-|b|$, so the next step yields $0<\sqrt D-b'<2a'<\sqrt D+b'$. Work is $O(1+\ln Z)$ steps.

Among reduced pairs use the same map with $b'\equiv-b\bmod2a'$ below $\sqrt D$. Since $\sqrt D-b<2a'<\sqrt D+b$, we have $a'<\sqrt D$ and $b'=-b+2ja'$ with $j\ge1$, hence $2a'\le b'+b< b'+\sqrt D$. Reverse using b in $(\sqrt D-2a',\sqrt D)$ of class $-b'$, recovering a. This permutes at most D pairs. Invert the cycle multiplier from reduced $O_F$ to obtain $\varepsilon>1$ in the first embedding.

For a principal reduced ideal scale its generator $\gamma$ with first embedding in $(0,1)$ using $\varepsilon$. The backward step divides it by $\rho_-\in(0,1)$ and cannot exceed 1. Otherwise $|\sigma_2\gamma|<(\sqrt D+b_-)/2$ from $|N\gamma|=a$ and $\sigma_1\gamma>\rho_-$. Write the predecessor generator $a_-s+t(b_-+\sqrt D)/2$, giving $\gamma=at+s(\sqrt D-b_-)/2$. The embedding bounds give $|s|<2$. If $s=0$ the first embedding is integral; if $s=1$ then $t\le0$, and if $s=-1$ then $t\ge1$, both contradicting the second bound. The finite multiplier gap forces a visit to 1, proving cycle completeness and unit generation modulo sign. Undo tracked multipliers and content to recover exact generators. The $\le D+O(1+\ln Z)$ multipliers have $O(\log(D+Z+2))$ bits, so exact arithmetic has polynomial growth.

For biquadratic J of norm a compute $(J\tau_i(J))\cap O_{F_i}$ for the fixing involutions. If $J=(\beta)$ these ideals are $(N_{E/F_i}\beta)$ of norm a by contraction. Require the norm matches and recover quadratic generators $\gamma_i$. A real subfield unit $\varepsilon_i$ norms to its own square there and to $\pm1$ at either other field. Multiplying a generator by them makes each real relative norm one of $\pm\gamma_i,\pm\gamma_i\varepsilon_i$ simultaneously. For each imaginary field enumerate $\gamma_i$ times its finite units. For these constant-size norm choices $\delta_i$, recover a generator as an exact square root of $\pm\delta_1\delta_2\delta_3/a$ since $\prod_iN_{E/F_i}\beta=\beta^2 N_{E/\mathbb Q}\beta$.  For J equal to $O_E$ this gives all unit cosets modulo subfield units.

Root $u+v\sqrt d$ by solving $x^2+dy^2=u$, $2xy=v$. If $v=0$ try roots of u or $u/d$. Otherwise root $u^2-dv^2$ below, try each root s in $x^2=(u+s)/2$ then $y=v/(2x)$. Verify exactly. End with rational square tests. Fixed depth and branching cost polynomial bits. Test generated ideals, emitting a generator or, for units, all coset lifts and subfield units. Work is polynomial in cutoffs, discriminants and $\ln N$ besides order tests.

Without a split, $\chi$ is positive on all tested generators. For an ideal coprime to evaluation primes, multiply by a Minkowski inverse-class representative of norm $\le\sqrt{|\mathrm{disc}|}$ and evaluate a generator. Unit tests give well-definedness. Compare products via common class representatives, with principal norms $\le|\mathrm{disc}|^{3/2}$ ($4P\le Y$), proving multiplicativity. Extension to E similarly costs norm $\le4P\sqrt{|\mathrm{disc}E|}$. Set the character zero at evaluation primes.

For $r\nmid Pq$ split vectors form $g^\perp$ for the radical signs g. If $\chi(r)=1$, signs on split ideals agree and are $(-1)^{b\cdot w}$ on this subspace: three quadratic split ideals in the compositum extend to pairs with one common prime, so their signs multiply to $\chi(r)=1$. The coefficients for rational norm $r^j$ have nonnegative Walsh coefficients on the full binary vector space, extending b=0 as follows. For $\chi(r)=1$ and odd j place $(j+1)/2$ at w and w+g; for even j place $(j+2)/2,j/2$ at 0,g. For $\chi(r)=-1$ use zero for odd j and the character at 0 or g giving the inert sign $(-1)^{j/2}$ for even j. These sum the split signs or the even inert term. For $r\le Y$ the zero Walsh coefficient is at least 1 by the tests. Products convolve these nonnegative coefficients and total mass is at most the divisor count. Orthogonality and subtracting the b=0 term give a field sum over norms at most X coprime to Pq of at least $\Psi_{Pq}(X,Y)-X(1+\ln X)/(2^K-1)$. Products of u primes from $(Y/2,Y]$ give at least $X/[2(3\ln X)^u]$ such smooth integers by the prime number theorem and $u!\le u^u$. Here $u\ln(3\ln X)=(\ln2/100+o(1))\sqrt L$, whereas $K\ln2=(\ln2+o(1))\sqrt L$. The subtraction leaves a positive lower bound $Xe^{-O(\sqrt L)}$.

The quadratic-field sum is $O(4^K D^3 Xq^{-1/4000})$, $D\le q^{1/200}$, by shifts as follows. For ideal b of norm $N_b\le\sqrt D$, count generators modulo units up to norm $N_bW$, $q^{.3}\le W\le q^{.4}$. A disk or $O(D^2)$ stretched fundamental log intervals gives Lipschitz regions of radius $R=O(\sqrt{N_bW})$. An ideal lattice of norm a has determinant $\asymp a\sqrt D$ and minimum $\gg\sqrt a$, hence cell diameter $O(\sqrt{Da})$. Squares of side $l\asymp\varepsilon R$, $\varepsilon=q^{-1/4000}$, lose $O(\varepsilon W)$ at the boundary. Average shifts $\beta\omega$ with ordinary embedding bound $A_1=\varepsilon l/(4\sqrt{N_b}B_1)$ for $\beta$, $B_1=q^{1/32}$, and stretched bounds $\sqrt{N_b}B_1$ for $\omega\in b$. Counts are $\asymp A_1^2/\sqrt D,B_1^2/\sqrt D$; exclude noninvertible $\beta$ by the cell/spacing estimate at each prime. Shift error is $O(\varepsilon l^2/N_b)$.

The count $\nu(z)$ of pairs $(\gamma,\beta)$ with quotient z has first moment $O(A_1^2l^2/(DN_b))$. A collision forces $\gamma_1\beta_2-\gamma_2\beta_1=0$ since the norm is less than $N_bq$ and it belongs to the intersection ideal of norm $N_bq$. For fixed product there are ≤ the square of the divisor count of its rational norm times $O(\ln q)$ associates (unit interval and bounded embeddings). Product norms are below $q^2$, so $\sum\nu^2\ll q^{.006}\sum\nu$. For $T(z)=\sum_\omega\chi(z+\omega)$, expand its 16th moment and use the Weil bound $16\sqrt p$ for a product of linear factors with an odd multiplicity. Residue evaluation is injective for $p>8B_1^2$, including the larger prime in a two-prime q, and otherwise fiber size is $O(B_1^2/p)$ by ideal spacing. Actual paired tuples contribute $O(qB_1^{16})$, odd tuples at each prime $O(\sqrt q B_1^{32})$, and extra pairings at the smaller p contribute $O((B_1^{32}/p^8)p\sqrt{q/p})$. Thus the moment is $O(q^{3/2})$. Hölder with exponents $7/8,1/16,1/16$ on the two $\nu$ moments and the T moment gives the divided shift sum
$$
 O((l^2/N_b)D^{1/16}\varepsilon^{-3/8}B_1^{-15/8}W^{-1/8}q^{3/32+3/8000}).
$$
The q exponent is at most $-1/640$. Sum squares and intervals, then ideal classes (at most D); exclude primes over P by inclusion-exclusion at cost $4^K$, dividing W by at most $P^2$. In a two-prime modulus the remaining other ideal over the smaller prime p contributes with $W\le X/p$. For $p\le q^{.02}$ use the same estimate after exclusion since $X/(pP^2)\ge q^{.3}$; otherwise use $O((X/p)(1+\ln X))$. The bounds force a tested split. Outside order tests use $e^{O(\sqrt L H)}$ work. Binary modular exponentiation streams the exponent bits at $\mathrm{poly}(L)$ per bit. After the odd part, repeated squarings test all two-powers in one pass.

## Obtaining the order multiple

For $\xi\in[4/5,41/50]$ set $\eta=4(1+\xi)^2/\xi$. On $[1/2,1]$ define $J(\lambda)=\int e^{\lambda t}dt$, $P(\lambda)=\int e^{\lambda t}dt/t$. Solve $J^2(J\lambda-P)=\eta L$ uniquely for $\lambda\ge3$ eventually as $G(u)=uJ^{-1}(u)-P(J^{-1}(u))$ has $G'=\lambda>0$. Write $u_*=J(\lambda),b_*=G(u_*),d_*=u_*\xi/[2(1+\xi)]$, $E_\xi=(L/d_*)(1+4\xi/3)$. Then $d_*^2b_*=\xi L$ and $u_*b_*=2L/d_*+2d_*b_*$. Every $E_\xi$ increases since $L/u_*=u_*G(u_*)/\eta$, so $E_{\min}=\min_\xi E_\xi$ increases. Uniformly, $\lambda=H/3+O(\ln H)$, $J^3\lambda=\eta L(1+O(1/H))$, $D/d_*\to k_\xi=2(1+\xi)/[\xi(3\eta)^{1/3}]$ and $b_*/(DH)\to y_\xi=(3\eta)^{1/3}/3$.

Compute upper $L_0=L+O(1)$ and dyadic $H_0=\ln L_0+O(1/L_0)$. Test an $L^{-3}$-mesh dyadic grid of $\xi$, minimizing $E_\xi$ to $O(1)$ (its $\xi$ derivative is $O(T)$ by implicit differentiation). Bisect each $\lambda$ on $[H_0/4,H_0/2]$ to $O(L^{-3})$ by rational quadrature; function and inverse slope are polynomially bounded. Use $D_0'=(L_0/H_0)^{1/3},T_0'=L_0/D_0'$, $d=2+\lfloor\widehat{d_*}\rfloor+j$ with a dyadic within $1/4$ and least $j\in\{0,1,2\}$ making $d-3\equiv1\pmod3$. Compute $m=\lceil N^{1/(d-2)}\rceil$ by integer powers. The limiting cube of $d_*/D$ is $1.5\xi^2/(1+\xi)$, increasing, so $.8<d_*/D<.822$ eventually. Then $|\ln m-L/d_*|<3.6DH$. Select dyadics A,B with $\ln A=2b_*+C_AH+O(1)$, $C_A=16.5$ and $\ln B=b_*-\kappa H+O(1)$, $\kappa=11$ via log series. Guard $d\ge5$, $4dA^2<m<N$, and $B/2>d+1$. Put $Z=m L_0^4,Z'=A^2L_0^4$, $U=m L_0^6$, $V_0=A^2 L_0^4$, $V_2=B^2 V_0$, $w=2^{-\lfloor12H_0\rfloor}$, $C_d=2^{1-2d}$ and $K_1=C_d^{-1}w^{-4}$. Trial-divide through $I=2^{\lceil1.5T_0'\rceil}$, where $1.5\ln2>1/y_\xi$. For prime denominators $b\in(A/2,A]$ and $0<a<b$, test $(a-bm,N)$ and return a proper gcd. No such positive a,b gives gcd N because $0<bm-a<N$ eventually; guard this too. Use $d_s=\lfloor\sqrt d\rfloor$. Guard $d_s\ge3$ and $A/2>B$. Set $P_0=\prod_{p\le d_s}p$, $P_o=P_0/2$ and $J=\{p:\sqrt B<p\le B\}$ over primes.

For $\ell\in(B/2,B]$ prime set $C=P_0\ell$ and choose $c=P_o3^j$, $j\ge1$ least with $c\ge6K_1 B P_0m L_0^2U$. Let $X_0=c A^d$. The monic targets $P_i(t)=C_d(T_d(2t-1)-c_i)$ use $c_i=1/2,-1/2$. Cosine formula separates roots and endpoints by $\gg d^{-2}$. Round the lower coefficients of $cP_i(X)$ into residues mod C. Modulo odd primes up to $d_s$ set the polynomial to 1. Modulo 2 use a monic irreducible found by enumeration and repeated squaring tests. Modulo ℓ use c times a split polynomial with d distinct roots avoiding m in field one, and $c(X^d-X-s_*)$ in field two, with $s_*$ missing from $x^d-x$. Subtract C times the base-m digit polynomial of $C^{-1}f_i^{\rm pre}(m)\bmod N$, making $f_i^0(m)=0\bmod N$.

Let G be the base-m digit polynomial of N, of degree $\le d-3$ since $N<m^{d-2}$. Independently vary each field by
$$
f_i(X)=f_i^0(X)+C[(X-m)\sum_{j=0}^{d-2}v_{i,j}X^j+(z_{i,0}+Xz_{i,1}+X^2z_{i,2})G(X)] .
$$
Ranges run from 1 to $2L_0^2$ times widths U for $v_0,v_1$, $V_2$ for $v_2$, $V_0$ for $v_3,\ldots$, Z for $z_0,z_1$, $Z'$ for the third. These preserve the leading coefficient and congruences. Only odd primes $\le d_s$ divide c, with reduction 1 there; reduction mod 2 is irreducible. Thus the polynomials are primitive irreducible and $cN$ is prime to J. On [0,1] rounding costs $O(dCm)$, the leading two variations $(4+o(1))CmL_0^2U$, and the others $O(dCmL_0^2(V_2+Z))=o(CmL_0^2U)$. Consequently $|f_i-cP_i|<c/K_1$.

At target roots derivative magnitudes are at least $\sqrt3 d C_d$, and $|P_i''|=O(d^4 C_d)$. Sign changes put true roots within $w^2$. At each target root approximate $\widehat\rho$ within $w^3$ by rational series and use windows $[\widehat\rho+w,\widehat\rho+1.1w]$ and $[\widehat\rho+2w,\widehat\rho+2.1w]$ for $t=a/b$. Samples $x=(a,b)$ use prime b. Let $f_i[x]=b^d f_i(a/b)$, $Y_i(x)=c b^d |P_i(a/b)|$. $Y_i/(cb^d)\in[C_dw,1.5C_d]$, so $\ln(Y_i(x)/X_0)=O(D)$. Raw relations have both $f_i[x]$ nonzero squarefree J-smooth. Delete bad, shared and slope-m hits as below. Prime denominators exceed B. Form rows V of 1 and root indicators and rows U of centered embedding logs of $a-b\theta_i$, using Helmert differences.

### Turning full rank into a checked order

Let $F_i=\mathbb Q(\theta_i)$. At $p\nmid b$, subtract the fixed offsets $\min(0,v_{\mathfrak p}(\theta_i))$ from the valuations of $a-b\theta_i$ at $\mathfrak p\mid p$. These differences are nonnegative. Their residue-degree-weighted sum is $v_p(f_i[x])$: multiplicativity of the p-adic Gauss norm of the primitive polynomial gives $v_p(c)+\sum_s\min(0,v_p(\theta_{i,s}))=0$, and the field norm sums the lifted valuations. For $p\mid b$ no valuation occurs since p exceeds B, $p\nmid c$, and a is a unit. A hit at a simple slope root $a/b$ for a squarefree value gives its unique degree-one ideal once by simple-root lifting. Row 1 cancels offsets.

Let b mark the d split roots over ℓ in field one, the full ideal factorization of (ℓ). If $Vc=-E b$ then
$$
 (\gamma_1,\gamma_2)=
 \left(\ell^E\prod_x(a-b\theta_1)^{c_x},\ \prod_x(a-b\theta_2)^{c_x}\right)
$$
are units, with log vector (Uc) (the rational ℓ factor vanishes on centering). Integers $c\in\mathbb Z^{|\mathcal A|}$ and $E\in\mathbb Z$ with $Uc=0$ give $\gamma_i=\pm1$: norm-one absolute values imply every embedding has modulus one, and the fields are totally real. Since c in the polynomial leading-coefficient role is coprime to N, $\theta_i\mapsto m\bmod N$ extends from Z[1/leading coefficient,θ_i] to the localization inverting the tested $a-b\theta_i$. Comparing the two images gives $\ell^{2E}=1\bmod N$.

It suffices that some retained columns vanish outside a set of good root rows including the d roots over ℓ and that their stacked V,U coordinates span the restricted rows. Then $b\in\operatorname{im}_{\mathbb Q}V$ and $U(\ker V)$ has full real row rank.

Pivot minors give $Vc^{(0)}=-E_0b$, $E_0>0$, and integer spanning vectors $c^{(j)}$ for $\ker V$, with $O(r\ln(r+2))$ bits, $r\le1+2dB$. Their logs and $Uc^{(0)}$ lie in the product unit lattice. Its minimum spacing is absolute: a real unit other than $\pm1$ with every magnitude $<\sqrt2$ would give nonzero integral norm of its square minus 1 of magnitude $<1$. Packing gives covolume $\ge2^{-O(d\ln(d+2))}$. Log vector lengths are $\le M=2^{O(r\ln(r+2)+L)}$. Greedily maximize approximate Gram determinants; an extendible prefix has determinant bounded below by squared covolume divided by $M^{O(d)}$. For the column basis $\mathsf M$, $\mathsf M x=-Uc^{(0)}$ has rational entries with denominators dividing its lattice index $\le 2^{O(d\ln(d+2))}M^{O(d)}$. Cramer's rule with continued fractions recovers x at polynomial precision. Multiply the relation by denominator lcm Q to get $E=QE_0$. Check $\ell^{2E}=1\bmod N$ and bit bound.

### Saturation

Let $M_*$ be the lcm of 2 and verified orders. At least $(1/2-o(1))B/\ln B$ primes pass by the argument below. For p|N let G be their generated subgroup in $\mathbb F_p^*$. Products of multisets of $k_p=\lfloor\ln(p-1)/\ln B\rfloor$ such primes are distinct integers ≤p−1, so
$$
 |G|\ge (B/(6 k_p\ln B))^{k_p}\ge (B/(6L))^{k_p}.
$$
All elements of G are killed by $M_*$. Since $[\mathbb F_p^*:G]<B(6L)^{k_p}\le I$, use $M_*\prod_{p\le I}p^{\lfloor\log_p I\rfloor}$ over primes. Enumerate by AKS and multiply each $O(\ln I)$-bit factor by shift-add on the $O(I\ln I+\ln M_*)$-bit tape. Work is $I^2\mathrm{poly}(L)=e^{(3\ln2+o(1))T}$, including the streamed split tests. Require $4\log_2(B)\#\{\ell\text{ verified}\}\ge B$ and the order bit bounds, or trial-divide. The existence and size estimates exclude failures eventually.

## Existence of a rank-rich pair

The classical Dirichlet region is $\sigma\ge1-c/\ln(q(2+|t|))$, with a possible simple real zero only for a real primitive character. For uniqueness at $q\le Q$, take distinct real primitive characters $\chi_1,\chi_2$. The negative logarithmic derivative of $\zeta L_1L_2L(\chi_1\chi_2)$ has nonnegative Euler coefficients $(1+\chi_1(p^j))(1+\chi_2(p^j))\ln p$. The product character is nonprincipal with conductor at most $Q^2$. At real $1<s\le2$ the completed-function log derivatives, dropping nonnegative real zero contributions except hypothetical real zeros $\beta_i$, give
$$
0\le (s-1)^{-1}-(s-\beta_1)^{-1}-(s-\beta_2)^{-1}+O(\ln Q).
$$
The gamma terms are bounded, and induction Euler factors cost $O(\ln Q)$. At $s=1+\epsilon/\ln Q$ two zeros with $1-\beta_i\le\epsilon/(4\ln Q)$ contradict this for small absolute $\epsilon>0$. Thus for $q,|t|\le Q$ there is a simultaneous strip of width $c'/\ln Q$ with ≤ one simple real exception. Use zero detection. For $q\le Q$ nonprincipal primitive, a zero $\rho=\beta+it$ with $\beta\ge\sigma\ge4/5$, $|t|\le V$, take $X=\lceil Q^2\rceil$, $Y=(Q(V+2))^{20}$ and $a_n=\sum_{d\mid n,\ d\le X}\mu(d)$. The Mellin integral of $L(\rho+s)\sum_{d\le X}\mu(d)\chi(d)d^{-\rho-s}\Gamma(s)Y^s$ equals $\sum_n a_n\chi(n)n^{-\rho}e^{-n/Y}$. Shift to $\Re s=1/2-\beta$; the pole at 0 has zero residue. Summation by parts using periodic character sums bounded by q gives $|L(1/2+iv)|\ll q(1+|v|)$, so Gamma decay bounds the integral by $O(Q(V+2)\sqrt X Y^{1/2-\beta})=o(1)$. Since $a_1=1$ and $a_{2…X}=0$, the remaining sum is $\gg1$ in modulus. The part past $Y^2$ is negligible by $|a_n|\le\tau(n)$. A dyadic block $(J_0,2J_0]$ with $J_0\ge X$ therefore has a prefix sum with coefficients $a_n n^{-\sigma-it}$ of modulus $\gg1/\ln Y$ by partial summation of the decreasing remaining weight.

On a block of length $J_0$ the primitive character square sum is $O((Q^2+J_0)\sum|b_n|^2)$. Indeed primitive Gauss sums of modulus $\sqrt q$ and orthogonality bound it by the additive square sum over reduced fractions with denominator at most Q. These points are $Q^{-2}$-spaced; integrate $|F|^2$ and its derivative on disjoint intervals of length $\asymp(Q^2+J_0)^{-1}$ around them. Parseval and $\|F'\|_2\le O(J_0)\|F\|_2$ after shifting frequencies give the bound. To maximize over prefixes decompose each prefix into at most $O(\ln J_0)$ binary subblocks and apply Cauchy–Schwarz then sum over the disjoint blocks of each size. To maximize over $|t|\le V$, bound each square by integrating it and its absolute derivative on $[-V-1,V+1]$. A derivative inserts $\ln n$, so these two maxima cost $(V+2)(\ln Y)^{O(1)}$ in the square bound. Since $\sum_{n\le 2J_0}\tau(n)^2\le\sum d_4(n)\ll J_0(1+\ln J_0)^3$, the bound is $(V+2)(\ln Y)^{O(1)}J_0^{2(1-\sigma)}$. Summing over blocks counts at most $(V+2)(\ln Y)^{O(1)}Y^{4(1-\sigma)}$ primitive characters with such a zero. At $Q=Q_{\max},V=T_*,\sigma=1-\nu_0$ this is $e^{O(H^2)}$.

### Local smoothness estimates

Write $u_Y=\ln Y/\ln B$. For $\Delta_d=d-2-d_*\in[-1.25,2.25]$, Taylor expansion of $\ln m=L/(d-2)+o(1)$ gives joint rounding $4b_*+2\Delta_d b_*(1-1/\xi)+o(DH)$ in $2\ln m+d\ln A$ above $2L/d_*+2d_*b_*+C_Ad_*H$. The scale $\ln c=2\ln m+\ln B+O(D+H)$ and $\ln(Y/X_0)=O(D)$ add $b_*+o(DH)$. Dividing by $\ln B$ yields $u_Y=u_*+(C_Ad_*+\kappa u_*)H/b_*+e_Y$, $|e_Y|\le5.7$. Write $u=\ln X_0/\ln B$. Put $Z_J(s)=\prod_{p\in J}(1+p^{-s})$, $\phi=\ln Z_J$. For $\ln Y/\ln B\asymp u$ define $\alpha_Y$ by $-\phi'(\alpha_Y)=\ln Y$ and $\lambda_Y=(1-\alpha_Y)\ln B$. Partial summation with the prime number theorem gives
$$
 \lambda_Y=\ln(\ln Y/\ln B)+\ln\ln(\ln Y/\ln B)+O(1),\qquad
 (-1)^j\phi^{(j)}(\alpha_Y)\asymp_j u(\ln B)^j\quad(j\ge1).
$$
Indeed for $\lambda$ between 1 and $(\ln L)^2$ the leading sum for $-\phi'(\alpha)$ is $(\ln B)(e^\lambda-e^{\lambda/2})/\lambda$; higher derivatives replace the integrand $e^{\lambda v}$ by $v^{j-1}e^{\lambda v}$ on $v\in[1/2,1]$. Removed Euler factors and square terms cost $O(L^C B^{-.49})$ in any fixed normalized derivative. $1-\alpha_Y=(1/3+o(1))\ln L/\ln B$.

For $S\subset J$ with $|S|=O(L)$ put
$$
 F(Y;S)={1\over2\pi}\int_{|t|\le1/\ln B}Y^{\alpha_Y-1+it}
 Z_{J\setminus S}(\alpha_Y+it)\,dt .
$$
This is positive and comparable to $Y^{\alpha_Y-1}Z_{J\setminus S}(\alpha_Y)/\sqrt{\phi''(\alpha_Y)}$. The more precise expansion is
$$
 F(Y;S)={Y^{\alpha_Y-1}Z_{J\setminus S}(\alpha_Y)\over\sqrt{2\pi\phi''(\alpha_Y)}}
 (1+\kappa_1(\alpha_Y)+O(u^{-2})),\quad
 \kappa_1={\phi^{(4)}\over8(\phi'')^2}-{5(\phi''')^2\over24(\phi'')^3}.
$$
For $|t|\le (\ln u)/(\sqrt u\ln B)$, Taylor-expand $\phi$ there through fifth order with sixth-order remainder. Odd terms integrate to zero, and the terms of orders t⁴ and t⁶ in the exponential contribute $\kappa_1$ by Gaussian moments. The other surviving terms and the Taylor remainder give relative $O(u^{-2})$ by the derivative bounds, retaining odd terms in the expansion until integration. Outside this range up to $1/\ln B$, use $1-\cos(t\ln p)\gg t^2(\ln p)^2$ in the Euler factors, giving a Gaussian tail bounded by $e^{-c(\ln u)^2}$ relative to the main scale.

Differentiating the defining integral in $x=\ln Y$ gives $|\partial_x F|\ll F$, using $\alpha'(x)=-1/\phi''(\alpha)$ and the same Gaussian bound. For differences of $\ln F(e^x;S)$ we can replace its smooth part by
$$
 S_1(x)=(\alpha-1)x+\phi(\alpha)-\tfrac12\ln(2\pi\phi''(\alpha))+\ln(1+\kappa_1(\alpha))
$$
up to $O(u^{-2})$, since excluding (O(L)) primes is negligible. Its derivatives satisfy
$$
 S_1'(x)=\alpha-1+O(1/(u\ln B)),\qquad
 S_1''(x)=-\phi''(\alpha)^{-1}(1+O(u^{-1})).
$$
These follow by the saddle derivative and the bounds for $\phi^{(j)}$; differentiating the explicit $\kappa_1$ term gives a smaller contribution. For $Y'\le Y$ with $\ln Y'\asymp\ln Y$, this also bounds the ratio (F(Y';S')/F(Y;S)) by $(Y/Y')^{1-\alpha_Y}\exp(O(\ln(Y/Y')/(u\ln B)+u^{-2}))$. Use $Y_i(x)=cb^d|P_i(a/b)|$, $\alpha_*=\alpha_{X_0}$, and the following consequence for p,p'∈J distinct:
$$
 m_p=p^{\alpha_*/2-1}F(Y_i(a)/p;\{p\})/F(Y_i(a);\varnothing),\quad
 c_p={m_p\ln p\over\sqrt{\phi''(\alpha_{Y_i(a)})}},\quad
 d_p=p^{\alpha_*/2}m_p .
$$
Uniformly $m_p=p^{-\alpha_*/2}(1+O(u^{-1}))$, $d_p=1+O(u^{-1})$, and
$$
 (pp')^{\alpha_*/2-1}{F(Y_i(a)/(pp');\{p,p'\})\over F(Y_i(a);\varnothing)}
 =m_p m_{p'}-c_pc_{p'}+O((pp')^{-\alpha_*/2}u^{-2}).
$$
The first statement uses $\ln(Y_i(a)/X_0)=O(D)$, so changing the saddle from $\alpha_{Y_i(a)}$ to $\alpha_*$ costs $O(D/(u(\ln B)^2))$ in $\alpha$. For the second difference integrate (G'') over the rectangle of widths $\ln p,\ln p'$, each at most (ln B), then exponentiate. Changing $\phi''$ over these shifts has relative size $O(u^{-1})$.

Put $Q_{\max}=A^3B^{12}=B^{O(1)}$, $T_*=2w^{-16.6}$, $D_0=\exp(D^{3/4})$ and $\nu_0=H^2/\ln B$. Catalog primitive conductors $D_0<d_0\le Q_{\max}$ with a zero of real part at least $1-\nu_0$ up to height $T_*$. The detector bounds their count by $e^{O(H^2)}$. Let $J_m$ be all their prime divisors lying in J. Each has $O(1)$ divisors in J, so $|J_m|=e^{O(H^2)}$. Call ℓ outside $J_m$ good.

Consider squarefree products of the primes in $J\setminus S$ in a reduced class modulo Q. Weight m by $W(m)=S_0^{-1}e^{-\pi(m-Y)^2/S_0^2}$ and multiply the sum by Q. For $Q\le Q_{\max}$, $w^{-2.8}\le R=Y/S_0\le w^{-8.25}$, and no catalogued conductor dividing Q, the sum is
$$
 {Q\over\varphi(Q)} F(Y;S\cup(J\cap\operatorname{supp}Q))
 (1+O(R^{-2}+e^{-cD/H^2})).
\tag{A}
$$
Here $|S|=O(L)$, $|\ln(Y/X_0)|\le10\ln B$, with fixed $c>0$. Cut the Gaussian by a smooth function of (ln(m/Y)), equal to one on ([-.29,.29]), supported in ([-.31,.31]). The lost mass is $O(R e^{-.15R^2})$, by bounding all integers in the class and integrating the Gaussian tail. A fixed cutoff with derivative bounds $C^k k^{3k/2}$ is obtained by convolving an interval with a rescaled bump $e^{-(.01-v^2)^{-2}}$ on $|v|<.1$. Cauchy's formula at radius one fourth the distance to its boundary gives $|g^{(k)}|\le C^k k!(k/e)^{k/2}$ before convolution. Mellin transform at $\alpha+it$ is $Y^{\alpha-1+it}(1+O(R^{-2}))$ for $|t|\le1$, by the vanishing odd first moment after $m/Y=1+v$. Its L¹ norm is $O(RY^{\alpha-1})$ and its tail past $R^2$ is $O(Y^{\alpha-1}e^{-cR^{.6}})$. In the log variable the uncut Gaussian has derivative bounds $C^k k! R^k$ in L¹ by Cauchy's formula at radius (1/(4R)) and Gaussian decay. The product with the cutoff has $C^k k^{3k/2}R^k$ bounds. Integration by parts with $k\asymp(|t|/R)^{2/3}$ proves the tail, and k=0,2 gives the L¹ bound.

For a nonprincipal nonexceptional primitive character and heights $|t|\le R^2$, prime sums $\sum_{x<p\le B}\chi(p)p^{-\alpha-it}=O(L^{-4})$ uniformly for $x\ge\sqrt B$. For conductors at most $D_0$, the simultaneous strip to height $2D_0$ has width $\gg D^{-3/4}\gg400H/\ln B=\nu$, and $P_0<D_0^{.01}$ since $\ln P_0=O(\sqrt D)$. For the others use $\nu_0$. In both cases $\alpha\ge1-\nu/2$. The truncated Perron bound for the log-weighted sum on ((x,B]) is, with $H_P=L^{10}$,
$$
 \ll {\ln(d_0(|t|+H_P+4)/\nu)\over\nu}
 \left(x^{1-\alpha-\nu/2}\ln(H_P\ln B)+B^{1-\alpha}(\ln B)^2/H_P\right)+B^{-.1}.
$$
Shift the Perron contour for (-L'/L) to real part $1-\nu/2$, taking height $H_P$ around t. In that zero-free rectangle Cauchy and Borel–Carathéodory on the logarithm bound the derivative by the displayed log/ν factor: center disks at $1+\nu/2+i\tau$ with radius $3\nu/2$, and restrict to $5\nu/4$. Use the difference of endpoint powers to remove the pole of the Perron kernel, and half-integer endpoints to bound truncation. Summing prime powers costs $O(B^{-.1})$. Estimates with either width and Abel summation give the claim. For the principal character or the possible small-conductor exceptional one, the same bound works at $|t|>L^{50}/\ln B$, since the pole and exceptional real zero then lie outside the rectangle. At smaller t the effective explicit formula gives for the prime log-weight sum a main density 1 (principal) or $-x^{\beta-1}$ with the simple exceptional real β (or zero). Use the explicit formula on differences of endpoints at height $\asymp D_0$ off zeros. The difference quotient $(x_2^\rho-x_1^\rho)/\rho$ is $O(x_2^{\Re\rho}\ln x_2)$ also near zero. The other zeros cost $x\exp(-\Omega(D^{1/4}H))\mathrm{poly}(\ln D_0,\ln x)$ and truncation $xD_0^{-1}\mathrm{poly}(\ln D_0,\ln x)$, hence $O(xL^{-190})$. This error is harmless after partial summation at the indicated t.

For $|t|\le L^{50}/\ln B$, outside the principal saddle window (and throughout for the exception), the Euler deficit is $\gg u/\lambda_Y^2$. On $\ln p/\ln B\in[1-1/\lambda_Y,1]$ the density formulas give the sine-squared half-phase for principal, cosine-squared for the negative exceptional density. For the exception $1+x^{\beta-1}\cos(t\ln x)\ge(1+\cos(t\ln x))/2$; small phase keeps the cosine factor positive. For principal $|t|\ln B\ge1$. Integration over periods or distance from the nearest zero gives $\gg\lambda_Y^{-3}$ before $e^{\lambda_Y-1}$. Mellin transform is pointwise $O(Y^{\alpha-1})$ on this polynomial range. Above it prime cancellation gives deficit $\gg u$ absorbing the Mellin $L^1$ factor $O(R)$. These fit (A).

For nonprincipal, nonexceptional characters split each smooth product in the cutoff support into two shortest initial increasing groups with products $>Q$, then a tail. The Mellin cutoff discards products without both groups, since $Q^2B^2<e^{-.31}Y$. Their products lie in $(Q,QB]$ and the maximum prime of the first precedes the minimum of the second. For cutoff index j, let $G_\chi(j)$ sum $(ab)^{-\alpha-it}\chi(ab)$ over these admissible first two groups with maximum prime of the second at index ≤j. Use the binary partition of the ordered prime list. Assign each ordered pair of boundary indices (first-group maximum, second-group minimum) to the first split separating them. At any split level, the permitted groups for each side belong to disjoint intervals. For each residue r, every interval's absolute coefficient sum is bounded by its part of
$$
 \sum_{Q<a\le QB,\,a\equiv r\bmod Q}a^{-\alpha}\ll Q^{-\alpha}(1+\ln B)B^{1-\alpha}.
$$
Consequently the sum of their squares at a level is bounded by the square of this total. Orthogonality for each interval and Cauchy–Schwarz over intervals and characters give $\sum_\chi |G_\chi(j)|\le\varphi(Q)^2 Q^{-2\alpha}L^{O(1)}$, over $O(\ln B)$ levels, uniformly in j.

The Euler tail after j has modulus at most $Z_{J\setminus S'}(\alpha)e^{-.48u}$. If its first permitted prime is below $B^{1-(\ln2)/\lambda_Y}$, prime cancellation saves the upper band's weight. That upper band has weight $(1/2+o(1))u$. Otherwise the omitted weight is at least $(1/2+o(1))u$. Each difference of adjacent tails is bounded by the same upper bound times $p^{-\alpha}$. Discrete summation by parts therefore costs $O(1+u)$ times the uniform bound for $G_\chi(j)$, with the Euler saving. The normalized character sum has remaining loss $Q^{2(1-\alpha)}L^{O(1)}$. Here $Q^{2(1-\alpha)}=L^{O(1)}$ and $\ln R=O(H^2)=o(u)$, so $.48u$ absorbs the Mellin norm $O(R)$. The tail above $R^2$ is negligible even with factor Q. Thus (A).

For reduced r mod Q, $Y>S_0>e^{.62} QB$, and $0<\alpha\le1$, the normalized Gaussian sum is at most a constant times
$$
 (YQB/S_0)^{1-\alpha}Y^{\alpha-1}Z_{J\setminus S'}(\alpha)+e^{-.15(Y/S_0)^2}.
\tag{B}
$$
For products in $e^{-.31}Y$ and $e^{.31}Y$, factor off the shortest ascending prime prefix at least $e^{.31}YQ/S_0$. Its product is within factor B of this threshold. The remaining product m is between $e^{-.62}S_0/(QB)$ and $S_0/Q$. For fixed m, the prefix lies in one residue class. Summing the Gaussian along it, with normalized spacing at most one, gives (O(1/m)). Bound this by $O((S_0/(QB))^{\alpha-1}m^{-\alpha})$ and sum the Euler product. The exterior Gaussian tail gives the other term. When the progression is not coprime, divide out the fixed gcd. If it is incompatible with squarefree smoothness the sum vanishes. Otherwise scaling Y,S₀,Q by its reciprocal leaves (B) with the original Y and Q for any fixed $\alpha$, by cancellation of the scaling powers, and a subset of the Euler factors. This explains the use of (B) without a coprimality assumption in the moment bounds below.

### Pair moments on the search rectangles

Use independent discrete Gaussians of those widths and means $L_0^2$ times widths. Box tails are $O(e^{-cL^4})$. At $x=(a,b)$ let $r=a-bm$, $G_x=b^{d-3}G(a/b)$ and let H denote the homogenized varying polynomial in v. The image of the variation divided by Cb is
$$
S_x=rH(x)+(z_0b^2+z_1ab+z_2a^2)G_x .
$$
For primitive x any homogeneous degree-j evaluation onto $\mathbb Z$ is surjective: choose coefficients from highest X-degree, mod b, then divide by b recursively. Nonconstant coefficients can be $<b$. Also $(r,b^2G_x)=1$ by $G(m)=N$. Thus $S_x$ is onto.

For distinct samples let $\Delta=|a'b-ab'|>0$. There is a unit $v\bmod\Delta$ with $x'\equiv v x$: apply a Bezout functional for x, then use primitiveness of $x'$. A degree-j value pair is characterized by $h'\equiv v^j h\bmod\Delta$. After fixing h, add $(bX-aY)$ times a degree-$(j-1)$ form to hit every compatible second value, for $j\ge1$.

The image is $s'\equiv v^{d-1}s\bmod\Delta$. For $D_z=z_0+Xz_1+X^2z_2$ set $q=D_z(m)$. Then
$S_x=r(H+[z_1+z_2(X+m)]G)(x)+q b^2G_x$
with homogeneous notation. Choose q mod r and $r'$, compatible mod $g=(r,r')$ since $g\mid\Delta$ and $b^2G_x$ has degree $d-1$. The required H-type difference is divisible by $\Delta/g$ since $r'\equiv vr\bmod\Delta$ and $(r',\Delta)=g$. Incrementing q by $rr'/g$ changes it by a unit multiple of $\Delta/g$ mod $\Delta$. Indeed the numerator before division by g is
$$
r b'^2(G_{x'}-v^{d-3}G_x)+v^{d-3}G_x[b'(rb'-r'b)+r'b(b'-vb)].
$$
After division by $\Delta$, the outer terms vanish mod g and the middle is a unit. Hence zero targets have q multiples of $rr'$.

Use vanishing forms, lifts of $q=|r|$ or $|rr'|$ and carries $(-m,1,0),(0,-m,1)$. Base-m lifts have first digits $\le m$ and third $\le A^2$. Thus $F(t)=-D_z(t)G(t)/(t-m)$ has $F'=O(d^2m)$. Interpolate $H_0$ at t by descending digits (nonconstant coefficients $\le A$). Correct at $t'$ with $(bX-aY)K$, whose integer second target is compatible. Its normalized target $[F(t')-H_0(t')]/[b(t'-t)]$ is $O(d^2m/A)$. Descending interpolation gives low corrections $O(d^2m)$ and high $O(A^2)$. Widths bound scaled basis norms by $O(\sqrt d L_0^{-4})$. Free lower coefficient blocks have the same vanishing-form bound.

Only roots at residues $s\ne m\bmod p$ are labels. At $p\in J$, b is a unit. Values and jets of total order ≤3 are free, using the quadratic part of H after dividing by $X-m$ except at m, where $z_0N$ sets its value first. If $p\mid\Delta$, the difference of image values divided by their denominators to power $d-1$, then by the slope difference, reduces to the derivative mod p. CRT gives the affine image constraints and a prescribed root assignment has probability $(1+O(e^{-L^4}))/\prod p$.

Use the scaled image kernel K. With values observed, each nonfixed prime in a term has at most one active root congruence on K, because divisibility and roots at the observed slopes are determined by the values. At another labelled slope s, the product $w_*$ of the one or two vanishing forms padded by Y powers acts by $(s-m)$ times its nonzero residue. It uses only $v_0,v_1,v_2$ and has scaled length $O(B^{-2}L_0^{-4})$. It generates the quotient by CRT. Without observations use the free $v_0,v_1$ directions. For one prime these span the image of two distinct roots by Vandermonde, or a value and derivative by the determinant $(s-m)^2\ne0$. For two primes use the $v_0$ direction and CRT, as there is one equation per prime. All these directions have the same short scaled bound. Any conditioned dual vector shorter than $cL^3$ pairs with the generators by less than $1/B^2$ and must pair to zero since these pairings have denominators dividing the product of primes. Its character on the quotient is trivial, so it lies in the underlying dual whose basis lengths force it to vanish. Thus conditional dual spacing is $\gg L^3$. Packing in dimension $O(D)$ gives Poisson error $O(e^{-L^4})$. Use Gaussian completion of squares and exact image covolumes for the fiber masses.


Divide $f_i[x]$ by $b^d$, the dominant variables are $C(t-m)(v_0+t v_1)$, $t=a/b$. The other normalized widths and their first derivatives are $o(1)$ by $d^2(V_2+Z)/U=o(1)$. The design vector in units $-CmU$ and its slope divided difference have leading components $(1,t)$ and $(0,1)$ up to $o(1)$ errors. Hence first width is $\asymp CmU b^d$, second conditional width $\asymp CmU(b')^d\Delta/(bb')$. In normalized values the regression coefficient is bounded. From $C_dw\ll|P_i(t)|\ll C_d$ and the least-power c, $L_0^2w^{-3}\ll Y/S_0\ll L_0^2w^{-4}$. Thus $R\in[w^{-2.9},w^{-4.25}]$ and truncation shifts the second center relatively by $O(w^3)$. On $\Delta/(bb')>w^4$, the conditional ratio lies in $[w^{-2.8},w^{-8.25}]$ since $L_0^2 w^{-8}=o(w^{-8.25})$. Outside these cuts use the unconditional upper bound below.

Write $Y_a=Y_i(x)$ for a sample $x=(a,b)$ and abbreviate sample indices by a below. Let $Q_a$ be the product of prescribed root primes hitting its slope, including ℓ when it hits. Put
$$
 Z_i(a)={Cb\over\varphi(Cb)}F(Y_a;J\cap\operatorname{supp}C),\qquad
 \Phi_i(a)={F(Y_a/Q_a;J\cap\operatorname{supp}Q_a)\over F(Y_a;\varnothing)} .
$$
A modulus is clean if no catalogued conductor divides it. A point is clean if $Cb\prod R_i$ is clean. A pair is clean if $b\ne b'$, $\Delta>bb'w^4$, $Cbb'\Delta\prod R_i$ is clean and neither $\ell^2$ nor any $p^2$ from $R_i$ divides $\Delta$. Write $E_i(a)$ for the squarefree smoothness event. With $C_L=L^{O(1)}$, $\epsilon=w^{5/2}$, the estimates are
$$
 \begin{array}{rl}
 \Pr(E_i(a)\mid R_i)&\ll L^2 Z_i(a)\Phi_i(a),\\
 \Pr(E_i(a)E_i(a')\mid R_i)&\ll C_L^2 Z_i(a)Z_i(a')\Phi_i(a)\Phi_i(a'),\\
 \Pr(E_i(a)\mid R_i)&=Z_i(a)\Phi_i(a)(1+O(\epsilon))\quad\text{at a clean point},\\
 \Pr(E_i(a)E_i(a')\mid R_i)&=Z_i(a)Z_i(a')\Phi_i(a)\Phi_i(a')\gamma(a,a')(1+O(\epsilon))
 \quad\text{at a clean pair},
 \end{array}
 \tag{C}
$$
where $\gamma(a,a')=\prod_{d_s<p\le\sqrt B,\,p\mid\Delta}p/(p-1)$. Pair rows require distinct samples. Clean estimates use roots outside $J_m$.

Divide a one-point value by $Q_a$. The lattice step becomes $Cb$ with ℓ removed on a hit, and width $s_a/Q_a$. The progression is reduced and its allowed smooth products omit the hit primes. Apply (A) at the conditional center and use exact hit ratios in $F$: the totient change from removing ℓ is relative $O(1/\ell)$ and its Euler removal changes non-hit normalization by $O(B^{-.49})$. Error $R^{-2}+e^{-cD/H^2}$, the target-center change $O(w^{2.8})$ via $|\partial_{\ln Y}F|\ll F$, and the exponentially small prime changes fit $\epsilon=w^{5/2}$. Use (B). At one point $Q\le Cb$ after division and $Y/S_0\le\mathrm{poly}(L)$, giving saddle comparison $L^{11/6+o(1)}\le L^2$ from $YQB/S_0\le B^{4+o(1)}$. In all these applications the logarithm of $YQB/S_0$ in (B) is $O(DH)$, also at the smallest two-point width, since the step and width share $C\Delta$ up to denominator and root-prime factors. Thus $(1-\alpha)\ln(YQB/S_0)=O(H)$ and normalization costs $C_L$ including the saddle factor. Center errors and Gaussian tails here are negligible relative to the indicated estimates.

The second step before division is $Cb'\Delta$ times forced primes hitting only $a'$. After division it is $Cb'\Delta/Q_{\rm both}$, removing ℓ from C on a hit, where $Q_{\rm both}$ multiplies shared forced primes. Its width is $s_{a'|a}/Q_{a'}$. Inert constraints impose no factor. At primes of $\Delta$ outside C the second residue is the first times the unit $v^d$. For clean pairs remove shared forced primes; first smoothness implies coprimality at primes outside J, giving totient ratio $\gamma(1+O(B^{-1/2}\ln A))$. Exclude other J-divisors of the first value at relative cost $O(p^{-\alpha_*})$ by (A) after division by p. This times $C_L$ and summed over $O(L)$ divisors is $O(B^{-.49})$. A shared simple ℓ root when $\ell\parallel\Delta$ forbids one first-quotient residue mod ℓ at relative cost $O(1/\ell)$ by (A). For unclean pairs use (B) after removing the fixed common gcd.

### Concentration after centering

Give the windows equal masses. In each window first choose a denominator prime b uniformly and then an integer a in it uniformly. Use $\asymp A/\ln A$ denominators and $\asymp Aw$ numerators per b. At fixed b a slope class mod $hQ$ is one class of a. For $h\le L^{19}$ squarefree supported on $d_s<p\le\sqrt B$ and Q a product of ≤2 primes in J, differentiable weight f has class mean equal to its full mean divided by hQ, with error $O(\|f\|_{\rm sc}E_B/(hQ))$, $E_B=L^{-3}$. The scaled norm bounds $|f|+(Aw/L)|\partial_a f|$. The endpoint and within-block errors fit because $A/B^2=L^{C_A+2\kappa+o(1)}$. Sum over b. Window distances bound log and center derivatives by $O(d/(Aw))$. On each fixed hit type, use $|\partial_{\ln Y}F|\ll F$ for both parts of each hit ratio; the weight derivatives are $O(d/(Aw))$ times their type scale, including the constant-degree log products.

For nonslope-m roots outside $J_m$, put $z_p(a)=p^{\alpha_*/2}1_{a/b=r\bmod p}$ at coordinate ((i,p,r)). Let $L(a)$ have components $\ln|a/b-\rho_{i,s}|+\ln(b/A)-\overline L_{i,s}$, subtracting each coordinate mean under $\pi$. Define $r(a)=(1,z(a),L(a))$, $W(a)=\pi(a)/(Z_1(a)Z_2(a))$. Form $\widehat C=\sum_a W(a)1_{E_1(a)E_2(a)}$ and $\widehat H=\sum_a W(a)1_{E_1(a)E_2(a)}r(a)r(a)^\top$, before deleting bad roots or columns. The model matrix $U_a$ has the outer product of $(1,(m_p),L(a))$, using m_p in the field. Replace the diagonals for root coordinates by $d_p$, and same-field distinct-prime entries by the exact two-prime expression preceding (A). Same-prime entries of distinct coordinates can be assigned the simple outer-product entries; they will be bounded directly. Put $U_*=\sum_a\pi(a)U_a$. For coordinate pairs not on distinct roots of the same rational prime set
$$
 M_{\alpha\beta}=M_\alpha M_\beta,\quad
 M_0=1, M_{(i,p,r)}=p^{-\alpha_*/2}, M_{\rm \log}=1000H,
$$
with $M_{\alpha\alpha}=1$ for root diagonals. Exclude pairs of distinct roots over one prime. Conditioning on prescribed roots,
$$
 \mathbb E[(\widehat H_{\alpha\beta}-\widehat C U_{*,\alpha\beta})^2\mid R_1,R_2]
 \le M_{\alpha\beta}^2 E,\qquad E=L^{-5}.
 \tag{D}
$$
For fixed ℓ roots no conditioning is needed; $\widehat C=1+o(1)$ with probability (1-o(1)).

In the entry sum set $g=r_\alpha r_\beta-U_{*,\alpha\beta}$ and $\Pi=\Phi_1\Phi_2$. Partition by hits on the at most two entry primes, splitting a hit at ℓ by its actual simple root; the hit modulus $Q'\le B^2$, each type has mass $O(1/Q')$. Except for unintended ℓ hits, $|g|\Pi\ll Q'M_{\alpha\beta}$. If ℓ is absent from the entry, its hit factor is $O(\ell^{1-\alpha_*})\le L^{.4}$ and two-point weights cost $\le L$, since field two is rootless at ℓ. Without an extra modulus, unintended ℓ hits cost relative $O(d/\ell+dQ'/(Aw))$. With $L$ hit weights and $C_L^4$ from (C), this is $o(E_B^2)$ off diagonal. In the model average on one class mod $h\le L^{19}$ the relative cost is $O(d/\ell+dhQ'/(Aw))$, giving $o(E_B)$ after hit weights. In the diagonal bound retain the polynomial weight. If ℓ is an entry prime it is already included in $Q'$.


In (C), nonclean cost is type-relative mass times $O(C_L^4 M_{\alpha\beta}^2)$ and diagonals cancel an inverse $Z_i$ per field. Effective PNT gives $-\phi'/\ln B=J(\lambda_Y)+o(1)$ and $\phi=P(\lambda_Y)+o(1)$ by partial summation, since their log-scale weights grow only polynomially in L and quadratic Euler terms are negligible. Thus $\lambda_Y=J^{-1}(\ln Y/\ln B)+o(1/u_*)$. Joint inverse log is at most $2b_*+(2\lambda(C_A d_*+\kappa u_*)/b_*+o(1))H+5H$. Use $G'=\lambda\sim H/3$, $G''=O(1/u_*)$ and joint curvature cost $H+o(H)$. The diagonal divides this factor times $M_{\alpha\beta}^2 L^{O(1)}B^2$ by $A^2w$ by hit densities. $2\ln B=2b_*-2\kappa H+O(1)$ cancels the $\kappa$ shift to $o(H)$ as $u_*\lambda/b_*\to1$. With $2d_*\lambda/b_*\to\xi/(1+\xi)<.46$, the reserve exceeds $(1.54C_A-5)H$, absorbing $L^{20}$ for $1/w\le L^9$, hit weights $L$, one-point factors $L^4$, $\ln A\le L$, and inverse target $L^5$. In (B), $S_0/(QB)\gg mU(A/2)^d/(A^3B^4)\to\infty$, and $YQB/S_0\ll\mathrm{poly}(L)Cb(b')^2 B^4=B^{11+o(1)}$ by the widths and cancellation of $C_d$. Use original $\alpha_Y$. Gcd scaling preserves normalized mass and the combined main term in (B), and Euler removals only help. Dividing by F(Y) costs $(YQB/S_0)^{1-\alpha_Y}\sqrt{\phi''}=L^{25/6+o(1)}$ since $\lambda_Y\sim H/3$. The exact ratios $\Phi$ are bounded below, so $C_L\le L^{17/4}$. For the clean error, pair-type mass cancels both $Q'$ factors in $|g|\Pi$, with at most $O(d^2)$ choices when an entry hits ℓ. Since $\gamma^2=O((\ln B)^2)$, the clean error is $O(M_{\alpha\beta}^2 w^{5/2} L^4)=o(M_{\alpha\beta}^2E)$. Close slopes cost $O(w^3+Q^\prime/(Aw))$, which times $C_L^4d^2\le L^{17.8}$ is $o(E)$. Equal b, or a denominator dividing any catalogued conductor, cost $e^{-\Omega(DH)}$ by denominator and catalogue counts. Forced prime squares in $\Delta$ cost $O(B^{-1/2}+B^2/(Aw))$ by slope progression counting. For clean root types, if a catalogued $d_0$ divides $Cbb^\prime\Delta\prod R_i$ with both denominator primes avoided, its primes avoid ℓ and all prescribed root primes. Then $s=d_0/\gcd(d_0,P_0)>D_0^{.99}$ divides $\Delta$, because $P_0<D_0^{.01}$. At fixed x the second hit type of modulus $Q'$, and $s\mid\Delta$ form an index $sQ'$ lattice in $\mathbb Z^2$, since x is primitive and $(s,Q')=1$. Its primitive points in a box of radius $A$ number $O(1+A^2/(sQ'))$: if $\lambda_2>\sqrt2 A$ all points are collinear, else a reduced basis bounds the count by $O(A^2/\det)$. The type-relative cost is $O((\ln A)/w\,(1/s+Q'/A^2))$, by sample counts. Sum over $e^{O(H^2)}$ conductors, using $s>D_0^{.99}$. Exceptional masses sum to $o(E/C_L^4)$.

On clean pairs the main term in the centered variance is the double sum of
$\pi(a)\pi(a')g(a)g(a')\Pi(a)\Pi(a')\gamma(a,a')^2$. Extend over all pairs: the artificial exceptional terms cost only $\gamma^2\ll L^2$ times their weighted mass, while actual terms use (C). Expand $\gamma^2$ as a sum of $\eta(h)1_{h\mid\Delta}$, where h is squarefree with primes $d_s<p\le\sqrt B$ and $\eta(p)=(2p-1)/(p-1)^2$. For $h>L^{19}$ use a shortest divisor prefix $h_0$ in $(L^{19},L^{19}\sqrt B]$. Cost is $O((\ln A)/w\,(1/h_0+B^2/A^2))$ by the same primitive lattice bound. The tail is $o(E_B^2)$ since $h_0>L^{19}$, $(\ln A)(\ln B)^4/w\le L^{11}$ and $\prod(1+\eta(p))\ll(\ln B)^4$. For $h\le L^{19}$ and one slope class mod h, omission of unintended ℓ hits costs $o(M_{\alpha\beta}E_B/h)$. For the other primes, the pointwise product (r_\alpha r_\beta\Pi) is represented on its required hit progression by (Q,U_{a,\alpha\beta}) exactly, by the one- and two-prime ratios defining (U_a). For (Pi) alone the extra hit factors change its unrestricted average by relative (O(B^{-.49})), as each has density 1/p and ratio (O(p^{1-\alpha_*})). The progression averaging lemma therefore bounds
$$
 \left|\sum_{a/b\equiv r\bmod h}\pi(a)g(a)\Pi(a)\right|
 \ll M_{\alpha\beta}E_B/h.
$$
The main terms cancel by $U_*$. Summing the squares of these class averages against $\eta(h)$ costs $O(M_{\alpha\beta}^2E_B^2)$, since there are ≤ $h$ classes and $\sum_h\eta(h)/h=O(1)$ by the convergent prime product. This proves (D), including all preceding errors. Without prescribed roots, 1-point averaging gives $\mathbb E\widehat C=1+o(1)$ and the 2-point estimate gives variance $O(\sum_{p>d_s}p^{-2})+o(1)$ from the nontrivial terms of the γ expansion, hence the asserted normalizer concentration.

### Preserving rank while deleting bad relations

Let $\mu(F)=\sum_{(i,p,r)\in F} p^{-\alpha_*}$, and $w_i=(p^{-\alpha_*/2}\ln p)$ on the roots of field i outside $J_m$. The CRT and jet arguments give the two-prime probabilities and two independent constraints for multiple roots at labelled slopes. Shared roots constrain two independent fields. Summing probabilities gives, with probability (1-o(1)), $\mu(F_i)\le3u$, $|w_i|^2=(1+o(1))\phi''(\alpha_*)$, and total bad-root mass outside $J_m$ at most $B^{-.4}$. Each mean root count is $1+O(1/p)$ except ℓ. Two-prime independence gives variances $B^{-.49}L^{O(1)}$. Removing medium primes costs negligible weight.

Put $T=\widehat H-\widehat C U_*$. At roots outside $J_m$ the following events all hold with probability (1-o(1)) by (D) and Markov. The squared Frobenius sum $F^2$ over all entries except root diagonals and pairs of distinct roots over the same prime, and $D_A=\sum_p p^{-\alpha_*}T_{pp}^2$ over root diagonals, are $\le E^{.85}$. The sum $F_\ell^2$ of the squares over entries from ℓ roots to other-prime roots is $\le \ell^{-\alpha_*}E^{.85}$. Put $\tau=E^{1/4}$. The mass of roots with $|T_{pp}|>\tau$ is $o(E^{.32})$, and no ℓ root reaches that threshold. To justify the sums over random indices, multiply the entry bound conditioned on each ordered pair of roots by its probability, which is (O(1/p)) or (O(1/(pp'))) unless the ℓ root is deterministic. Window distances and $b/A\in[1/2,1]$ bound logs by $1000H$, with square scale sum $O(dH^2)$. The root sum is $O(u+d)$ by the prime estimate, counting at most d fixed roots at ℓ. Pair probabilities give total scale $O((dH^2+u+d)^2)=o(E^{-.15})$ for $F^2$ and $F_\ell^2/\ell^{-\alpha_*}$. Diagonal scales are $O(u+d)$ and at most d for ℓ tests. Bound diagonal mass by $D_A/\tau^2$.

For deleted roots D write $\Delta_p(D)=\sum W(a) z_p(a)^2$ over raw smooth columns meeting a deleted root, and $W_D=\sum W(a)$ over those columns. Delete all medium roots initially. Their expected $W_D$, $\sum_{p\notin J_m}p^{-\alpha_*}\Delta_p(D)$, and $\sum_{l\mid\ell}\Delta_l(D)$ are each $\ll B^{-.48}$. In fact use the one-point upper bound for an extra prescribed medium-prime hit, with the extra probability (1/p) and the ratio $O(p^{1-\alpha_*})$, and sum over $|J_m|$. Another root condition supplies the other moment; use (B) via (C) if unclean. Markov gives all three bounds $B^{-.46}$.

Also discard every column with a smooth value divisible by p at slope m mod p. For $p\ne\ell$ divide the one-point Gaussian by p; the normalized marginal then gains $1/p$, and (B) bounds the remaining squarefree average by $L^{O(1)}p^{1-\alpha_*}$ times $Z_i(x)\Phi_\ell(x)$, since p is coprime to Cb. Such slopes have mass $O(1/p)$ by numerator progression counting. Thus the expected lost weight is $L^{O(1)}\sum_{p\in J}p^{-1-\alpha_*}\ll B^{-.48}$. Weight by at most $8u$ for the root-weighted loss sum. For ℓ-root loss additionally restrict to one of its d slope classes, bringing factor $O(d/\ell)$ because $p\ell\le B^2$, while the hit ratio times $\ell^{\alpha_*}$ costs $L^{O(1)}\ell$. There is no slope-m hit at ℓ. Thus the same bound holds for all three losses; add them to the initial medium losses and use Markov. Include these columns in every loss $\Delta_p(D)$ and $W_D$ and discard them in the final certificate.

Work on the intersection of all these events and on the search rectangle. Start by deleting the medium roots, the bad roots, and root diagonals exceeding $\tau$. All ℓ roots are good. The nonmedium deletion mass starts at most $E^{.32}/2$. Repeatedly delete any remaining root p with $\Delta_p(D)>\delta=E^{.21}$, using simultaneous stages. The mass of nonmedium deletions stays at most $\mu_*=E^{.32}$ and all ℓ roots survive. For distinct primes the union bound is
$$
 \Delta_p(D)\le \Delta_p(D_{\rm med})+
 \sum_{q\in D\setminus D_{\rm med},\,q\ne p}
 p^{\alpha_*/2}q^{-\alpha_*/2}\widehat H_{pq}.
$$
Here q≠p in the sum is a different rational prime. A root not initially bad never shares a hit in the same prime with another root: distinct same-field residues are disjoint, and cross-field shared roots were classified as bad. The model term $U_{*,pq}\le 2(pq)^{-\alpha_*/2}$ follows from the saddle ratios. The error for ℓ is bounded by $\ell^{\alpha_*/2}F_\ell\sqrt{\mu_*}\ll\delta$, together with the small medium loss and $O(\mu_*)$ model charge. For all newly deleted roots up to the next stage, apply the same union bound at each first crossing, with the current deletion set before that stage as the upper set. Multiply by $p^{-\alpha_*}$, sum, and use Cauchy–Schwarz for the T term. If their total mass is x, the inequality is
$\delta x/2\le B^{-.46}+F\sqrt{x\mu_*}$
once the constant model term is absorbed, since $\mu_*\ll\delta$. The inequality $F\sqrt{x\mu_*}\le\delta x/4+F^2\mu_*/\delta$ gives $x\le 4B^{-.46}/\delta+4F^2\mu_*/\delta^2<\mu_*/2$. This proves the induction until no more roots are deleted.

Restrict to $F_*$ and the columns meeting no deleted or slope-m root. The lost weight is $O(\mu_*)$ by the medium bound and $\sum_{q\in D\setminus D_{\rm med}}q^{-\alpha_*}\widehat H_{qq}$, using $D_A$ and the model diagonal. Each column has $O(u)$ hits since its squarefree values are $O(X_0)$ and their primes exceed $\sqrt B$. Cauchy–Schwarz bounds the lost Gram norm by $O(dH^2\mu_*+u\delta)=o(D^{-2})$ ($u\delta=O(DL^{-1.05})$), using squared norm $O(dH^2)$ on constant and log coordinates and $\Delta_p\le\delta$ on roots. The retained Gram differs from $\widehat C U_*|_{F_*}$ by $o(D^{-2})$: the off-diagonal and diagonal errors contribute $F+\tau$, and the same-prime distinct-root entries vanish on these rows with model operator norm $O(dB^{-.49})$ by their diagonal blocks.

Bound the model Gram on the root-orthogonal subspace with arbitrary log coefficients. Let $w_i$ now be restricted to F*. Its squared norm is still comparable to $\phi''(\alpha_*)$ since only $\mu_*$ weight of nonmedium roots was removed. On vectors with root coefficients $y_{F_i}\perp w_i$, the quadratic form of $U_*$ has lower bound
$$
 c\|y_F\|^2+{c\over u}\sum_a\pi(a)(y_0+\langle y_{\rm \log},L(a)\rangle)^2 .
$$
Write the model as the outer product plus diagonal $d_p-m_p^2=1+O(u^{-1})$ on roots, with same-field correction $-c c^\top$ up to $O(u^{-1})$ in operator norm, including its diagonal adjustments. Correlation coordinates are $c_p=w_{i,p}/\sqrt{\phi''(\alpha_{Y_i(a)})}(1+O(u^{-1}))$, so orthogonality makes its projection cost $O(u^{-2})\|y_{F_i}\|^2$. The outer product itself is $(g_a+z_a)^2$ where $g_a=y_0+\langle y_{\rm \log},L(a)\rangle$ and $z_a=\langle (m_p),y_F\rangle$ satisfies $z_a^2\ll u\|y_F\|^2$. Use $(g+z)^2\ge g^2/2-z^2$ with a small coefficient over u to absorb the negative term. Subtract the mean log vectors of the two intervals for each root. The common $\ln(b/A)$ cancels, and the matrix has diagonal magnitudes $>1/2$ and off-diagonal norm $O(d^3w)=o(1)$. Equal masses and Jensen give $\sum_a\pi(a)g_a^2\gg\|y_{\log}\|^2/d$. Centering gives $\sum_a\pi(a)g_a^2\ge y_0^2$, hence gap $\gg1/(ud)\gg D^{-2}$.

For a retained column the exact identity
$\sum_{p\in F_i}p^{-\alpha_*/2}\ln p\,z_p(a)=C_i^{\log}+\sum_s[\ln|a/b-\theta_{i,s}|+\ln(b/A)-\overline L_{i,s}]$
holds with $C_i^{\log}=\ln X_0+\sum_s\overline L_{i,s}$ by squarefreeness and complete retention of each surviving value's primes. Add $t_iw_i$ to each root block to make it orthogonal to $w_i$. Subtract $t_i$ from its log coefficients and $\sum_i t_iC_i^{\log}$ from the constant. The form is unchanged. Original log coefficients sum to zero per field, so their transformed means recover $t_i$. Compare Grams on that subspace. Model and perturbed norms are $O(L^4)$ from the scales and saddle corrections. True logs differ by $O(w)$ each, hence weighted square norm $O(dw^2)$ and Gram change $O(L^3w)=o(D^{-2})$. The gap and injectivity give row span.

There are $(1/2-o(1))B/\ln B$ good ℓ.

## Separating the two coefficient searches

At ℓ fix $U_*$ on potential nonslope-m labels $(i,p,r)$. Let $F_i^+$ denote all actual nonslope-m labels and $w_i^+=(p^{-\alpha_*/2}\ln p)_{F_i^+}$. For $S\subset J\setminus\{\ell\}$ charge:

- Independent of S charge $4(\widehat C-1)^2$ and, per field, $(\mu(F_i^+)/u-1)^2+16(\|w_i^+\|^2/\phi''-1)^2$. Charge $B^{.4}$ times bad-root mass on all labels, bounding its indicators by sums of multiple- and shared-root indicators.
- On labels outside S charge the squares defining $F^2,D_A,F_\ell^2$ divided by their thresholds. Include label existence indicators and the ℓ diagonal squares over $\tau^2$. Mass with error beyond $\tau$ is at most $D_A/\tau^2\le E^{.35}$.
- For each deleted p charge $e^{-H^3}$ and
  $B^{.46}\sum_a W(a)1_{E_1(a)E_2(a)}(1+8u+\ell^{\alpha_*}1_{\ell\mid f_1[x]})\sum_i1_{p\mid f_i[x]}$.
  Also charge the displayed sum for every p with extra slope-m indicator, independent of S. At most $8u$ hits per column gives the three initial loss bounds.

Penalty below 1 gives $\widehat C\in(1/2,3/2)$, root mass below $2u$, and all-label squared norms between $3\phi''/4$ and $5\phi''/4$. Deleting at most $e^{H^3}$ primes removes norm squared at most $e^{H^3}dB^{-.49}(\ln B)^2=o(1)$, so the retained norms stay comparable to $\phi''$. Thus the deletion and rank argument applies. At good ℓ, $S=J_m$ has mean $o(1)$ by (D), second moments and initial losses. Including medium primes in mass, norm and bad-root charges is negligible by $|J_m|\le e^{O(H^2)}$ and the same deterministic bound even with $B^{.4}$.

Conditioning on the boxes preserves mean $o(1)$ by nonnegativity and box probability $1-o(1)$. Within them, fix field-two digits and average all charges. The S-independent part is fixed. An entry costs its nonnegative mean unless a labelled prime is deleted, so give it a private paying variable. Round nonnegative upper costs on grid $2^{-L_0^2}$ with total excess $o(1/L^2)$. Raise uncovered constraints' duals until a variable tightens, then choose it. Chosen variables stay tight. At most three variables per constraint gives factor three, also after adding the constants.

Batch field-two digit covers to get upper mean below $1/64$ by comparison to $S=J_m$. Freeze S. Minimize upper means of descending high coefficients, then jointly the last two, reaching mean below $1/8$. Batch field-one digits and repeat with S fixed to reach penalty below 1. The $O(d)$ choices lose $o(1)$. Check orders.

### Conditional means and time

Each factor uses up to two observations and two nonfixed primes (also all-label squares), with $P'\le B^2$. Multiply independent field factors. At most $A^2$ samples and $2B^2+2d+1$ labels. Test fixed fields directly. With no values use affine index and Poisson.

Fixing digits and top i leaves H of degree $d-2-i$ and multiplier $Cb^{i+1}r$. Early output periods $Q_x^0=Cb^{i+1}|r|\Delta$ (or $Cb\Delta$ if free) give $\le\Delta$ mark pairs by the degree congruence. One point uses $\Delta=1$. Short vanishing forms (free $v_2$) make off-slope constraints independent $1/p$ factors by CRT and Poisson. Other constraints force prime divisors of y. Preset ℓ tests use slopes; bad roots need no observations. If $p\mid Q_x^0$, the mark fixes the p test. Use original Gaussian covolume. Late scans keep $P'$.

For $i\le\lfloor2(d-3)/3\rfloor-r_0$ use include/skip DP for squarefree values on residues mod $Q_x^0$ and rounded logs at $h=2^{-\lfloor(98/5) D_0'H_0\rfloor}$. Tape-sort/merge each prime update. Prune above $\ln(3X_0)+2Bh$. Counts are $O(X_0)$. Restore signs and keep $|y|\le3X_0$ up to rounding. Each mark contributes $O(X_0/Q_x^0+1)$, compensating covolume as $Q_x^0<X_0$. For $S=e^{DH}$ eventually $B,Z_i^{-1}\le S^{1.22}$ and $A\le S^{2.44}$, since $3\eta\le48.6<3.66^3$ and the normalizer log is $b_*+O(H)$. Relative widths are $e^{-O(D+H)}$ and $t e^{-O(D+H)}$ for slope gap t. Regression, $O(Bh)$ log rounding and polynomial box derivatives give probability error $\le hS^{1.22+o(1)}/t$ plus tails. For fixed $(a,b)$ each signed nonzero determinant gives $\le3$ second samples (their $b'$ differ by multiples of $b>A/2$). Mass $O(\ln A/(A^2w))$ and $1/t\le A^2/k$ give mean $O((\ln A)^2/w)$. One value uses factor 1.

Factor out the saddle scale $Y^{\alpha_Y-1}Z_{J\setminus J'}(\alpha_Y)$ ($J'$ removed). Then $Y^{it}Z_{J\setminus J'}(\alpha_Y+it)/Z_{J\setminus J'}(\alpha_Y)$ has modulus $\le1$ and polynomial derivatives by the prime sums. Its integral is comparable to $1/\sqrt{\phi''}$, so mesh integration has relative error $h\,\mathrm{poly}(L)$. Use log sums and exponentiation after bisection. Gaussian normalization has the same accuracy.

Strip observation masses of total $\le1$ per pattern. $F^2$ has $\le S^{4.88+o(1)}$ patterns and weight $S^{7.32+o(1)}$ (four inverse $Z_i$, four roots). $F_\ell^2$ adds $S^{1.22}$ but has $O(dB^2)$ patterns. Diagonals have one label, $\widehat C$ none. Root-only charges cost less ($O(B^3)$ bad-root patterns at $B^{.4}$). Losses have $O(B)$ patterns, two inverse $Z_i$ and $\ell^{\alpha_*}B^{.46}\mathrm{poly}(L)$. Average log means and $U_*$ over unit mass. Factor errors with the mean inverse gap cost $\le hS^{7.32+4.88+1.22+o(1)}$, other groups less. Scalar error $h\,\mathrm{poly}(L)$ per product costs less before cancellation. Thus $hS^{13.55}$ suffices.

For fixed early stage and ℓ, key tables by ordered sample pair and side, with singletons. Degree and modulus are independent of coefficient options and initial triples. Put $M_p$ for multiplication by p on residues and addition of its integer rounded log bin. The include/skip table is $\prod_{p\in J}(1+M_p)$ applied to the unit product. To require a forced $p\nmid Q_x^0$, apply $M_p/(1+M_p)=\sum_{j\ge1}(-1)^{j-1}M_p^j$ to that table, truncated at the largest bin. Increments $\ge(\ln p)/(2h)$ give polynomially many powers. Reverse bin shifts and residue powers for cell queries, combining both filters if needed. Forward shifts preserve discarded bins.

Sort all in-range cell queries (options, terms, marks, bins) by table and cell. Merge once, copy matches, then regroup and sum signed counts exactly before Gaussian integration. Beyond the scan this costs $S^{O(1)}$ per option. Initial total $me^{O(DH)}+Z^2Z'e^{O(DH)}$.

On $|z|\le L_0^2+1$, the first $10L_0^4$ terms of $e^{-z^2/2}$ have error $\le e^{-L^3}$ by Stirling. Use Poisson normalizers and $2^{-L_0^C}$ grid (large fixed C). Degrees and log amplitudes allow accurate exact polynomial-bit prefixes.

Early, sort signed bin representatives by value in each marked pair. The first Gaussian coordinate is cut to its band. The second's affine band gives a monotone interval for each first value, reversing order for negative regression. Expand the polynomial density in the two values divided by $X_0$. Two prefix scans give count-weighted power sums over each interval. Apply the polynomial coefficients at the first value and its count. Cost is linear in list lengths times $\mathrm{poly}(L)$. Covolume/count compensation bounds the polynomial error by $e^{-L^3}S^{O(1)}$. Boundary tails are negligible. One observation uses one list.

Late at stage $1\le i\le d-3$, enumerate all options for coefficient i with the remaining high choices as $(2L_0^2V_0)^{d-3-i+1}B^2$ tuples, with $B^2$ for $v_2$. Accumulate means by option. The final low pair is tested directly. Sieve $s=bv_0+av_1$ over the projected box of length $R=O(AU L_0^2)$ for the nonzero affine values $y=o+qs$. For each $p\in J$ visit the hit progression (stride p) or, for $p\mid q$, all or none. At most $O(\ln|q|)$ divide q. Sort by s and multiply hit primes; keep when the product equals $|y|$, including empty hits. Cost $\mathrm{poly}(L)(R+B)$ by $\sum_{p\le B}1/p=O(\ln B)$.  For one observation sum the Gaussian polynomial along the allowed $v_1$ progressions using $v_0=(s-av_1)/b$ and binomial power sums. For two with $\Delta=ba'-ab'>0$ use
$$
v_0=(a's-as')/\Delta,\qquad v_1=(bs'-b's)/\Delta .
$$
Mark admissible residues mod $\Delta P'$, at most $P'$ partners per endpoint. Merge-spool each smooth value to its incident pairs, and sort by pair and value. The box gives unique preimages and monotone bounds for $s'$ in s. Expand the Gaussian polynomial through that inverse, sum by prefix powers over each interval and weight by high-tuple mass. At most $O(L_0^4U^2)$ points compensate inverse $U^2$ normalization, so error is exponentially small.


Put $S=e^{DH}$, $g=13.60$, $\beta=1.217$. Then $h^{-1}\le S^g$, $he^{13.55DH}=o(L^{-3})$, $B\le S^\beta$, $A\le S^{2\beta}$ by $3\eta\le48.6<(3\beta)^3$. Beyond $mA^i$ and mesh, early exponents are $9\beta$ for $P_0A^4B$, $8\beta$ table keys, $\beta$ record updates and $\beta$ outer ℓ work, up to $o(1)$. Thus overhead $19\beta+o(1)<23.15$. Late beyond $mA^{2(d-2-i)}$ adds $6(.822)/3+2\beta$ for high boxes, $2\beta$ for low scan, $12\beta$ terms, $2\beta$ spooling, $\beta$ outer with the candidate included in the high-tuple count. Preparation, covers and certificates add $S^{O(1)}$.

Put $k=d-3\equiv1\pmod3$, and $r_0=1$. Early extra over $mA^{2k/3}$ is at most $23.15+13.60-2.4(1+2/3)=32.75DH$. Late $i\ge\lfloor2k/3\rfloor$ costs at most $10/3$ additional powers of A, for an overhead of at most $6(.822)/3+19\beta+(20/3)\beta<32.9DH$. In $\ln m+(2/3)k\ln A$, joint rounding besides the sample reserve is $b_*[\Delta_d(4/3-1/\xi)-4/3]+o(DH)<-1.077b_*+o(DH)$. Save $1.29DH$ since $b_*>1.2DH$. The sample reserve is $\le(2/3)(.822)C_A DH=9.042DH$. Thus total overhead $32.9+9.042-1.29=40.652<41$. Digit/final costs at $2\ln m+O(DH)$ and saturation/split at $(3\ln2+o(1))T$ are smaller by order T. Use monotonicity.

## Strict growth comparison

Accepted level 3 24fc4739-7b64-40d2-869f-b251f6e412b5 gives $2^{O(n/L(n)^\gamma)}$, $L(n)=\log_2(n+2)$, $\gamma=\log_2(12/11)/2$. The exponent is $o(n/L(n)^\gamma)$, so the class is contained and every member is little-o of $2^{n/L(n)^\gamma}$. Hence level 4.
