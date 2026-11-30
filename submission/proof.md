# Factoring

Put $L_n=(n+2)\ln2,H_n=\ln L_n,D_n=(L_n/H_n)^{1/3}$. Time is $O(\exp(2L_n/d_*(L_n;1)+20D_nH_n))$.

Return 2 on empty input and 1 on 1. Use AKS, even splits and binary power tests through exponent n. Verify splits and recurse to the least prime leaf. Set $L=\ln N,H=\ln L,D=(L/H)^{1/3},T=D^2H$. Guard divisions, rank and sizes; trial-divide on failure (eventually excluded). Use two nearest-first stacks per tape. Read LSB first, push MSB first, haltList.

## Splitting with a known order multiple

Split exact powers. Adapt Cogentic 1.2(a), 4a7bc8ab. For odd N, $M=2^t v$, v odd, and $p-1\mid M$ for all $p\mid N$, test $\gcd(z,N)$ and $\gcd(z^{2^jv}-1,N)$ for $0\le j\le t$. Without splits the last gcd is N for units, and reduction mod p preserves the two-power orders by odd kernels. The orders agree, since mixed signs split N. If valuations $v_2(p-1)$ differ, use the quadratic character at an unknown maximal-valuation q. Otherwise use the product of two different factors' quadratic characters, with modulus q their product. A negative sign forces a split.

For dyadic $L\le\ln q<2L$ put $K=\lfloor\sqrt L\rfloor$, $u=\lfloor\sqrt L/(100\log_2 L)\rfloor$, $X=q^{1/3}$, $Y=\lfloor X^{1/u}\rfloor$. Enumerate scales with test limit $2^{\lceil2000\sqrt L\log_2 L\rceil}\ge Y$ eventually. For $q_i=-1$ and the first K primes, their absolute product P has $\ln P=(1/2+o(1))\sqrt L\ln L$. Trial-divide first through $2^{\lceil10000\sqrt{n+2}\log_2(n+2)\rceil}$ capped at $N-1$, making short test norms coprime to N.

Without a split select $\zeta=q_*^v$ of maximal two-order $2^r$. Recover $q_i^v=\zeta^{m_i}$ by low-to-high bit lifting: a successive power isolates a uniform sign, or splits by mixed signs. For $i\ne *$, $d_i=q_iq_*^{\delta_i}$ with $\delta_i=m_i\bmod2$ has root $d_i^{(v+1)/2}\zeta^{-(m_i+\delta_i)/2}$ modulo N. Independent squareclasses give compatible radical products (remove repeated primes) for quadratic fields $F_b$ indexed by nonzero binary vectors b and their biquadratic composita $E_{b,c}$. Signed conjugate sums show that 2 or 4 times the ring of integers lies in the respective radical span, so evaluate with these denominators inverted. The radical bases bound discriminants by $4P$ and $256P^3$.

Enumerate ideal Hermite bases of determinant $\le Z$, with Z the rounded $\sqrt{4P}Y$ or $(256P^3)^4$ in quadratic or biquadratic fields. Check closure. Use characteristic polynomials and Hermite reduction on the 256 quarter-radical residue classes for integral bases. Imaginary quadratic norm ellipses enumerate generators and units in $\mathrm{poly}(Z,D)$.

For real D remove content. Closure gives $I(a,b)=a\mathbb Z+(b+\sqrt D)\mathbb Z/2$. Multiply by $\rho=(\sqrt D-b)/(2a)$ to obtain $I(a',-b)$, $a'=|D-b^2|/(4a)$. Center b mod $2a$ for $a>\sqrt D$ to shrink fourfold. Otherwise normalize $\sqrt D-2a<b<\sqrt D$. If $2a>\sqrt D+b$, then $|b|<\sqrt D$ and $2a'<\sqrt D-|b|$, so the next step yields $0<\sqrt D-b'<2a'<\sqrt D+b'$. Work is $O(1+\ln Z)$ steps.

Among reduced pairs use the same map with $b'\equiv-b\bmod2a'$ below $\sqrt D$. Since $\sqrt D-b<2a'<\sqrt D+b$, we have $a'<\sqrt D$ and $b'=-b+2ja'$ with $j\ge1$, hence $2a'\le b'+b< b'+\sqrt D$. Reverse using b in $(\sqrt D-2a',\sqrt D)$ of class $-b'$, recovering a. This permutes at most D pairs. Invert the cycle multiplier from reduced $O_F$ to obtain $\varepsilon>1$ in the first embedding.

For a principal reduced ideal scale its generator $\gamma$ with first embedding in $(0,1)$ using $\varepsilon$. The backward step divides it by $\rho_-\in(0,1)$ and cannot exceed 1. Otherwise $|\sigma_2\gamma|<(\sqrt D+b_-)/2$ from $|N\gamma|=a$ and $\sigma_1\gamma>\rho_-$. Write the predecessor generator $a_-s+t(b_-+\sqrt D)/2$, giving $\gamma=at+s(\sqrt D-b_-)/2$. The embedding bounds give $|s|<2$. If $s=0$ the first embedding is integral; if $s=1$ then $t\le0$, and if $s=-1$ then $t\ge1$, both contradicting the second bound. The finite multiplier gap forces a visit to 1, proving cycle completeness and unit generation modulo sign. Undo tracked multipliers and content to recover exact generators. The $\le D+O(1+\ln Z)$ multipliers have $O(\log(D+Z+2))$ bits, so exact arithmetic has polynomial growth.

For biquadratic J compute $(J\tau_i(J))\cap O_{F_i}$ for the fixing involutions. If $J=(\beta)$ contraction gives $(N_{E/F_i}\beta)$ of norm $a=NJ$. Require the norm matches and recover quadratic generators $\gamma_i$. A real subfield unit $\varepsilon_i$ norms to its own square there and to $\pm1$ at either other field. Multiplying a generator by them makes each real relative norm one of $\pm\gamma_i,\pm\gamma_i\varepsilon_i$ simultaneously. For each imaginary field enumerate $\gamma_i$ times its finite units. For each norm choice $\delta_i$, try square roots of $\pm\delta_1\delta_2\delta_3/a$ since $\prod_iN_{E/F_i}\beta=\beta^2 N_{E/\mathbb Q}\beta$.  For J equal to $O_E$ this gives all unit cosets modulo subfield units.

For a square root of $u+v\sqrt d$, if $v=0$ root u or $u/d$. Else root $u^2-dv^2$ below, for each root s take $x^2=(u+s)/2$, $y=v/(2x)$, and verify. End with rational square tests and check generated ideals. Fixed depth costs polynomial bits. Besides order tests the work is polynomial in cutoffs, discriminants and $\ln N$.

For a q-coprime ideal a in K choose a fixed inverse-class ideal b of norm $\le\sqrt{D_K}$ (Minkowski, $D_K=|\operatorname{disc}K|$), and set its sign to the tested character of a generator of ab. Unit tests make this independent of the generator. For multiplicativity the quotient of the three generators generates $b_1b_2/b_{12}$. Multiply by $N b_{12}$ to get a tested integral principal ideal of norm $\le D_K^{([K:\mathbb Q]+1)/2}$; $N b_{12}\le Y$ has positive sign. For extension $F\subset E$, the corresponding ratio uses $b_F O_E/b_E$, and clearing by $N b_E$ costs norm $\le D_F D_E^{3/2}$. Since $\ln Y/\ln P>12$ eventually these fit the cutoffs, and $\ln Z_E\le(6+o(1))\sqrt{n\ln2}\ln n$ puts $Z_E$ below every remaining prime factor of $N$. Compatible radicals identify their evaluation maps. Put sign zero on the excluded evaluation primes.

For $r\nmid Pq$ split vectors form $g^\perp$ for the radical signs g. If $\chi(r)=1$, signs on split ideals agree and are $(-1)^{b\cdot w}$ on this subspace: three quadratic split ideals in the compositum extend to pairs with one common prime, so their signs multiply to $\chi(r)=1$. The coefficients for rational norm $r^j$ have nonnegative Walsh coefficients on the full binary vector space, extending b=0 . For $\chi(r)=1$ and odd j place $(j+1)/2$ at w and w+g; for even j place $(j+2)/2,j/2$ at 0,g. For $\chi(r)=-1$ use zero for odd j and the character at 0 or g giving the inert sign $(-1)^{j/2}$ for even j. These sum the split signs or the even inert term. For $r\le Y$ the zero Walsh coefficient is at least 1 by the tests. Products convolve these nonnegative coefficients and total mass is at most the divisor count. Orthogonality and subtracting the b=0 term give a field sum over norms at most X coprime to Pq of at least $\Psi_{Pq}(X,Y)-X(1+\ln X)/(2^K-1)$. Products of u primes from $(Y/2,Y]$ give at least $X/[2(3\ln X)^u]$ such smooth integers by the prime number theorem and $u!\le u^u$. Here $u\ln(3\ln X)=(\ln2/100+o(1))\sqrt L$, whereas $K\ln2=(\ln2+o(1))\sqrt L$. The subtraction leaves a positive lower bound $Xe^{-O(\sqrt L)}$.

The quadratic-field sum is $O(4^K D^3 Xq^{-1/4000})$, $D\le q^{1/200}$, by shifts . For ideal b of norm $N_b\le\sqrt D$, count generators modulo units up to norm $N_bW$, $q^{.3}\le W\le q^{.4}$. A disk or $O(D^2)$ stretched fundamental log intervals gives Lipschitz regions of radius $R=O(\sqrt{N_bW})$. An ideal lattice of norm a has determinant $\asymp a\sqrt D$ and minimum $\gg\sqrt a$, hence cell diameter $O(\sqrt{Da})$. Squares of side $l\asymp\varepsilon R$, $\varepsilon=q^{-1/4000}$, lose $O(\varepsilon W)$ at the boundary. Average shifts $\beta\omega$ with ordinary embedding bound $A_1=\varepsilon l/(4\sqrt{N_b}B_1)$ for $\beta$, $B_1=q^{1/32}$, and stretched bounds $\sqrt{N_b}B_1$ for $\omega\in b$. Counts are $\asymp A_1^2/\sqrt D,B_1^2/\sqrt D$; exclude noninvertible $\beta$ by the cell/spacing estimate at each prime. Shift error is $O(\varepsilon l^2/N_b)$.

Exclude zero $\gamma$ (zero character). Counts $\nu(z)$ of $(\gamma,\beta)$ with quotient z have sum $O(A_1^2l^2/(DN_b))$. A collision puts $\gamma_1\beta_2-\gamma_2\beta_1$ in the intersection ideal of norm $N_bq$, while its norm is $O(N_bWA_1^2)=O(N_bW^2/B_1^2)=o(N_bq)$ by the embedding boxes and $W\le q^{.4}$. Thus it is zero. A nonzero product gives at most $\tau(|N(\gamma_1\beta_2)|)^2$ ideal factorizations. Generators differ by units, with $O(\ln q)$ associates in the bounded embeddings by the absolute lower regulator bound and nonzero integral norms. Product norms $<q^2$ yield $\sum\nu^2\ll q^{.006}\sum\nu$.

For $T(z)=\sum_\omega\chi(z+\omega)$ expand degree 16. At prime p a fibre is spaced by $\gg\sqrt{N_bp}$ in the stretched box (norm divisibility), hence has size $O(B_1^2/p)$ for $p\le8B_1^2$, and is injective above that. An odd multiplicity costs $16\sqrt p$ by Weil. At the large prime (or the single prime), even tuples are actual pairings and contribute $O(q B_1^{16})$. Odd at all primes costs $O(\sqrt q B_1^{32})$. If only the smaller p has even residues, pair within its fibres: $O((B_1^2)^8(B_1^2/p)^8)$ tuples, each costing $O(p\sqrt{q/p})$. All terms are $O(q^{3/2})$. Hölder with exponents $7/8,1/16,1/16$ on the two $\nu$ moments and the T moment gives the divided shift sum
$$
 O((l^2/N_b)D^{1/16}\varepsilon^{-3/8}B_1^{-15/8}W^{-1/8}q^{3/32+3/8000}).
$$
The q exponent is $\le-1/640$. Sum squares, intervals and at most D classes. Exclude primes over P by $4^K$ inclusion-exclusion terms dividing W by at most $P^2$. In a two-prime modulus the remaining other ideal over the smaller prime p contributes with $W\le X/p$. For $p\le q^{.02}$ use the same estimate after exclusion since $X/(pP^2)\ge q^{.3}$; otherwise use $O((X/p)(1+\ln X))$. The bounds force a tested split. Other work is $e^{O(\sqrt L H)}$. Stream odd exponent bits with polynomial cost per bit, then square successively.

## Obtaining the order multiple

For $\xi=1$ set $\eta=4(1+\xi)^2/\xi$. On $[1/2,1]$ define $J(\lambda)=\int e^{\lambda t}dt$, $P(\lambda)=\int e^{\lambda t}dt/t$. Solve $J^2(J\lambda-P)=\eta L$ uniquely for $\lambda\ge3$ eventually as $G(u)=uJ^{-1}(u)-P(J^{-1}(u))$ has $G'=\lambda>0$. Write $u_*=J(\lambda),b_*=G(u_*),d_*=d_*(L;1)=u_*/4$. Then $d_*^2b_*=\xi L$ and $u_*b_*=2L/d_*+2d_*b_*$. Uniformly, $\lambda=H/3+O(\ln H)$, $J^3\lambda=\eta L(1+O(1/H))$, $D/d_*\to k_\xi=2(1+\xi)/[\xi(3\eta)^{1/3}]$ and $b_*/(DH)\to y_\xi=(3\eta)^{1/3}/3$.

Compute upper $L_0=L+O(1)$ and dyadic $H_0=\ln L_0+O(1/L_0)$. Bisect $\lambda$ on $[H_0/4,H_0/2]$ to $O(L^{-3})$ by quadrature and polynomial inverse slope. Set $D_0'=(L_0/H_0)^{1/3},T_0'=L_0/D_0'$, $d=2+2\lceil(\widehat{d_*}+25/16)/2\rceil$ with a dyadic within $1/4$. Find $m=\lceil N^{1/(d-2)}\rceil$ by integer powers. Eventually $.8<d_*/D<.9086$ and $|\ln m-L/d_*|<4.7DH$. Select dyadics A,B with $\ln A=2b_*+C_AH+O(1)$, $C_A=6.16$ and $\ln B=b_*-\kappa H+O(1)$, $\kappa=16.17$ via log series. Guard $d\ge5$, $4dA^2<m<N$, and $B/2>d+1$. Put $Z=m L_0^4,Z'=A^2L_0^4$, $U=m L_0^6$, $V_0=A^2 L_0^4$, $V_2=B^2 V_0$, $w=2^{-\lfloor2H_0\rfloor}$, $C_d=2^{1-2d}$ and $K_1=C_d^{-1}w^{-4}$. Trial-divide through $I=2^{\lceil1.5T_0'\rceil}$, where $1.5\ln2>1/y_\xi$. For prime denominators $b\in(A/2,A]$ and $0<a<b$, test $(a-bm,N)$ and return a proper gcd. Guard $0<bm-a<N$, true eventually. Use $d_s=\lfloor\sqrt d\rfloor$. Guard $d_s\ge3,A/2>B$. Set $P_0=\prod_{p\le d_s}p$, $P_o=P_0/2$ and $J=\{p:\sqrt B<p\le B\}$ over primes.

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

The classical region $\sigma\ge1-c/\ln(q(2+|t|))$ has only a possible simple real zero of a real primitive character. For $q,|t|\le Q$, uniqueness in width $c'/\ln Q$ follows by the nonnegative logarithmic derivative of $\zeta L_1 L_2 L(\chi_1\chi_2)$ for two distinct real primitive characters. Its Euler coefficients are $(1+\chi_1(p^j))(1+\chi_2(p^j))\ln p$. At $s=1+\varepsilon/\ln Q$, dropping other zeros gives $0\le(s-1)^{-1}-\sum_{i=1}^2(s-\beta_i)^{-1}+O(\ln Q)$, impossible for both $1-\beta_i\le\varepsilon/(4\ln Q)$ and small $\varepsilon$.

For a primitive nonprincipal $\chi$ of conductor $q\le Q$ with zero $\rho=\beta+it$, $\beta\ge\sigma\ge4/5$, $|t|\le V$, set $X=\lceil Q^2\rceil$, $Y=(Q(V+2))^{20}$, $a_n=\sum_{d\mid n,\ d\le X}\mu(d)$. Mellin inversion of $\sum a_n\chi(n)n^{-\rho}e^{-n/Y}$ uses $L(\rho+s)\sum_{d\le X}\mu(d)\chi(d)d^{-\rho-s}\Gamma(s)Y^s$. Shift to $\Re s=1/2-\beta$ with zero residue at 0. Periodic sums bound $L(1/2+iv)$ by $O(q(1+|v|))$, giving integral $O(Q(V+2)\sqrt X Y^{1/2-\beta})=o(1)$. Since $a_1=1$ and $a_{2\dots X}=0$, discarding the negligible tail $n>Y^2$ leaves a dyadic block $(J_0,2J_0]$ with a prefix of $a_n\chi(n)n^{-\sigma-it}$ of size $\gg1/\ln Y$ by partial summation.

For that block the primitive character square sum is $O((Q^2+J_0)\sum|b_n|^2)$ by Gauss sums and additive spacing $Q^{-2}$. Integrate squared Fourier sums and their derivatives on disjoint intervals of radius $\asymp(Q^2+J_0)^{-1}$, using Parseval after shifting frequencies. Binary prefix decompositions and integrating the square and absolute derivative in t over $[-V-1,V+1]$ cost $(V+2)(\ln Y)^{O(1)}$. With $\sum_{n\le2J_0}|a_n|^2\le\sum d_4(n)\ll J_0(1+\ln J_0)^3$, the number of detected characters is $\ll(V+2)(\ln Y)^{O(1)}Y^{4(1-\sigma)}$. At $Q_{\max},T_*,1-\nu_0$ this is $e^{O(H^2)}$.

### Local smoothness estimates

Write $u_Y=\ln Y/\ln B$. For $\Delta_d=d-2-d_*\in[21/16,61/16]$, Taylor expansion of $\ln m=L/(d-2)+o(1)$ gives joint rounding $4b_*+2\Delta_d b_*(1-1/\xi)+o(DH)$ in $2\ln m+d\ln A$ above $2L/d_*+2d_*b_*+C_Ad_*H$. The scale $\ln c=2\ln m+\ln B+O(D+H)$ and $\ln(Y/X_0)=O(D)$ add $b_*+o(DH)$. Dividing by $\ln B$ yields $u_Y=u_*+(C_Ad_*+\kappa u_*)H/b_*+e_Y$, $e_Y=5+o(1)$. Write $u=\ln X_0/\ln B$. Put $Z_J(s)=\prod_{p\in J}(1+p^{-s})$, $\phi=\ln Z_J$. For $\ln Y/\ln B\asymp u$ define $\alpha_Y$ by $-\phi'(\alpha_Y)=\ln Y$ and $\lambda_Y=(1-\alpha_Y)\ln B$. Partial summation with the prime number theorem gives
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
The positive scale is
$$
 F(Y;S)={Y^{\alpha_Y-1}Z_{J\setminus S}(\alpha_Y)\over\sqrt{2\pi\phi''(\alpha_Y)}}
 (1+\kappa_1(\alpha_Y)+O(u^{-2})),\quad
 \kappa_1={\phi^{(4)}\over8(\phi'')^2}-{5(\phi''')^2\over24(\phi'')^3}.
$$
For $|t|\le (\ln u)/(\sqrt u\ln B)$ expand $\phi$ to degree five with sixth-order remainder. Odd terms integrate to zero and exponential degrees 4 and 6 give $\kappa_1$ by Gaussian moments. Higher even terms and remainders cost $O(u^{-2})$ by derivative bounds. Outside this range to $1/\ln B$, Euler cosine deficits give relative tail $e^{-c(\ln u)^2}$.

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
The saddle changes by $O(D/(u(\ln B)^2))$ since $\ln(Y_i(a)/X_0)=O(D)$. Integrate $S_1''$ over the $\ln p$ by $\ln p'$ rectangle and exponentiate. Relative curvature change is $O(u^{-1})$.

Put $Q_{\max}=A^3B^{12}=B^{O(1)}$, $T_*=2L^{120}$, $D_0=\exp(D^{3/4})$ and $\nu_0=H^2/\ln B$. Catalog primitive conductors $D_0<d_0\le Q_{\max}$ with a zero of real part at least $1-\nu_0$ up to height $T_*$. The detector bounds their count by $e^{O(H^2)}$. Let $J_m$ be all their prime divisors lying in J. Each has $O(1)$ divisors in J, so $|J_m|=e^{O(H^2)}$. Call ℓ outside $J_m$ good.

Consider squarefree products of the primes in $J\setminus S$ in a reduced class modulo Q. Weight m by $W(m)=S_0^{-1}e^{-\pi(m-Y)^2/S_0^2}$ and multiply the sum by Q. For $Q\le Q_{\max}$, $w^{-2.8}\le R=Y/S_0\le L^{60}$, and no catalogued conductor dividing Q, it sums to
$$
 {Q\over\varphi(Q)} F(Y;S\cup(J\cap\operatorname{supp}Q))
 (1+O(R^{-2}+e^{-cD/H^2})).
\tag{A}
$$
Here $|S|=O(L)$, $|\ln(Y/X_0)|\le10\ln B$. Cut the log variable at .29/.31 (one inside, zero outside); the Gaussian tail costs $O(R e^{-.15R^2})$ by progression counting. Convolve an interval with the bump $e^{-(.01-v^2)^{-2}}$ on $|v|<.1$. Cauchy at a quarter of the boundary distance gives cutoff derivatives $C^k k^{3k/2}$. At $\alpha+it$, $|t|\le1$, the Mellin transform is $Y^{\alpha-1+it}(1+O(R^{-2}))$ by odd cancellation. Log-Gaussian L¹ derivative bounds $C^k k!R^k$ follow from Cauchy at radius $1/(4R)$; multiply by the cutoff. Integration by parts with orders 0,2 gives L¹ norm $O(RY^{\alpha-1})$, and order $\asymp(|t|/R)^{2/3}$ gives tail $O(Y^{\alpha-1}e^{-cR^{.6}})$ past $R^2$.

For a nonprincipal nonexceptional primitive character and heights $|t|\le R^2$, prime sums $\sum_{x<p\le B}\chi(p)p^{-\alpha-it}=O(L^{-4})$ uniformly for $x\ge\sqrt B$. For conductors at most $D_0$, the simultaneous strip to height $2D_0$ has width $\gg D^{-3/4}\gg400H/\ln B=\nu$, and $P_0<D_0^{.01}$ since $\ln P_0=O(\sqrt D)$. For the others use $\nu_0$. In both cases $\alpha\ge1-\nu/2$. The truncated Perron bound for the log-weighted sum on ((x,B]) is, with $H_P=L^{10}$,
$$
 \ll {\ln(d_0(|t|+H_P+4)/\nu)\over\nu}
 \left(x^{1-\alpha-\nu/2}\ln(H_P\ln B)+B^{1-\alpha}(\ln B)^2/H_P\right)+B^{-.1}.
$$
Shift $-L'/L$ to $1-\nu/2$ at height $H_P$ about t. Borel–Carathéodory and Cauchy on $\ln L$ use disks centered at $1+\nu/2+i\tau$ of radii $3\nu/2$ and $5\nu/4$, giving the displayed log/$\nu$ factor. Endpoint differences cancel the Perron pole; half-integer endpoints control truncation. Prime powers cost $O(B^{-.1})$. Abel summation gives the claim. For principal or exceptional characters, at $|t|>L^{50}/\ln B$ the pole and real exception are outside the rectangle. Below this height the explicit formula at height $\asymp D_0$ off zeros gives prime density 1 or exceptional density $-x^{\beta-1}$ (or zero without the exception). The endpoint difference quotient near zero is $O(x_2^{\Re\rho}\ln x_2)$. Other zeros and truncation cost $x(e^{-\Omega(D^{1/4}H)}+D_0^{-1})\mathrm{poly}(\ln D_0,\ln x)=O(xL^{-190})$, harmless by Abel summation.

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

Use scaled kernel K. After any digit and high fixation leaving free degree $j\ge2$, the integral basis is the product of primitive vanishing factors times monomials of complementary degree (Gauss divisibility), with lengths $O(L^{-4})$. For one observation use one factor. Degree one is direct. Given values, tests at their slopes are determined. Each p's remaining off-slope test is generated by the vanishing product padded by Y, acting by $(s-m)$ times a unit at its slope s. This uses $v_0,v_1,v_2$, of scaled length $O(B^{-2}L^{-4})$. Without values use the two low directions (Vandermonde for two roots, determinant $(s-m)^2$ for a jet), and CRT. For quotient period $P'\le B^2$, a dual vector shorter than $cL^3$ pairs with each short generator by less than $1/B^2$. Pairings have denominator dividing $P'$, hence vanish. The vector is in the original dual and the short basis forces it to be zero. Packing gives uniform affine Poisson error $O(e^{-L^4})$. For a free evaluation map M and diagonal widths $\mathcal D$, put $\Sigma=M\mathcal D^2M^\top$. Orthogonally project $\mathcal D^{-1}\mathbb Z^m$ off the kernel; the kernel covolume times projected covolume is $1/\det\mathcal D$. Applying $M\mathcal D$ multiplies the latter by $\sqrt{\det\Sigma}$. Hence normalized fibre mass is image covolume times the Gaussian density, divided by the consistent root-constraint index, uniformly by Poisson above; inconsistent fibres give zero. Conditioning on prescribed roots divides by the zero-observation mass from the same index argument. Fixed prefixes only translate offsets and leave the stated free covariance bounds. Box tails cost $e^{-\Omega(L^4)}$ times bounded term weights.


Divide $f_i[x]$ by $b^d$, the dominant variables are $C(t-m)(v_0+t v_1)$, $t=a/b$. The other normalized widths and their first derivatives are $o(1)$ by $d^2(V_2+Z)/U=o(1)$. The design vector in units $-CmU$ and its slope divided difference have leading components $(1,t)$ and $(0,1)$ up to $o(1)$ errors. Hence first width is $\asymp CmU b^d$, second conditional width $\asymp CmU(b')^d\Delta/(bb')$. In normalized values the regression coefficient is bounded. From $C_dw\ll|P_i(t)|\ll C_d$ and the least-power c, $L_0^2w^{-3}\ll Y/S_0\ll L_0^2w^{-4}$. Thus $R\ge w^{-2.9}$ and truncation shifts the second center relatively by $O(w^3)$. On $\Delta/(bb')>w^{16}$, the conditional ratio is in $[w^{-2.8},L^{60}]$ by $L_0^2w^{-20}=o(L^{60})$. Beyond these cuts use (B).

Write $Y_a=Y_i(x)$ for a sample $x=(a,b)$ and abbreviate sample indices by a below. Let $Q_a$ be the product of prescribed root primes hitting its slope, including ℓ when it hits. Put
$$
 Z_i(a)={Cb\over\varphi(Cb)}F(Y_a;J\cap\operatorname{supp}C),\qquad
 \Phi_i(a)={F(Y_a/Q_a;J\cap\operatorname{supp}Q_a)\over F(Y_a;\varnothing)} .
$$
A modulus is clean if no catalogued conductor divides it. A point is clean if $Cb\prod R_i$ is clean. A pair is clean if $b\ne b'$, $\Delta>bb'w^{16}$, $Cbb'\Delta\prod R_i$ is clean and neither $\ell^2$ nor any $p^2$ from $R_i$ divides $\Delta$. Write $E_i(a)$ for the squarefree smoothness event. With $C_L=L^{O(1)}$, $\epsilon=w^{5/2}$, the estimates are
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

Divide by $Q_a$. The reduced progression has step $Cb$ (remove ℓ on a hit), width $s_a/Q_a$, and omits hit primes. Apply (A) at the conditional centre. Totient and small Euler adjustments are $O(B^{-.49})$; centre displacement $O(w^{2.8})$ and (A)'s error fit $\epsilon$. For (B), one point has $YQB/S_0\le B^{4+o(1)}$, giving $L^{11/6+o(1)}\le L^2$ after saddle normalization. At two points the step and conditional width share $C\Delta$ up to denominator and root factors, so $\ln(YQB/S_0)=O(DH)$ and the comparison costs $C_L$. Gaussian tails are negligible.

The second step before division is $Cb'\Delta$ times forced primes hitting only $a'$. After division it is $Cb'\Delta/Q_{\rm both}$, removing ℓ from C on a hit, where $Q_{\rm both}$ multiplies shared forced primes. Its width is $s_{a'|a}/Q_{a'}$. Inert constraints impose no factor. At primes of $\Delta$ outside C the second residue is the first times the unit $v^d$. For clean pairs remove shared forced primes; first smoothness implies coprimality at primes outside J, giving totient ratio $\gamma(1+O(B^{-1/2}\ln A))$. Exclude other J-divisors of the first value at relative cost $O(p^{-\alpha_*})$ by (A) after division by p. This times $C_L$ and summed over $O(L)$ divisors is $O(B^{-.49})$. A shared simple ℓ root when $\ell\parallel\Delta$ forbids one first-quotient residue mod ℓ at relative cost $O(1/\ell)$ by (A). For unclean pairs use (B) after removing the fixed common gcd.

### Concentration after centering

Give the windows equal masses. In each window first choose a denominator prime b uniformly and then an integer a in it uniformly. Use $\asymp A/\ln A$ denominators and $\asymp Aw$ numerators per b. At fixed b a slope class mod $hQ$ fixes a mod $hQ$. For $h\le L^{19}$ squarefree supported on $d_s<p\le\sqrt B$ and Q a product of ≤2 primes in J, differentiable weight f has class mean equal to its full mean divided by hQ, with error $O(\|f\|_{\rm sc}E_B/(hQ))$, $E_B=L^{-3}$. The scaled norm bounds $|f|+(Aw/L)|\partial_a f|$. The endpoint and within-block errors fit because $A/B^2=L^{C_A+2\kappa+o(1)}$. Sum over b. Window distances bound log and center derivatives by $O(d/(Aw))$. On each fixed hit type, use $|\partial_{\ln Y}F|\ll F$ for both parts of each hit ratio; the weight derivatives are $O(d/(Aw))$ times their type scale, including the constant-degree log products.

For nonslope-m roots outside $J_m$, put $z_p(a)=p^{\alpha_*/2}1_{a/b=r\bmod p}$ at coordinate ((i,p,r)). Let $L(a)$ have components $\ln|a/b-\rho_{i,s}|+\ln(b/A)-\overline L_{i,s}$, subtracting each coordinate mean under $\pi$. Define $r(a)=(1,z(a),L(a))$, $W(a)=\pi(a)/(Z_1(a)Z_2(a))$. Form $\widehat C=\sum_a W(a)1_{E_1(a)E_2(a)}$ and $\widehat H=\sum_a W(a)1_{E_1(a)E_2(a)}r(a)r(a)^\top$, before deleting bad roots or columns. The model matrix $U_a$ has the outer product of $(1,(m_p),L(a))$, using m_p in the field. Replace the diagonals for root coordinates by $d_p$, and same-field distinct-prime entries by the exact two-prime expression preceding (A). Same-prime entries of distinct coordinates can be assigned the simple outer-product entries; they will be bounded directly. Put $U_*=\sum_a\pi(a)U_a$. For coordinate pairs not on distinct roots of the same rational prime set
$$
 M_{\alpha\beta}=M_\alpha M_\beta,\quad
 M_0=1, M_{(i,p,r)}=p^{-\alpha_*/2}, M_{\rm \log}=1000H,
$$
with $M_{\alpha\alpha}=1$ for root diagonals. Exclude pairs of distinct roots over one prime. Conditioning on prescribed roots,
$$
 \mathbb E[(\widehat H_{\alpha\beta}-\widehat C U_{*,\alpha\beta})^2\mid R_1,R_2]
 \le M_{\alpha\beta}^2 E,\qquad E=L^{-2.75}.
 \tag{D}
$$
For fixed ℓ roots no conditioning is needed; $\widehat C=1+o(1)$ with probability (1-o(1)).

In the entry sum set $g=r_\alpha r_\beta-U_{*,\alpha\beta}$ and $\Pi=\Phi_1\Phi_2$. Partition by hits on the at most two entry primes, with an ℓ label tested only at its specified simple root; the hit modulus $Q'\le B^2$, each type has mass $O(1/Q')$. Except for unintended ℓ hits, $|g|\Pi\ll Q'M_{\alpha\beta}$. An unintended ℓ hit has factor $O(\ell^{1-\alpha_*})\le L^{.4}$ and two-point weights cost $\le L$, since field two is rootless at ℓ. On types without a specified ℓ hit, omit ℓ from $Q'$. Unintended hits, including a different ℓ root, cost relative $O(d/\ell+dQ'/(Aw))$. With $L$ hit weights and $C_L^4$ from (C), this is $o(E_B^2)$ off diagonal. In the model average on one class mod $h\le L^{19}$ the relative cost is $O(d/\ell+dhQ'/(Aw))$, giving $o(E_B)$ after hit weights. Factor $\Pi$ for diagonal entries into labelled hits and an extra ℓ hit. By $S_1''=O(1/(u(\ln B)^2))$ the finite hit shifts separate within $1+O(u^{-1})$, with negligible Euler removals. Then $|g|\Pi_{\rm entry}\ll Q'M_{\alpha\beta}$, $\Pi_{\rm entry}\gg1$ and $g^2\Pi\ll(Q'M_{\alpha\beta})^2 L^{.34}$ since only field one can add an ℓ hit and $\ln\ell(1-\alpha_*)=(1/3+o(1))H$. A specified ℓ hit uses its one fixed slope in $Q'$.


In (C), nonclean cost is type-relative mass times $O(C_L^4 M_{\alpha\beta}^2)$ and diagonals cancel an inverse $Z_i$ per field. Effective PNT gives $-\phi'/\ln B=J(\lambda_Y)+o(1)$ and $\phi=P(\lambda_Y)+o(1)$ by partial summation, since their log-scale weights grow only polynomially in L and quadratic Euler terms are negligible. Thus $\lambda_Y=J^{-1}(\ln Y/\ln B)+o(1/u_*)$. Joint inverse log is at most $2b_*+(2\lambda(C_A d_*+\kappa u_*)/b_*+o(1))H+4.35H$. Use $G'=\lambda\sim H/3$, $G''=O(1/u_*)$ and joint curvature cost $H+o(H)$. The diagonal divides this factor times $M_{\alpha\beta}^2 L^{O(1)}B^2$ by $A^2w$ by hit densities. $2\ln B=2b_*-2\kappa H+O(1)$ cancels the $\kappa$ shift to $o(H)$ as $u_*\lambda/b_*\to1$. With $2d_*\lambda/b_*\to1/2<.51$, the reserve exceeds $(1.49C_A-4.35)H=4.8284H$. At good ℓ and fixed entry labels outside $J_m$, a nonclean point has b dividing a catalogued conductor: $P_0<D_0^{.01}$, and ℓ and prescribed roots avoid these conductors. These $e^{O(H^2)}$ denominators offer $O(Aw/Q'+1)$ numerators each, giving relative mass $e^{-\Omega(DH)}$. Their $L^4$ loss is negligible. Since $e_Y=5+o(1)$, the inverse residual fits $4.35H$. The clean allowance exponent $2\ln2+.34+1/3+2.75+o(1)<4.81$ comes from $1/w$, hits, $\ln A=L^{1/3+o(1)}$ and the inverse target. In (B), $S_0/(QB)\gg mU(A/2)^d/(A^3B^4)\to\infty$, and $YQB/S_0\ll\mathrm{poly}(L)Cb(b')^2 B^4=B^{11+o(1)}$ by the widths and cancellation of $C_d$. Use original $\alpha_Y$: gcd scaling preserves normalized mass and (B), and Euler removals help. Dividing by F(Y) costs $(YQB/S_0)^{1-\alpha_Y}\sqrt{\phi''}=L^{25/6+o(1)}$ since $\lambda_Y\sim H/3$. The ratios $\Phi$ are bounded below, so $C_L\le L^{17/4}$. For the clean error, pair-type mass cancels both $Q'$ factors in $|g|\Pi$, with only a bounded number of specified hit/miss types. The clean error is $O(M_{\alpha\beta}^2 w^{5/2}(\ln B)^2)=o(M_{\alpha\beta}^2E)$ since $\gamma^2=O((\ln B)^2)=L^{2/3+o(1)}$. Close slopes cost $O(w^{15}+Q^\prime/(Aw))$, which times $C_L^4d^2\le L^{17.8}$ is $o(E)$. Equal b, or a denominator dividing any catalogued conductor, cost $e^{-\Omega(DH)}$ by denominator and catalogue counts. Forced prime squares in $\Delta$ cost $O(B^{-1/2}+B^2/(Aw))$ by slope progression counting. For clean root types, if a catalogued $d_0$ divides $Cbb^\prime\Delta\prod R_i$ with both denominator primes avoided, its primes avoid ℓ and all prescribed root primes. Then $s=d_0/\gcd(d_0,P_0)>D_0^{.99}$ divides $\Delta$, because $P_0<D_0^{.01}$. At fixed x the second hit type of modulus $Q'$, and $s\mid\Delta$ form an index $sQ'$ lattice in $\mathbb Z^2$, since x is primitive and $(s,Q')=1$. Its primitive points in a box of radius $A$ number $O(1+A^2/(sQ'))$: if $\lambda_2>\sqrt2 A$ all points are collinear, else a reduced basis bounds the count by $O(A^2/\det)$. The type-relative cost is $O((\ln A)/w\,(1/s+Q'/A^2))$, by sample counts. Sum over $e^{O(H^2)}$ conductors, using $s>D_0^{.99}$. Exceptional masses sum to $o(E/C_L^4)$.

On clean pairs the main term in the centered variance is the double sum of
$\pi(a)\pi(a')g(a)g(a')\Pi(a)\Pi(a')\gamma(a,a')^2$. Extend over all pairs: the artificial exceptional terms cost only $\gamma^2\ll L^2$ times their weighted mass, while actual terms use (C). Expand $\gamma^2$ as a sum of $\eta(h)1_{h\mid\Delta}$, where h is squarefree with primes $d_s<p\le\sqrt B$ and $\eta(p)=(2p-1)/(p-1)^2$. For $h>L^{19}$ use a shortest divisor prefix $h_0$ in $(L^{19},L^{19}\sqrt B]$. Cost is $O((\ln A)/w\,(1/h_0+B^2/A^2))$ by the same primitive lattice bound. The tail is $o(E_B^2)$ since $h_0>L^{19}$, $(\ln A)(\ln B)^4/w\le L^{11}$ and $\prod(1+\eta(p))\ll(\ln B)^4$. For $h\le L^{19}$ and one slope class mod h, omission of unintended ℓ hits costs $o(M_{\alpha\beta}E_B/h)$. For the other primes, the pointwise product (r_\alpha r_\beta\Pi) is represented on its required hit progression by (Q,U_{a,\alpha\beta}) exactly, by the one- and two-prime ratios defining (U_a). For (Pi) alone the extra hit factors change its unrestricted average by relative (O(B^{-.49})), as each has density 1/p and ratio (O(p^{1-\alpha_*})). The progression averaging lemma therefore bounds
$$
 \left|\sum_{a/b\equiv r\bmod h}\pi(a)g(a)\Pi(a)\right|
 \ll M_{\alpha\beta}E_B/h.
$$
The main terms cancel by $U_*$. Summing the squares of these class averages against $\eta(h)$ costs $O(M_{\alpha\beta}^2E_B^2)$, since there are ≤ $h$ classes and $\sum_h\eta(h)/h=O(1)$ by the convergent prime product. This proves (D), including all preceding errors. Without prescribed roots, 1-point averaging gives $\mathbb E\widehat C=1+o(1)$ and the 2-point estimate gives variance $O(\sum_{p>d_s}p^{-2})+o(1)$ from the nontrivial terms of the γ expansion, hence the asserted normalizer concentration.

### Preserving rank while deleting bad relations

Let $\mu(F)=\sum_{(i,p,r)\in F}p^{-\alpha_*}$ and $w_i=(p^{-\alpha_*/2}\ln p)$ on field i outside $J_m$. CRT gives two-prime independence; multiple roots or shared roots constrain two jets or two fields. With probability $1-o(1)$, $\mu(F_i)\le3u$, $|w_i|^2=(1+o(1))\phi''(\alpha_*)$, and total bad-root mass outside $J_m$ at most $B^{-.4}$. Each mean root count is $1+O(1/p)$ except ℓ. Two-prime independence gives variances $B^{-.49}L^{O(1)}$. Removing medium primes costs negligible weight.

Put $T=\widehat H-\widehat C U_*$. Outside $J_m$, (D) and Markov give the following with probability $1-o(1)$. The squared Frobenius sum $F^2$ over all entries except root diagonals and pairs of distinct roots over the same prime is $\le E^{.75}$. The weighted diagonal sum $D_A=\sum_p p^{-\alpha_*}T_{pp}^2$ is $\le E^{.875}$. The sum $F_\ell^2$ of the squares over entries from ℓ roots to other-prime roots is $\le \ell^{-\alpha_*}E^{.75}$. Put $\tau=E^{.245}$. The mass of roots with $|T_{pp}|>\tau$ is $o(E^{.37})$, and no ℓ root reaches that threshold. Multiply the conditional entry bound by each root-event probability $O(1/p)$ or $O(1/(pp'))$, with ℓ roots fixed. Window distances and $b/A\in[1/2,1]$ bound logs by $1000H$, with square scale sum $O(dH^2)$. The root sum is $O(u+d)$ by the prime estimate, counting at most d fixed roots at ℓ. Pair probabilities give total scale $O((dH^2+u+d)^2)=o(E^{-.25})$ for $F^2$ and $F_\ell^2/\ell^{-\alpha_*}$. Diagonal scales are $O(u+d)=o(E^{-.125})$ and at most d for ℓ tests. Bound diagonal mass by $D_A/\tau^2$.

For deleted roots D write $\Delta_p(D)=\sum W(a) z_p(a)^2$ over raw smooth columns meeting a deleted root, and $W_D=\sum W(a)$ over those columns. Delete all medium roots initially. Their expected $W_D$, $\sum_{p\notin J_m}p^{-\alpha_*}\Delta_p(D)$, and $\sum_{l\mid\ell}\Delta_l(D)$ are each $\ll B^{-.48}$. In fact use the one-point upper bound for an extra prescribed medium-prime hit, with the extra probability (1/p) and the ratio $O(p^{1-\alpha_*})$, and sum over $|J_m|$. Another root condition supplies the other moment; use (B) via (C) if unclean. Markov gives all three bounds $B^{-.46}$.

Also discard every column with a smooth value divisible by p at slope m mod p. For $p\ne\ell$ divide the one-point Gaussian by p; the normalized marginal then gains $1/p$, and (B) bounds the remaining squarefree average by $L^{O(1)}p^{1-\alpha_*}$ times $Z_i(x)\Phi_\ell(x)$, since p is coprime to Cb. Such slopes have mass $O(1/p)$ by numerator progression counting. Thus the expected lost weight is $L^{O(1)}\sum_{p\in J}p^{-1-\alpha_*}\ll B^{-.48}$. Weight by at most $8u$ for the root-weighted loss sum. For ℓ-root loss additionally restrict to one of its d slope classes, bringing factor $O(d/\ell)$ because $p\ell\le B^2$, while the hit ratio times $\ell^{\alpha_*}$ costs $L^{O(1)}\ell$. ℓ has no slope-m hit. Add these three bounds to the medium losses and apply Markov. Include the discarded columns in every $\Delta_p(D)$ and $W_D$.

Work on the intersection of all these events and on the search rectangle. Delete medium roots, bad roots and diagonals exceeding $\tau$. All ℓ roots are good. The nonmedium deletion mass starts at most $E^{.37}/2$. Repeatedly delete any remaining root p with $\Delta_p(D)>\delta=E^{.367}$, using simultaneous stages. The mass of nonmedium deletions stays at most $\mu_*=E^{.37}$ and all ℓ roots survive. For distinct primes the union bound is
$$
 \Delta_p(D)\le \Delta_p(D_{\rm med})+
 \sum_{q\in D\setminus D_{\rm med},\,q\ne p}
 p^{\alpha_*/2}q^{-\alpha_*/2}\widehat H_{pq}.
$$
Here q≠p in it sums to a different rational prime. A root not initially bad never shares a hit in the same prime with another root: distinct same-field residues are disjoint, and cross-field shared roots were classified as bad. The model term $U_{*,pq}\le 2(pq)^{-\alpha_*/2}$ follows from the saddle ratios. The error for ℓ is bounded by $\ell^{\alpha_*/2}F_\ell\sqrt{\mu_*}\ll\delta$, together with the small medium loss and $O(\mu_*)$ model charge. For all newly deleted roots up to the next stage, apply the same union bound at each first crossing, with the current deletion set before that stage as the upper set. Multiply by $p^{-\alpha_*}$, sum, and use Cauchy–Schwarz for the T term. If their total mass is x, the inequality is
$\delta x/2\le B^{-.46}+F\sqrt{x\mu_*}$
once the constant model term is absorbed, since $\mu_*\ll\delta$. The inequality $F\sqrt{x\mu_*}\le\delta x/4+F^2\mu_*/\delta$ gives $x\le 4B^{-.46}/\delta+4F^2\mu_*/\delta^2<\mu_*/2$. This proves the induction until no more roots are deleted.

Restrict to $F_*$ and the columns meeting no deleted or slope-m root. The lost weight is $O(\mu_*)$ by the medium bound and $\sum_{q\in D\setminus D_{\rm med}}q^{-\alpha_*}\widehat H_{qq}$, using $D_A$ and the model diagonal. Each column has $O(u)$ hits, with norms $O(X_0)$ and primes above $\sqrt B$. Cauchy–Schwarz bounds the lost Gram norm by $O(dH^2\mu_*+u\delta)=o(D^{-2})$ ($u\delta=O(DL^{-1.00925})$), using squared norm $O(dH^2)$ on constant and log coordinates and $\Delta_p\le\delta$ on roots. The retained Gram differs from $\widehat C U_*|_{F_*}$ by $o(D^{-2})$: the off-diagonal and diagonal errors contribute $F+\tau$, and the same-prime distinct-root entries vanish on these rows with model operator norm $O(dB^{-.49})$ by their diagonal blocks.

Bound the model Gram on the root-orthogonal subspace with arbitrary log coefficients. Let $w_i$ now be restricted to F*. Its squared norm is still comparable to $\phi''(\alpha_*)$ since only $\mu_*$ weight of nonmedium roots was removed. On $y_{F_i}\perp w_i$, the $U_*$ form is bounded below by
$$
 c\|y_F\|^2+{c\over u}\sum_a\pi(a)(y_0+\langle y_{\rm \log},L(a)\rangle)^2 .
$$
Write the model as the outer product plus diagonal $d_p-m_p^2=1+O(u^{-1})$ on roots, with same-field correction $-c c^\top$ up to $O(u^{-1})$ in operator norm, including its diagonal adjustments. Correlation coordinates are $c_p=w_{i,p}/\sqrt{\phi''(\alpha_{Y_i(a)})}(1+O(u^{-1}))$, so orthogonality makes its projection cost $O(u^{-2})\|y_{F_i}\|^2$. The outer product itself is $(g_a+z_a)^2$ where $g_a=y_0+\langle y_{\rm \log},L(a)\rangle$ and $z_a=\langle (m_p),y_F\rangle$ satisfies $z_a^2\ll u\|y_F\|^2$. Use $(g+z)^2\ge g^2/2-z^2$ with a small coefficient over u to absorb the negative term. Subtract the mean log vectors of the two intervals for each root. The common $\ln(b/A)$ cancels, and the matrix has diagonal magnitudes $>1/2$ and off-diagonal norm $O(d^3w)=o(1)$. Equal masses and Jensen give $\sum_a\pi(a)g_a^2\gg\|y_{\log}\|^2/d$. Centering also bounds $y_0^2$, hence gap $\gg1/(ud)\gg D^{-2}$.

For retained columns
$\sum_{p\in F_i}p^{-\alpha_*/2}\ln p\,z_p(a)=C_i^{\log}+\sum_s[\ln|a/b-\theta_{i,s}|+\ln(b/A)-\overline L_{i,s}]$
holds with $C_i^{\log}=\ln X_0+\sum_s\overline L_{i,s}$ by squarefreeness and complete retention of each surviving value's primes. Add $t_iw_i$ to each root block to make it orthogonal to $w_i$. Subtract $t_i$ from its log coefficients and $\sum_i t_iC_i^{\log}$ from the constant. The form is unchanged. Original log coefficients sum to zero per field, so their transformed means recover $t_i$. Compare Grams on that subspace. The outer product, bounded diagonal and saddle corrections give model norm $O(dH^2+u)$, also for the close retained Gram. True log differences have weighted square norm $O(dw^2)$. Cauchy–Schwarz on the cross terms bounds the Gram change by $O(DHw)=o(D^{-2})$. The gap and injectivity give row span.

Try all $(B/2,B]$ primes, skipping failures.

## Separating the two coefficient searches

At ℓ fix $U_*$ on potential nonslope-m labels $(i,p,r)$. Let $F_i^+$ denote all actual nonslope-m labels and $w_i^+=(p^{-\alpha_*/2}\ln p)_{F_i^+}$. For $S\subset J\setminus\{\ell\}$ charge:

- Independent of S charge $4(\widehat C-1)^2$ and, per field, $(\mu(F_i^+)/u-1)^2+16(\|w_i^+\|^2/\phi''-1)^2$. Charge $B^{.4}$ times bad-root mass on all labels, bounding its indicators by sums of multiple- and shared-root indicators.
- On labels outside S charge the squares defining $F^2,D_A,F_\ell^2$ divided by their thresholds. Include label existence indicators and the ℓ diagonal squares over $\tau^2$. Mass with error beyond $\tau$ is at most $D_A/\tau^2\le E^{.385}$.
- For each deleted p charge $e^{-H^3}$ and
  $B^{.46}\sum_a W(a)1_{E_1(a)E_2(a)}(1+8u+\ell^{\alpha_*}1_{\ell\mid f_1[x]})\sum_i1_{p\mid f_i[x]}$.
  Also charge the displayed sum for every p with extra slope-m indicator, independent of S. At most $8u$ hits per column gives the three initial loss bounds.

Penalty below 1 gives $\widehat C\in(1/2,3/2)$, root mass below $2u$, and all-label squared norms between $3\phi''/4$ and $5\phi''/4$. Deleting at most $e^{H^3}$ primes removes norm squared at most $e^{H^3}dB^{-.49}(\ln B)^2=o(1)$, so the retained norms stay comparable to $\phi''$. Thus the deletion and rank argument applies. At good ℓ, $S=J_m$ has mean $o(1)$ by (D), second moments and initial losses. Including medium primes in mass, norm and bad-root charges is negligible by $|J_m|\le e^{O(H^2)}$ and the same deterministic bound even with $B^{.4}$.

Conditioning on the boxes preserves mean $o(1)$ by nonnegativity and box probability $1-o(1)$. Within them, fix field-two digits and average all charges. The S-independent part is fixed. An entry costs its nonnegative mean unless a labelled prime is deleted, so give it a private paying variable. Round nonnegative upper costs on grid $2^{-L_0^2}$ with total excess $o(1/L^2)$. Raise uncovered constraints' duals until a variable tightens, then choose it. Chosen variables stay tight. At most three variables per constraint gives factor three including the constants.

Batch field-two digit covers to get upper mean below $1/64$ by comparison to $S=J_m$. Freeze S. Minimize upper means of descending high coefficients, then jointly the last two, reaching mean below $1/8$. Batch field-one digits and repeat with S fixed to reach penalty below 1. The $O(d)$ choices lose $o(1)$. Check orders.

### Conditional means and time

Each term uses up to two observations and two nonfixed primes per field, with $P'\le B^2$. Multiply independent field factors; test fixed fields directly and pure root tests by affine index and Poisson. Fixing digits and the top i coefficients leaves H of degree $d-2-i$. For $0\le i<k=d-3$, the early observed image has raw marked periods $Q_x=Cb^{i+1}|r|\Delta$ for each side and at most $\Delta$ mark pairs by the degree congruence. Unrestricted periods are $Cb\Delta$. Offsets use the fixed digits. Singletons have $\Delta=1$. The free $v_2$ direction in the short vanishing forms gives off-slope root tests their independent $1/p$ factors. Other active tests force primes to divide y; use the exact raw marked covolume and these indicators. Fixed ℓ tests follow from slopes.

Put $h=2^{-\lfloor(11/640)D_0'H_0\rfloor}$ and use local mesh $h_t$ largest power of two $\le ht$, $t=\Delta/(bb')$ (1 for a singleton). Round $2^{-L_0^C}$-accurate prime logs into increments and residuals $\epsilon_p=O(h_t)$, with fixed large C. Store exact moments through degree 1023 of the summed residual $\delta$. Adding a prime shifts the moments by the binomial formula. Increments $\ge.49\ln B$ give $O(D)$ factors and $|\delta|=O(Dh_t)$, with cap $\ln(3X_0)+L^2h_t$. Put $S=e^{DH}$, $\beta=1.2115$, so $B,Z_i^{-1}\le S^\beta$, $A\le S^{2\beta}$ by $3\eta=48<(3\beta)^3$.

The triangular widths satisfy $\sigma_1\gg X_0 e^{-O(D+H)}$, $\sigma_2\gg tX_0 e^{-O(D+H)}$. Order-j log derivatives cost $(\sigma_1\sigma_2)^{-1}t^{-j}e^{O(D+H)}$ for fixed j. Since $Q_x/t\le mP_0BA^{i+4}$, raw periods are exponentially smaller than both widths through $i=k-1$. Counts of true integers in enlarged triangular bands, times $Q_xQ_{x'}/\Delta$, compensate inverse widths after summing marks. Cutoff shifts are $o(1)$ in standardized units. Taylor through total degree 1023 in log residuals then gives mass error $h^{1024}S^{o(1)}$ (use one width for one observation).

For scalar $F$, factor $Y^{\alpha_Y-1}Z_{J\setminus J'}(\alpha_Y)$ out of the contour integral. Polynomial derivative bounds and normalized size $\asymp1/\sqrt{\phi''}$ give relative error $h_s\mathrm{poly}(L)$ by mesh $h_s=2^{-\lfloor(88/5)D_0'H_0\rfloor}$. Pretabulate sample/label functions in $S^{O(1)}$. The $F^2$ terms have $S^{4\beta+o(1)}$ labels and $S^{6\beta+o(1)}$ weight; $F_\ell^2$ adds $\beta$ but uses $O(dB^2)$ labels. Other charges are smaller (diagonals one label, bad roots $O(B^3)$ at $B^{.4}$, losses $O(B)$ at two inverse $Z_i$ and $\ell^{\alpha_*}B^{.46}\mathrm{poly}(L)$). Observation masses sum to one. Errors fit $(h^{1024}+h_s)S^{12.18}$. Approximate Gaussian exponentials by $10L_0^4$ Taylor terms on standardized box $L_0^2+1$. Stirling gives $e^{-\Omega(L^3)}$ error also in fixed derivatives. Sort marked bins; the second band gives a monotone interval per first value. Apply exact polynomial prefix powers with moment weights to log Taylor coefficients (derivatives $y\partial_y$). The common $2^{-L_0^C}$ grid gives polynomial-bit records and linear prefix cost.

Group digit field factors by pair and forced hits (two primes and fixed ℓ), giving $O(A^4B^2)$ groups. Inert roots give separate CRT constants. Build fixed-period DP with flags and moments at $mS^{O(1)}$ cost. Join all digit/group/mark requests by residue and copy at most $h_t^{-1}\mathrm{poly}(L)$ bins each. Marks times bins cost $O(A^2/h)\mathrm{poly}(L)$. After prefix integration, attach label weights and inert factors and reduce by entry, at most $O(A^4B^4)$ work per tuple before the cover. Thus total $m^2 S^{19\beta+.012+o(1)}$.

For every other early stage write $R_x=Q_x/\Delta$, $R^\sharp=mP_0BA^{i+2}$, and $W=\lceil\sqrt{4X_0}\rceil$. Uniformly $R_x/R^\sharp=S^{o(1)}$ since $b>A/2$, $\ell>B/2$ and $i=O(D)$. Use DP for $R^\sharp\le W$. The logarithmic ratio is $(i+2-d/2)\ln A+b_*/2+o(DH)$, so by even d the small branch has gap at least $1.5b_*+o(DH)$ below W and the other at least $b_*/2+o(DH)$ above.

For small periods first tabulate unfiltered moments on the units mod $Q_x$, using cyclic coordinates from trial-dividing $Q_x$, testing primitive roots, and CRT (use $-1,5$ at powers of two). Enumeration and the sorted residue-coordinate map cost $Q_x\mathrm{poly}(L)$. Over auxiliary primes $q_c>\max(K,1024,2)$, with K the bin cap, use group-algebra coefficients, bin variable z and $u^{1024}=0$. Each unit prime contributes $1+[p]z^{k_p}e^{u\epsilon_p}$. Its log terms are $(-1)^{j-1}[p^j]z^{jk_p}e^{ju\epsilon_p}/j$ through bin K, only polynomially many per prime. Sort their sum H. Double precision by $F\gets F(1+H-\log F)$ from 1, using $\log F=\int F'/F$ and Newton inversion.

Lift coefficients to integers and apply separable FFTs, cyclic along group axes and padded along z. For any axis length n use $\rho^{2ij}=\rho^{i^2+j^2-(i-j)^2}$ with $\rho=e^{\pi i/n}$, giving padded radix-two convolution. Reduce powers mod $2n$ and route butterflies by sorting. Each axis amplifies magnitudes and errors by a fixed power of its length; thus $2^{-L_0^C}$ dyadic arithmetic and series twiddles give error $<1/4$ in volume $Q_x(K+1)\mathrm{poly}(L)$ work. Round before modular reduction. Convert back to residues and shift-merge the $O(\ln Q_x)$ nonunit primes. Multiply coefficient j by $j!2^{aj}$ for common dyadic denominator $2^a$, and recover the resulting signed integer moments by CRT. Their sizes have polynomial bits by the product cap and residual bounds. Polynomially many auxiliary primes by AKS in doubled intervals cost $S^{O(1)}$.

Required $p\mid Q_x$ is decided by the mark. For other p apply $M_p/(1+M_p)=\sum_{j\ge1}(-1)^{j-1}M_p^j$, with $M_p$ the residue, bin and residual shifts. Reverse its first two shifts in cell queries and translate retrieved moments by $j\epsilon_p$. Truncation leaves polynomially many powers. Commute filters and sort-join signed moments exactly. $Q_x/h_t=O(R_xA^2/h)$ gives bulk $R^\sharp S^{13\beta+o(1)}/h$, and queries add $S^{O(1)}$.

Enumerate J-products through BW and W by ascending-prime layers. Cover each next-prime interval $(p_{\max}(u),Y/u]$ by dyadic blocks ($p_{\max}(1)=0$). Tag primes by ancestor blocks and merge to emit each extension once at polynomial cost. Rankin at $\alpha_{BW}$ bounds the list by $(BW)^{\alpha_{BW}}Z_J(\alpha_{BW})=BW e^{-b_*/2+o(DH)}$, since $\ln(BW)/\ln B\sim u_*/2$, $\lambda_{BW}\sim H/3$ and $\ln Z=O(D)$.

Represent each positive value up to $4X_0$ by its shortest ascending prime prefix u exceeding W (or 1), followed by suffix v. Then $u\le BW$, $v\le W$, $u/p_{\max}(u)\le W$ when $u>1$, and suffix primes exceed $p_{\max}(u)$. Use only the signed base residue mod $R_x$. For $(u,R_x)=g$ there is at most one suffix class mod $R_x/g$. Sort suffixes and queries by these keys, copying suffixes to $2^{O(D)}$ gcd moduli. Since g uses only $O(D)$ possible primes, $\sum_u g\le BW2^{O(D)}$ by $g=\sum_{d\mid g}\varphi(d)$. The number of candidate matches is at most the prefix count plus $(W/R_x)BW S^{o(1)}$, altogether $BW e^{-b_*/2+o(DH)}$ by the large-period gap. Test prime ordering and size, then record full residue mod $Q_x$, bin and log moments for each bounded forced subset of the actual factors. Use prefix means.

For the i-th fixed high coefficient, changing its value by v shifts the observation by $C b^i r a^{d-1-i}v$. Thus the base residue mod $R_x=Cb^{i+1}|r|$ only depends on the candidate modulo b. Build split matches once per such residue, keeping the absolute full mark mod $Q_x$. Key counts by pair, side, base residue, absolute full residue and forced subset. Sort requests, merge once and spool keyed bins, at most $h_t^{-1}\mathrm{poly}(L)$ per key. The request count and each prefix evaluation cost $S^{O(1)}$. Large-period accounting is now $W S^{12\beta-.605+o(1)}$ for $A^4$ observation pairs, at most A base residues per side, B outer primes and BW times the factor $e^{-b_*/2}$.

At $i=k$, for each of $S^{O(1)}$ choices of $v_2$, scan $s=bv_0+av_1$ in $O(AU L_0^2)$ integers, testing its affine smooth value by trial division. A singleton uses binomial power sums along allowed $v_1$ progressions. For two values use the inverse $v_0=(a's-as')/\Delta, v_1=(bs'-b's)/\Delta$, taking signed $\Delta=ba'-ab'>0$. Group endpoints by compatible residues mod $\Delta P'$ and spool to their incident residue pairs (at most $P'$ partners per endpoint). The low box gives monotone interval endpoints for $s'$ at fixed s, and the Gaussian polynomial through this inverse is summed by the same prefix rule. Total $mS^{O(1)}$ for the stage. The final two coefficients are chosen by direct evaluation at $U^2\mathrm{poly}(L)$ pairs, costing $m^2S^{O(1)}$.

At $\xi=1$, $d_*^2b_*=L$. Thus $\ln m=L/d_*-\Delta_db_*+O(H)$ and $2\ln m\le2L/d_*-(21/8)b_*+O(H)$. Since $\ln c=2\ln m+\ln B+O(D+H)$, $\ln W=2L/d_*+(5/2)b_*+(C_A/2)d_*H+o(DH)\le2L/d_*+5.83DH$.

The small branch is $W S^{13\beta+.012-1.8165+o(1)}$ by $b_*>1.211DH$ and $h^{-1}\le S^{.012}$, giving $19.775DH$ beyond $2L/d_*$. The large branch is below $19.763DH$. Initial queries cost $m^2S^{19\beta+.012+o(1)}$ (the cover uses entry scans), giving $19.853DH$ after the radix credit. Final direct choices cost $m^2S^{14\beta+o(1)}$. Include polynomial recursion. The $mS^{O(1)}$, certificate and saturation/split stages are smaller by order T. Monotonicity follows from $L/u_*=u_*G(u_*)/\eta$ and increasing DH.

Merge runs in $O(\log(R+2))=O(L)$ passes. Scan sorted keys and monotone endpoints, charging group rewinds to output records. Record bits, arithmetic and tape simulation cost $\mathrm{poly}(L)$.

## Strict growth comparison

Accepted level 3 24fc4739-7b64-40d2-869f-b251f6e412b5 gives $2^{O(n/L(n)^\gamma)}$, $L(n)=\log_2(n+2)$, $\gamma=\log_2(12/11)/2$. The exponent is $o(n/L(n)^\gamma)$, so the class is contained and every member is little-o of $2^{n/L(n)^\gamma}$. Hence level 4.
