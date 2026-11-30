# Least prime factors with an explicit time allowance

At $L_n=(n+2)\ln2$ write $H_n=\ln L_n,D_n=(L_n/H_n)^{1/3},T_n=D_n^2H_n$. Time is $O(\exp(E_{\min}(L_n)+2^{13}D_nH_n))$, defined below.

Return 2 on empty input, 1 on 1. Use AKS, even splits and perfect-power tests by capped binary root searches for exponents 2 through n. Verify each split, recurse on both factors and take the least among at most n prime leaves. Set $L=\ln N,H=\ln L,D=(L/H)^{1/3},T=D^2H$. Guard each division, rank and size test and trial-divide on failure; the proof excludes failure eventually. Monotonicity at $L_n$ bounds all calls. Simulate each tape by nearest-first stacks on either side of its head, with constant overhead. Read LSB first, push MSB first, haltList.

## Using the accepted splitter theorem

Use the auxiliary theorem of accepted result 0b31808e-84b7-433f-ba4f-24b5ea4c13cd. It gives one uniform deterministic finite-alphabet TM2 that splits odd composite N on input a positive even M divisible by every $p-1$, $p\mid N$. For n binary digits of N and b of M, its time is $\exp(O(\sqrt n\ln(n+2)))(1+b)^2$. The saturated M below meets that promise, and its bit length is $I\,\mathrm{poly}(L)$. Thus this call costs at most $\exp((3\ln2+o(1))T)$, below the dominant search. Binary copies and controlled invocation on tapes have at most linear extra overhead.

## Obtaining the order multiple

For $\xi\in[4/5,41/50]$ set $\eta=4(1+\xi)^2/\xi$. On $[1/2,1]$ define $J(\lambda)=\int e^{\lambda t}dt$, $P(\lambda)=\int e^{\lambda t}dt/t$. Solve $J^2(J\lambda-P)=\eta L$ uniquely for $\lambda\ge3$ eventually, as $G(u)=uJ^{-1}(u)-P(J^{-1}(u))$ has $G'=\lambda>0$. Write $u_*=J(\lambda),b_*=G(u_*),d_*=u_*\xi/[2(1+\xi)]$, $E_\xi=(L/d_*)(1+4\xi/3)$. Then $d_*^2b_*=\xi L$ and $u_*b_*=2L/d_*+2d_*b_*$. Every $E_\xi$ increases since $L/u_*=u_*G(u_*)/\eta$, so $E_{\min}=\min_\xi E_\xi$ increases. Uniformly, $\lambda=H/3+O(\ln H)$, $J^3\lambda=\eta L(1+O(1/H))$, $D/d_*\to k_\xi=2(1+\xi)/[\xi(3\eta)^{1/3}]$ and $b_*/(DH)\to y_\xi=(3\eta)^{1/3}/3$.

Compute upper $L_0=L+O(1)$ and dyadic $H_0=\ln L_0+O(1/L_0)$. Test an $L^{-3}$-mesh dyadic grid of $\xi$, minimizing $E_\xi$ to $O(1)$ (its $\xi$ derivative is $O(T)$ by implicit differentiation). Bisect each $\lambda$ on $[H_0/4,H_0/2]$ to $O(L^{-3})$ by rational quadrature; function and inverse slope are polynomially bounded. Use $D_0'=(L_0/H_0)^{1/3},T_0'=L_0/D_0'$, $d=1+\lfloor\widehat{d_*}\rfloor$ with a dyadic within $1/4$. Compute $m=\lceil N^{1/(d-1)}\rceil$ by integer powers. Select dyadics A,B with $\ln A=2b_*+C_AH+O(1)$, $C_A=8192$ and $\ln B=b_*+O(1)$ via log series. Guard $d\ge5$, $4dA<m<N$, and $B/2>d+1$. Put $Z=m A^2B^8$, $U=m A^{10}B^{16}$, $V_0=A^2 L_0^{16}$, $V_2=B^2 V_0$, $w=2^{-\lfloor2048H_0\rfloor}$, $C_d=2^{1-2d}$ and $K_1=C_d^{-1}w^{-4}$. Trial-divide through $I=2^{\lceil1.5T_0'\rceil}$, where $1.5\ln2>1/y_\xi$. For prime denominators $b\in(A/2,A]$ and $0<a<b$, test $(a-bm,N)$ and return a proper gcd. No such positive a,b gives gcd N because $0<bm-a<N$ eventually; guard this too. Use $d_s=\lfloor\sqrt d\rfloor$. Guard $d_s\ge3$ and $A/2>B$. Set $P_0=\prod_{p\le d_s}p$, $P_o=P_0/2$ and $J=\{p:\sqrt B<p\le B\}$ over primes.

For $\ell\in(B/2,B]$ prime set $C=P_0\ell$ and choose $c=P_o3^j$, $j\ge1$ least with $c\ge6K_1 B P_0m L_0^2U$. Let $X_0=c A^d$. The monic targets $P_i(t)=C_d(T_d(2t-1)-c_i)$ use $c_i=1/2,-1/2$. Their roots and endpoints are separated $\gg d^{-2}$ by the cosine formula. Round the lower coefficients of $cP_i(X)$ into residues mod C. Modulo odd primes up to $d_s$ set the polynomial to 1. Modulo 2 use a monic irreducible found by enumeration and repeated squaring tests. Modulo ℓ use c times a split polynomial with d distinct roots avoiding m in field one, and $c(X^d-X-s_*)$ in field two, with $s_*$ missing from $x^d-x$. Subtract C times the base-m digit polynomial of $C^{-1}f_i^{\rm pre}(m)\bmod N$, making $f_i^0(m)=0\bmod N$.

Let G be the base-m digit polynomial of N, of degree $\le d-2$ since $N<m^{d-1}$. Independently vary each field by
$$
f_i(X)=f_i^0(X)+C[(X-m)\sum_{j=0}^{d-2}v_{i,j}X^j+(z_{i,0}+Xz_{i,1})G(X)] .
$$
Ranges run from 1 to $2L_0^2$ times widths U for $v_0,v_1$, $V_2$ for $v_2$, $V_0$ for $v_3,\ldots$ and Z for both digits. These preserve the leading coefficient and congruences. Only odd primes $\le d_s$ divide c, with reduction 1 there; reduction mod 2 is irreducible. Thus the polynomials are primitive irreducible and $cN$ is prime to J. On [0,1] rounding costs $O(dCm)$, the leading two variations $(4+o(1))CmL_0^2U$, and the others $O(dCmL_0^2(V_2+Z))=o(CmL_0^2U)$. Consequently $|f_i-cP_i|<c/K_1$.

The targets have derivative magnitude at their roots at least $\sqrt3 d C_d$, and $|P_i''|=O(d^4 C_d)$. Sign changes put true roots within $w^2$. Compute dyadic approximations $\widehat\rho$ to the target roots within $w^3$ by rational series. At each root use windows $[\widehat\rho+w,\widehat\rho+1.1w]$ and $[\widehat\rho+2w,\widehat\rho+2.1w]$ for $t=a/b$. Samples $x=(a,b)$ use prime b. Let $f_i[x]=b^d f_i(a/b)$, $Y_i(x)=c b^d |P_i(a/b)|$. $Y_i/(cb^d)\in[C_dw,1.5C_d]$, so $\ln(Y_i(x)/X_0)=O(D)$. Raw relations have both $f_i[x]$ nonzero squarefree J-smooth. Delete bad, shared and slope-m hits as below. Prime denominators exceed B. Form rows V of 1 and root indicators and rows U of centered embedding logs of $a-b\theta_i$, using Helmert differences.

### Turning full rank into a checked order

Let $F_i=\mathbb Q(\theta_i)$. At $p\nmid b$, subtract the fixed offsets $\min(0,v_{\mathfrak p}(\theta_i))$ from the valuations of $a-b\theta_i$ at $\mathfrak p\mid p$. These differences are nonnegative. Their residue-degree-weighted sum is $v_p(f_i[x])$: multiplicativity of the p-adic Gauss norm of the primitive polynomial gives $v_p(c)+\sum_s\min(0,v_p(\theta_{i,s}))=0$, and the field norm sums the lifted valuations. For $p\mid b$ no valuation occurs since p exceeds B, $p\nmid c$, and a is a unit. A hit at a simple slope root $a/b$ for a squarefree value gives its unique degree-one ideal once by simple-root lifting. Row 1 cancels offsets.

Let b mark the d split roots over ℓ in field one, the full ideal factorization of (ℓ). If $Vc=-E b$ then
$$
 (\gamma_1,\gamma_2)=
 \left(\ell^E\prod_x(a-b\theta_1)^{c_x},\ \prod_x(a-b\theta_2)^{c_x}\right)
$$
are units, with log vector (Uc) (the rational ℓ factor vanishes on centering). Integers $c\in\mathbb Z^{|\mathcal A|}$ and $E\in\mathbb Z$ with $Uc=0$ give $\gamma_i=\pm1$: norm-one absolute values imply every embedding has modulus one, and the fields are totally real. Since c in the polynomial leading-coefficient role is coprime to N, $\theta_i\mapsto m\bmod N$ extends from Z[1/leading coefficient,θ_i] to the localization inverting the tested $a-b\theta_i$. Comparing the two images gives $\ell^{2E}=1\bmod N$.

It suffices that some retained columns vanish outside a set of good root rows including the d roots over ℓ and that their stacked V,U coordinates span the restricted rows. Then $b\in\operatorname{im}_{\mathbb Q}V$ and $U(\ker V)$ has full real row rank.

Pivot minors solve for integer $c^{(0)},E_0>0$ with $Vc^{(0)}=-E_0b$ and integer $c^{(j)}$ spanning $\ker V$, of bit sizes $O(r\ln(r+2))$, $r\le1+2dB$. Their logs lie in the product Dirichlet unit lattice. Its minimum distance is bounded below: a real unit other than $\pm1$ with all magnitudes $<\sqrt2$ would give a nonzero integer norm of its square minus 1 of modulus $<1$. Packing gives covolume $2^{-O(d\ln(d+2))}$ or larger. Vector lengths are at most $2^{O(r\ln(r+2)+L)}$. Greedily maximize approximate Gram determinants for a basis: an extendible prefix has determinant at least squared covolume over squared length bounds of remaining vectors.  For basis matrix $\mathsf M$ the solution $x=-\mathsf M^{-1}Uc^{(0)}$ is rational, denominators dividing a sublattice index $\le2^{O(d(r\ln(r+2)+L))}$ by Hadamard. Cramer's rule and continued fractions recover x at polynomial precision. Multiply the resulting relation by its denominator lcm Q to get $E=QE_0$. Check $\ell^{2E}=1\bmod N$ and the polynomial bit bound before returning.

### Saturation and overall count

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

The norm scale gives $u_Y=\ln Y/\ln B=u_*+C_A d_*H/b_*+O(1)$. Error is $\le100$ eventually since $|d-d_*|\le2$, $\ln m=L/d_*+O(DH)$ with error $\le10DH$, $\ln c=2\ln m+10\ln A+17\ln B+O(D+H)$, and $\ln(Y/X_0)=O(D)$. Write $u=\ln X_0/\ln B$. Put $Z_J(s)=\prod_{p\in J}(1+p^{-s})$, $\phi=\ln Z_J$. For $\ln Y/\ln B\asymp u$ define $\alpha_Y$ by $-\phi'(\alpha_Y)=\ln Y$ and $\lambda_Y=(1-\alpha_Y)\ln B$. Partial summation with the prime number theorem gives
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

Put $Q_{\max}=A^3B^{12}=B^{O(1)}$, $T_*=2w^{-12.5}$, $D_0=\exp(D^{3/4})$ and $\nu_0=H^2/\ln B$. Catalog primitive conductors $D_0<d_0\le Q_{\max}$ with a zero of real part at least $1-\nu_0$ up to height $T_*$. The detector bounds their count by $e^{O(H^2)}$. Let $J_m$ be all their prime divisors lying in J. Each has $O(1)$ divisors in J, so $|J_m|=e^{O(H^2)}$. Call ℓ outside $J_m$ good.

Consider squarefree products of the primes in $J\setminus S$ in a reduced class modulo Q. Weight m by $W(m)=S_0^{-1}e^{-\pi(m-Y)^2/S_0^2}$ and multiply the sum by Q. For $Q\le Q_{\max}$, $w^{-2.8}\le R=Y/S_0\le w^{-6.2}$, and no catalogued conductor dividing Q, the sum is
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

Use independent discrete Gaussians of those widths and means $L_0^2$ times widths. Box tails are $O(e^{-cL^4})$. At $x=(a,b)$ let $r=a-bm$, $G_x=b^{d-2}G(a/b)$ and let H denote the homogenized varying polynomial in v. The image of the variation divided by Cb is
$$
S_x=rH(x)+(z_0b+z_1a)G_x .
$$
For primitive x any homogeneous degree-j evaluation onto $\mathbb Z$ is surjective: choose coefficients from highest X-degree, mod b, then divide by b recursively. Nonconstant coefficients can be $<b$. Also $(r,bG_x)=1$ by $G(m)=N$. Thus $S_x$ is onto.

For distinct samples let $\Delta=|a'b-ab'|>0$. There is a unit $v\bmod\Delta$ with $x'\equiv v x$: apply a Bezout functional for x, then use primitiveness of $x'$. A degree-j value pair is characterized by $h'\equiv v^j h\bmod\Delta$. After fixing h, add $(bX-aY)$ times a degree-$(j-1)$ form to hit every compatible second value, for $j\ge1$.

The image of $(S_x,S_{x'})$ is exactly $s'\equiv v^{d-1}s\bmod\Delta$. Indeed set $q=z_0+mz_1$ and rewrite $S_x=r(H+z_1G)(x)+qbG_x$, where G here is homogenized. Choose q by the two congruences modulo r and $r'$. They agree modulo $g=(r,r')$ since $g\mid\Delta$, $x'\equiv vx$, and $b'G_{x'}\equiv v^{d-1}bG_x$. At this q the target difference for $H+z_1G$ is a multiple of $\Delta/g$ because $(r',\Delta)=g$ (use $(b',r')=1$). Increment q by $\mathrm{lcm}(|r|,|r'|)$. Its target-difference increment is $\pm(\Delta/g)$ times a unit modulo g: its numerator before division by g is
$$
r b'(G_{x'}-v^{d-2}G_x)+(rb'-r'b)v^{d-2}G_x .
$$
The first summand divided by $\Delta$ is 0 mod g, the second is a unit mod g. This solves the congruence. Zero targets require exactly $|rr'|\mid q$.

A kernel basis uses forms divisible by $bX-aY$ (and by $b'X-a'Y$ in the pair), and digit lifts of $q=|r|$ or $|rr'|$ plus carry $(-m,1)$. Use base-m digits whose sizes are $\le mA^2$. Choose the first target by the descending digit method. For a pair, correct the second by the vanishing form times a descending digit interpolation of degree $d-3$. High coefficients then have size $O(A^2)$; the v0 and v1 corrections are $O(d\,m A^4)$, since the normalized target sizes are $O(d\,m A^2)$ after dividing by $b^{d-2}$, and passing to the correcting form costs at most $O(A^2/\Delta)$. Thus basis vectors scaled by the widths are $O(\sqrt d(B^{-8}+L_0^{-16}))$. With only a lower block of v free, factor out the fixed power of b; the vanishing forms give the same kernel bound.

Only roots at residues $s\ne m\bmod p$ are labels. At $p\in J$, b is a unit. Values and jets of total order ≤3 are free, using the quadratic part of H after dividing by $X-m$ except at m, where $z_0N$ sets its value first. If $p\mid\Delta$, the difference of image values divided by their denominators to power $d-1$, then by the slope difference, reduces to the derivative mod p. CRT gives the affine image constraints and a prescribed root assignment has probability $(1+O(e^{-L^4}))/\prod p$.

Use the scaled image kernel K. With values observed, each nonfixed prime in a term has at most one active root congruence on K, because divisibility and roots at the observed slopes are determined by the values. At another labelled slope s, the product $w_*$ of the one or two vanishing forms padded by Y powers acts by $(s-m)$ times its nonzero residue. It uses only $v_0,v_1,v_2$ and has scaled length $O(B^{-2}L_0^{-16})$. It generates the quotient by CRT. Without observations use the free $v_0,v_1$ directions. For one prime these span the image of two distinct roots by Vandermonde, or a value and derivative by the determinant $(s-m)^2\ne0$. For two primes use the $v_0$ direction and CRT, as there is one equation per prime. All these directions have the same short scaled bound. Any conditioned dual vector shorter than $cL^{15}$ pairs with the generators by less than $1/B^2$ and must pair to zero since these pairings have denominators dividing the product of primes. Its character on the quotient is trivial, so it lies in the underlying dual whose basis lengths force it to vanish. Thus conditional dual spacing is $\gg L^{15}$. Packing in dimension $O(D)$ gives Poisson error $O(e^{-L^4})$. Use Gaussian completion of squares and exact image covolumes for the fiber masses.


Divide $f_i[x]$ by $b^d$, the dominant variables are $C(t-m)(v_0+t v_1)$, $t=a/b$. The other normalized widths and their first derivatives are exponentially small since $d(V_2+Z)/U=e^{-\Omega(DH)}$. The design vector in units $-CmU$ and its slope divided difference have leading components $(1,t)$ and $(0,1)$ up to exponentially small errors. Hence first width is $\asymp CmU b^d$, second conditional width $\asymp CmU(b')^d\Delta/(bb')$. In normalized values the regression coefficient is bounded. Upon restricting first deviations to $L^2$ widths, second center relative error is $O(w^{2.8})$ as the first ratio $Y/S_0$ is in $[w^{-2.9},w^{-4.1}]$. On $\Delta/(bb')>w^2$, the conditional ratio belongs to $[w^{-2.8},w^{-6.2}]$. Outside these cuts use the unconditional upper bound below.

Write $Y_a=Y_i(x)$ for a sample $x=(a,b)$ and abbreviate sample indices by a below. Let $Q_a$ be the product of prescribed root primes hitting its slope, including ℓ when it hits. Put
$$
 Z_i(a)={Cb\over\varphi(Cb)}F(Y_a;J\cap\operatorname{supp}C),\qquad
 \Phi_i(a)={F(Y_a/Q_a;J\cap\operatorname{supp}Q_a)\over F(Y_a;\varnothing)} .
$$
A modulus is clean if no catalogued conductor divides it. A point is clean if $Cb\prod R_i$ is clean. A pair is clean if $b\ne b'$, $\Delta>bb'w^2$, $Cbb'\Delta\prod R_i$ is clean and neither $\ell^2$ nor any $p^2$ from $R_i$ divides $\Delta$. Write $E_i(a)$ for the squarefree smoothness event. With $C_L=L^{O(1)}$, $\epsilon=w$, the estimates are
$$
 \begin{array}{rl}
 \Pr(E_i(a)\mid R_i)&\ll C_L Z_i(a)\Phi_i(a),\\
 \Pr(E_i(a)E_i(a')\mid R_i)&\ll C_L^2 Z_i(a)Z_i(a')\Phi_i(a)\Phi_i(a'),\\
 \Pr(E_i(a)\mid R_i)&=Z_i(a)\Phi_i(a)(1+O(\epsilon))\quad\text{at a clean point},\\
 \Pr(E_i(a)E_i(a')\mid R_i)&=Z_i(a)Z_i(a')\Phi_i(a)\Phi_i(a')\gamma(a,a')(1+O(\epsilon))
 \quad\text{at a clean pair},
 \end{array}
 \tag{C}
$$
where $\gamma(a,a')=\prod_{d_s<p\le\sqrt B,\,p\mid\Delta}p/(p-1)$. The clean estimates use roots outside $J_m$.

Divide a one-point value by $Q_a$. The lattice step becomes $Cb$ with ℓ removed on a hit, and width $s_a/Q_a$. The progression is reduced and its allowed smooth products omit the hit primes. Applying (A) with the target center and the one-prime saddle ratios gives the clean formula: the totient change from removing ℓ is relative $O(1/\ell)$ and its Euler removal changes non-hit normalization by $O(B^{-.49})$. The unclean formula uses (B). In all these applications the logarithm of $YQB/S_0$ in (B) is $O(DH)$, also at the smallest two-point width, since the step and width share $C\Delta$ up to denominator and root-prime factors. Thus $(1-\alpha)\ln(YQB/S_0)=O(H)$ and normalization costs $C_L$ including the saddle factor. Center errors and Gaussian tails here are negligible relative to the indicated estimates.

The second step before division is $Cb'\Delta$ times forced primes hitting only $a'$. After division it is $Cb'\Delta/Q_{\rm both}$, removing ℓ from C on a hit, where $Q_{\rm both}$ multiplies shared forced primes. Its width is $s_{a'|a}/Q_{a'}$. Inert constraints impose no factor. At primes of $\Delta$ outside C the second residue is the first times the unit $v^d$. For clean pairs remove shared forced primes; first smoothness implies coprimality at primes outside J, giving totient ratio $\gamma(1+O(B^{-1/2}\ln A))$. Exclude other J-divisors of the first value at relative cost $O(p^{-\alpha_*})$ by (A) after division by p. This times $C_L$ and summed over $O(L)$ divisors is $O(B^{-.49})$. A shared simple ℓ root when $\ell\parallel\Delta$ forbids one first-quotient residue mod ℓ at relative cost $O(1/\ell)$ by (A). For unclean pairs use (B) after removing the fixed common gcd.

### Concentration after centering

Give the windows equal masses. In each window first choose a denominator prime b uniformly and then an integer a in it uniformly. There are $\asymp A/\ln A$ choices of b and $\asymp Aw$ choices of a per b. At fixed b a slope class mod $hQ$ is one class of a. For $h\le L^{4096}$ squarefree supported on $d_s<p\le\sqrt B$ and Q a product of ≤2 primes in J, differentiable weight f has class mean equal to its full mean divided by hQ, with error $O(\|f\|_{\rm sc}E_B/(hQ))$, $E_B=L^{-1000}$. The scaled norm bounds $|f|+(Aw/L^{100})|\partial_a f|$. The endpoint and within-block errors fit because $A/B^2=L^{C_A+o(1)}$. Sum over b. Root distances $\ge w/2$ bound log derivatives by $O(d/(Aw))$, and $|\partial_{\ln Y}F|\ll F$.

For nonslope-m roots outside $J_m$, put $z_p(a)=p^{\alpha_*/2}1_{a/b=r\bmod p}$ at coordinate ((i,p,r)). Let $L(a)$ have components $\ln|a/b-\rho_{i,s}|+\ln(b/A)$. Define $r(a)=(1,z(a),L(a))$, $W(a)=\pi(a)/(Z_1(a)Z_2(a))$. Form $\widehat C=\sum_a W(a)1_{E_1(a)E_2(a)}$ and $\widehat H=\sum_a W(a)1_{E_1(a)E_2(a)}r(a)r(a)^\top$, before deleting bad roots or columns. The model matrix $U_a$ has the outer product of $(1,(m_p),L(a))$, using m_p in the field. Replace the diagonals for root coordinates by $d_p$, and same-field distinct-prime entries by the exact two-prime expression preceding (A). Same-prime entries of distinct coordinates can be assigned the simple outer-product entries; they will be bounded directly. Put $U_*=\sum_a\pi(a)U_a$. For coordinate pairs not on distinct roots of the same rational prime set
$$
 M_{\alpha\beta}=M_\alpha M_\beta,\quad
 M_0=1, M_{(i,p,r)}=p^{-\alpha_*/2}, M_{\rm \log}=L,
$$
with $M_{\alpha\alpha}=1$ for root diagonals. Exclude pairs of distinct roots over one prime. Conditioning on prescribed roots,
$$
 \mathbb E[(\widehat H_{\alpha\beta}-\widehat C U_{*,\alpha\beta})^2\mid R_1,R_2]
 \le M_{\alpha\beta}^2 E,\qquad E=L^{-512}.
 \tag{D}
$$
For fixed ℓ roots no conditioning is needed; $\widehat C=1+o(1)$ with probability (1-o(1)).

In the entry sum set $g=r_\alpha r_\beta-U_{*,\alpha\beta}$ and $\Pi=\Phi_1\Phi_2$. Partition by hits on the at most two entry primes, splitting a hit at ℓ by its actual simple root; the hit modulus $Q'\le B^2$, each type has mass $O(1/Q')$. Except for unintended ℓ hits, $|g|\Pi\ll Q'M_{\alpha\beta}$. If ℓ is absent from the entry, its hit factor is $O(\ell^{1-\alpha_*})\le L^3$ and joint weights cost $\le L^{20}$. At fixed denominator, adding the ℓ-hit progression to the type costs relative $O(d/\ell+dQ'/(Aw))$, or $O(d/\ell+dhQ'/(Aw))$ in an extra slope class modulo $h\le L^{4096}$. These are $o(E_B^2)$ after polynomial weights. Thus discard unintended ℓ hits in the off-diagonal moment; (C) bounds their total contribution even on unclean pairs. In the diagonal bound retain the polynomial weight. If ℓ is an entry prime it is already included in $Q'$.


Nonclean pairs cost at most their type-relative mass times $O(C_L^4 M_{\alpha\beta}^2)$ by (C). On the diagonal (C) cancels an inverse $Z_i$ per field. Effective PNT gives $-\phi'/\ln B=J(\lambda_Y)+o(1)$ and $\phi=P(\lambda_Y)+o(1)$ by partial summation, since their log-scale weights grow only polynomially in L and quadratic Euler terms are negligible. Thus $\lambda_Y=J^{-1}(\ln Y/\ln B)+o(1/u_*)$. Inverse normalizer cost across both fields has log at most $2G(u_*)+((2C_A d_*\lambda/b_*)+o(1))H+210H$ by $G'=\lambda$ and the $O(H)$ curvature charge. The diagonal divides this factor times $M_{\alpha\beta}^2 L^{O(1)}B^2$ by $A^2w$ by hit densities. Since $G(u_*)=b_*$ and $2d_*\lambda/b_*\to\xi/(1+\xi)<1$, the reserve exceeds $(C_A-210)H$, absorbing $L^{3000}$ including $1/w$, hit factors and the $L^{-512}$ target. The bound (B) gives $C_L\le L^{150}$: $YQB/S_0\le e^{100DH}$ by $Q\le C b'\Delta B^3$, and $1-\alpha\le1/D$, with curvature and hit factors polynomial. Thus $w C_L^4 L^{120}=o(E)$. Close slopes cost $O(w)$ plus endpoints. Equal b, or a denominator dividing any catalogued conductor, cost $e^{-\Omega(DH)}$ by the number of b and the catalogue size. Forced prime squares in $\Delta$ cost $O(B^{-1/2}+B^2/(Aw))$ by slope progression counting. For clean root types, if a catalogued $d_0$ divides $Cbb^\prime\Delta\prod R_i$ with both denominator primes avoided, its primes avoid ℓ and all prescribed root primes. Then $s=d_0/\gcd(d_0,P_0)>D_0^{.99}$ divides $\Delta$, because $P_0<D_0^{.01}$. For fixed x and a second hit type of modulus $Q'$, the slope congruences and $s\mid\Delta$ form an index $sQ'$ lattice in $\mathbb Z^2$, since x is primitive and $(s,Q')=1$. Its primitive points in a box of radius $A$ number $O(1+A^2/(sQ'))$: if $\lambda_2>\sqrt2 A$ all points are collinear, else a reduced basis bounds the count by $O(A^2/\det)$. The type-relative cost is $O((\ln A)/w\,(1/s+Q'/A^2))$, since samples use $A/\ln A$ denominators and $Aw$ numerators. Sum over $e^{O(H^2)}$ conductors, using $s>D_0^{.99}$. All errors sum to $o(E/C_L^4)$.

On clean pairs the main term in the centered variance is the double sum of
$\pi(a)\pi(a')g(a)g(a')\Pi(a)\Pi(a')\gamma(a,a')^2$. Extend it over all pairs, with negligible error by the preceding exceptional-pair estimates and the harmonic bound on γ. Expand $\gamma^2$ as a sum of $\eta(h)1_{h\mid\Delta}$, where h is squarefree with primes $d_s<p\le\sqrt B$ and $\eta(p)=(2p-1)/(p-1)^2$. For $h>L^{4096}$ use a shortest divisor prefix $h_0$ in $(L^{4096},L^{4096}\sqrt B]$. Cost is $O((\ln A)/w\,(1/h_0+B^2/A^2))$ by the same primitive lattice bound. The tail is $o(E_B^2)$ since $h_0>L^{4096}$, $(\ln A)/w\le L^{1421}$ and $\prod(1+\eta(p))\ll(\ln B)^4$. For $h\le L^{4096}$ and one slope class mod h, omission of unintended ℓ hits costs $o(M_{\alpha\beta}E_B/h)$. For the other primes, the pointwise product (r_\alpha r_\beta\Pi) is represented on its required hit progression by (Q,U_{a,\alpha\beta}) exactly, by the one- and two-prime ratios defining (U_a). For (Pi) alone the extra hit factors change its unrestricted average by relative (O(B^{-.49})), as each has density 1/p and ratio (O(p^{1-\alpha_*})). The progression averaging lemma therefore bounds
$$
 \left|\sum_{a/b\equiv r\bmod h}\pi(a)g(a)\Pi(a)\right|
 \ll M_{\alpha\beta}E_B/h.
$$
The main terms cancel by the definition of $U_*$. Summing the squares of these class averages against $\eta(h)$ costs $O(M_{\alpha\beta}^2E_B^2)$, since there are ≤ $h$ classes and $\sum_h\eta(h)/h=O(1)$ by the convergent prime product. This proves (D), including all preceding errors. With no prescribed roots, the same 1-point averaging gives $\mathbb E\widehat C=1+o(1)$ and the 2-point estimate gives variance $O(\sum_{p>d_s}p^{-2})+o(1)$ from the nontrivial terms of the γ expansion, hence the asserted normalizer concentration.

### Preserving rank while deleting bad relations

Only use nonslope-m roots in F. Let $\mu(F)=\sum_{(i,p,r)\in F} p^{-\alpha_*}$, and $w_i=(p^{-\alpha_*/2}\ln p)$ on the roots of field i outside $J_m$. The CRT and jet arguments give the two-prime probabilities and two independent constraints for multiple roots at labelled slopes. Shared roots constrain two independent fields. Summing probabilities gives, with probability (1-o(1)), $\mu(F_i)\le3u$, $|w_i|^2=(1+o(1))\phi''(\alpha_*)$, and total bad-root mass outside $J_m$ at most $B^{-.4}$. Each mean root count is $1+O(1/p)$ except ℓ. Two-prime independence gives variances $B^{-.49}L^{O(1)}$. Removing medium primes costs negligible weight.

Put $T=\widehat H-\widehat C U_*$. At roots outside $J_m$ the following events all hold with probability (1-o(1)) by (D) and Markov. The squared Frobenius sum $F^2$ over all entries except root diagonals and pairs of distinct roots over the same prime, and $D_A=\sum_p p^{-\alpha_*}T_{pp}^2$ over root diagonals, are $\le E^{.98}$. The sum $F_\ell^2$ of the squares over entries from ℓ roots to other-prime roots is $\le \ell^{-\alpha_*}E^{.98}$. Put $\tau=E^{1/4}$. The mass of roots with $|T_{pp}|>\tau$ is $o(E^{.46})$, and no ℓ root reaches that threshold. To justify the sums over random indices, multiply the entry bound conditioned on each ordered pair of roots by its probability, which is (O(1/p)) or (O(1/(pp'))) unless the ℓ root is deterministic. The sums of $M_\alpha^2$ over log and constant coordinates and expected root coordinates are polynomial in L by the same prime estimates. The summed scale bound is $O(L^6)\ll E^{-.02}$, diagonal mass is bounded by $D_A/\tau^2$, and ℓ has d tests.

For deleted roots D write $\Delta_p(D)=\sum W(a) z_p(a)^2$ over raw smooth columns meeting a deleted root, and $W_D=\sum W(a)$ over those columns. Delete all medium roots initially. Their expected $W_D$, $\sum_{p\notin J_m}p^{-\alpha_*}\Delta_p(D)$, and $\sum_{l\mid\ell}\Delta_l(D)$ are each $\ll B^{-.48}$. In fact use the one-point upper bound for an extra prescribed medium-prime hit, with the extra probability (1/p) and the ratio $O(p^{1-\alpha_*})$, and sum over $|J_m|$. Another root condition supplies the other moment; use (B) via (C) if unclean. Markov gives all three bounds $B^{-.46}$.

Also discard every column with a smooth value divisible by p at slope m mod p. For $p\ne\ell$ divide the one-point Gaussian by p; the normalized marginal then gains $1/p$, and (B) bounds the remaining squarefree average by $L^{O(1)}p^{1-\alpha_*}$ times $Z_i(x)\Phi_\ell(x)$, since p is coprime to Cb. Such slopes have mass $O(1/p)$ by numerator progression counting. Thus the expected lost weight is $L^{O(1)}\sum_{p\in J}p^{-1-\alpha_*}\ll B^{-.48}$. Weight by at most $8u$ for the root-weighted loss sum. For ℓ-root loss additionally restrict to one of its d slope classes, bringing factor $O(d/\ell)$ because $p\ell\le B^2$, while the hit ratio times $\ell^{\alpha_*}$ costs $L^{O(1)}\ell$. There is no slope-m hit at ℓ. Thus the same bound holds for all three losses; add them to the initial medium losses and use Markov. Include these columns in every loss $\Delta_p(D)$ and $W_D$ and discard them in the final certificate.

Work on the intersection of all these events and on the search rectangle. Start by deleting the medium roots, the bad roots, and root diagonals exceeding $\tau$. All ℓ roots are good. The nonmedium deletion mass starts at most $E^{.46}/2$. Repeatedly delete any remaining root p with $\Delta_p(D)>\delta=E^{1/8}$, using simultaneous stages. The mass of nonmedium deletions stays at most $\mu_*=E^{.46}$ and all ℓ roots survive. For distinct primes the union bound is
$$
 \Delta_p(D)\le \Delta_p(D_{\rm med})+
 \sum_{q\in D\setminus D_{\rm med},\,q\ne p}
 p^{\alpha_*/2}q^{-\alpha_*/2}\widehat H_{pq}.
$$
Here q≠p in the sum is a different rational prime. A root not initially bad never shares a hit in the same prime with another root: distinct same-field residues are disjoint, and cross-field shared roots were classified as bad. The model term $U_{*,pq}\le 2(pq)^{-\alpha_*/2}$ follows from the saddle ratios. The error for ℓ is bounded by $\ell^{\alpha_*/2}F_\ell\sqrt{\mu_*}\ll\delta$, together with the small medium loss and $O(\mu_*)$ model charge. For all newly deleted roots up to the next stage, apply the same union bound at each first crossing, with the current deletion set before that stage as the upper set. Multiply by $p^{-\alpha_*}$, sum, and use Cauchy–Schwarz for the T term. If their total mass is x, the inequality is
$\delta x/2\le B^{-.46}+F\sqrt{x\mu_*}$
once the constant model term is absorbed, since $\mu_*\ll\delta$. The inequality $F\sqrt{x\mu_*}\le\delta x/4+F^2\mu_*/\delta$ gives $x\le 4B^{-.46}/\delta+4F^2\mu_*/\delta^2<\mu_*/2$. This proves the induction until no more roots are deleted.

Restrict to $F_*$ and the columns meeting no deleted or slope-m root. The lost weight is $O(\mu_*)$ by the medium bound and $\sum_{q\in D\setminus D_{\rm med}}q^{-\alpha_*}\widehat H_{qq}$, using $D_A$ and the model diagonal. Each column has $O(u)$ hits since its squarefree values are $O(X_0)$ and their primes exceed $\sqrt B$. Cauchy–Schwarz bounds the lost Gram norm by $O(dL^2\mu_*+u\delta)$, using squared norm $O(dL^2)$ on constant and log coordinates and $\Delta_p\le\delta$ on roots. The retained Gram differs from $\widehat C U_*|_{F_*}$ by $o(L^{-10})$: the off-diagonal and diagonal errors contribute $F+\tau$, and the same-prime distinct-root entries vanish on these rows with model operator norm $O(dB^{-.49})$ by their diagonal blocks.

It remains to bound the model Gram from below on the actual centered log coordinates. Let $w_i$ now be restricted to F*. Its squared norm is still comparable to $\phi''(\alpha_*)$ since only $\mu_*$ weight of nonmedium roots was removed. On vectors with root coefficients $y_{F_i}\perp w_i$, the quadratic form of $U_*$ has lower bound
$$
 c\|y_F\|^2+{c\over u}\sum_a\pi(a)(y_0+\langle y_{\rm \log},L(a)\rangle)^2 .
$$
Write the model as the outer product plus diagonal $d_p-m_p^2=1+O(u^{-1})$ on roots, with same-field correction $-c c^\top$ up to $O(u^{-1})$ in operator norm, including its diagonal adjustments. Correlation coordinates are $c_p=w_{i,p}/\sqrt{\phi''(\alpha_{Y_i(a)})}(1+O(u^{-1}))$, so orthogonality makes its projection cost $O(u^{-2})\|y_{F_i}\|^2$. The outer product itself is $(g_a+z_a)^2$ where $g_a=y_0+\langle y_{\rm \log},L(a)\rangle$ and $z_a=\langle (m_p),y_F\rangle$ satisfies $z_a^2\ll u\|y_F\|^2$. Using $(g+z)^2\ge g^2/2-z^2$ multiplied by a sufficiently small constant over u absorbs the negative bound into the diagonal. The log mean square is at least $L^{-O(1)}(y_0^2+\|y_{\rm \log}\|^2)$. For each root subtract the mean log vectors of its two intervals; the common $\ln(b/A)$ averages cancel. The diagonal entry of this $2d\times2d$ matrix has magnitude at least $\ln(2/1.1)>1/2$. Off the diagonal the entries are $O(d^2w)$ by separation, giving operator norm $O(d^3w)=o(1)$. Thus the interval mean differences bound $\|y_{\rm \log}\|$ with a constant factor. Each log row has polynomial norm in L, so any interval mean bounds $y_0$ after accounting for $y_{\rm \log}$. Jensen's inequality with equal interval masses gives the stated polynomial inverse bound.

For a retained column the exact identity
$\sum_{p\in F_i}p^{-\alpha_*/2}\ln p\,z_p(a)=\ln X_0+\sum_s[\ln|a/b-\theta_{i,s}|+\ln(b/A)]$
holds by squarefreeness and complete retention of each surviving value's primes. For original coefficients add a multiple $t_i w_i$ to each root coefficient to make it perpendicular to $w_i$. Subtract $t_i$ from each log coefficient for that field and subtract $\sum_i t_i\ln X_0$ from the constant. The column linear form is unchanged. Centered original log coefficients have sum zero in each field, so this map has an inverse on its image with polynomial norm in L: recover t_i from the mean log coefficient, then undo the shifts, using $\ln X_0,\|w_i\|\le\mathrm{poly}(L)$. Thus norm loss is at most polynomial. Replacing true logs by their model values changes each coordinate by $O(w)$. Inverse coefficient norm costs $O(L^2)$. Interval differences bound the log/constant squared norm by $O(L^3)$ times mean square ($d\le L$, log norms $O(L)$). With $u\le L$ the gap exceeds $L^{-10}$ eventually, so the $E$ powers suffice. Its top norm is polynomial. The weighted log-only error is $O(dw^2)$ in squared norm. Cauchy–Schwarz gives change $L^{O(1)}w$ below the gap. Positive definiteness holds on the original coordinates.

Positive definite Gram gives row span for any deletion set satisfying these bounds. Good ℓ number $(1/2-o(1))B/\ln B$.

## Separating the two coefficient searches

Use conditional means without computing the conductor catalogue. For each ℓ, use potential root labels $(i,p,r)$ with $r\ne m\bmod p$, marking an actual label by its linear root congruence. Fix the model $U_*$ on these labels using the same formulas, independent of the coefficients. For a proposed deletion set $S\subset J\setminus\{\ell\}$, keep only labels at primes outside S. Define a penalty.

- Charge $4(\widehat C-1)^2$. Per field charge $(\mu(F_i)/u-1)^2+16(\|w_i\|^2/\phi''(\alpha_*)-1)^2$. Charge bad-root mass times $B^{.4}$, upper bounding the union by the sum of the multiple- and shared-root indicators.
- Charge the terms of $F^2,D_A,F_\ell^2$ with their displayed thresholds as divisors, after restricting labels to the kept primes. Add the squared ℓ diagonal entries divided by $\tau^2$. An entry term is multiplied by the existence indicators of the labels it uses. Mass with error beyond $\tau$ is bounded by $D_A/\tau^2\le E^{.48}$.
- Per deleted p charge $e^{-H^3}$ plus
  $B^{.46}\sum_a W(a)1_{E_1(a)E_2(a)}(1+8u+\ell^{\alpha_*}1_{\ell\mid f_1[x]})\sum_i1_{p\mid f_i[x]}$.
  On the boxes there are ≤ $8u$ hits per column. Also charge this sum for every p with the extra indicator $1_{a/b=m\bmod p}$, regardless of deletion. These charges bound all three initial losses divided by $B^{-.46}$.

Penalty less than 1 implies the bounds for the deletion and rank argument with S in place of $J_m$. Indeed $\widehat C$ stays in $(1/2,3/2)$, which suffices there, and removing at most $e^{H^3}$ primes changes $\|w_i\|^2$ by at most $e^{H^3}d B^{-.49}(\ln B)^2=o(1)$.  At good ℓ, $S=J_m$ yields mean $o(1)$: use (D) summed with the root probabilities for the squares, the stated concentration and second moments for the normalizer and norms, and the medium and slope-m loss estimates for the last charges, with any polynomial in L absorbed. $\mu$ and norm means are $(1+o(1))u,(1+o(1))\phi''$ by the prime integral and negligible catalogue. Gaussian box failure probability is $e^{-\Omega(L^4)}$.

Minimize the conditional penalty over prime deletions by weighted covering. A squared-entry cost is paid only if neither of its at most two labelled primes is deleted. Give each constraint a private variable for paying its cost, with unlabelled costs kept separately. Round all costs up on a common $2^{-L_0^2}$ dyadic grid with total excess $o(1/L^2)$. Raise each uncovered constraint's dual until a variable tightens and select it. Selected variables stay tight. Their cost is at most three times the dual lower bound because each constraint has at most three variables.

Fix each field in turn. For field two batch conditional covers for the two digits as below and keep an upper mean below $1/64$, possible by averaging. Freeze its deletion set. Then assign the higher coefficients in descending degree, enumerating each coordinate  and taking the smallest upper mean. Finally enumerate the two remaining dominant coordinates jointly, obtaining upper mean below $1/8$ over field one. Repeat batched digit, high-coefficient and dominant-coordinate choices for field one to reach penalty below 1. Total excess $o(1/L^2)$ per mean loses $o(1)$ over $O(d)$ choices. Verify all orders and skip failed primes.

### Conditional means and time

Expand each penalty term into at most two smooth values per field. Every arithmetic congruence in one term concerns one of at most two distinct nonfixed primes: a squared entry or norm term uses its two labels, a bad-root event has one prime (possibly both value and derivative), and a medium or slope-m loss term has one observed divisibility and the fixed ℓ pattern. In particular the product $P'\le B^2$ of distinct nonfixed moduli annihilates every constraint, even if the congruence index exceeds $P'$. Compute independent field factors, then multiply. Samples, labels, event choices, cover optimization, digits of precision polynomial in L, and Gaussian, saddle and log weights aside from the search ranges cost $e^{O(DH)}$. Indeed there are at most $A^2$ samples and $2B^2+2d+1$ labels. Threshold weights and inverse normalizers are $e^{O(DH)}$. Fixed fields require exact tests, including trial division up to B. Without observed values use the affine input congruence index and Gaussian Poisson estimate.

In an unrestricted field use the homogeneous image and conditional Gaussian fiber law. After fixing both digits and the top i coefficients, the active lower polynomial H has homogeneous degree $j=d-2-i\ge1$ with a factor $b^i$ removed. At sample x the observed integer is an affine function of H(x) with multiplier $Cb^{i+1}r$. At two samples H has the degree-j image modulo $\Delta$ established above. Compute all additional constraints by integer linear algebra on the two output values and at most four congruences, using $P'$. The two-output lattice contains the product modulus lattice with moduli $Q_x=Cb^{i+1}|r|\Delta P'$ and its counterpart. Mark quotient tuples at modulus $\Delta P'$ via polynomial-bit Smith reduction of the input maps (one output row for one observation, with $\Delta=1$). Marks number $e^{O(DH)}$. In the fully unrestricted case use $Q_x=Cb\Delta P'$. The covolume is the product of absolute moduli divided by the number of marked tuples. The early lower block retains $v_2$; its vanishing forms give the same fiber estimate. $P'$ is a period for the constraints and the mark count gives the actual covolume. Thus densities with exponentially small errors follow as before.

For $i\le\lfloor2(d-3)/3\rfloor$ use an include/skip subset table by exact residue mod $Q_x$ and rounded log index at mesh $h=2^{-\lfloor1536 D_0'H_0\rfloor}$. Tape-sort and merge prime updates. The table has $Q_xe^{O(DH)}$ states and counts of $\le B+1$ bits. Aggregate both signs up to $3X_0$ using relative rounding $O(Bh)$, extracting marked bins before pairing them. Per residue $O(X_0/Q_x+1)$ true values compensate for its modulus in the density, with $Q_x<X_0$ eventually. Normalized widths differ from the $X_0$ scale by at most $e^{O(DH)}$, since $b\ge A/2$ and slopes differ by $\ge A^{-2}$. Each sample/label count, term weight and residue enumeration is $\le e^{100DH}$. Gaussian width, derivative, normalization and contour prefactors combined are $\le e^{300DH}$, giving error at most $he^{1000DH}$ in the means, with negligible tails. Integrate Gaussian and saddle weights at mesh h with $O(L^2)$-bit rational series. The log cost is $\ln m+i\ln A+O(DH)$, or $O(DH)$ when unrestricted.

At $i=0$, build each $Q_x,h$ table once, independent of the fixed digits. Sort all tuple queries by table and residue, merge and spool each bin bucket for its matching queries. Each has $e^{O(DH)}$ bins. Regroup by tuple and term to sum using its affine offsets, multiply by shared other-field means and evaluate its cover. Table work $me^{O(DH)}$ and query/merge/cover work $Z^2 e^{O(DH)}$ add.

For larger i enumerate all remaining higher coefficients in their Gaussian boxes in the field factor. There are at most $(2L_0^2 V_0)^{d-3-i}B^2$ options, accounting for $v_2$. For each, count over $v_0,v_1$ in time $e^{\ln m+O(DH)}$. Use mesh h on both normalized coefficient boxes. Their log Gaussian derivatives are $O(L_0^2)$, hence the interval-constant weights have relative error $O(L_0^2h)$ throughout. Summing exact counts and weights gives aggregate error $\le hS^{1000}$. The number of rectangles is $e^{O(DH)}$. In each rectangle a value is affine in $s=bv_0+av_1$, whose projected interval has length $O(A L_0^2 U)$. Scan the integers s and test true values for smoothness. For one observation count admissible $v_1$ by progression floors using $v_0=(s-av_1)/b$, the box and the input congruences. For two observations order the slopes increasingly. With $\Delta=ba'-ab'>0$ the inverse is
$$
v_0=(a's-as')/\Delta,\qquad v_1=(bs'-b's)/\Delta.
$$
Mark residues of $(s,s')$ mod $\Delta P'$ from the input constraints. Each pair has one preimage. The box gives monotone piecewise-affine lower and upper bounds for $s'$ in s. Sort smooth lists by residue and use two forward scans, counting pairs by prefix counts. Residue tuples cost $e^{O(DH)}$. Integrate over fixed higher coefficients by their product weights. Approximation errors include the exponentially small box tails.

Put $S=e^{DH}$. Eventually $A\le S^3,B\le S^2,L,P_0\le S$, $Q_x\le mA^iS^{30}$ and $U\le m S^{62}$. The inverse mesh is at most $S^{1066}$ and $he^{1000DH}=o(L^{-3})$. Each table has at most $Q_x S^{1073}$ cells, each residue at most $S^{1073}$ log bins, and each late rectangle grid at most $S^{2141}$ boxes. Compute Gaussian normalizers/covariances and saddle weights before bin or rectangle loops. Per-bin density is the Gaussian formula, computed at the representative without quadrature. Separate quadratures and either the two bin loops or the late grid thus each fit $S^{2\cdot1066+100}$, with counts, keys and arithmetic bits $\le S^5$. Marking residues adds $\le S^{25}$ loops. Count terms, cover passes, tape merges, record arithmetic, high-coordinate options and all outer stages within $S^{2\cdot1066+1000}$ beyond the leading widths. The late scan length is $\le m S^{75}$ per rectangle, and the high-tuple log is $\le2(d-3-i)\ln A+100DH$ beyond it. The stated allowance covers both. Certificate work is polynomial in $A,B,L$ by the minor and unit bounds.

At $i=\lfloor2(d-3)/3\rfloor$, the balanced log width is $\ln m+(2/3)d_*\ln A+O(DH)$, within $E_\xi(L)+(14C_A/25+300)DH$ since $d_*/D\le.84$ eventually, $|\ln m-L/d_*|\le10DH$ and $\ln A\le3DH$. Since $14C_A/25+300+2\cdot1066+1000<2^{13}$, this fits the claim using grid minimization within $O(1)$. Digit/final costs at $2\ln m+O(DH)$ and saturation/split at $(3\ln2+o(1))T$ are smaller by order T. Use monotonicity at $L_n$.

## Strict growth comparison

Accepted level 4 0b31808e-84b7-433f-ba4f-24b5ea4c13cd gives $\exp(E_{\min}(L_n)+O(D_nH_n))$ with the same scales. Its member $g=\exp(E_{\min}(L_n)+2^{14}D_nH_n)$ dominates every new bound by a little-o ratio. This proves containment and level 5.
