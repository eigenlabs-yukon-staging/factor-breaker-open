Time $O(\exp(F(H_n)T_n+23D_nH_n))$ has exponent $O(T_n)=o(n/L(n)^\gamma)$, with witness $2^{n/L(n)^\gamma}$.

Return 2 at 0, 1 at 1. AKS, evens and powers (exponents through n); verify splits, recurse to least prime, fallback trial.

## Bounded-order split

Given even $M_*$ and $(p-1)/\gcd(p-1,M_*)\le I$, test $\gcd(z,N)$; for units put $w=z^{M_*}$, $b=\lceil\sqrt I\rceil$. Evaluate $\prod_{0\le i<b}(X-w^i)$ at $w^{jb}$, $1\le j\le b$, mod N by the tree below. The order bound gives a block gcd $>1$. Scan its differences, splitting or finding $M_z=M_*k_z$ killing z, $k_z=jb-i$. For $M_z=2^tv_z$ odd part $v_z$, gcd tests of $z^{2^jv_z}-1$ split or give common two-orders across primes (odd prime-power kernels). If the $v_2(p-1)$ differ, take q=p maximal, $\chi=(\cdot/q)$. Common two-orders miss the maximum, so $\chi=+1$ on tested units. Otherwise choose q the product of two distinct factors and $\chi$ the product of agreeing Legendre signs. These q are analytical; loop through dyadic scales up to $\ln N$. Radical evaluations reduce to each q constituent, with CRT for character sums.

Multiply degree-s polynomials by integer lift and radix-two FFTs of length $O(s)$. Approximate twiddles by rational series; route $O(s)$ butterflies per level by sorting. Errors grow by fixed powers of sN. Since $s=O(\sqrt I)$, poly(n) precision permits exact rounding. Reversed monic division uses Newton inversion of the constant-one series. Product/remainder tree levels have degree sum $O(\sqrt I)$, costing $\sqrt I\operatorname{poly}(n)$ tape steps.

For dyadic $L\le\ln q<2L$ put $K=\lfloor\sqrt L\rfloor$, $u=\lfloor\sqrt L/(100\log_2 L)\rfloor$, $X=q^{1/3}$, $Y=\lfloor X^{1/u}\rfloor$. Use $Y_*=2^{\lceil2000\sqrt L\log_2 L\rceil}\ge Y$ for tests. For $q_i=-1$ and the first K primes, their absolute product P has $\ln P=(1/2+o(1))\sqrt L\ln L$. Trial-divide first through $2^{\lceil10000\sqrt{n+2}\log_2(n+2)\rceil}$ capped at $N-1$, making short test norms coprime to N.

Let v be the odd part of $M_*\prod_i k_{q_i}$ and $\zeta=q_*^v$ have maximal two-order $2^r$. Lift $q_i^v=\zeta^{m_i}$ bitwise, testing signs at each isolating power for mixed signs and a split. For $i\ne *$, $\delta_i=m_i\bmod2$, $d_i=q_iq_*^{\delta_i}$ has root $d_i^{(v+1)/2}\zeta^{-(m_i+\delta_i)/2}$ mod N. Independent squareclasses give compatible radicals (remove repeated primes) for quadratic $F_b$ and biquadratic $E_{b,c}$. Conjugate sums put 2 or 4 times their integers in the radical span; invert these denominators. Discriminant bounds are $4P,256P^3$.

Enumerate closed ideal Hermite bases of determinant $\le Z$, the rounded $\sqrt{4P}Y_*$ or $(256P^3)^4$ in degrees 2,4. Use characteristic polynomials and Hermite reduction on the 256 quarter-radical residue classes for integral bases. Imaginary norm ellipses enumerate generators and units in $\mathrm{poly}(Z,D)$.

For real D remove content. Closure gives $I(a,b)=a\mathbb Z+(b+\sqrt D)\mathbb Z/2$. Multiply by $\rho=(\sqrt D-b)/(2a)$ to obtain $I(a',-b)$, $a'=|D-b^2|/(4a)$. Center b mod $2a$ for $a>\sqrt D$ to shrink fourfold. Otherwise normalize $\sqrt D-2a<b<\sqrt D$. If $2a>\sqrt D+b$, then $|b|<\sqrt D$ and $2a'<\sqrt D-|b|$, so the next step yields $0<\sqrt D-b'<2a'<\sqrt D+b'$. Work is $O(1+\ln Z)$ steps.

Among reduced pairs use the same map with $b'\equiv-b\bmod2a'$ below $\sqrt D$. Since $\sqrt D-b<2a'<\sqrt D+b$, we have $a'<\sqrt D$ and $b'=-b+2ja'$ with $j\ge1$, hence $2a'\le b'+b< b'+\sqrt D$. Reverse using b in $(\sqrt D-2a',\sqrt D)$ of class $-b'$, recovering a. This permutes at most D pairs. Invert the cycle multiplier from reduced $O_F$ to obtain $\varepsilon>1$ in the first embedding.

Scale a principal generator $\gamma$ by the unit to first embedding in $(0,1)$. A backward multiplier $\rho_-\in(0,1)$ cannot bring it above 1: otherwise $|\sigma_2\gamma|<(\sqrt D+b_-)/2$ by norm a and $\sigma_1\gamma>\rho_-$. Write its predecessor $a_-s+t(b_-+\sqrt D)/2$, so $\gamma=at+s(\sqrt D-b_-)/2$. The embedding inequalities give $|s|<2$. The case $s=0$ is integral in the first embedding, and $s=1,-1$ force $t\le0,t\ge1$ respectively, violating the second bound. The multiplier gap thus forces a visit to 1, certifying generation and units modulo sign. Undo multipliers/content. Their $\le D+O(1+\ln Z)$ products use polynomial bits.

For biquadratic J compute $(J\tau_i(J))\cap O_{F_i}$ for the fixing involutions. If $J=(\beta)$ contraction gives $(N_{E/F_i}\beta)$ of norm $a=NJ$. Require the norm matches and recover quadratic generators $\gamma_i$. A real subfield unit norms to its square there and $\pm1$ elsewhere. Multiplying by them makes real norms $\pm\gamma_i,\pm\gamma_i\varepsilon_i$ simultaneously. For each imaginary field enumerate $\gamma_i$ times its finite units. For norm choices $\delta_i$, root $\pm\delta_1\delta_2\delta_3/a$ since $\prod_iN_{E/F_i}\beta=\beta^2 N_{E/\mathbb Q}\beta$. For $J=O_E$ this lists unit cosets.

To root $u+v\sqrt d$, if $v=0$ root u or $u/d$. Else root $u^2-dv^2$ below, for each root s take $x^2=(u+s)/2$, $y=v/(2x)$, and verify. Verify roots and generated ideals. Test order/gcd on integers through $Y_*$, generators found, quadratic units and biquadratic unit coset reps. Other work is polynomial in cutoffs, discriminants and $\ln N$.

In K choose inverse-class representative b of norm $\le\sqrt{D_K}$ by Minkowski. Define the sign of q-coprime a by the tested generator of ab; unit tests make it well-defined. Multiplicativity reduces to the principal ratio $b_1b_2/b_{12}$, integral after multiplying by $N b_{12}$ with norm $\le D_K^{([K:\mathbb Q]+1)/2}$. For $F\subset E$ clear $b_F O_E/b_E$ by $N b_E$ at norm cost $\le D_F D_E^{3/2}$. These and the rational factors fit cutoffs since $\ln Y>12\ln P$ eventually. $\ln Z_E\le(6+o(1))\sqrt{n\ln2}\ln n$ places $Z_E$ below remaining prime factors. Compatible radicals give compatible evaluations; sign zero at excluded primes.

For $r\nmid Pq$, radical signs g give split labels $g^\perp$. If $\chi(r)=1$ the split signs agree and are $(-1)^{b\cdot w}$ there: split ideals extend to pairs with one common ideal in the compositum, and three signs multiply to $\chi(r)$. For norm $r^j$ the Walsh coefficients are nonnegative: with $\chi(r)=1$ put $(j+1)/2$ at w and w+g for odd j, or $(j+2)/2,j/2$ at 0,g for even j. With $\chi(r)=-1$ use zero for odd j and the character at 0 or g giving inert sign $(-1)^{j/2}$ for even j. Tests ensure zero coefficient at least 1 for $r\le Y$. Products convolve with mass at most divisor count. Orthogonality minus the b=0 term bounds the averaged field sum below by $\Psi_{Pq}(X,Y)-X(1+\ln X)/(2^K-1)$. Products of u primes in $(Y/2,Y]$ give $\Psi_{Pq}\ge X/[2(3\ln X)^u]$ by PNT and $u!\le u^u$. Since $u\ln(3\ln X)\sim(\ln2)\sqrt L/100$ and $K\ln2\sim(\ln2)\sqrt L$, this is $Xe^{-O(\sqrt L)}$ after subtraction.

Let $S_F(W)$ sum signs of integral F-ideals of norm $\le W$ before prime exclusions. Fix the inverse representative $\mathfrak b$ in each class, $N_b\le\sqrt D$, coprime to q. The ideals are $(\gamma)/\mathfrak b$ for $0\ne\gamma\in\mathfrak b$ modulo units and $|N\gamma|\le N_b W$. Their signs are $\chi(\gamma\bmod q)$ under the radical map, zero if nonunit. Tested units and the principal ratios above ensure well-defined multiplicative signs.

Use an imaginary half-open angular sector modulo units. In real F choose $\sigma_1\gamma>0$, $0\le t=\tfrac12\ln|\sigma_1\gamma/\sigma_2\gamma|<\ln\varepsilon_F$ for the fundamental unit. Split into $O(D^2)$ unit-length t-intervals by the $O(D)$ reduction multipliers of log size $O(\ln D)$. At left endpoint $t_0$ stretch by $(e^{-t_0},e^{t_0})$. The rays and norm hyperbola bound each region in radius $R=O(\sqrt{N_bW})$, with perimeter $O(R)$, as in the imaginary sector. Stretched norm-a ideal lattices have determinant $\asymp a\sqrt D$ and minimum $\gg\sqrt a$ by norms; reduced cell diameter is $O(\sqrt{Da})$. Tile by $O(\epsilon^{-2})$ squares, side $l\asymp\epsilon R$, $\epsilon=q^{-1/4000}$. Since $\epsilon l\gg\sqrt{DN_b}$, boundary cells lose $O(\epsilon W)$.

For $q^{.3}\le W\le q^{.4}$ average $\beta\omega$: $\beta\in O_F$ in ordinary embeddings $\le A_1=\epsilon l/(4\sqrt{N_b}B_1)$, $\omega\in\mathfrak b$ in stretched embeddings $\le\sqrt{N_b}B_1$, $B_1=q^{1/32}$. Counts are $\asymp A_1^2/\sqrt D,B_1^2/\sqrt D$. A nonunit beta lies in a kernel ideal of norm p, with $O(A_1^2/(p\sqrt D)+A_1/\sqrt p+1)$ points by reduced cells, negligible for $p\mid q$. Moves $O(\epsilon l)$ cost $O(\epsilon l^2/N_b)$ points. Omit zero at cost one.

Quotient multiplicities $\nu(z)$ for $(\gamma,\beta)$ have sum $O(A_1^2l^2/(DN_b))$. Collisions put $\gamma_1\beta_2-\gamma_2\beta_1$ in the intersection of $\mathfrak b$ and the kernel, of norm $N_bq$, with norm $O(N_bWA_1^2)=o(N_bq)$. Thus products coincide. Swapping the two betas bounds collision energy by product energy. A nonzero product w has at most $\tau(|Nw|)^2$ choices of ideal $(\beta)$, each with $O(\ln q)$ possible unit associates: the ordinary box and integral nonzero norm bound the embedding logs, and the regulator is bounded below. As $|Nw|<q^2$, $\sum\nu^2\ll q^{.006}\sum\nu$.

For $T(z)=\sum_\omega\chi(z+\omega)$ use its 16th moment. At p the $\omega$ fibres have spacing $\gg\sqrt{N_bp}$ by norm in the kernel intersection, size $O(B_1^2/p)$ for $p\le8B_1^2$ and injectivity above. Even residues at largest p require actual pairs, contributing $O(q B_1^{16})$. Odd at every p costs $O(\sqrt q B_1^{32})$ by Weil and CRT. Even only at smaller p gives $O(B_1^{32}/p^8)$ tuples by pairing fibres, each costing $O(p\sqrt{q/p})$. Thus $\sum|T|^{16}=O(q^{3/2})$. Unit beta rewrites the shifted sum with absolute bound $\sum\nu|T|$ divided by both shift counts. Hölder on $\sum\nu,\sum\nu^2,\sum|T|^{16}$ with powers $7/8,1/16,1/16$ gives
$$
 O((l^2/N_b)D^{1/16}\epsilon^{-3/8}B_1^{-15/8}W^{-1/8}q^{3/32+3/8000}).
$$
Its q exponent beyond $l^2/N_b$ is $\le-1/640$ for $D\le q^{1/200}$. Sum squares, intervals and $O(D)$ classes, with errors, yielding $S_F(W)=O(D^3Wq^{-1/4000})$. Excluding primes over P uses $O(4^K)$ Euler inclusion–exclusion terms dividing W by $\le P^2$, with sign coefficients bounded by one. The kernel already zeros one ideal over each $p\mid q$. Only the other ideal over smaller p can have norm $\le X$. For $p\le q^{.02}$ include its exclusion since $X/(pP^2)\ge q^{.3}$; otherwise its sum is $O((X/p)(1+\ln X))$ by the divisor count. The restricted bound $O(4^KD^3 Xq^{-1/4000})$, with $4^KD^3=q^{o(1)}$, contradicts the averaged lower bound. Use $e^{O(\sqrt L H)}$ tests. Short-factor products with $M_*$ use shifted additions; stream exponent bits at polynomial cost per bit.

## Mixed norms

Use $\mathcal I,m_*,a_*,b_*,k$ from claim 0. Set $L=\ln N,H=\ln L,D=(L/H)^{1/3},T=D^2H,S=e^{DH}$, $\eta=\ln H/H$, $\theta=10000/D$. Define $j(\lambda)=\int_{\theta}^1 e^{\lambda v}dv$, $J(\lambda)=\int_{\theta}^1 e^{\lambda v}dv/v$, $\sigma(u)=u\lambda-J(\lambda)$ with $j(\lambda)=u$. For q,K put $\mu=m_*q,a_H=a_*q^2,\beta=b_*q^2-K/D$, $U_F=(2\mu+a_H/\mu)/\beta,U_R=\mu/\beta$. Define $q_K(r,H)$ by its unique root in $[1,1+\eta]$ of
$$
 (2a_H-2\beta)H-[\sigma(DU_F)+\sigma(DU_R)]/D=KH/D .
$$
Use $F(H)=\min_r kq_0$ and r-mesh step $\asymp L^{-2}$. Run $q_{10}$, trial for $H\le100$ or failed brackets.
At mesh optimum $r_0$, take integer $d-1$ within 1 of guarded $D/\mu(r_0)$. Bisect $D/\mu(r)=d-1$ within $O(L^{-2})$. At this r, take dyadics $\ln B=\beta DH+O(1)$, $\ln A=a_HDH+O(1)$, and $m=\lceil L_0^{10}\lceil N^{1/(d-1)}\rceil\rceil$, with $L_0=L+O(1)\ge L$ and $\widetilde H_0=\ln L_0+O(L^{-2})$. Take $d_s=\lfloor\sqrt d\rfloor$, $P_0=\prod_{p\le d_s}p$, $P_o=P_0/2$. Set $B_s$ dyadic with $\ln B_s=.13\ln B+O(1)$ and use all primes $\ell\in[B_s^{.9},B_s]$. For each put $C=P_0\ell$, $\ln P_*=\theta\ln B+O(1)$ dyadic $P_*$, $\ln P_\sharp=.9\ln B+O(1)$, $J^\circ=\{p:P_*<p\le B,p\ne\ell\}$, $J_F=J^\circ\cup\{\ell\}$ and $J_R=J^\circ$. Use $I=2^{\lceil\widetilde I_0\rceil}$ with $\widetilde I_0=3T/\ln2+O(1)$ and trial-divide through $\lceil\sqrt I\rceil$; eventually any nonzero integer of size $e^{(\mu+o(1))T}$ is prime to remaining N.

Set $w=2^{-\lfloor\widetilde H_0\rfloor}$, $U=m A^2B^2 L_0^{100}$, $Z=m A^2B^2 L_0^6$, $V_0=B^2A^2L_0^8$. Use monic $P=C_d(T_d(2t-1)-1/2)$, $C_d=2^{1-2d}$. Approximate an interior Chebyshev angle midpoint by rational $\rho_0$, separated from roots by $\gg d^{-2}$. At roots and $\rho_0$ use windows $[\widehat\rho+w,\widehat\rho+1.1w]$ and $[\widehat\rho+2w,\widehat\rho+2.1w]$, with $|\widehat\rho-\rho|\le w^3$. Samples $x=(a,b)$ have prime $b\in(A/2,A]$ and these slopes. Choose window,b,a uniformly in turn ($\pi$).

Origin $(x_0,y_0)$ is drawn on residues $(1,0)\bmod C$ from independent discrete Gaussians centered at $(\rho_0 m,m)$ with widths $mL_0^{-200}$, truncated at $L_0^2$ widths. Enumerate primitive pairs (mass $1-o(1)$). Put $t_*=x_0/y_0$, $r_x=y_0 a-x_0 b$ and $Y_R=b m|a/b-\rho_0|$. These samples have $|a/b-t_*|\gg w$, $r_x\not=0$ and $(r_x,C)=1$. If $b\mid y_0$ then $r_x$ cannot be $J_R$-smooth since $b>B$.

Construct integral homogeneous G of degree d−2 with $G(x_0,y_0)=N$. Use descending interpolation, choosing each nonconstant coefficient in $[0,y_0)$ by inversion of the corresponding power of $x_0$ mod $y_0$, subtract and divide. Since $x_0/y_0$ stays in a compact subinterval of (0,1), the final coefficient is $O(N/y_0^{d-2}+y_0)=O(m)$. Choose $c=P_o3^j$ least with $c\ge 12 C C_d^{-1}L_0^{150}m L_0^2 U$, $j\ge1$. Round lower coefficients of $cP$ to prescribed residues mod C: constant 1 at small odd primes, a monic irreducible mod 2 found by enumeration, and c times a polynomial with d distinct roots mod ℓ. Let $f^0$ be the resulting binary form adjusted by subtracting $CY^2$ times the interpolant for $C^{-1}y_0^{-2}f^{\rm pre}(x_0,y_0)\bmod N$. $f^0$ keeps c and vanishes at $(x_0,y_0)\bmod N$.

Use
$$
 f=f^0+CY[(y_0X-x_0Y)H_v+(z_0Y+z_1X)G],
$$
with homogeneous $H_v$ of degree d−2. Digit widths Z and H widths U for $v_0,v_1$, $V_0$ otherwise have means $L_0^2$ times widths and boxes 1 to twice the means. Reduction conditions, primitivity and leading coefficient are unchanged. Coefficient bounds on [0,1] give $|f-cP|\le c C_d L^{-149}$ for large L. Derivatives of P give disjoint root displacements $O(L^{-149}/d)$ and total reality. Set $X_F=cA^d$, $X_R=mA$, $Y_F=c b^d |P(a/b)|$. Guard slopes/logs by dyadics. Then
$$
 \ln X_F=(2\mu+a_H/\mu)T+O(DH),\quad
 \ln X_R=\mu T+O(DH) .
$$
PNT has error $O(xe^{-c\sqrt{\ln x}})$. For $y=\ln x\le\ln B$, $(1-\alpha)y=o(\sqrt y)$ as $\lambda=O(H^2)$. Weighted partial summation for log Euler power/derivatives thus bounds errors by endpoints and $\int_{\ln P_*}^\infty y^{O(1)}e^{-c\sqrt y/2}\,dy=o(1)$. Thus $u_i=j(\lambda_i)+o(1)$ and Euler log $J(\lambda_i)+o(1)$. Square terms, excluded primes, and endpoint perturbation $O(e^{\lambda\theta}/(\theta\ln B))$ are negligible. Since $\sigma'=\lambda=O(H)$ and $u_i=DU_i+O(1)$, curvature and CRT logs give $-\ln Z_i=\sigma(DU_i)+O(H)$. Write $\epsilon=d-1-D/\mu=o(1)$. Then $\ln m=\mu T-\mu^2\epsilon DH+O(H)$ and $\ln c=2\ln m+2\ln A+2\ln B+\ln C+O(D+H)$. As $\ln C\le.13\beta DH+o(DH)$, the F upper error is $[3a_H+2.13\beta+(r-2)\mu^2\epsilon+o(1)]DH<7.17DH$ by $a_H<1.763,\beta<.8815$. R error is $<1.8DH$. With $\beta>.87$, load rises by $\le9/.87+o(1)$ in sum. Tilt $\lambda_i\sim H/3$ and curvature logs $(1+o(1))H$ give density loss $<4.5H$. Thus repeats reserve $5.5H$ and progressions $20H+O(1)$.

At $(\mu,a_H,\beta)= (m_*,a_*,b_*)$ use $U_i^0$. Since $j(\lambda)\sim e^\lambda/\lambda$ and $J\sim j$, uniformly for $q=1+O(\eta)$,
$$
 \sigma(DU_i)/D=U_i[H/3+(2/3)\ln H+\ln(U_i^0/3)-1]+o(1).
$$
Also $U_i=U_i^0/q+O(H/D)$ and $\sum_iU_i^0=3a_*$. The endpoint residuals are $-2a_*\ln H+O(1)$ and $a_*\ln H+O(1)$, with derivative $\asymp H$ since $a_H-\beta$ increases and $U_i$ decrease. For $0\le K\le10$ the K-partial divided by $H/D$ tends to $1-\sum U_i^0/(3b_*)=-1$, and the q-partial divided by H tends to $3a_*$. Since $k<1.89,a_*>1.759$, $k|q_K-q_0|\le .36K/D$. Bisect both inversions with certified dyadic quadrature and series ($\lambda=O(H)$). If a sign interval straddles zero, derivative bounds certify distance $O(L^{-2})$ at sufficient precision. Time is polynomial. Residual r-partials through order two are $O(\ln H)$ by $\lambda_i=H/3+O(\ln H)$, $D\sigma''=O(1)$ and $\sum U_i^0=3a_*$. Other second partials are $O(H)$, so $q_K',q_K''=O(\eta)$ in r. Since $k'$ has sign $2r^2+r-12$, the unguarded minimum is interior with bounded curvature and $\mu'<-c$. Aligning the degree moves r by $O(D^{-1})$, costing $O(T/D^2)=O(H)$ and giving $\epsilon=o(1)$.

### Order certificate

Let $F=\mathbb Q(\theta)$. At $p\nmid b$ subtract fixed $\min(0,v_{\mathfrak p}(\theta))$ at each $\mathfrak p\mid p$ from valuations of $a-b\theta$. These differences are nonnegative. Their residue-degree-weighted sum is $v_p(f[x])$: multiplicativity of the Gauss norm of primitive f gives $v_p(c)+\sum_s\min(0,v_p(\theta_s))=0$, and the field norm sums the lifted valuations. For $p\mid b$ no valuation occurs since $p>B$, $p\nmid c$ and a is a unit. A simple finite slope hit in a squarefree norm gives exactly one degree-one ideal by Hensel lifting. Row 1 cancels the fixed offsets.

Add the rational valuation rows of $r_x$, with one finite slope root at each eligible $p\in J_R$ and no ℓ root. Let V be the root rows and row 1, U the centered field logs projected to the embedding sum-zero subspace, and $b_\ell$ the d first-field rows of $(\ell)$. With integral $Vc'=-E b_\ell$, the field product $\gamma=\ell^E\prod_x(a-b\theta)^{c'_x}$ is a unit and $\prod_x r_x^{c'_x}=\pm1$. $\sum c'_x=0$ cancels centering and projection removes $\ell^E$. Thus $Uc'$ is the sum-zero unit log, giving $\gamma=\pm1$ if zero. The map $\theta\mapsto x_0/y_0\bmod N$ exists since c is invertible and the root congruence holds. Its linear forms map to $r_x/y_0$, which are units. Since $\sum_x c'_x=0$, comparison gives $\ell^{2E}=1\bmod N$.

Full retained row span gives the rational valuation solution and full real rank of $U(\ker V)$. Pivot minors give integral $c^{(0)},E_0>0$ and integer rational-kernel spanning vectors, all with $O(r\ln(r+2))$ bits, $r\le1+(d+1)B$. Their log vectors lie in the unit lattice with constant minimum distance: a unit with all magnitudes below $\sqrt2$ has an integral norm of its square minus one of absolute value less than one unless it is $\pm1$. Packing gives covolume at least $e^{-O(d\ln d)}$. Image lengths are bounded by $M=e^{L^{O(1)}r\ln(r+2)}$. Extendible partial Gram determinants are bounded below by squared covolume divided by $M^{O(d)}$. Approximate Gram comparisons select a spanning basis, and coordinates of $-Uc^{(0)}$ in it have denominators dividing the sublattice index, at most $e^{O(d\ln d)}M^{O(d)}$. Cramer's rule and continued fractions recover them at guarded precision. Clear denominators and verify the order by modular exponentiation. Cost $S^{O(1)}$.

### From verified orders to the splitter

Take M as the even lcm of verified orders. At the least prime $p\le\sqrt N$ these kill the subgroup from all but $e^{O(H)}$ band primes. Put $u=\ln(p-1)/\ln B_s$, $D\ll u\ll D^2$ after trial. Tilt squarefree subsets with independent probabilities $(1+\ell^\alpha)^{-1}$ to mean $\ln(p-1)$. PNT on $[B_s^{.9},B_s]$ gives $e^\lambda/\lambda\sim u$, $\lambda=(1-\alpha)\ln B_s\le(2/3+o(1))H$. Variance is $\sigma^2\asymp u\ln^2 B_s$, third moment sum $O(u\ln^3 B_s)$. Berry–Esseen gives mass $\gg1/H$ within $\sigma/H$ below the mean. Distinct products are $\le p-1$ with individual mass $\le e^{-\alpha(\ln(p-1)-\sigma/H)}$. Thus the index is $\le\exp((1/(3\cdot.13 b_*)+o(1))T)<I$ by $b_*>.87$. Hence $(p-1)/\gcd(p-1,M)\le I$. M has $S^{O(1)}$ bits. Splitting costs $\exp((1.5+o(1))T)$. Require $I\le N$, at least $B_s/(8\log_2 B_s)$ verified orders and a checked split, or trial-divide. All guards succeed eventually.

## Existence of a rank-rich pair

The classical region $\sigma\ge1-c/\ln(q(2+|t|))$ has only a possible simple real zero of a real primitive character. For $q,|t|\le Q$, uniqueness in width $c'/\ln Q$ follows by the nonnegative logarithmic derivative of $\zeta L_1 L_2 L(\chi_1\chi_2)$ for two distinct real primitive characters. Its Euler coefficients are $(1+\chi_1(p^j))(1+\chi_2(p^j))\ln p$. At $s=1+\varepsilon/\ln Q$, dropping other zeros gives $0\le(s-1)^{-1}-\sum_{i=1}^2(s-\beta_i)^{-1}+O(\ln Q)$, impossible for both $1-\beta_i\le\varepsilon/(4\ln Q)$ and small $\varepsilon$.

For a primitive nonprincipal $\chi$ of conductor $q\le Q$ with zero $\rho=\beta+it$, $\beta\ge\sigma\ge4/5$, $|t|\le V$, set $X=\lceil Q^2\rceil$, $Y=(Q(V+2))^{20}$, $a_n=\sum_{d\mid n,\ d\le X}\mu(d)$. Mellin inversion of $\sum a_n\chi(n)n^{-\rho}e^{-n/Y}$ uses $L(\rho+s)\sum_{d\le X}\mu(d)\chi(d)d^{-\rho-s}\Gamma(s)Y^s$. Shift to $\Re s=1/2-\beta$ with zero residue at 0. Periodic sums bound $L(1/2+iv)$ by $O(q(1+|v|))$, giving integral $O(Q(V+2)\sqrt X Y^{1/2-\beta})=o(1)$. Since $a_1=1$ and $a_{2\dots X}=0$, discarding the negligible tail $n>Y^2$ leaves a dyadic block $(J_0,2J_0]$ with a prefix of $a_n\chi(n)n^{-\sigma-it}$ of size $\gg1/\ln Y$ by partial summation.

For that block the primitive character square sum is $O((Q^2+J_0)\sum|b_n|^2)$ by Gauss sums and additive spacing $Q^{-2}$. Integrate squared Fourier sums and their derivatives on disjoint intervals of radius $\asymp(Q^2+J_0)^{-1}$, using Parseval after shifting frequencies. Binary prefix decompositions and integrating the square and absolute derivative in t over $[-V-1,V+1]$ cost $(V+2)(\ln Y)^{O(1)}$. With $\sum_{n\le2J_0}|a_n|^2\le\sum d_4(n)\ll J_0(1+\ln J_0)^3$, the number of detected characters is $\ll(V+2)(\ln Y)^{20}Y^{4(1-\sigma)}$. The log power covers prefix, derivative, divisor, block and threshold factors.

### Local smoothness estimates

In field i set $X_0=X_i,J=J_i,u_Y=\ln Y/\ln B,u=\ln X_0/\ln B$. The $u_Y$ are $\asymp D$ and $\ln(Y/X_0)=O(D+H)$ in each field. Put $Z_J(s)=\prod_{p\in J}(1+p^{-s})$, $\phi=\ln Z_J$. For $\ln Y/\ln B\asymp u$ define $\alpha_Y$ by $-\phi'(\alpha_Y)=\ln Y$ and $\lambda_Y=(1-\alpha_Y)\ln B$. Partial summation with the prime number theorem gives
$$
 \lambda_Y=\ln(\ln Y/\ln B)+\ln\ln(\ln Y/\ln B)+O(1),\qquad
 (-1)^j\phi^{(j)}(\alpha_Y)\asymp_j u(\ln B)^j\quad(j\ge1).
$$
Indeed for $\lambda$ between 1 and $(\ln L)^2$ the leading sum for $-\phi'(\alpha)$ is $(\ln B)(e^\lambda-e^{\lambda\theta})/\lambda$; higher derivatives replace the integrand $e^{\lambda v}$ by $v^{j-1}e^{\lambda v}$ on $v\in[\theta,1]$. Removing Euler factors, square terms or singleton ℓ costs $O(LP_*^{-\alpha}+P_*^{1-2\alpha})$ in normalized derivatives. $1-\alpha_Y=(1/3+o(1))\ln L/\ln B$.

For $S\subset J$ with $|S|=O(L)$ put
$$
 F(Y;S)={1\over2\pi}\int_{|t|\le1/\ln B}Y^{\alpha_Y-1+it}
 Z_{J\setminus S}(\alpha_Y+it)\,dt .
$$
The scale is
$$
 F(Y;S)={Y^{\alpha_Y-1}Z_{J\setminus S}(\alpha_Y)\over\sqrt{2\pi\phi''(\alpha_Y)}}
 (1+\kappa_1(\alpha_Y)+O(u^{-2})),\quad
 \kappa_1={\phi^{(4)}\over8(\phi'')^2}-{5(\phi''')^2\over24(\phi'')^3}.
$$
For $|t|\le (\ln u)/(\sqrt u\ln B)$ expand $\phi$ to degree five with sixth-order remainder. Odd terms integrate to zero and exponential degrees 4 and 6 give $\kappa_1$ by Gaussian moments. Higher even terms and remainders cost $O(u^{-2})$ by derivative bounds. Outside this range to $1/\ln B$, Euler cosine deficits give relative tail $e^{-c(\ln u)^2}$.

Differentiating the defining integral in $x=\ln Y$ gives $|\partial_x F|\ll F$, using $\alpha'(x)=-1/\phi''(\alpha)$ and the Gaussian bound. For differences of $\ln F(e^x;S)$ we can replace its smooth part by
$$
 S_1(x)=(\alpha-1)x+\phi(\alpha)-\tfrac12\ln(2\pi\phi''(\alpha))+\ln(1+\kappa_1(\alpha))
$$
up to $O(u^{-2})$, since excluding (O(L)) primes is negligible. Its derivatives satisfy
$$
 S_1'(x)=\alpha-1+O(1/(u\ln B)),\qquad
 S_1''(x)=-\phi''(\alpha)^{-1}(1+O(u^{-1})).
$$
These follow by the saddle derivative and the bounds for $\phi^{(j)}$; differentiating the explicit $\kappa_1$ term gives a smaller contribution. For $Y'\le Y$ with $\ln Y'\asymp\ln Y$, this also bounds the ratio (F(Y';S')/F(Y;S)) by $(Y/Y')^{1-\alpha_Y}\exp(O(\ln(Y/Y')/(u\ln B)+u^{-2}))$. Use the $Y_i(x)$ and $\alpha_*=\alpha_{X_0}$, and the following consequence for p,p'∈J distinct:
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

Put $Q_{\max}=A^4B^3<B^{12}$, $T_*=2L^{800}$, $D_0=\exp(D^{3/4})$ and $\nu_0=14H/\ln B$. Catalog primitive conductors $D_0<d_0\le Q_{\max}$ with a zero of real part at least $1-\nu_0$ up to height $T_*$. Here $\ln Y\le241\ln B$, giving count $<L^{15000}$. Let $J_m$ be their divisors in $J^\circ$ above $D_0^{.1}$; $|J_m|<L^{15001}$. Call ℓ good if no catalogued conductor is divisible by it. Each contains $O(1)$ primes from the ℓ band.

Sum squarefree products from $J\setminus S$ in a reduced class mod Q, weighted by $QW(m)=QS_0^{-1}e^{-\pi(m-Y)^2/S_0^2}$. For $Q\le Q_{\max}$, $w^{-2.8}\le R=Y/S_0\le L^{350}$, and no catalogued conductor dividing Q, it sums to
$$
 {Q\over\varphi(Q)} F(Y;S\cup(J\cap\operatorname{supp}Q))
 (1+O(R^{-2}+e^{-cD/H^2})).
\tag{A}
$$
For $|S|=O(L)$, $|\ln(Y/X_0)|\le10\ln B$, use a .29/.31 log cutoff. Tail cost is $O(R e^{-.15R^2})$ by progression counts. Convolve an interval with the bump $e^{-(.01-v^2)^{-2}}$ on $|v|<.1$. Cauchy at a quarter of the boundary distance gives cutoff derivatives $C^k k^{3k/2}$. At $\alpha+it$, $|t|\le1$, the Mellin transform is $Y^{\alpha-1+it}(1+O(R^{-2}))$ by odd cancellation. Log-Gaussian L¹ derivative bounds $C^k k!R^k$ follow from Cauchy at radius $1/(4R)$; multiply by the cutoff. Integration by parts with orders 0,2 gives L¹ norm $O(RY^{\alpha-1})$, and order $\asymp(|t|/R)^{2/3}$ gives tail $O(Y^{\alpha-1}e^{-cR^{.6}})$ past $R^2$.

For nonprincipal nonexceptional primitive characters at $|t|\le R^2$, prime sums $\sum_{x<p\le B}\chi(p)p^{-\alpha-it}=O(L^{-4})$ uniformly for $x\ge P_\sharp$. For conductors at most $D_0$, the simultaneous strip to height $2D_0$ has width $\gg D^{-3/4}\gg4\nu_0=\nu$, and $P_0<D_0^{.01}$ since $\ln P_0=O(\sqrt D)$. For the others use $\nu_0$. In both $\alpha\ge1-\nu/2$. The truncated Perron bound for the log-weighted sum on ((x,B]) is, with $H_P=L^{10}$,
$$
 \ll {\ln(d_0(|t|+H_P+4)/\nu)\over\nu}
 \left(x^{1-\alpha-\nu/2}\ln(H_P\ln B)+B^{1-\alpha}(\ln B)^2/H_P\right)+P_\sharp^{-.4}.
$$
Shift $-L'/L$ to $1-\nu/2$ at height $H_P$ about t. Borel–Carathéodory and Cauchy for $\ln L$ on disks centered at $1+\nu/2+i\tau$ with radii $3\nu/2,5\nu/4$ give the log/$\nu$ bound. Endpoints cancel the Perron pole; half-integers control truncation. Prime powers cost $O(P_\sharp^{-.4})$ and the shifted endpoint $L^{-5.4}$ or less, giving $O(L^{-4})$ by Abel summation. Above $|t|=L^{50}/\ln B$ the pole and exception are outside the rectangle. Below, use the explicit formula at height $\asymp D_0$ off zeros, with densities 1 (principal) or $-x^{\beta-1}$ (exceptional). Near zero the endpoint difference quotient is $O(x_2^{\Re\rho}\ln x_2)$. Other zeros/truncation cost $x(e^{-\Omega(D^{1/4})}+D_0^{-1})\operatorname{poly}(\ln D_0,\ln x)=O(xL^{-190})$.

For $|t|\le L^{50}/\ln B$, outside the principal saddle window (and throughout for the exception), the Euler deficit is $\gg u/\lambda_Y^2$. On $\ln p/\ln B\in[1-1/\lambda_Y,1]$ the density formulas give the sine-squared half-phase for principal, cosine-squared for the negative exceptional density. For the exception $1+x^{\beta-1}\cos(t\ln x)\ge(1+\cos(t\ln x))/2$; small phase keeps the cosine factor positive. For principal $|t|\ln B\ge1$. Integration over periods or distance from the nearest zero gives $\gg\lambda_Y^{-3}$ before $e^{\lambda_Y-1}$. Mellin transform is pointwise $O(Y^{\alpha-1})$ on this polynomial range. Above it upper-band cancellation gives deficit $\gg u$ absorbing the Mellin $L^1$ factor $O(R)$.

Write $\mathcal P$ for allowed primes coprime to Q, in increasing order, and $w_\chi(m)=\chi(m)m^{-\alpha-it}$. A group is a squarefree product $a>Q$ with $a/p_{\max}(a)\le Q$, hence $a\le QB$. Two shortest successive groups are uniquely specified by groups $a,b$ with $\max a<\min b$ (prime indices). The remainder uses arbitrary indices after $\max b$. Products without two crossings are $\le Q^2B^2<Ye^{-.31}$, so vanish in the cutoff Mellin integral.

Let $G_\chi(j)$ sum $w_\chi(a)w_\chi(b)$ over these pairs with $\max b\le j$. In the balanced binary tree of indices, each pair lies at the unique node separating $\max a$ on its left and $\min b$ on its right. At node I write the sums on these separate group sets as $X_{\chi,I},Y_{\chi,I,j}$; the cutoff on $\max b$ is in Y alone. Thus $G_\chi(j)=\sum_I X_{\chi,I}Y_{\chi,I,j}$. At one depth and each reduced residue r, the absolute masses $x_{I,r}$ obey $\sum_I x_{I,r}\le V$, as the left intervals are disjoint and each integer product appears once; the right masses likewise. Here
$$
 V=\sup_r\sum_{Q<a\le QB,\ a\equiv r\bmod Q}a^{-\alpha}\ll Q^{-\alpha}L^{O(1)}B^{1-\alpha}.
$$
This follows by bounding successive terms by $(kQ)^{-\alpha}$ for $1\le k\le B$. Orthogonality gives $\sum_{I,\chi}|X_{\chi,I}|^2\le\varphi(Q)\sum_{I,r}x_{I,r}^2\le\varphi(Q)^2 V^2$, likewise Y. Cauchy–Schwarz and $O(\ln B)$ depths bound $\sum_\chi|G_\chi(j)|\ll\varphi(Q)^2 Q^{-2\alpha}L^{O(1)}$ uniformly in j,t and exclusions.

Set $T_\chi(j)=\prod_{i>j}(1+w_\chi(p_i))$. For nonprincipal nonexceptional characters the upper part is bounded by prime cancellation and negligible exclusions. Below it, $\sum p^{-\alpha}\ll H e^{.9\lambda}=o(D)$ by partial summation. Thus $T_\chi(j)=e^{o(D)}$ in modulus, with differences $O(e^{o(D)}p_j^{-\alpha})$. The two-crossing sum is $\sum_j(G_\chi(j)-G_\chi(j-1))T_\chi(j)$. Summed over characters its absolute value is bounded by the G bound times $e^{o(D)}(1+\sum p_j^{-\alpha})$ by Abel summation. After Mellin integration and common $Q/\varphi(Q)$, the loss relative to $F$ is at most $RQ^{2(1-\alpha)}e^{o(D)}/Z=e^{-\Omega(u)}$; the phase $\bar\chi(r)$ has modulus one. Beyond $R^2$ the Mellin tail wins even times Q. This proves (A) for tested flags by interpolation on $|t|\le R^2$.

For reduced r mod Q, $Y>S_0>e^{.62} QB$, and $0<\alpha\le1$, the normalized Gaussian sum is at most a constant times
$$
 (YQB/S_0)^{1-\alpha}Y^{\alpha-1}Z_{J\setminus S'}(\alpha)+e^{-.15(Y/S_0)^2}.
\tag{B}
$$
For products in $e^{-.31}Y$ and $e^{.31}Y$, factor off the shortest ascending prime prefix at least $e^{.31}YQ/S_0$. Its product is within factor B of this threshold. The remaining product m is between $e^{-.62}S_0/(QB)$ and $S_0/Q$. For fixed m, the prefix lies in one residue class. Summing the Gaussian along it, with normalized spacing at most one, gives (O(1/m)). Bound this by $O((S_0/(QB))^{\alpha-1}m^{-\alpha})$ and sum the Euler product. The exterior Gaussian tail gives the other term. For nonunit classes, divide out the fixed gcd. If it is incompatible with squarefree smoothness the sum vanishes. Otherwise scaling Y,S₀,Q by its reciprocal leaves (B) with the original Y and Q for any fixed $\alpha$, since $(Q/g)B/(S_0/g)=QB/S_0$, and a subset of the Euler factors. This explains the use of (B) without a coprimality assumption in the moment bounds below.

### Uniform affine two-observation means

At primitive origins all rational-smooth samples satisfy $b\nmid y_0$. Divide the varying polynomial value at $x$ by $Cb$. Write $r=y_0a-x_0b$, $D_z=z_0Y+z_1X$, and choose an integral linear form $L'$ with $L'(x_0,y_0)=1$. Then $(L',y_0X-x_0Y)$ is unimodular. With $q=D_z(x_0,y_0)$, $D_z=qL'+k_z(y_0X-x_0Y)$ and the image is
$$
 s_x=r(H_v+k_zG)(x)+q A_0(x),\quad A_0=L'G .
$$
Here $(r,A_0(x))=1$: mod r, $x=L'(x)(x_0,y_0)$ with its multiplier a unit by primitiveness, and $G(x_0,y_0)=N$ is prime to r. Single evaluations are onto by primitive homogeneous interpolation. For two samples choose signed $\Delta=ba'-ab'>0$ and $x'\equiv v x\bmod\Delta$ with v a unit. A degree-j form has paired image given by $h'\equiv v^jh\bmod\Delta$: after hitting h add the primitive first vanishing linear factor times a degree-(j−1) form. Thus the required s-image congruence is $s'\equiv v^{d-1}s\bmod\Delta$. Solve q modulo r and r'. Their gcd $g=\gcd(r,\Delta)=\gcd(r',\Delta)$ since it divides both $x_0\Delta,y_0\Delta$. The s and $A_0$ congruences ensure compatibility mod g. Shifting q by $rr'/g$ changes the H-pair residual by
$$
 [v^{d-2} r'A_0(x)-r A_0(x')]/g .
$$
After division by $\Delta/g$ this is a unit mod g: the homogeneous $A_0$ difference vanishes after division by $\Delta$ and $(r'-vr)/\Delta\equiv y_0/b\bmod g$ by the determinant identity. Hence all compatible pairs occur, and for zero targets $q\in rr'\mathbb Z$. This unit test only needs b invertible modulo g. If $b=b'$, then $b\nmid r$ since $b\nmid y_0$ and $0<a<b$. The CRT choice $v=1\bmod |a'-a|$, $v=a'/a\bmod b$ gives the required proportionality and is a unit modulo $|\Delta|$.

Lift $q=rr'$ (r for one sample) by $z_0\equiv q y_0^{-1}\bmod x_0$, $0\le z_0<x_0$, $z_1=(q-z_0y_0)/x_0$. Include the primitive digit carry, with q=0. Both digit vectors have size $O(mA^2)$. To cancel either vector at the observations interpolate $F(t)=-D_z(t,1)G(t,1)/(y_0t-x_0)$. Since $G,G'$ are $O(md^2)$, $D_z,D_z'$ are $O(mA^2)$ and denominators are $\gg mw$, both values and divided differences are $O(mA^2 L^{24})$ by the quotient difference formula, even across the pole. Descending interpolation of the first value uses nonconstant coefficients below b. Correct with $(bX-aY)$ times an interpolant at $x'$, of normalized target $[F(t')-H_0(t')]/[b(t'-t)]$ and nonconstant coefficients below $b'$. This costs $O(mA^2 L^{24})$ in $v_0,v_1$ and $O(A^2)$ higher. The two digit lifts and the monomial multiples of the primitive observation factors generate the integral kernel, by the q divisibility and Gauss's lemma. For fixed digits keep only the vanishing generators, also after padding at a high prefix. All have scaled length $O(B^{-2}L^{-6})$ in the enlarged widths, allowing $\sqrt d$ in the norm.

For the free integer vector with width matrix $D_w$, scale by $D_w^{-1}$. Let $M$ be its integer raw evaluation map and $E=\ker(MD_w)$. A fiber is a translate of the scaled integral kernel $K$ in E, and its perpendicular component is fixed. Root labels impose affine congruences of period $P\le B^2$. On each prime the kernel index is $p^{\mathrm{rank}}$ for their rows on the integral generators. Observed slopes are tested in the raw value; unobserved non-origin slopes use the vanishing product, and an unobserved origin uses the q-lift (then $p\nmid rr'$). At fixed digits the origin test is fixed. Distinct same-prime observed labels are outside (D), and repetitions test once. For pure tests use rank mod p. Away from the origin $v_0,v_1$ give independent values at distinct slopes, or value and derivative at one slope. At the origin use q for value and $v_0$ for the jet or other slope. Thus the two-test ranks used below are 2. For R decompose each label into nonzero $y_0$ residues; the two-row kernel has rank zero, and the singleton kernel has scaled generator $O(CA L^{200}/m)$ before labels. Normalize conditionally and mix nonzero residues uniformly.

Write $I_K$ for the index of the homogeneous root-restricted kernel $K'$ in K and $I_0$ for the index in the full coefficient lattice. The indices are fiber-independent. $K'$ contains P times the displayed generators, so its dual has minimum $\gg L^6$ (in R the bound is larger); the pure coefficient lattice obeys that bound using scaled coordinate vectors. In dimension $j=O(d)$ a dual with minimum R has at most $(1+2t/R)^j$ vectors of norm at most t by disjoint balls. Poisson on each translate therefore has relative error $e^{-\Omega(L^6)}$, uniformly in the fiber and every prefix. For the raw image lattice $\Gamma$, orthogonal projection gives $\det(D_w^{-1})=\operatorname{covol}(K)\operatorname{covol}(\Gamma)/\sqrt{\det(MD_w^2 M^\top)}$. Gaussian normalization thus gives joint label-and-value mass $\operatorname{covol}(\Gamma)g(y)/I_K$ up to that relative error, where g is the continuous projected Gaussian density. Empty fibers contribute zero. Division by the pure label mass $1/I_0$ gives covolume of the conditioned image, by exact index sequence of difference lattices $[\Gamma:\Gamma_R]=I_0/I_K$. This proves the density formula including root normalization. Truncating independent coordinates at $L_0^2$ widths changes total mass by $e^{-\Omega(L^4)}$ uniformly after any prefix; fixed coefficients change only offsets.

Divide F values by $b^d(y_0t-x_0)$. First and divided-difference rows are $(1,t),(0,1)$ up to $o(1)$ in units CU, using the endpoint rational difference across the pole. Widths are $\asymp CUb^d|y_0t-x_0|$ and $\asymp CUb'^d|y_0t'-x_0|\Delta/(bb')$. For R the rows are $(-1,t),(0,1)$ and widths $\asymp bmL^{-200},b'mL^{-200}\Delta/(bb')$. Its CRT steps are C and $C\Delta$. A rational label s at p fixes $x_0=sy_0\bmod p$ with mass $(p-1)/p^2$ up to Poisson error. Given each nonzero residue of $y_0$ the CRT lattice has step Cp and known hit or reduced residues. Delete p after a hit quotient. Two hits imply $p\mid\Delta$, one hit excludes this. Other Euler or totient factors at p are $1+O(p^{-\alpha_R})$. There is no rational ℓ label.

Let $Q_i(x)$ multiply the prescribed root primes hitting x, plus fixed ℓ for F on an ℓ hit. With $F_i$ the scalar function for $J_i$, put
$$
 Z_F={Cb\over\varphi(Cb)}F_F(Y_F;\{\ell\}),\quad
 Z_R={C\over\varphi(C)}F_R(Y_R;\varnothing),\quad
 \Phi_i={F_i(Y_i/Q_i;J_i\cap\operatorname{supp}Q_i)\over F_i(Y_i;\varnothing)}.
$$
Write $E_i(x)$ for squarefree $J_i$-smoothness and $R_i$ for the prescribed root labels in a term. Call a point clean when $Cb$ times their primes has no flagged conductor divisor. With $C_L=L^{3.65}$ and distinct points in pair terms,
$$
\begin{array}{ll}
\Pr(E_i(x)\mid R_i)\le C_LZ_i\Phi_i,&
\Pr(E_i(x)E_i(x')\mid R_i)\le C_L^2 Z_iZ_i'\Phi_i\Phi_i',\\
\Pr(E_i(x)\mid R_i)=(1+O(L^{-100}))Z_i\Phi_i&\text{at a clean point},\\
\Pr(E_i(x)E_i(x')\mid R_i)=(1+O(L^{-100})) Z_iZ_i'\Phi_i\Phi_i'\gamma&\text{at a clean pair}.
\end{array}\tag{C}
$$
Here
$$
 \gamma=\prod_{d_s<p\le P_*,\ p\mid\Delta,\ p\ne\ell}p/(p-1).
$$
Unlabelled steps are $(Cb,Cb'|\Delta|)$ in F, $(C,C|\Delta|)$ in R. Intersect labels (one slope per bulk p) before hits. For a bulk F label, a miss at both samples changes neither step, a single hit multiplies its step by p, and a shared hit adds p only to the first (the second already has p from $\Delta$). Other labels are kernel tests. R labels fix unit $y_0$ residues and thus both origin residues, multiplying both steps by p. Fixed $\ell$ leaves base steps. Divide hit values, steps and Gaussian scales by p, omitting p in the quotient.

The quotient-lattice smooth mass, with Poisson $e^{-\Omega(L^6)}$ and box $e^{-\Omega(L^4)}$ errors, is
$$
 \sum_{y_1}^{\rm sm}q_1g_1(y_1)
    \sum_{y_2}^{\rm sm}q_2g_{2|1}(y_2;y_1),
$$
Sum over first class and second fiber. Hit scales cancel Jacobians. Within $L^2$ first widths, $|\bar y_{2|1}-\bar y_2|\le L^2\sigma_{2,\rm marg}=O(L^{-120}Y_2)$. Clean $L^{130}<Y/S_0<L^{320}$ is division-invariant. First ratios are $O(L^{163})$ in F and $O(L^{200})$ in R; second ratios multiply by at most $O(L^{80})$. Center logs lie within $O(D+H)+3\ln B$ of $\ln X_i$. All augmented steps divide unflagged $Cbb'|\Delta|P_{\rm lab}\le Q_{\max}$, $P_{\rm lab}$ the label-prime product.

Base primes $P_0$ and sample denominators give unit residues by the fixed reduction and primitiveness. A fixed $\ell$ miss is a unit, as are R label misses from the fixed unit coordinate. At shared bulk F hits $(p\parallel\Delta)$ neither quotient step retains p. Distinct fixed $\ell$ hits lose both factors; at shared R or $\ell$ hits only the second retains p. With $x'=v x+pz$, the second quotient mod p is a unit times $y_1$ plus the known degree-one or fixed-gradient term, so it excludes at most one first unit residue. Extra modulus p in (A) charges $O(1/p)$. Other hit primes are omitted by the squarefree condition.

For residual $p\mid\Delta$ outside bases, homogeneity sends units to units. At unforced bulk p charge a first multiple by adding p to its class and dividing: relative mass $O(p^{-1}F(Y/p;\{p\})/F(Y;\varnothing))=O(p^{-\alpha})$, with the second bounded by (B). There are $O(1/\theta)$ such p, exponentially negligible even times polynomial losses. Other second classes are reduced. Apply (A) inside and remove the center shift by the log derivative. Its totient multiplier is the base multiplier times $\gamma$, up to $1+O(L^{-100})$: only the small determinant primes outside C have nonnegligible additional factors. The others are bulk/large p or prescribed label primes with total inverse mass negligible. Apply (A) to the first class with those unforced primes omitted; its modulus gives the first base factor. Each hit gives its scalar ratio. This gives clean (C); singleton uses one sum. Excluding $\ell$ changes this by $O(\ell^{-\alpha_F})$.

For nonclean pairs use (B) after hit division, with its invariant gcd bound. Even for close slopes the core has the above shift, width factor $\Delta/(bb')$, and step factor $\Delta$. With at most B² label factors the quotient $YQB/S_0$ is at most $L^{O(1)}CA^3B^3$, for either projection or a singleton. Thus $S_0/(QB)\to\infty$ since $Y=e^{\Theta(T)}$. Relative (B) loss is at most $(YQB/S_0)^{1-\alpha}\sqrt{\phi''}$ times constants. Here $\sqrt{\phi''}=L^{.5+o(1)}$, so the H-exponent is $\le(3(1.77)+3.13(.885))/2.61+.5+o(1)<3.65$. Core tails are negligible. Repeated points use the singleton law. Clean pairs exclude equal denominators, slope gaps below $L^{-80}$, forced squares and flagged combined divisors.

### Concentration after centering

Use field saddles, $u=\max u_i$. On primitive origins F label masses have invariant rank up to Poisson error; (C) is uniform on R-smooth observations. In (D) use primitive-restricted label subprobabilities. Negligible rational restriction loss gives $\gamma^2$. The primitive mass $1-o(1)$ is not divided out.

Choose uniformly a window, its prime b, then a. Counts are $\asymp A/\ln A$ denominators and $\asymp Aw$ numerators per b. Given b, slopes fix a mod $hQ$. For $h\le L^{11}$ squarefree supported on $d_s<p\le P_*$, $p\ne\ell$ and Q of at most two J-primes, the class mean of f equals the full mean divided by hQ with error $O(\|f\|_{\rm sc}E_B/(hQ))$, $E_B=L^{-2.05}$. The scaled norm bounds $|f|+(Aw/L)|\partial_a f|$. The derivative/block loss is $O(LhQ/(Aw))=O(L^{-7.3})$ since $A/B^2=e^{20H+O(1)}$. Window distances bound log and center derivatives by $O(d/(Aw))$. On each fixed hit type, use $|\partial_{\ln Y}F|\ll F$ for both parts of each hit ratio; the weight derivatives are $O(d/(Aw))$ times their scale, also for the log products.

For root coordinates outside $J_m$, put $z_p(a)=p^{\alpha_*/2}1_{a/b=r\bmod p}$ at coordinate ((i,p,r)). For fixed reference roots $\rho_{F,s}$ of P and $\rho_{R,1}=\rho_0$, use $L(a)$ with components $\ln|a/b-\rho_{i,s}|+\ln(b/A)-\overline L_{i,s}$, centered under $\pi$. These log features are fixed in the penalty. Define $r(a)=(1,z(a),L(a))$, $W(a)=\pi(a)/(Z_1(a)Z_2(a))$. Form $\widehat C=\sum_a W(a)1_{E_1(a)E_2(a)}$ and $\widehat H=\sum_a W(a)1_{E_1(a)E_2(a)}r(a)r(a)^\top$, before deleting bad roots or columns. The model matrix $U_a$ has the outer product of $(1,(m_p),L(a))$, using m_p in the field. Replace the diagonals for root coordinates by $d_p$, and same-field distinct-prime entries by exact two-prime expression preceding (A). Use outer-product values for distinct same-prime coordinates, bounded directly. Put $U_*=\sum_a\pi(a)U_a$. For coordinate pairs not on distinct roots of the same rational prime set
$$
 M_{\alpha\beta}=M_\alpha M_\beta,\quad
 M_0=1, M_{(i,p,r)}=p^{-\alpha_*/2}, M_{\rm \log}=1000H,
$$
with $M_{\alpha\alpha}=1$ for root diagonals. Exclude pairs of distinct root coordinates over one prime. Conditioning on prescribed roots,
$$
 \mathbb E[(\widehat H_{\alpha\beta}-\widehat C U_{*,\alpha\beta})^2\mid R_1,R_2]
 \le M_{\alpha\beta}^2 E,\qquad E=L^{-4}.
 \tag{D}
$$
For fixed ℓ roots no conditioning is needed; $\widehat C=1+o(1)$ with probability (1-o(1)).

Set $g=r_\alpha r_\beta-U_{*,\alpha\beta}$ and $\Pi=\Phi_1\Phi_2$. Partition by hits on up to two label primes ($Q'\le B^2$), specifying the simple ℓ slope if labelled. Type mass is $O(1/Q')$ and $|g|\Pi\ll Q'M_{\alpha\beta}$ except for unintended ℓ hits. These supply $O(\ell^{1-\alpha_F})<L^{.06}$ per point and cost relative $O(d/\ell+dQ'/(Aw))$, omitting ℓ from $Q'$ unless specified. Thus within product weight $L^{.12}$ and (C) loss $C_L^4$ they cost $o(E_B^2)$ off diagonal. On one class mod $h\le L^{11}$ use $O(d/\ell+dhQ'/(Aw))$, giving $o(E_B)$ after weights. For repeats separate the extra ℓ factor from the label factors $\Pi_{\rm entry}$ with ratio $1+O(u^{-1})$ by the curvature estimate. Since $\Pi_{\rm entry}\gg1$ and $|g|\Pi_{\rm entry}\ll Q'M_{\alpha\beta}$, the repeated integrand $g^2\Pi$ is $O((Q'M_{\alpha\beta})^2)$ without the extra ℓ hit. Extra $O(L^{.06})$ has negligible mean by type mass.

Indeed with $Z(x)=Z_F(x)Z_R(x)$ and $I_x=1_{E_F(x)E_R(x)}$, the centered square averages to $\sum_{x,x'}\pi_x\pi_{x'}g_xg_{x'}\Pr(I_xI_{x'}=1\mid R)/(Z(x)Z(x'))$. On clean pairs the normalized probability is $(1+O(L^{-100}))\Pi_x\Pi_{x'}\gamma^2$. On each hit type $\pi$ mass $O(1/Q')$ cancels $Q'$ from $|g|\Pi$, so summing clean errors costs $O(M_{\alpha\beta}^2L^{-98})$ since $\gamma^2\ll L^2$.
Nonclean costs are type-relative mass times $O(C_L^4 M_{\alpha\beta}^2)$. Repeats at clean singletons cost $O(M_{\alpha\beta}^2L^{1.15}B^2/(A^2 Z_FZ_R))$: cancel one inverse $Z_i$ per field and one $Q'$ by hit mass, then use $\pi_{\max}\ll\ln A/(A^2w)$ with $w^{-1}<L^{.7}$, $\ln A<L^{.34}$ and singleton factor $L^{.06}$. Nonclean repeats require flagged b, costing $C_L^2$ more. There are $e^{O(H)}$ such b, with $O(Aw/Q'+1)$ points per type and b, giving $e^{-\Omega(DH)}$ relative loss within type. This also handles bad b or b' off diagonal. Close slopes cost $O(L^{-80}/w+Q'/(Aw))$; equal b costs $e^{-\Omega(DH)}$. Forced squares cost $O(1/(\theta P_*)+1/\ell+B^2/(Aw))$. After excluding flagged b and ℓ, a surviving $P_{\rm lab}$ contributes gcd $\le D_0^{.2}$ to a flag. Since $P_0<D_0^{.01}$, singleton steps are unflagged. For pairs $s=d_0/(d_0,P_0P_{\rm lab})>D_0^{.79}$ divides $\Delta$. Here $s'=s/(s,Q')>D_0^{.59}$. Compatible types have index $s'Q'$ by CRT as denominators are overlap units. Primitive box count is $O(1+A^2/(s'Q'))$: if $\lambda_2>\sqrt2 A$ they are collinear (at most two primitive points); otherwise a reduced basis gives $O(A^2/(s'Q'))$. The type-relative mass is $O((\ln A)/w(1/s'+Q'/A^2))$. Sum over $e^{O(H)}$ flags. All exceptional masses are $o(E/C_L^4)$.

On clean pairs the main term in the centered variance is the double sum of
$\pi(a)\pi(a')g(a)g(a')\Pi(a)\Pi(a')\gamma(a,a')^2$. Extend over all pairs: the artificial exceptional terms cost only $\gamma^2\ll L^2$ times their weighted mass, while actual terms use (C). Expand $\gamma^2$ as a sum of $\eta(h)1_{h\mid\Delta}$, where h is squarefree with primes $d_s<p\le P_*$, $p\ne\ell$ and $\eta(p)=(2p-1)/(p-1)^2$. For $h>L^{11}$ use a shortest divisor prefix $h_0$ in $(L^{11},L^{11}P_*]$. Cost is $O((\ln A)/w\,(1/h_0+B^2/A^2))$ by the same primitive lattice bound. The tail is $o(E_B^2)$ since $h_0>L^{11}$, $(\ln A)(\ln B)^4/w\le L^4$ and $\prod(1+\eta(p))\ll(\ln B)^4$. For $h\le L^{11}$ and one slope class mod h, omission of unintended ℓ hits costs $o(M_{\alpha\beta}E_B/h)$. For the other primes, the pointwise product (r_\alpha r_\beta\Pi) is represented on its required hit progression by (Q,U_{a,\alpha\beta}) exactly, by the one- and two-prime ratios defining (U_a). For $\Pi$ alone the analogous hit contribution has density $1/p$ and ratio $O(p^{1-\alpha_*})$, hence negligible. In each h-class the two sums are respectively $h^{-1}(U_{*,\alpha\beta}+O(M_{\alpha\beta}E_B))$ and $h^{-1}(1+O(E_B))$, by the progression lemma and the exact hit ratios. Subtraction gives
$$
 \left|\sum_{a/b\equiv r\bmod h}\pi(a)g(a)\Pi(a)\right|
 \ll M_{\alpha\beta}E_B/h.
$$
The main terms cancel by $U_*$. Summing the squares of these class averages against $\eta(h)$ costs $O(M_{\alpha\beta}^2E_B^2)$, since there are ≤ $h$ classes and $\sum_h\eta(h)/h=O(1)$ by the convergent prime product. This proves (D). Without prescribed roots, 1-point averaging gives $\mathbb E\widehat C=1+o(1)$ and the 2-point estimate gives variance $O(\sum_{p>d_s}p^{-2})+o(1)$ from the nontrivial terms of the γ expansion, hence the asserted normalizer concentration.

### Preserving rank while deleting bad relations

Let $\mu(F)=\sum_{(i,p,r)\in F}p^{-\alpha_*}$ and $w_i=(p^{-\alpha_*/2}\ln p)_{F_i\setminus J_m}$. CRT gives two-prime independence; multiple roots or shared roots constrain two jets or two fields. With probability $1-o(1)$, $\mu(F_i)\le3u$, $|w_i|^2=(1+o(1))\phi_i''(\alpha_{i,*})$, and total bad-root mass outside $J_m$ at most $P_*^{-.6}$. Per prime the mean count is $1+O(1/p)$ except ℓ. The rational root is unique when present, and at most $O(D/\theta)$ primes in $J^\circ$ divide $y_0$. Two-prime CRT gives variances $\ll(1+\ln^4 B)\sum_{p>P_*}p^{-2\alpha_*}\ll L^4P_*^{-.9}$. Removing medium primes costs negligible weight.

Let $T=\widehat H-\widehat C U_*$. Sum its squared entries over distinct-prime or log/constant coordinates ($F^2$), its root diagonals with weight $p^{-\alpha_*}$ ($D_A$), and ℓ-to-other-root squares ($F_\ell^2$). Set $J_0=dH^2+u+d$. Multiply (D) by label probabilities $O(1/p)$ or $O(1/(pp'))$ with ℓ fixed; summed root scale is $O(u+d)$ by the saddle. Then $\mathbb EF^2=O(EJ_0^2)$, $\mathbb ED_A=O(EJ_0)$ and $\mathbb EF_\ell^2=O(\ell^{-\alpha_*}EJ_0^2)$. Since $J_0^2=o(E^{-.25})$, $J_0=o(E^{-.125})$, Markov gives bounds $E^{.75},E^{.875},\ell^{-\alpha_*}E^{.75}$ with probability $1-o(1)$. At $\tau=E^{.249}$ the bad diagonal mass is $\le D_A/\tau^2=o(E^{.375})$ and ℓ diagonals (at most d) stay below τ by (D).

For deleted roots D write $\Delta_p(D)=\sum W(a) z_p(a)^2$ over raw smooth columns meeting a deleted root, and $W_D=\sum W(a)$ over those columns. Delete all medium roots . Their expected $W_D$, $\sum_{p\notin J_m}p^{-\alpha_*}\Delta_p(D)$, and $\sum_{l\mid\ell}\Delta_l(D)$ are each $\ll P_*^{-.9}$. In fact use the one-point upper bound for an extra prescribed medium-prime hit, with the extra probability (1/p) and the ratio $O(p^{1-\alpha_*})$, and sum over $|J_m|$. These primes exceed $D_0^{.1}$; envelope and root factors cost $<L^{50}$ via (C). Markov gives all three bounds $P_*^{-.8}$.

Include every finite origin-slope root in the preliminary rows. A polynomial root at the rational slope is shared and bad, with conditional probability $O(1/p)$ since its digit value is free. Other same-prime distinct slopes cannot share a column. The bad-root removal therefore suffices, without a separate slope-origin loss. With fixed digits the origin-slope polynomial root is a known arithmetic test.

Work on the intersection of all these events and on the search rectangle. Delete medium roots, bad roots and diagonals exceeding $\tau$. All ℓ roots are good. The nonmedium deletion mass starts at most $E^{.375}/2$. Repeatedly delete any remaining root p with $\Delta_p(D)>\delta=E^{.374}$, using simultaneous stages. The mass of nonmedium deletions stays at most $\mu_*=E^{.375}$ and all ℓ roots survive. For distinct primes the union bound is
$$
 \Delta_p(D)\le \Delta_p(D_{\rm med})+
 \sum_{q\in D\setminus D_{\rm med},\,q\ne p}
 p^{\alpha_*/2}q^{-\alpha_*/2}\widehat H_{pq}.
$$
Here q≠p in it sums to a different rational prime. A root not  bad never shares a hit in the same prime with another root: distinct same-field residues are disjoint, and cross-field shared roots were classified as bad. The model term $U_{*,pq}\le 2p^{-\alpha_{i,*}/2}q^{-\alpha_{j,*}/2}$ follows from the saddle ratios. The error for ℓ is bounded by $\ell^{\alpha_*/2}F_\ell\sqrt{\mu_*}\ll\delta$, together with the small medium loss and $O(\mu_*)$ model charge. For all newly deleted roots up to the next stage, apply the same union bound at each first crossing, with the current deletion set before that stage as the upper set. Multiply by $p^{-\alpha_*}$, sum, and use Cauchy–Schwarz for the T term. If their total mass is x, the inequality is
$\delta x/2\le P_*^{-.8}+F\sqrt{x\mu_*}$
once the constant model term is absorbed, since $\mu_*\ll\delta$. The inequality $F\sqrt{x\mu_*}\le\delta x/4+F^2\mu_*/\delta$ gives $x\le 4P_*^{-.8}/\delta+4F^2\mu_*/\delta^2<\mu_*/2$. This proves the induction until no more roots are deleted.

Restrict to $F_*$ and the columns meeting no deleted root. The lost weight is $O(\mu_*)$ by the medium bound and $\sum_{q\in D\setminus D_{\rm med}}q^{-\alpha_*}\widehat H_{qq}$, using $D_A$ and the model diagonal. Columns hit $O(u/\theta)$ roots. Cauchy–Schwarz bounds the lost Gram norm by $O(dH^2\mu_*+u\delta/\theta)=o(D^{-2})$, using squared norm $O(dH^2)$ on constant and log coordinates and $\Delta_p\le\delta$ on roots. The retained Gram differs from $\widehat C U_*|_{F_*}$ by $o(D^{-2})$: the off-diagonal and diagonal errors contribute $F+\tau$, and the same-prime distinct-root entries vanish on these rows with model operator norm $O(dP_*^{-.5})$ by their diagonal blocks.

Allow arbitrary log coefficients in the root-orthogonal Gram. Let $w_i$ now be restricted to F*. Its squared norm is still comparable to $\phi_i''(\alpha_{i,*})$ since only $\mu_*$ weight of nonmedium roots was removed. On $y_{F_i}\perp w_i$, the $U_*$ form is bounded below by
$$
 c\|y_F\|^2+{c\over u}\sum_a\pi(a)(y_0+\langle y_{\rm \log},L(a)\rangle)^2 .
$$
Write the model as the outer product plus diagonal $d_p-m_p^2=1+O(u^{-1})$ on roots, with same-field correction $-c c^\top$ up to $O(u^{-1})$ in operator norm, including its diagonal adjustments. Correlation coordinates are $c_p=w_{i,p}/\sqrt{\phi_i''(\alpha_{Y_i(a)})}(1+O(u^{-1}))$, so orthogonality makes its projection cost $O(u^{-2})\|y_{F_i}\|^2$. The outer product itself is $(g_a+z_a)^2$ where $g_a=y_0+\langle y_{\rm \log},L(a)\rangle$ and $z_a=\langle (m_p),y_F\rangle$ satisfies $z_a^2\ll u\|y_F\|^2$. Use $(g+z)^2\ge g^2/2-z^2$ with a small coefficient over u to absorb the negative term. Subtract the mean log vectors of the two intervals for each root. The common $\ln(b/A)$ cancels, and the matrix has diagonal magnitudes $>1/2$ and off-diagonal entries $O(w/|\rho_i-\rho_j|)$. Ordered combined cosine angles have spacing $\gg1/d$, and $|\cos\theta-\cos\theta'|\gg|\theta-\theta'|^2$, so row and column sums are $O(wd^2\sum_{j\ge1}j^{-2})=o(1)$. Equal masses and Jensen give $\sum_a\pi(a)g_a^2\gg\|y_{\log}\|^2/d$. Centering also bounds $y_0^2$, hence gap $\gg1/(ud)\gg D^{-2}$.

For retained columns
$\sum_{p\in F_i}p^{-\alpha_*/2}\ln p\,z_p(a)=C_i^{\log}+\sum_s[\ln|a/b-\theta_{i,s}|+\ln(b/A)-\overline L_{i,s}]$
Holds by squarefreeness with $C_F^{\log}=\ln X_F+\sum_s\overline L_{F,s}$ and $C_R^{\log}=\ln(y_0A)+\overline L_R$, using $\theta_{R,1}=x_0/y_0$. Add $t_iw_i$ to each root block to make it orthogonal to $w_i$. Subtract $t_i$ from its log coefficients and $\sum_i t_iC_i^{\log}$ from the constant. The form is unchanged. Original field-log coefficients sum to zero and the rational-log coefficient is zero, so the transformed sums recover both $t_i$. On this subspace the outer product, diagonal and saddle estimates give norm $O(dH^2+u)$, also for the close retained Gram. True log differences are $O(w^6/d)$ per coordinate by root displacement and distances $\gg w$. Cauchy–Schwarz gives Gram change $O(Hw^6)=o(D^{-2})$. The gap and injectivity give row span.

### Finite penalty

With $S=J_m$, use nonnegative penalties
$$
4(\widehat C-1)^2+
\sum_{i=F,R}\left[(\mu(F_i^+)/u_i-1)^2+
16(\|w_i^+\|^2/\phi_i''-1)^2\right]
+P_*^{.6}\mu(\mathrm{bad})
$$
plus $F^2/E^{.75}$, $D_A/E^{.875}$, $\ell^{\alpha_{F,*}}F_\ell^2/E^{.75}$ and the sum of ℓ diagonal squared errors over $\tau^2$. Here $u_i=\ln X_i/\ln B$, all root weights use the saddle of their field, and $F_i^+$ comprises its actual roots. Bad roots are repeated roots or shared rational slopes. Charge their indicators by the sum of the corresponding two-jet or shared-root indicators. Also charge $P_*^{.8}$ times the medium-prime column weight with multiplier $1+2u/\theta+\ell^{\alpha_{F,*}}1_{\ell\mid f[x]}$, where $u=\max u_i$, and count each $J_m$ hit in either norm. Each norm has at most $(1+o(1))u/\theta$ bulk hits, so these dominate the three medium losses. The combined mean is $o(1)$ by (D), pure CRT and medium loss. For repeated or shared rows use the conditional jet probabilities; rational label existence is deterministic given its origin and negligible exceptions at primes dividing y0 do not affect its weighted norm. All field-one ℓ roots are simple and no rational ℓ root occurs. Penalty below one supplies each inequality used in the retained rank argument. Choose flags before origins.

### Choosing a rational origin

For primitive nonprincipal characters of conductor in $(D_0,Q_{\max}]$, test $x=P_\sharp$ and prime $x>P_\sharp$ on dyadic meshes for $|t|\le L^{700}$ and $1-H/\ln B\le\alpha\le1$. Derivatives $\le$ $L(\ln B)^2$. Flag its conductor at threshold $L^{-3}$ with $L^{-5}$ errors. The Perron strip puts flags in the analytic catalogue, and interpolation gives $O(L^{-3})$ cancellation elsewhere, enough for (A). Singleton adds $e^{-\Omega(DH)}$. Enumerate unit characters and test prime reduction kernels in $S^{O(1)}$. Delete flagged divisors in $J^\circ$ above $D_0^{.1}$ and use ℓ dividing no flag.

Fix R label residues modulo $Q_R\le CB^2$. A common origin prime $p>d_s$ cannot divide $Q_R$. Its mass is $O((1/p+Q_R/U_0)^2)$ by progression counts, $U_0=mL^{-200}$; summing through $O(m)$ is $O(1/d_s)+o(1)$. A squarefree smooth observation forces $p\in J_R$, hence mass $O(p^{-2})$ as $pQ_R\ll U_0$. Divide both origin coordinates by p, rescaling centers and widths without changing CRT since $p\nmid Q_R$. The s=1,2 norm quotients omit p. Their normalized smooth mass is $\ll L^{12}p^{s(1-\alpha_R)}$ by (B), $C_L^2=L^{7.3}$ and the saddle ratio. Thus $\sum_{p>P_*}L^{12}p^{-2+2(1-\alpha_R)}\ll P_*^{-.4}$, uniform in the other labels and hit types. Thus pure tests use the primitive mass $1-o(1)$.

Fix primitive origin and R data. Expand the conditional penalty as $\sum_t a_t P_t$ in F label tests and at most two observations, keeping each centered product $g_xg_{x'}$ together. Multiply CRT label intervals by (C), using $1\pm L^{-99}$ on clean terms and $[0,C_L^s\prod Z_F\Phi_F]$ otherwise, with s distinct points; s=0 uses CRT alone. With intervals $[l_t,u_t]$, choose $a_tu_t$ for positive $a_t$, $a_tl_t$ otherwise, then round outward. Using $O(L^3)$ bits gives upper $U$ with
$$
 0\le U-\mathbb E_F[\text{penalty}]\le\sum_t |a_t|(u_t-l_t)+e^{-\Omega(L^2)} .
$$
Interval products cover uncertain signs; rounding fits $S^{O(1)}$ and coefficient sizes $e^{O(T)}$. $L^{-99}$ absorbs the clean constant eventually.

Integrate this spread over primitive origins as a subprobability. For each centered entry, on clean terms $1/Q'$ hit mass cancels $Q'$ in $|g|\Pi$; the rational smooth mass gives the second field law and $\gamma^2\ll L^2$. Hence the clean spread is $O(M_{\alpha\beta}^2L^{-97})$. For nonclean terms, unintended hits and repeats, the positive absolute-weight sums are bounded by the corresponding exceptional bounds of (D), hence $o(M_{\alpha\beta}^2 E)$. For $\widehat C$ terms use the same spread with $g=1$ and no labels. The linear medium loss uses its (B) envelope already charged in the mean; pure CRT terms have negligible rounding and tails. Summing with penalty label probabilities and thresholds yields $\int U=o(1)$. Since primitive mass is $1-o(1)$, minimize U over these origins.

Freeze the selected rational data. Use projected residue counts after prefixes. Pure tests use affine CRT. After digits and i high coefficients the free H degree is d−2−i, padded by $Y^i$, and each raw period is $R_x=Cb^{i+1}|r_x|$. Pair marks use $Q_x=R_x\Delta$ and at most $\Delta$ classes (singleton $\Delta=1$). Offsets are fixed. Until the terminal box the free H degree is at least two. Origin tests are fixed by digits, off-slope tests use the vanishing kernel, and observed hits impose a single scalar congruence. Merge each by CRT within a mark or discard it. This raises moduli by divisors of $P_{\rm lab}$, with no new marks. A miss uses identity minus its hit term.

At each bulk prime classify F labels by the observation slopes, origin slope and R slope if relevant. Elsewhere the observation vanisher times $y_0X-x_0Y$ evaluates to a unit, so the raw image and label probability are unchanged. Weights depend only on the class. Multiply by its slope count. At one prime two distinct labels occur only in pure tests: each special/generic case has the ranks above, and h generic slopes give $h(h-1)$ ordered distinct pairs. R and $\ell$ labels are fixed.

For projected g use signed-to-positive norms and marginal centers $\bar Y_j$. Let $z_j=\ln(y_j/\bar Y_j)$, $\alpha=\alpha_{X_F}$, and $W(z)=g(\bar Y e^z)\prod_j(\bar Y_j e^{z_j})^\alpha$. In Y-units the exponent is $-\pi(A_g(e^z-1))\cdot(A_g(e^z-1))$. Widths give $\|A_g\|\le L^{O(1)} A^2/|\Delta|,\|A_g^{-1}\|\le1$, when paired. Use strip $\tau=L^{-C}|\Delta|/A^2$ for fixed large C (singleton $\tau=L^{-C}$). On $|\Im z_j|\le\tau$, write $e^z=u+iv$. Then $\|A_gv\|\le O(L^{-1})(1+\|u-1\|)$ and $\|A_g(u-1)\|\ge\|u-1\|$. The modulus decays as $e^{-c\|u-1\|^2}$, and the tilt decays at negative infinity. The constant $\prod\bar Y_j^\alpha/\sqrt{\det\Sigma}$ is $\le S^5$ by the width bounds.

Periodize W with period $P=4L^2$ per axis. Strip norm is $S^{O(1)}$, and aliases on $|\Re z|\le L^2$ are $e^{-\Omega(L^2)}$ by the two tails. Shift contours for coefficient bound $S^{O(1)}e^{-2\pi\tau\sum|k_j|/P}$. Use cutoff $M=\lceil PL^2/\tau\rceil$, on the least zero-translate dyadic grid $\ge4M+4$ per axis. Axiswise radix-two FFTs cost $\le S^8$ and the same decay bounds aliases by $e^{-\Omega(L^2)}$. Taylor-expand scalar integrals on pieces $1/(4\ln B)$ in disks of radius $1/\ln B$. Euler magnitudes are $e^{O(D)}$ since $\sum p^{-\alpha}=O(D)$, and $\ln Y/\ln B=O(D)$. Cauchy gives the precision at degree $O(L^2)$, and B Euler factors.

Per mark compute $\sum_y y^{-\alpha+2\pi ik/P}$ by include-or-skip DP, scattering inclusion to residue times p. Shift phases by $\bar Y_j$. Paired marks give Cartesian supports, so combine scalar moments modewise. DP mass for $y>e^{L^2}$ is $\le e^{-L^2/\ln B}Z_J(\alpha-1/\ln B)=e^{-\Omega(L^2/\ln B)}$. Pairs also cost the other tilted mass $e^{O(D)}$. The $e^{-\Omega(L^4)}$ box-removal error and Fourier errors absorb all $e^{O(T)}$ weights. Round to $O(L^3)$ bits; reduce phases mod $2\pi$ and clip exponents below $-L^3$. DP amplifies error by at most $e^{O(D)}$ over $e^{O(T)}$ updates. Raw scans omit only the tail above $4X_F$. Each prefix has error $e^{-\Omega(DH)}$, costing at most twice this per minimum.

At i=0 each full $q\le Cb|r_x||\Delta|P_{\rm lab}^2=mS^{O(1)}$ is digit-independent; offset $f^0[x]+CbD_z[x]G[x]$ shifts the CRT request. Fixed modulus/support/mode DPs cost $mS^{O(1)}$. Per digit/mark emit $O(M^2)$ records with two residue keys and FFT weight/center phases. Join both moments by two sorts, multiply and reduce by digit, costing $m^2S^{O(1)}$. Across options, q and support are fixed per mark. Tabulate uncentered moments once, sort-join shifted residues, and apply phases. Let $W_0=\lceil\sqrt{4X_F}\rceil$. For $q\le W_0\sqrt{V/B}$ use DP costing $qBM L^{O(1)}$; otherwise scan $\le V(4X_F/q+1)$ integers. Batch test $y\mid\prod_{p\in J_F}p$ by candidate product tree and downward remainders. Layers use $O(N_{\rm scan}\ln X_F+B\ln B)$ bits. Tape FFT/Newton work is bit length times poly$(L)$ since log lengths are poly$(L)$. Either costs $W_0\sqrt{VB}M L^{O(1)}$. Marks $O(|\Delta|)$ cancel $M\ll A^2L^{O(1)}/|\Delta|$. With $V\ll A^2B^2L^{O(1)}$, pairs, labels and $\ell$ give $W_0A^7B^{3.5}B_s L^{O(1)}\le W_0S^{15.55}$ since $a_H<1.763,\beta<.8815$ by decreasing $a_*^3=4(r+3)^2/(9r)$. Joins and FFTs cost $S^{O(1)}=o(W_0)$.

Stop at free H degree two and test its $m^2 S^{O(1)}$ box, including its high coefficient. Total minimization loss is $o(1)$. Penalty below 1 gives a checked order. Sort binary records in $O(L)$ merges with polynomial-bit arithmetic. Two nearest-first stacks per tape give constant-step simulation. Read LSB first, push MSB first, clear work stacks and haltList.

Guard/work/cap $(3.6+15.55+3.6)DH$, cap halves $7.17DH$. Other exponents are smaller ($r>2$). At fixed U, $\partial_H(\sigma(DU)/D)=(D'/D)J/D-(\partial_HJ)/D=O(1)$, so $q_0'=O(1/H)$ and $kq_0T$ eventually increases uniformly. Minimize and pass to $L_n$; recursion adds $o(DH)$.
