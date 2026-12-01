Time $O(\exp(kq_0(H_n)T_n+15.28D_nH_n))$ has exponent $O(T_n)=o(n/L(n)^\gamma)$, with witness $2^{n/L(n)^\gamma}$. At cutoff c/D, stationarity gives $\partial_c\sigma=e^{\lambda c/D}/c$. The 4.8 to 3.52 change lowers σ by $\ln(4.8/3.52)+o(1)$, raising residual $\Theta(1/D)$; q derivative $\asymp H$ gives log-time gain $\Theta(D)$.

Output 2 at 0, 1 at 1. AKS, evens and powers (exponents through n); verify splits, recurse to least prime, fallback trial.

## Mixed norms

Set $L=\ln N,H=\ln L,D=(L/H)^{1/3},T=D^2H,S=e^{DH},\eta=\ln H/H,\theta=3.52/D$. Define $j(\lambda)=\int_\theta^1e^{\lambda v}dv$, $J(\lambda)=\int_\theta^1e^{\lambda v}dv/v$, $\sigma(u)=u\lambda-J(\lambda)$ for $j(\lambda)=u$. Fix $r=3$, $m_*=(2(r+2)/(3r^2))^{1/3},a_*=rm_*^2,b_*=a_*/2$, $k=2m_*$. For q put $\mu=m_*q,a_H=a_*q^2,\beta=b_*q^2-K/D$, $U_F=(\mu+a_H/\mu)/\beta,U_R=\mu/\beta$. Define $q_K$ as the unique q in $[1,1+\eta]$ solving
$$
 (2a_H-2\beta)H-[\sigma(DU_F)+\sigma(DU_R)]/D=KH/D.
$$
Use $q=q_{9.88}$, trial for $H\le100$ or failed guards. Take least odd d above a dyadic $L^{-2}$ approximation to $D/\mu+2$, then subtract 2 if excess exceeds 1.7. Set $j=d-1$, $m=\lceil N^{1/(d-2)}\rceil$. Dyadic cutoffs have $\ln B=\beta DH+O(1)$, $\ln A=a_HDH+O(1)$, $\ln B_s=.155\ln B+O(1)$, $\ln P_*=\theta\ln B+O(1)$, $\ln P_\sharp=.9\ln B+O(1)$. Take $L_0=L+O(1)\ge L$, $\widetilde H_0=\ln L_0+O(L^{-2})$, $d_s=\lfloor\sqrt d\rfloor$, $P_0=\prod_{p\le d_s}p$, $P_o=P_0/2$. For primes $\ell\in[B_s^{.9},B_s]$ use $C=P_0\ell$, $J_R=J^\circ=\{p:P_*<p\le B,p\ne\ell\}$, $J_F=J^\circ\cup\{\ell\}$. Dyadic $I=e^{2.83T+O(1)}$ and trial through $\lceil\sqrt I\rceil$ ensure nonzero integers of size $e^{(\mu+o(1))T}$ prime to remaining N.

Use $w=2^{-\lfloor\widetilde H_0\rfloor}$, $U=mA^2B^2L_0^{100}$, monic $P=C_d(T_d(2t-1)-1/2)$, $C_d=2^{1-2d}$. Choose rational $\rho_0$ near an interior Chebyshev angle midpoint, root separation $\gg d^{-2}$. Per root and $\rho_0$ use windows $[\widehat\rho+w,\widehat\rho+1.1w]$, $[\widehat\rho+2w,\widehat\rho+2.1w]$, $|\widehat\rho-\rho|\le w^3$. For $x=(a,b)$ choose window, prime $b\in(A/2,A]$ and a uniformly (weights $\pi$).

Origin $(x_0,y_0)$ has independent Gaussian widths $mL_0^{-200}$ centered at $(\rho_0m,m)$ on residues $(1,0)\bmod C$, truncated at $L_0^2$ widths. Enumerate primitive origins. Write $t_*=x_0/y_0$, $r_x=y_0a-x_0b$, $Y_R=bm|a/b-\rho_0|$. Then $|a/b-t_*|\gg w$, $(r_x,C)=1$ and $b\mid y_0$ excludes R-smoothness since $b>B$.

Take $c=P_o3^h$, least $h\ge1$ with $c>12CC_d^{-1}UL_0^{152}$. Round lower coefficients of $cP$ mod C to constant 1 at small odd primes, monic irreducible mod 2 (enumerate), and c times d distinct linear factors mod ℓ. Subtract $CY$ times a degree-j interpolant of $C^{-1}y_0^{-1}f^{\rm pre}(o)\bmod N$. Descending inversion at primitive o gives nonconstant coefficients below $y_0$ and constant $O(m+N/y_0^j)=O(m)$, also in degrees $d-2,d-3$. Cresult $f^0$.

Set $f=f^0+CYg$ with isotropic width-U discrete Gaussian g on $K_j=\{g:g(o)\equiv0\pmod N\}$. Its norm is $O(dL^2U)$, hence perturbation on $[0,1]$ is $O(Cd^{3/2}L^2U)=O(cC_dL^{-149})$. Reduction, leading coefficient and primitivity persist; roots move $O(L^{-149}/d)$ with signs fixed on windows. Put $X_F=cA^d$, $X_R=mA$, $Y_F=cb^d|P(a/b)|$, so $\ln X_i=DU_i\ln B+O(DH)$.

PNT with $xe^{-c\sqrt{\ln x}}$ gives $u_i=j(\lambda_i)+o(1)$ and Euler log $J(\lambda_i)+o(1)$: partial summation error is $\int_{\ln P_*}^{\infty}t^{O(1)}e^{-c\sqrt t/2}dt+o(1)=o(1)$, since $(1-\alpha)t=o(\sqrt t)$. Prime squares, omitted primes and dyadic endpoints cost $o(1)$. $-\ln Z_i=\sigma(u_{Y_i})+\tfrac12\ln\phi''+o(H)$ by PNT and the saddle. With $\epsilon=d-2-D/\mu\in[-.3-o(1),1.7+o(1)]$, $\ln m=\mu T-\epsilon\mu^2DH+o(DH)$. F,R log excesses in DH units are bounded by $(4+\epsilon)a_H-\epsilon\mu^2+2.155\beta+o(1)$ and $a_H-\epsilon\mu^2+o(1)$, since $\ln c\le\ln m+2\ln A+2.155\ln B+O(D+H)$. Their sum is $\le19.9325\mu^2+o(1)$. By $\sigma'/H\to1/3$ divide by $3\beta$ and add $(1+o(1))H$ from two prefactors: density loss $<5.431H$. Repeat reserve exceeds $4.449H$ and $A/B^2=e^{19.76H+O(1)}$.

Writing $U_i^0$ at $q=1,K=0$, $\sum_iU_i^0=3a_*$. The saddle expansion uniformly for $q=1+O(\eta)$ is
$$
 \sigma(DU_i)/D=U_i[H/3+(2/3)\ln H+\ln(U_i^0/3)-1]+o(1).
$$
This follows from $j,J\sim e^\lambda/\lambda$. The residual endpoint signs are $-2a_*\ln H+O(1)$ and $a_*\ln H+O(1)$, with derivative $\asymp H$ since $U_i$ decrease and $a_H-\beta$ increases. Bisection with certified dyadic quadrature, series and derivative guards gives error $O(L^{-2})$ in poly-time.

### Order certificate

Let $F=\mathbb Q(\theta)$. At $p\nmid b$ subtract $\min(0,v_{\mathfrak p}(\theta))$ from valuations of $a-b\theta$. Resulting nonnegative entries sum with residue-degree weights to $v_p(f[x])$ by the field norm and primitive Gauss-norm identity $v_p(c)+\sum_s\min(0,v_p(\theta_s))=0$. For $p\mid b$, $p>B$, $p\nmid c$ and a is a unit, so no entry. Hensel sends each simple squarefree slope hit to one degree-one ideal. Row 1 cancels the offsets.

V comprises row 1, root rows and rational valuations of $r_x$ (one finite root per eligible prime, none at ℓ). U projects centered field logs to sum zero. Let $b_\ell$ indicate the d F rows at ℓ. Integral $Vc'=-Eb_\ell$ gives unit $\gamma=\ell^E\prod_x(a-b\theta)^{c'_x}$ and $\prod_xr_x^{c'_x}=\pm1$. Row 1 cancels centering, projection removes $\ell^E$; $Uc'=0$ gives $\gamma=\pm1$. Since c is invertible and the root congruence holds, specialize $\theta$ to $x_0/y_0$ mod N, inverting linear factors as they map to units $r_x/y_0$. Row 1 gives $\ell^{2E}=1\bmod N$.

Full span gives rational valuation solutions and full $U(\ker V)$ rank. Minors give integer $c^{(0)},E_0>0$ and kernel vectors with $O(r\ln(r+2))$ bits, $r\le1+(d+1)B$, log lengths $\le M=e^{L^{O(1)}r\ln(r+2)}$. Unit logs have absolute minimum: all $|\sigma(u)|<\sqrt2$ entails $|N(u^2-1)|<1$, $u=\pm1$. Packing bounds covolume below by $e^{-O(d\ln d)}$. Extendible partial Gram determinants exceed its square divided by $M^{O(d)}$, permitting guarded basis selection. Coordinates of $-Uc^{(0)}$ have denominators dividing index $\le e^{O(d\ln d)}M^{O(d)}$. Use Cramer and continued fractions, clear denominators and verify the order in $S^{O(1)}$.

### From verified orders to the splitter

Even order-lcm M has $S^{O(1)}$ bits. At least prime $p\le\sqrt N$, all but $e^{O(H)}$ band primes are M-kernel elements. Tilt verified primes with probabilities $(1+\ell^\alpha)^{-1}$ to mean $\ln(p-1)$. For $u=\ln(p-1)/\ln B_s\in[cD,CD^2]$, PNT gives $e^\lambda/\lambda\sim u$, $\lambda=(1-\alpha)\ln B_s\le(2/3+o(1))H$, variance $\sigma^2\asymp u\ln^2B_s$, third moment $O(u\ln^3B_s)$. Berry–Esseen gives $\gg1/H$ mass within $\sigma/H$ below mean. Each product is $\le p-1$, with probability $\le e^{-\alpha(\ln(p-1)-\sigma/H)}$. The index is $\le e^{(1/(3\cdot.155b_*)+o(1))T}<I$ since $b_*>.77$. Split in $e^{(1.415+o(1))T}$. Require $I\le N$, $\ge B_s/(8\log_2 B_s)$ orders and checked split, else trial. Eventually guards succeed.

## Existence of a rank-rich pair

The classical zero-free strip $\sigma\ge1-c/\ln(q(2+|t|))$ permits one simple real exception. For $q,|t|\le Q$, nonnegative coefficients of $-G'/G$, $G=\zeta L_1L_2L(\chi_1\chi_2)$, give uniqueness within $c'/\ln Q$: at $s=1+\varepsilon/\ln Q$ two zeros within $\varepsilon/(4\ln Q)$ give $(s-1)^{-1}-\sum(s-\beta_i)^{-1}+O(\ln Q)<0$.

For primitive $\chi$ with conductor $q\le Q$ and zero $\rho=\beta+it$, $\beta\ge\sigma\ge4/5$, $|t|\le V$, take $X=\lceil Q^2\rceil$, $Y=(Q(V+2))^{20}$, $a_n=\sum_{d\mid n,d\le X}\mu(d)$. Smoothed $\sum a_n\chi(n)n^{-\rho}e^{-n/Y}$ inverts $L(\rho+s)\sum_{d\le X}\mu(d)\chi(d)d^{-\rho-s}\Gamma(s)Y^s$. Shift to $\Re s=1/2-\beta$ with zero residue at 0. Periodic sum bound $O(q(1+|v|))$ at $1/2+iv$ yields $O(Q(V+2)\sqrt X Y^{1/2-\beta})=o(1)$. As $a_1=1,a_{2\dots X}=0$ and $n>Y^2$ negligible, dyadic blocks and partial summation give some prefix of $(J_0,2J_0]$ with $|\sum a_n\chi(n)n^{-\sigma-it}|\gg1/\ln Y$. Gauss sums, spacing $Q^{-2}$ and Parseval (integrate square and derivative in disjoint intervals of radius $\asymp(Q^2+J_0)^{-1}$) give square sum $O((Q^2+J_0)\sum|b_n|^2)$. Binary prefix decomposition and integrating squares and their absolute derivative over $[-V-1,V+1]$ cost $(V+2)(\ln Y)^{O(1)}$. Since $\sum_{n\le2J_0}|a_n|^2\le\sum d_4(n)\ll J_0(1+\ln J_0)^3$, detector count $\ll(V+2)(\ln Y)^{20}Y^{4(1-\sigma)}$, with prefix/derivative/block/threshold powers.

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
Then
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
These follow by the saddle derivative and the bounds for $\phi^{(j)}$; differentiating explicit $\kappa_1$ term gives a smaller contribution. For $Y'\le Y$ with $\ln Y'\asymp\ln Y$, this also bounds the ratio (F(Y';S')/F(Y;S)) by $(Y/Y')^{1-\alpha_Y}\exp(O(\ln(Y/Y')/(u\ln B)+u^{-2}))$. Use the $Y_i(x)$ and $\alpha_*=\alpha_{X_0}$, and consequence for p,p'∈J distinct:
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

Put $Q_{\max}=A^4B^3<B^{12}$, $T_*=2L^{800}$, $D_0=\exp(D^{3/4})$ and $\nu_0=14H/\ln B$. Catalog primitive conductors $D_0<d_0\le Q_{\max}$ with a zero of real part at least $1-\nu_0$ up to height $T_*$. Here $\ln Y\le241\ln B$, giving count $<L^{15000}$. Let $J_m$ be their divisors in $J^\circ$ above $D_0^{.1}$; $|J_m|<L^{15001}$. Call ℓ good if no catalogued conductor is divisible by it. Each contains $O(1)$ primes from ℓ band.

Sum squarefree products from $J\setminus S$ in a reduced class mod Q, weighted by $QW(m)=QS_0^{-1}e^{-\pi(m-Y)^2/S_0^2}$. For $Q\le Q_{\max}$, $w^{-2.8}\le R=Y/S_0\le L^{350}$, and no catalogue divisor of Q, it sums to
$$
 {Q\over\varphi(Q)} F(Y;S\cup(J\cap\mathrm{supp}Q))
 (1+O(R^{-2}+e^{-cD/H^2})).
\tag{A}
$$
For $|S|=O(L)$ and $|\ln(Y/X_0)|\le10\ln B$, cut logs at .29/.31 (error $O(Re^{-.15R^2})$). Convolve $[-.3,.3]$ with the unit-mass bump $e^{-(.01-v^2)^{-2}}$ on $|v|<.1$ rescaled to width .01; Cauchy at quarter boundary distance gives cutoff derivatives $C^k k^{3k/2}$. For $|t|\le1$, odd cancellation gives Mellin $Y^{\alpha-1+it}(1+O(R^{-2}))$. Log-Gaussian derivative L¹ bounds $C^k k!R^k$ come from radius $1/(4R)$. With cutoff, integration by parts at 0,2 gives L¹ $O(RY^{\alpha-1})$; order $\asymp(|t|/R)^{2/3}$ gives tail $O(Y^{\alpha-1}e^{-cR^{.6}})$ beyond $R^2$.

For nonprincipal nonexceptional primitive characters at $|t|\le R^2$, prime sums $\sum_{x<p\le B}\chi(p)p^{-\alpha-it}=O(L^{-4})$ uniformly for $x\ge P_\sharp$. For conductors at most $D_0$, the simultaneous strip to height $2D_0$ has width $\gg D^{-3/4}\gg4\nu_0=\nu$, and $P_0<D_0^{.01}$ since $\ln P_0=O(\sqrt D)$. For others use $\nu_0$. In both $\alpha\ge1-\nu/2$. The truncated Perron bound for the log-weighted sum on ((x,B]) is, with $H_P=L^{10}$,
$$
 \ll {\ln(d_0(|t|+H_P+4)/\nu)\over\nu}
 \left(x^{1-\alpha-\nu/2}\ln(H_P\ln B)+B^{1-\alpha}(\ln B)^2/H_P\right)+P_\sharp^{-.4}.
$$
Shift $-L'/L$ to $1-\nu/2$ at height $H_P$ about t. Borel–Carathéodory/Cauchy on disks of radii $3\nu/2,5\nu/4$ about $1+\nu/2+i\tau$ give log/$\nu$. Endpoints cancel the kernel pole; use half-integers. Prime powers cost $O(P_\sharp^{-.4})$, shift $L^{-5.2}$ or less, giving $O(L^{-4})$ after Abel. The pole/exception is outside for $|t|>L^{50}/\ln B$. Below use explicit formula at height $\asymp D_0$ off zeros, densities 1 or $-x^{\beta-1}$. Near zero the endpoint quotient is $O(x_2^{\Re\rho}\ln x_2)$. Other errors $x(e^{-\Omega(D^{1/4})}+D_0^{-1})\mathrm{poly}(\ln D_0,\ln x)=O(xL^{-190})$.

At $|t|\le L^{50}/\ln B$ the Euler deficit is $\gg u/\lambda_Y^2$ outside the principal window and throughout for the exception. On $\ln p/\ln B\in[1-1/\lambda_Y,1]$ the densities give sine-squared and cosine-squared half-phases, since $1+x^{\beta-1}\cos(t\ln x)\ge(1+\cos)/2$. Small phase keeps cosine positive; principal outside window here has $|t|\ln B\ge1$. Periods or distance to the nearest zero give $\gg\lambda_Y^{-3}$ before $e^{\lambda_Y-1}$. Mellin is $O(Y^{\alpha-1})$ there; above, cancellation deficit $\gg u$ absorbs $O(R)$.

Write $\mathcal P$ for allowed primes coprime to Q, in increasing order, and $w_\chi(m)=\chi(m)m^{-\alpha-it}$. A group is a squarefree product $a>Q$ with $a/p_{\max}(a)\le Q$, hence $a\le QB$. Two shortest successive groups are uniquely specified by groups $a,b$ with $\max a<\min b$ (prime indices). Remainder uses indices after $\max b$. Products without two crossings are $\le Q^2B^2<Ye^{-.31}$, so vanish in cutoff Mellin integral.

Sum the group pairs with $\max b\le j$ as $G_\chi(j)$. Each lies at its unique binary index-tree node separating $\max a$ from $\min b$. Thus $G_\chi(j)=\sum_I X_{\chi,I}Y_{\chi,I,j}$, with the j-cutoff only in Y. Per depth, absolute masses $x_{I,r}$ of a residue class sum to $\le V$ by disjoint index intervals and unique products, likewise for Y. Here
$$
 V=\sup_r\sum_{Q<a\le QB,\ a\equiv r\bmod Q}a^{-\alpha}\ll Q^{-\alpha}L^{O(1)}B^{1-\alpha}.
$$
This by bounding successive terms by $(kQ)^{-\alpha}$ for $1\le k\le B$. Orthogonality gives $\sum_{I,\chi}|X_{\chi,I}|^2\le\varphi(Q)\sum_{I,r}x_{I,r}^2\le\varphi(Q)^2 V^2$, likewise Y. Cauchy–Schwarz and $O(\ln B)$ depths bound $\sum_\chi|G_\chi(j)|\ll\varphi(Q)^2 Q^{-2\alpha}L^{O(1)}$ over j,t and exclusions.

Fix the allowed list of $J_1$ primes after exclusions, common to all characters. For nonprincipal nonexceptional $\chi$ the inducing character gives $O(1)$ upper-band suffix logs by uniform cancellation and omitted mass $O(LP_\sharp^{-\alpha})$. Lower mass $\ll H e^{.9\lambda_Y}=o(D)$. Thus $T_\chi(j)=\prod_{i>j}(1+w_\chi(p_i))$ has $|T_\chi(j)|\le K_0=\exp(C(1+H e^{.9\lambda_Y}))$ over $\chi,j,t,Q,S$. Its adjacent difference has modulus $\le K_0p_{j+1}^{-\alpha}$, independent of $\chi$. Over these $\chi$, Abel and triangle give
$$
\sum_\chi|\sum_j(G_\chi(j)-G_\chi(j-1))T_\chi(j)|
\le\sum_\chi|G_\chi(J_1)|+K_0\sum_{j<J_1}p_{j+1}^{-\alpha}\sum_\chi|G_\chi(j)|.
$$
The fixed-j bound is uniform under exclusions, so total $\le\varphi(Q)^2Q^{-2\alpha}e^{o(D)}$. Mellin and common $Q/\varphi(Q)$ leave relative loss $RQ^{2(1-\alpha)}e^{o(D)}/Z=e^{-\Omega(u)}$. Past $R^2$ absorb Q by the tail. Interpolation covers tested flags.

For reduced r mod Q, $Y>S_0>e^{.62} QB$, and $0<\alpha\le1$, the normalized Gaussian sum is at most a constant times
$$
 (YQB/S_0)^{1-\alpha}Y^{\alpha-1}Z_{J\setminus S'}(\alpha)+e^{-.15(Y/S_0)^2}.
\tag{B}
$$
In $[e^{-.31}Y,e^{.31}Y]$ take shortest ascending prefix reaching $e^{.31}YQ/S_0$ (overshoot $\le B$). Remainder m belongs to $[e^{-.62}S_0/(QB),S_0/Q]$. At fixed m the prefix is in one Q-class and Gaussian spacing $mQ/S_0\le1$, giving normalized mass $O(1/m)\ll(S_0/(QB))^{\alpha-1}m^{-\alpha}$. Sum Euler weights; exterior gives tail. Divide fixed squarefree supported gcd in nonunit classes (else zero); scaling Y,S_0,Q preserves $QB/S_0$ and the first bound, with smaller support.

### Uniform affine two-observation means

$K_k$ ($k=j,j-1,j-2$) has basis $L_o=y_0X-x_0Y$ times monomials and the interpolant $G_k(o)=N$: subtract $(g(o)/N)G_k$ and divide by primitive $L_o$. Lengths $O(m)$ follow from $N/y_0^{d-3}=O(m)$. Evaluation at primitive x is onto, kernel $L_x=bX-aY$ times forms, whose evaluation at $x'$ is $\Delta=ba'-ab'$ times all integers. The origin constraint preserves both images by adding $L_xL_{x'}H$ (one factor for singleton) with prescribed $H(o)\bmod N$, as $r_x,r_{x'}$ are units. A unimodular completion of x gives $x'\equiv v_xx\bmod|\Delta|$ with $v_x$ a unit, hence $g(x')\equiv v_x^jg(x)$. Raw steps $Cb,Cb'|\Delta|$ have kernels $L_xK_{j-1},L_xL_{x'}K_{j-2}$ of length $O(mA^2)$; compatible label kernels contain P times those bases for label product P. Each $K_k$ reduces onto the full coefficient space mod $p\nmid N$ (adjust by p times an interpolant). Observed labels test raw values; off-slope labels use unrestricted forms times observation vanishers. Jets/evaluations have usual interpolation ranks. After fixing $g(o)$ use $L_oH$, with origin values fixed.

For raw map M on free lattice $\Lambda$ write $K=\ker M\cap\Lambda$, $\Gamma=M\Lambda$. Orthogonal projection gives $\mathrm{covol}\Lambda=\mathrm{covol}(K)\mathrm{covol}(\Gamma)/\sqrt{\det(MM^\top)}$. Poisson on the translated kernel gives projected mass $\mathrm{covol}(\Gamma)g(y)/I_K$ where g is continuous projected density and $I_K$ the compatible label index on K. Scaled generators $O(PmA^2/U)$ give dual minimum $\gg L^6$; ball packing bounds dual counts to radius t by $(1+2t/L^6)^{O(d)}$, so relative error $e^{-\Omega(L^6)}$. Divide by label mass $1/I_0$ to get the labeled image covolume since $[\Gamma:\Gamma_R]=I_0/I_K$. Incompatible fibers vanish. For correlated laws transform by precision square root and transport M inversely. After the scalar/high prefix the kernel uses monomials times vanishers, with precision comparable to $(m/U)^2$, giving the same bound.

F centers differ from $cb^dP(a/b)$ by $O(Cmdb^d)$, relatively $e^{-\Omega(DH)}$ times poly(L), absorbed by the scalar log derivative. Evaluations in units $Cb^d$ are $(1,t,\dots,t^j)$, first two entries give separation and widths $CUb^d$ and conditional widths $CUb'^d|\Delta|/(bb')$ up to polynomials. R rows $(-1,t)$ give widths $bmL^{-200},b'mL^{-200}|\Delta|/(bb')$, steps $C,C|\Delta|$. R label s mod p mixes unit $y_0$ classes with $x_0=sy_0$, mass $(p-1)/p^2$. Steps scale by p; omit p in hit quotients, misses unit. Two hits force $p\mid\Delta$, a single hit excludes it. Other local factors are $1+O(p^{-\alpha_R})$. No R $\ell$ label.

Let $Q_i(x)$ multiply the prescribed root primes hitting x, plus fixed ℓ for F on an ℓ hit. With $F_i$ the scalar function for $J_i$, put
$$
 Z_F={Cb\over\varphi(Cb)}F_F(Y_F;\{\ell\}),\quad
 Z_R={C\over\varphi(C)}F_R(Y_R;\varnothing),\quad
 \Phi_i={F_i(Y_i/Q_i;J_i\cap\mathrm{supp}Q_i)\over F_i(Y_i;\varnothing)}.
$$
In $\Phi_R$ also multiply over prescribed missed primes p by $V_p=p(1-h_p)/(p-1)$, with $h_p=p^{-1}F_R(Y/p;S\cup\{p\})/F_R(Y;S)$ at the hit-divided center and hit omissions. Each $V_p=1+O(p^{-1+o(1)})$.

Let $E_i(x)$ test squarefree $J_i$-smoothness and $R_i$ fix labels. Call a point clean when $Cb$ times their primes has no flagged conductor divisor. Set $\epsilon=L^{-4.2}+L^{.01}\sum_{\rm shared\ hit}p^{-1}1_{p^2\mid\Delta}+L^{.005}(H/D)^2\sum_{\rm residual}p^{-1}$, residual support $p\mid\Delta$, $P_*<p\le L^{10}$ not forced shared hits or R labels; sums zero at a singleton. With $C_L=L^{3.65}$ and distinct points in pair terms,
$$
\begin{array}{ll}
\Pr(E_i(x)\mid R_i)\le C_LZ_i\Phi_i,&
\Pr(E_i(x)E_i(x')\mid R_i)\le C_L^2 Z_iZ_i'\Phi_i\Phi_i',\\
\Pr(E_i(x)\mid R_i)=(1\pm\epsilon)Z_i\Phi_i&\text{at a clean point},\\
\Pr(E_i(x)E_i(x')\mid R_i)=(1\pm\epsilon) Z_iZ_i'\Phi_i\Phi_i'\gamma&\text{at a clean pair}.
\end{array}\tag{C}
$$
Here
$$
 \gamma=\prod_{d_s<p\le P_*,\ p\mid\Delta,\ p\ne\ell}p/(p-1).
$$
Mertens bounds $\gamma\ll\ln P_*/\ln d_s=O(1)$.
Unlabelled steps are $(Cb,Cb'|\Delta|)$ in F, $(C,C|\Delta|)$ in R. Intersect labels (one slope per bulk p) before hits. For a bulk F label, a miss at both samples changes neither step, a single hit multiplies its step by p, and a shared hit adds p only to the first (the second already has p from $\Delta$). Other labels are kernel tests. R labels fix unit $y_0$ residues and thus both origin residues, multiplying both steps by p. Fixed $\ell$ leaves base steps. Divide hit values, steps and Gaussian scales by p, omitting p in the quotient.

Quotient mass, with Poisson $e^{-\Omega(L^6)}$ and box $e^{-\Omega(L^4)}$ errors, is
$$
 \sum_{y_1}^{\rm sm}q_1g_1(y_1)
  \sum_{y_2}^{\rm sm}q_2g_{2|1}(y_2;y_1),
$$
Use this order. Dividing a hit p scales q,Y,scale by $1/p$, preserving $qg(y)$. Residual nonunit classes require squarefree supported gcd, divided out and omitted. Labels affect progression/index only. Within $L^2$ first widths, second mean shifts by $\le L^2\sigma_{2,\rm marg}=O(L^{-120}Y_2)$. Clean ratios $L^{130}<Y/S_0<L^{320}$ survive division: first $O(L^{163})$ in F, $O(L^{200})$ in R, second at most $L^{80}$ larger. Log centers differ from $\ln X_i$ by $O(D+H)+3\ln B$. Augmented steps divide unflagged $Cbb'|\Delta|P_{\rm lab}\le Q_{\max}$ for label product $P_{\rm lab}$.

$P_0$, denominators, fixed ℓ misses and R label misses give units. At shared hits with $p^2\mid\Delta$, homogeneity of $x'\equiv vx\bmod p^2$, $v=b'/b$, makes the second quotient a unit multiple of the first modulo p. For $p\parallel\Delta$ a shared bulk F hit drops p from both steps; shared R or ℓ can retain p in the second. Write $x'=vx+pz$: $T(x')\equiv v^jT(x)+p\nabla T(vx)\cdot z\pmod{p^2}$. R coordinates or ℓ reduction fix the gradient. It annihilates x at the root and is nonzero, so its dot with independent z is nonzero. Exactly one first unit class fails. By (A) its fraction is $1/(p-1)$ up to negligible error, leaving $1-(p-1)^{-2}$ after the second totient. Retention at $p^2\mid\Delta$ costs $O(1/p)$ in $\epsilon$. Distinct ℓ hits drop their base factors; omit hit primes after division.

For $p\notin S_j$ put $h_j=p^{-1}F(Y_j/p;S_j\cup\{p\})/F(Y_j;S_j)$. Euler splitting on the same contour gives omitted ratio $1-h_j$ up to $e^{-\Omega(D)}$: shifting the hit integral to its saddle crosses horizontal segments at $|t|=1/\ln B$ with Euler deficit $\gg D$. For $p\le L^{10}$, saddle ratios give $h_j=p^{-1}(1+O(H/D))$. R misses give exactly $V_p$ up to multi-prime errors: unit progression factor $p/(p-1)$ and Euler omission $1-h_j$. Large primes contribute negligibly.

Residual $p\in J$ dividing $\Delta$ exclude R-prescribed/F-hit primes; $p>B$ totients cost $O(\ln|\Delta|/B)$. Partition by exact shared hit product r, divide both values and omit r. First step stays $q_1$ with weight $1/r$; second is $q_2/r$ with weight one. Width ratios persist and log shifts $\le(4+o(1))\ln B$. Use the mod $p^2$ unit tests above. At $p\parallel\Delta$ the second p drops; the one-prime factor is
$$
 \frac p{p-1}(1-h_1)(1-h_2)+ph_1h_2
 =1+\frac{p^2}{p-1}(h_1-1/p)(h_2-1/p).
$$

Retained p in a hit costs $O(p^{-2+o(1)})$. Terms with two prime costs (including omissions) total $O((\sum_{p>P_*,p\mid\Delta\text{ or labelled}}p^{-1+o(1)})^2)=o(L^{-4.2})$ by product saddle bounds and $O(D)$ primes. At $p\le L^{10}$ linear residual costs are $O((H/D)^2/p)$ by the atom; for larger p the absolute hit upper suffices. Prescribed R misses attach their $V_p$ even at $p\mid\Delta$ (mix unit origin-coordinate classes after imposing the root slope). Log derivatives handle center shifts; prescribed hits give $\Phi_i$ and positive fibers give (C).

Nonclean (B) survives gcd division. Width and step factors $\Delta/(bb')$ and $\Delta$, label product $\le B^2$, give $YQB/S_0\le L^{O(1)}CA^3B^3$ (R lacks b, $CA^2B^3$), hence $S_0/(QB)\to\infty$. Relative loss $(YQB/S_0)^{1-\alpha}\sqrt{\phi''}$ has H-exponent $(6+3.18)/3+.5+o(1)<3.65$ in F, $(4+3.18)/3+.5+o(1)<3$ in R by $a_H/\beta\to2$, $\ln C\le(.18\beta+o(1))DH$, $\lambda/H\to1/3$. Repeats use singleton; clean pairs exclude equal b, gaps $<L^{-80}$ and flagged combined divisors.

### Concentration after centering

Put $u=\max u_i$. F label ranks on primitive origins are uniform by Poisson; integrate (D) on the restricted subprobability. Clean R contributes $\rho_s$; exceptional and signed uppers stay positive.

Layout has $\asymp A/\ln A$ denominators and $\asymp Aw$ numerators. Given b, slopes fix a mod hQ for squarefree $h\le L^{10}$ supported on $d_s<p\le P_*,p\ne\ell$ and Q of $\le2$ J-primes. Class mean is full mean over hQ, error $O(\|f\|_{\rm sc}E_B/(hQ))$, $E_B=L^{-2}$, scaled norm bounds $|f|+(Aw/L)|\partial_a f|$. Block loss $O(LhQ/(Aw))=O(L^{-6.7})$ by progression reserve. Window geometry and $|\partial_{\ln Y}F|\ll F$ bound log, hit/miss ratio and product derivatives by their scales times $O(d/(Aw))$ within each type.

For roots outside $J_m$ use $z_p(a)=p^{\alpha_*/2}1_{a/b=r\bmod p}$ in coordinate $(i,p,r)$. Let L(a) be $\ln|a/b-\rho_{i,s}|+\ln(b/A)$ minus its mean $\overline L_{i,s}$ under $\pi$, at Chebyshev F roots and $\rho_{R,1}=\rho_0$. Put $r=(1,z,L)$, $W=\pi/(Z_1Z_2)$, $C_*=\sum W1_{E_1E_2}$, $H_*=\sum W1_{E_1E_2}rr^\top$ before deletions. Model $U_a$ uses outer product of $(1,m_p,L)$, diagonal $d_p$ on roots and the exact two-prime same-field ratio above. Distinct same-prime entries retain outer products. Put $U_*=\sum\pi U_a$.

Shift model numerators to common per-field $\alpha_*$, distance $O(1/(D\ln B))$ as log shifts are $O(\ln B)$. Horizontal joins $|t|=1/\ln B$ have stationary real weight change $e^{O(1/D)}$ and $e^{-\Omega(D)}$ cosine loss. Symmetric $O(L^2)$ Gauss nodes in short subintervals of length $\ll1/\ln B$ give absolute $e^{-\Omega(L^2)}$ error by Taylor on analytic disks bounded by $e^{O(L+D)}$. Each omitted prime contributes $p^{\alpha_*/2-s}/(1+p^{-s})$ at node s; $Y^{s-1}Z_J(s)/F(Y;\varnothing)$ depends only on a,s. Thus averaging a gives polynomially many label products (tensor nodes across fields, unary log or diagonal factors). Use this $U_*$ throughout. Entry error $O(L^{-10}M_{\alpha\beta})$ fits D's class bound and rank by weighted root/log sizes. Squaring preserves polynomial product length.

Except distinct same-p roots set
$$
 M_{\alpha\beta}=M_\alpha M_\beta,\quad
 M_0=1, M_{(i,p,r)}=p^{-\alpha_*/2}, M_{\rm \log}=1000H,
$$
with $M_{\alpha\alpha}=1$ for root diagonals. Exclude pairs of distinct root coordinates over one prime. Conditioning on prescribed roots,
$$
 \mathbb E[(H_*_{\alpha\beta}-C_* U_{*,\alpha\beta})^2\mid R_1,R_2]
 \le M_{\alpha\beta}^2 E,\qquad E=L^{-3.36}.
 \tag{D}
$$
At fixed ℓ roots no conditioning is needed; $C_*=1+o(1)$ with probability (1-o(1)).

Write $g=r_\alpha r_\beta-U_{*,\alpha\beta}$, $\Pi=\Phi_1\Phi_2$, $M=M_{\alpha\beta}$. Type partition by label hits ($Q'\le B^2$) has mass $O(1/Q')$ and $|g|\Pi\ll Q'M$ except unintended ℓ hits. Specified ℓ labels fix a simple slope. Unintended hits add $\le L^{.053}$ per point and relative volume $O(d/\ell+dQ'/(Aw))$, or $O(d/\ell+dhQ'/(Aw))$ within an h-class, omitting ℓ from $Q'$ there. This costs $o(E_B^2)$ off-diagonal even with $L^{13.3+.106}$, or $o(E_B)$ in a class. For repeats factor out the extra ℓ hit with relative $1+O(u^{-1})$ by curvature: $|g|\Pi_{\rm entry}\ll Q'M$ and $\Pi_{\rm entry}\gg1$, so $g^2\Pi$ is $O((Q'M)^2)$ times an extra factor with negligible mean increment.

Clean normalized pairs carry $\Pi_x\Pi_{x'}\gamma^2(1+O(\epsilon))$, and primitive multiplier $\rho_2$. Type mass $O(1/Q')$ cancels each $|g|\Pi\ll Q'M$. A prescribed shared hit fixes equal slopes mod p but $p^2\mid\Delta$ costs relative $O(1/p+Q'/(Aw))$. Residual p divides Δ with the same relative upper by CRT, since its label type does not force that congruence. Summing $p^{-2}$ and using progression reserve, clean relative weighted error is $O(L^{-4.2}+L^{.01}(P_*^{-2}+Q'/(Aw))+L^{.005}(H/D)^2(P_*^{-1}+H Q'/(Aw)))=o(E)$.

Nonclean cost is type mass times $O(L^{13.3}M^2)$. Repeats use one density per field, hit mass $1/Q'$, $\pi_{\max}\ll\ln A/(A^2w)$ and singleton $L^{.053}$, giving $O(M^2L^{1.08}B^2/(A^2Z_FZ_R))$. Flagged b costs extra $C_L^2$ but $e^{O(H)}$ denominators with $O(Aw/Q'+1)$ samples give relative $e^{-\Omega(DH)}$. Close slopes cost $O(L^{-80}/w+Q'/(Aw))$, equal b $e^{-\Omega(DH)}$. Otherwise $(d_0,P_{\rm lab})\le D_0^{.2}$, $P_0<D_0^{.01}$, so pair flags need $s=d_0/(d_0,P_0P_{\rm lab})>D_0^{.79}$ dividing Δ. With $s'=s/(s,Q')>D_0^{.59}$, CRT index $s'Q'$ gives $O(1+A^2/(s'Q'))$ primitive points (collinear if $\lambda_2>\sqrt2A$, else reduced basis). Relative $O((\ln A)/w(1/s'+Q'/A^2))$ per flag makes all exceptions $o(E/L^{13.3})$.

The clean main term is $\rho_2$ times the double sum of $\pi\pi' g g'\Pi\Pi'\gamma^2$. Extend over exceptional pairs using $\gamma=O(1)$ and their positive small volumes. Expand $\gamma^2=\sum_h\eta(h)1_{h\mid\Delta}$, squarefree h of $d_s<p\le P_*,p\ne\ell$, $\eta(p)=(2p-1)/(p-1)^2$. For $h>L^{10}$ use shortest divisor prefix $h_0\in(L^{10},L^{10}P_*]$; lattice count gives relative $O((\ln A)/w(1/h_0+B^2/A^2))$. Tail $o(E_B^2)$ since $\ln A/w<L^2$ and $\prod(1+\eta)=O(1)$.

For $h\le L^{10}$ in one slope class omit unintended ℓ hits at cost $o(ME_B/h)$. Product $r_\alpha r_\beta\Pi$ uses required hits, with prescribed ratios defining $U_a$ on those progressions. For $\Pi$ alone the R label partition has $(1-1/p)V_p+h_p=1$ per prime. Two-prime interactions are $O(P_*^{-2+o(1)})$: on a common contour Euler include/omit terms differ only by double corrections, each factor $O(p^{-1+o(1)})$. F misses do not change steps and its rare hits cost $O(P_*^{-1+o(1)})=o(E_B)$. The two class averages are $h^{-1}(U_{*,\alpha\beta}+O(ME_B))$ and $h^{-1}(1+O(E_B))$. Hence $|\sum_{a/b\equiv r\bmod h}\pi g\Pi|\ll ME_B/h$.

Sum squared class averages against $\eta(h)$ to get $O(M^2E_B^2)$, by at most h classes and $\sum_h\eta(h)/h=O(1)$. Dividing by $M^2$, clean errors, repeats, centered blocks/tail, primitive-origin and exceptions cost respectively $o(E),O(L^{-3.368}),O(E_B^2),o(E)$ uniformly before label probabilities, proving (D). Unlabelled, singleton mean $1+o(1)$ and pair variance $O(\sum_{p>d_s}p^{-2})+o(1)$ from nontrivial γ terms give normalizer concentration.

### Preserving rank while deleting bad relations

Let $\mu(F)=\sum_{(i,p,r)\in F}p^{-\alpha_*}$ and $w_i=(p^{-\alpha_*/2}\ln p)_{F_i\setminus J_m}$. CRT gives two-prime independence; multiple roots or shared roots constrain two jets or two fields. With probability $1-o(1)$, $\mu(F_i)\le3u$, $|w_i|^2=(1+o(1))\phi_i''(\alpha_{i,*})$, and total bad-root mass outside $J_m$ at most $P_*^{-.6}$. Per prime the mean count is $1+O(1/p)$ except ℓ. The rational root is unique when present, and $O(D/\theta)$ primes in $J^\circ$ divide $y_0$. Two-prime CRT gives variances $\ll(1+\ln^4 B)\sum_{p>P_*}p^{-2\alpha_*}\ll L^{4/3+o(1)}P_*^{-.9}$. Removing medium primes costs negligible weight.

Let $T=H_*-C_* U_*$. Sum squared entries over distinct-prime or log/constant coordinates ($F^2$), root diagonals weighted by $p^{-\alpha_*}$ ($D_A$), and ℓ-to-other-root squares ($F_\ell^2$). With $J_0=dH^2+u+d=L^{1/3+o(1)}$, multiply (D) by label probabilities $O(1/p)$ or $O(1/(pp'))$, ℓ fixed. The means are $O(EJ_0^2),O(EJ_0),O(\ell^{-\alpha_*}EJ_0^2)$. Set $e_F=L^{-2.678}$, $e_A=L^{-3.02}$, $\tau=L^{-.84}$. Markov bounds the sums by $e_F,e_A,\ell^{-\alpha_*}e_F$ with probability $1-o(1)$ since $3.36-2/3>2.678$, $3.36-1/3>3.02$. Bad diagonal mass is $\le e_A/\tau^2=L^{-1.34}$, and $dE/\tau^2=o(1)$ keeps all ℓ diagonals below τ.

For deleted roots D write $\Delta_p(D)=\sum W(a) z_p(a)^2$ over raw smooth columns meeting a deleted root, and $W_D=\sum W(a)$ over those columns. Delete all medium roots . Their expected $W_D$, $\sum_{p\notin J_m}p^{-\alpha_*}\Delta_p(D)$, and $\sum_{l\mid\ell}\Delta_l(D)$ are each $o(P_*^{-2})$. In fact use the one-point upper bound for an extra prescribed medium-prime hit, with probability (1/p) and the ratio $O(p^{1-\alpha_*})$, and sum $p^{-\alpha_*}L^{50}$ over $|J_m|$, using (C); $p>D_0^{.1}$ gives superpolynomial decay. Markov gives all three bounds $P_*^{-1}$.

Include every finite origin-slope root in the rows. A polynomial root at the rational slope is shared and bad, with conditional probability $O(1/p)$ since its residue value is free. Other same-prime distinct slopes cannot share a column. The bad-root removal thus suffices, without a slope-origin loss. With fixed scalar the origin-slope polynomial root is a known arithmetic test.

Restrict to these events and the box. Delete medium roots, bad roots and diagonals exceeding $\tau$. All ℓ roots are good. Initial nonmedium mass is at most $\mu_*/2$. Repeatedly delete any remaining root p with $\Delta_p(D)>\delta=L^{-1.337}$, using simultaneous stages. Nonmedium mass stays below $\mu_*=L^{-1.338}$ and ℓ roots survive. For distinct primes the union bound is
$$
 \Delta_p(D)\le \Delta_p(D_{\rm med})+
 \sum_{q\in D\setminus D_{\rm med},\,q\ne p}
 p^{\alpha_*/2}q^{-\alpha_*/2}H_*_{pq}.
$$
Here q≠p in it sums to a different rational prime. A root not bad never shares a hit in the prime with another root: distinct same-field residues are disjoint, and cross-field shared roots were classified as bad. The model term $U_{*,pq}\le 2p^{-\alpha_{i,*}/2}q^{-\alpha_{j,*}/2}$ follows from saddle ratios. The error for ℓ is at most $\ell^{\alpha_*/2}F_\ell\sqrt{\mu_*}\ll\delta$, together with the small medium loss and $O(\mu_*)$ model charge. For all newly deleted roots up to the next stage, apply the same union bound at each first crossing, with the current deletion set before that stage as the upper set. Multiply by $p^{-\alpha_*}$, sum, and use Cauchy–Schwarz for the T term. If their total mass is x, the inequality is
$\delta x/2\le P_*^{-1}+F\sqrt{x\mu_*}$
once the constant model term is absorbed, since $\mu_*\ll\delta$. The inequality $F\sqrt{x\mu_*}\le\delta x/4+F^2\mu_*/\delta$ gives $x\le 4P_*^{-1}/\delta+4F^2\mu_*/\delta^2<\mu_*/2$. Indeed $2.7104>1.337+1.338$ and $2.678>2(1.337)$. Iterate to closure.

Restrict to $F_*$ and the columns meeting no deleted root. The lost weight is $O(\mu_*)$ by the medium bound and $\sum_{q\in D\setminus D_{\rm med}}q^{-\alpha_*}H_*_{qq}$, using $D_A$ and the model diagonal. Columns hit $O(u/\theta)$ roots. Cauchy–Schwarz bounds the lost Gram norm by $O(dH^2\mu_*+u\delta/\theta)=o(D^{-2})$, by the squared log norms and $\Delta_p\le\delta$ ($1.337>4/3$). The retained Gram differs from $C_* U_*|_{F_*}$ by $o(D^{-2})$: the off-diagonal and diagonal errors contribute $F+\tau$, and the same-prime distinct-root entries vanish on these rows with model operator norm $O(dP_*^{-.5})$ by their diagonal blocks.

Restrict $w_i$ to F* and allow log coefficients. Its squared norm stays comparable to $\phi_i''(\alpha_{i,*})$ since only $\mu_*$ weight of nonmedium roots was removed. On $y_{F_i}\perp w_i$, the $U_*$ form is bounded below by
$$
 c\|y_F\|^2+{c\over u}\sum_a\pi(a)(y_0+\langle y_{\rm \log},L(a)\rangle)^2 .
$$
Write the model as the outer product plus diagonal $d_p-m_p^2=1+O(u^{-1})$ on roots, with same-field correction $-c c^\top$ up to $O(u^{-1})$ in operator norm, including its diagonal adjustments. Correlation coordinates are $c_p=w_{i,p}/\sqrt{\phi_i''(\alpha_{Y_i(a)})}(1+O(u^{-1}))$, so orthogonality makes its projection cost $O(u^{-2})\|y_{F_i}\|^2$. The outer product itself is $(g_a+z_a)^2$ where $g_a=y_0+\langle y_{\rm \log},L(a)\rangle$ and $z_a=\langle (m_p),y_F\rangle$ satisfies $z_a^2\ll u\|y_F\|^2$. Use $(g+z)^2\ge g^2/2-z^2$ with a small coefficient over u to absorb the negative term. Subtract the mean log vectors of the two intervals per root. Common $\ln(b/A)$ cancels, and the matrix has diagonal magnitudes $>1/2$ and off-diagonal entries $O(w/|\rho_i-\rho_j|)$. Ordered combined cosine angles have spacing $\gg1/d$, and $|\cos\theta-\cos\theta'|\gg|\theta-\theta'|^2$, so row and column sums are $O(wd^2\sum_{j\ge1}j^{-2})=o(1)$. Equal masses and Jensen give $\sum_a\pi(a)g_a^2\gg\|y_{\log}\|^2/d$. Centering also bounds $y_0^2$, hence gap $\gg1/(ud)\gg D^{-2}$.

For retained columns
$\sum_{p\in F_i}p^{-\alpha_*/2}\ln p\,z_p(a)=C_i^{\log}+\sum_s[\ln|a/b-\theta_{i,s}|+\ln(b/A)-\overline L_{i,s}]$
Holds by squarefreeness with $C_F^{\log}=\ln X_F+\sum_s\overline L_{F,s}$ and $C_R^{\log}=\ln(y_0A)+\overline L_R$, using $\theta_{R,1}=x_0/y_0$. Add $t_iw_i$ to each root block to make it orthogonal to $w_i$. Subtract $t_i$ from its log coefficients and $\sum_i t_iC_i^{\log}$ from constant. The form is unchanged. Original field-log coefficients sum to zero and the rational-log coefficient is zero, so the transformed sums recover both $t_i$. On this subspace the outer product, diagonal and saddle estimates give norm $O(dH^2+u)$, also for the close retained Gram. True log differences are $O(w^6/d)$ per coordinate by root displacement and distances $\gg w$. Cauchy–Schwarz gives Gram change $O(Hw^6)=o(D^{-2})$. The gap and injectivity give row span.

### Finite penalty

Before truncation use fixed Chebyshev logs; zero fails smoothness. Term count and inverse densities give penalty $e^{O(T)}$. Replace roots only in the box.

With $S=J_m$, use nonnegative penalties
$$
4(C_*-1)^2+
\sum_{i=F,R}\left[(\mu(F_i^+)/u_i-1)^2+
16(\|w_i^+\|^2/\phi_i''-1)^2\right]
+P_*^{.6}\mu(\mathrm{bad})
$$
plus $\widetilde F^2/e_F,D_A/e_A,\ell^{\alpha_{F,*}}F_\ell^2/e_F$ and ℓ diagonal squared sum over $\tau^2$. Use $u_i=\ln X_i/\ln B$ and field saddle weights, with $F_i^+$ actual roots. Bound repeated/shared bad roots by pure two-jet or shared-root tests. Also charge $P_*$ times medium column weight per $J_m$ hit (either norm), multiplied by $1+2u/\theta+\ell^{\alpha_{F,*}}1_{\ell\mid f[x]}$, $u=\max u_i$. At most $(1+o(1))u/\theta$ hits per norm, so this covers all three medium losses. Mean $o(1)$ by (D), CRT and medium loss. Rational label existence is known for the origin, exceptions dividing $y_0$ negligible in its weighted norm. F ℓ roots are simple; R has none. Penalty below one gives every retained-rank bound.

In $\widetilde F^2$ weight distinct-prime squares by $(2/M)\sum_j1_{p\not\equiv p'\bmod e_j}$, $M=2\lceil\log_2 B\rceil$ distinct primes $e_j<L^2$ (sieve). A nonzero difference $\le B$ has at most $M/2$ prime factors, so weights lie in [1,2] and vanish on equality. Other entries are unchanged. Thus mean and signed widths grow at most twice, and original thresholds follow. Each residue inequality is the sum of unary indicator products over distinct residues, giving polynomial-length product filters.

### Choosing the origin

Flag primitive conductors in $(D_0,Q_{\max}]$ testing $x=P_\sharp$ and primes above it at dyadic mesh points $|t|\le L^{700}$, $1-H/\ln B\le\alpha\le1$. Derivatives $\le L(\ln B)^2$, threshold $L^{-3}$ and error $L^{-5}$ give uniform $O(L^{-3})$ cancellation when unflagged. Perron puts flags in the catalogue; ℓ adds $e^{-\Omega(DH)}$. Enumerate unit characters and prime reduction kernels in $S^{O(1)}$. Remove flagged divisors in $J^\circ$ above $D_0^{.1}$; use ℓ prime to flags.

Given R labels mod $Q_R\le CB^2$, pure primitive mass $1-o(1)$ by summing $(1/p+Q_R/U_0)^2$ to $O(m)$, $U_0=mL^{-200}$. Common smooth primes in $J_R$ outside $Q_R$ cost $p^{-2}$; divide coordinates/centers/widths by p, scale labels by $p^{-1}$ and omit p. For $p\le L^{10}$ let $G_p=F_R(X_R/p;\{p\})/F_R(X_R;\varnothing)$. On common contour absolute normalized t-moments are $O((\sqrt D\ln B)^{-j})$; two log-Y derivatives give complex t-variance $O(1/(D\ln^2 B))$. Horizontal joins and derivatives are exponentially small. Omitting p perturbs the first log derivative by $O(p^{-\alpha}\ln p/(D\ln^2 B))$: its Euler inverse differs from its t=0 constant by $O(p^{-\alpha}\ln p|t|)$, so use covariance. Shift by $\ln p=O(H)$ and varying center by $O(\ln B)$ (including prescribed hits) gives ratio error $O(H/(D\ln B))$ from $G_p$; further omissions cost $O(P_*^{-1+o(1)})$. Determinant totient changes $O(1/p)$ and miss ratios $1+O(P_*^{-1+o(1)})$ fit. For s norms remove $p^{-2}G_p^s$; forbidden p/intersections cost $O(P_*^{-2+o(1)})$, large p tail by saddle upper. Thus $\rho_s=1-\sum_{p\in J_R,p\le L^{10}}p^{-2}G_p^s$ with residual $O(P_*^{-1}L^{-2/3+o(1)}+P_*^{-2+o(1)})=o(E)$. Positive uppers use full mass.

At fixed origin/R expand penalty $\sum_t a_tP_t$ with $s\le2$ distinct F points, labels and centered products intact. Multiply CRT probabilities by (C) intervals: $1\pm\epsilon$ clean relative, $[0,C_L^s\prod Z_F\Phi_F]$ exceptional, pure CRT when $s=0$. For resulting $[l_t,u_t]$, round $U=\sum_t\max(a_tl_t,a_tu_t)$ out at $L^3$ bits. Then $0\le U-\mathbb E_F[\text{penalty}]\le\sum_t|a_t|(u_t-l_t)+e^{-\Omega(L^2)}$ by $S^{O(1)}$ terms and $e^{O(T)}$ weights.

On primitive origins integrate F widths against normalized R indicators. Distinct pairs carry $\pi_x\pi_{x'}|g_xg_{x'}|\Pi_x\Pi_{x'}$ times $O(\epsilon\gamma^2)$ clean or $O(L^{13.3})$ exceptional. Type mass $O(1/Q')$ cancels each $|g|\Pi\ll Q'M_{\alpha\beta}$, so positive volumes cost $o(EM_{\alpha\beta}^2)$ including unintended ℓ weight $L^{.106}$. Repeats yield $\pi_x^2g_x^2\Pi_x/(Z_FZ_R)$, with $C_L^2$ only at flagged b, costing $O(L^{-3.368}M_{\alpha\beta}^2)$. Tails absorb $e^{O(T)}$. For $C_*$ use g=1 and no labels; pure CRT and medium bounds persist. Width after label probabilities and scale sums is $O(E)(1+J_0^2/e_F+J_0/e_A+d/\tau^2)+o(1)=o(1)$, ℓ weight canceled by its label mass. Thus $\int U=o(1)$.

Before minimizing add $S^{.615}\sum_h Q_h/(A^2h)+S^{.307}N_R/A^2$, $N_R$ the R-smooth singleton count, Q_h counts distinct ordered R-smooth pairs in dyadic $h\le|\Delta|<2h$.  $O(A^2h)$ lie in a band: each determinant fixes a mod b for distinct denominators; equal b counts differences. Unlabelled (C) bounds one/two-point R mass by $L^{O(1)}$ times its density product. Uniform $\ln Y_R=\mu T+O(DH)$ implies $-\ln Z_R/(DH)\to k/(3a_*)>.308$. Its mean is $o(1)$ also on primitive origins. Trial-divide R values and count/store pairs in $(A^4+A^2B)L^{O(1)}$ per origin. Minimize augmented U with outward rounding; $Q_h\le S^{-.615}A^2h$ and $N_R\le S^{-.307}A^2$, so prefix pairs iterate this list.

Freeze R. Scalar $v=g(o)/N$ has width $U\|(y_0^j,\ldots,x_0^j)\|/N=m^2S^{O(1)}$ by Poisson on $L_o$ fibers. Interpolate $g_v(o)=vN$ of size $O(m+|vN|/y_0^j)=mS^{O(1)}$. Write $g=g_v+L_oH$. Two coefficient shifts give $L_o$ singular values in $[y_0-x_0,y_0+x_0]$. H precision scale $(m/U)^2$ is v-independent, means by linear solve; fix coordinates by principal submatrices. Truncate at $L^2$ widths with $e^{-\Omega(L^4)}$ tail. Each orthogonal mean increment is $\le L^2U$, total norm $O(dL^2U)$. Enumerate last three coefficients.

After scalar and i high choices, H has degree $d-2-i$ padded by $Y^i$, with raw step $R_x=Cb^{i+1}|r_x|$.

At prefix $\xi$ distribute penalty squares and observation sums. Term t carries $c_t$ including frozen R, up to two F observations and label equations. Merge repeated points/tests. Count/curvature squares use label pairs, centered squares point pairs per entry, medium one point with hits, bad roots pure jets/shared tests. Smooth terms use $\le2$ extra primes; pure terms $\le2$ equations per prime.

For s norms use $h=|\Delta|$ if $s=2$, else 1. Signed image has h Cartesian marks $a_{j\ell}+q_j\mathbb Z$, $q_j=R_jh$, cell volume $V=\prod_jq_j/h$. Lift raw y to $H_y$. At p let $A_{t,p}$ map the reduction of the integral observation kernel to the label values/jets, and $b_{t,p}$ be their target minus the prefix-plus-lift values. Poisson gives term
$$
 c_t V\sum_{\ell<h}\sum_{y_j>0,\ y_j\equiv a_{j\ell}\pmod{q_j},\ y_j\text{ supported}}
 g_\xi(y)\prod_p1_{b_{t,p}\in\mathrm{im}A_{t,p}}p^{-\mathrm{rank} A_{t,p}} .
$$
Here $g_\xi$ is projected Gaussian density ($Vg_\xi=1$ for empty y). Translation makes factors lift-independent, CRT multiplies them. At ℓ use fixed reduction. At other primes observed or origin values test raw divisibility or the fixed origin respectively (rank zero). Other values have rank one by monomial multiples of observation vanishers. Coincident slopes use the same condition in the affine image, hence mask both endpoints with no extra probability. Pure jet/value tests use the small rank and compatibility matrix directly. Denominators are units, misses subtract hits. Sum exact slope multiplicities grouped by these cases in $B^2L^{O(1)}$ groups.

Fourier mode coefficients include $V$, current Gaussian and phases; moment keys index point, residue, mode and required hits. Multiply endpoint moments and sum with $c_t$ and residual rank factors.

Free rows $Cb^d(t-t_*)y_0(1,t,\dots,t^{d-2-i})$ have coefficient widths $\asymp U/m$. Normalize by signed means. Near slopes have equal sign, normalized row difference $O(L^{O(1)}|t-t'|)$ by differentiating the fixed Chebyshev-box means away from roots, and norms $\gg L^{-O(1)}$. The wedge using first two coordinates is $\gg |t-t'|/L^{O(1)}$. Fit first row to one and correct the residual in the transverse direction: their shared separation factor cancels. Thus normalized inverse width G has $\|G(1,1)\|\le L^{O(1)}$; far slopes use $\|G\|\le L^{O(1)}A^2/|\Delta|$. Also $\|G^{-1}\|\le1$.

In $z_j=\ln(y_j/\bar Y_j)$ set $W=g(\bar Ye^z)\prod(\bar Y_je^{z_j})^\alpha$. Use imaginary increments $\theta(1,1)+\eta(0,1)$ with widths $\tau=L^{-C_1}$ and $\tau|\Delta|/A^2$. For common angle θ, $G\Im e^z=\tan\theta[G(\Re e^z-1)+G(1,1)]$. Differential shift adds $O(L^{-1}(1+\|G(\Re e^z-1)\|))$. Gaussian decay absorbs tilt; width bounds give $\prod\bar Y_j^\alpha/\sqrt{\det\Sigma}\le S^{O(1)}$. Periodize each coordinate at $P=4L^2$, shear $(u,v')=(z_1,z_2-z_1)$ and shift separately to get decay $\exp(-2\pi\tau(|k_u|+|\Delta||k_v|/A^2)/P)$. Padded rectangular FFT uses $O(A^2/|\Delta|)L^{O(1)}$ terms of $e^{-\Omega(L^2)}$ alias/tail error. Original indices $(k_u-k_v,k_v)$; singleton wide axis only. Wrong signs have Gaussian tail.

Per mark DP sums $y^{-\alpha+2\pi ik/P}$ by inclusion (scatter to residue times p) or skip. Phase-shift by $\bar Y_j$ and take Cartesian products modewise. Mass for $y>e^{L^2}$ is $\le e^{-L^2/\ln B}Z_J(\alpha-1/\ln B)=e^{-\Omega(L^2/\ln B)}$, times $e^{O(D)}$ for another tilt. Box removal gives $e^{-\Omega(L^4)}$ and Fourier error $e^{-\Omega(L^2)}$. Round to $L^3$ bits, reduce phases, clip exponents below $-L^3$; DP amplifies by $e^{O(D)}$ over $e^{O(T)}$ updates. Raw scans omit only Gaussian tails above $4X_F$. All errors absorb $S^{O(1)}$ terms/marks of weight $e^{O(T)}$ as $L^2/\ln B\gg T$, uniformly at each option/prefix, yielding additive $e^{-\Omega(DH)}$.

At v selection compute static scalar tables mod $q_j=R_j|\Delta|$ in $mS^{O(1)}$. Raw bases $a_j\bmod R_j$ are periodic in v with period $\mathrm{lcm}(|r_x|,|r_{x'}|)\le m^2A^2L^{O(1)}$, since $g_v-vG_j$ is divisible by $L_o$. Per reachable base pair/mode precompute the cyclic correlation
$$
 C(s)=\sum_{l\bmod|\Delta|} M_1(a_1+R_1l)M_2(a_2+R_2(\lambda l+s))
$$
by chirp in $h\,L^{O(1)}$, $h=|\Delta|$. The homogeneous multiplier $\lambda$ is a unit; raw offsets $a_j+R_j n_j$ give shift $n_2-\lambda n_1$. Join records on base, shift and mode, with v's phases/weights. Singletons query moments.

Expand each squared centered term using the label products of $U_*$ and its square. Observed root features also factor by label. At fixed observations, normalization/logs and R smoothness are independent of labels; R root tests are known. At distinct primes CRT weights multiply. Group each prime's slope by endpoints where it requires an actual F hit, or by its constant off-slope rank weight. Outside ℓ and the divisors of $r_xr_{x'}\Delta$ (only $L^{O(1)}$ primes), at most one endpoint is hit and origin tests have neither. Enumerate exceptions. Same-prime terms use unary sums.

Fix a pair, a mode tuple and one product summand from the centered expansion and residue filters. Label a gives prime $p_a$, grouped slope case (with multiplicity) and hit set $I_a\subset\{1,2\}$. Its unary weight $\omega_a$ includes the model/feature, filter and CRT factors; remaining norm dependence is $\prod_{j\in I_a}1_{p_a\mid y_j}$. Enumerate labels with two endpoint hits separately (exceptional $p\mid\ell r_xr_{x'}\Delta$, polynomially many cases), pulling their masks outside remaining unary sums. If an exceptional label tests the prefix, pull that test out too. Allocate remaining labels to slots $j=0,1,2$ (none,left,right), with tuple list $L_j$. Define
$$
 A_0(v)=\sum_{a\in L_0}\prod_{r\in a}\omega_r(v),\qquad
 A_j(u)=\sum_{a\in L_j}\prod_{r\in a}\omega_r
 \sum_{y\equiv u\pmod{q_j},\ y\text{ supported}} y^{-\alpha+it_j}
 \prod_{r\in a}1_{p_r\mid y}\quad(j=1,2).
$$
Insert fixed exceptional endpoint masks in inner sums. Empty tuples have weight 1. By CRT and disjoint prime filters, the compatible sum on each mark is $A_0(v)A_1(u_1)A_2(u_2)$ by distribution. Precompute one correlation per allocation/product. At v multiply by $A_0(v)$, Gaussian phase and cell weight. Unary root-log, diagonal and fixed ℓ partner use the same formula. Initial moment enumeration for these A_j costs $mS^{O(1)}$ including pairs of labels, independent of base count; the filtered products/allocations/exceptions have polynomial count per base/mode.

Generic origin weights in $L_0$ use supported divisors of $f^0(o)+Cy_0vN$. Batch gcd/routing costs $(m^2S^{4.65}+B)L^{O(1)}$; each nonzero value has $O(L)$ hits. Each no-hit slot sums constants plus its list tests (misses by subtraction); multiply the unary sums since residue filters are disjoint. One possible zero v uses direct $S^{O(1)}$ work. Regroup after projection; keep centered origin widths.

High stages share $q=R_x|\Delta|$, singleton $|\Delta|=1$. Observed hits mask actual $p\mid y$ without extra $1/p$; off-slope constraints use their rank weights. A new coefficient shifts by $Cb^i r_x a^{d-1-i}v$, divisible by $R_x/b$; marks shift by $R_x$. In DP put $w_p=p^{-\alpha+it}$ and let $S_p$ multiply residues by p. Unit hit filters $w_pS_p(I+w_pS_p)^{-1}$ use $L^4$ geometric lookups, at most two filters; nonunit hits mask residues. Factor q and construct CRT keys by trial factoring $p-1$ and generator tests modulo prime powers (use $-1,5$ at 2) in $qL^{O(1)}$. Scatter $\sum_{p\nmid q}\sum_{j\le L^4}(-1)^{j-1}w_p^j[p^j]/j$ in the unit algebra; FFT, exponentiate, invert. Chirp $2ij=i^2+j^2-(i-j)^2$ gives sorted padded axis FFTs. Add $O(\ln q)$ nonunit factors by DP. Since $|w_p|<1/2$, tails are $e^{-\Omega(L^4)}$; amplification $e^{O(L+D)}$ permits $L^3$ bits. Per-mode cost $(q+B)L^{O(1)}$. Alternatively use raw progression $y=a_0+Qn$, $Q=R_x/b$, $0\le a_0<Q$, shared by partners/options; handle each sign. In band h let $P_x$ count R-smooth partners of x. Both sides share $O(A^2/h)L^{O(1)}$ by the shear. Use common tilt $\alpha_{X_F}$ (same width/tail bounds). At fixed x, mode k and a required set of at most two primes, form a polynomial in z coefficient n $y^{-\alpha+it_k}$ for supported y with all hits, else zero. Scan $y\le4X_F$ per x with batch gcd/routing into the $B^2L^{O(1)}$ arrays. For partner $h'=|\Delta|$, moments mod $q=Qbh'$ are reductions mod $z^{bh'}-1$: index coefficients by n modulo $bh'$ then restore $a_0$.

Set $l=\lceil L\rceil$. Scale rounded real/imag by $2^{l^2}$; use monic remainder trees over $\mathbb Z/2^{l^3}$. Wrapped binomial remainders recover signed sums of size $<2^{l^3-1}$. Rounding $2^{-L^2}$ per bounded entry is absorbed by the uniform prefix error. Fast polynomial products use Kronecker packing with $O(L^3+\ln(\deg+2))$ bits per coefficient and FFT integer convolution (sorted butterflies and rounding); monic division uses reversed-series Newton inversion. Tree arithmetic per depth costs $(1+X_F/Q+\sum_{h'}bh')L^{O(1)}$, since lower degrees are summed across nodes. Compare the scan per x/band/mode at leading $B^2X_F/Q$ with $P_xQbh$ for full q tables. Additive array sizes, primes and queries cost $S^{O(1)}$ (including $\sum_{h'}bh'$). Balance gives $\le B\sqrt{P_x X_F b h}$. Join option/mark queries in $S^{O(1)}$. Each minimum loses at most tail factor $(1-e^{-\Omega(L^4)})^{-1}$ and twice error, total $o(1)$. Penalty below one yields a checked order. Merge-sort binary records with poly-bit arithmetic. Two nearest-first stacks per tape simulate at constant overhead; read LSB-first, push MSB-first, clear before haltList.

Residual K-partial over $H/D$ tends to $1-\sum U_i^0/(3b_*)=-1$, q-partial over H to $3a_*$. Thus $k|q_{9.88}-q_0|<3.0628/D$ as $k/(3a_*)<.31$. Eventually $\mu<.71815,a_H<1.54721,\beta<.77361$. With $m^{d-2}/N=1+o(1)$ there are $\le m^2S^{4.65}$ scalar choices and $<S^{.121}$ band primes. Retained pair stages save $S^{.615}$. Static correlations cost $m^2A^8B_sS^{-.615}L^{O(1)}$ and per-v pairs $A^4B^2S^{-.615}L^{O(1)}$. In band h, Cauchy gives $\sum_x\sqrt{P_x}\le\sqrt{N_R Q_h}\le A^2\sqrt h S^{-.461}$. Multiply per-mode balance and $A^2/h$ modes to give $B\sqrt{X_F}A^{4.5}B_s S^{-.461}L^{O(1)}$ across high bands. Singletons use one partner and one mark, pure labels have no table. DH excesses above $2\mu T$ are $8a_H+.121-.615-2\epsilon\mu^2$, $4.65+4a_H+2\beta+.121-.615-2\epsilon\mu^2$, and $4.5a_H+\beta+.121-.461+((4+\epsilon)a_H-\epsilon\mu^2+2.155\beta)/2$. At worst $\epsilon=-.3,-.3,1.7$ up to o(1), all fit 12.21 DH. Origin caches require $A^2B^3L^{O(1)}$ per origin and evaluation $A^4B^4L^{O(1)}<S^{10}$. Splitting costs $e^{(1.415+o(1))T}$. At fixed u, $\partial_H(\sigma_H(Du)/D)=(D'/D)J/D-(\partial_HJ)/D=O(1)$ since $J=O(D)$ and $\theta=3.52/D$. Hence $q_0'=O(1/H)$ and $q_0 T$ eventually increases. Monotonicity, $\ln N\le L_n$ and recursion fit $15.28DH$.

## Bounded-order split

Given even $M_*$ and $(p-1)/\gcd(p-1,M_*)\le I$, test $\gcd(z,N)$; for units put $w=z^{M_*}$, $b=\lceil\sqrt I\rceil$. Evaluate $\prod_{0\le i<b}(X-w^i)$ at $w^{jb}$, $1\le j\le b$, mod N by the tree below. The order bound gives a block gcd $>1$. Scan its differences, splitting or finding $M_z=M_*k_z$ killing z, $k_z=jb-i$. For $M_z=2^tv_z$ odd part $v_z$, gcd tests of $z^{2^jv_z}-1$ split or give common two-orders across primes (odd prime-power kernels). If the $v_2(p-1)$ differ, take q=p maximal, $\chi=(\cdot/q)$. Common two-orders miss the max, so $\chi=+1$ on tested units. Otherwise choose q the product of two distinct factors and $\chi$ the product of agreeing Legendre signs. These q are analytical; loop through dyadic scales up to $\ln N$. Radical evaluations reduce to each q constituent, with CRT for character sums.

Multiply degree-s polynomials by integer lift and radix-two FFTs of length $O(s)$. Approximate twiddles by rational series; route $O(s)$ butterflies per level by sorting. Errors grow by fixed powers of sN. Since $s=O(\sqrt I)$, poly(n) precision permits exact rounding. Reversed monic division uses Newton inversion. Product/remainder tree levels have degree sum $O(\sqrt I)$, costing $\sqrt I\mathrm{poly}(n)$ tape steps.

For dyadic $L\le\ln q<2L$ put $K=\lfloor\sqrt L\rfloor$, $u=\lfloor\sqrt L/(100\log_2 L)\rfloor$, $X=q^{1/3}$, $Y=\lfloor X^{1/u}\rfloor$. Use $Y_*=2^{\lceil2000\sqrt L\log_2 L\rceil}\ge Y$ for tests. For $q_i=-1$ and the first K primes, their absolute product P has $\ln P=(1/2+o(1))\sqrt L\ln L$. Trial-divide first through $2^{\lceil10000\sqrt{n+2}\log_2(n+2)\rceil}$ capped at $N-1$, making short test norms coprime to N.

Let v be the odd part of $M_*\prod_i k_{q_i}$ and $\zeta=q_*^v$ have maximal two-order $2^r$. Lift $q_i^v=\zeta^{m_i}$ bitwise, testing signs at each isolating power for mixed signs and a split. For $i\ne *$, $\delta_i=m_i\bmod2$, $d_i=q_iq_*^{\delta_i}$ has root $d_i^{(v+1)/2}\zeta^{-(m_i+\delta_i)/2}$ mod N. Independent squareclasses give compatible radicals (remove repeated primes) for quadratic $F_b$ and biquadratic $E_{b,c}$. Conjugate sums put 2 or 4 times their integers in the radical span; invert these denominators. Discriminant bounds are $4P,256P^3$.

Enumerate closed ideal Hermite bases of determinant $\le Z$, the rounded $\sqrt{4P}Y_*$ or $(256P^3)^4$ in degrees 2,4. Use characteristic polynomials and Hermite reduction on the 256 quarter-radical residue classes for integral bases. Imaginary norm ellipses enumerate generators and units in $\mathrm{poly}(Z,D)$.

For real D remove content. Closure gives $I(a,b)=a\mathbb Z+(b+\sqrt D)\mathbb Z/2$. Multiply by $\rho=(\sqrt D-b)/(2a)$ to obtain $I(a',-b)$, $a'=|D-b^2|/(4a)$. Center b mod $2a$ for $a>\sqrt D$ to shrink fourfold. Otherwise normalize $\sqrt D-2a<b<\sqrt D$. If $2a>\sqrt D+b$, then $|b|<\sqrt D$ and $2a'<\sqrt D-|b|$, so the next step yields $0<\sqrt D-b'<2a'<\sqrt D+b'$. Work is $O(1+\ln Z)$ steps.

Among reduced pairs use the same map with $b'\equiv-b\bmod2a'$ below $\sqrt D$. Since $\sqrt D-b<2a'<\sqrt D+b$, we have $a'<\sqrt D$ and $b'=-b+2ja'$ with $j\ge1$, hence $2a'\le b'+b< b'+\sqrt D$. Invert with b in $(\sqrt D-2a',\sqrt D)$ of class $-b'$, recovering a. This permutes at most D pairs. Invert the cycle multiplier from reduced $O_F$ to obtain $\varepsilon>1$ in embedding 1.

Scale generator $\gamma$ by the unit to first embedding in $(0,1)$. A backward multiplier $\rho_-\in(0,1)$ cannot bring it above 1: otherwise $|\sigma_2\gamma|<(\sqrt D+b_-)/2$ by norm a and $\sigma_1\gamma>\rho_-$. Write its predecessor $a_-s+t(b_-+\sqrt D)/2$, so $\gamma=at+s(\sqrt D-b_-)/2$. The embedding inequalities give $|s|<2$. The case $s=0$ is integral in embedding 1, and $s=1,-1$ force $t\le0,t\ge1$ respectively, violating the second bound. The multiplier gap thus forces a visit to 1, certifying generation and units modulo sign. Undo multipliers/content. Their $\le D+O(1+\ln Z)$ products use polynomial bits.

For biquadratic J compute $(J\tau_i(J))\cap O_{F_i}$ for the fixing involutions. If $J=(\beta)$ contraction gives $(N_{E/F_i}\beta)$ of norm $a=NJ$. Require the norm matches and recover quadratic generators $\gamma_i$. A real subfield unit norms to its square there and $\pm1$ elsewhere. Multiplying by them makes real norms $\pm\gamma_i,\pm\gamma_i\varepsilon_i$ simultaneously. For each imaginary field enumerate $\gamma_i$ times its finite units. For norm choices $\delta_i$, root $\pm\delta_1\delta_2\delta_3/a$ since $\prod_iN_{E/F_i}\beta=\beta^2 N_{E/\mathbb Q}\beta$. For $J=O_E$ this lists unit cosets.

To root $u+v\sqrt d$, if $v=0$ root u or $u/d$. Else root $u^2-dv^2$ below, per root s take $x^2=(u+s)/2$, $y=v/(2x)$, and verify. Verify roots and generated ideals. Test order/gcd on integers through $Y_*$, generators found, quadratic units and biquadratic unit coset reps. Other work is polynomial in cutoffs, discriminants and $\ln N$.

In K choose inverse-class representative b of norm $\le\sqrt{D_K}$ by Minkowski. Define the sign of q-coprime a by the tested generator of ab; unit tests make it well-defined. Multiplicativity reduces to the principal ratio $b_1b_2/b_{12}$, integral after multiplying by $N b_{12}$ with norm $\le D_K^{([K:\mathbb Q]+1)/2}$. For $F\subset E$ clear $b_F O_E/b_E$ by $N b_E$ at norm cost $\le D_F D_E^{3/2}$. These and the rational factors fit cutoffs since $\ln Y>12\ln P$ eventually. $\ln Z_E\le(6+o(1))\sqrt{n\ln2}\ln n$ places $Z_E$ below remaining prime factors. Compatible radicals give compatible evaluations; sign zero at excluded primes.

For $r\nmid Pq$, radical signs g give split labels $g^\perp$. If $\chi(r)=1$ the split signs agree and are $(-1)^{b\cdot w}$ there: split ideals extend to pairs with one common ideal in the compositum, and three signs multiply to $\chi(r)$. For norm $r^j$ the Walsh coefficients are nonnegative: with $\chi(r)=1$ put $(j+1)/2$ at w and w+g for odd j, or $(j+2)/2,j/2$ at 0,g for even j. With $\chi(r)=-1$ use zero for odd j and the value at 0 or g giving inert sign $(-1)^{j/2}$ for even j. Tests ensure zero coefficient at least 1 for $r\le Y$. Products convolve with mass at most divisor count. Orthogonality minus the b=0 term bounds the averaged field sum below by $\Psi_{Pq}(X,Y)-X(1+\ln X)/(2^K-1)$. Products of u primes in $(Y/2,Y]$ give $\Psi_{Pq}\ge X/[2(3\ln X)^u]$ by PNT and $u!\le u^u$. Since $u\ln(3\ln X)\sim(\ln2)\sqrt L/100$ and $K\ln2\sim(\ln2)\sqrt L$, this is $Xe^{-O(\sqrt L)}$ after subtraction.

Let $S_F(W)$ sum signs of integral F-ideals of norm $\le W$ before exclusions. Fix the inverse representative $\mathfrak b$ in each class, $N_b\le\sqrt D$, coprime to q. The ideals are $(\gamma)/\mathfrak b$ for $0\ne\gamma\in\mathfrak b$ modulo units and $|N\gamma|\le N_b W$. Their signs are $\chi(\gamma\bmod q)$ under the radical map, zero if nonunit. Tested units and the principal ratios above ensure well-defined multiplicative signs.

Use an imaginary half-open angular sector modulo units. In real F choose $\sigma_1\gamma>0$, $0\le t=\tfrac12\ln|\sigma_1\gamma/\sigma_2\gamma|<\ln\varepsilon_F$ for the fundamental unit. Split into $O(D^2)$ unit-length t-intervals by the $O(D)$ reduction multipliers of log size $O(\ln D)$. At left endpoint $t_0$ stretch by $(e^{-t_0},e^{t_0})$. The rays and norm hyperbola bound each region in radius $R=O(\sqrt{N_bW})$, with perimeter $O(R)$, as in the imaginary sector. Stretched norm-a ideal lattices have determinant $\asymp a\sqrt D$ and minimum $\gg\sqrt a$ by norms; reduced cell diameter is $O(\sqrt{Da})$. Tile by $O(\epsilon^{-2})$ squares, side $l\asymp\epsilon R$, $\epsilon=q^{-1/4000}$. Since $\epsilon l\gg\sqrt{DN_b}$, boundary cells lose $O(\epsilon W)$.

For $q^{.3}\le W\le q^{.4}$ average $\beta\omega$: $\beta\in O_F$ in ordinary embeddings $\le A_1=\epsilon l/(4\sqrt{N_b}B_1)$, $\omega\in\mathfrak b$ in stretched embeddings $\le\sqrt{N_b}B_1$, $B_1=q^{1/32}$. Counts are $\asymp A_1^2/\sqrt D,B_1^2/\sqrt D$. A nonunit beta lies in a kernel ideal of norm p, with $O(A_1^2/(p\sqrt D)+A_1/\sqrt p+1)$ points by reduced cells, negligible for $p\mid q$. Moves $O(\epsilon l)$ cost $O(\epsilon l^2/N_b)$ points. Omit zero at cost one.

Quotient multiplicities $\nu(z)$ for $(\gamma,\beta)$ have sum $O(A_1^2l^2/(DN_b))$. Collisions put $\gamma_1\beta_2-\gamma_2\beta_1$ in the intersection of $\mathfrak b$ and the kernel, of norm $N_bq$, with norm $O(N_bWA_1^2)=o(N_bq)$. Thus products coincide. Swapping the two betas bounds collision energy by product energy. A nonzero product w has at most $\tau(|Nw|)^2$ choices of ideal $(\beta)$, each with $O(\ln q)$ possible unit associates: the ordinary box and integral nonzero norm bound the embedding logs, and the regulator is bounded below. As $|Nw|<q^2$, $\sum\nu^2\ll q^{.006}\sum\nu$.

For $T(z)=\sum_\omega\chi(z+\omega)$ use its 16th moment. At p, $\omega$ fibres have spacing $\gg\sqrt{N_bp}$ by the intersection norm, size $O(B_1^2/p)$ for $p\le8B_1^2$ and injectivity above. Even residues at largest p require actual pairs, cost $O(qB_1^{16})$. Odd at every p costs $O(\sqrt q B_1^{32})$ by Weil and CRT. Even only at small p gives $O(B_1^{32}/p^8)$ tuples by pairing fibres, each costing $O(p\sqrt{q/p})$. Thus $\sum|T|^{16}=O(q^{3/2})$. Unit beta rewrites the shifted sum with absolute bound $\sum\nu|T|$ divided by both shift counts. Hölder on $\sum\nu,\sum\nu^2,\sum|T|^{16}$ with powers $7/8,1/16,1/16$ gives
$$
 O((l^2/N_b)D^{1/16}\epsilon^{-3/8}B_1^{-15/8}W^{-1/8}q^{3/32+3/8000}).
$$
Its q exponent beyond $l^2/N_b$ is $\le-1/640$ for $D\le q^{1/200}$. Sum squares, intervals and $O(D)$ classes, with errors, yielding $S_F(W)=O(D^3Wq^{-1/4000})$. Excluding primes over P uses $O(4^K)$ Euler inclusion–exclusion terms dividing W by $\le P^2$, with sign coefficients bounded by one. The kernel already zeros one ideal over each $p\mid q$. Only other ideal over smaller p can have norm $\le X$. For $p\le q^{.02}$ include its exclusion since $X/(pP^2)\ge q^{.3}$; otherwise its sum is $O((X/p)(1+\ln X))$ by the divisor count. Restricted bound $O(4^KD^3 Xq^{-1/4000})$, with $4^KD^3=q^{o(1)}$, contradicts the averaged lower bound. Use $e^{O(\sqrt L H)}$ tests. Short-factor products with $M_*$ use shifted additions; stream exponent bits at polynomial cost per bit.
