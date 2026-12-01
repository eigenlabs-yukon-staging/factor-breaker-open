Time $O(\exp(kq_0(H_n)T_n+14.25D_nH_n))$ has exponent $O(T_n)=o(n/L(n)^\gamma_4)$, with witness $2^{n/L(n)^\gamma_4}$.

Output 2 at 0, 1 at 1. AKS, evens and powers (exponents through n); verify splits, recurse to least prime, fallback trial.

## Mixed norms

Set $L=\ln N,H=\ln L,D=(L/H)^{1/3},T=D^2H,S=e^{DH},\eta=\ln H/H,\theta=4.0/D$. Define $j(\lambda)=\int_\theta^1e^{\lambda v}dv$, $J(\lambda)=\int_\theta^1e^{\lambda v}dv/v$, $\sigma(u)=u\lambda-J(\lambda)$ for $j(\lambda)=u$. Fix $r=3$, $m_*=(2(r+2)/(3r^2))^{1/3},a_*=rm_*^2,b_*=a_*/2$, $k=2m_*$. For q put $\mu=m_*q,a_H=a_*q^2,\beta=b_*q^2-K/D$, $U_F=(\mu+a_H/\mu)/\beta,U_R=\mu/\beta$. Define $q_K$ as the unique q in $[1,1+\eta]$ solving
$$
 (2a_H-2\beta)H-[\sigma(DU_F)+\sigma(DU_R)]/D=KH/D.
$$
$q=q_{8.92}$; trial for $H\le100$ or failed guards. Least odd d above dyadic $L^{-2}$ approximation to $D/\mu+2-.19$. Set $j=d-1$, $m=\lceil N^{1/(d-2)}\rceil$. Logs of dyadic $B,A,B_s,P_*,P_\sharp,I$ equal $(\beta DH,a_HDH,.155\ln B,\theta\ln B,.9\ln B,2.83T)$ up to $O(1)$. Use $L_0=L+O(1)\ge L$, $\widetilde H_0=\ln L_0+O(L^{-2})$, $d_s=\lfloor\sqrt d\rfloor$, $P_0=\prod_{p\le d_s}p$, $P_o=P_0/2$. For primes $\ell\in[B_s^{.9},B_s]$ put $C=P_0\ell$, $J_R=J^\circ=\{p:P_*<p\le B,p\ne\ell\}$, $J_F=J^\circ\cup\{\ell\}$. Trial to $\lceil\sqrt I\rceil$ makes all nonzero $e^{(\mu+o(1))T}$ integers prime to remaining N.

Use $k_0=\lceil\widetilde H_0\rceil+1,G=L_0^{4000k_0}$ and $w=2^{-\lfloor\widetilde H_0\rfloor}$, $U=mA^2B^{4/k_0}G^2k_0^{2k_0}L_0^{200}$, monic $P=C_d(T_d(2t-1)-1/2)$, $C_d=2^{1-2d}$. Choose $\rho_0$ near an interior Chebyshev angle midpoint, root separation $\gg d^{-2}$. Per root and $\rho_0$ use windows $[\widehat\rho+w,\widehat\rho+1.1w]$, $[\widehat\rho+2w,\widehat\rho+2.1w]$, $|\widehat\rho-\rho|\le w^3$. For $x=(a,b)$ choose window, prime $b\in(A/2,A]$ and a uniformly (weights $\pi$).

Origin $(x_0,y_0)$ has independent Gaussian widths $mL_0^{-200}$ centered at $(\rho_0m,m)$ on residues $(1,0)\bmod C$, truncated at $L_0^2$ widths. Enumerate primitive origins. Write $t_*=x_0/y_0$, $r_x=y_0a-x_0b$, $Y_R=bm|a/b-\rho_0|$. Then $|a/b-t_*|\gg w$, $(r_x,C)=1$ and $b\mid y_0$ excludes R-smoothness since $b>B$.

Take $c=P_o3^h$, least $h\ge1$ with $c>12CC_d^{-1}UL_0^{152}$. Round lower coefficients of $cP$ mod C to constant 1 at small odd primes, monic irreducible mod 2 (enumerate), and c times d distinct linear factors mod ℓ. Subtract $CY$ times a degree-j interpolant of $C^{-1}y_0^{-1}f^{\rm pre}(o)\bmod N$. Descending inversion at primitive o gives nonconstant coefficients below $y_0$ and constant $O(m+N/y_0^j)=O(m)$, also in degrees $d-2,d-3$. Result $f^0$.

Set $f=f^0+CYg$ with isotropic width-U discrete Gaussian g on $K_j=\{g:g(o)\equiv0\pmod N\}$. Its norm is $O(dL^2U)$, hence perturbation on $[0,1]$ is $O(Cd^{3/2}L^2U)=O(cC_dL^{-149})$. Reduction, leading coefficient and primitivity persist; roots move $O(L^{-149}/d)$ with signs fixed on windows. Put $X_F=cA^d$, $X_R=mA$, $Y_F=cb^d|P(a/b)|$, so $\ln X_i=DU_i\ln B+O(DH)$.

Width excess $\ln(U/(mA^2))=O(D+H^2)=o(DH)$. PNT error $xe^{-c\sqrt{\ln x}}$ gives $u_i=j(\lambda_i)+o(1)$ and Euler log $J(\lambda_i)+o(1)$: partial summation error $\int_{\ln P_*}^\infty t^{O(1)}e^{-c\sqrt t/2}dt=o(1)$ since $(1-\alpha)t=o(\sqrt t)$; squares, omissions and dyadic endpoints negligible. So $-\ln Z_i=\sigma(u_{Y_i})+\frac12\ln\phi''+o(H)$. For $\epsilon=d-2-D/\mu\in[-.19-o(1),1.81+o(1)]$, $\ln m=\mu T-\epsilon\mu^2DH+o(DH)$. Log excesses in DH units: F $(4+\epsilon)a_H-\epsilon\mu^2+.155\beta+o(1)$, R $a_H-\epsilon\mu^2+o(1)$, using $\ln c\le\ln m+2\ln A+.155\ln B+O(D+H)$. Their sum $\le17.0425\mu^2+o(1)$ divided by $3\beta$ ($\sigma'/H\to1/3$) plus both curvature prefactors gives density loss $<4.789H$, repeat reserve $>4.131H$, $A/B^2=e^{17.84H+O(1)}$.

Writing $U_i^0$ at $q=1,K=0$, $\sum_iU_i^0=3a_*$. The saddle expansion uniformly for $q=1+O(\eta)$ is
$$
 \sigma(DU_i)/D=U_i[H/3+(2/3)\ln H+\ln(U_i^0/3)-1]+o(1).
$$
This follows from $j,J\sim e^\lambda/\lambda$. The residual endpoint signs are $-2a_*\ln H+O(1)$ and $a_*\ln H+O(1)$, with derivative $\asymp H$ since $U_i$ decrease while $a_H-\beta$ increases. Bisection with certified dyadic quadrature, series and derivative guards gives error $O(L^{-2})$ in polytime.

### Order certificate

Let $F=\mathbb Q(\theta)$. For $p\nmid b$ ideal valuations of $a-b\theta$ minus $\min(0,v_{\mathfrak p}(\theta))$ are nonnegative. Residue-degree sum is $v_p(f[x])$ by the field norm and primitive Gauss identity $v_p(c)+\sum_s\min(0,v_p(\theta_s))=0$. For $p\mid b$ entries vanish (p>B, c,a units). A simple squarefree slope gives one degree-one ideal by Hensel; row 1 cancels offsets.

V comprises row 1, these roots and rational valuations of $r_x$; U projects centered F logs to sum zero. Let $b_\ell$ indicate d F rows at ℓ. Integral $Vc'=-Eb_\ell$ gives unit $\gamma=\ell^E\prod_x(a-b\theta)^{c'_x}$ with $\prod_xr_x^{c'_x}=\pm1$. Row 1 cancels centering and projection removes $\ell^E$; $Uc'=0$ gives $\gamma=\pm1$. Unit c and root congruence specialize $\theta$ to $x_0/y_0$ mod N, linear factors map to units $r_x/y_0$. Row 1 gives $\ell^{2E}=1\bmod N$.

Full span gives rational valuation solutions and $U(\ker V)$ rank. Minors give integer $c^{(0)},E_0>0$ and kernel vectors with $O(r\ln(r+2))$ bits, $r\le1+(d+1)B$, log lengths $\le M=e^{L^{O(1)}r\ln(r+2)}$. Unit logs have absolute minimum: all $|\sigma(u)|<\sqrt2$ entails $|N(u^2-1)|<1$, $u=\pm1$. Packing bounds covolume below by $e^{-O(d\ln d)}$. Extendible partial Gram determinants exceed its square divided by $M^{O(d)}$, permitting guarded basis selection. Coordinates of $-Uc^{(0)}$ have denominators dividing index $\le e^{O(d\ln d)}M^{O(d)}$. Use Cramer and continued fractions, clear denominators and verify the order in $S^{O(1)}$.

### From verified orders to the splitter

Even order-lcm M has $S^{O(1)}$ bits. At least prime $p\le\sqrt N$, all but $e^{O(H)}$ band primes are M-kernel elements. Tilt verified primes with probabilities $(1+\ell^\alpha)^{-1}$ to mean $\ln(p-1)$. For $u=\ln(p-1)/\ln B_s\in[cD,CD^2]$, PNT gives $e^\lambda/\lambda\sim u$, $\lambda=(1-\alpha)\ln B_s\le(2/3+o(1))H$, variance $\sigma^2\asymp u\ln^2B_s$, third moment $O(u\ln^3B_s)$. Berry–Esseen gives $\gg1/H$ probability within $\sigma/H$ below mean, each product $\le p-1$ having mass $\le e^{-\alpha(\ln(p-1)-\sigma/H)}$. Index $\le e^{(1/(3\cdot.155b_*)+o(1))T}<I$, $b_*>.77$. Split in $e^{(1.415+o(1))T}$. Guard $I\le N$, $\ge B_s/(8\log_2B_s)$ orders and checked split, else trial. Eventually guards pass.

## Existence of a rank-rich pair

The classical zero-free strip $\sigma\ge1-c/\ln(q(2+|t|))$ permits one simple real exception. For $q,|t|\le Q$, nonnegative coefficients of $-G'/G$, $G=\zeta L_1L_2L(\chi_1\chi_2)$, give uniqueness within $c'/\ln Q$: at $s=1+\varepsilon/\ln Q$ two zeros within $\varepsilon/(4\ln Q)$ give $(s-1)^{-1}-\sum(s-\beta_i)^{-1}+O(\ln Q)<0$.

For primitive $\chi$ of $q\le Q$ with zero $\rho=\beta+it$, $\beta\ge\sigma\ge4/5$, $|t|\le V$, take $X=\lceil Q^2\rceil$, $Y=(Q(V+2))^{20}$, $a_n=\sum_{d\mid n,d\le X}\mu(d)$. Invert $\sum a_n\chi(n)n^{-\rho}e^{-n/Y}$ using $L(\rho+s)\sum_{d\le X}\mu(d)\chi(d)d^{-\rho-s}\Gamma(s)Y^s$. Shift to $\Re s=1/2-\beta$, zero residue at 0. Periodic sums $O(q(1+|v|))$ on $1/2+iv$ give $O(Q(V+2)\sqrt X Y^{1/2-\beta})=o(1)$. As $a_1=1,a_{2\dots X}=0$ and $n>Y^2$ negligible, some dyadic-block prefix gives $|\sum a_n\chi(n)n^{-\sigma-it}|\gg1/\ln Y$ by partial summation. Primitive square sum $O((Q^2+J_0)\sum|b_n|^2)$ on $(J_0,2J_0]$ by Gauss sums, spacing $Q^{-2}$ and Parseval on disjoint frequency intervals of radius $\asymp(Q^2+J_0)^{-1}$ using square/derivative integrals. Binary prefix sums and t-square/absolute derivative over $[-V-1,V+1]$ cost $(V+2)(\ln Y)^{O(1)}$. With $\sum_{n\le2J_0}|a_n|^2\le\sum d_4(n)\ll J_0(1+\ln J_0)^3$, the detector count is $\ll(V+2)(\ln Y)^{20}Y^{4(1-\sigma)}$ including prefix/derivative/block/threshold powers.

### Local smoothness estimates

In field i set $X_0=X_i,J=J_i,u_Y=\ln Y/\ln B,u=\ln X_0/\ln B$. The $u_Y$ are $\asymp D$ and $\ln(Y/X_0)=O(D+H)$ in each field. Put $Z_J(s)=\prod_{p\in J}(1+p^{-s})$, $\phi=\ln Z_J$. For $\ln Y/\ln B\asymp u$ define $\alpha_Y$ by $-\phi'(\alpha_Y)=\ln Y$ and $\lambda_Y=(1-\alpha_Y)\ln B$. Partial summation with prime number theorem gives
$$
 \lambda_Y=\ln(\ln Y/\ln B)+\ln\ln(\ln Y/\ln B)+O(1),\qquad
 (-1)^j\phi^{(j)}(\alpha_Y)\asymp_j u(\ln B)^j\quad(j\ge1).
$$
Indeed for $\lambda$ between 1 and $(\ln L)^2$ the leading sum for $-\phi'(\alpha)$ is $(\ln B)(e^\lambda-e^{\lambda\theta})/\lambda$; higher derivatives replace integrand $e^{\lambda v}$ by $v^{j-1}e^{\lambda v}$ on $v\in[\theta,1]$. Removing Euler factors, square terms or singleton ℓ costs $O(LP_*^{-\alpha}+P_*^{1-2\alpha})$ in normalized derivatives. $1-\alpha_Y=(1/3+o(1))\ln L/\ln B$.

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

Differentiating the defining integral in $x=\ln Y$ gives $|\partial_x F|\ll F$, using $\alpha'(x)=-1/\phi''(\alpha)$ and Gaussian bound. For differences of $\ln F(e^x;S)$ we can replace its smooth part by
$$
 S_1(x)=(\alpha-1)x+\phi(\alpha)-\tfrac12\ln(2\pi\phi''(\alpha))+\ln(1+\kappa_1(\alpha))
$$
up to $O(u^{-2})$, since excluding (O(L)) primes is negligible. Its derivatives satisfy
$$
 S_1'(x)=\alpha-1+O(1/(u\ln B)),\qquad
 S_1''(x)=-\phi''(\alpha)^{-1}(1+O(u^{-1})).
$$
These follow by the saddle derivative and bounds for $\phi^{(j)}$; differentiating explicit $\kappa_1$ term gives a smaller contribution. For $Y'\le Y$ with $\ln Y'\asymp\ln Y$, this also bounds the ratio (F(Y';S')/F(Y;S)) by $(Y/Y')^{1-\alpha_Y}\exp(O(\ln(Y/Y')/(u\ln B)+u^{-2}))$. Use $Y_i(x)$ and $\alpha_*=\alpha_{X_0}$, and consequence for p,p'∈J distinct:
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

Put $Q_{\max}=A^4B^3<B^{12}$, $T_*=2L^{800}$, $D_0=\exp(D^{3/4})$ and $\nu_0=14H/\ln B$. Catalog primitive conductors $D_0<d_0\le Q_{\max}$ with zero of real part at least $1-\nu_0$ up to height $T_*$. $\ln Y\le241\ln B$, giving count $<L^{15000}$. Let $J_m$ be their divisors in $J^\circ$ above $D_0^{.1}$; $|J_m|<L^{15001}$. Call ℓ good if no catalogued conductor is divisible by it. Each contains $O(1)$ primes from ℓ band.

Sum squarefree products from $J\setminus S$ in a reduced class mod Q, weighted by $QW(m)=QS_0^{-1}e^{-\pi(m-Y)^2/S_0^2}$. For $Q\le Q_{\max}$, $w^{-2.8}\le R=Y/S_0\le L^{350}$, and no catalogue divisor of Q, it sums to
$$
 {Q\over\varphi(Q)} F(Y;S\cup(J\cap\mathrm{supp}Q))
 (1+O(R^{-2}+e^{-cD/H^2})).
\tag{A}
$$
For $|S|=O(L)$ and $|\ln(Y/X_0)|\le10\ln B$, cut logs at .29/.31 (tail $O(Re^{-.15R^2})$). Convolve $[-.3,.3]$ with unit bump $e^{-(.01-v^2)^{-2}}$ on $|v|<.1$ rescaled to width .01. Cauchy at quarter boundary distance bounds cutoff derivatives $C^k k^{3k/2}$. For $|t|\le1$ parity gives Mellin $Y^{\alpha-1+it}(1+O(R^{-2}))$. Radius $1/(4R)$ gives Gaussian derivative L¹ $C^k k!R^k$; with cutoff, integration at orders 0,2 gives Mellin L¹ $O(RY^{\alpha-1})$, order $\asymp(|t|/R)^{2/3}$ gives tail $O(Y^{\alpha-1}e^{-cR^{.6}})$ beyond $R^2$.

For nonprincipal nonexceptional primitive characters at $|t|\le R^2$, prime sums $\sum_{x<p\le B}\chi(p)p^{-\alpha-it}=O(L^{-4})$ uniformly for $x\ge P_\sharp$. For conductors at most $D_0$, the simultaneous strip to height $2D_0$ has width $\gg D^{-3/4}\gg4\nu_0=\nu$, and $P_0<D_0^{.01}$ since $\ln P_0=O(\sqrt D)$. For others use $\nu_0$. In both $\alpha\ge1-\nu/2$. The truncated Perron bound for the log-weighted sum on ((x,B]) is, with $H_P=L^{10}$,
$$
 \ll {\ln(d_0(|t|+H_P+4)/\nu)\over\nu}
 \left(x^{1-\alpha-\nu/2}\ln(H_P\ln B)+B^{1-\alpha}(\ln B)^2/H_P\right)+P_\sharp^{-.4}.
$$
Shift $-L'/L$ to $1-\nu/2$ at height $H_P$ about t. Borel–Carathéodory/Cauchy on disks of radii $3\nu/2,5\nu/4$ about $1+\nu/2+i\tau$ give log/$\nu$. Endpoints cancel the kernel pole; use half-integers. Prime powers cost $O(P_\sharp^{-.4})$, shift $L^{-5.2}$ or less, giving $O(L^{-4})$ after Abel. The pole/exception is outside for $|t|>L^{50}/\ln B$. Below use explicit formula at height $\asymp D_0$ off zeros, densities 1 or $-x^{\beta-1}$. Near zero the endpoint quotient is $O(x_2^{\Re\rho}\ln x_2)$. Other errors $x(e^{-\Omega(D^{1/4})}+D_0^{-1})\mathrm{poly}(\ln D_0,\ln x)=O(xL^{-190})$.

At $|t|\le L^{50}/\ln B$ the Euler deficit is $\gg u/\lambda_Y^2$ outside principal window and throughout for the exception. On $\ln p/\ln B\in[1-1/\lambda_Y,1]$ the densities give sine-squared and cosine-squared half-phases, since $1+x^{\beta-1}\cos(t\ln x)\ge(1+\cos)/2$. Small phase keeps cosine positive; principal outside window here has $|t|\ln B\ge1$. Periods or distance to nearest zero give $\gg\lambda_Y^{-3}$ before $e^{\lambda_Y-1}$. Mellin is $O(Y^{\alpha-1})$ there; above, cancellation deficit $\gg u$ absorbs $O(R)$.

Write $\mathcal P$ for allowed primes coprime to Q, in increasing order, and $w_\chi(m)=\chi(m)m^{-\alpha-it}$. A group is a squarefree product $a>Q$ with $a/p_{\max}(a)\le Q$, hence $a\le QB$. Two shortest successive groups are uniquely specified by groups $a,b$ with $\max a<\min b$ (prime indices). Remainder uses indices after $\max b$. Products without two crossings are $\le Q^2B^2<Ye^{-.31}$, so vanish in cutoff Mellin integral.

Sum the group pairs with $\max b\le j$ as $G_\chi(j)$. Each lies at its unique binary index-tree node separating $\max a$ from $\min b$. So $G_\chi(j)=\sum_I X_{\chi,I}Y_{\chi,I,j}$, with j-cutoff only in Y. Per depth, absolute masses $x_{I,r}$ of a residue class sum to $\le V$ by disjoint index intervals and unique products, likewise for Y. Here
$$
 V=\sup_r\sum_{Q<a\le QB,\ a\equiv r\bmod Q}a^{-\alpha}\ll Q^{-\alpha}L^{O(1)}B^{1-\alpha}.
$$
This follows by bounding successive terms by $(kQ)^{-\alpha}$ for $1\le k\le B$. Orthogonality gives $\sum_{I,\chi}|X_{\chi,I}|^2\le\varphi(Q)\sum_{I,r}x_{I,r}^2\le\varphi(Q)^2 V^2$, likewise Y. Cauchy–Schwarz and $O(\ln B)$ depths bound $\sum_\chi|G_\chi(j)|\ll\varphi(Q)^2 Q^{-2\alpha}L^{O(1)}$ uniformly in j,t and exclusions.

Fix allowed list of $J_1$ primes after exclusions, common to all characters. For nonprincipal nonexceptional $\chi$ the inducing character gives $O(1)$ upper-band suffix logs by uniform cancellation and omitted mass $O(LP_\sharp^{-\alpha})$. Lower mass $\ll H e^{.9\lambda_Y}=o(D)$. Thus $T_\chi(j)=\prod_{i>j}(1+w_\chi(p_i))$ has $|T_\chi(j)|\le K_0=\exp(C(1+H e^{.9\lambda_Y}))$ uniformly in $\chi,j,t,Q,S$. Its adjacent difference has modulus $\le K_0p_{j+1}^{-\alpha}$, independent of $\chi$. Over these $\chi$, Abel and triangle give
$$
\sum_\chi|\sum_j(G_\chi(j)-G_\chi(j-1))T_\chi(j)|
\le\sum_\chi|G_\chi(J_1)|+K_0\sum_{j<J_1}p_{j+1}^{-\alpha}\sum_\chi|G_\chi(j)|.
$$
The fixed-j bound is uniform under exclusions, so total $\le\varphi(Q)^2Q^{-2\alpha}e^{o(D)}$. Mellin and common $Q/\varphi(Q)$ leave relative loss $RQ^{2(1-\alpha)}e^{o(D)}/Z=e^{-\Omega(u)}$. Past $R^2$ absorb Q by the tail. Interpolation covers tested flags.

For reduced r mod Q, $Y>S_0>e^{.62} QB$, and $0<\alpha\le1$, the normalized Gaussian sum ≤ a constant times
$$
 (YQB/S_0)^{1-\alpha}Y^{\alpha-1}Z_{J\setminus S'}(\alpha)+e^{-.15(Y/S_0)^2}.
\tag{B}
$$
In $[e^{-.31}Y,e^{.31}Y]$ take shortest ascending prefix reaching $e^{.31}YQ/S_0$ (overshoot $\le B$). Remainder m belongs to $[e^{-.62}S_0/(QB),S_0/Q]$. At fixed m the prefix is in one Q-class and Gaussian spacing $mQ/S_0\le1$, giving normalized mass $O(1/m)\ll(S_0/(QB))^{\alpha-1}m^{-\alpha}$. Sum Euler weights; exterior gives tail. Divide fixed squarefree supported gcd in nonunit classes (else zero); scaling Y,S_0,Q preserves $QB/S_0$ and first bound, with smaller support.

### Uniform affine two-observation means

$K_k$ has $L_o=y_0X-x_0Y$ times monomials and $G_k(o)=N$, lengths $O(m)$ for $k=j,j-1,j-2$. Subtract $(g(o)/N)G_k$ and divide by primitive $L_o$. At primitive x evaluation is onto, kernel $L_x=bX-aY$ times forms; its second evaluation runs through $\Delta=ba'-ab'$ times integers. Origin congruence preserves images by adding $L_xL_{x'}H$ (one factor for singleton), prescribing $H(o)$ as $r_x,r_{x'}$ are units mod N. Unimodular completion of x gives $x'\equiv v_xx\bmod|\Delta|$ with unit $v_x$, so $g(x')\equiv v_x^jg(x)$. Raw steps $Cb,Cb'|\Delta|$, kernels $L_xK_{j-1}$ or $L_xL_{x'}K_{j-2}$. Reduction of $K_k$ mod $p\nmid N$ is onto by adjustment using p times an interpolant. Labels at observations use raw values; off-slope ranks use vanishers, jets interpolation.

For $p>G$ except ℓ forbid finite-origin or degree-$k_0-1$ annihilator slope with $\lambda_1<p^{1/k_0-1/k_0^2}$. Determinant p by constant coefficient; $(3p^{1/k_0-1/k_0^2})^{k_0}$ bounds short forms, each nonzero mod p with $<k_0$ roots. Shape fraction $\le L^3p^{-1/k_0}$. Enumerate coefficient/residue box $B^3L^{O(1)}$, $(\sum c_i^2)^{k_0^2}<p^{2(k_0-1)}$. Minkowski $\prod\lambda_i\le k_0^{k_0/2}p$ by inscribed cube gives k_0 independent forms $O(k_0^{k_0/2}p^{2/k_0})$.

In kernel $\prod L_xK_s$, observed constraints use raw values. For remaining large labels multiply one short degree-$k_0-1$ form per prime with monomials spanning degree $s-1$ over R, length $L^{O(1)}k_0^{k_0}B^{4/k_0}$. Multiply by $L_o$ and add $G_s+L_oH$: CRT chooses H values $-G_s/L_o$ at good slopes, then reduce H in the parallelepiped of independent short products. Multiply by small label product $\le G^2$ and observation vanishers. Scaled generators length $mA^2k_0^{k_0}B^{4/k_0}G^2L^{O(1)}/U\ll L^{-6}$ ($O(d^3)$ overhead), enough by real span. After scalar fixing use products in H without lift; stop at $2k_0+1$ coordinates, degree $\ge2(k_0-1)$ after two observations. Pure jets use $B^2$ without vanishers. R kernels unchanged; $c/U$ preserves clean width ratios.

Raw map M on free lattice $\Lambda$ has kernel K and image Γ, $\mathrm{covol}\Lambda=\mathrm{covol}(K)\mathrm{covol}(\Gamma)/\sqrt{\det(MM^\top)}$. Poisson on translated K gives normalized mass $\mathrm{covol}(\Gamma)g(y)/I_K$, where g is projected density and $I_K$ label index (discard incompatible fibers). Short labelled generators give dual minimum $\gg L^6$; counts to radius t $\le(1+2t/L^6)^{O(d)}$ by packing, relative error $e^{-\Omega(L^6)}$. Divide by pure label mass $1/I_0$ since $[\Gamma:\Gamma_R]=I_0/I_K$. For correlated laws apply precision square root to free space and transport M inversely. Scalar/high prefix kernels use monomials times vanishers with precision scale $(m/U)^2$, same bound.

F shift $O(Cmdb^d)$ is relatively exp-small. Rows $(1,t,\ldots,t^j)$ in units $Cb^d$ give widths $CUb^d,CUb'^d|\Delta|/(bb')$ up to polynomials. R rows $(-1,t)$ give $bmL^{-200},b'mL^{-200}|\Delta|/(bb')$, steps $C,C|\Delta|$. Rational label mass $(p-1)/p^2$ comes from unit $y_0$ and required $x_0$; no R ℓ label.

Let $Q_i(x)$ multiply the prescribed root primes hitting x, plus fixed ℓ for F on an ℓ hit. With $F_i$ the scalar function for $J_i$, put
$$
 Z_F={Cb\over\varphi(Cb)}F_F(Y_F;\{\ell\}),\quad
 Z_R={C\over\varphi(C)}F_R(Y_R;\varnothing),\quad
 \Phi_i={F_i(Y_i/Q_i;J_i\cap\mathrm{supp}Q_i)\over F_i(Y_i;\varnothing)}.
$$
Let $E_i(x)$ test squarefree $J_i$-smoothness and $R_i$ fix labels. Call a point clean when $Cb$ times their primes has no flagged conductor divisor. Set $\epsilon=L^{-3.39}+L^{.01}\sum_{\text{shared hit }p}p^{-1}1_{p^2\mid\Delta}$ (zero sum at a singleton). With $C_L=L^{3.65}$ and distinct points in pair terms,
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
Unlabelled steps F $(Cb,Cb'|\Delta|)$, R $(C,C|\Delta|)$. Bulk F labels have kernel rank zero at observed slope, one off both; conditioning cancels kernel ranks in label mass. Steps gain p at one hit, first at shared (second has p), none at misses. Rational labels mix uniform unit $y_0$ slices with $x_0=sy_0$, scaling both steps by p. CRT combines primes; ℓ reduction adds no step. Divide hit steps, centers and widths by p, omitting p.

Each slice's conditional quotient mass, with Poisson $e^{-\Omega(L^6)}$ and box $e^{-\Omega(L^4)}$ errors, is
$$
 \sum_{y_1}^{\rm sm}q_1g_1(y_1)
  \sum_{y_2}^{\rm sm}q_2g_{2|1}(y_2;y_1),
$$
Use order; the second class is fixed by the first value in the affine image. Dividing a hit p scales q,Y,scale by $1/p$, preserving $qg(y)$. Residual nonunit classes require squarefree supported gcd, divided out and omitted. Labels affect progression/index only. Within $L^2$ first widths, second mean shifts by $\le L^2\sigma_{2,\rm marg}=O(L^{-120}Y_2)$. Clean ratios $L^{130}<Y/S_0<L^{320}$ survive division: first $O(L^{163})$ in F, $O(L^{200})$ in R, second at most $L^{80}$ larger. Log centers differ from $\ln X_i$ by $O(D+H)+3\ln B$. Augmented steps divide unflagged $Cbb'|\Delta|P_{\rm lab}\le Q_{\max}$ for label product $P_{\rm lab}$.

$P_0$, denominators and ℓ/R misses give units. At shared hits $p^2\mid\Delta$, $x'\equiv vx\pmod{p^2}$, $v=b'/b$, gives unit-multiple quotients. For $p\parallel\Delta$ bulk F drops p from both steps; R/ℓ may retain second p. With $x'=vx+pz$ the correction mod $p^2$ is $p\nabla T(vx)\cdot z$, nonzero after division by p because the fixed gradient kills x, not independent z. Exactly one first unit class fails; (A) gives fraction $1/(p-1)$ up to negligible error, leaving $1-(p-1)^{-2}$ after totient. At $p^2\mid\Delta$ retention costs $O(1/p)$ in ε. Distinct ℓ hits lose base factors. Omit divided hits.

For $p\notin S_j$ put $h_j=p^{-1}F(Y_j/p;S_j\cup\{p\})/F(Y_j;S_j)$. Euler splitting gives omission $1-h_j$ on common contour; shifting across joins $|t|=1/\ln B$ costs $e^{-\Omega(D)}$ by cosine deficit. For $p\le L^{10}$, $h_j=p^{-1}(1+O(H/D))$. R misses give $p(1-h_j)/(p-1)=1+O(p^{-1}H/D)$; larger primes negligible.

Residual $p\in J$ dividing $\Delta$ exclude R-prescribed/F-hit primes; $p>B$ totients cost $O(\ln|\Delta|/B)$. Partition by exact shared hit product r, divide both values and omit r. First step stays $q_1$ with weight $1/r$; second is $q_2/r$ with weight one. Width ratios persist and log shifts $\le(4+o(1))\ln B$. Use mod $p^2$ unit tests above. At $p\parallel\Delta$ the second p drops; the one-prime factor is
$$
 \frac p{p-1}(1-h_1)(1-h_2)+ph_1h_2
 =1+\frac{p^2}{p-1}(h_1-1/p)(h_2-1/p).
$$

Retained p in a hit adds $O(p^{-2+o(1)})$. Products of two or more prime costs, including Euler omissions, are $O((\sum_{p\mid\Delta,p>P_*}p^{-1+o(1)})^2)$ by saddle upper ratios for products $\le|\Delta|$. Linear deviations are $O(P_*^{-1}H^2/D)$ since $O(D)$ factors occur, with large primes $p>L^{10}$ using the absolute hit upper. As $P_*>L^{3.08}$ these are $o(L^{-3.39})$. Log derivatives handle center shifts, prescribed ratios give $\Phi_i$, and positive fibers give (C).

Nonclean (B) is invariant under gcd division. For a close pair the conditional width and step have factors $\Delta/(bb')$ and $\Delta$; with label product $\le B^2$, $YQB/S_0\le L^{O(1)}CA^3B^3$ (R lacks b, so $CA^2B^3$). Hence $S_0/(QB)\to\infty$. Relative loss $(YQB/S_0)^{1-\alpha}\sqrt{\phi''}$ has H-exponent at most $(6+3.18)/3+.5+o(1)<3.65$ in F, $(4+3.18)/3+.5+o(1)<3$ in R, using $a_H/\beta\to2$, $\ln C\le(.18\beta+o(1))DH$, $\lambda/H\to1/3$. Tails negligible; repeats use singleton. Clean pairs exclude equal b, gaps below $L^{-80}$ and flagged combined divisors.

### Concentration after centering

Primitive clean multiplier $\rho$; use field saddles, $u=\max u_i$. On primitive origins F label masses have invariant rank up to Poisson error; (C) is uniform on R-smooth observations. In (D) use primitive-restricted label subprobabilities. Replacing the clean product by $\gamma^2$ costs R restriction error; F clean factor is bounded. Exceptional/interval uppers integrate positively. Keep primitive mass.

With layout weights $\pi$ there are $\asymp A/\ln A$ denominators, $\asymp Aw$ numerators each. Given b, slopes fix a mod hQ for squarefree $h\le L^{10}$ supported on $d_s<p\le P_*$, $p\ne\ell$, and Q of at most two J-primes. Class mean is full mean divided by hQ, error $O(\|f\|_{\rm sc}E_B/(hQ))$, $E_B=L^{-2}$, where scaled norm bounds $|f|+(Aw/L)|\partial_a f|$. Block loss $O(LhQ/(Aw))=O(L^{-6.1})$ by $A/B^2=e^{17.84H+O(1)}$. Window bounds and $|\partial_{\ln Y}F|\ll F$ per hit-ratio factor give log, density and product derivatives within their scales times $O(d/(Aw))$ on each type.

For root coordinates outside $J_m$, put $z_p(a)=p^{\alpha_*/2}1_{a/b=r\bmod p}$ at coordinate ((i,p,r)). At roots $\rho_{F,s}$ of P and $\rho_{R,1}=\rho_0$, $L(a)$ has components $\ln|a/b-\rho_{i,s}|+\ln(b/A)-\overline L_{i,s}$, centered under $\pi$. Define $r(a)=(1,z(a),L(a))$, $W(a)=\pi(a)/(Z_1(a)Z_2(a))$. Form $C_*=\sum_a W(a)1_{E_1(a)E_2(a)}$ and $H_*=\sum_a W(a)1_{E_1(a)E_2(a)}r(a)r(a)^\top$, before deleting bad roots or columns. Model $U_a$ uses the outer product of $(1,(m_p),L(a))$. Replace the diagonals for root coordinates by $d_p$, and same-field distinct-prime entries by exact two-prime expression preceding (A). Use outer-product values for distinct same-prime coordinates, bounded directly. Put $U_*=\sum_a\pi(a)U_a$.

Shift model numerators to common per-field $\alpha_*$, distance $O(1/(D\ln B))$ as log shifts are $O(\ln B)$. Horizontal joins $|t|=1/\ln B$ have stationary real weight change $e^{O(1/D)}$ and $e^{-\Omega(D)}$ cosine loss. Symmetric $O(L^2)$ Gauss nodes in short subintervals of length $\ll1/\ln B$ give absolute $e^{-\Omega(L^2)}$ error by Taylor on analytic disks bounded by $e^{O(L+D)}$. Each omitted prime contributes $p^{\alpha_*/2-s}/(1+p^{-s})$ at node s; $Y^{s-1}Z_J(s)/F(Y;\varnothing)$ depends only on a,s. Thus averaging a gives polynomially many label products (tensor nodes across fields, unary log or diagonal factors). Use $U_*$ throughout. Entry error $O(L^{-10}M_{\alpha\beta})$ fits D's class bound and rank by weighted root/log sizes. Squaring preserves polynomial product length.

Except distinct same-p roots set
$$
 M_{\alpha\beta}=M_\alpha M_\beta,\quad
 M_0=1, M_{(i,p,r)}=p^{-\alpha_*/2}, M_{\rm \log}=1000H,
$$
with $M_{\alpha\alpha}=1$ for root diagonals. Exclude pairs of distinct root coordinates over one prime. $Q_{\alpha\beta}$ multiplies prescribed bulk primes; $R_0=L^{1.08}\sup_x(A^2Z_FZ_R)^{-1}$, so $R_0B^2\ll L^{-3.051}$. Conditioning on prescribed roots,
$$
 \mathbb E[(H_*_{\alpha\beta}-C_* U_{*,\alpha\beta})^2\mid R_1,R_2]
 \ll M_{\alpha\beta}^2(E+R_0 Q_{\alpha\beta}),\qquad E=L^{-3.36}.
 \tag{D}
$$
For fixed ℓ roots no conditioning is needed; $C_*=1+o(1)$ with probability (1-o(1)).

Set $g=r_\alpha r_\beta-U_{*,\alpha\beta}$ and $\Pi=\Phi_1\Phi_2$. Up to two hit-type primes $Q'\le B^2$ give mass $O(1/Q')$ and $|g|\Pi\ll Q'M_{\alpha\beta}$ except unintended ℓ. Those add $L^{.053}$ per point with volume $O(d/\ell+dQ'/(Aw))$, or $O(d/\ell+dhQ'/(Aw))$ within an h-class (omit ℓ from Q'). Hence $o(E)$ off-diagonal even with $L^{13.3+.106}$, $o(E_B)$ in class. For repeats separate unintended ℓ factor with relative $1+O(u^{-1})$ by curvature; $\Pi_{\rm entry}\gg1$, $|g|\Pi_{\rm entry}\ll Q'M_{\alpha\beta}$ give $g^2\Pi\ll(Q'M_{\alpha\beta})^2$ times extra ℓ factor of negligible mean increment.

Clean normalized pairs give $\Pi_x\Pi_{x'}\gamma^2$ times $1+O(\epsilon)$, with primitive multiplier $\rho$. Type mass $O(1/Q')$ cancels each $Q'$ from $|g|\Pi$. Shared labels fix equal slopes mod p; the extra $p^2\mid\Delta$ costs relative $O(1/p+Q'/(Aw))$. Hence this weighted square charge is $O(L^{.01}(P_*^{-2}+Q'/(Aw)))=o(E)$ and clean error is $o(EM_{\alpha\beta}^2)$.

Nonclean mass upper $L^{13.3}M_{\alpha\beta}^2$ times type volume. Repeats cost $O(M_{\alpha\beta}^2R_0Q_{\alpha\beta})$ by singleton density, type mass $1/Q'$ and $\pi_{\max}\ll\ln A/(A^2w)$ with ℓ factor $L^{.053}$. Flagged b penalty $C_L^2$ for repeats, but $e^{O(H)}$ b choices each with $O(Aw/Q'+1)$ points give relative $e^{-\Omega(DH)}$. Close slopes $O(L^{-80}/w+Q'/(Aw))$, equal b exponentially small. Otherwise $(d_0,P_{\rm lab})\le D_0^{.2}$, $P_0<D_0^{.01}$, so flag requires $s=d_0/(d_0,P_0P_{\rm lab})>D_0^{.79}$ dividing Δ. For $s'=s/(s,Q')>D_0^{.59}$ CRT index $s'Q'$ gives $O(1+A^2/(s'Q'))$ primitive points (collinear if $\lambda_2>\sqrt2A$, else reduced basis). Relative $O((\ln A)/w(1/s'+Q'/A^2))$ per flag; all exceptions $o(E/L^{13.3})$.

Clean centered main term is $\rho$ times sum of $\pi\pi'gg'\Pi\Pi'\gamma^2$. Extend over exceptions using $\gamma=O(1)$ and low volumes. Expand $\gamma^2=\sum_h\eta(h)1_{h\mid\Delta}$ over squarefree h from $d_s<p\le P_*,p\ne\ell$, $\eta(p)=(2p-1)/(p-1)^2$. For $h>L^{10}$ use shortest divisor prefix $h_0\in(L^{10},L^{10}P_*]$. Lattice count costs $O((\ln A)/w(1/h_0+B^2/A^2))$; tail $o(E_B^2)$ by $\ln A/w<L^2$, $\prod(1+\eta)=O(1)$. For $h\le L^{10}$, unintended ℓ cost $o(M_{\alpha\beta}E_B/h)$ in a slope class. Required hit progressions and exact ratios give $h^{-1}(U_{*,\alpha\beta}+O(M_{\alpha\beta}E_B))$ for $r_\alpha r_\beta\Pi$. For $\Pi$ the hit ratio $O(p^{1-\alpha_*})$ times density $1/p$ is negligible, yielding $h^{-1}(1+O(E_B))$. Subtract to get $|\sum_{a/b\equiv r\bmod h}\pi g\Pi|\ll M_{\alpha\beta}E_B/h$.

Sum squared class averages against $\eta(h)$ to get $O(M_{\alpha\beta}^2E_B^2)$, by at most h classes and $\sum_h\eta(h)/h=O(1)$. Dividing by $M_{\alpha\beta}^2$, clean errors, repeats, centered blocks/tail, primitive-origin and exceptions cost respectively $o(E),O(R_0Q_{\alpha\beta}),O(E_B^2),o(E)$ uniformly before label probabilities, proving (D). With no labels, singleton mean $1+o(1)$ and pair variance $O(\sum_{p>d_s}p^{-2})+o(1)$ from nontrivial γ terms give normalizer concentration.

### Preserving rank while deleting bad relations

Let $\mu(F)=\sum_{(i,p,r)\in F}p^{-\alpha_*}$ and $w_i=(p^{-\alpha_*/2}\ln p)_{F_i\setminus J_m}$. CRT gives two-prime independence; multiple roots or shared roots constrain two jets or two fields. With probability $1-o(1)$, $\mu(F_i)\le3u$, $|w_i|^2=(1+o(1))\phi_i''(\alpha_{i,*})$, and total bad-root mass outside $J_m$ at most $P_*^{-.6}$. Per prime the mean count is $1+O(1/p)$ except ℓ. The rational root is unique when present, and $O(D/\theta)$ primes in $J^\circ$ divide $y_0$. Two-prime CRT gives variances $\ll(1+\ln^4 B)\sum_{p>P_*}p^{-2\alpha_*}\ll L^{4/3+o(1)}P_*^{-.9}$. Removing medium primes costs negligible weight.

Let $T=H_*-C_*U_*$. Sum squared distinct-prime/log/constant entries ($F^2$), diagonals weighted $p^{-\alpha_*}$ ($D_A$) and ℓ cross terms ($F_\ell^2$). CRT weights $O(1/p),O(1/(pp'))$ and $J_0=dH^2+u+d$ give bounds $O(EJ_0^2),O(EJ_0),O(\ell^{-\alpha_*}EJ_0^2)$ without repeats. For repeats two bulk labels cost $O(R_0B^2)$: p slope choices cancel the $1/p$, and $\sum p^{1-\alpha_*}\ll B$ by $B^{1-\alpha_*}=O(DH)$, $\pi(B)\ll B/(DH)$. Zero/one bulk label contributes $R_0B L^{O(1)}$ after normalization (fixed ℓ cancels), exponentially small. Take $e_F=L^{-2.678},e_A=L^{-3.02},\tau=L^{-.84}$. Markov bounds $F^2,D_A,F_\ell^2$ by $e_F,e_A,\ell^{-\alpha_*}e_F$ with probability $1-o(1)$ since $3.36-2/3>2.678$, $3.36-1/3>3.02$, $3.051>2.678$. Diagonal deletion mass $\le e_A/\tau^2=L^{-1.34}$; $dE/\tau^2=o(1)$ keeps ℓ diagonals below τ.

Write $W_D=\sum W$ and $\Delta_p(D)=\sum Wz_p^2$ on columns removed initially or by D. Start with columns of medium/forbidden hits, total $W_{\rm pre}$ and moments $\Delta_p^{\rm pre}$. D indexes further root deletions. Observed p hits give $L^{O(1)}p^{-\alpha_i}$ by rank $1/p$ and saddle ratio, with no extra F kernel at observations. Medium sum uses $|J_m|$ polynomial, $p>D_0^{.1}$. Shape hits at p>G have slope volume $O(L^3p^{-1/k_0})$ since $p\le B\ll Aw$; origin hits force both norms, hence product $p^{-\alpha_R-\alpha_F}$. For ℓ-weighted shape loss use CRT volume $O(L^3d(p^{-1/k_0}/\ell+p^{1-1/k_0}/(Aw)))$ and $\ell^\alpha\ell^{1-\alpha}=\ell$, $\ell p\ll Aw$; origin/medium use ordinary ℓ volume. Including $O(u/\theta)$ hits per column, all polynomial factors are $\le L^{50}$. Thus expected $W_{\rm pre}$, $\sum_{p\text{ allowed}}p^{-\alpha_*}\Delta_p^{\rm pre}$, $\sum_{l\mid\ell}\Delta_l^{\rm pre}$ are $o(P_*^{-.9})$ by $\sum_{p>G}p^{-\alpha-1/k_0}\ll k_0G^{-1/(2k_0)}$ as $1-\alpha=o(1/k_0)$, and flag decay. Markov gives $P_*^{-.88}$. Use these positive bounds for mean and signed widths. Excluded label mass in pure root sums is negligible by slope counts and CRT.

Small finite origins remain in the rows. A polynomial root at the rational slope is shared and bad, with conditional probability $O(1/p)$ since its residue value is free. Other same-prime distinct slopes cannot share a column. The bad-root removal thus suffices, without a separate slope-origin loss. With fixed scalar the origin-slope polynomial root is a known arithmetic test.

Restrict to these events and box. Delete medium/forbidden columns, bad roots and diagonals exceeding $\tau$. All ℓ roots are good. Initial nonmedium mass ≤ $\mu_*/2$. Repeatedly delete any remaining root p with $\Delta_p(D)>\delta=L^{-1.337}$, using simultaneous stages. Nonmedium mass stays below $\mu_*=L^{-1.338}$ and all ℓ roots survive. For distinct primes the union bound is
$$
 \Delta_p(D)\le \Delta_p^{\rm pre}+
 \sum_{q\in D,\,q\ne p}
 p^{\alpha_*/2}q^{-\alpha_*/2}H_*_{pq}.
$$
The q sum uses distinct rational primes; a good root cannot share a same-prime hit (distinct residues disjoint, cross-field shared roots bad). Model $U_{*,pq}\le2p^{-\alpha_{i,*}/2}q^{-\alpha_{j,*}/2}$. At ℓ the error $\ell^{\alpha_*/2}F_\ell\sqrt{\mu_*}\ll\delta$, initial loss and $O(\mu_*)$ ensure survival. For all newly deleted roots up to a stage of first crossing, bound their prior deleted sets by the pre-stage set. Sum the union bound with $p^{-\alpha_*}$ then Cauchy–Schwarz to T. With new mass x, absorb model $O(\mu_*)\ll\delta$ to get $\delta x/2\le P_*^{-.88}+F\sqrt{x\mu_*}$. Hence $x\le4P_*^{-.88}/\delta+4F^2\mu_*/\delta^2<\mu_*/2$, since $.88(3.08)>1.337+1.338$ and $2.678>2(1.337)$. This preserves the cap through closure.

On surviving columns/rows the weight lost is $O(\mu_*)$ by initial loss and $\sum_{q\in D}q^{-\alpha_*}H_{*,qq}$ using $D_A$ and model diagonal. With $O(u/\theta)$ hits per column, Cauchy–Schwarz gives Gram loss $O(dH^2\mu_*+u\delta/\theta)=o(D^{-2})$ by log norms and $\Delta_p\le\delta$. Off-diagonal/diagonal errors cost $F+\tau=o(D^{-2})$. Same-prime distinct entries vanish on retained rows; their model blocks have norm $O(dP_*^{-.5})$. Thus retained Gram equals $C_*U_*|_{F_*}$ up to $o(D^{-2})$.

Allow log coefficients in the root-orthogonal Gram. Let $w_i$ now be restricted to F*. Its squared norm stays comparable to $\phi_i''(\alpha_{i,*})$ since only $\mu_*$ weight of nonmedium roots was removed. On $y_{F_i}\perp w_i$, the $U_*$ form is at least
$$
 c\|y_F\|^2+{c\over u}\sum_a\pi(a)(y_0+\langle y_{\rm \log},L(a)\rangle)^2 .
$$
Root model is an outer product plus diagonals $d_p-m_p^2=1+O(u^{-1})$ and same-field $-cc^\top$ correction up to $O(u^{-1})$ operator error. $c=w_i(1+O(u^{-1}))/\sqrt{\phi_i''(\alpha_{Y_i(a)})}$ entrywise, so orthogonality costs $O(u^{-2})\|y_{F_i}\|^2$. Outer square $(g_a+z_a)^2$ has $g_a=y_0+\langle y_{\log},L(a)\rangle$, $z_a=\langle m,y_F\rangle$, $z_a^2\ll u\|y_F\|^2$. Use $(g+z)^2\ge g^2/2-z^2$ with small coefficient over u. Differences of paired window means cancel $\ln(b/A)$ and give diagonal $>1/2$ in magnitude, others $O(w/|\rho_i-\rho_j|)$. Cosine angles spaced $\gg1/d$ and $|\cos\theta-\cos\theta'|\gg|\theta-\theta'|^2$ bound row/column error by $O(wd^2\sum j^{-2})=o(1)$. Equal weights and Jensen give $\sum\pi g_a^2\gg\|y_{\log}\|^2/d$; centering bounds $y_0^2$. Gap $\gg1/(ud)\asymp D^{-2}$.

On retained columns squarefreeness gives
$$
\sum_{p\in F_i}p^{-\alpha_*/2}\ln p\,z_p=C_i^{\log}+\sum_s[\ln|a/b-\theta_{i,s}|+\ln(b/A)-\overline L_{i,s}]
$$
with $C_F^{\log}=\ln X_F+\sum\overline L_{F,s}$, $C_R^{\log}=\ln(y_0A)+\overline L_R$, $\theta_{R,1}=x_0/y_0$. Add $t_iw_i$ to root block for orthogonality; subtract $t_i$ from each log coefficient and $\sum_i t_iC_i^{\log}$ from constant. Form unchanged. Original F log sum and R log coefficient are zero, so transformed sums recover $t_i$. Retained Gram norm $O(dH^2+u)$ by model and errors. Root log differences $O(w^6/d)$ per coordinate, so Gram change $O(Hw^6)=o(D^{-2})$. Gap and injectivity give span.

### Finite penalty

Untruncated use fixed Chebyshev logs; zero fails smoothness. Term count and inverse densities give penalty $e^{O(T)}$. Replace roots only in box.

With $S=J_m$, use nonnegative penalties
$$
4(C_*-1)^2+
\sum_{i=F,R}\left[(\mu(F_i^+)/u_i-1)^2+
16(\|w_i^+\|^2/\phi_i''-1)^2\right]
+P_*^{.6}\mu(\mathrm{bad})
$$
plus $\widetilde F^2/e_F,D_A/e_A,\ell^{\alpha_{F,*}}F_\ell^2/e_F$ and ℓ diagonal squared sum over $\tau^2$. Use $u_i=\ln X_i/\ln B$ and field saddle weights, with $F_i^+$ allowed actual roots. Bound repeated/shared bad roots by pure two-jet or shared-root tests. Also charge $P_*^{.88}$ times column weight per medium hit (either norm) or forbidden F hit, with $1+2u/\theta+\ell^{\alpha_{F,*}}1_{\ell\mid f[x]}$, $u=\max u_i$. ≤ $(1+o(1))u/\theta$ hits per norm, so this covers initial losses. Mean $o(1)$ follows by (D), CRT and initial loss. Rational label existence is known at origin, exceptions dividing $y_0$ negligible in its weighted norm. F ℓ roots are simple; R has none. Penalty below one gives every retained-rank bound.

In $\widetilde F^2$ weight distinct-prime squares by $(2/M)\sum_j1_{p\not\equiv p'\bmod e_j}$, $M=2\lceil\log_2 B\rceil$ distinct primes $e_j<L^2$ (sieve). A nonzero difference $\le B$ has ≤ $M/2$ prime factors, so weights lie in [1,2] and vanish on equality. Other entries are unchanged. This doubles at most mean and widths and enforces original thresholds. Each residue inequality is sum of unary indicator products over distinct residues, giving polynomial-length product filters.

### Choosing the origin

Flag primitive conductors in $(D_0,Q_{\max}]$ testing $x=P_\sharp$ and primes above it at dyadic mesh points $|t|\le L^{700}$, $1-H/\ln B\le\alpha\le1$. Derivatives $\le L(\ln B)^2$, threshold $L^{-3}$ and error $L^{-5}$ give uniform $O(L^{-3})$ cancellation when unflagged. Perron puts flags in the catalogue; ℓ adds $e^{-\Omega(DH)}$. Enumerate unit characters and prime reduction kernels in $S^{O(1)}$. Remove flagged divisors in $J^\circ$ above $D_0^{.1}$; use ℓ prime to flags.

R labels mod $Q_R\le CB^2$: nonprimitive mass $O(1/d_s)+o(1)$ from $(1/p+Q_R/U_0)^2$ up to $O(m)$, $U_0=mL^{-200}$. For common smooth $p\in J_R$ outside $Q_R$ impose mass $p^{-2}$, divide coordinates/widths/centers by p, scale labels by $p^{-1}$ and omit p in clean R. For $p\le L^{10}$ the ratios with determinant totient are $1+O(H/D+1/p)$; intersections/forbidden p cost $O(P_*^{-2+o(1)})$ and large p tail by saddle upper. Hence multiplier $\rho=1-\sum_{p\in J_R,p\le L^{10}}p^{-2}$ with residual $o(E)$. Positive uppers use full R mass.

With $I_i=1_{E_i}$ primitive-origin ab block is
$$
 1_{\Lambda_{ab}}\left(\sum_x\frac{\pi_x I_RI_F}{Z_RZ_F}[r_a r_b-U_{*,ab}]\right)^2 .
$$
$\Lambda_{ab}$ gates actual roots, R known. Expand over points only using $g_xg_{x'}$ (majorant weight $\le2$). Multiply F-label CRT mass by (C) over s distinct points: $1\pm\epsilon$ clean relative, $[0,C_L^s\prod Z_F\Phi_F]$ exceptional, exact pure CRT when $s=0$ up to Poisson error. Take $U=\sum_t\max(c_tl_t,c_tu_t)$ outward at $L^3$ bits. Excess $\le\sum_t|c_t|(u_t-l_t)+e^{-\Omega(L^2)}$ by $S^{O(1)}$ terms of weight $e^{O(T)}$. Separate labels after projection.

Fix labels, average positive widths over R before gates. Distinct x,x' cost $\pi_x\pi_{x'}|g_xg_{x'}|\Pi_x\Pi_{x'}$ times $O(\epsilon\gamma^2)$ clean, $O(L^{13.3})$ exceptional. Type mass cancels each $Q'$ in $|g|\Pi\ll Q'M_{ab}$, so weighted CRT and exception volumes give $o(EM_{ab}^2)$. For repeats $I^2=I$ leaves $\pi_x^2g_x^2\Pi_x/(Z_FZ_R)$, costing $O(R_0Q_{ab}M_{ab}^2)$ with $C_L^2$ at flagged b. Tails absorb $e^{O(T)}$; positive upper allows full R mass.

Sum label probabilities: $\sum_{p,r}p^{-\alpha_*}O(1/p)=O(u)$, log/constant squared scales $O(dH^2+1)$, fixed ℓ roots d. Thus distinct-prime/log blocks contribute $O(EJ_0^2/e_F)$; a diagonal has $M_{aa}=1$ and weight $p^{-\alpha_*}$, giving $O(EJ_0/e_A)$. For ℓ-to-other roots $\ell^{\alpha_*}$ cancels the ℓ scale $\ell^{-\alpha_*}$, so $O(EdJ_0/e_F)$, and ℓ diagonals give $O(dE/\tau^2)$. Normalizer gives $O(E)$ with g=1, no labels; count/curvature/jet terms are pure CRT. Medium hit width $L^{O(1)}p^{-\alpha_*}$ follows from rank $1/p$ times saddle ratio. ℓ-hit volume $O(d/\ell+B/(Aw))$, compensating $\ell^{\alpha_*}\ell^{1-\alpha_*}$. Sum $p>D_0^{.1}$ in the catalogue gives $o(1)$ even with penalty multipliers; forbidden charges use the preceding positive bounds. Repeat widths sum by the same $R_0B^2/e_F=o(1)$ and exponentially small one-label bounds. Thus $\int U=o(1)$ since the mean penalty is $o(1)$ and widths vanish.

Add $S^{.615}\sum_h Q_h/(A^2h)+S^{.307}N_R/A^2$, $N_R$ the R-smooth singleton count, with Q_h counting distinct ordered R-smooth pairs in dyadic $h\le|\Delta|<2h$.  $O(A^2h)$ lie in a band: each determinant fixes a mod b for distinct denominators; equal b counts differences. Unlabelled (C) bounds one/two-point R mass by $L^{O(1)}$ times its density product. Uniform $\ln Y_R=\mu T+O(DH)$ implies $-\ln Z_R/(DH)\to k/(3a_*)>.308$. Hence the added term's mean is $o(1)$ also on primitive origins. Trial-divide R values and count/store pairs in $(A^4+A^2B)L^{O(1)}$ per origin. Minimize augmented U with outward rounding; $Q_h\le S^{-.615}A^2h$ and $N_R\le S^{-.307}A^2$, so prefix pairs iterate this list.

Freeze R. By Poisson v width $U\|(y_0^j,\ldots,x_0^j)\|/N=m^2S^{O(1)}$. Interpolate $g_v(o)=vN$, size $O(m+|vN|/y_0^j)$. In $g=g_v+L_oH$, singular values of $L_o$ lie in $[y_0-x_0,y_0+x_0]$. H precision $(m/U)^2$ scale, v-independent; linear-solve means and principal restrictions. Truncate at $L^2$ widths, tail $e^{-\Omega(L^4)}$. Orthogonal mean increments $\le L^2U$ give norm $O(dL^2U)$. Last $2k_0+1$ choices cost $S^{O(k_0)}=e^{o(T)}$.

Fixing scalar and i high coefficients leaves degree $d-2-i$ of H padded by $Y^i$, with raw step $R_x=Cb^{i+1}|r_x|$.

At prefix $\xi$ distribute squares/observation sums, term t with coefficient $c_t$ including frozen R, up to two F points plus labels. Merge repeats. Count/curvature squares use label pairs, centered squares point pairs per entry, medium one observation with hits, bad roots pure jets/shared tests. Smooth terms use $\le2$ extra primes, pure terms $\le2$ equations per prime.

For s observed norms use $h=|\Delta|$ if $s=2$, else 1. The signed image has h Cartesian marks $a_{j\ell}+q_j\mathbb Z$, $q_j=R_jh$, cell volume $V=\prod_jq_j/h$. Lift raw y to $H_y$. At p let $A_{t,p}$ map reduction of integral observation kernel to the label values/jets, and $b_{t,p}$ be their target minus the prefix-plus-lift values. Poisson gives term
$$
 c_t V\sum_{\ell<h}\sum_{y_j>0,\ y_j\equiv a_{j\ell}\pmod{q_j},\ y_j\text{ supported}}
 g_\xi(y)\prod_p1_{b_{t,p}\in\mathrm{im}A_{t,p}}p^{-\mathrm{rank} A_{t,p}} .
$$
$g_\xi$ is projected Gaussian ($Vg_\xi=1$ for empty y). Lift translates leave the factors invariant; CRT multiplies them. ℓ uses fixed reduction. Other observed/origin labels test divisibility/fixed value, rank zero; off-slope rank one by vanishers. Coincident slopes mask both endpoints without extra probability. Pure jets use the rank/compatibility matrix. Denominators units, misses subtract hits. Sum grouped slope multiplicities in $B^2L^{O(1)}$ groups.

Mode weights carry $V$, prefix Gaussian and phases; moment keys index point, residue, mode and required hits. Multiply endpoint moments and sum with $c_t$ and residual rank factors.

Free rows $Cb^d(t-t_*)y_0(1,t,\dots,t^{d-2-i})$ have coefficient widths $\asymp U/m$. Normalize by signed means. Near slopes have equal sign, normalized row difference $O(L^{O(1)}|t-t'|)$ by differentiating the fixed Chebyshev-box means away from roots, and norms $\gg L^{-O(1)}$. The wedge using first two coordinates is $\gg |t-t'|/L^{O(1)}$. Fit first row to one and correct the residual in the transverse direction: their shared separation factor cancels. Thus normalized inverse width G has $\|G(1,1)\|\le L^{O(1)}$; far slopes use $\|G\|\le L^{O(1)}A^2/|\Delta|$. Also $\|G^{-1}\|\le1$.

In $z_j=\ln(y_j/\bar Y_j)$ set $W=g(\bar Ye^z)\prod(\bar Y_je^{z_j})^\alpha$. Use imaginary increments $\theta(1,1)+\eta(0,1)$ with widths $\tau=L^{-C_1}$ and $\tau|\Delta|/A^2$. For common angle θ, $G\Im e^z=\tan\theta[G(\Re e^z-1)+G(1,1)]$. Differential shift adds $O(L^{-1}(1+\|G(\Re e^z-1)\|))$. Gaussian decay absorbs tilt; width bounds give $\prod\bar Y_j^\alpha/\sqrt{\det\Sigma}\le S^{O(1)}$. Periodize each coordinate at $P=4L^2$, shear $(u,v')=(z_1,z_2-z_1)$ and shift separately to get decay $\exp(-2\pi\tau(|k_u|+|\Delta||k_v|/A^2)/P)$. Padded rectangular FFT uses $O(A^2/|\Delta|)L^{O(1)}$ terms of $e^{-\Omega(L^2)}$ alias/tail error. Original indices $(k_u-k_v,k_v)$; singleton wide axis only. Wrong signs have Gaussian tail.

Per mark DP sums $y^{-\alpha+2\pi ik/P}$ by inclusion (scatter to residue times p) or skip. Phase-shift by $\bar Y_j$ and take Cartesian products modewise. Mass for $y>e^{L^2}$ is $\le e^{-L^2/\ln B}Z_J(\alpha-1/\ln B)=e^{-\Omega(L^2/\ln B)}$, times $e^{O(D)}$ for another tilt. Box removal gives $e^{-\Omega(L^4)}$ and Fourier error $e^{-\Omega(L^2)}$. Round to $L^3$ bits, reduce phases, clip exponents below $-L^3$; DP amplifies by $e^{O(D)}$ over $e^{O(T)}$ updates. Raw scans omit only Gaussian tails above $4X_F$. All errors absorb $S^{O(1)}$ terms/marks of weight $e^{O(T)}$ as $L^2/\ln B\gg T$, at each option/prefix, yielding additive $e^{-\Omega(DH)}$.

Use $r_i=|L_o(x_i)|$, $h=|\Delta|$, $R_i=Cb_ir_i$, $P=r_1r_2$. For residue offsets use $vG_j$ (small lift differs by $L_oH$). Least raw $e_i\bmod R_i$ and quotient $n_i$ give $s=n_2-\lambda n_1\bmod h$ for H's signed homogeneous unit $\lambda$. The g-image of $K_j$ has covolume h, of $L_oH$ covolume Ph. Their quotient is cyclic generated by $G_j$, so classes are periodic mod P.

For $g=\gcd(r_1,r_2)$, $a_i=r_i/g$, $g\mid h$ since g divides $x_0\Delta,y_0\Delta$. P classes: $v=c+g(U_1z_1+U_2z_2+a_1a_2\tau)$, $c,\tau\bmod g,z_i\bmod a_i$, CRT coefficients $U_i=1\bmod a_i$, $0\bmod a_{3-i}$. Per c,τ $e_i$ depends only on $z_i$; cross v coefficient multiple of $r_i$ makes $n_i$ additive, so $s=s_1(z_1)+s_2(z_2)$. Mark sum is the $(z_1,z_2)$ entry of product of
$$
 A_1(e_1+R_1[k-\lambda^{-1}s_1]),\qquad A_2(e_2+R_2[\lambda k+s_2]),\quad k\bmod h,
$$
where brackets reduce mod h. Shift k. Tile h-square blocks padded to powers of two; $a_i\gg h$ by $r_i\gg mAw,g\le h$. Strassen ($\omega=\log_2 7$) costs $a_1a_2h^{\omega-2}$ per c,τ, hence $Ph^{\omega-2}L^{O(1)}$ with tape scans. Round real/imag at scale $2^{l^2}$ and multiply mod $2^{l^3}$ ($l=\lceil L\rceil$), signed outputs fit and rounding absorbs $e^{O(T)}$ weights. Query by v mod P with actual phases/label weights. Singleton direct.

Expand each squared centered term using the label products of $U_*$ and its square. Observed root features also factor by label. For fixed observations, normalization/logs and R smoothness are independent of labels; R root tests are known. At distinct primes CRT weights multiply. Group each prime's slope by endpoints where it requires an actual F hit, or by its constant off-slope rank weight. Outside ℓ and divisors of $r_xr_{x'}\Delta$ (only $L^{O(1)}$ primes), ≤1 endpoint is hit and origin tests have neither. Enumerate exceptions. Same-prime terms use unary sums.

Fix a pair, a mode tuple and one product summand from centered expansion and residue filters. Label a gives prime $p_a$, grouped slope case (with multiplicity) and hit set $I_a\subset\{1,2\}$. Its unary weight $\omega_a$ includes model/feature, filter and CRT factors; the only remaining norm dependence is $\prod_{j\in I_a}1_{p_a\mid y_j}$. Enumerate labels with two endpoint hits separately (exceptional $p\mid\ell r_xr_{x'}\Delta$, polynomially many cases), pulling their masks outside remaining unary sums. If exceptional label tests the prefix, pull that test out too. Allocate remaining labels to slots $j=0,1,2$ (none,left,right), with tuple list $L_j$. Define
$$
 A_0(v)=\sum_{a\in L_0}\prod_{r\in a}\omega_r(v),\qquad
 A_j(u)=\sum_{a\in L_j}\prod_{r\in a}\omega_r
 \sum_{y\equiv u\pmod{q_j},\ y\text{ supported}} y^{-\alpha+it_j}
 \prod_{r\in a}1_{p_r\mid y}\quad(j=1,2).
$$
Insert fixed exceptional endpoint masks in inner sums. Empty products are 1. By CRT and disjoint prime filters, compatible sum on each mark is $A_0(v)A_1(u_1)A_2(u_2)$ by distribution. Precompute the matrix entries per allocation/product. At v multiply by $A_0(v)$, Gaussian phase and cell weight. Unary root-log, diagonal and fixed ℓ partner use the same formula. Initial moment enumeration for these A_j costs $mS^{O(1)}$ including pairs of labels, independent of base count; the filtered products/allocations/exceptions have polynomial count per base/mode.

Generic origin weights in $L_0$ use supported divisors of $f^0(o)+Cy_0vN$. Batch gcd/routing costs $(m^2S^{3.10}+B)L^{O(1)}$; each nonzero value has $O(L)$ hits. Each no-hit slot sums constants plus its list tests (misses by subtraction); multiply the unary sums since residue filters are disjoint. One possible zero v uses direct $S^{O(1)}$ work. Regroup after projection; signed origin widths keep centered products.

High stages share $q=R_x|\Delta|$, singleton $|\Delta|=1$. Observed hits mask actual $p\mid y$ without extra $1/p$; off-slope constraints use their rank weights. A new coefficient shifts by $Cb^i r_x a^{d-1-i}v$, divisible by $R_x/b$; marks shift by $R_x$. In DP put $w_p=p^{-\alpha+it}$ and let $S_p$ multiply residues by p. Unit hit filters $w_pS_p(I+w_pS_p)^{-1}$ use $L^4$ geometric lookups, at most two filters; nonunit hits mask residues. Factor q and construct CRT keys by trial factoring $p-1$ and generator tests modulo prime powers (use $-1,5$ at 2) in $qL^{O(1)}$. Scatter $\sum_{p\nmid q}\sum_{j\le L^4}(-1)^{j-1}w_p^j[p^j]/j$ in unit algebra; FFT, exponentiate, invert. Chirp $2ij=i^2+j^2-(i-j)^2$ gives sorted padded axis FFTs. Add $O(\ln q)$ nonunit factors by DP. Since $|w_p|<1/2$, tails are $e^{-\Omega(L^4)}$; amplification $e^{O(L+D)}$ permits $L^3$ bits. Per-mode cost $(q+B)L^{O(1)}$. Alternatively use raw progression $y=a_0+Qn$, $Q=R_x/b$, $0\le a_0<Q$, independent of partner and high options; handle each sign. In band h let $P_x$ count R-smooth partners of x. Sides share a mode set size $O(A^2/h)L^{O(1)}$ by the shear. Use common tilt $\alpha_{X_F}$ throughout; width and tail bounds are unchanged. For fixed x, mode k and a required set of at most two primes, form a polynomial in z with coefficient n $y^{-\alpha+it_k}$ for supported y with all hits, else zero. Scan $y\le4X_F$ per x with batch gcd/routing into the $B^2L^{O(1)}$ arrays. For partner $h'=|\Delta|$, moments mod $q=Qbh'$ are reductions mod $z^{bh'}-1$: index coefficients by n modulo $bh'$ then restore $a_0$.

Scale rounded real/imag by $2^{l^2}$ in $\mathbb Z/2^{l^3}$, $l=\lceil L\rceil$. Binomial sums recover signed values $<2^{l^3-1}$; error $2^{-L^2}$ per entry negligible. Packed FFT convolution (sorted butterflies, $O(L^3+\ln(\deg+2))$ bits per coefficient) and reversed-series Newton division compute monic remainder trees in $(1+X_F/Q+\sum_{h'}bh')L^{O(1)}$ per depth, lower degrees summed. Minimum penalty loses tail factor $(1-e^{-\Omega(L^4)})^{-1}$ and twice error, total $o(1)$. Below one yields checked orders. Merge-sort records on tapes; two nearest-first stacks/tape simulate at constant overhead, read LSB-first, push MSB-first, clear before haltList.

Uniform for $K\in[0,8.92]$, residual partials divided by $H/D,H$ tend respectively to $1-\sum U_i^0/(3b_*)=-1,3a_*$. Integrating implicit slope gives $kD(q_{8.92}-q_0)\to8.92k/(3a_*)<2.7603$. Eventually $.718<\mu<.71815,a_H<1.54721,\beta<.77361$. With $m^{d-2}/N=1+o(1)$ there are $\le m^2S^{3.10}$ scalar choices and $<S^{.121}$ band primes.

Per ℓ $m^2L^{O(1)}$ origins. Saddle cache $A^2B^3L^{O(1)}$ handles each point and up to two hits. The origin loop visits $A^4$ pairs with $B^4L^{O(1)}$ prime/slope tuples (pure/count terms smaller). DH overhead $4a_H+4\beta+.121-2\epsilon\mu^2<9.7$.

Initial scalar moments cost $mS^{O(1)}$ since $q=mS^{O(1)}$. For h-band pairs, $P\ll m^2A^2$, modes $O(A^2/h)L^{O(1)}$, and $Q_h\le A^2hS^{-.615}$ give total $m^2A^{2+2\omega}B_sS^{-.615}L^{O(1)}$ by the per-mode matrix cost and $h\le A^2$. Per v issue pair/mode/allocation-group keys indexed by v mod P, at most $Q_h(A^2/h)B^2L^{O(1)}$ per band. Sort-lookup entries, multiply phase, cell weight and $A_0(v)$ using cached scalars/divisor lists. Total $m^2S^{3.10}A^4B^2B_sS^{-.615}L^{O(1)}$; singleton and pure queries cheaper.

Ordinary high stages fix v; options/marks/labels/modes, R tests and modulus degrees cost additive $S^{O(1)}$. Per x/band/mode compare $P_x$ full q tables against shared scan/hit polynomials, leading $P_xQbh$ vs $B^2X_F/Q$, min $\le B\sqrt{P_xX_Fbh}$. Sum $\sum\sqrt{P_x}\le\sqrt{N_RQ_h}\le A^2\sqrt h S^{-.461}$ and $A^2/h$ modes, yielding $B\sqrt{X_F}A^{4.5}B_sS^{-.461}L^{O(1)}$. Singleton $P_x=h=1$ cheaper. DH excesses $7.616a_H+.121-.615-2\epsilon\mu^2$, $3.10+4a_H+2\beta+.121-.615-2\epsilon\mu^2$, and $4.5a_H+\beta+.121-.461+((4+\epsilon)a_H-\epsilon\mu^2+.155\beta)/2$ fit 11.486 at worst endpoints $-.19,-.19,1.81$ up to o(1).

Splitting costs $e^{(1.415+o(1))T}$. At fixed u, $\partial_H(\sigma_H(Du)/D)=(D'/D)J/D-(\partial_HJ)/D=O(1)$ since $J=O(D)$ and $\theta=4.0/D$. Hence $q_0'=O(1/H)$ and $q_0 T$ eventually increases. Monotonicity, $\ln N\le L_n$ and recursion fit $14.25DH$.

## Bounded-order split

Given even $M_*$ and $(p-1)/\gcd(p-1,M_*)\le I$, test $\gcd(z,N)$; for units put $w=z^{M_*}$, $b=\lceil\sqrt I\rceil$. Evaluate $\prod_{0\le i<b}(X-w^i)$ at $w^{jb}$, $1\le j\le b$, mod N by the tree below. The order bound gives a block gcd $>1$. Scan its differences, splitting or finding $M_z=M_*k_z$ killing z, $k_z=jb-i$. For $M_z=2^tv_z$ odd part $v_z$, gcd tests of $z^{2^jv_z}-1$ split or give common two-orders across primes (odd prime-power kernels). If the $v_2(p-1)$ differ, take q=p maximal, $\chi=(\cdot/q)$. Common two-orders miss the max, so $\chi=+1$ on tested units. Otherwise choose q the product of two distinct factors and $\chi$ the product of agreeing Legendre signs. These q are analytical; loop through dyadic scales up to $\ln N$. Radical evaluations reduce to each q constituent, with CRT for character sums.

Multiply degree-s polynomials by integer lift and radix-two FFTs of length $O(s)$. Approximate twiddles by rational series; route $O(s)$ butterflies per level by sorting. Errors grow by fixed powers of sN. Since $s=O(\sqrt I)$, poly(n) precision permits exact rounding. Reversed monic division uses Newton inversion. Product/remainder tree levels have degree sum $O(\sqrt I)$, costing $\sqrt I\mathrm{poly}(n)$ tape steps.

For dyadic $L\le\ln q<2L$ put $K=\lfloor\sqrt L\rfloor$, $u=\lfloor\sqrt L/(100\log_2 L)\rfloor$, $X=q^{1/3}$, $Y=\lfloor X^{1/u}\rfloor$. Use $Y_*=2^{\lceil2000\sqrt L\log_2 L\rceil}\ge Y$ for tests. For $q_i=-1$ and first K primes, their absolute product P has $\ln P=(1/2+o(1))\sqrt L\ln L$. Trial-divide first through $2^{\lceil10000\sqrt{n+2}\log_2(n+2)\rceil}$ capped at $N-1$, making short test norms coprime to N.

Let v be the odd part of $M_*\prod_i k_{q_i}$ and $\zeta=q_*^v$ have maximal two-order $2^r$. Lift $q_i^v=\zeta^{m_i}$ bitwise, testing signs at each isolating power for mixed signs and a split. For $i\ne *$, $\delta_i=m_i\bmod2$, $d_i=q_iq_*^{\delta_i}$ has root $d_i^{(v+1)/2}\zeta^{-(m_i+\delta_i)/2}$ mod N. Independent squareclasses give compatible radicals (remove repeated primes) for quadratic $F_b$ and biquadratic $E_{b,c}$. Conjugate sums put 2 or 4 times their integers in the radical span; invert these denominators. Discriminant bounds are $4P,256P^3$.

Enumerate closed ideal Hermite bases of determinant $\le Z$, the rounded $\sqrt{4P}Y_*$ or $(256P^3)^4$ in degrees 2,4. Use characteristic polynomials and Hermite reduction on the 256 quarter-radical residue classes for integral bases. Imaginary norm ellipses enumerate generators and units in $\mathrm{poly}(Z,D)$.

For real D remove content. Closure gives $I(a,b)=a\mathbb Z+(b+\sqrt D)\mathbb Z/2$. Multiply by $\rho=(\sqrt D-b)/(2a)$ to obtain $I(a',-b)$, $a'=|D-b^2|/(4a)$. Center b mod $2a$ for $a>\sqrt D$ to shrink fourfold. Otherwise normalize $\sqrt D-2a<b<\sqrt D$. If $2a>\sqrt D+b$, then $|b|<\sqrt D$ and $2a'<\sqrt D-|b|$, so the next step yields $0<\sqrt D-b'<2a'<\sqrt D+b'$. Work is $O(1+\ln Z)$ steps.

Among reduced pairs use the same map with $b'\equiv-b\bmod2a'$ below $\sqrt D$. Since $\sqrt D-b<2a'<\sqrt D+b$, we have $a'<\sqrt D$ and $b'=-b+2ja'$ with $j\ge1$, hence $2a'\le b'+b< b'+\sqrt D$. Invert with b in $(\sqrt D-2a',\sqrt D)$ of class $-b'$, recovering a. This permutes at most D pairs. Invert the cycle multiplier from reduced $O_F$ to obtain $\varepsilon>1$ in embedding 1.

Scale generator $\gamma$ by the unit to first embedding in $(0,1)$. A backward multiplier $\rho_-\in(0,1)$ cannot bring it above 1: else $|\sigma_2\gamma|<(\sqrt D+b_-)/2$ by norm a and $\sigma_1\gamma>\rho_-$. Write its predecessor $a_-s+t(b_-+\sqrt D)/2$, so $\gamma=at+s(\sqrt D-b_-)/2$. The embedding inequalities give $|s|<2$. The case $s=0$ is integral in embedding 1, and $s=1,-1$ force $t\le0,t\ge1$ respectively, violating the second bound. The multiplier gap thus forces a visit to 1, certifying generation and units modulo sign. Undo multipliers/content. Their $\le D+O(1+\ln Z)$ products use polynomial bits.

For biquadratic J compute $(J\tau_i(J))\cap O_{F_i}$ for the fixing involutions. If $J=(\beta)$ contraction gives $(N_{E/F_i}\beta)$ of norm $a=NJ$. Require the norm matches and recover quadratic generators $\gamma_i$. A real subfield unit norms to its square there and $\pm1$ elsewhere. Multiplying by them makes real norms $\pm\gamma_i,\pm\gamma_i\varepsilon_i$ simultaneously. Per imaginary field enumerate $\gamma_i$ times its finite units. For norm choices $\delta_i$, root $\pm\delta_1\delta_2\delta_3/a$ since $\prod_iN_{E/F_i}\beta=\beta^2 N_{E/\mathbb Q}\beta$. For $J=O_E$ this lists unit cosets.

To root $u+v\sqrt d$, if $v=0$ root u or $u/d$. Else root $u^2-dv^2$ below, per root s take $x^2=(u+s)/2$, $y=v/(2x)$, and verify. Verify roots and generated ideals. Test order/gcd on integers through $Y_*$, generators found, quadratic units and biquadratic unit coset reps. Other costs polynomial in cutoffs, discriminants and $\ln N$.

In K choose inverse-class representative b of norm $\le\sqrt{D_K}$ by Minkowski. Define the sign of q-coprime a by the tested generator of ab; unit tests make well-defined. Multiplicativity reduces to the principal ratio $b_1b_2/b_{12}$, integral after multiplying by $N b_{12}$ with norm $\le D_K^{([K:\mathbb Q]+1)/2}$. For $F\subset E$ clear $b_F O_E/b_E$ by $N b_E$ at norm cost $\le D_F D_E^{3/2}$. These and rational factors fit cutoffs since $\ln Y>12\ln P$ eventually. $\ln Z_E\le(6+o(1))\sqrt{n\ln2}\ln n$ places $Z_E$ below remaining prime factors. Compatible radicals give compatible evaluations; sign zero at excluded primes.

For $r\nmid Pq$, radical signs g give split labels $g^\perp$. If $\chi(r)=1$ the split signs agree and are $(-1)^{b\cdot w}$ there: split ideals extend to pairs with one common ideal in the compositum, and three signs multiply to $\chi(r)$. For norm $r^j$ the Walsh coefficients are nonnegative: with $\chi(r)=1$ put $(j+1)/2$ at w and w+g for odd j, or $(j+2)/2,j/2$ at 0,g for even j. With $\chi(r)=-1$ use zero for odd j and value at 0 or g giving inert sign $(-1)^{j/2}$ for even j. Tests ensure zero coefficient at least 1 for $r\le Y$. Products convolve with mass at most divisor count. Orthogonality minus the b=0 term bounds the averaged field sum below by $\Psi_{Pq}(X,Y)-X(1+\ln X)/(2^K-1)$. Products of u primes in $(Y/2,Y]$ give $\Psi_{Pq}\ge X/[2(3\ln X)^u]$ by PNT and $u!\le u^u$. Since $u\ln(3\ln X)\sim(\ln2)\sqrt L/100$ and $K\ln2\sim(\ln2)\sqrt L$, this is $Xe^{-O(\sqrt L)}$ after subtraction.

Let $S_F(W)$ sum signs of integral F-ideals of norm $\le W$ before exclusions. Fix the inverse representative $\mathfrak b$ in each class, $N_b\le\sqrt D$, coprime to q. The ideals are $(\gamma)/\mathfrak b$ for $0\ne\gamma\in\mathfrak b$ modulo units and $|N\gamma|\le N_b W$. Their signs are $\chi(\gamma\bmod q)$ under radical map, zero if nonunit. Tested units and principal ratios above ensure well-defined multiplicative signs.

Use an imaginary half-open angular sector modulo units. In real F choose $\sigma_1\gamma>0$, $0\le t=\tfrac12\ln|\sigma_1\gamma/\sigma_2\gamma|<\ln\varepsilon_F$ for the fundamental unit. Split into $O(D^2)$ unit-length t-intervals by the $O(D)$ reduction multipliers of log size $O(\ln D)$. At left endpoint $t_0$ stretch by $(e^{-t_0},e^{t_0})$. The rays and norm hyperbola bound each region in radius $R=O(\sqrt{N_bW})$, with perimeter $O(R)$, as in the imaginary sector. Stretched norm-a ideal lattices have determinant $\asymp a\sqrt D$ and minimum $\gg\sqrt a$ by norms; reduced cell diameter is $O(\sqrt{Da})$. Tile by $O(\epsilon^{-2})$ squares, side $l\asymp\epsilon R$, $\epsilon=q^{-1/4000}$. Since $\epsilon l\gg\sqrt{DN_b}$, boundary cells lose $O(\epsilon W)$.

For $q^{.3}\le W\le q^{.4}$ average $\beta\omega$: $\beta\in O_F$ in ordinary embeddings $\le A_1=\epsilon l/(4\sqrt{N_b}B_1)$, $\omega\in\mathfrak b$ in stretched embeddings $\le\sqrt{N_b}B_1$, $B_1=q^{1/32}$. Counts are $\asymp A_1^2/\sqrt D,B_1^2/\sqrt D$. A nonunit beta lies in a kernel ideal of norm p, with $O(A_1^2/(p\sqrt D)+A_1/\sqrt p+1)$ points by reduced cells, negligible for $p\mid q$. Moves $O(\epsilon l)$ cost $O(\epsilon l^2/N_b)$ points. Omit zero at cost one.

Quotient multiplicities $\nu(z)$ for $(\gamma,\beta)$ have sum $O(A_1^2l^2/(DN_b))$. Collisions put $\gamma_1\beta_2-\gamma_2\beta_1$ in the intersection of $\mathfrak b$ and kernel, of norm $N_bq$, with norm $O(N_bWA_1^2)=o(N_bq)$. Thus products coincide. Swapping the two betas bounds collision energy by product energy. A nonzero product w has ≤ $\tau(|Nw|)^2$ choices of ideal $(\beta)$, each with $O(\ln q)$ possible unit associates: the ordinary box and integral nonzero norm bound the embedding logs, and regulator is bounded below. As $|Nw|<q^2$, $\sum\nu^2\ll q^{.006}\sum\nu$.

For $T(z)=\sum_\omega\chi(z+\omega)$ use its 16th moment. At p, $\omega$ fibres have spacing $\gg\sqrt{N_bp}$ by the intersection norm, size $O(B_1^2/p)$ for $p\le8B_1^2$ and injectivity above. Even residues at largest p require actual pairs, cost $O(qB_1^{16})$. Odd at every p costs $O(\sqrt q B_1^{32})$ by Weil and CRT. Even at small p gives $O(B_1^{32}/p^8)$ tuples by pairing fibres, each costing $O(p\sqrt{q/p})$. Thus $\sum|T|^{16}=O(q^{3/2})$. Unit beta rewrites the shifted sum with absolute bound $\sum\nu|T|$ divided by both shift counts. Hölder on $\sum\nu,\sum\nu^2,\sum|T|^{16}$ with powers $7/8,1/16,1/16$ gives
$$
 O((l^2/N_b)D^{1/16}\epsilon^{-3/8}B_1^{-15/8}W^{-1/8}q^{3/32+3/8000}).
$$
Its q exponent beyond $l^2/N_b$ is $\le-1/640$ for $D\le q^{1/200}$. Sum squares, intervals and $O(D)$ classes, with errors, yielding $S_F(W)=O(D^3Wq^{-1/4000})$. Excluding primes over P uses $O(4^K)$ Euler inclusion–exclusion terms dividing W by $\le P^2$, with sign coefficients bounded by one. The kernel already zeros one ideal over each $p\mid q$. Only other ideal over smaller p can have norm $\le X$. For $p\le q^{.02}$ include its exclusion since $X/(pP^2)\ge q^{.3}$; else its sum is $O((X/p)(1+\ln X))$ by the divisor count. Restricted bound $O(4^KD^3 Xq^{-1/4000})$, with $4^KD^3=q^{o(1)}$, contradicts the averaged lower bound. Use $e^{O(\sqrt L H)}$ tests. Short-factor products with $M_*$ use shifted additions; stream exponent bits at polynomial cost per bit.
