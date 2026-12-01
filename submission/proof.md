Time $O(\exp(kq_0(H_n)T_n+(C_{\rm deg}(ε_n)+1.66814)D_nH_n))$ is $2^{o(n/L(n)^γ)}$, with witness $2^{n/L(n)^γ}$.

Output 2 at 0, 1 at 1. AKS, evens and powers (exponents through n); verify splits, recurse to least prime, fallback trial.

Any large degree is usable. $T_d(2t-1)=1/2$ has d simple roots by the cosine formula and identical spacing estimates for either parity. A generator of $ℱ_{2^d}^\times$ has degree d and can be found in $e^{O(d)}$ time. Unit logs and squared order extraction apply to every totally real degree; the prefix geometric mean bound below holds for every d.

## Mixed norms

Set $L=\ln N,H=\ln L,D=(L/H)^{1/3},T=D^2H,S=e^{DH},η=\ln H/H,θ=.862/D$. Define $j(λ)=\int_θ^1e^{λ v}dv$, $J(λ)=\int_θ^1e^{λ v}dv/v$, $σ(u)=uλ-J(λ)$ for $j(λ)=u$. Fix $r=3$, $m_*=(2(r+2)/(3r^2))^{1/3},a_*=rm_*^2,b_*=a_*/2$, $k=2m_*$. For q put $μ=m_*q,a_H=a_*q^2,β=b_*q^2-K/D$, $U_F=(μ+a_H/μ)/β,U_R=μ/β$. Define $q_K$ as the unique q in $[1,1+η]$ solving
$$
 (2a_H-2β)H-[σ(DU_F)+σ(DU_R)]/D=KH/D.
$$
$q=q_{5.39015}$; trial for $H\le100$ or failed guards. Least integer d above dyadic $L^{-2}$ approximation to $D/μ+2+b_0$. Set $j=d-1$, $m=\lceil N^{1/(d-2)}\rceil$. Logs of dyadic $B,A,B_s,P_*,P_\sharp,I$ equal $(β DH,a_HDH,.15001\ln B,θ\ln B,.9\ln B,2.8725T)$ up to $O(1)$. Use $L_0=L+O(1)\ge L$, $\widetilde H_0=\ln L_0+O(L^{-2})$, $d_s=\lfloor\sqrt d\rfloor$, $P_0=∏_{p\le d_s}p$, $P_o=P_0/2$. For primes $ℓ\in[B_s^{.9},B_s]$ put $C=P_0ℓ$, $J_R=J^\circ=\{p:P_*<p\le B,p\neℓ\}$, $J_F=J^\circ\cup\{ℓ\}$. Trial to $\lceil\sqrt I\rceil$ makes all nonzero $e^{(μ+o(1))T}$ integers prime to remaining N.

Use $k_0=\lceil\widetilde H_0\rceil+1,G=L_0^{4000k_0}$ and $w=2^{-\lfloor\widetilde H_0\rfloor}$, $U=mA^2B^{4/k_0}G^2k_0^{2k_0}L_0^{200}$, monic $P=C_d(T_d(2t-1)-1/2)$, $C_d=2^{1-2d}$. Choose $ρ_0$ near an interior Chebyshev angle midpoint. Sort the $d+1$ roots including $ρ_0$, set $t_i=\min(i,d+2-i)$; $v_i=2^{\lfloor\log_2[t_i/(d^2\widetilde H_0^3)]\rfloor}\gg w$ (rational comparisons). At each root use $[\widehatρ_i+v_i,\widehatρ_i+1.1v_i]$, $[\widehatρ_i+2v_i,\widehatρ_i+2.1v_i]$, $|\widehatρ_i-ρ_i|\le w^3$. Choose window, prime $b\in(A/2,A]$, a uniformly ($\pi$).

Origin $(x_0,y_0)$ has independent Gaussian widths $mL_0^{-200}$ centered at $(ρ_0m,m)$ on residues $(1,0)\bmod C$, truncated at $L_0^2$ widths. Enumerate primitive origins. Write $t_*=x_0/y_0$, $r_x=y_0a-x_0b$, $Y_R=bm|a/b-ρ_0|$. Then $|a/b-t_*|\gg w$, $(r_x,C)=1$ and $b\mid y_0$ excludes R-smoothness since $b>B$.

Take $c=P_o3^h$, least $h\ge1$ with $c>12CC_d^{-1}UL_0^{152}$. Round lower coefficients of $cP$ mod C to constant 1 at small odd primes, monic irreducible mod 2 (enumerate), and c times d distinct linear factors mod ℓ. Subtract $CY$ times a degree-j interpolant of $C^{-1}y_0^{-1}f^{\rm pre}(o)\bmod N$. Descending inversion at primitive o gives nonconstant coefficients below $y_0$ and constant $O(m+N/y_0^j)=O(m)$, also in degrees $d-2,d-3$. Result $f^0$.

Set $f=f^0+CYg$ with isotropic width-U discrete Gaussian g on $K_j=\{g:g(o)\equiv0\pmod N\}$. Norm $O(dL^2U)$, hence perturbation on $[0,1]$ is $O(Cd^{3/2}L^2U)=O(cC_dL^{-149})$. Reduction, leading coefficient and primitivity persist; roots move $O(L^{-149}/d)$ with signs fixed on windows. Put $X_F=cA^d$, $X_R=mA$, $Y_F=cb^d|P(a/b)|$, so $\ln X_i=DU_i\ln B+O(DH)$.

Width excess $\ln(U/(mA^2))=O(D+H^2)=o(DH)$. PNT error $xe^{-c\sqrt{\ln x}}$ gives $u_i=j(λ_i)+o(1)$ and Euler log $J(λ_i)+o(1)$: partial summation error $\int_{\ln P_*}^∞ t^{O(1)}e^{-c\sqrt t/2}dt=o(1)$ since $(1-α)t=o(\sqrt t)$; squares, omissions and dyadic endpoints negligible. So $-\ln Z_i=σ(u_{Y_i})+½\lnφ''+o(H)$. For $ε=d-2-D/μ\in[b_0-o(1),b_0+1+o(1)]$, $\ln m=μ T-εμ^2DH+o(DH)$. Log excesses in DH units: F $(4+ε)a_H-εμ^2+.15001β+o(1)$, R $a_H-εμ^2+o(1)$, using $\ln c\le\ln m+2\ln A+.15001\ln B+O(D+H)$. Their sum $\le15.254393μ^2+o(1)$ divided by $3β$ ($σ'/H\to1/3$) plus both curvature prefactors gives density loss $<4.38988H$, repeat reserve $>1.00027H$, $A/B^2=e^{10.7803H+O(1)}$.

Writing $U_i^0$ at $q=1,K=0$, $\sum_iU_i^0=3a_*$. The saddle expansion uniformly for $q=1+O(η)$ is
$$
 σ(DU_i)/D=U_i[H/3+(2/3)\ln H+\ln(U_i^0/3)-1]+o(1).
$$
This follows from $j,J\sim e^λ/λ$. The residual endpoint signs are $-2a_*\ln H+O(1)$ and $a_*\ln H+O(1)$, with derivative $\asymp H$ since $U_i$ decrease while $a_H-β$ increases. Bisection with certified dyadic quadrature, series and derivative guards gives error $O(L^{-2})$ in polytime.

### Order certificate

Let $F=ℚ(θ)$. For $p\nmid b$ ideal valuations of $a-bθ$ minus $\min(0,v_{\mathfrak p}(θ))$ are nonnegative. Residue-degree sum is $v_p(f[x])$ by the field norm and primitive Gauss identity $v_p(c)+\sum_s\min(0,v_p(θ_s))=0$. For $p\mid b$ entries vanish (p>B, c,a units). A simple squarefree slope gives one degree-one ideal by Hensel; row 1 cancels offsets.

V comprises row 1, these roots and rational valuations of $r_x$; U projects centered F logs to sum zero. Let $b_ℓ$ indicate d F rows at ℓ. Integral $Vc'=-Eb_ℓ$ gives unit $γ=ℓ^E\prod_x(a-bθ)^{c'_x}$ with $\prod_xr_x^{c'_x}=\pm1$. Row 1 cancels centering and projection removes $ℓ^E$; $Uc'=0$ gives $γ=\pm1$. Unit c and root congruence specialize $θ$ to $x_0/y_0$ mod N, linear factors map to units $r_x/y_0$. Row 1 gives $ℓ^{2E}=1\bmod N$.

Full span gives rational valuation solutions and $U(\ker V)$ rank. Minors give integer $c^{(0)},E_0>0$ and kernel vectors with $O(r\ln(r+2))$ bits, $r\le1+(d+1)B$, log lengths $\le M=e^{L^{O(1)}r\ln(r+2)}$. Unit logs have absolute minimum: all $|σ(u)|<\sqrt2$ entails $|N(u^2-1)|<1$, $u=\pm1$. Packing bounds covolume below by $e^{-O(d\ln d)}$. Extendible partial Gram determinants exceed its square divided by $M^{O(d)}$, permitting guarded basis selection. Coordinates of $-Uc^{(0)}$ have denominators dividing index $\le e^{O(d\ln d)}M^{O(d)}$. Use Cramer and continued fractions, clear denominators and verify the order in $S^{O(1)}$.

### From verified orders to the splitter

Even order-lcm M has $S^{O(1)}$ bits. At the least prime $p\le\sqrt N$, all but $e^{O(H)}$ band primes are M-kernel elements. Tilt verified primes with probabilities $(1+ℓ^α)^{-1}$ to mean $\ln(p-1)$. For $u=\ln(p-1)/\ln B_s\in[cD,CD^2]$, PNT gives $e^λ/λ\sim u$, $λ=(1-α)\ln B_s\le(2/3+o(1))H$, variance $σ^2\asymp u\ln^2B_s$, third moment $O(u\ln^3B_s)$. Berry–Esseen gives $\gg1/H$ probability within $σ/H$ below mean, each product $\le p-1$ having mass $\le e^{-α(\ln(p-1)-σ/H)}$. Index $\le e^{(1/(3\cdot.15001b_*)+o(1))T}<I$, $b_*>.77359$. Split in $e^{(1.43625+o(1))T}$. Guard $I\le N$, $\ge B_s/(8\log_2B_s)$ orders checked split; else trial. Eventually.

## Existence of a rank-rich pair

Thorner–Zaman (arXiv:2208.11123v4, Thms. 2.6, 1.2): for primitive conductors and heights ≤Q, a strip $1-c/\ln Q$ is zero-free except possibly one simple real zero. Their count with real part >σ≥39/40 is $\le10^{88}(10^{421}Q^{99})^{1-σ}$.

### Local smoothness estimates

In field i set $X_0=X_i,J=J_i,u_Y=\ln Y/\ln B,u=\ln X_0/\ln B$. The $u_Y$ are $\asymp D$ and $\ln(Y/X_0)=O(D+H)$ per field. Put $Z_J(s)=∏_{p∈J}(1+p^{-s})$, $φ=\ln Z_J$. For $\ln Y/\ln B\asymp u$ define $α_Y$ by $-φ'(α_Y)=\ln Y$ and $λ_Y=(1-α_Y)\ln B$. Partial summation with prime number theorem gives
$$
 λ_Y=\ln(\ln Y/\ln B)+\ln\ln(\ln Y/\ln B)+O(1),\qquad
 (-1)^jφ^{(j)}(α_Y)\asymp_j u(\ln B)^j\quad(j\ge1).
$$
Indeed for $λ$ between 1 and $(\ln L)^2$ the leading sum for $-φ'(α)$ is $(\ln B)(e^λ-e^{λθ})/λ$; higher derivatives replace integrand $e^{λ v}$ by $v^{j-1}e^{λ v}$ on $v\in[θ,1]$. Omissions, squares or ℓ cost $O(LP_*^{-α}+P_*^{1-2α})$ in normalized derivatives. $1-α_Y=(1/3+o(1))\ln L/\ln B$.

For $S\subset J$ with $|S|=O(D)$ put
$$
 F(Y;S)={1\over2\pi}\int_{|t|\le1/\ln B}Y^{α_Y-1+it}
 Z_{J\setminus S}(α_Y+it)\,dt .
$$
Then
$$
 F(Y;S)={Y^{α_Y-1}Z_{J\setminus S}(α_Y)\over\sqrt{2\piφ''(α_Y)}}
 (1+κ_1(α_Y)+O(u^{-2})),\quad
 κ_1={φ^{(4)}\over8(φ'')^2}-{5(φ''')^2\over24(φ'')^3}.
$$
For $|t|\le (\ln u)/(\sqrt u\ln B)$ expand $φ$ to degree five with sixth-order remainder. Omitted factors: odd linear cancels; quadratic and cubic cross cost $O(P_*^{-1}+DP_*^{-2})=o(u^{-2})$. Odd terms integrate to zero and exponential degrees 4 and 6 give $κ_1$ by Gaussian moments. Higher even terms and remainders cost $O(u^{-2})$ by derivative bounds. Outside this range to $1/\ln B$, Euler cosine deficits give relative tail $e^{-c(\ln u)^2}$.

Differentiating the integral in $x=\ln Y$ gives $|\partial_x F|\ll F$, using $α'(x)=-1/φ''(α)$ and Gaussian bound. For differences in $\ln F(e^x;S)$ we can replace its smooth part by
$$
 S_1(x)=(α-1)x+φ(α)-\tfrac12\ln(2\piφ''(α))+\ln(1+κ_1(α))
$$
up to $O(u^{-2})$, since model omissions (≤2 primes) cost $o(u^{-2})$. Its derivatives satisfy
$$
 S_1'(x)=α-1+O(1/(u\ln B)),\qquad
 S_1''(x)=-φ''(α)^{-1}(1+O(u^{-1})).
$$
Use saddle and $φ^{(j)}$ bounds; $κ_1$ derivatives are smaller. For model omissions and $Y'\le Y$, $\ln Y'\asymp\ln Y$, bound (F(Y';S')/F(Y;S)) by $(Y/Y')^{1-α_Y}\exp(O(\ln(Y/Y')/(u\ln B)+u^{-2}))$. Use $Y_i(x)$ and $α_*=α_{X_0}$, and consequence for p,p'∈J distinct:
$$
 m_p=p^{α_*/2-1}F(Y_i(a)/p;\{p\})/F(Y_i(a);\varnothing),\quad
 c_p={m_p\ln p\over\sqrt{φ''(α_{Y_i(a)})}},\quad
 d_p=p^{α_*/2}m_p .
$$
Uniformly $m_p=p^{-α_*/2}(1+O(u^{-1}))$, $d_p=1+O(u^{-1})$, and
$$
 (pp')^{α_*/2-1}{F(Y_i(a)/(pp');\{p,p'\})\over F(Y_i(a);\varnothing)}
 =m_p m_{p'}-c_pc_{p'}+O((pp')^{-α_*/2}u^{-2}).
$$
The saddle changes by $O(D/(u(\ln B)^2))$ since $\ln(Y_i(a)/X_0)=O(D)$. Integrate $S_1''$ over the $\ln p$ by $\ln p'$ rectangle and exponentiate. Relative curvature change is $O(u^{-1})$.

Put $Q_{\max}=A^4B^3<B^{12}$, $T_*=2L^{800}$, $D_0=\exp(D^{3/4})$ and $ν_0=14H/\ln B$. Catalog primitive conductors $D_0<d_0\le Q_{\max}$ with zero of real part at least $1-ν_0$ up to height $T_*$. Apply it at $Q=Q_{\max}>T_*$, $σ=1-1.01ν_0$, giving $<L^{17000}$ since $1.01(14)(12)(99)<17000$. Let $J_m$ be their divisors in $J^\circ$ above $D_0^{.1}$; $|J_m|<L^{17001}$. Call ℓ good if no catalogued conductor is divisible by it. Each contains $O(1)$ primes from ℓ band.

Sum squarefree products from $J\setminus S$ in a reduced class mod Q, weighted by $QW(m)=QS_0^{-1}e^{-\pi(m-Y)^2/S_0^2}$. For $Q\le Q_{\max}$, $w^{-2.8}\le R=Y/S_0\le L^{350}$, and $O(L^{-3})$ suffix cancellation for large inducing conductors, it sums to
$$
 {Q\overϕ(Q)} F(Y;S\cup(J\cap{\rm supp}Q))
 (1+O(R^{-2}+e^{-cD/H^2})).
\tag{A}
$$
For $|S|=O(D)$ and $|\ln(Y/X_0)|\le10\ln B$, cut logs at .29/.31 (tail $O(Re^{-.15R^2})$). Convolve $[-.3,.3]$ with unit bump $e^{-(.01-v^2)^{-2}}$ on $|v|<.1$ rescaled to width .01. Cauchy at quarter boundary distance bounds cutoff derivatives $C^k k^{3k/2}$. For $|t|\le1$ parity gives Mellin $Y^{α-1+it}(1+O(R^{-2}))$. Radius $1/(4R)$ gives Gaussian derivative L¹ $C^k k!R^k$; with cutoff, integration at orders 0,2 gives Mellin L¹ $O(RY^{α-1})$, order $\asymp(|t|/R)^{2/3}$ gives tail $O(Y^{α-1}e^{-cR^{.6}})$ beyond $R^2$.

For nonprincipal nonexceptional primitive characters at $|t|\le R^2$, prime sums $∑_{x<p\le B}χ(p)p^{-α-it}=O(L^{-4})$ uniformly for $x\ge P_\sharp$. For conductors at most $D_0$, the simultaneous strip to height $2D_0$ has width $\gg D^{-3/4}\gg4ν_0=ν$, and $P_0<D_0^{.01}$ since $\ln P_0=O(\sqrt D)$. For others use $ν_0$. In both $α\ge1-ν/2$. The truncated Perron bound for the log-weighted sum on ((x,B]) is, with $H_P=L^{10}$,
$$
 \ll {\ln(d_0(|t|+H_P+4)/ν)\overν}
 (x^{1-α-ν/2}\ln(H_P\ln B)+B^{1-α}(\ln B)^2/H_P)+P_\sharp^{-.4}.
$$
Shift $-L'/L$ to $1-ν/2$ at height $H_P$ about t. Borel–Carathéodory/Cauchy on disks of radii $3ν/2,5ν/4$ about $1+ν/2+iτ$ give log/$ν$. Endpoints cancel the kernel pole; use half-integers. Prime powers cost $O(P_\sharp^{-.4})$, shift $L^{-5.2}$ or less, giving $O(L^{-4})$ after Abel. The pole/exception is outside for $|t|>L^{50}/\ln B$. Below use explicit formula at height $\asymp D_0$ off zeros, densities 1 or $-x^{β-1}$. Near zero the endpoint quotient is $O(x_2^{\Reρ}\ln x_2)$. Other errors $x(e^{-Ω(D^{1/4})}+D_0^{-1}){\rm poly}(\ln D_0,\ln x)=O(xL^{-190})$.

At $|t|\le L^{50}/\ln B$ the Euler deficit is $\gg u/λ_Y^2$ outside principal window and throughout for exception. On $\ln p/\ln B\in[1-1/λ_Y,1]$ the densities give sine-squared and cosine-squared half-phases, since $1+x^{β-1}\cos(t\ln x)\ge(1+\cos)/2$. Small phase keeps cosine positive; principal outside window here has $|t|\ln B\ge1$. Periods or distance to nearest zero give $\ggλ_Y^{-3}$ before $e^{λ_Y-1}$. Mellin is $O(Y^{α-1})$ there; above, cancellation deficit $\gg u$ absorbs $O(R)$.

Write $𝒫$ for allowed primes coprime to Q, in increasing order, and $w_χ(m)=χ(m)m^{-α-it}$. A group is a squarefree product $a>Q$ with $a/p_{\max}(a)\le Q$, hence $a\le QB$. Two shortest successive groups are uniquely specified by groups $a,b$ with $\max a<\min b$ (prime indices). Remainder uses indices after $\max b$. Products without two crossings are $\le Q^2B^2<Ye^{-.31}$, so vanish in cutoff Mellin integral.

Sum the group pairs with $\max b\le j$ as $G_χ(j)$. Each lies at its unique binary index-tree node separating $\max a$ from $\min b$. So $G_χ(j)=\sum_I X_{χ,I}Y_{χ,I,j}$, with j-cutoff only in Y. Per depth, absolute masses $x_{I,r}$ of a residue class sum to $\le V$ by disjoint index intervals and unique products, likewise for Y. Here
$$
 V=\sup_r∑_{Q<a\le QB,\ a≡r\bmod Q}a^{-α}\ll Q^{-α}L^{O(1)}B^{1-α}.
$$
This follows by bounding successive terms by $(kQ)^{-α}$ for $1\le k\le B$. Orthogonality gives $∑_{I,χ}|X_{χ,I}|^2\leϕ(Q)∑_{I,r}x_{I,r}^2\leϕ(Q)^2 V^2$, likewise Y. Cauchy–Schwarz and $O(\ln B)$ depths bound $\sum_χ|G_χ(j)|\llϕ(Q)^2 Q^{-2α}L^{O(1)}$ uniformly in j,t and exclusions.

Fix allowed list of $J_1$ primes after exclusions, common to all characters. For nonprincipal nonexceptional $χ$ the inducing character gives $O(1)$ upper-band suffix logs by uniform cancellation and omitted mass $O(LP_\sharp^{-α})$. Lower mass $\ll H e^{.9λ_Y}=o(D)$. $T_χ(j)=∏_{i>j}(1+w_χ(p_i))$ has $|T_χ(j)|\le K_0=\exp(C(1+H e^{.9λ_Y}))$ uniformly in $χ,j,t,Q,S$. Its adjacent difference has modulus $\le K_0p_{j+1}^{-α}$, independent of $χ$. Over these $χ$, Abel and triangle give
$$
\sum_χ|\sum_j(G_χ(j)-G_χ(j-1))T_χ(j)|
\le\sum_χ|G_χ(J_1)|+K_0∑_{j<J_1}p_{j+1}^{-α}\sum_χ|G_χ(j)|.
$$
Exclusions only decrease residue masses, uniformly in j. Abel gives collective bound $ϕ(Q)^2Q^{-2α}e^{o(D)}$. Orthogonality gives relative error $R\sqrt{φ''}Q^{2(1-α)}e^{o(D)}/Z_{𝒫}=e^{-Ω(D)}$ since all three log factors are $O(H)$ and $\ln Z_{𝒫}\asymp D$. Above $P_\sharp$, omissions from S or Q have tilt $e^{-Ω(D/H)}$. The sole exceptional lift and principal outside the central window lose $Ω(D/H^2)$ below $L^{50}/\ln B$, and $Ω(D)$ above it to $R^2$. Past $R^2$, $R^{.6}\gg\ln Q$. The central principal keeps exact exclusions $S\cup(J\cap{\rm supp}Q)$ and its $O(R^{-2})$ Mellin error is relative by the central absolute-mass bound. Mesh interpolation verifies the suffix hypothesis.

For reduced r mod Q, $Y>S_0>e^{.62} QB$, and $0<α\le1$, the normalized Gaussian sum ≤ a constant times
$$
 (YQB/S_0)^{1-α}Y^{α-1}Z_{J\setminus S'}(α)+e^{-.15(Y/S_0)^2}.
\tag{B}
$$
In $[e^{-.31}Y,e^{.31}Y]$ take shortest ascending prefix reaching $e^{.31}YQ/S_0$ (overshoot $\le B$). Remainder m belongs to $[e^{-.62}S_0/(QB),S_0/Q]$. Fixed m the prefix is in one Q-class and Gaussian spacing $mQ/S_0\le1$, giving normalized mass $O(1/m)\ll(S_0/(QB))^{α-1}m^{-α}$. Sum Euler weights; exterior gives tail. Divide fixed squarefree supported gcd in nonunit classes (else zero); scaling Y,S_0,Q preserves $QB/S_0$ and first bound, with smaller support.

### Uniform affine two-observation means

$K_k$ has $L_o=y_0X-x_0Y$ times monomials and $G_k(o)=N$, lengths $O(m)$ for $k=j,j-1,j-2$. Subtract $(g(o)/N)G_k$ and divide by primitive $L_o$. At primitive x evaluation is onto, kernel $L_x=bX-aY$ times forms; its second evaluation runs through $Δ=ba'-ab'$ times integers. Origin congruence preserves images by adding $L_xL_{x'}H$ (one factor for singleton), prescribing $H(o)$ as $r_x,r_{x'}$ are units mod N. Unimodular completion of x gives $x'≡v_xx\bmod|Δ|$ with unit $v_x$, so $g(x')≡v_x^jg(x)$. Raw steps $Cb,Cb'|Δ|$, kernels $L_xK_{j-1}$ or $L_xL_{x'}K_{j-2}$. Reduction of $K_k$ mod $p\nmid N$ is onto by adjustment using p times an interpolant. Labels at observations use raw values; off-slope ranks use vanishers, jets interpolation.

For $p>G$ except ℓ forbid finite-origin or degree-$k_0-1$ annihilator slope with $λ_1<p^{1/k_0-1/k_0^2}$. Determinant p by constant coefficient; $(3p^{1/k_0-1/k_0^2})^{k_0}$ bounds short forms, each nonzero mod p with $<k_0$ roots. Shape fraction $\le L^3p^{-1/k_0}$. Enumerate coefficient/residue box $B^3L^{O(1)}$, $(\sum c_i^2)^{k_0^2}<p^{2(k_0-1)}$. Minkowski $\prodλ_i\le k_0^{k_0/2}p$ by inscribed cube gives k_0 independent forms $O(k_0^{k_0/2}p^{2/k_0})$.

In kernel $\prod L_xK_s$, observed constraints use raw values. For remaining large labels multiply one short degree-$k_0-1$ form per prime with monomials spanning degree $s-1$ over R, length $L^{O(1)}k_0^{k_0}B^{4/k_0}$. Multiply by $L_o$ and add $G_s+L_oH$: CRT chooses H values $-G_s/L_o$ at good slopes, then reduce H in parallelepiped of independent short products. Multiply by small label product $\le G^2$ and observation vanishers. Scaled generators length $mA^2k_0^{k_0}B^{4/k_0}G^2L^{O(1)}/U\ll L^{-6}$ ($O(d^3)$ overhead), enough by real span. After scalar fixing use products in H without lift; stop at $2k_0+1$ coordinates, degree $\ge2(k_0-1)$ after two observations. Pure jets use $B^2$ without vanishers. R kernels unchanged; $c/U$ preserves clean width ratios.

Raw M on lattice $Λ$ has kernel K and image Γ, ${\rm covol}Λ={\rm covol}(K){\rm covol}(Γ)/\sqrt{\det(MM^\top)}$. Poisson on translated K gives normalized mass ${\rm covol}(Γ)g(y)/I_K$, where g is projected density and $I_K$ label index (discard incompatible fibers). Short labelled generators give dual minimum $\gg L^6$; counts to radius t $\le(1+2t/L^6)^{O(d)}$ by packing, relative error $e^{-Ω(L^6)}$. Divide by pure label mass $1/I_0$ since $[Γ:Γ_R]=I_0/I_K$. For correlated laws apply precision square root to free space and transport M inversely. Scalar/high prefix kernels use monomials times vanishers with precision scale $(m/U)^2$, same bound.

F shift $O(Cmdb^d)$ is relatively exp-small. Rows $(1,t,\ldots,t^j)$ in units $Cb^d$ give widths $CUb^d,CUb'^d|Δ|/(bb')$ up to polynomials. R rows $(-1,t)$ give $bmL^{-200},b'mL^{-200}|Δ|/(bb')$, steps $C,C|Δ|$. Rational label mass $(p-1)/p^2$ comes from unit $y_0$ and required $x_0$; no R ℓ label.

Let $Q_i(x)$ multiply prescribed root primes hitting x, plus fixed ℓ for F on an ℓ hit. With $F_i$ the scalar function for $J_i$, put
$$
 Z_F={Cb\overϕ(Cb)}F_F(Y_F;\{ℓ\}),\quad
 Z_R={C\overϕ(C)}F_R(Y_R;\varnothing),\quad
 Φ_i={F_i(Y_i/Q_i;J_i\cap{\rm supp}Q_i)\over F_i(Y_i;\varnothing)}.
$$
In $Φ_R$ also multiply over prescribed missed primes p by $V_p=p(1-h_p)/(p-1)$, with $h_p=p^{-1}F_R(Y/p;S\cup\{p\})/F_R(Y;S)$ after hit division and omissions. Each $V_p=1+O(p^{-1+o(1)})$.

Let $E_i(x)$ test squarefree $J_i$-smoothness and $R_i$ fix labels. With label product $P_{\rm lab}$, clean points forbid flags in $CbP_{\rm lab}$, clean pairs in $Cbb'|Δ|P_{\rm lab}$ and require $b\ne b'$, gap $\ge L^{-80}$. Set $ε=L^{-2}+L^{.00001}∑_{\rm shared}p^{-1}1_{p^2\midΔ}+L^{.000005}[(H/D)^2∑_{\rm residual}p^{-1}+(∑_{p\in𝒫}1/p)^2]$. Residual $p\midΔ$ excludes forced hits/R labels; $𝒫$ adds labelled primes. Both use $P_*<p\le L^4$. For $C_L=L^{3.65}$ and distinct pairs,
$$
\begin{array}{ll}
\Pr(E_i(x)\mid R_i)\le C_LZ_iΦ_i,&
\Pr(E_i(x)E_i(x')\mid R_i)\le C_L^2 Z_iZ_i'Φ_iΦ_i',\\
\Pr(E_i(x)\mid R_i)=(1\pmε)Z_iΦ_i&\text{at a clean point},\\
\Pr(E_i(x)E_i(x')\mid R_i)=(1\pmε) Z_iZ_i'Φ_iΦ_i'γ&\text{at a clean pair}.
\end{array}\tag{C}
$$
Here
$$
 γ=∏_{d_s<p\le P_*,\ p\midΔ,\ p\neℓ}p/(p-1).
$$
Mertens: $γ\ll\ln P_*/\ln d_s=O(1)$.
Intersect labels first. F step gains p at single hit or first shared hit, none at misses (off-slope rank in kernel); R labels mix unit $y_0$ slices, both steps gain p. ℓ already in C.

Poisson mass on smooth fibers is $∑_{y_1}q_1g_1∑_{y_2}q_2g_{2|1}$. For residue a mod q, $g=(a,q)$ must be squarefree supported; divide $(a,Y,S_0,q)$ by g and omit its primes. This preserves $qg_j,Y/S_0$, with reduced residue even for prime powers. Apply (A) at moving $Y_2(y_1)$; regression shift $\le L^2 S_{2,marg}=O(L^{-120}Y_2)$ on box. Freeze only its saddle factor by log derivative. Write raw outputs as $a_1+q_1t,a_2+q_2(vt+hz)$, $h=|Δ|$, by primitive completion ($q_i=Cb_i$ for F, C for R). Label ranks depend on $t,z\bmod P_{\rm lab}$. Fix allowed z-slice and $t\bmod hP_{\rm lab}$. Inner residue modulo $q_2hP_{\rm lab}$ is fixed, so gcd/support and totient factors are constant; outer step divides $q_1hP_{\rm lab}$. Then a relative inner error $δ_a$ multiplies a nonnegative slice mass $w_a$, and $|∑_aδ_aw_a|\le(\sup|δ_a|)∑_aw_a$. Outer weight is a slice constant times its scalar Gaussian, with normalization ratio $1/(hP_{\rm lab})$ for the refined step; apply (A). Steps divide $Cbb'|Δ|P_{\rm lab}\le Q_{\max}$, so every quotient inherits the clean conductor test. Ratios $L^{130}<Y/S_0<L^{320}$ and log shifts $O(D+H)+7\ln B$ hold after division.

Forced shared bulk F p drops from second step if $p\parallelΔ$. R identity $b_1r_2-b_2r_1=Δ y_0$; after p division and fixing first quotient unit, the p−1 unit $y_0$ slices omit exactly the proportional second class when $p\parallelΔ$. For ℓ in F, $x'=vx+pz$ gives second quotient $v^d$ times first plus $\nabla f(vx)\cdot z\ne0\bmod p$ by simple root and independence. Hence exact fraction $(p-2)/(p-1)$ of first unit classes passes in both (uniform in unit slices by (A)); second totient gives $1-(p-1)^{-2}$. For $p^2\midΔ$ proportionality forces unit second, giving $p/(p-1)$ instead. Other hits divide/omit; ℓ base removed at ℓ hits up to the exp-small omitted-factor error.

On common contours put $H_j(p)=p^{-s_j}/(1+p^{-s_j})$; normalized integral equals $h_j=p^{-1}F(Y_j/p;S_j\cup\{p\})/F(Y_j;S_j)$ up to exp-small joins. For prescribed R miss unit progression atom is $p(1-H_j)/(p-1)$, integral $V_p$; F misses leave steps. For residual p, exact CRT choices: both miss (second unit progression factor $c_p=p/(p-1)$), or both hit (divide first and second, first mass $1/p$ from unchanged first step, second mass one). Thus tensor factor
$$
c_p(1-H_1)(1-H_2)+pH_1H_2[1+(c_p-1)1_{p^2\midΔ}].
$$
Linear integral $1+(p^2/(p-1))(h_1-1/p)(h_2-1/p)+O(p^{-2+o(1)})1_{p^2\midΔ}$. Since $h_j=p^{-1}(1+O(H/D))$ for $p\le L^{10}$, this yields the residual bound. Primes below support give γ, above B give $1+O(\ln|Δ|/B)$. CRT factors multiply on common contours up to exp-small joins. Changes $O(p^{-1+o(1)})$ ($O(1/p)$ for $p\le L^4$); normalized contour mass $O(1)$. The ≥2-prime remainder is at most the squared sum in $ε$ using $O(D)$ primes, and $p>L^4$ gives $O(DL^{-4+o(1)})$. Forced shared quadratic losses fit $ε$ as above, proving clean (C).

Nonclean (B) survives gcd division. Width and step factors $Δ/(bb')$ and $Δ$, label product $\le B^2$, give $YQB/S_0\le L^{O(1)}CA^3B^3$ (R lacks b, $CA^2B^3$), hence $S_0/(QB)\to∞$. Relative loss $(YQB/S_0)^{1-α}\sqrt{φ''}$ has H-exponent $(6+3.18)/3+.5+o(1)<3.65$ in F, $(4+3.18)/3+.5+o(1)<3$ in R by $a_H/β\to2$, $\ln C\le(.18β+o(1))DH$, $λ/H\to1/3$. Repeats use singleton.

### Concentration after centering

Put $u=\max u_i$. Poisson makes F labels uniform on primitive origins in (D). Clean R contributes $ρ_s$; exceptional and signed uppers stay positive.

Layout sizes $\asymp A/\ln A,Av_i$ by denominator/window. Given b, slopes fix a mod hQ for squarefree $h\le L^8$ supported on $d_s<p\le P_*,p\neℓ$ and Q of $\le2$ J-primes. Class mean is full mean over hQ, error $O(\|f\|_{\rm sc}E_B/(hQ))$, $E_B=L^{-.66671}$, scaled norm bounds $|f|+(Av_i/L)|\partial_a f|$. Block loss $O(LhQ/(Aw))=O(L^{-1.08})$ by guard. Geometry and $|\partial_{\ln Y}F|\ll F$ bound scaled log, hit/miss and product derivatives by $O(d/(Av_i))$ per type.

For roots outside $J_m$ use $z_p(a)=p^{α_*/2}1_{a/b=r\bmod p}$ in coordinate $(i,p,r)$. Let L(a) be $\ln|a/b-ρ_{i,s}|+\ln(b/A)$ minus its mean $\overline L_{i,s}$ under $\pi$, at Chebyshev F roots and $ρ_{R,1}=ρ_0$. Put $r=(1,z,L)$, $W=\pi/(Z_1Z_2)$, $C_*=\sum W1_{E_1E_2}$, $H_*=\sum W1_{E_1E_2}rr^\top$ before deletions. Model $U_a$ uses outer product of $(1,m_p,L)$, diagonal $d_p$ on roots and exact two-prime same-field ratio above. Distinct same-prime entries retain outer products. Put $U_*=\sum\pi U_a$.

Shift to common per-field $α_*$, distance $O(1/(D\ln B))$ for log shifts $O(\ln B)$. Joins $|t|=1/\ln B$ have weight change $e^{O(1/D)}$, cosine loss $e^{-Ω(D)}$. Symmetric $O(L^2)$ Gauss nodes on intervals $\ll1/\ln B$ give error $e^{-Ω(L^2)}$ by Taylor on analytic disks of bound $e^{O(L+D)}$. Each omitted p contributes $p^{α_*/2-s}/(1+p^{-s})$ at node s; $Y^{s-1}Z_J(s)/F(Y;\varnothing)$ depends on a,s. Thus $U_*$ has polynomially many label products (field tensor nodes, log/diagonal factors); squaring stays polynomial. Entry error $O(L^{-10}M_{αβ})$ fits class and rank by root/log scales.

Except distinct same-p roots set
$$
 M_{αβ}=M_α M_β,\quad
 M_0=1, M_{(i,p,r)}=p^{-α_*/2}, M_{\rm \log}=1000H,
$$
with $M_{αα}=1$ for root diagonals. Exclude distinct roots at one prime. $Q_{ab}$ is prescribed prime product incl. intended ℓ; $R_0=L^{.3334}\sup_x(A^2Z_FZ_R)^{-1}$, $R_0B^2\ll L^{-.66687}$. Given labels:
$$
 𝔼[(H_*_{αβ}-C_* U_{*,αβ})^2\mid R_1,R_2]
 \ll M_{αβ}^2(E+R_0 Q_{αβ}),\;E=L^{-1.33338}.
 \tag{D}
$$
ℓ needs no conditioning; $C_*=1+o(1)$ w.p. $1-o(1)$.

Set $g=r_α r_β-U_{*,αβ}$ and $Π=Φ_1Φ_2$. Up to two hit-type primes $Q'\le B^2$ give mass $O(1/Q')$ and $|g|Π\ll Q'M_{αβ}$ except unintended ℓ hits. Charge $L^{.053}$/point. For $h=1$ or an h-class, an ℓ root fixes a slope mod $ℓ hQ'$ with $O(1+A^2/(ℓ hQ'))$ primitive points. Relative volume for d roots is $O(d(\ln A)/w(1/ℓ+hQ'/A^2))=e^{-Ω(DH)}$. Without unintended ℓ, $Π\gg1$ gives $g^2Π\ll(Q'M_{αβ})^2$. Write $M=M_{αβ}$.

Clean weight $Π_xΠ_{x'}γ^2ρ_2(1+O(ε))$. Given one point and type, primitive CRT counts yield conditional $O(1/t+Q'/(Aw))$ for added divisibility t: the partner a lies in one class modulo $Q't$ and an endpoint contributes one. For a shared labelled p, $t=p$ tests its second power; ≤2 such p give $O(P_*^{-2}+HQ'/(Aw))$ after the retained weights. For unlabelled p,q take $t=pq$, or p on the diagonal. Thus the squared sum averages $O((∑_{p>P_*}p^{-2})^2+∑_{p>P_*}p^{-3}+H^2Q'/(Aw))$. The linear sum averages $O((H/D)^2(P_*^{-1}+HQ'/(Aw)))$. Type mass $O(1/Q')$ cancels its weight. After the displayed contour multipliers these are $o(L^{-1.33338})$ since $P_*>L^{.66675}$ and $Q'/(Aw)\ll L^{-10.08}$.

Nonclean cost: type mass times $O(L^{13.3}M^2)$. Repeats use one density per field. In window i type mass $O(1/(dQ'))$, max $\pi\ll H/(A^2v_i)$. Thus $\sum\pi^2\ll H\sum_i1/v_i/(dA^2Q')=L^{1/3+o(1)}/(A^2Q')$. Intended ℓ enters $Q'$ ($\leℓ B$). Unintended ℓ adds exp-small using its primitive volume times $\pi_{\max}L^{.053}$. Hence repeat $O(M^2R_0Q_{αβ})$. Flagged b costs $C_L^2$; $e^{O(H)}$ denominators vs $\asymp A/\ln A$ per window give exp-small mass. Close slopes: shear/stretch transversely by $L^{80}$, giving an $O(A)$ box and determinant $L^{80}Q'$. Reduced-basis volume $O((\ln A)/w(L^{-80}+Q'/A^2))$. Equal b exp-small. Else $(d_0,P_{\rm lab})\le D_0^{.2}$, $P_0<D_0^{.01}$, so flags need $s=d_0/(d_0,P_0P_{\rm lab})>D_0^{.79}$ dividing Δ. With $s'=s/(s,Q')>D_0^{.59}$, CRT index $s'Q'$ gives $O(1+A^2/(s'Q'))$ primitive points (collinear if $λ_2>\sqrt2A$, else reduced basis). Relative $O((\ln A)/w(1/s'+Q'/A^2))$ per flag makes all exceptions $o(E/L^{13.3})$.

Clean main term: $ρ_2$ times the double sum of $\pi\pi' g g'ΠΠ'γ^2$. Extend over exceptional pairs using $γ=O(1)$ and small volumes. Expand $γ^2=\sum_hη(h)1_{h\midΔ}$ for squarefree h of $d_s<p\le P_*,p\neℓ$, $η(p)=(2p-1)/(p-1)^2$. For $h>L^8$ use shortest divisor prefix $h_0\in(L^8,L^8P_*]$; lattice count gives relative $O((\ln A)/w(1/h_0+B^2/A^2))$. Tail $o(E_B^2)$ since $\ln A/w<L^2$ and $\prod(1+η)=O(1)$.

For $h\le L^8$ in one slope class omit unintended ℓ hits at cost $o(ME_B/h)$. Product $r_α r_βΠ$ uses required hits, with prescribed ratios defining $U_a$ on those progressions. For $Π$ alone the R label partition has $(1-1/p)V_p+h_p=1$ per prime. Two-prime interactions are $O(P_*^{-2+o(1)})$: on a common contour Euler include/omit terms differ only by double corrections, each factor $O(p^{-1+o(1)})$. F misses do not change steps and its rare hits cost $O(P_*^{-1+o(1)})=o(E_B)$. Means are $h^{-1}(U_{*,αβ}+O(ME_B))$ and $h^{-1}(1+O(E_B))$. Hence $|∑_{a/b≡r\bmod h}\pi gΠ|\ll ME_B/h$.

Weighted class squares cost $O(M^2E_B^2)$, using ≤h classes and $\sum_hη(h)/h=O(1)$. Dividing by $M^2$, clean errors, repeats, centered blocks/tail, primitive-origin and exceptions cost resp. $o(E),O(R_0Q_{αβ}),O(E_B^2),o(E)$ uniformly before label weights, giving (D). Unlabelled mean $1+o(1)$, variance $O(∑_{p>d_s}p^{-2})+o(1)$ from nontrivial γ terms give concentration.

### Rank after deletions

Set $P_c=2^{\lfloor(\log_2 B)/\widetilde H_0^2\rfloor}$. Let $μ(F)=∑_{(i,p,r)∈F}p^{-α_*}$ and $w_i=(p^{-α_*/2}\ln p)_{F_i\setminus J_m}$. CRT gives two-prime independence; bad jets/shared slopes cost $O(p^{-2})$ each, giving mean $P_*^{-1+o(1)}$. W.p. $1-o(1)$, $μ(F_i)\le3u$, $|w_i|^2=(1+o(1))φ_i''(α_{i,*})$, and bad-root small/large masses at most $P_*^{-.99999},P_c^{-.9}$ by jet sums. Per prime the mean count is $1+O(1/p)$ except ℓ. The rational root is unique when present, and $O(D/θ)$ primes in $J^\circ$ divide $y_0$. CRT variances $\ll(1+\ln^4 B)∑_{p>P_*}p^{-2α_*}\ll L^{4/3+o(1)}P_*^{-.9}$. Removing medium primes costs negligible weight.

For $T=H_*-C_*U_*$ sum distinct-prime/log/constant squares $F^2$, root diagonals weighted $p^{-α_*}$ ($D_A$), and ℓ cross squares $F_ℓ^2$. With $J_0=dH^2+u+d=L^{1/3+o(1)}$, CRT weights $O(1/p),O(1/(pp'))$, ℓ fixed. Distinct-point means $O(EJ_0^2),O(EJ_0),O(ℓ^{-α_*}EJ_0^2)$. Two bulk repeats: slopes cancel $1/(pp')$ and $\sum_p p^{1-α_*}\ll B$ ($B^{1-α_*}=O(DH)$), hence $O(R_0B^2)$. 0/1 bulk, after ℓ scaling, costs $R_0Bℓ L^{O(1)}$, exp-small. Set $e_F=L^{-.66669}$, $e_A=L^{-1.000025}$, $τ=L^{-.000008}$. Markov bounds $e_F,e_A,ℓ^{-α_*}e_F$ w.p. $1-o(1)$ by $1.33338-2/3>.66669$, $1.33338-1/3>1.000025$, $.66687>.66669$. Bad diagonal mass is $\le e_A/τ^2=L^{-1.000009}$, and $dE/τ^2=o(1)$ keeps all ℓ diagonals below τ.

Small-root ($p\le P_c$) CRT mass is $O(H)$ ($p^{1-α}=O(1)$). For $j,k\in\{s,l\}$ let $F_{jk}^2$ sum distinct-prime root-root squares; $F_{ll}\le F$. Means for ss,sl are $O(EH^{O(1)}+R_0B^{o(1)})$, $O(EDH^{O(1)}+R_0B^{1+o(1)})$ by (D) and $∑_{p\le P_c} p^{1-α}=B^{o(1)}$. Thus $F_{ss}^2\le L^{-1.33335}$, $F_{sl}^2=F_{ls}^2\le L^{-1.000043}$ w.p. $1-o(1)$.

On columns lost initially (medium/forbidden) or via deleted roots D write $W_D=\sum W$, $Δ_p(D)=\sum Wz_p^2$, initial $W_{\rm pre},Δ_p^{\rm pre}$. Observed p hits give $L^{O(1)}p^{-α_i}$ by rank $1/p$ and saddle ratio, with no extra F kernel at observations. Medium sum uses $|J_m|$ polynomial, $p>D_0^{.1}$. Shape hits at p>G have slope volume $O(L^3p^{-1/k_0})$ since $p\le B\ll Aw$; origin hits force both norms, hence product $p^{-α_R-α_F}$. For ℓ-weighted shape loss use CRT volume $O(L^3d(p^{-1/k_0}/ℓ+p^{1-1/k_0}/(Aw)))$ and $ℓ^αℓ^{1-α}=ℓ$, $ℓ p\ll Aw$; origin/medium use ordinary ℓ volume. Including $O(u/θ)$ hits per column, polynomial factors $\le L^{50}$. Expected $W_{\rm pre}$, $∑_{p\text{ allowed}}p^{-α_*}Δ_p^{\rm pre}$, $∑_{l\midℓ}Δ_l^{\rm pre}$ are $o(P_*^{-2.01})$ by $∑_{p>G}p^{-α-1/k_0}\ll k_0G^{-1/(2k_0)}$ as $1-α=o(1/k_0)$, and flag decay. Markov gives $P_*^{-2}$. Use these positive bounds for mean and signed widths. Excluded label mass in pure root sums is negligible by slope counts and CRT.

Keep finite origin slopes. An F root at the R slope is shared/bad (free residue, probability $O(1/p)$); other same-p slopes disjoint. Fixed scalar makes its test known.

Restrict to these events and box. Delete medium/forbidden columns, bad roots and diagonals exceeding $τ$. All ℓ roots are good. Budgets $μ_s=L^{-.66670},μ_l=L^{-1}$; initial losses are $o(μ_j)$. Repeatedly delete any remaining root p with $Δ_p(D)>δ_j$, $δ_s=L^{-.66667},δ_l=L^{-.33334}$, using simultaneous stages. Both budgets hold, ℓ roots survive. For distinct primes the union bound is
$$
 Δ_p(D)\le Δ_p^{\rm pre}+
 ∑_{q∈D,\,q\ne p}
 p^{α_*/2}q^{-α_*/2}H_*_{pq}.
$$
Same-p hits disjoint or bad; model $U_{*,pq}\ll p^{-α_i/2}q^{-α_j/2}$. At ℓ, error $ℓ^{α_*/2}F_ℓ\sqrt{μ_s+μ_l}=o(δ_l)$; initial/model o($δ_l$). At first crossing sum all post-initial deletions through it (prior witnesses within pre-stage set), with group j mass $x_j$ and absorb $O(μ_s+μ_l)\llδ_j$. Then $δ_jx_j/2\le P_*^{-2}+\sum_k F_{jk}\sqrt{x_jμ_k}$, so $x_j\ll P_*^{-2}/δ_j+\sum_k F_{jk}^2μ_k/δ_j^2=o(μ_j)$. Required exponents for ss,sl,ls,ll are $1.33334,1.00004,.99998,.66668$; $P_*>L^{.66675}$ and $2(.66675)>1.33337$. Iterate.

Lost weight $O(μ_s+μ_l)$ by initial loss and $D_A$/model. Off-diagonals cost $o(D^{-1})\|y\|^2$; root diagonals and same-prime blocks cost $(τ+O(dP_*^{-.5}))\|y_F\|^2=o(1)\|y_F\|^2$. Split root blocks in lost squares: small hits $O(u/θ)$, large $O(uH^2)$ by log norm. Cauchy costs $O(μ_s(y_0^2+dH^2\|y_{\log}\|^2)+(uδ_s/θ+uH^2δ_l)\|y_F\|^2)$.

Surviving $\|w_i\|^2\asympφ_i''$ by total $O(μ_s)$ loss. On $y_{F_i}\perp w_i$, root diagonals give $\gg\|y_F\|^2$: $d_p-m_p^2=1+O(u^{-1})$, same-field $-cc^\top$ has $c=w_i(1+O(u^{-1}))/\sqrt{φ_i''}$ entrywise, so restriction costs $O(u^{-2})$ plus $O(u^{-1})$ model error. Mean outer square: $(y_0+\bar z)^2+{\rm Var}_\pi(\langle y_{\log},L\rangle+z)$, $z_a=\langle m_a,y_F\rangle$. Since $m_{a,p}=p^{-α_*/2}(1+O(u^{-1}))$ and root weight $O(u)$, ${\rm Var} z=O(u^{-1})\|y_F\|^2$ and $\bar z^2\ll u\|y_F\|^2$. Variance is at least half log variance minus ${\rm Var} z$, which the diagonal absorbs. Then $y_0^2\le2(y_0+\bar z)^2+2\bar z^2$ costs factor $O(u)$. Differences of paired window means cancel $\ln(b/A)$ and give diagonal $>1/2$ in magnitude, others $O(v_i/|ρ_i-ρ_j|)$. Cosine difference and concavity of sine give gap $\gg |i-j|\max(t_i,t_j)/d^2$, so windows disjoint and both matrix row/column errors $O(H^{-3}\ln d)=o(1)$. Equal weights and Jensen give log variance $\gg\|y_{\log}\|^2/d$. Model dominates root norm, shifted constant square and log norm$/d$. These errors are little-o thereof since $y_0^2\ll(y_0+\bar z)^2+u\|y_F\|^2$.

On retained columns squarefreeness gives
$$
∑_{p∈F_i}p^{-α_*/2}\ln p\,z_p=C_i^{\log}+\sum_s[\ln|a/b-θ_{i,s}|+\ln(b/A)-\overline L_{i,s}]
$$
with $C_F^{\log}=\ln X_F+\sum\overline L_{F,s}$, $C_R^{\log}=\ln(y_0A)+\overline L_R$, $θ_{R,1}=x_0/y_0$. Add $t_iw_i$ to root block for orthogonality; subtract $t_i$ from each log coefficient and $\sum_i t_iC_i^{\log}$ from constant. Form unchanged. Original F log sum and R log coefficient are zero, so transformed sums recover $t_i$. Retained Gram norm $O(dH^2+u)$ by model and errors. Actual root log differences $O(w^6/d)$ per coordinate, so Gram change $O(Hw^6)=o(D^{-1})$. Gap and injectivity give span.

### Finite penalty

Untruncated use fixed Chebyshev logs; zero fails smoothness. Term count and inverse densities give penalty $e^{O(T)}$. Replace roots only in box.

With $S=J_m$, use nonnegative penalties
$$
4(C_*-1)^2+
∑_{i=F,R}[(μ(F_i^+)/u_i-1)^2+
16(\|w_i^+\|^2/φ_i''-1)^2]
+P_*^{.99999}μ({\rm bad}_s)+P_c^{.9}μ({\rm bad}_l)
$$
plus $\widetilde F^2/e_F,\widetilde F_{ss}^2 L^{1.33335},\widetilde F_{sl}^2 L^{1.000043},D_A/e_A,ℓ^{α_{F,*}}F_ℓ^2/e_F$ and ℓ diagonal squared sum over $τ^2$. Use $u_i=\ln X_i/\ln B$ and field saddle weights, with $F_i^+$ allowed actual roots. Bound repeated/shared bad roots by pure two-jet or shared-root tests. Also charge $P_*^2$ times column weight per medium hit (either norm) or forbidden F hit, with $1+2u/θ+ℓ^{α_{F,*}}1_{ℓ\mid f[x]}$, $u=\max u_i$. At most $(1+o(1))u/θ$ hits per norm, so this covers initial losses. Mean $o(1)$ follows by (D), CRT and initial loss. Rational label existence is known for the origin, exceptions dividing $y_0$ negligible in its weighted norm. F ℓ roots are simple; R has none. Penalty below one gives every retained-rank bound.

In $\widetilde F^2$ and subblocks use weight $(2/M)∑_{j=1}^M1_{p≢p'\bmod e_j}$ on distinct-prime squares, $M=2\lceil\log_2 B\rceil$ distinct primes $e_j<L^2$. Nonzero differences ≤B have ≤M/2 prime factors, hence weight 1 to 2 or zero on equality. Residue inequality splits as unary products. Add unary masks for ss and sl. Their CRT width sums are $O(EH^{O(1)}+R_0B^{o(1)}),O(EDH^{O(1)}+R_0B^{1+o(1)})$ bounds.

### Choosing the origin

Flag primitive conductors in $(D_0,Q_{\max}]$ testing $x=P_\sharp$ and primes above it at dyadic mesh points $|t|\le L^{700}$, $1-H/\ln B\leα\le1$. Derivatives $\le L(\ln B)^2$, threshold $L^{-3}$ and error $L^{-5}$ give uniform $O(L^{-3})$ cancellation when unflagged. Perron puts flags in catalogue; ℓ adds $e^{-Ω(DH)}$. Enumerate unit characters and prime reduction kernels in $S^{O(1)}$. Remove flagged divisors in $J^\circ$ above $D_0^{.1}$; use ℓ prime to flags.

Given R labels mod $Q_R\le CB^2$, primitive mass $1-o(1)$ by summing $(1/p+Q_R/U_0)^2$ to $O(m)$, $U_0=mL^{-200}$. Common $p∈J_R$ outside $Q_R$ costs $p^{-2}$: divide coordinates/centers/widths by p, scale labels by $p^{-1}$ and omit p. For $p\le L^{10}$ set $G_p=F_R(X_R/p;\{p\})/F_R(X_R;\varnothing)$. Common-contour t-moments $O((\sqrt D\ln B)^{-j})$ give log-Y second derivative $O(1/(D\ln^2 B))$ by complex variance. Euler inverse varies $O(p^{-α}\ln p|t|)$, so omission changes slope by $O(p^{-α}\ln p/(D\ln^2 B))$ by covariance. Joins negligible. Varying centers $O(\ln B)$ with shift $\ln p=O(H)$ changes ratio by $O(H/(D\ln B))$; other omissions, totients and miss factors cost $O(P_*^{-1+o(1)})$. Hence $ρ_s=1-∑_{p∈J_R,p\le L^{10}}p^{-2}G_p^s$, residual $O(P_*^{-1}L^{-2/3+o(1)}+P_*^{-2+o(1)})=o(E)$ including forbidden p/intersections and tail by saddle upper. Positive uppers use full mass.

With $I_i=1_{E_i}$ the primitive-origin ab block is
$$
 1_{Λ_{ab}}(\sum_x\frac{\pi_x I_RI_F}{Z_RZ_F}[r_a r_b-U_{*,ab}])^2 .
$$
$Λ_{ab}$ gates actual roots, R known. Expand over points only using $g_xg_{x'}$ (majorant weight $\le2$). Multiply F-label CRT mass by (C) over s distinct points: $1\pmε$ clean relative, $[0,C_L^s\prod Z_FΦ_F]$ exceptional, exact pure CRT when $s=0$ up to Poisson error. Take $U=\sum_t\max(c_tl_t,c_tu_t)$ outward at $L^3$ bits. Excess $\le\sum_t|c_t|(u_t-l_t)+e^{-Ω(L^2)}$ by $S^{O(1)}$ terms of weight $e^{O(T)}$. Separate labels after projection.

Average widths over R before label gates. Distinct points give $\pi_x\pi_{x'}|g_xg_{x'}|Π_xΠ_{x'}$ times $O(εγ^2)$ clean or $O(L^{13.3})$ exceptional. CRT type masses cancel $Q'$; exceptional volumes yield $o(EM_{ab}^2)$. Repeats $I^2=I$ leave $\pi_x^2g_x^2Π_x/(Z_FZ_R)$; singleton reserve gives $O(R_0Q_{ab}M_{ab}^2)$ (flagged b exp-small even with $C_L^2$). Tails absorb $e^{O(T)}$; full R mass bounds widths.

Sum CRT weights: $∑_{p,r}p^{-α_*}O(1/p)=O(u)$, log/constant squared scales $O(dH^2+1)$, fixed ℓ roots d. Distinct-prime/log costs $O(EJ_0^2/e_F)$; a diagonal has $M_{aa}=1$ and weight $p^{-α_*}$, cost $O(EJ_0/e_A)$. For ℓ-to-other roots $ℓ^{α_*}$ cancels the ℓ scale $ℓ^{-α_*}$, so $O(EdJ_0/e_F)$, and ℓ diagonals $O(dE/τ^2)$. Repeat widths sum by same $R_0B^2/e_F=o(1)$ and $R_0Bℓ L^{O(1)}$ for at most one bulk label. Normalizer gives $O(E)$ with g=1, no labels; count/curvature/jet terms are pure CRT. Medium charges use positive one-point upper with a hit at p, yielding normalized $L^{O(1)}p^{-α_*}$ by rank $1/p$ times saddle ratio. For its ℓ-weighted part the ℓ hit has volume $O(d/ℓ+B/(Aw))$, compensating $ℓ^{α_*}ℓ^{1-α_*}$. Sum over $p>D_0^{.1}$ in polynomial catalogue, giving $o(1)$ even with penalty multipliers; forbidden charges use previous positive bounds. Consequently $\int U=o(1)$ since mean penalty is $o(1)$ and all displayed excess powers vanish.

Add $S^{.6185}\sum_h Q_h/(A^2h)+S^{.3092}N_R/A^2$, $N_R$ the R-smooth singleton count, with Q_h counting distinct ordered R-smooth pairs in dyadic $h\le|Δ|<2h$. $O(A^2h)$ lie in a band: each determinant fixes a mod b for distinct denominators; equal b counts differences. Unlabelled (C) bounds one/two-point R mass by $L^{O(1)}$ times its density product. Uniform $\ln Y_R=μ T+O(DH)$ implies $-\ln Z_R/(DH)→k/(3a_*)>.3094$. Hence the added term's mean is $o(1)$ also on primitive origins. Trial-divide R values and count/store pairs in $(A^4+A^2B)L^{O(1)}$ per origin. Minimize augmented U with outward rounding; $Q_h\le S^{-.6185}A^2h$ and $N_R\le S^{-.3092}A^2$, so prefix pairs iterate this list.

Freeze R. By Poisson v width $U\|(y_0^j,\ldots,x_0^j)\|/N=m^2S^{O(1)}$. Interpolate $g_v(o)=vN$, size $O(m+|vN|/y_0^j)$. In $g=g_v+L_oH$, singular values of $L_o$ lie in $[y_0-x_0,y_0+x_0]$. H precision $(m/U)^2$ scale, v-independent; linear-solve means and principal restrictions. Truncate at $L^2$ widths, tail $e^{-Ω(L^4)}$. Orthogonal mean increments $\le L^2U$ give norm $O(dL^2U)$. Last $2k_0+1$ choices cost $S^{O(k_0)}=e^{o(T)}$.

Fixing scalar and i high coefficients leaves degree $d-2-i$ of H padded by $Y^i$, with raw step $R_x=Cb^{i+1}|r_x|$.

After origin choice, at prefix $ξ$ expand exact squares/sums over frozen R, ≤2 F points plus labels. Merge repeats. Terms have $c_t$ from weights/models; each has $|c_t|\le S^{O(1)}$ since $Z_i^{-1},p^{α_*},dH\le S^{O(1)}$. At most $A^4 B^4L^{O(1)}$ terms (two points, two labels). Smooth terms use ≤2 extra primes, pure terms ≤2 equations/prime.

For s norms use $h=|Δ|$ if $s=2$, else 1. Signed image: h Cartesian marks $a_{jℓ}+q_jℤ$, $q_j=R_jh$, cell volume $V=\prod_jq_j/h$. Lift raw y to $H_y$. Let $A_{t,p}$ map the integral kernel mod p to labels/jets, $b_{t,p}$ target minus prefix-plus-lift. Poisson gives
$$
 c_t V∑_{ℓ<h}∑_{y_j>0,\ y_j≡a_{jℓ}\pmod{q_j},\ y_j\text{ supported}}
 g_ξ(y)\prod_p1_{b_{t,p}\in{\rm im}A_{t,p}}p^{-{\rm rank} A_{t,p}} .
$$
$g_ξ$ is projected Gaussian ($Vg_ξ=1$ for empty y). Lift-invariant CRT factors multiply. ℓ uses fixed reduction. Other observed/origin labels test divisibility/fixed value, rank zero; off-slope rank one by vanishers. Coincident slopes mask both without extra mass. Pure jets use rank/compatibility matrix. Denominators units, misses subtract hits. Sum grouped slope multiplicities in $B^2L^{O(1)}$ groups.

Moment keys: point/residue/mode/hits. Weights carry $V$, Gaussian, phases and $c_t$, with rank factors.

Free rows $Cb^d(t-t_*)y_0(1,t,\dots,t^{d-2-i})$ have coefficient widths $\asymp U/m$. Normalize by signed means. Near slopes have equal sign, normalized row difference $O(L^{O(1)}|t-t'|)$ via derivatives of fixed Chebyshev-box means away from roots, and norms $\gg L^{-O(1)}$. The wedge using first two coordinates is $\gg |t-t'|/L^{O(1)}$. Fit first row to one and correct the residual in transverse direction: their shared separation factor cancels. normalized inverse width G has $\|G(1,1)\|\le L^{O(1)}$; far slopes use $\|G\|\le L^{O(1)}A^2/|Δ|$. Also $\|G^{-1}\|\le1$.

Put $z_j=\ln(y_j/\bar Y_j)$ and $W=g(\bar Ye^z)\prod(\bar Y_je^{z_j})^α$. Use imaginary increments $θ(1,1)+η(0,1)$ with widths $τ=L^{-C_1}$ and $τ|Δ|/A^2$. For common angle θ, $G\Im e^z=\tanθ[G(\Re e^z-1)+G(1,1)]$. Differential shift adds $O(L^{-1}(1+\|G(\Re e^z-1)\|))$. Gaussian decay absorbs tilt; width bounds give $\prod\bar Y_j^α/\sqrt{\detΣ}\le S^{O(1)}$. Periodize each coordinate at $P=4L^2$, shear $(u,v')=(z_1,z_2-z_1)$ and shift separately to get decay $\exp(-2\piτ(|k_u|+|Δ||k_v|/A^2)/P)$. Padded rectangular FFT uses $O(A^2/|Δ|)L^{O(1)}$ terms of $e^{-Ω(L^2)}$ alias/tail error. Original indices $(k_u-k_v,k_v)$; singleton wide axis only. Wrong signs have Gaussian tail.

Per mark DP sums $y^{-α+2\pi ik/P}$ by inclusion (scatter to residue times p) or skip. Phase-shift by $\bar Y_j$ and take Cartesian products modewise. Mass for $y>e^{L^2}$ is $\le e^{-L^2/\ln B}Z_J(α-1/\ln B)=e^{-Ω(L^2/\ln B)}$, times $e^{O(D)}$ for another tilt. Box removal gives $e^{-Ω(L^4)}$ and Fourier error $e^{-Ω(L^2)}$. Round to $L^3$ bits, reduce phases, clip exponents below $-L^3$; DP amplifies by $e^{O(D)}$ over $e^{O(T)}$ updates. Raw scans omit only Gaussian tails above $4X_F$. Each fixed tuple/child uses its exact affine image and projected Gaussian. Even counting all residues/modes/marks/updates $e^{O(T)}$, $2^{-L^2}$ errors and tails $e^{-Ω(L^2/\ln B)}$ give uniform additive $η=e^{-Ω(DH)}$, since $L^2/\ln B\gg T$.

Use $r_i=|L_o(x_i)|$, $h=|Δ|$, $R_i=Cb_ir_i$, $P=r_1r_2$. For residue offsets use $vG_j$ (small lift differs by $L_oH$). Least raw $e_i\bmod R_i$ and quotient $n_i$ give $s=n_2-λ n_1\bmod h$ for H's signed homogeneous unit $λ$. The g-image of $K_j$ has covolume h, of $L_oH$ covolume Ph. Quotient cyclic, generated by $G_j$, so classes are periodic mod P.

For $g=\gcd(r_1,r_2)$, $a_i=r_i/g$, $g\mid h$ since g divides $x_0Δ,y_0Δ$. P classes: $v=c+g(U_1z_1+U_2z_2+a_1a_2τ)$, $c,τ\bmod g,z_i\bmod a_i$, CRT coefficients $U_i=1\bmod a_i$, $0\bmod a_{3-i}$. Per c,τ $e_i$ depends only on $z_i$; cross v coefficient multiple of $r_i$ makes $n_i$ additive, so $s=s_1(z_1)+s_2(z_2)$. Mark sum is the $(z_1,z_2)$ entry of product of
$$
 A_1(e_1+R_1[k-λ^{-1}s_1]),\;A_2(e_2+R_2[λ k+s_2]),\;k\bmod h,
$$
Brackets mod h. Expansion (Coppersmith 1982, I) gives $z^2{\rm tr}(ABC)+O(z^3)$:
$$
(a+z^2b)(f+z^2i)v+(a+z^2c)g(v-zw)+(a+z^2d)(f-zj)x
 +(a+z^2e)(g+zj)(x+zw)-a(f+g)(v+x),
$$
Use $A=((a,b,c),(0,d,e)),B=((i,j),(f,0),(g,0)),C=((v,x),(w,0))$. Tensor M copies, keep words with k_c entries 2 or 3: $t=\binom M{k_c}2^{k_c}$ columns each with $s=2^{k_c}$ rows and $u=2^{M-k_c}$ columns in support. Vandermonde $A'=VA,B'=BW$; lift by support minors, set $C=WC'V$ on support. Trace gives $(s,t,u)$. Tensor with swapped axes $(t,s,u)$; trace permutes to $(st,u^2,st)$. Extract coefficient $z^{4M}$ at $8M+1$ nodes (degree $\le8M$): rank $R\le(8M+1)5^{2M}$. Fix $M=20000000,k_c=16000000$; binomial ratios give $st=\binom M{k_c}4^{k_c}\ge5^M/(M+1)$, so $R/(st)^2<2^{78}<(u^2)^{.0001}$.
Pad h in powers of $u^2$, tile outer axes at size $(st)^{\lceil\log_{u^2}h\rceil}\ll a_i$ since $a_i\gg mAw/h$. Depth j recurrence $T_j=RT_{j-1}+O((st)^{2j}{\rm poly}(L))$ uses scans. Tiling gives $Ph^{.0001}L^{O(1)}$. Hardwire mod $p_0^{l^3}$, prime avoiding denominators, $l=\lceil L\rceil$. Scale real/imag by $2^{l^2}$; signed sums fit, weighted errors vanish. Query v mod P; apply phases/labels.

Expand $U_*,U_*^2$ and features as polynomial label products, using unary residue and cutoff masks. R tests fixed. Group F slopes by matches to $x,x',o$; generic ranks constant. Except $L^{O(1)}$ primes dividing $ℓ r_xr_{x'}Δ$, each label hits at most one endpoint. Split exceptional primes by same masks, pulling their prefix/endpoint tests out. Same-p terms unary.

Pair/mode/product sends label factors $ω_p$ (including CRT and slope counts) to slots 0 (no hit), 1,2 (endpoint). Lists $L_j$ allocate ≤2 labels total with disjoint prime filters. Slots 1,2 weights static after exceptional v masks. Put
$$
 A_0(v)=∑_{a∈L_0}∏_{r∈a}ω_r(v),\qquad
 A_j(u)=∑_{a∈L_j}∏_{r∈a}ω_r
 ∑_{y≡u\pmod{q_j},\ y\text{ supported}} y^{-α+it_j}
 ∏_{r∈a}1_{p_r\mid y}\quad(j=1,2).
$$
With fixed exception masks inside, CRT and disjoint filters give $A_0(v)A_1(u_1)A_2(u_2)$ by distribution. Precompute the matrix entries per allocation/product. Multiply lookup by $A_0(v)$, phase and cell weight. Includes unary/diagonal/ℓ terms. Initial moment enumeration for these A_j costs $mS^{O(1)}$ including pairs of labels, independent of base count; the filtered products/allocations/exceptions have polynomial count per base/mode.

Per pair/mode assign at most two labels to three slots. One index j and two unequal residues mod $e_j<L^2$ give disjoint unary prime masks in polynomially many ways. Group by named slopes and complement; enumerate the $O(L)$ exceptional divisor primes explicitly. A miss is a constant minus its hit test, yielding at most four signed products. Thus query needs no joint prime table.

Slot 0 at fixed pair/mode/allocation depends on v only via divisors of $f^0(o)+Cy_0vN$ and poly(L) exception masks. Each unary test is affine in $1_{p\mid f(o)}$; expand ≤2, storing constant, singleton and pair coefficients in $S^{O(1)}$. Query only actual divisor subsets ($O(L^2)$) by sort-join; multiply by cached mark sum and phases. One zero v bypasses. A prime product tree routes gcd hits: at each node batch-reduce its product modulo requested values by their product/remainder tree, gcd, sort-route hits to children. Each v visits $O(L)$ hit branches/level, prime-product digits $O(BL)$ per level. Exact FFT arithmetic costs $(V+B)L^{O(1)}$ for V choices; scan accepts y iff divisor product equals y.

High stages share $q=R_x|Δ|$, singleton $|Δ|=1$. Observed hits mask actual $p\mid y$ without extra $1/p$; off-slope constraints use their rank weights. A new coefficient shifts by $Cb^i r_x a^{d-1-i}v$, divisible by $R_x/b$; marks shift by $R_x$. In DP put $w_p=p^{-α+it}$ and let $S_p$ multiply residues by p. For a unary endpoint weight a use the group-algebra filter $F_a=∑_{p\nmid q}a_p∑_{j=1}^{L^4}(-1)^{j-1}w_p^j[p^j]$ by scatter, costing $BL^{O(1)}$. Multiply the base unit distribution by $F_a$, or $F_aF_b$ for two disjoint masks, using one cyclic convolution per filter. A repeated p is reduced to a unary term. Nonunit primes divide q, so enumerate at most two required hits among $O(L)$ choices and insert their forced factors into the nonunit update before appending the other nonunit factors. This gives the weighted endpoint arrays in $(q+B)L^{O(1)}$ even for all slot products required by one pair/mode. Factor q and build CRT keys by factoring $p-1$ and generator tests (use $-1,5$ at 2) in $qL^{O(1)}$. Scatter $∑_{p\nmid q}∑_{j\le L^4}(-1)^{j-1}w_p^j[p^j]/j$ in unit algebra; FFT, exponentiate, invert. Chirp $2ij=i^2+j^2-(i-j)^2$ gives sorted padded axis FFTs. DP adds $O(\ln q)$ nonunit factors. For $|w_p|<1/2$, tails $e^{-Ω(L^4)}$; amplification $e^{O(L+D)}$ permits $L^3$ bits. Per-mode cost $(q+B)L^{O(1)}$. Or use $y=a_0+Qn$, $Q=R_x/b$, $0\le a_0<Q$, shared by partners/options; handle both signs. In band h let $P_x$ count R-smooth partners of x. Sides share a mode set size $O(A^2/h)L^{O(1)}$ by the shear. Use common tilt $α_{X_F}$ throughout; width and tail bounds unchanged. For required hit set J' of size ≤2, a $p\mid Q$ is fixed hit or impossible. Others force $n≡n_0\pmod r$, $r=∏_{p∈J',p\nmid Q}p$, by CRT. Store weight at compressed index $t=(n-n_0)/r\ge0$, $0\le n_0<r$. Scan once, batch gcd and route supported y to its $L^{O(1)}$ hit subsets. Total array lengths $\ll (1+X_F/Q)L^{O(1)}+B^2L^{O(1)}$: sum $1/r$ using $O(L)$ prime factors of Q and $∑_{p\le B}1/p\ll H$. A partner $h'=|Δ|$ reduces its compressed array mod $z^{bh'/\gcd(bh',r)}-1$, then maps t to residue $n_0+rt\bmod bh'$ and raw $a_0+Qn$. This preserves hit masses for nonunit residues.

Scale rounded real/imag by $2^{l^2}$ in $ℤ/2^{l^3}$, $l=\lceil L\rceil$. Recover signed arrays by decoding bounded coefficients. For a hit list form a product tree of the monic binomials $z^{bh'/\gcd(bh',r)}-1$. Reduce the input once at its root, then reduce each remainder in both children. Packed FFT convolution and Newton inversion of the reversed monic divisor cost polynomial in L times the combined input and divisor degrees per level, since sibling input remainders are charged twice. Sum over hit lists using the total compressed lengths and at most $B^2L^{O(1)}$ copies of each partner degree. This charges $(1+X_F/Q+B^2(1+∑_{h'}bh'))L^{O(1)}$ across all levels to obtain every requisite residue histogram. For prefix truncate mass $δ=e^{-Ω(L^4)}$, error $η=e^{-Ω(DH)}$ uniformly per option. Minimum estimated child has true penalty $\le P/(1-δ)+2η$ for mean P by positivity. Over $d+1$ choices loss $o(1)$; below one yields orders. Tape merge-sort; two nearest-first stacks/tape simulate at constant overhead, read LSB-first, push MSB-first, clear before haltList.

For $0\le K\le5.39015$, residual partials /$(H/D,H)$ tend to $-1,3a_*$ ($\sum U_i^0=6b_*$). Integrate: $kD(q_{5.39015}-q_0)\to5.39015k/(3a_*)<1.66793$. Truncated v radius $m^2A^2e^{O(D+H^2)}$.

Per ℓ $m^2L^{O(1)}$ origins. Grouped F slopes share rank, hit tests, $g$, interval endpoints/signs. Sort-join catalogue counts minus named slopes. Multiply by multiplicity after signed max; across distinct p multiplicities multiply. R slope known. Pure jet/label loops $B^4$, saddle cache $A^2B^3$, total $m^2(A^4B^2+A^2B^3+B^4)B_sL^{O(1)}$, overhead $4a_H+2β+.15001β-2εμ^2$.

There are $S^{O(1)}$ static moment tables of lengths $q=mS^{O(1)}$, costing $mS^{O(1)}=o(m²)$ in total. Queries per v use only cached entries and poly(L) slot keys. Per band, $P\ll m^2A^2$, modes $O(A^2/h)L^{O(1)}$, and $Q_h\le A^2hS^{-.6185}$ give total $m^2A^{6.0002}B_sS^{-.6185}L^{O(1)}$ by per-mode matrix cost and $h\le A^2$. Per v issue polynomial keys per pair/mode, sort-lookup, multiply phase, cell weight and $A_0(v)$. Total $m^2A^6B_sS^{-.6185}e^{o(DH)}$; singleton/pure cheaper.

Sort-join fixed Q tables with $S^{O(1)}$ keys/phases. Extras per x/mode $O(B^2(1+P_xbh))$. Summing in a band gives $O(B^2 (N_R+Q_h bh) A^2/h)L^{O(1)}\ll A^7 B^2L^{O(1)}$; $bh\le A^3$. Bands and stages number $L^{O(1)}$, with just one selected parent per depth. All high child/mark keys and phases are $S^{O(1)}$ and reuse the same fixed-Q tables. Thus additive work over ℓ is $o(m^2)$. Per x/band/mode minimize $P_xQbh$ vs $X_F/Q$, min $\le\sqrt{P_xX_Fbh}$. Sum $\sum\sqrt{P_x}\le\sqrt{N_RQ_h}\le A^2\sqrt h S^{-.4638}$ and $A^2/h$ modes, yielding $\sqrt{X_F}A^{4.5}B_sS^{-.4638}L^{O(1)}$. Singleton $P_x=h=1$ cheaper. DH excess limits give $C_{\rm deg}(ε)$: band count has log $\le .15001\ln B+o(DH)$, and scalar choice overhead $2a_H+o(1)$ beyond $m^2$. Origin below query. $-.97063<b_0<-.97062$ preserves density. Matched endpoints for spacing one give periodic continuity and the integer rule minimizes $C_{\rm deg}(d-2-D/μ)$ over all integers d by convexity and outer slopes. Dyadic wraps perturb the offset by o(1).

Splitter $e^{(1.43625+o(1))T}$. Fixed u: $\partial_H(σ_H(Du)/D)=(D'/D)J/D-(\partial_HJ)/D=O(1)$, so $q_0',q_K'=O(1/H)$. In L, $(kq_0T)'=(2k/3+o(1))/D$ and on each degree interval $ε'=-(1+o(1))/(3m_*D^2H)$. Since $C_{\rm deg}'\le m_*^2$, clock derivative $\ge(2k/3-m_*/3+o(1))/D>0$. Matched endpoints give continuity across wraps. Use $\ln N\le L_n$ and .0002 margin for recursion.

## Bounded-order split

Given even $M_*$ and $(p-1)/\gcd(p-1,M_*)\le I$, test $\gcd(z,N)$; for units put $w=z^{M_*}$, $b=\lceil\sqrt I\rceil$. Evaluate $∏_{0\le i<b}(X-w^i)$ at $w^{jb}$, $1\le j\le b$, mod N by the tree below. The order bound gives a block gcd $>1$. Scan its differences, splitting or finding $M_z=M_*k_z$ killing z, $k_z=jb-i$. For $M_z=2^tv_z$ odd part $v_z$, gcd tests of $z^{2^jv_z}-1$ split or give common two-orders across primes (odd prime-power kernels). For unequal $v_2(p-1)$ take q=p of maximal $v_2$, $χ=(\cdot/q)$. Tests miss max, so $χ=+1$. Otherwise choose q product of two distinct factors and $χ$ product of agreeing Legendre signs. These q are analytical; loop through dyadic scales up to $\ln N$. Radical evaluations reduce to each q constituent, with CRT for character sums.

Multiply degree-s polynomials by integer lift and radix-two FFTs of length $O(s)$. Approximate twiddles by rational series; route $O(s)$ butterflies per level by sorting. Errors grow by fixed powers of sN. Since $s=O(\sqrt I)$, poly(n) precision permits exact rounding. Reversed monic division uses Newton inversion. Product/remainder tree levels have degree sum $O(\sqrt I)$, costing $\sqrt I{\rm poly}(n)$ tape steps.

For dyadic $L\le\ln q<2L$ put $K=\lfloor\sqrt L\rfloor$, $u=\lfloor\sqrt L/(100\log_2 L)\rfloor$, $X=q^{1/3}$, $Y=\lfloor X^{1/u}\rfloor$. Use $Y_*=2^{\lceil2000\sqrt L\log_2 L\rceil}\ge Y$ for tests. For $q_i=-1$ and first K primes, their absolute product P has $\ln P=(1/2+o(1))\sqrt L\ln L$. Trial-divide first through $2^{\lceil10000\sqrt{n+2}\log_2(n+2)\rceil}$ capped at $N-1$, making short test norms coprime to N.

Let v be the odd part of $M_*\prod_i k_{q_i}$ and $\zeta=q_*^v$ have maximal two-order $2^r$. Lift $q_i^v=\zeta^{m_i}$ bitwise, testing signs at each isolating power for mixed signs and a split. For $i\ne *$, $δ_i=m_i\bmod2$, $d_i=q_iq_*^{δ_i}$ has root $d_i^{(v+1)/2}\zeta^{-(m_i+δ_i)/2}$ mod N. Independent squareclasses give compatible radicals (remove repeated primes) for quadratic $F_b$ and biquadratic $E_{b,c}$. Conjugate sums put 2 or 4 times their integers in radical span; invert these denominators. Discriminant bounds are $4P,256P^3$.

Enumerate closed ideal Hermite bases of determinant $\le Z$, the rounded $\sqrt{4P}Y_*$ or $(256P^3)^4$ in degrees 2,4. Use characteristic polynomials and Hermite reduction on the 256 quarter-radical residue classes for integral bases. Imaginary norm ellipses enumerate generators and units in ${\rm poly}(Z,D)$.

For real D remove content. Closure gives $I(a,b)=aℤ+(b+\sqrt D)ℤ/2$. Multiply by $ρ=(\sqrt D-b)/(2a)$ to obtain $I(a',-b)$, $a'=|D-b^2|/(4a)$. Center b mod $2a$ for $a>\sqrt D$ to shrink fourfold. Otherwise normalize $\sqrt D-2a<b<\sqrt D$. If $2a>\sqrt D+b$, then $|b|<\sqrt D$ and $2a'<\sqrt D-|b|$, so the next step yields $0<\sqrt D-b'<2a'<\sqrt D+b'$. Work is $O(1+\ln Z)$ steps.

Among reduced pairs use same map with $b'\equiv-b\bmod2a'$ below $\sqrt D$. Since $\sqrt D-b<2a'<\sqrt D+b$, $a'<\sqrt D$ and $b'=-b+2ja'$ with $j\ge1$, hence $2a'\le b'+b< b'+\sqrt D$. Invert with b in $(\sqrt D-2a',\sqrt D)$ of class $-b'$, recovering a. This permutes at most D pairs. Invert the cycle multiplier from reduced $O_F$ to obtain $\varepsilon>1$ in embedding 1.

Scale generator $γ$ by the unit to first embedding in $(0,1)$. A backward multiplier $ρ_-\in(0,1)$ cannot bring it above 1: else $|σ_2γ|<(\sqrt D+b_-)/2$ by norm a and $σ_1γ>ρ_-$. Write its predecessor $a_-s+t(b_-+\sqrt D)/2$, so $γ=at+s(\sqrt D-b_-)/2$. The embedding inequalities give $|s|<2$. The case $s=0$ is integral in embedding 1, and $s=1,-1$ force $t\le0,t\ge1$ resp., violating the second bound. The multiplier gap thus forces a visit to 1, certifying generation and units modulo sign. Undo multipliers/content. Their $\le D+O(1+\ln Z)$ products use polynomial bits.

For biquadratic J compute $(Jτ_i(J))\cap O_{F_i}$ for the fixing involutions. If $J=(β)$ contraction gives $(N_{E/F_i}β)$ of norm $a=NJ$. Require the norm matches and recover quadratic generators $γ_i$. A real subfield unit norms to its square there and $\pm1$ elsewhere. Multiplying by them makes real norms $\pmγ_i,\pmγ_i\varepsilon_i$ simultaneously. Per imaginary field enumerate $γ_i$ times its finite units. For norm choices $δ_i$, root $\pmδ_1δ_2δ_3/a$ since $\prod_iN_{E/F_i}β=β^2 N_{E/ℚ}β$. For $J=O_E$ this lists unit cosets.

To root $u+v\sqrt d$, if $v=0$ root u or $u/d$. Else root $u^2-dv^2$ below, per root s take $x^2=(u+s)/2$, $y=v/(2x)$, and verify. Verify roots and generated ideals. Test order/gcd on integers through $Y_*$, generators found, quadratic units and biquadratic unit coset reps. Other costs polynomial in cutoffs, discriminants and $\ln N$.

In K choose inverse-class representative b of norm $\le\sqrt{D_K}$ by Minkowski. Define the sign of q-coprime a by the tested generator of ab; unit tests make well-defined. Multiplicativity reduces to the principal ratio $b_1b_2/b_{12}$, integral after times $N b_{12}$ with norm $\le D_K^{([K:ℚ]+1)/2}$. For $F\subset E$ clear $b_F O_E/b_E$ by $N b_E$ at norm cost $\le D_F D_E^{3/2}$. These and rational factors fit cutoffs since $\ln Y>12\ln P$ eventually. $\ln Z_E\le(6+o(1))\sqrt{n\ln2}\ln n$ places $Z_E$ below remaining prime factors. Compatible radicals give compatible evaluations; sign zero at excluded primes.

For $r\nmid Pq$, radical signs g give split labels $g^\perp$. If $χ(r)=1$ the split signs agree and are $(-1)^{b\cdot w}$ there: split ideals extend to pairs with one common ideal in compositum, and three signs multiply to $χ(r)$. For norm $r^j$ the Walsh coefficients are nonnegative: with $χ(r)=1$ put $(j+1)/2$ at w and w+g for odd j, or $(j+2)/2,j/2$ at 0,g for even j. With $χ(r)=-1$ use zero for odd j and value at 0 or g giving inert sign $(-1)^{j/2}$ for even j. Tests ensure zero coefficient at least 1 for $r\le Y$. Products convolve with mass at most divisor count. Orthogonality minus the b=0 term bounds the averaged field sum below by $\Psi_{Pq}(X,Y)-X(1+\ln X)/(2^K-1)$. Products of u primes in $(Y/2,Y]$ give $\Psi_{Pq}\ge X/[2(3\ln X)^u]$ by PNT and $u!\le u^u$. Since $u\ln(3\ln X)\sim(\ln2)\sqrt L/100$ and $K\ln2\sim(\ln2)\sqrt L$, this is $Xe^{-O(\sqrt L)}$ after subtraction.

Let $S_F(W)$ sum signs of integral F-ideals of norm $\le W$ before exclusions. Fix the inverse representative $\mathfrak b$ in each class, $N_b\le\sqrt D$, coprime to q. The ideals are $(γ)/\mathfrak b$ for $0\neγ\in\mathfrak b$ modulo units and $|Nγ|\le N_b W$. Their signs are $χ(γ\bmod q)$ under radical map, zero if nonunit. Tested units and principal ratios above ensure well-defined multiplicative signs.

Use an imaginary half-open angular sector modulo units. In real F choose $σ_1γ>0$, $0\le t=\tfrac12\ln|σ_1γ/σ_2γ|<\ln\varepsilon_F$ for the fundamental unit. Split into $O(D^2)$ unit-length t-intervals by the $O(D)$ reduction multipliers of log size $O(\ln D)$. At left endpoint $t_0$ stretch by $(e^{-t_0},e^{t_0})$. The rays and norm hyperbola bound each region in radius $R=O(\sqrt{N_bW})$, with perimeter $O(R)$, as in imaginary sector. Stretched norm-a ideal lattices have determinant $\asymp a\sqrt D$ and minimum $\gg\sqrt a$ by norms; reduced cell diameter is $O(\sqrt{Da})$. Tile by $O(ε^{-2})$ squares, side $l\asympε R$, $ε=q^{-1/4000}$. Since $ε l\gg\sqrt{DN_b}$, boundary cells lose $O(ε W)$.

For $q^{.3}\le W\le q^{.4}$ average $βω$: $β∈O_F$ in ordinary embeddings $\le A_1=ε l/(4\sqrt{N_b}B_1)$, $ω\in\mathfrak b$ in stretched embeddings $\le\sqrt{N_b}B_1$, $B_1=q^{1/32}$. Counts are $\asymp A_1^2/\sqrt D,B_1^2/\sqrt D$. A nonunit beta lies in a kernel ideal of norm p, with $O(A_1^2/(p\sqrt D)+A_1/\sqrt p+1)$ points by reduced cells, negligible for $p\mid q$. Moves $O(ε l)$ cost $O(ε l^2/N_b)$ points. Omit zero at cost one.

Quotient multiplicities $ν(z)$ for $(γ,β)$ have sum $O(A_1^2l^2/(DN_b))$. Collisions put $γ_1β_2-γ_2β_1$ in intersection of $\mathfrak b$ and kernel, of norm $N_bq$, with norm $O(N_bWA_1^2)=o(N_bq)$. products coincide. Swapping the two betas bounds collision energy by product energy. A nonzero product w has ≤ $τ(|Nw|)^2$ choices of ideal $(β)$, each with $O(\ln q)$ possible unit associates: the ordinary box and integral nonzero norm bound the embedding logs, and regulator is bounded below. As $|Nw|<q^2$, $\sumν^2\ll q^{.006}\sumν$.

For $T(z)=\sum_ωχ(z+ω)$ use its 16th moment. At p, $ω$ fibres have spacing $\gg\sqrt{N_bp}$ by the intersection norm, size $O(B_1^2/p)$ for $p\le8B_1^2$ and injectivity above. Even residues at largest p require actual pairs, cost $O(qB_1^{16})$. Odd at every p costs $O(\sqrt q B_1^{32})$ by Weil and CRT. Even at small p gives $O(B_1^{32}/p^8)$ tuples by pairing fibres, each costing $O(p\sqrt{q/p})$. $\sum|T|^{16}=O(q^{3/2})$. Unit beta rewrites the shifted sum with absolute bound $\sumν|T|$ divided by both shift counts. Hölder on $\sumν,\sumν^2,\sum|T|^{16}$ with powers $7/8,1/16,1/16$ gives
$$
 O((l^2/N_b)D^{1/16}ε^{-3/8}B_1^{-15/8}W^{-1/8}q^{3/32+3/8000}).
$$
Its q exponent beyond $l^2/N_b$ is $\le-1/640$ for $D\le q^{1/200}$. Sum squares, intervals and $O(D)$ classes, with errors, yielding $S_F(W)=O(D^3Wq^{-1/4000})$. Excluding primes over P uses $O(4^K)$ Euler inclusion–exclusion terms dividing W by $\le P^2$, with sign coefficients bounded by one. The kernel already zeros one ideal over each $p\mid q$. Only other ideal over smaller p can have norm $\le X$. For $p\le q^{.02}$ include its exclusion since $X/(pP^2)\ge q^{.3}$; else its sum is $O((X/p)(1+\ln X))$ by the divisor count. Restricted bound $O(4^KD^3 Xq^{-1/4000})$, with $4^KD^3=q^{o(1)}$, contradicts the averaged lower bound. Use $e^{O(\sqrt L H)}$ tests. Short-factor products with $M_*$ use shifted additions; stream exponent bits at polynomial cost per bit.
