---
title: "A strict refinement gap for two-material absorption bounds in a half-wave film"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-6523"
---

# Result

The first bisection alone strictly improves the optimized global Lagrange bound for an explicit family of passive two-material films. We give a finite-parameter lower bound on this reduction and determine the leading term of the reduction under unlimited dyadic refinement in a weak-response limit.

Use normal incidence, a film of thickness half the vacuum wavelength, and two scalar susceptibilities
$$
 \chi_\pm^{-1}=\pm A-i\gamma,\qquad A\ge 1/4,\qquad \gamma>h:=\pi/4.
$$
Both have strictly positive imaginary part. Let $B_j$ denote the exact dual bound on the fraction of incident power absorbed at dyadic level $j$ in the normal-incidence multilayer model of [1]. Set $B_\infty=\lim_j B_j$.

**Theorem.** With $M=\pi/2$, put
$$
 c=\frac1{\gamma+h},\quad m=\frac{\gamma(\gamma-h)}{\gamma+h},\quad
 D=|1-2\gamma c|+2Mc,\quad
 C=\frac{m c^4}{D^2+2h(\gamma+M)c^2}.
$$
Then
$$
 B_0=\frac{\pi\gamma}{(\gamma+h)^2},\qquad
 B_0-B_j\ge C V_j,\qquad
 B_0-B_\infty\ge C\left(\frac{\pi^3}{48}+\frac{5\pi}{32}\right)>0,   \tag{1}
$$
where $V_j$ is the squared $L^2$ norm of the level-$j$ dyadic averages of
$$
 t(x)=(x-\pi/2)/2-\sin(2x)/4,\qquad 0\le x\le\pi .
$$
In particular $V_1=\pi(\pi/8+1/(2\pi))^2>0$. Moreover, for any fixed $A\ge\pi$ as $\gamma\to\infty$,
$$
 B_0-B_j=\frac{V_j}{\gamma^3}+O(\gamma^{-4})                      \tag{2}
$$
uniformly in $j$, including $j=\infty$, where $V_\infty=\pi^3/48+5\pi/32$. This determines the leading coefficient for a change in the **dual bounds**. For $A\ge3/4$ and $\gamma\ge40\pi$, Sections 5 and 6 give every $B_j$, including the limit, by a contraction with a geometric error bound. **Every bisection level strictly improves the optimum** in this range. With $\ell=\pi 2^{-j}$, we prove
$$
 0.007\ell^2/\gamma^3\le B_j-B_{j+1}\le 0.61\ell^2/\gamma^3,\qquad j=0,1,\ldots .
$$
The tail $B_j-B_\infty$ satisfies the same inequalities with both constants multiplied by $4/3$. The result makes no assertion about attainability of these absorption fractions by a physical film. We have not determined the difference for general material pairs, arbitrary thickness or the dipole-excited square.

# Model and normalization

Choose units with vacuum wave number, vacuum impedance and light speed one. In the one-dimensional tangential sector set
$$
 f(x)=e^{ix},\qquad
 (GP)(x)=\frac i2\int_0^\pi e^{i|x-y|}P(y)\,dy.
$$
This kernel inverts $-\partial_x^2-1$ with outgoing conditions as in [1]. We use the $L^2$ inner product conjugate in its first entry. If full vector currents in the one-dimensional film are retained, take $f$ in one tangential polarization and $G$ diagonal with the displayed kernel on both tangential components and $-I$ on the normal one. Every estimate below still holds. We use the translationally invariant film sector throughout.

Let $P_\pm$ be the two material polarization fields and $P=P_++P_-$. The absorbed fraction is $\gamma(\|P_+\|^2+\|P_-\|^2)$ by [1, (S14)] and unit incident field (incident flux $1/2$). Write $S$ also for multiplication by the indicator of a dyadic subinterval. The single-frequency, single-illumination constraints of [1, (S1)] include the complex orthogonality $\langle P_+,SP_-\rangle=0$ and
$$
 \langle f,SP\rangle
 -\sum_{\pm}(\pm A+i\gamma)\|SP_\pm\|^2
 +\langle P,SG^*P\rangle=0.                                         \tag{3}
$$
The material coefficient here is explicitly $\chi_\pm^{-1\,*}$ as in the single-material equation (1) of [1] and the supplementary dual matrices. This specifies our convention where the inverse is omitted in the displayed multimaterial constraint. The printed order of the projection and adjoint propagator can matter locally. We prove the theorem for (3) and also for the order $G^*S$ in its last term, as obtained by testing the local electric-field equation directly. No commutation of $S$ with the Green operator is assumed. Parent-cell constraints follow by summing the finest cells.

For real piecewise constant weights $b$ define
$$
 L_b(P)=\operatorname{Im}\langle f,bP\rangle
       -\gamma\langle P,bP\rangle-Z_b(P),\qquad
 Z_b(P)=\operatorname{Im}\langle P,G bP\rangle .                     \tag{4}
$$
For the other order use $Z_b=\operatorname{Im}\langle P,bG P\rangle$. Then $L_b=0$ by (3) and orthogonality. The dual is bounded above by
$$
 \sup_P \mathcal L_b(P),\qquad
 \mathcal L_b(P)=\gamma\|P\|^2+L_b(P).                                \tag{5}
$$
Indeed adding $2\gamma\operatorname{Re}\langle P_+,(1-b)P_-\rangle$ as orthogonality multipliers converts the original objective plus the imaginary constraints into exactly this expression on arbitrary trial fields. If one defines the dual infimum using only strictly coercive negative quadratic parts, mix this finite certificate with an arbitrarily small fraction of the global imaginary multiplier $2$ **without** the orthogonality correction. The latter has quadratic part $-\gamma\sum_\pm\|P_\pm\|^2-2\langle P,HP\rangle$, where $H=(G-G^*)/(2i)\succeq0$. The supremum of the mixture is bounded by the mixture of suprema. Taking the fraction to zero proves (5) in either convention. Conversely every feasible pair of fields gives a lower bound on the dual by weak duality.

# Global optimum and local obstruction

We have $\|G\|\le M$ by the kernel bound, $|G f|,|G^* f|\le M$ pointwise, and on tangential components $H$ has kernel $\cos(x-y)/2$. It is positive and $H f=h f$ because $\cos x,\sin x$ are orthogonal of squared norm $\pi/2$. Set
$$
 \lambda=2\gamma c,\qquad P_0=i c f,\qquad
 Q=\gamma(\lambda-1)I+\lambda H\succeq m I.
$$
Direct completion of squares using $Q P_0=i\lambda f/2$ gives
$$
 \mathcal L_\lambda(P_0+v)=\pi\gamma c^2-\langle v,Qv\rangle.            \tag{6}
$$
In particular $L_1(P_0)=0$. The real part of (3) on the whole film requires the occupied mean inverse real susceptibility to equal $-1/4$. Indeed
$$
 \overline{f(x)}(Gf)(x)=-\tfrac12\sin^2 x+i[h+t(x)]                     \tag{7}
$$
by splitting the integral at $x$, and $\operatorname{Re}\langle f,P_0\rangle=0$. Assign $P_0$ to the plus material on a fraction $(1-1/(4A))/2$ of the interval, and to the minus material on the rest. This defines two disjoint-support fields satisfying the global constraints and achieving (6). This proves the formula for $B_0$. The split is a feasible pair for the relaxation.

For the order $bG$ in (4), (7) shows that the local imaginary residual for $P_0$ is $-c^2 t(x)$. For $Gb$ it is $+c^2 t(x)$ since the two local contributions to $Z$ average to $\operatorname{Re}[\overline P_0 HP_0]=h c^2$. Write $\tau=t$ for $bG$ and $\tau=-t$ for $Gb$. Let $v_j$ be the cell averages of $\tau$. Then
$$
 \|v_j\|_\infty\le h,\quad \|v_j\|_2^2=V_j,\qquad
 L_{v_j}(P_0)=-c^2 V_j.                                             \tag{8}
$$
Here $t$ is increasing with derivative $\sin^2x$, and has mean zero. Integration yields the stated $V_1$ and $V_\infty$. Convergence of the averages is uniform by continuity of $t$.

Choose $b=\lambda+\eta v_j$ with $\eta>0$. The term in $L_{v_j}(P_0+v)$ linear in $v$ has absolute value at most $D\sqrt{V_j}\|v\|$. Indeed the incident and material terms combine with coefficient $1-2\gamma c$, while one cross term from $Z$ uses the operator bound and the other the pointwise bound for $G f$ or $G^* f$. The quadratic remainder is bounded by $h(\gamma+M)\|v\|^2$. Equations (5)–(8) therefore give
$$
 B_j\le B_0-V_j\left(\eta c^2-
       \frac{\eta^2 D^2}{4(m-\eta h(\gamma+M))}\right)
$$
provided the denominator is positive. Take
$\eta=2mc^2/[D^2+2h(\gamma+M)c^2]$. The bracket is $C$ in (1). This proves the strict lower bound on the reduction at every nontrivial dyadic level. Since the dual infima decrease and the zero fields are feasible, their limit exists. Taking limits proves (1).

# A matching family of feasible currents

Put $\epsilon=1/\gamma$ and let $\Pi_j$ denote dyadic averaging on the film. Define a real kernel
$$
 K(x,y)=\tfrac12\cos(|x-y|+y-x)
$$
for order $bG$, taking its transpose for order $Gb$. Put $K_j=\Pi_j K\Pi_j$. Both its $L^\infty$ norm and its $L^2$ operator norm are at most $M$. Directly from (7) and the identity for $H$,
$$
 K_j 1=h+v_j,\qquad K_j^*1=h-v_j.                                    \tag{9}
$$
For $\gamma\ge2\pi$ define the real piecewise constant amplitude and total polarization
$$
 u=(I+\epsilon K_j)^{-1}1,\qquad P=i\epsilon u f .
$$
The Neumann expansion gives $\|u-1\|_\infty\le1/3$. The imaginary equation holds on every cell $S$ because
$$
 L_{\mathbf1_S}(P)=\epsilon\int_S u(1-u-\epsilon K_j u)\,dx=0.
$$
In this identity the averaging on the output of $K$ is valid since $u$ is constant on $S$. In the transposed case the projected factor comes from the input variable of $G$.

The real equation has no incident contribution. On each cell let $\rho_S$ denote the real part of the Green term in (3) divided by $\int_S |P|^2$. In either order,
$$
 |\rho_S|\le M\frac{\max u}{\min u}\le 2M=\pi.
$$
This uses the pointwise absolute kernel bound $1/2$ and the positive lower bound on $u$. For $A\ge\pi$ assign $P$ to the plus material on an interval occupying the fraction $(1+\rho_S/A)/2$ of each cell, and to the minus material on the rest. Since $|P|$ is constant there, the split gives precisely the required mean real coefficient. The two currents have disjoint supports, so all orthogonality constraints hold. Their sum is unchanged, preserving both Green terms. They are feasible **at level $j$**. A different split may be used at the next level.

By weak duality $B_j\ge \epsilon\int u^2 dx$. Uniformly over all levels,
$$
 u=1-\epsilon K_j1+\epsilon^2K_j^2 1+O_{L^\infty}(\epsilon^3)
$$
with remainder at most $(\epsilon M)^3/(1-\epsilon M)$. By (9) the coefficient of $\epsilon^2$ in $\int u^2$ is
$$
 \|h+v_j\|^2+2\langle h-v_j,h+v_j\rangle=3\pi h^2-V_j.
$$
It follows that
$$
 B_j\ge \pi\epsilon-2\pi h\epsilon^2+(3\pi h^2-V_j)\epsilon^3+O(\epsilon^4).
$$
Compare with $B_0=\pi\epsilon/(1+\epsilon h)^2$ and $C=\epsilon^3(1+O(\epsilon))$ to obtain (2), including its limiting version by the uniform remainder.

For a finite-parameter bracket when $\gamma\ge2\pi$ and $A\ge\pi$, the same construction also gives
$$
 C V_\infty\le B_0-B_\infty\le
 B_0-\epsilon\|(I+\epsilon K)^{-1}1\|_2^2 .
$$
Indeed $K_j$ converges to $K$ in Hilbert–Schmidt norm by approximation of its continuous kernel, and the inverses are uniformly bounded. This bracket needs only one scalar integral equation on the right.

# Exact values at all levels in a weak-response region

For $A\ge3/4$ and $\gamma\ge40\pi$ the following contraction gives each $B_j$ exactly as a function of the material parameters. It has a uniform error estimate in iteration count. This part does not use an extrapolation from discretized bounds.

Work first in the incident tangential component. Let $U$ denote multiplication by $f=e^{ix}$ and put
$$
 L=U^*G U\quad\text{for }bG,\qquad
 L=-U^*G^*U\quad\text{for }Gb,\qquad
 T_b=\frac{bL-L^* b}{2i}.
$$
Here $b$ denotes both a real function and its multiplication operator. The signs ensure $Z_b(i\epsilon U z)=\epsilon^2\operatorname{Im}\langle z,bLz\rangle$ in either convention. Both $L$ and $L^*$ take continuous functions to continuous functions and have supremum norm at most $M$. With $P=i\epsilon U z$, the dual functional (5) divided by $\epsilon$ becomes
$$
 \int b\,\operatorname{Re} z\,dx-\langle z,[(b-1)I+\epsilon T_b]z\rangle.
$$
Use $\Pi=\Pi_j$, with $\Pi_\infty=I$. Seek bounded $b$ real and $z$ complex satisfying
$$
 [(b-1)I+\epsilon T_b]z=b/2,\qquad
 \Pi d(z)=0,\quad \Pi b=b,
                                               \tag{10}
$$

where $d(z)=\operatorname{Re} z-|z|^2-\epsilon\operatorname{Im}(\overline z\, Lz)$. The condition $\Pi d(z)=0$ imposes the imaginary constraints on the chosen cells, while stationarity must hold for all current variations.

Start with $(u_0,v_0)=(0,0)$. From $(u,v)$ form
$$
 \begin{aligned}
 F&=-vu-\epsilon T_{2+v}(1+u),\\
 R&=-|u|^2-\epsilon\operatorname{Im}\big[(1+\overline u)L(1+u)\big],\\
 v'&=2\Pi(\operatorname{Re} F-R),\qquad u'=F-v'/2.
 \end{aligned}                                                        \tag{11}
$$
Iterate this map on the closed ball of radius $r=1/60$ in the norm $\max(\|u\|_\infty,\|v\|_\infty/2)$ on bounded measurable functions modulo equality almost everywhere, with $v$ real. Put $\delta=\epsilon M\le1/80$. For two inputs at distance $a$, expanding differences one factor at a time gives
$$
 \|\Delta F\|_\infty\le [4r+4\delta(1+r)]a,\qquad
 \|\Delta R\|_\infty\le [2r+2\delta(1+r)]a .
$$
Here $\|T_b\|_{\infty\to\infty}\le M\|b\|_\infty$. Since the output distance is at most $2\|\Delta F\|_\infty+\|\Delta R\|_\infty$, the Lipschitz constant is at most $10r+10\delta(1+r)<0.3$.

At the origin $F_0=-2h\epsilon$ and $R_0=-\epsilon(h+\tau)$, because $Hf=hf$ and (7) holds. The first output has norm at most $\delta$. Subtracting the products at zero gives
$$
 2\|F-F_0\|_\infty+\|R-R_0\|_\infty
 \le 5r^2+5\delta(2r+r^2)<r-\delta .
$$
This last inequality proves invariance of the ball. At the unique fixed point $X_j=(u,v)$ in this ball, $z=1+u$, $b=2+v$ solve (10) since $u+v/2=F$ and $\Pi\operatorname{Re} u=\Pi R$. The $L^2$ operator bounds imply
$$
 0.94 I\preceq A_j:=(b-1)I+\epsilon T_b\preceq1.06 I
$$
since $\|A_j-I\|\le2r+2\delta(1+r)$. These estimates also hold on the unused vector components, which have zero incident source and zero optimizer.

**Exactness at finite levels.** Work at any fixed finite $j$. On each cell $S$ of that level, the real Green plus incident contribution in (3) divided by $\int_S |P|^2$ must lie in $[-A,A]$ for the material split. Here the incident contribution need not vanish because $z$ is complex. Pointwise, after division by $\epsilon^2 |z|^2$, its absolute value is bounded by $|\operatorname{Im} z|/(\epsilon |z|^2)$. The following cancellation controls this term uniformly. For $bG$, the pointwise real incident-plus-Green contribution divided by $\epsilon^2$ is $-\operatorname{Im} z/\epsilon+\operatorname{Re}(\overline z Lz)$. For $Gb$, the second term has a minus sign because $L=-U^*G^*U$.

In either convention $T_2 1=2h$ is real since $Hf=hf$. Taking the imaginary part of the fixed-point equation $u+v/2=F$ and expanding about $T_2 1$ yields
$$
 \frac{\|\operatorname{Im}u\|_\infty}{\epsilon}
 \le M\frac{2r+2r(1+r)}{1-2r}.
$$
Also $|\operatorname{Re} L1|\le 1/2$ pointwise by (7) and $(G-G^*)f=2ih f$. Therefore $|\operatorname{Re}(\overline z Lz)|\le 1/2+M(2r+r^2)$. The real Green term may have the opposite sign for the second convention, which preserves this bound. Together these estimates put the absolute ratio on every cell below
$$
 \frac{M(4r+2r^2)/(1-2r)+1/2+M(2r+r^2)}{(1-r)^2}<3/4 .
$$
Use the same fraction rule as before, now splitting the cell in the nonatomic measure $|P|^2 dx$. This gives feasible fields at level $j$ with absorbed fraction $\epsilon\int |z|^2$. Conversely $b$ is a permitted piecewise constant multiplier at level $j$. Positivity of $A_j$ and (10) give the supremum of the Lagrangian at $z$, where its constraint contribution is zero. Thus, writing $z_j=1+u$ at the level-$j$ fixed point,
$$
 B_j=\epsilon\int_0^\pi |z_j(x)|^2\,dx .                           \tag{12}
$$

The formula holds also at infinity. The limiting map preserves continuity, so $X_\infty$ obtained from zero is continuous. Write $g_\infty=\operatorname{Re}F(X_\infty)-R(X_\infty)$. At $X_\infty$ the finite and limiting maps differ by $\|(I-\Pi_j)g_\infty\|_\infty$ in the product norm. Consequently
$$
 \|X_j-X_\infty\|\le \|(I-\Pi_j)g_\infty\|_\infty/0.7\to0 .
$$
This proves (12) by taking limits. It does not require a single material split feasible at all levels. Replacing the fixed point in (12) by the $n$th iterate changes the result by at most $2\pi\epsilon(1+r)r(0.3)^n$, since the initial error is at most $r$. This estimate assumes exact integration. Each finite iterate can be evaluated symbolically by splitting the integral kernels at $x=y$ and at the cell endpoints, then integrating sums of polynomials times exponentials. The numerical controls supplied separately use finite quadrature.

# Error and strict improvement at every bisection

Fix a finite level $j$ and denote its fixed-point multiplier by $b_j$. Let $d_j=d(z_j)$, so $\Pi_j d_j=0$. The finer optimizer satisfies the coarser imaginary constraints. Its coarser optimal Lagrangian value is therefore its own absorption. Completing the square gives the identity
$$
 B_j-B_{j+1}=\epsilon\langle z_j-z_{j+1}, A_j(z_j-z_{j+1})\rangle.      \tag{13}
$$

**Variation inside a cell.** For bounded $w$, the derivatives of $Lw$ and $-L^*w$ are the integrals of $e^{2i(y-x)}w(y)$ over the complementary intervals $[0,x]$ and $[x,\pi]$, in one order or the other. This follows by differentiating the split kernels. The terms at the moving endpoint cancel. Stationarity therefore gives a continuously differentiable representative for $z_j$ inside each cell, because $b_j$ is constant there and $b_j-1\ge1-2r$. Differentiate in the cell and subtract $(T_2 1)'=0$. In the two derivative integrals the remaining factors $b_j(x)z_j(y)-2$ and $b_j(y)z_j(y)-2$ have absolute value at most $4r+2r^2$. Their integration lengths sum to $\pi$, so
$$
 |z_j'|\le\epsilon\frac{\pi(4r+2r^2)}{2(1-2r)}<0.110\epsilon .
$$
Since $|(L1)'|\le 1$, $|(Lw)'|\le\pi\|w\|_\infty$ and $d(1)=-\epsilon(h+\tau)$, expanding the derivative of $d_j-d(1)$ gives
$$
 |d_j'+\epsilon\tau'|
 \le (1+2r+\delta(1+r))|z_j'|+\epsilon[r+(1+r)\pi r]<0.19\epsilon .
$$

**Detecting this variation.** Write $\ell=\pi 2^{-j}$. On each parent interval $I$ the two child means of $d_j$ are opposite. Integration by parts gives their magnitude as $\ell/4$ times the absolute mean derivative for the probability density $4\min(x-\inf I,\sup I-x)/\ell^2$. This uses only the one-sided limits in that cell. At $j=0$ the resulting average of $\sin^2 x$ is at least $1/2$ since both the density and $\sin^2x$ increase toward the center. At $j=1$ it equals $1/2$ by reflection within either half. For $j\ge2$ the cells inside $[\pi/4,3\pi/4]$ have $\sin^2 x\ge1/2$ throughout. In every case the cells with average at least $1/2$ occupy length at least $\pi/2$. Thus $\tau'=\pm\sin^2 x$ gives
$$
 \|\Pi_{j+1}d_j\|_2\ge 0.31\epsilon\ell\sqrt{\pi/2}/4,\qquad
 \|\Pi_{j+1}d_j\|_\infty\le1.19\epsilon\ell/4 .
$$

On this ball the $L^2$ Lipschitz constant of $d(z)$ is bounded by $1+2r+2\delta(1+r)<1.06$, by expanding in $z-1$ and using both operator bounds on $L$. Because $\Pi_{j+1}d_{j+1}=0$,
$$
 \|z_j-z_{j+1}\|_2\ge\|\Pi_{j+1}d_j\|_2/1.06 .
$$
Conversely at $X_j$ we have $\operatorname{Re}F-R=(b_j-2)/2-d_j$. Hence the consecutive maps applied to $X_j$ differ in product norm by exactly $\|\Pi_{j+1}d_j\|_\infty$. Contraction gives
$$
 \|z_j-z_{j+1}\|_2\le\sqrt\pi\|\Pi_{j+1}d_j\|_\infty/0.7 .
$$
Combining these estimates with (13) and $0.94 I\preceq A_j\preceq1.06 I$ yields the two stated bounds. Summing the geometric series proves the bounds on the remaining error.

# Relation to earlier work

The [Physics Commons problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-006523/) asks for the effect of local refinement on the multimaterial dual. [1] [Amaolo et al., *Can photonic heterostructures provably outperform single-material geometries?*](https://arxiv.org/abs/2307.00629v2), Eq. (2), supplementary equations (S1), (S14) and Fig. S1, discuss this hierarchy and the weak numerical dependence on refinement seen for their particular pairs. Our susceptibilities form a different explicit family. The result rules out a general invariance of the two-material bound under local refinement. It does not resolve the numerical examples with those specific material pairs.
