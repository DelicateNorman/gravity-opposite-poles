# Maximum gravity at two opposite poles

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST)

A fixed volume of homogeneous material can take any convex shape between two parallel planes. A test particle touches each plane at a prescribed point, and the two points are on a common normal. Which body makes the smaller of the two inward gravitational pulls as large as possible?

## Result

The same body uniquely maximizes both the smaller pull and the average pull, even allowing asymmetric competitors. It has rotational symmetry and two identical ends. At low volumes a cylindrical belt joins the ends. Above a critical volume the belt disappears and a single level surface describes the whole lateral boundary.

Fix the distance between the planes as length unit. The cylinder disappears when its radius reaches $1/\sqrt 6$. At still larger volumes the two tips broaden into flat disks. The proof gives all profiles by a single parameter, including both transitions.

The usual symmetry argument alone leaves an obstacle. Averaging reflected sectional areas preserves volume but may destroy convexity. Averaging reflected radii preserves convexity but usually loses volume. Section 5 uses a chord of the radius profile and bounds the gain from a tilt of that chord.

\begin{center}
\includegraphics[width=.95\linewidth]{profiles.pdf}
\end{center}

At common scale, meridians at $P=1.5,5/3,4.15$ in (1). Dots mark the poles.

## Open extension

If the two pulls receive unequal positive weights, does the maximizing shape remain unique, with at most one conical or cylindrical belt between two level surfaces of the weighted kernel? Section 6 states the precise question.

\newpage

# 1. The physical model

Let $B$ be a compact convex body of volume $V>0$ in the slab $0\le z\le1$ containing the points $(0,0,0)$ and $(0,0,1)$. For a point $(\xi,z)$ in the body, $\xi\in\mathbb R^2$, define the inward components of acceleration by
$$
 g_i=G\rho\int_B\frac{|z-i|}{(|\xi|^2+(z-i)^2)^{3/2}}\,d^2\xi\,dz,
 \qquad i=0,1.
$$
Here $G$ is the gravitational constant and $\rho>0$ is the uniform density. These integrals are finite because the singularity is locally integrable in three dimensions. If the physical pole separation is $L$, use $V=V_{\rm physical}/L^3$ and multiply the resulting accelerations by $L$.

## Centering each section

Write the area at height $z$ as $\pi R(z)^2$. Relative to any other section of that area, the centered disk strictly increases both integrals unless the section already agrees with the disk almost everywhere. Indeed each kernel is strictly decreasing in $|\xi|$ for $0<z<1$. Compare the excess and missing sets with the value at the circle.

Convexity includes the Minkowski interpolation of two sections in the intermediate section. The planar Brunn–Minkowski inequality thus makes $R$ concave. Conversely every continuous nonnegative concave radius defines an admissible body of revolution at its own positive volume. At the end planes take one-sided limits, which give the closed body. Equality up to null sets determines any convex body with interior, by taking the closure of the interior.

Set $h=R^2$. Integrating the radial coordinate gives
$$
 \frac{g_0+g_1}{2\pi G\rho}=\int_0^1 f(z,h(z))\,dz,\quad
 \frac V\pi=\int_0^1 h(z)\,dz,
$$
$$
 f(z,h)=2-\frac z{\sqrt{z^2+h}}-\frac{1-z}{\sqrt{(1-z)^2+h}}.
$$
For $0<z<1$ this function is increasing and strictly concave in $h$.

\newpage

# 2. The optimizer

Define
$$
 K(z,h)=2f_h(z,h)=\frac z{(z^2+h)^{3/2}}+
 \frac{1-z}{((1-z)^2+h)^{3/2}}.
$$
For $\lambda>0$ let $h_\lambda(z)$ be the positive solution of $K(z,h)=\lambda$ when it exists and zero otherwise. This is the unique maximum point of $f(z,h)-\lambda h/2$ for $h\ge0$.

**Theorem.** Choose a parameter $P>1$ and put
$$
 D=\max\left(0,\frac{P(5-3P)}{P+1}\right),\quad
 x=\frac{1-\sqrt{PD}}2,\quad H=\frac{(P-1)(1-D)}4,\quad
 \lambda=\frac8{\sqrt P(P-D)}.
 \tag{1}
$$
The maximizing body has centered circular sections with squared radius
$$
 h_*(z)=
 \begin{cases}
 h_\lambda(z),&0<z<x\ \text{or}\ 1-x<z<1,\\
 H,&x\le z\le1-x .
 \end{cases} \tag{2}
$$
Use the unique $P$ for which $\pi\int h_*=V$. Take one-sided limits at the poles. The maximizer is unique for the average and for the smaller component. Their common optimal value is $\pi G\rho\int f(z,h_*)\,dz$.

For $1<P<5/3$ one has $0<x<1/2$. For $P\ge5/3$ the whole open interval uses $h_\lambda$. The radius at either pole is zero for $\lambda\ge1$, and is $\sqrt{\lambda^{-2/3}-1}$ otherwise. This follows by taking the limit in the level equation, since at fixed $h>0$ the kernel at the pole tends to $(1+h)^{-3/2}$. Flat faces therefore start above $P=4$.

We first establish the geometry and admissibility, then prove the global inequality. Only the latter needs to treat asymmetric profiles.

\newpage

# 3. Joining the level surface to a cylinder

For $0<z<1/2$ and any fixed $h>0$, put
$$
 X=\sqrt{z^2+h},\quad Y=\sqrt{(1-z)^2+h},\quad
 p=X+Y,\quad d=Y-X,\quad U=p^2,\quad W=d^2.
$$
Then $z=(1-pd)/2$ and $4h=(U-1)(1-W)$. The average of $K(\cdot,h)$ between $z$ and $1/2$ is
$$
 M(z,h)=\frac{1/X-1/Y}{1/2-z}=\frac2{pXY}.
$$
Subtracting gives
$$
 K-M=-\frac{8W}{p(U-W)^3}\big[(U+1)W+3U^2-5U\big]. \tag{3}
$$
For fixed $h$, $U$ decreases strictly as $z$ increases to $1/2$, by strict convexity and symmetry of $X+Y$. The bracket increases strictly in $U$ since $W=1-4h/(U-1)$ and $U>1$.

For $1<P<5/3$, the choice $U=P$, $W=D$ in (1) makes the bracket zero. It corresponds to $z=x$, $h=H$, with $0<PD<1$ since $1-PD=(P-1)^2(3P+1)/(P+1)$. Thus
$$
 K(x,H)=M(x,H)=\lambda,\qquad
 \int_x^{1/2}(K(z,H)-\lambda)\,dz=0. \tag{4}
$$
The bracket is positive before $x$ and negative after it. Since $M_z=(M-K)/(1/2-z)$, the average $M$ has a strict maximum at $x$. For $P\ge5/3$, $x=1/2$ and $K(1/2,H)=\lambda$. At that fixed $H$ the bracket is positive on the open left half, by its central limit.

\newpage

## One change of sign on the belt

Suppose $1<P<5/3$. We claim that for some $y\in(x,1/2)$
$$
 K(z,H)>\lambda\quad(x<z<y),\qquad
 K(z,H)<\lambda\quad(y<z\le1/2). \tag{5}
$$
For this it suffices to show that $K(\cdot,H)$ first increases, then decreases on the left half. Indeed $K_z(x,H)>0$ follows by differentiating (3) at $x$, where $M_z=0$. The zero integral (4) then gives (5).

Here is an explicit sign check. Write $m=4H\in(0,2/3)$ and $v=U-1-m>0$, which decreases to zero at the center. Substituting $W=1-m/(U-1)$ into the derivative gives
$$
 K_z(z,H)=\frac{16d}{(U-W)^5(U-1)^3}\sum_{j=0}^6 b_jv^j,
$$
where in descending order the coefficients are
$$
\begin{aligned}
 b_6&=-6,& b_5&=-21m-8,\\
 b_4&=-5m(3m-2),& b_3&=2m(15m^2+45m+16),\\
 b_2&=2m^2(30m^2+65m+29),\\
 b_1&=m^2(m+1)^2(39m-8),\\
 b_0&=3m^3(m+1)^2(3m-2).
\end{aligned}
$$
Descartes' rule gives at most two positive roots counted with multiplicity. The sign is negative near $v=0$ and positive at $z=0$ by $K_z(0,H)=H^{-3/2}+(2-H)/(1+H)^{5/2}$. Hence there is exactly one root on the intervening interval. This proves the claim.

\newpage
# 4. Convexity of the proposed body

As $P$ increases from $1$ to $5/3$, $x$ increases strictly from $0$ to $1/2$ by the formula for $1-PD$. The value $H$ increases strictly from zero to $1/6$, and $\lambda$ decreases strictly from infinity to $8/(5/3)^{3/2}$. These monotonicities of $H$ and $\lambda$ continue for larger $P$, with limits infinity and zero.

For every $0<z<x$, take the earlier parameter in (1) whose join is $z$. Its multiplier is larger than the current $\lambda$, so the current level equation has a positive solution there, strictly above that earlier squared radius. At fixed $z$, the bracket in (3) increases strictly with $h$. Indeed $U$ increases and substituting $W=(1-2z)^2/U$ gives derivative $6U-5-(1-2z)^2/U^2>0$ with respect to $U$. Consequently
$$
 K(z,h_\lambda(z))<M(z,h_\lambda(z))\qquad (0<z<x). \tag{6}
$$

## Curvature lemma

At every point $0<z<1/2$, $h>0$ with $K\le M$, the level function of $K$ through the point has $h'>0$ and $h''<0$.

To check this put $t=X/Y$, $u=z/(1-z)$, $b=1-z$. Then $0<t<1$, $Y^2=(1-u)/((1+u)(1-t^2))$ and $h=Y^2-b^2$. Multiplying $K-M$ by $Y^3$ gives
$$
 \frac{(t-1)(t^3+2t^2-2tu-u)}{t^3(1+t)(1+u)}.
$$
Thus $0<u\le q=t^2(t+2)/(1+2t)$.

\newpage

## A finite algebra check

Write $A=Y^5K_z$, $B=Y^5K_h$, and $(C,D_1,E)=Y^7(K_{zz},K_{zh},K_{hh})$ with partial derivatives taken before changing coordinates. Explicitly
$$
\begin{aligned}
 A&=(h-2z^2)t^{-5}-(h-2b^2),&
 B&=-\tfrac32(zt^{-5}+b),\\
 C&=3z(2z^2-3h)t^{-7}+3b(2b^2-3h),\\
 D_1&=\tfrac32((4z^2-h)t^{-7}-(4b^2-h)),&
 E&=\tfrac{15}4(zt^{-7}+b).
\end{aligned}
$$
Then $h'=-A/B$ and $h''=-F/(Y^2 B^3)$, where $F=CB^2-2D_1AB+EA^2$. Since $B<0$ we need $A>0$ and $-F>0$.

The following instructions give a short reproducible coefficient certificate. Multiply $A$ by $t^5(1+t)(1+u)^2$ and $-F$ by $4t^{15}(1-t)(1+t)^2(1+u)^4$. For the resulting polynomials respectively use $(n,k)=(2,10),(4,24)$. Set $u=qv/(1+v)$ and multiply by $(1+v)^n(1+2t)^n$. Then set $t=w/(1+w)$ and multiply by $(1+w)^k$.

All coefficients are nonnegative. Each row of the following table gives the number of nonzero coefficients in $w$ and their minimum, by ascending powers of $v$.
$$
\begin{array}{c|ccccc}
 &0&1&2&3&4\\\hline
 A&(9,1)&(9,2)&(6,1)&&\\
 -F&(18,18)&(21,6)&(21,18)&(21,18)&(18,6)
\end{array}
$$
The highest row in $v$ is nonzero for $w>0$, so $u=q$ is covered by the limit as well. The accompanying script verify.py expands these finite polynomials exactly. This proves the lemma.

\newpage

## Completing the profile

By (6) and the lemma the squared radius is increasing and strictly concave on the open left end. The level extends to $H$ at $x$ by (4) or by the central equation. Joining to a constant and reflecting preserves concavity, including when the belt has zero width. The square root preserves concavity, so (2) gives an admissible body.

For each $z$ in the open interval the value in (2) increases continuously and strictly with $P$. In fact the level increases as $\lambda$ falls, the constant $H$ increases, and the descriptions coincide when the join passes $z$. The volume runs continuously from zero to infinity, by $h_*\le H$ at the lower end and pointwise divergence in the interior at the upper end. This justifies selection of the parameter by volume.

## Numerical landmarks

For orientation, the following values are rounded numerical quadratures. No row is needed to certify an inequality.
$$
\begin{array}{c|rrrr}
 P & x & \sqrt H & V/\pi & g_i/(\pi G\rho)\\\hline
 1.2 & .021366 & .108711 & .011621 & .204755\\
 1.5 & .164590 & .295804 & .078010 & .489862\\
 5/3 & .500000 & .408248 & .134372 & .615806\\
 2   & .500000 & .500000 & .189154 & .704421\\
 4   & .500000 & .866025 & .577874 & 1.019536\\
 5   & .500000 & 1.00000 & .804157 & 1.114911
\end{array}
$$
The two critical volumes are therefore about $0.134372\pi$ and $0.577874\pi$ in units of the cubed separation. The exact definitions are the integrals in the theorem.

\newpage

# 5. Why tilting cannot improve the optimum

For the multiplier in (1), maximize the penalized integral
$$
 \int_0^1 \phi(z,R(z))\,dz,\qquad
 \phi(z,r)=f(z,r^2)-\lambda r^2/2.
$$
If $P\ge5/3$ the candidate already attains its pointwise maximum, uniquely on the open interval. Assume henceforth $P<5/3$ and use $y$ from (5).

## Bounding an arbitrary competitor by a chord

For a competing concave radius $R$, draw the line through its values at $y$ and $1-y$. This line lies below $R$ between those points and above it outside. It is nonnegative on $[0,1]$ by the latter comparison and linearity. Denote its central height by $a>0$. On the two halves, measuring $z$ inwards from the nearest pole, the line has the forms
$$
 r_s(z)=a+s(1/2-z),\qquad r_{-s}(z)=a-s(1/2-z),\qquad |s|\le2a.
$$
On each half relax the admissible radii independently to $0\le r\le r_s$ for $0<z<y$ and $r\ge r_s$ for $y<z<1/2$. Denote the integral of the pointwise maximum by $J_a(s)$. Its maximizing radii are respectively
$$
 \min(r_s,\sqrt{h_\lambda}),\qquad \max(r_s,\sqrt{h_\lambda}).
$$
This follows from $\phi_r=r(K(z,r^2)-\lambda)$ for $r>0$. Thus the full integral is bounded by $J_a(s)+J_a(-s)$.

We show $J_a$ is concave on $[-2a,2a]$. This requires an integrated estimate because $\phi$ need not be concave in $r$.

\newpage

## The second derivative on the outer interval

Write $u=1/2-z$, $r=r_s(z)$ and
$$
 Q(z,r)=\phi_r(z,r)=r(K(z,r^2)-\lambda).
$$
For $|s|<2a$ the line is bounded away from zero. Differentiate the outer integral once to get $\int_0^y u\max(Q(z,r),0)\,dz$. The inner interval instead uses $\min(Q,0)$. These derivatives are locally Lipschitz in $s$ since the derivatives of $Q$ on the lines are locally uniformly bounded. For fixed $s$ the zeros of $Q(z,r_s(z))$ have measure zero. It is analytic on a neighborhood of $[0,1/2]$ and is negative at zero since $\lambda>8/(5/3)^{3/2}>1$.

Thus the second derivative uses $u^2 Q_r$ where $Q>0$ on the outer interval and where $Q<0$ on the inner interval. On the inner active set $Q_r=K-\lambda+2r^2 K_h<0$.

On the outer interval let $d_0=r-zr'=a+s/2>0$ be the line's intercept. Put
$$
 T(z,r)=\frac{1-z}{((1-z)^2+r^2)^{3/2}}.
$$
The near kernel is homogeneous of degree $-2$ in $(z,r)$ and the far kernel $T$ has the same homogeneity in $(1-z,r)$. Hence
$$
 d_0 Q_r(z,r)=-\frac{d}{dz}\big[zQ(z,r_s(z))\big]+r(T_z(z,r)-2\lambda). \tag{7}
$$
Here $T_z$ holds $r$ fixed. Indeed adding the total derivative on the right to the left gives $Q+zQ_z+rQ_r$, which is $r(T_z-2\lambda)$.

\newpage

## Sign of the integrated derivative

Integrate (7) against $u^2$ on each component of $Q>0$ in $(0,y)$. The boundary term $-[u^2zQ]$ is nonpositive. Its left value vanishes, and a positive right value of $u^2zQ$ can occur only at $y$. The remaining integrand is
$$
 r u^2\left[T_z-2\lambda-\frac{2z}{u}(K-\lambda)\right]. \tag{8}
$$
For $0<z\le1/4$, $T_z\le 2/(1-z)^3\le128/27<2\lambda$. For $1/4\le z<1/2$ one has $2z/u\ge2$ and
$$
 T_z=\frac{2(1-z)^2-r^2}{((1-z)^2+r^2)^{5/2}}
 <\frac{2}{((1-z)^2+r^2)^{3/2}}\le 2K(z,r^2).
$$
The last inequality uses $z\le1-z$ in the near denominator. Since $K>\lambda$ on the active set, (8) is strictly negative there in both ranges.

This proves $J_a''(s)\le0$ for $|s|<2a$, with strict inequality whenever the outer active set has positive measure. Continuity at both endpoints follows by dominated convergence, since the free radius is bounded by $\lambda^{-1/3}$ and the lines are bounded. Consequently
$$
 J_a(s)+J_a(-s)\le 2J_a(0). \tag{9}
$$

## Selecting the height

Set $c=\sqrt H$. At $a=c$, $s=0$ the pointwise relaxed maximizers give exactly (2), by the increase on the caps and (5). For any other horizontal line at height $a$, let $h$ be the squared radius of the relaxed maximizer on the left half. On $[x,1/2]$ the tangent inequality in $h$ gives
$$
 \phi(z,\sqrt h)-\phi(z,c)\le
 \tfrac12(K(z,H)-\lambda)(h-H)
 \le \tfrac12(K(z,H)-\lambda)(a^2-H).
$$

\newpage

The second step uses $h\le a^2$ before $y$ and $h\ge a^2$ after $y$, with (5). The last bound integrates to zero by (4). On the cap the candidate is already pointwise optimal. Thus $J_a(0)\le J_c(0)$. Equality requires $h=H$ almost everywhere on the belt by strict concavity in squared radius. The constraints on the two nonempty intervals then require $a=c$.

At this height (5) gives a positive outer active interval at $s=0$, so $J_c''(0)<0$. Equality in the midpoint inequality (9) at any nonzero $s$ would force affinity on $[-|s|,|s|]$, which is impossible. Hence equality requires the horizontal chord at $c$, and uniqueness of the relaxed pointwise maxima forces (2) almost everywhere. Continuity and closure fix the body.

Since the comparison holds for the penalized integral, it holds for the average acceleration at the specified volume. Finally the lesser component is bounded by the average, and the proposed body has equal components. This proves both uniqueness claims.

## Why the chord matters

Symmetry of the input alone would allow a pair of reflected maximizers. The chord through two prescribed interior heights supplies one common height and opposite slopes on the two halves. The factor $1/2-z$ in the slope derivative then gives the negative term in (8). A pointwise tangent inequality in the radius would lose this term.

\newpage
# 6. Unequal weights

For $0<w<1$ put $w_0=w$, $w_1=1-w$ and consider the maximum
$$
 \mathcal G_w(V)=\max_B\frac{w g_0+(1-w)g_1}{2\pi G\rho}.
$$
Existence follows after centering the sections. A nonnegative concave radius obeys $\max R\le\sqrt{3V/\pi}$ by integrating the squared linear interpolants to zero on either side of a maximum. Such profiles are uniformly Lipschitz on compact interior intervals by the secant inequalities. Local uniform subsequential limits, extended by their one-sided limits, preserve volume and the objective by bounded convergence.

**Question.** Is there always a unique maximizing body, whose radius satisfies the following description for some $\mu>0$ and $0\le l\le r\le1$? On $(l,r)$ the radius is affine. On $(0,l)\cup(r,1)$ it satisfies
$$
 K_w(z,R(z)^2)=\mu,\qquad
 K_w(z,h)=\sum_{i=0,1} w_i\frac{|z-i|}{((z-i)^2+h)^{3/2}}. \tag{10}
$$
The intervals may be empty. For $w=1/2$ the theorem proves this with $\mu=\lambda/2$. For unequal weights the two derivatives of the relaxed integrals need not balance at a horizontal chord.

## A sufficient large-volume condition

For all these weights the answer is affirmative with an empty affine interval whenever
$$
 \frac V\pi\ \ge\ \frac53 \min(w,1-w)^{-2/3}. \tag{11}
$$
This condition is only sufficient. The idea is to prove that high level profiles are concave without any symmetry.

For $\mu\le(3/5)^{3/2}\min(w,1-w)$, the solution of (10) has $h\ge2/3$ throughout, by evaluating the kernel at $2/3$ and using $\sum_i |z-i|=1$. At equality in the bound on $\mu$, $h\le\mu^{-2/3}$ by the definition of the kernel. Decreasing $\mu$ gives continuously increasing volume up to infinity. It remains to verify the asserted curvature.

\newpage

## Curvature without symmetry

For each term put $x=|z-i|$, $\sigma=dx/dz$, $S=x^2+h$. Write $\langle\cdot\rangle$ for the weighted mean over the two terms with weights $w_i x/S^{5/2}$ normalized to sum to one. Along a positive level profile put $p=h'$. Differentiating once and twice gives
$$
 \frac32 p=\left\langle\frac{\sigma(h-2x^2)}x\right\rangle,
$$
$$
 \frac32 h''=\left\langle
 \frac{6x^2-9h}{S}+
 \frac{3\sigma(4x^2-h)}{xS}p+
 \frac{15}{4S}p^2
 \right\rangle.
$$
Use
$$
 \frac{4x^2-h}{xS}=-\frac{h-2x^2}{xh}+
 \frac{x(3h-2x^2)}{hS}
$$
and the first identity. This rewrites the second mean as
$$
 \left\langle
 \frac{6x^2-9h}{S}+
 \frac{3\sigma x(3h-2x^2)}{hS}p-
 \frac{3(h+6x^2)}{4hS}p^2
 \right\rangle .
$$
For each term, maximizing the quadratic over all real $p$ gives
$$
 \frac{3(2v-3)(2v+1)}{1+6v},\qquad v=x^2/h.
$$
Indeed $(6v-9)(1+6v)+3v(3-2v)^2=3(v+1)(2v-3)(2v+1)$. The bound is negative for $h\ge2/3$ at each interior height since $x<1$. Thus $h$ and $\sqrt h$ are concave. The pointwise penalized maximum is unique by strict concavity in $h$, proving the claim.

\newpage

# 7. Thin bodies with arbitrary positive weights

Write $s=\sqrt{V/\pi}$. As $s\downarrow0$ the optimal value satisfies
$$
 \mathcal G_w(\pi s^2)=s A+s^2\log(1/s)\,B+O(s^2). \tag{12}
$$
To define the coefficients, maximize $L(a,b)=wa+(1-w)b$ on
$$
 a,b\ge0,\qquad N(a,b)=(a^2+ab+b^2)/3\le1.
$$
Let $(a_*,b_*)$ be the unique maximizing pair. Then
$$
 A=L(a_*,b_*),\qquad B=(b_*-a_*)[w a_*-(1-w)b_*].
$$
For $1/3\le w\le2/3$,
$$
 A=2\sqrt{1-3w+3w^2},\qquad
 (a_*,b_*)=\frac2A(3w-1,2-3w).
$$
Above that range the pair is $(\sqrt3,0)$, below it $(0,\sqrt3)$. These formulas follow by maximizing on the ellipse, restricting to an endpoint when the unconstrained pair has a negative coordinate.

For every family of optimizing radii the scaled radius $R(z)/s$ converges to $a_*+(b_*-a_*)z$ locally uniformly on $0<z<1$. This statement allows thin end regions with different slopes. Thus the limit changes from a frustum to a cone at a weight ratio of two to one, with a cylinder for equal weights.

## Affine competitors

For a nonnegative line $\ell(z)=a+kz$, $b=a+k$, with bounded endpoints, the contribution at the left pole for $R=s\ell$ is
$$
 I_s(\ell)=\int_0^1 \left(1-\frac z{\sqrt{z^2+s^2\ell(z)^2}}\right)dz
 =sa+s^2ak\log(1/s)+O(s^2).
$$

\newpage

The constant profile at $a$ contributes $1+sa-\sqrt{1+s^2 a^2}$. On $z<s$ the derivative of the integrand with respect to $\ell$ is bounded by $s/z$. Changing the constant to the line therefore costs $O(s^2)$ on this interval. On $s\le z\le1$ the second derivative is bounded by $C s^2/z^2$. The linear Taylor term is
$$
 \frac{s^2ak}{z}\left(1+\frac{s^2a^2}{z^2}\right)^{-3/2}.
$$
The factor in parentheses with its exponent can be replaced by one at integrated cost $O(s^2)$, and the quadratic remainder has that same order. This proves the expansion uniformly even for vanishing endpoint values.

The normalized weighted objective for such a line is consequently
$$
 sL(a,b)+s^2\log(1/s)\,B(a,b)+O(s^2),\qquad
 B(a,b)=(b-a)(wa-(1-w)b).
 \tag{13}
$$
As $\int_0^1\ell^2=N(a,b)$, the maximizing pair above gives the lower bound in (12).

## Reducing the upper bound to lines

Take any admissible $R=sS$, so $\int S^2=1$ and $0\le S\le\sqrt3$. Fix a sufficiently large constant $C_0$ and put $\delta=C_0s<1/4$. Let $\ell$ be the line through the two values of $S$ at $\delta,1-\delta$. Its endpoints $a,b$ are nonnegative by concavity and uniformly bounded by $2\sqrt3$. As in Section 5, $S\le\ell$ on the two end regions and $S\ge\ell$ on the central interval $J=[\delta,1-\delta]$.

Write $E=\int_J(S^2-\ell^2)$. Then
$$
 N(a,b)\le1-E+24\delta,\qquad
 \sup_J(S^2-\ell^2)\le64 E.
 \tag{14}
$$
For the latter, $S-\ell$ and $\ell$ are nonnegative concave functions on $J$. In its middle half each is at least one quarter of its maximum. Integrate $(S-\ell)^2+2\ell(S-\ell)$ over that middle half, whose length is at least $1/4$.

\newpage

## Absorbing the central excess

On the end regions replacing $S$ by $\ell$ can only increase both pulls. For the central excess at the left pole the integrand derivative in $S^2$ is at most $s^2/(2z^2)$. The right pole has the reflected bound. Thus by (14) the original objective is at most (13) plus
$$
 32s^2 E/\delta=32sE/C_0.
$$
Use the inner product associated to $N$, and write $p=(a,b)$, $p_*=(a_*,b_*)$. For every $p$ in the nonnegative quadrant one has
$$
 L(p)\le A\langle p,p_*\rangle_N
 =\tfrac A2[1+N(p)-N(p-p_*)].
$$
For example, differentiate $L(p_*+tp)/\sqrt{N(p_*+tp)}$ at $t=0$ from the right. By (14),
$$
 L(p)\le A-\tfrac A2[E+N(p-p_*)]+12A\delta.
$$
Since $A\ge1$ by the trial $(1,1)$, take $C_0=256$. The central excess consumes at most one eighth of $sE$. On this bounded set $B(p)-B(p_*)=O(\sqrt{N(p-p_*)})$. Completing a square absorbs its contribution with a loss $O(s^3\log^2(1/s))=o(s^2)$. We obtain the upper estimate
$$
 sA+s^2\log(1/s)B+O(s^2)-\tfrac s4[E+N(p-p_*)].
$$
This proves (12). For maximizers it forces $E+N(p-p_*)=O(s)$, so (14) and convergence of both line endpoints give the claimed convergence on compact interior intervals.

The estimates in this section do not identify the exact maximizing end regions at finite $s$ for unequal weights. In particular, the limiting cone does not imply that a point of the same cone is a tip of the finite-volume optimizer.

\newpage
# 8. Context and checks

Wang and Su [1] studied the optimal shape for a field at a single point, in arbitrary dimension. Their three-dimensional solution has a constant axial contribution from equal small elements on the free boundary. Lechtenfeld [2] treated a single surface point and gave an explicit meridian in his equation (5.1). These are useful precedents for the level equation in this note.

In the opposite-pole problem the level equation alone can select two separated regions. For example $K(1/2,0)=8$, so a multiplier above eight makes the free profile vanish on a central interval. Convexity instead forces material through the middle. Even near the transition where the free profile is positive everywhere, a positive radius alone does not ensure convexity.

We also located a 1972 paper by Klamkin [3] through its bibliographic record. We did not have its full text and make no claim about the precise problems it covers. We have not identified a resolution of the unequal-weight question in Section 6.

## References

1. X.-W. Wang and Y. Su, *The optimal shape of an object for generating maximum gravity field at a given point in space*, European Journal of Physics **36** (2015), 055010. [Journal](https://doi.org/10.1088/0143-0807/36/5/055010) and [preprint](https://arxiv.org/abs/1412.5541).

2. O. Lechtenfeld, *On Asteroid Engineering*, 2015. [arXiv:1511.07491](https://arxiv.org/abs/1511.07491).

3. M. S. Klamkin, *Optimization problems in gravitational attraction*, Journal of Mathematical Analysis and Applications **37** (1972), 239–254. [Journal record](https://doi.org/10.1016/0022-247X%2872%2990273-9).

## Reproducibility

The accompanying checks give exact coefficient expansions in two coordinate systems, numerical tests of the tilted-chord inequality, and a check of the thin-body expansion using direct integration on the affine trials. The numerical tests are illustrative. The proof uses only the analytic estimates and finite polynomial signs.
