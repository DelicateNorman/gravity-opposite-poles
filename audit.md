# Checks and scope

## Sectional reduction and joins

The angular integral for one disk is $2\pi(1-z/\sqrt{z^2+h})$ for the near pole at positive height. Thus dividing the mean of the two components by $\pi G\rho$ gives the integrand in Section 1. The weighted objective in Section 6 instead divides the weighted sum by $2\pi G\rho$ and gives the same integrand divided by two at equal weights.

For the join, the antiderivative of the sum kernel with respect to height is $-1/X+1/Y$. The average used in (3) therefore has the same sign as $1/X-1/Y$. The parameter range $1<P<5/3$ has $D>0$ and $PD<1$. At the two thresholds the piecewise formula is continuous. The cases where a polar face has positive area follow from taking the limit at fixed positive squared radius, using monotonicity to bound the root from either side. No assumption of smooth attachment of the belt is made.

## Two curvature calculations

The main certificate uses $t=X/Y$, $u=z/(1-z)$. The denominators extracted in [verify.py](verify.py) are exactly the positive factors in Section 4. The expansion uses integer coefficients. The count and minimum of each nonempty row coincide with the displayed table.

The [second calculation](independent.py) uses $P=p^2$ and $D=d^2$ as local coordinates, denoted $U,W$ in Section 3. It differentiates via ratios of Jacobians. In the open left half, $K\le M$ becomes
$$
 \max(0,P(5-3P)/(P+1))\le D<1/P.
$$
Map the two ranges of P to $P=(3+5r)/(3+3r)$ and $P=(5+3r)/3$ for $r\ge0$. Interpolate D from its lower to its upper bound with fraction $t/(1+t)$. The first parametrization needs $r>0$. In the second, $r=0$ corresponds to $P=5/3$ and needs $t>0$ since the midpoint is excluded. The script checks the positive coefficient of the pure linear term in t there.

All nonzero coefficients of the transformed numerators are positive. For $K_z/d$ the denominator is $(P-D)^5$. For the second derivative of the squared radius it is $9p^2[K_h(P-D)^5/(48p)]^3$, which is negative. This checks the signs independently. The midpoint follows by one-sided joining in the note.

## Global comparison

The derivative of the relaxed integral was recomputed directly from the untransformed integrand in [tilt.py](tilt.py). The [separate review](tilt.md) also checks that the boundary terms have the required signs when an active interval reaches the clipping point. Across 252 examples the largest normalized difference between integrated second derivatives and central differences of first derivatives was below $1.66\times10^{-8}$. Numerical mesh detection can miss a narrow active interval. The proof uses analyticity and integration by parts on the true intervals.

A second numerical test evaluates the relaxed objective itself at fixed central heights and compares eight successive increases of slope for each of 42 cases. It includes the limiting slope for which a line reaches zero at one pole. This test uses Gaussian quadrature after a cubic substitution. These tests are diagnostics for the comparison, which is proved analytically in Section 5.

## Unequal weights

Both choices of orientation in the weighted curvature calculation were differentiated directly. Adding a multiple of the first derivative equation makes the quadratic in the level slope negative at its maximum for $x^2/h<3/2$. The resulting sufficient volume threshold need not be sharp.

For the affine trials, the direct antiderivative in [weighted.py](weighted.py) and quadrature at $s=0.003$ agreed within $10^{-72}$ at nine weights, including both transition ratios and equal weights. Taking the difference of $(I-sA)/s^2$ at two scales separated by a factor of ten and dividing by $\log 10$ reproduced the predicted logarithmic coefficient to within $10^{-20}$ for those trials. The script handles a vanishing endpoint separately. The general upper estimate in Section 7 follows from controlling both the integral and maximum of the excess over an interior chord.

No numerical calculation proves the exact finite-volume claim for unequal weights outside the stated sufficient range. The one-target papers were checked against their preprints. The 1972 item in Section 8 was checked only at the bibliographic level.
