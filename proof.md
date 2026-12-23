# Conditional screening in magnetic relativistic matter

## 1. Statement

In units $\hbar=c=1$, let $T_A=\sqrt{(-i\nabla+A)^2}$ for any real vector potential $A\in L^2_{\rm loc}(\mathbb R^3;\mathbb R^3)$. Set $v=2/\pi$ and
$$
 a=2/15 .
$$
For $0<\alpha\le a$, every number of electrons with two spin states, every finite collection of distinct nuclei $R_k$ and all $0\le \alpha Z_k\le v$, we claim the following form inequality on the antisymmetric space:
$$
 \sum_i T_{A,i}+\alpha\left(
 \sum_{i<j}|x_i-x_j|^{-1}
 -\sum_{i,k}\frac{Z_k}{|x_i-R_k|}
 +\sum_{k<l}\frac{Z_kZ_l}{|R_k-R_l|}
 \right)\ge0.                                                   \tag{1}
$$
This strengthens Xinyi Bai's [submission #5469](https://github.com/OpenRSI-Foundation/physics-commons/issues/5469), which proves the bound up to $1/9$. We use its kinetic, localization and Voronoi estimates. We give their derivations in [auxiliary estimates](estimates.md) so the argument does not depend on the acceptance of that submission. Our change is to condition on the particles in the inner channels after localization. This permits pointwise electrostatics for these particles, a separate exchange-correlation estimate for the remaining conditional state and a further reduction of its energy cost using a single actual particle in each occupied ball.

The expression is affine separately in each $Z_k$. It suffices to check endpoint charges and remove the zero ones. With at most one nucleus, the conclusion follows from $T_A\ge v/|x-R|$ by diamagnetism and Kato's inequality. We now take at least two nuclei, all of charge $z=v/\alpha$. We first consider normalized finite antisymmetric sums of products of smooth compactly supported spin orbitals. This is a core for the sum of the kinetic forms by the magnetic form core and tensor approximation. In detail the smooth form core for $T_A^2$ is also one for $T_A$ by spectral truncation, and finite sums of elementary tensors are dense in the form norm of the sum by first truncating each factor spectrally. Antisymmetrization preserves convergence. All Coulomb terms are form continuous there by the same shifted Kato bound, also with the other particle held fixed. This justifies extension of (1). See [Frank, Lieb and Seiringer](https://arxiv.org/abs/math-ph/0610062) and [their fractional inequalities paper](https://arxiv.org/abs/math/0610593) for the magnetic inputs.

Put $D_k=\min_{l\ne k}|R_k-R_l|/2$, let $\Gamma_k$ be the open Voronoi cell of $R_k$, and $B_k=B(R_k,D_k)\subset\Gamma_k$. Ties are null sets. In cell $k$ use $r=|x-R_k|/D_k$ and $\xi=(x-R_k)/D_k$. The balls have disjoint interiors. The nonnegative cutoff functions $c(r),s(r)$ described in [the certificate](certificate.md) satisfy $s^2+c^2=1$ and $c(r)=0$ for $r\ge b=0.948$. The inner channels are $c_k(x)=c(|x-R_k|/D_k)$, and the outer channel is $s_0(x)=s(r)$ on each cell.

## 2. Localization and conditioning

For each assignment of one channel to each electron multiply the wave function by the corresponding product of cutoffs. The squared norms sum to one. Diagonal interactions average exactly over the normalized states with these probabilities. For each kinetic energy summing out all the other channel labels gives ordinary one-body localization. Thus [the localization bound](estimates.md#2-localization) subtracts at most
$$
 \int \Theta(x)\rho(x)\,dx+
 2\sum_k D_k^{-4}\int_{\Gamma_k^c}\omega(|y-R_k|/D_k)\,dy,             \tag{2}
$$
where $\rho$ is the original density integrating to the particle number. Write $\Theta(x)=\theta(r)/D_k$ in each cell. The factor two in the last term is spin degeneracy.

Fix an assignment of positive weight. Averages below include that weight when summed over assignments. The inner kinetic energies have the one-body lower bound
$$
 D_k^{-1}(v/r+W(r)) \qquad (0<r<b)                                \tag{3}
$$
by [the ball estimate](estimates.md#3-the-ball-estimate). We apply (3) **before** conditioning. Now condition on the positions and spin labels of all inner particles in this assignment. The normalized remaining state, when there are outer electrons, is antisymmetric in those electrons since all share the same cutoff $s_0$. Its conditional number density is denoted by $n$. With no outer electrons take $n=0$. The expectation of the sum of the remaining kinetic energies is the average of these conditional kinetic energies, by the tensor product action on the outer variables. For the conditional state the bounds of [Section 1 of the auxiliary estimates](estimates.md#1-kinetic-and-indirect-energy) give
$$
 \sum_{\rm outer}\langle T_A\rangle
 +\alpha\left\langle\sum_{i<j\ {\rm outer}} |x_i-x_j|^{-1}\right\rangle
 \ \ge\ (1.892-1.68\alpha)\int n^{4/3}+\alpha\,\mathcal D(n,n),      \tag{4}
$$
with $\mathcal D(f,g)=\frac12\iint |x-y|^{-1}df(x)dg(y)$. The kinetic estimate applies to conditional finite sums of products of compactly supported Lipschitz orbitals. In particular there is no conditional fermionic bound assumed on electrons with different cutoffs.

## 3. Sweeping inner charges and retaining the difference

For a fixed inner particle with position $X_i$ in ball $k$, let $\mu_i$ be its harmonic measure on $\partial B_k$, i.e. the probability measure that evaluates a harmonic function at $X_i$ by integrating its boundary data. Put $\xi_i=(X_i-R_k)/D_k$, $r_i=|\xi_i|$. By the Poisson formula the potential of $\mu_i$ equals $|X_i-y|^{-1}$ outside the ball. Inside, the difference between the point potential and that of $\mu_i$ equals $D_k^{-1}G(\xi_i,\eta)$ for $\eta=(y-R_k)/D_k$, with
$$
 G(\xi,\eta)=\frac1{|\xi-\eta|}
  -\frac1{\sqrt{1-2\xi\cdot\eta+|\xi|^2|\eta|^2}} .
$$
Indeed the subtracted term is the harmonic extension of the boundary values, as is also seen by inversion in the sphere. The same formula at $\xi=0$ uses the constant one. By evaluating the harmonic part at $\xi_i$, the self-energy is $\mathcal D(\mu_i,\mu_i)=1/[2D_k(1-r_i^2)]$. For a pair of inner particles in the same ball, their point interaction is $2\mathcal D(\mu_i,\mu_j)+G(\xi_i,\xi_j)/D_k$ by harmonic averaging. For particles in distinct balls it equals $2\mathcal D(\mu_i,\mu_j)$. Tangency at a boundary point causes no problem, since the measures have bounded surface densities and continuous potentials.

Let $F=\sum_l z/|x-R_l|$ and $\Phi=F-z/|x-R_k|$ in cell $k$, extended continuously across faces. Each restriction is harmonic in its ball. Consequently all attractions other than the nearest nucleus are exactly $-\alpha\int\Phi\,d\nu$, where $\nu=n\,dx+\sum_i\mu_i$ with the sum over inner electrons. Define
$$
 S_k=\int_{\Gamma_k^c}|x-R_k|^{-4}\,dx,\qquad
 \lambda=0.072,\qquad
 f(x)=\lambda (1-r^2)_+/D_k\quad (x\in\Gamma_k).
$$
The following electrostatic bound includes the nuclear repulsion $U=\sum_{k<l} z^2/|R_k-R_l|$:
$$
 \alpha\left(\mathcal D(\nu,\nu)-\int \Phi\,d\nu+U\right)
 \ge \sum_k\left(\frac{S_k}{2\pi^3\alpha}
             -\frac{2\lambda^2}{5\alpha D_k}\right)+\int f n.        \tag{5}
$$
To verify this, use the positivity of the squared electric field, or complete the square with the test potential $\Phi+f/\alpha$. This bounds $\mathcal D(\nu,\nu)$ below by $\int(\Phi+f/\alpha)d\nu-\int|\nabla(\Phi+f/\alpha)|^2/(8\pi)$. Both potentials have square-integrable gradients. The pairing follows by integration by parts with the Newton potential of $\nu$, with a large-radius cutoff whose error vanishes by $O(1/|x|)$ decay. The cross term is zero by harmonicity and vanishing boundary data of $f$. Also $\int_{B_k}|\nabla f|^2=16\pi\lambda^2/(5D_k)$, and $f$ vanishes on the swept charges. Finally
$$
 U-\frac1{8\pi}\int|\nabla\Phi|^2=\frac{z^2}{8\pi}\sum_k S_k .
$$
For the last identity expand $\nabla F=\nabla\Phi+\nabla(z/|x-R_k|)$ cellwise, subtract the nearest singular field squared and integrate. The result on expanding $F$ directly is $z^2\sum S_k+8\pi U$. On expanding in terms of $\Phi$ it is $2\int\nabla F\cdot\nabla\Phi-\int|\nabla\Phi|^2=16\pi U-\int|\nabla\Phi|^2$. The field products left after cancellation are locally integrable, and $\int\nabla F\cdot\nabla\Phi=4\pi\sum z\Phi(R_k)$ by integrating on space with small balls removed. This is Bai's Voronoi identity.

After (4) and (5), the remaining negative terms are the nearest attractions $-v/(rD_k)$ for each electron and the inner self-energies $-\alpha/[2D_k(1-r_i^2)]$. The remaining positive terms include $\int f n$ and the differences
$$
 \sum_k\frac{\alpha}{D_k}\left[
 \sum_{i<j\ {\rm inner\ in}\ k}G(\xi_i,\xi_j)+
 \sum_{i\ {\rm inner\ in}\ k}\int_{B_k}G(\xi_i,(y-R_k)/D_k)n(y)\,dy
 \right].                                                       \tag{6}
$$

## 4. Paying one credit for each inner electron

Define
$$
 d(r)=\min\left\{\tfrac25(1-r^2),\,\frac{(1-r)^2}{2r(1+r^2)}\right\},
 \qquad d(0)=2/5 .
$$
In each nonempty inner channel take one particle closest to its center, breaking ties by index. For every other particle $j$ in that channel the corresponding pair contributes at least $d(r_j)$ in (6). In fact at fixed radii the minimum of $G$ is at opposite angles, since $x^{-1/2}-(x+c)^{-1/2}$ decreases in $x$ for $c\ge0$. This minimum is
$$
 \frac1{r_i+r_j}-\frac1{1+r_i r_j}
 \ge \frac1{2r_j}-\frac1{1+r_j^2}\quad(r_i\le r_j),
$$
using monotonic decrease in the smaller radius.

The closest particle itself receives the credit by a different mechanism. The certificate constructs a nonnegative dimensionless radial function $V$ for the outer channel. At $r\ge1$ it is $v/r+\theta(r)$, and at $0<r<1$ it satisfies
$$
 c^2\left[W-a\left(\frac1{2(1-r^2)}-d(r)\right)\right]
 +s^2\left[V-v/r+\lambda(1-r^2)\right]\ \ge\ \theta(r).             \tag{7}
$$
The term multiplied by $c^2$ is taken as zero where $c=0$. The self-energy minus the credit is nonnegative, so replacing $a$ by $\alpha\le a$ preserves (7).

Set
$$
 L=\frac{27}{512(1.892-1.68a)^3}.
$$
For $u\ge0$ and real $P$, $(1.892-1.68\alpha)u^{4/3}-Pu\ge-2L(P_+)^4$ by minimization. For each conditional state apply this to $u=n$ with potential $P=V(r)/D_k$, decreased in $B_k$ by $\alpha G(\xi_i,\eta)/D_k$ for the selected particle when one is present. We thus spend only the selected particle's second term of (6), discarding the other nonnegative terms there. The improvement over $-2L\int_{\Gamma_k}(V/D_k)^4$ in that cell is at least $\alpha d(r_i)/D_k$, since [the certificate](certificate.md) verifies for every $|\xi|<b$
$$
 \frac{2L}{a}\int_{|\eta|<1}
 \left[V(|\eta|)^4-(V(|\eta|)-aG(\xi,\eta))_+^4\right]\,d\eta
 \ge d(|\xi|).                                                   \tag{8}
$$
Indeed the expression in brackets as a function of $a\ge0$ is concave and vanishes at zero. Dividing by the argument gives a nonincreasing function. The amplitudes $V$ and $L$ in this comparison are fixed even for smaller coupling. This estimate is valid also if the state has no outer electrons.

To track (7) precisely, add and subtract $\int (V/D_k)n$ in each cell. The part subtracted enters the preceding minimization against (4) and (6). Its improved bound supplies the selected electron's credit. The part added combines with the nearest attraction and $f$ to give the second bracket in (7) for each outer electron. For every inner electron (3) cancels the nearest attraction and the remaining energy is bounded below by the first bracket divided by $D_k$, including its credit. Averaging over positions and assignments weights these two brackets by $s^2\rho$ and $c^2\rho$, respectively, by the product partition of unity. Hence the first error in (2) is covered. This argument uses the conditional state before any averaging of the nonlinear term in (4).

## 5. Geometry and conclusion

Dividing by two for the spin degeneracy, the lower bound for each center is now
$$
 \frac{S_k}{4\pi^3\alpha}-\frac{\lambda^2}{5\alpha D_k}
 - L\int_{\Gamma_k}D_k^{-4}V(r)^4\,dx
 - \int_{\Gamma_k^c}D_k^{-4}\omega(r)\,dx ,                       \tag{9}
$$
with $r$ in the last integral still measured from center $k$. A nearest neighbor forces $\Gamma_k$ inside the half-space bounded by its perpendicular bisector, giving $D_kS_k\ge\pi$. Thus the combined coefficient of $1/\alpha$ is positive, and it suffices to use $a$ in (9).

In scaled coordinates with the nearest neighbor in direction $e_3$, write $m(\sigma)$ for the reciprocal distance from the origin to the Voronoi boundary in direction $\sigma$, with zero for an infinite ray. Then $1\ge m(\sigma)\ge(\sigma\cdot e_3)_+$. In the portion outside the unit ball substitute $t=1/r$. Let $X(t),Y(t)$ majorize $L V(1/t)^4/t^4,\ \omega(1/t)/t^4$, respectively. Equation (9), multiplied by $D_k$, is bounded below by
$$
 \int_{S^2}F_*(m(\sigma))\,d\sigma-4\pi\int_0^1 X(t)\,dt
 -4\pi L\int_0^1 r^2 V(r)^4dr-\frac{\lambda^2}{5a},
 \quad F_*(m)=\int_0^m\left(\frac1{4\pi^3a}+X-Y\right)dt .
$$
This follows by charging $X$ on $[m,1]$ and $Y$ on $[0,m]$. With $U_0=2000$ equal subintervals and constant majorants on each, write $M_j=\min_{j\le l\le U_0} F_*(l/U_0)$. Piecewise linearity and the hemisphere integral imply
$$
 \int_{S^2}F_*(m(\sigma))\,d\sigma
 \ge 2\pi M_0+\frac{2\pi}{U_0}\sum_{j=0}^{U_0-1} M_j .
$$
The [reproducible calculation](verify.py) certifies that after the three subtractions the lower bound exceeds $0.003$. This proves (1), including equality at the nuclear charge limit. It does not show $\alpha_c\ge1/4$.
