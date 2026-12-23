# Auxiliary estimates

These are the ingredients from Xinyi Bai's [PC-90641 proof](https://github.com/wwwbxy123/physics-commons-solutions/blob/cca28a40232c766ced6879068b52bcf3c8fbfa7e/pc-90641/PROOF.md), Sections 3, 5, 6 and 7, in the normalization needed in [our proof](proof.md). The use of these ingredients with conditional states and the screening by the selected inner particle is described there.

## 1. Kinetic and indirect energy

Let the spin-summed density matrix be $\gamma=\sum_j|u_j\rangle\langle u_j|\le 2I$ with density $n=\sum_j |u_j|^2$. The operator bound follows by the Pauli principle for a normalized fermionic state with two spin components. We need only finite sums in the kinetic form domain. Set
$$
 r_0=561/500,\qquad
 I=\int_0^\infty(1-r_0 e^{-1/(2s^2)})_+^2 ds,\quad
 f(s)=(1-r_0 e^{-1/(2I^2s^2)})_+,\quad
 \varphi(t)=2-6t^2+4t^3\quad(0<t<1).
$$
Use the low-momentum averaging of [Frank, Hundertmark, Jex and Nam](https://arxiv.org/abs/1808.09017) with Bai's Gaussian majorant. Since $\int f^2=1$ on the positive half-line, the function
$$
 M(x)=\sum_j\int_0^\infty |f(s/T_A)u_j(x)|^2 ds
$$
integrates to the kinetic energy by the spectral theorem. At spectral value zero use $f(+\infty)=0$. Write $g(s)=\int_0^1\varphi(t) f(ts)dt$. Here $\int\varphi=1$ and $\|\varphi\|_2^2=52/35$. Cauchy–Schwarz bounds the pointwise Euclidean norm of $(g(E/T_A)u_j)_j$ by $\|\varphi\|_2\sqrt{M(x)/E}$.

For the complementary part,
$$
 1-g(E/T_A)\ \le\ r_0\int_0^1\varphi(t)
  e^{-T_A^2/(2I^2E^2t^2)}dt
$$
as commuting nonnegative spectral multipliers. Square and bound the heat kernels by the free ones using nonrelativistic diamagnetism. Thus for an $L^1\cap L^2$ test $w$,
$$
 \|(1-g(E/T_A))w\|_2^2\le B_0 E^3\|w\|_1^2,\qquad
 B_0=\frac{r_0^2 I^3}{(2\pi)^{3/2}}
 \int_0^1\!\!\int_0^1\frac{\varphi(t)\varphi(s)}{(t^{-2}+s^{-2})^{3/2}}dt\,ds .
$$
Testing on shrinking normalized balls and using $\gamma\le 2I$ therefore gives
$$
 \sqrt n\le \|\varphi\|_2\sqrt{M/E}+\sqrt{2B_0}\,E^{3/2}.
$$
Indeed the squared sum of the complementary pairings is at most twice the squared norm above. One may first take rational $E>0$ to use a common full-measure set and then use continuity on the right. All parameter integrals of the bounded spectral families can be taken with jointly measurable representatives by strong measurability in $L^2$. At $n>0$ choose $E^3=n/(32 B_0)$. This yields $M\ge (315/832)(32B_0)^{-1/3}n^{4/3}$.

For the numerical check, with $p=\sqrt{2\log r_0}$ the substitution $u=1/s$ and integration by parts give
$$
 I=r_0\sqrt{2\pi}\operatorname{erfc}(p/\sqrt2)-r_0^2\sqrt\pi\operatorname{erfc}(p).
$$
The double integral in $B_0$ equals
$$
 2\int_0^1\frac{u^3}{(1+u^2)^{3/2}}
 \left(\frac3{35}-\frac4{35}u^2+\frac3{55}u^3\right)du
 =-\frac{20}{21}+\frac{2557}{4620}\sqrt2+\frac9{44}\log(1+\sqrt2).
$$
Use $s=ut$ on $s<t$ and integrate in $t$, then set $u=\sinh w$ for the last integral. The script certifies the kinetic coefficient is above $1.892$.

For the indirect energy use the uniform-ball argument described by [Lewin, Lieb and Seiringer](https://arxiv.org/abs/2203.12473) and specialized by Bai. Let $\sigma_x$ be uniform probability on a ball of radius $1/(t n(x)^{1/3})$ about $x$, where $t=1.865$. Points with zero density are negligible in the particle marginals. Newton's theorem shows that replacing every point by this measure can only decrease each pair interaction. Complete the Coulomb square against $n$ and subtract the self-energies of the balls. After averaging, the resulting lower bound is
$$
 \mathcal D(n,n)-\tfrac35t\int n^{4/3}
 -\iint n(x)n(y)\big[|x-y|^{-1}-V_{\sigma_x}(y)\big]\,dx\,dy ,
$$
where $V_\sigma$ denotes the Newton potential. Write $a_x=t n(x)^{1/3}|x-y|$ and define $a_y$ likewise. The last integrand equals
$t^{-6}|x-y|^{-7}a_y^3\chi(a_x)$ with $\chi(s)=s^3(1-\tfrac32s+\tfrac12s^3)$ on $[0,1]$ and zero beyond. Replace $\chi$ by its increasing envelope $\zeta(s)=\chi(\min(s,(\sqrt5-1)/2))$. By symmetry and $(a_x^3-a_y^3)(\zeta(a_x)-\zeta(a_y))\ge0$, one may then replace $a_y^3$ by $a_x^3$ for an upper bound on the integral. The cost is $4\pi t^{-2}\int_0^\infty \zeta(s)s^{-2}ds\int n^{4/3}$ by radial integration. Its coefficient is $\pi(59-25\sqrt5)/(5t^2)$, giving a total coefficient below $1.68$.

## 2. Localization

This is the Voronoi version of the magnetic localization estimate in [Frank, Lieb and Seiringer](https://arxiv.org/abs/math-ph/0610062). Use $\psi,h,H,\epsilon$ from [the certificate](certificate.md). In the scale $D_k=1$ define for $r<1$
$$
 \begin{aligned}
 \theta_1(r)&=\frac8{\pi h(r)}\int_0^1
 \left(\frac{\sin((\psi(r)-\psi(s))/2)}{r-s}\right)^2
 \frac{s^2h(s)}{(r+s)^2}\,ds,\\
 \theta(r)&=\theta_1(r)+
 \mathbf1_{r<b}\left(\frac{2(1-\sin\psi(r))}{\pi H(r)(1-r^2)}
 +\epsilon(r)\right).
 \end{aligned}
$$
In this section $s$ inside an integral is a radial variable. For $r\ge1$ put
$$
 \begin{aligned}
 \theta(r)&=\frac4{\pi r^3}\int_0^b
 \frac{(1-\sin\psi(s))H(s)s^2}{(1-s^2/r^2)^2}\,ds,\\
 \omega(r)&=\frac4{3\pi^3 r^8}\int_0^b
 \frac{(1-\sin\psi(s))^2}{\epsilon(s)}
 \frac{3+10s^2/r^2+3s^4/r^4}{(1-s^2/r^2)^6}s^2\,ds .
 \end{aligned}                                                    \tag{10}
$$

To see (2) of the main proof, split off one inner ball at a time, keeping the remaining multiplier $\sin\psi$. The product of earlier outer multipliers is one in the next ball. At each step the input one-body density matrix $\gamma'$ is compressed by a multiplier bounded by one, so $\gamma'\le2I$ and its density is bounded by the original $\rho$. For a single split first use $(1-e^{-t T_A})/t$ in place of $T_A$. The localization error kernel is the kernel of $e^{-tT_A}/t$ multiplied by
$$
 1-\cos(\psi(|x|)-\psi(|y|)).
$$
The absolute value of the first factor is at most $\pi^{-2}|x-y|^{-4}$ by semigroup domination by the free Poisson kernel. Domination gives a kernel, for example by representing the dominated bilinear form on rectangular simple functions as a bounded functional on $L^1$ with the dominating kernel as weight. Taking absolute values is done only after the angular cutoff difference has been inserted.

On the unit ball squared apply the weighted Schwarz bound with weight $h$ to the product of function values. The angular integral of $|x-y|^{-4}$ at radii $r,s$ is $4\pi/(r^2-s^2)^2$, yielding $\theta_1$. For the two cross terms with $|x|<b$ and $y$ in the same Voronoi cell but outside the unit ball, use the weight $H(|x|)$ inside and $1/|y|$ outside. In estimating the coefficient at $x$ extend the $y$ integral to the whole exterior and use $\int_1^\infty s(s^2-r^2)^{-2}ds=1/[2(1-r^2)]$. The coefficient at $y$ gives the exterior $\theta$.

For $|x|<b$ and $y$ outside the cell the cross terms are bounded in trace by $\int_{|x|<b}\epsilon(|x|)\rho(x)dx$ plus twice the squared Hilbert–Schmidt norm of the cross kernel divided at $x$ by $\sqrt{\epsilon(|x|)}$. Indeed apply $2ab\le a^2+b^2$ to each vector in the density matrix decomposition, then $\gamma'\le2I$ on the second term. Integrating the square of the majorant in $x$ gives (10) since the angular integral of $|x-y|^{-8}$ is
$$
 \frac{4\pi}{3 r^8}\frac{3+10s^2/r^2+3s^4/r^4}{(1-s^2/r^2)^6}
 \quad(r=|y|>s=|x|).
$$
All bounds are uniform in $t$ and the forms converge by spectral calculus as $t\downarrow0$. Restoring scale, the linear density costs have coefficient $D_k^{-1}$ and the squared kernel integral per unit exterior volume has coefficient $D_k^{-4}$. This gives exactly (2).

## 3. The ball estimate

Scale to the unit ball. Write $w$ for the polynomial in [the certificate](certificate.md) on $[0,1)$, extended by zero to $[1,\infty)$. Use the positive comparison function $w(|x|/b)/|x|$ inside radius $b$, zero elsewhere. For $t=r/b\in(0,1)$ the ratio of the free $|p|$ applied to this comparison function to the function itself is bounded below by
$$
 \frac vr+W(r),\qquad W(r)=\frac{2}{\pi b\,w(t)}
 \left[\frac{w(0)-w(t)}t+
 t\,\mathrm{pv}\!\int_0^1\frac{w'(s)}{t^2-s^2}\,ds\right].           \tag{11}
$$
Indeed $|p|(|x|^{-1})=v/|x|^2$ by Fourier transform. In the remaining term of the singular integral with kernel $1/(\pi^2|x-y|^4)$ use angular integration as above. The exact bracket before taking a lower bound is $2t\,\mathrm{pv}\int_0^\infty s(w(t)-w(s))/(t^2-s^2)^2\,ds$. For $s<1$ integrate using the derivative of $1/(t^2-s^2)$. The inner endpoint gives $(w(0)-w(t))/t$, the upper endpoint gives $-t(w(t)-w(1^-))/(1-t^2)$ and the differentiated numerator gives the integral in (11). The two terms flanking the principal value cancel in the limit. The part $s>1$ adds $t w(t)/(1-t^2)$. Thus the exact bracket is the bracket in (11) **plus** $t w(1^-)/(1-t^2)$, where $w(1^-)=1/2000$. We discard this nonnegative jump contribution in the lower bound. The principal value agrees with spherical exclusion at the singular point. In fact for radii with $|s-t|<\delta$ the truncated angular integral replaces the inverse square of $s-t$ by $\delta^{-2}$ in the angular antiderivative. The odd linear term cancels on this interval and the remainder is $O(\delta)$ after integration.

For compactly supported smooth tests strictly inside the punctured ball, the kinetic form dominates the integral of the exact ratio against the squared modulus, hence also the integral of the lower bound in (11). This follows by the weighted Schwarz inequality in the free difference-square form with kernel $1/(2\pi^2|x-y|^4)$, first excluding $|x-y|<\delta$. When one endpoint is exterior the test and comparison function there are both zero and the cross contribution is exact. The limit on the compact support is uniform by local Taylor expansion. For the magnetic bound first use diamagnetism on single functions. The result extends to the localized Lipschitz tests by approximation in $H^1$ of their moduli, cutting out a small ball about zero and a thin layer at $b$. The gradient cost of cutting out the origin tends to zero by boundedness, and at the outer boundary the test vanishes at least linearly. Only the lower bound is used in this approximation. Its $W$ is bounded since $w'(1)=0$ and $w$ is bounded below on the interior, and the Coulomb term is form continuous. This proves (3).
