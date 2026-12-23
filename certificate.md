# Parameters, inequalities and rounding

This note specifies the [finite calculation](verify.py). The equations referenced here are in [the proof](proof.md) and [the auxiliary estimates](estimates.md). The angular Green comparison (8) and the upper cost in (9) use **the same function** $V$.

## 1. Radial profiles

Let $\mathcal B_t(d)=\sum_{j=0}^n d_j\binom nj t^j(1-t)^{n-j}$ for a list of $n+1$ coefficients. All decimal parameters are exact. With $b=0.948$ and $t=\min(r/b,1)$ put
$$
 \psi(r)=\frac{\pi}{2}\big[1-\mathcal B_t(1,0.782,0.678,0.350,0.173,0,0)\big],
 \quad c(r)=\cos\psi(r),\qquad s(r)=\sin\psi(r).
$$
For $0\le r\le1$ let
$$
 h(r)=\frac{\exp(0.913r-1.151r^2)}{r+0.001},
 \qquad H(r)=\frac{\exp(0.872-0.268r)}{r+0.002}.
$$
For $0\le t<1$ use
$$
 w(t)=0.0005+(1-t)^2\mathcal B_t(1,1.470,2.044,3.882,2.780)
$$
in (11). The code evaluates that formula without numerical principal values. Writing $I_j=\mathrm{pv}\int_0^1 s^j/(t^2-s^2)\,ds$ gives
$$
 I_0=\operatorname{atanh}(t)/t,\qquad
 I_1=\log t-\tfrac12\log(1-t^2),\qquad
 I_{j+2}=t^2 I_j-1/(j+1).
$$
Consequently the bracket in (11) has the form
$$
 P(t)+Q(t)(1-t)\log(1-t)+T(t)\log(1+t)+L_1(t^2)t\log t.
$$
Here $Q=-w'/[2(1-t)]$ is a polynomial, $T=w'(-t)/2$ uses polynomial continuation, and $t L_1(t^2)$ is the odd part of $w'$. For $w(t)=\sum c_j t^j$, $P$ starts as $(w(0)-w(t))/t$. Subtract $jc_j t^i/(j-1-i)$ for each odd $1\le i< j-1$. These are exactly the operations of the function named coefficients. Closed interval bounds include zero and one using $x\log x=0$ at zero and its monotonicity on $[0,0.1]$. Polynomial ranges use the value at the midpoint and the derivative on the whole interval.

## 2. Interior bound

Take $N=5000$ equal cells on $[0,1]$ indexed from zero. The first $B=4740$ lie inside $b$. Values at interfaces can be taken from either side. Use the actual upper value returned by the function named upper to define $V_i$ on each cell. It is a nonnegative binary rational. This includes the $10^{-12}$ increase when the requested bound is zero. Each conversion used as an upper bound is checked by comparison in Arb. The following recipe gives sufficient conditions, so the final bits of the chosen $V_i$ may differ on different machines.

The angle increases, $|\psi'|<4$ and $|\psi''|<12$ almost everywhere by the first two Bernstein differences. The derivative matches zero at $b$. For the double cell with indices $i,j$, bound the absolute first divided difference of $\psi$ by its value at the two centers plus $12/(2N)$. This follows by representing the difference as an average of the derivative along the segment, whose interpolated points change by at most $1/(2N)$. Use the derivative on the diagonal. When both cells are beyond $b$ the kernel is zero. Put $z$ equal to half the absolute central angle difference decreased before halving by $4/N$ and a rounding allowance, clipped below at zero. Then
$$
 \frac{\sin(|\psi(r)-\psi(s)|/2)}{|\psi(r)-\psi(s)|/2}
 \le 1-z^2/6+z^4/120
$$
by monotonicity and the alternating series. Also $s/(r+s)\le(j+1)/(i+j+1)$ for these two radial variables. Multiplication by the respective upper bounds on $h(s)$ and $1/h(r)$ and summation with weight $1/N$ give the bound on $\theta_1$.

Let $E$ be the left side of (7) at $V=0$ minus $\theta$ with $\epsilon=0$. Form a cellwise lower estimate by replacing $\theta_1$ by its upper bound and using $s(r)^2/r\le16r$ on the first cell. Enclose that lower estimate, taking its lower endpoint $E_-$. For the first 175 cells check $E_->0$ and use $\epsilon=E_-/2$. For the rest inside $b$, choose the positive lower endpoint of the enclosure of
$$
 \max(0,E_-)+s(r)^2\exp(-0.410-4.829t_i+0.011t_i^2),
 \qquad t_i=i/B .
$$
Use zero for $\epsilon$ outside $b$. For $i\ge175$ the required $V_i$ is any upper bound on $\max(0,(\epsilon-E)/s^2)$ with $s=s(r)$. These rules verify (7) and define positive bounded $\epsilon$ inside $b$. The cost in (9) integrates $r^2$ exactly on each cell.

## 3. Green comparison

Subdivide $r=|\xi|$ in steps of $1/128$ through $122/128>b$, $s=|\eta|$ in steps of $1/125$ and the angle parameter $u=(1-\cos\vartheta)/2$ in steps of $1/96$. The normalized angular integral is the uniform average over $u$. In each box write subscripts $-,+$ for its endpoints and compute
$$
 X^2=\max(|r_+-s_-|,|r_--s_+|)^2+4r_+s_+u_+,\qquad
 Y^2=(1-r_-s_-)^2+4r_+s_+u_+ .
$$
These bound the squared denominators in $G$ from above. Rationalizing gives the lower bound $(1-r_+^2)(1-s_+^2)/(XY(X+Y))$. The difference of fourth powers in (8) increases in both $G$ and $V$ for nonnegative arguments. Use this lower bound and the minimum of the 40 actual $V_i$ in the $s$ interval. The code evaluates the difference as $C(2V-C)(V^2+(V-C)^2)$ with $C=\min(V,aG)$. The exact radial weights are $(3j^2-3j+1)/(3\cdot125^3)$, counting $s$ intervals from one. The coefficient $L$ in (8) is rounded down to $0.0113$ by a checked inequality. Compare with $d(r_-)$ since $d$ decreases. The test exceeds the target by more than $0.019$ on all the boxes in $r$ after integration over $s,u$.

## 4. Exterior terms

For each of 2000 intervals in $m=1/r$ use the right endpoint and use the upper endpoint $s$ of each interior cell in the radial factors below. With $y=(ms)^2$,
$$
 \begin{aligned}
 L V(1/m)^4/m^4
 &=L\left(v+\frac{4m^2}\pi\int_0^b
   \frac{(1-\sin\psi(s))H(s)s^2}{(1-y)^2}ds\right)^4,\\
 \omega(1/m)/m^4
 &=\frac{4m^4}{3\pi^3}\int_0^b
 \frac{(1-\sin\psi(s))^2}{\epsilon(s)}
 \frac{3+10y+3y^2}{(1-y)^6}s^2\,ds .
 \end{aligned}
$$
This bounds the integrals above when the factors $1-\sin\psi$, $H$ and $1/\epsilon$ use their separate cellwise upper bounds, since all remaining factors are nondecreasing. These two upper sums give $X,Y$ of Section 5 of the proof. The suffix minimum and final cost comparison use ball arithmetic.

## 5. Arithmetic model

The script uses Python-FLINT Arb at 100-bit working precision and checks the scalar inequalities by interval enclosure. The large arrays in theta, reduction and exterior use NumPy binary64 with ordinary correctly rounded addition, subtraction, multiplication, division and square root. No transcendental array function is used. Assume round to nearest without unsafe reassociation. The program checks $\pi$ in binary64 to absolute error below $10^{-15}$. Here are conservative allowances for these arrays.

* The center angles have checked absolute error below $10^{-15}$. A divided difference off the diagonal magnifies that error by at most $2N$, and the arithmetic of the quotient adds less than $10^{-13}$ since the quotient is bounded by four. The program adds $10^{-9}$ to the derivative bound and subtracts $10^{-12}$ from the angle difference used for the sinc factor. The polynomial for sinc has arguments between zero and one and values above $0.8$. Its direct evaluation error is less than $10^{-14}$.
* The remaining operations for theta and the exterior bounds involve nonnegative sums, products and quotients except for $1-y$ with $y\le0.948^2$. The latter amplifies relative input errors by less than ten. Even charging $10^{-15}$ per operation and counting powers by repeated multiplication, the relative error of each exterior summand is below $10^{-11}$ (fewer than 100 operations, a single such subtraction and powers through six). A sum of at most 5000 nonnegative terms adds relative error below $10^{-11}$ in any order, by $(1+10^{-15})^{5000}<1+10^{-11}$. Including the fourth power of the accumulated potential still gives relative error below $2\cdot10^{-10}$. Upper results are enlarged by a factor $1+10^{-9}$ and $10^{-12}$ added. These allowances also cover rounding the enlargement itself.
* In the Green test the coordinates are at most one with errors below $10^{-15}$. More explicitly $r_\pm$ are dyadic, $s_\pm,u_+$ are single divisions, and the input to each squared difference has absolute error below $4\cdot10^{-15}$. The error in $X^2,Y^2$ is below $10^{-13}$. Both are at least $4/(128\cdot125\cdot96)>2\cdot10^{-6}$ before rounding. Thus their square roots have relative error below $10^{-7}$. The numerator is zero exactly at $s_+=1$, and otherwise exceeds $10^{-3}$. Consequently the lower Green estimate, before rounding allowances, is evaluated to relative error below $10^{-6}$ whenever nonzero. The minimum with $V$ preserves this relative bound. Since $0\le C\le V$, $2V-C\ge V$ and $V^2+(V-C)^2\ge V^2$, the factored difference and the full positive sum of 12,000 terms have relative error below $10^{-5}$. The computed demand has absolute error below $10^{-10}$. At $r_-=0$ the first entry in its minimum is used. A computed excess above $0.02$ therefore implies true excess above $0.019$, since the demand is at most $0.4$.

The calculations require no underflow-scale resolution. The nonzero grid spacings are at least $1/5000$, the shell potentials are between $10^{-12}$ and three up to binary representation of the lower endpoint, and the maximum inverse epsilon is checked below 1000. All displayed decimals in the output line for the costs are for orientation. The final strict inequality uses the Arb enclosures.
