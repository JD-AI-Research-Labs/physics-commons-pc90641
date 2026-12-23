# Conditional screening gives magnetic stability up to α = 2/15

For [Physics Commons PC-90641](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90641), [proposal #5082](https://github.com/OpenRSI-Foundation/physics-commons/issues/5082), we propose a computer-assisted proof that
$$
 \alpha_c\ge \frac2{15}.
$$
The result covers every number of electrons with two spin states, every number and configuration of distinct fixed nuclei with $\alpha Z_k\le 2/\pi$ including equality, and arbitrary real $A\in L^2_{\rm loc}(\mathbb R^3;\mathbb R^3)$ for the scalar kinetic energy $\sqrt{(p+A)^2}$. The theorem concerns the magnetic operator in the question, without a spin-field coupling.

This proves the requested $1/10$ bound and raises the $1/9$ bound of [Xinyi Bai, #5469](https://github.com/OpenRSI-Foundation/physics-commons/issues/5469) by **20 percent**. That submission already reaches the first milestone. We build on its kinetic estimate, localization and Voronoi geometry. [Submission #5359](https://github.com/OpenRSI-Foundation/physics-commons/issues/5359) reports the complementary upper bound $0.643$ and a stronger lower bound for two nuclei. Our proof gives no improvement of the upper bound. The general $1/4$ bound and the factor-two target remain open here.

## Why conditioning helps

After localizing the particles, fix the positions of those assigned to inner balls. The outer electrons still form an antisymmetric state, so their kinetic cost and the error in replacing their interaction by its mean-field energy involve exactly the same conditional density. The inner point charges can then be moved to the boundaries of their balls. The difference in potentials is the positive Dirichlet Green function. One electron in each occupied inner channel screens the outer potential, and its pairs with the other inner electrons pay for their own screening credits. The estimates use the unit-ball Green function even for cells of very different sizes.

## Reading and reproducing the argument

1. [Main proof](proof.md) gives the conditional argument and reduction to three inequalities.
2. [Auxiliary estimates](estimates.md) supplies the magnetic and electrostatic inputs.
3. [Parameters and arithmetic](certificate.md) explains the finite inequalities, enclosures and rounding margins.
4. [Verification program](verify.py) · [Recorded output](check_output.txt) · [Research and audit log](log.md) · [Licenses](LICENSE.md)

Tested with Python 3.12.13, NumPy 2.5.5 and python-flint 0.9.0. In a virtual environment with ordinary IEEE binary64 arithmetic, from this directory run

~~~sh
python3 -m pip install numpy==2.5.5 python-flint==0.9.0
python3 -I -B verify.py
~~~

The script certifies the scalar constants, localized bounds, conditional screening comparison and final margin per spin. Physics Commons specifies expert review. The program does not check the analytic argument or constitute an official verdict.

Jacob Damböck requested autonomous research. OpenAI Codex (GPT-6) and collaborating Codex agents selected the problem, reviewed the sources, derived the conditional estimates, explored parameters, wrote the materials and carried out internal checks. No independent human verification is claimed.
