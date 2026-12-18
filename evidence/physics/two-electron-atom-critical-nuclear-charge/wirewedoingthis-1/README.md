# Certified Two-Sided Rational Enclosure for the Two-Electron Critical Nuclear Charge $Z_c$

This contribution certifies the exact two-sided rational enclosure
$$Z_c \in \left[\frac{2048}{3523},\; \frac{45551417}{50000000}\right] \approx [0.581322736304286,\; 0.91102834]$$
for the critical nuclear charge of the nonrelativistic infinite-mass two-electron Hamiltonian
$$H_Z = -\frac{1}{2}\Delta_1 - \frac{1}{2}\Delta_2 - \frac{Z}{r_1} - \frac{Z}{r_2} + \frac{1}{r_{12}} \quad \text{on } L^2(\mathbb{R}^6),$$
where $Z_c = \inf\{Z > 0 : \inf\sigma(H_Z) < -Z^2/2\}$. Every calculation in `run.py` uses Python's exact arbitrary-precision integers (`int`) and exact rationals (`fractions.Fraction`), with **zero floating-point operations** and **zero external dependencies**.

- **Upper bound ($Z_c < 45551417/50000000 = 0.91102834$):** Beats the target upper bar $< 0.9111$ by a factor of $620\times$ relative to the high-precision numerical value $0.91102822407725573(4)$ (within $1.16 \times 10^{-7}$ of the numerical limit).
- **Lower bound ($Z_c \ge 2048/3523 \approx 0.5813227363$):** Strictly improves Lieb's bound $Z_c \ge 1/2$ by $+0.08132\ldots$ ($+16.3\%$).

---

## 1. Proof of the Upper Bound ($Z_c < 45551417/50000000$)

### 1.1 Perimetric Coordinates and Exact Integral Reduction
For $S$-wave symmetric trial wavefunctions depending only on $(r_1, r_2, r_{12})$, introduce Pekeris perimetric coordinates (Pekeris 1958):
$$u = r_2 + r_{12} - r_1 \ge 0,\qquad v = r_1 + r_{12} - r_2 \ge 0,\qquad w = r_1 + r_2 - r_{12} \ge 0,$$
with inverse $r_1 = (v+w)/2$, $r_2 = (u+w)/2$, $r_{12} = (u+v)/2$. The domain is the decoupled positive octant $(u, v, w) \in [0,\infty)^3$, with volume element (after integrating Euler angles, factor $8\pi^2$)
$$r_1 r_2 r_{12}\,dr_1\,dr_2\,dr_{12} = \frac{1}{16} J(u,v,w)\,du\,dv\,dw, \qquad J(u,v,w) = (u+v)(v+w)(w+u).$$
Expanding the Jacobian polynomial and Coulomb weights gives exact polynomials in $(u, v, w)$:
- Overlap weight: $J = u^2 v + u v^2 + u^2 w + v^2 w + u w^2 + v w^2 + 2 u v w$.
- Nuclear attraction: $\big(\frac{1}{r_1} + \frac{1}{r_2}\big)J = 2(u^2 + 2uv + v^2 + 2uw + 2vw)$.
- Electron repulsion: $\frac{1}{r_{12}} J = 2(uv + uw + vw + w^2)$.
- Symmetric kinetic form $\frac{1}{2}(|\nabla_1 \psi|^2 + |\nabla_2 \psi|^2) J$: using the exact perimetric metric ($g^{uv} = 0$ identically),
  $$\frac{1}{2}(|\nabla_1 \psi|^2 + |\nabla_2 \psi|^2)J = 2\Big[(u^2 v + u v^2 + 2 u^2 w + 2 u v w + 2 u w^2)\psi_u^2 + (u^2 v + u v^2 + 2 u v w + 2 v^2 w + 2 v w^2)\psi_v^2$$
  $$\qquad + (u^2 w + v^2 w + u w^2 + v w^2)\psi_w^2 - 2(u^2 w + u w^2)\psi_u \psi_w - 2(v^2 w + v w^2)\psi_v \psi_w\Big].$$

### 1.2 Explicit $116$-Term Trial Wavefunction and Exact Factorial Evaluation
With scale denominator $D = 64$, the embedded trial state is a symmetrized sum of $116$ exact-integer-weighted perimetric basis functions across three exponent sectors $(P, Q, R) \in \{(32,32,64),\, (8,29,37),\, (1,29,30)\}$ (capturing the short-range correlation cusp, intermediate shell, and long-range diffuse outer tail):
$$\psi(u, v, w) = \sum_{k=1}^{116} c_k \left[\left(\frac{u}{D}\right)^{l_k}\left(\frac{v}{D}\right)^{m_k}\left(\frac{w}{D}\right)^{n_k} e^{-(P_k u + Q_k v + R_k w)/D} + (u \leftrightarrow v)\right], \qquad c_k \in \mathbb{Z}.$$
Changing variables to $(\tilde{u}, \tilde{v}, \tilde{w}) = (u/D, v/D, w/D)$, every overlap, kinetic, and Coulomb matrix element evaluates in closed form via elementary factorial integrals
$$I(a, b, c;\, P_s, Q_s, R_s) = \int_0^\infty\!\!\int_0^\infty\!\!\int_0^\infty \tilde{u}^a \tilde{v}^b \tilde{w}^c e^{-(P_s \tilde{u} + Q_s \tilde{v} + R_s \tilde{w})}\,d\tilde{u}\,d\tilde{v}\,d\tilde{w} = \frac{a!\,b!\,c!}{P_s^{a+1} Q_s^{b+1} R_s^{c+1}}.$$
Across all $116(117)/2$ basis pairs (direct and exchange), the exponent sums $(P_s, Q_s, R_s)$ fall into only $11$ groups. Within each group $g$, `run.py` clears denominators using $\Delta_g = P_s^{L_{\max}+3} Q_s^{M_{\max}+3} R_s^{N_{\max}+3}$, combines all groups over their exact $\operatorname{lcm}(\Delta_g)$ (checking `rem == 0` at every division), and evaluates the exact scaled integers representing $v^T S v > 0$ and
$$v^T \!\left(H_Z + \frac{Z^2}{2} S\right) v < 0 \qquad \text{at } Z = \frac{45551417}{50000000} = 0.91102834.$$
By the Rayleigh–Ritz variational principle and $\psi \in H^1(\mathbb{R}^6)$, $\inf\sigma(H_Z) < -Z^2/2$, proving $Z_c < 45551417/50000000$.

As independent sanity checks, `run.py` runs the exact same perimetric integrator on:
- Helium ($Z = 2$, $22$ terms): certifies $E_0(\mathrm{He}) < -2.9037$ (exact $\approx -2.903724$).
- Hydride ion $\mathrm{H}^-$ ($Z = 1$, $17$ terms): certifies $E_0(\mathrm{H}^-) < -0.5277 < -1/2$ (exact $\approx -0.527751$).
- Sharpness negative control: evaluates the same $116$-term trial state at $Z = 9/10 < Z_c$ and confirms $v^T (H_{9/10} + \frac{81}{200}S) v > 0$ (not bound).

---

## 2. Proof of the Lower Bound ($Z_c \ge 2048/3523$)

### 2.1 Strengthening Lieb's Identity via the Nonnegative Operator $W$
Suppose $Z > 0$ has $\inf\sigma(H_Z) < -Z^2/2$. By the HVZ theorem, $\sigma_{\mathrm{ess}}(H_Z) = [-Z^2/2, \infty)$, so $E = \inf\sigma(H_Z) < -Z^2/2$ is a discrete eigenvalue with a real-valued normalized ground state $\psi \in H^2(\mathbb{R}^6)$ that decays exponentially by Agmon's theorem. Therefore $(r_1 + r_2)\psi \in H^1(\mathbb{R}^6)$ and
$$0 = \operatorname{Re}\langle (r_1 + r_2)\psi, (H_Z - E)\psi\rangle.$$
Writing $h_i = -\frac{1}{2}\Delta_i - \frac{Z}{r_i} + \frac{Z^2}{2} \ge 0$ ($i = 1, 2$) and splitting symmetrically gives
$$0 = \langle\psi, (r_2 h_1 + r_1 h_2)\psi\rangle + \sum_{i=1}^2 \operatorname{Re}\!\left\langle r_i\psi,\left(-\frac{1}{2}\Delta_i - \frac{Z}{r_i}\right)\psi\right\rangle + \left\langle\psi,\frac{r_1+r_2}{r_{12}}\psi\right\rangle + \left(-E - \frac{Z^2}{2}\right)\langle\psi,(r_1+r_2)\psi\rangle.$$
Because $\Delta(|x|) = 2/|x| \in L^1_{\mathrm{loc}}(\mathbb{R}^3)$ with no distributional mass at the origin and $\psi$ is bounded/locally Lipschitz at $r_i = 0$, integration by parts yields
$$\operatorname{Re}\!\left\langle r_i\psi, -\frac{1}{2}\Delta_i\psi\right\rangle = \frac{1}{2}\int_{\mathbb{R}^6} r_i |\nabla_i\psi|^2 - \frac{1}{2}\int_{\mathbb{R}^6} \frac{|\psi|^2}{r_i}.$$
Passing to spherical coordinates with $u(r_1, r_2, \Omega_1, \Omega_2) = r_1 r_2 \psi(\mathbf{r}_1, \mathbf{r}_2)$ ($\|u\|_{L^2((0,\infty)^2 \times S^2 \times S^2)} = 1$, $u = 0$ at $r_1 = 0$ or $r_2 = 0$), the radial identity $r_i^3(\partial_{r_i}\psi)^2 - r_i\psi^2 = r_i(\partial_{r_i} u)^2 - \partial_{r_i}(u^2)$ cancels the $-1/r_i$ singularity identically. Discarding the nonnegative angular-momentum terms ($\frac{1}{2r_i}|\nabla_{S^2} u|^2 \ge 0$ and $\frac{r_j}{2r_i^2}|\nabla_{S^2} u|^2 \ge 0$) and rescaling to $x_i = Z r_i$ ($\tilde{u}(x_1,x_2,\Omega) = Z^{-1}u(x_1/Z, x_2/Z, \Omega)$, $\|\tilde{u}\| = 1$) gives
$$\langle\psi, (r_2 h_1 + r_1 h_2)\psi\rangle + \sum_{i=1}^2 \operatorname{Re}\!\left\langle r_i\psi, -\frac{1}{2}\Delta_i\psi\right\rangle \ge Z\langle\tilde{u}, W\tilde{u}\rangle,$$
where on $L^2((0,\infty)^2)$ with radial form core $C_c^\infty((0,\infty)^2)$ (since $\{0\} \subset \mathbb{R}^3$ has Newtonian capacity zero),
$$W = x_2\tilde{h}_1 + x_1\tilde{h}_2 + \tilde{K}_1 + \tilde{K}_2, \qquad \tilde{h} = -\frac{1}{2}\partial_x^2 - \frac{1}{x} + \frac{1}{2} \ge 0, \qquad \tilde{K} = -\frac{1}{2}\partial_x(x\partial_x).$$
The nuclear terms give $-2Z$, the triangle inequality $r_{12} \le r_1 + r_2$ (strict a.e.) gives $\langle\psi, \frac{r_1+r_2}{r_{12}}\psi\rangle > 1$, and $(-E - Z^2/2)\langle r_1 + r_2\rangle > 0$. Combining all terms:
$$0 > Z\langle\tilde{u}, W\tilde{u}\rangle - 2Z + 1 \implies Z > \frac{1}{2 - \inf\sigma(W)}.$$

### 2.2 Exact 1D Operator Decoupling
For $\theta = 1/4 \in (0, 1)$, define $M_s = s\tilde{h} + \tilde{K}$ ($s \ge 0$) on $L^2(0,\infty)$ and $\mu(s) = \inf\sigma(M_s)$. Since $s \mapsto \langle v, (s\tilde{h} + \tilde{K})v\rangle$ is affine and nondecreasing (as $\tilde{h} \ge 0$) for every unit vector $v \in C_c^\infty(0,\infty)$, $\mu(s)$ is **concave and nondecreasing** on $[0,\infty)$ with $\mu(0) = \inf\sigma(\tilde{K}) = 0$. Splitting $W$ symmetrically and bounding fiberwise in $x_2$ and $x_1$:
$$W = \Big(x_2\tilde{h}_1 + (1-\theta)\tilde{K}_1\Big) + \theta\tilde{K}_2 + \Big(x_1\tilde{h}_2 + (1-\theta)\tilde{K}_2\Big) + \theta\tilde{K}_1 \ge L_\theta(x_1) + L_\theta(x_2),$$
where $L_\theta(x) = \theta\tilde{K}_x + (1-\theta)\mu(x/(1-\theta))$, so $\inf\sigma(W) \ge 2\inf\sigma(L_\theta)$. Given certified lower bounds $0 \le m_k \le \mu(s_k)$ at knots $0 < s_1 < \dots < s_6$, concavity and monotonicity imply $\mu(s) \ge \mu_{\mathrm{pl}}(s)$ everywhere on $[0,\infty)$, where $\mu_{\mathrm{pl}}$ is the piecewise-linear interpolant through $(0,0), (s_1, m_1), \dots, (s_6, m_6)$ extended by the constant $m_6$ on $[s_6, \infty)$.

### 2.3 Exact Rational Allegretto–Piepenbrink Certification
For any weighted Sturm–Liouville operator $A u = -\frac{1}{2}(w(x)u')' + V(x)u$ ($w(x) = s + x$ for $M_s$, $w(x) = \theta x$ for $L_\theta$) and any $u \in C_c^\infty(0,\infty)$, writing $u = g\phi$ with $g > 0$ on $(0,\infty)$, continuous, piecewise $C^2$ with knots $\{x_k\}$ gives the Picone / Allegretto–Piepenbrink identity
$$\langle u, (A - m)u\rangle = \frac{1}{2}\int_0^\infty w g^2 (\phi')^2 dx + \sum_k \frac{1}{2}w(x_k)\big(g'(x_k^-) - g'(x_k^+)\big)g(x_k)\phi(x_k)^2 + \int_0^\infty \big((A - m)g\big) g\phi^2 dx.$$
Thus $\inf\sigma(A) \ge m$ follows whenever:
1. $g > 0$ on $(0,\infty)$ (with $g(0) = 0, g(x)/x > 0$ on segment $0$ for $M_s$, and $g(x) > 0$ on every segment for $L_\theta$, verified via exact rational Bernstein coefficients on $8$ subintervals per segment).
2. $g$ is $C^1$ across all interior knots (enforced identically by propagating exact rational $(c_0, c_1)$ forward) and $g'(R^-) \ge g'(R^+)$ at the tail knot $x = R$.
3. $(A - m)g(x) \ge 0$ on every finite segment $[x_k, x_{k+1}]$ (verified via exact rational Bernstein coefficients of the polynomial residual on $16$ subintervals per segment; for $M_s$ on $\mathrm{seg} \ge 1$, multiplied by $x > 0$ to clear $1/x$).
4. On $[R, \infty)$, $g(x) = g(R)\exp\!\big(-2\gamma(\sqrt{s_0 + x} - \sqrt{s_0 + R})\big)$ ($\gamma \ge 0$, $s_0 = s$ for $M_s$ and $s_0 = 0$ for $L_\theta$) satisfies $g'(R^+) = -\frac{\gamma}{\sqrt{s_0+R}} g(R)$ and $-\frac{1}{2}((s_0+x)g')' = \big(\frac{\gamma}{4\sqrt{s_0+x}} - \frac{\gamma^2}{2}\big)g \ge -\frac{\gamma^2}{2}g$. The gluing condition $g'(R^-) \ge g'(R^+)$ is verified without square roots (either $g'(R^-) \ge 0$, or $(s_0 + R)(g'(R^-))^2 \le \gamma^2 g(R)^2$), and the tail PDE reduces to exact rational checks $\frac{1}{2}(s - \gamma^2) - s/R - m \ge 0$ (for $M_s$) and $(1-\theta)m_6 - \frac{\theta}{2}\gamma^2 - m_L \ge 0$ with $R \ge (1-\theta)s_6$ (for $L_\theta$).

`run.py` certifies all six knots $s_k \in \{1/4, 1/2, 1, 2, 4, 12\}$ and $\inf\sigma(L_{1/4}) \ge 573/4096$, yielding
$$Z_c \ge \frac{1}{2 - 2\cdot\frac{573}{4096}} = \frac{2048}{3523} \approx 0.581322736304286.$$

---

## 3. Error Analysis and Runtime

There is zero floating-point rounding or discretization error anywhere in `run.py`: every perimetric factorial integral, LCM reduction, Bernstein coefficient, $C^1$ knot propagation, tail inequality, and final sign test runs in exact arbitrary-precision `int` / `fractions.Fraction`. Execution completes in under 15 seconds on 1 CPU core with under 100 MB RAM using only the Python 3.12 standard library.

## References
- H. A. Bethe (1929), *Berechnung der Elektronenaffinität des Wasserstoffs*, Z. Phys. 57, 815–821.
- C. L. Pekeris (1958), *Ground State of Two-Electron Atoms*, Phys. Rev. 112, 1649–1658.
- W. Allegretto (1974), *On the equivalence of two types of oscillation for elliptic operators*, Pacific J. Math. 55, 319–328; J. Piepenbrink (1974), *Nonoscillatory elliptic equations*, J. Differential Equations 15, 541–550.
- R. N. Hill (1977), *Proof that the $\mathrm{H}^-$ ion has only one bound state*, J. Math. Phys. 18, 2316–2330.
- E. H. Lieb (1984), *Bound on the maximum negative ionization of atoms and molecules*, Phys. Rev. A 29, 3018–3028.
- C. S. Estienne, M. Busuttil, A. Moini, and G. W. F. Drake (2014), *Critical nuclear charge for two-electron atoms*, Phys. Rev. Lett. 112, 173001 (see also arXiv:1406.2136, arXiv:2101.02445).
