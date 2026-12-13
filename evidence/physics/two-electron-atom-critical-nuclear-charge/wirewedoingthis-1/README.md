# Certified Two-Sided Rational Enclosure for the Two-Electron Critical Nuclear Charge $Z_c$

This submission certifies the exact rational enclosure
$$Z_c \in \left[\frac{2048}{3523},\; \frac{1956419417}{2147483648}\right] \approx [0.581322736304286,\; 0.911028784234077]$$
for the critical nuclear charge of the nonrelativistic infinite-mass two-electron Hamiltonian
$$H_Z = -\frac{1}{2}\Delta_1 - \frac{1}{2}\Delta_2 - \frac{Z}{r_1} - \frac{Z}{r_2} + \frac{1}{r_{12}} \quad \text{on } L^2(\mathbb{R}^6),$$
where $Z_c = \inf\{Z > 0 : \inf\sigma(H_Z) < -Z^2/2\}$. Every step inside `run.py` runs in pure exact rational arithmetic (`fractions.Fraction`) with zero floating-point arithmetic, zero external dependencies, and zero network access.

- **Upper bound:** $Z_c \le \frac{1956419417}{2^{31}} \approx 0.911028784234077$ (within $5.6 \times 10^{-7}$ of the numerical value $0.911028224077\ldots$, and well below $0.9111$).
- **Lower bound:** $Z_c \ge \frac{2048}{3523} \approx 0.581322736304286$, strictly improving Lieb's 1984 bound $Z_c \ge 1/2$ by more than $0.0813$.

---

## 1. Proof of the Upper Bound ($Z_c \le 1956419417 / 2^{31}$)

### Variational Scaling Criterion
For any nonzero symmetric trial function $\psi \in H^1(\mathbb{R}^6)$, define the rescaled state $\psi_Z(\mathbf{r}_1, \mathbf{r}_2) = \psi(Z\mathbf{r}_1, Z\mathbf{r}_2)$ and the $Z$-independent functionals
$$N = \langle\psi,\psi\rangle,\quad K = \frac{1}{2}\langle\psi,(-\Delta_1-\Delta_2)\psi\rangle,\quad A = \left\langle\psi,\left(\frac{1}{r_1}+\frac{1}{r_2}\right)\psi\right\rangle,\quad R = \left\langle\psi,\frac{1}{r_{12}}\psi\right\rangle.$$
By homogeneity of the Laplacian and Coulomb potentials,
$$\frac{\langle\psi_Z, H_Z \psi_Z\rangle}{\langle\psi_Z, \psi_Z\rangle} + \frac{Z^2}{2} = \frac{Z^2}{N}\left(K - A + \frac{1}{2}N + \frac{R}{Z}\right).$$
Whenever $N > 0$ and $K - A + \frac{1}{2}N + R/Z_{\mathrm{ub}} < 0$, the Rayleigh–Ritz principle gives $\inf\sigma(H_{Z_{\mathrm{ub}}}) < -Z_{\mathrm{ub}}^2/2$, proving $Z_c \le Z_{\mathrm{ub}}$.

### Trial Function and Exact Integral Evaluation
The embedded trial wavefunction is a 109-term 5-shell symmetrized Chandrasekhar–Hylleraas expansion with exact dyadic rational exponents and coefficients:
$$\psi(r_1, r_2, r_{12}) = \sum_{i=1}^{109} c_i \left(r_1^{p_i} r_2^{q_i} r_{12}^{r_i} e^{-a_i r_1 - b_i r_2} + r_1^{q_i} r_2^{p_i} r_{12}^{r_i} e^{-b_i r_1 - a_i r_2}\right),$$
using $a_i = 1$ (matching the scaled $1s$ inner electron), a degree-5 symmetric core shell $(a, b) = (1, 1)$ ($p \le q$) for the $r_{12} \to 0$ correlation cusp, and four diffuse halo shells with $b \in \{3/8, 1/8, 1/32, 1/128\}$.

In bipolar coordinates ($d^3r_1\,d^3r_2 = 8\pi^2 r_1 r_2 r_{12}\,dr_1\,dr_2\,dr_{12}$), every matrix element of $N, K, A, R$ (with kinetic energy evaluated in positive symmetric form $\frac{1}{2}\langle\nabla_1\psi,\nabla_1\psi\rangle + \frac{1}{2}\langle\nabla_2\psi,\nabla_2\psi\rangle$ using $\nabla_1 r_1 \cdot \nabla_1 r_{12} = (r_1^2 + r_{12}^2 - r_2^2)/(2 r_1 r_{12})$) reduces to finite rational linear combinations of the perimetric integrals (Pekeris 1958)
$$I(p,q,r;a,b) = \int_0^\infty \!\int_0^\infty \!\int_{|r_1-r_2|}^{r_1+r_2} r_1^{p+1} r_2^{q+1} r_{12}^{r+1} e^{-a r_1 - b r_2}\,dr_{12}\,dr_1\,dr_2.$$
Substituting $u = r_2 + r_{12} - r_1$, $v = r_1 + r_{12} - r_2$, $w = r_1 + r_2 - r_{12}$ on $(0,\infty)^3$ (Jacobian $1/2$) gives the exact positive-term rational formula
$$I(p,q,r;a,b) = 2 \sum_{i=0}^{P}\sum_{j=0}^{Q}\sum_{k=0}^{R} \binom{P}{i}\binom{Q}{j}\binom{R}{k}\frac{(P-i+Q-j)!\,(j+k)!\,(i+R-k)!}{(a+b)^{P-i+Q-j+1}\, b^{j+k+1}\, a^{i+R-k+1}},$$
with $P=p+1, Q=q+1, R=r+1$. `run.py` computes all 8,718 unique integrals in exact `Fraction` arithmetic and verifies $N > 0$, $R > 0$, and $K - A + \frac{1}{2}N + R/Z_{\mathrm{ub}} < 0$ (exact surplus $E(\psi_{Z_{\mathrm{ub}}}) + Z_{\mathrm{ub}}^2/2 \approx -6.845 \times 10^{-11} < 0$).

---

## 2. Proof of the Lower Bound ($Z_c \ge 2048/3523$)

### Step 2.1 — Strengthening Lieb's Identity via the Nonnegative Operator $W$
Suppose $Z > 0$ has $\inf\sigma(H_Z) < -Z^2/2$. Since $\sigma_{\mathrm{ess}}(H_Z) = [-Z^2/2, \infty)$ by the HVZ theorem, $E = \inf\sigma(H_Z) < -Z^2/2$ is a discrete eigenvalue with a real-valued normalized ground state $\psi \in H^2(\mathbb{R}^6)$ that decays exponentially by Agmon's theorem. Therefore $(r_1 + r_2)\psi \in H^1(\mathbb{R}^6)$ and
$$0 = \operatorname{Re}\langle (r_1 + r_2)\psi, (H_Z - E)\psi\rangle.$$
Write $h_i = -\frac{1}{2}\Delta_i - \frac{Z}{r_i} + \frac{Z^2}{2} \ge 0$ ($i = 1, 2$). Decompose the inner product into symmetric halves:
$$0 = \langle\psi, (r_2 h_1 + r_1 h_2)\psi\rangle + \operatorname{Re}\left\langle r_2\psi,\left(-\frac{1}{2}\Delta_2 - \frac{Z}{r_2}\right)\psi\right\rangle + \operatorname{Re}\left\langle r_1\psi,\left(-\frac{1}{2}\Delta_1 - \frac{Z}{r_1}\right)\psi\right\rangle + \left\langle\psi,\frac{r_1+r_2}{r_{12}}\psi\right\rangle + \left(-E - \frac{Z^2}{2}\right)\langle\psi,(r_1+r_2)\psi\rangle.$$

For the weighted kinetic term, since $\Delta(|x|) = 2/|x| \in L^1_{\mathrm{loc}}(\mathbb{R}^3)$ with no distributional mass at the origin and $\psi$ is locally Lipschitz at $r_2 = 0$, integration by parts yields
$$\operatorname{Re}\left\langle r_2\psi, -\frac{1}{2}\Delta_2\psi\right\rangle = \frac{1}{2}\int_{\mathbb{R}^6} r_2 |\nabla_2\psi|^2 - \frac{1}{2}\int_{\mathbb{R}^6} \frac{|\psi|^2}{r_2}.$$
Pass to spherical coordinates with $u(r_1, r_2, \Omega_1, \Omega_2) = r_1 r_2 \psi(\mathbf{r}_1, \mathbf{r}_2)$ ($\|u\|_{L^2((0,\infty)^2 \times S^2 \times S^2)} = 1$, $u = 0$ at $r_1 = 0$ or $r_2 = 0$). Using $r_2^3(\partial_{r_2}\psi)^2 - r_2\psi^2 = r_2(\partial_{r_2} u)^2 - \partial_{r_2}(u^2)$ and discarding the nonnegative angular-momentum terms ($\frac{1}{2 r_i}|\nabla_{S^2} u|^2 \ge 0$ in $K_i$ and $\frac{r_j}{2 r_i^2}|\nabla_{S^2} u|^2 \ge 0$ in $r_j h_i$), rescaling to $x_i = Z r_i$ ($\tilde{u}(x_1, x_2, \Omega) = Z^{-1} u(x_1/Z, x_2/Z, \Omega)$, $\|\tilde{u}\| = 1$) gives
$$\langle\psi, (r_2 h_1 + r_1 h_2)\psi\rangle + \sum_{i=1}^2 \operatorname{Re}\left\langle r_i\psi, -\frac{1}{2}\Delta_i\psi\right\rangle \ge Z\,\langle\tilde{u}, W\tilde{u}\rangle,$$
where on $L^2((0,\infty)^2)$ with radial form core $C_c^\infty((0,\infty)^2)$ (valid because a point in $\mathbb{R}^3$ has Newtonian capacity zero, so $C_c^\infty((\mathbb{R}^3\setminus\{0\})^2)$ is a form core for $H_Z$),
$$W = x_2 \tilde{h}_1 + x_1 \tilde{h}_2 + \tilde{K}_1 + \tilde{K}_2, \qquad \tilde{h} = -\frac{1}{2}\partial_x^2 - \frac{1}{x} + \frac{1}{2} \ge 0, \qquad \tilde{K} = -\frac{1}{2}\partial_x(x\partial_x).$$
The nuclear terms contribute $-2Z$, the triangle inequality $r_{12} \le r_1 + r_2$ (strict a.e.) gives $\langle\psi, \frac{r_1+r_2}{r_{12}}\psi\rangle > 1$, and $(-E - Z^2/2)\langle r_1+r_2\rangle > 0$. Combining all terms:
$$0 > Z\langle\tilde{u}, W\tilde{u}\rangle - 2Z + 1 \implies Z > \frac{1}{2 - \inf\sigma(W)}.$$

### Step 2.2 — Exact 1D Operator Decoupling
For any $\theta \in (0, 1)$ (here $\theta = 1/4$), define the 1D family $M_s = s\tilde{h} + \tilde{K}$ ($s \ge 0$) on $L^2(0,\infty)$ and its ground-state energy $\mu(s) = \inf\sigma(M_s)$. Because $s \mapsto \langle v, (s\tilde{h} + \tilde{K})v\rangle$ is affine and nondecreasing (as $\tilde{h} \ge 0$) for every unit vector $v \in C_c^\infty(0,\infty)$, its infimum $\mu(s)$ is **concave and nondecreasing** on $[0,\infty)$ with $\mu(0) = \inf\sigma(\tilde{K}) = 0$.

Splitting $W$ symmetrically as
$$W = \Big(x_2 \tilde{h}_1 + (1-\theta)\tilde{K}_1\Big) + \theta\tilde{K}_2 + \Big(x_1 \tilde{h}_2 + (1-\theta)\tilde{K}_2\Big) + \theta\tilde{K}_1$$
and bounding $x_2 \tilde{h}_1 + (1-\theta)\tilde{K}_1 = (1-\theta) M_{x_2/(1-\theta)} \ge (1-\theta)\mu(x_2/(1-\theta))$ fiberwise in $x_2$ (and symmetrically in $x_1$) yields
$$W \ge L_\theta(x_1) + L_\theta(x_2), \qquad L_\theta(x) = \theta\tilde{K}_x + (1-\theta)\mu\!\left(\frac{x}{1-\theta}\right).$$
Therefore $\inf\sigma(W) \ge 2\inf\sigma(L_\theta)$. Given certified lower bounds $0 \le m_k \le \mu(s_k)$ at knots $0 < s_1 < \dots < s_6$, concavity and monotonicity of $\mu$ guarantee $\mu(s) \ge \mu_{\mathrm{pl}}(s)$ everywhere on $[0,\infty)$, where $\mu_{\mathrm{pl}}$ is the piecewise-linear interpolant through $(0,0), (s_1, m_1), \dots, (s_6, m_6)$ extended by the constant $m_6$ on $[s_6, \infty)$. Replacing $\mu$ by $\mu_{\mathrm{pl}}$ lowers $L_\theta$ further.

### Step 2.3 — Exact Rational Allegretto–Piepenbrink Certification
For any weighted Sturm–Liouville operator $A u = -\frac{1}{2}(w(x) u')' + V(x) u$ ($w(x) = s + x$ for $M_s$, $w(x) = \theta x$ for $L_\theta$) and any $u \in C_c^\infty(0,\infty)$, writing $u = g\phi$ with $g > 0$ on $(0,\infty)$, continuous, piecewise $C^2$ with knots $\{x_k\}$ gives the Picone / Allegretto–Piepenbrink identity:
$$\langle u, (A - m) u\rangle = \frac{1}{2}\int_0^\infty w g^2 (\phi')^2 dx + \sum_k \frac{1}{2} w(x_k)\big(g'(x_k^-) - g'(x_k^+)\big) g(x_k)\phi(x_k)^2 + \int_0^\infty \big((A - m)g\big) g\phi^2 dx.$$
Hence $\inf\sigma(A) \ge m$ follows whenever:
1. $g(x) > 0$ on $(0,\infty)$ (with $g(0)=0, g(x)/x > 0$ on segment 0 for $M_s$, and $g(x) > 0$ on all segments for $L_\theta$).
2. $g$ is $C^1$ across all interior knots (enforced identically by propagating exact rational $(c_0, c_1)$ forward across segments), and $g'(R^-) \ge g'(R^+)$ at the tail gluing point $x = R$.
3. $(A - m)g(x) \ge 0$ on every finite segment $[x_k, x_{k+1}]$ (verified via exact rational Bernstein coefficients of the polynomial residual on 16 subintervals per segment).
4. On $[R, \infty)$, $g(x) = g(R)\exp\!\big(-2\gamma(\sqrt{s_0+x} - \sqrt{s_0+R})\big)$ ($\gamma \ge 0$, $s_0 = s$ for $M_s$ and $s_0 = 0$ for $L_\theta$) satisfies $g'(R^+) = -\frac{\gamma}{\sqrt{s_0+R}} g(R)$ and
   $$-\frac{1}{2}\big((s_0+x)g'\big)' = \left(\frac{\gamma}{4\sqrt{s_0+x}} - \frac{\gamma^2}{2}\right)g \ge -\frac{\gamma^2}{2} g.$$
   The gluing condition $g'(R^-) \ge g'(R^+)$ is checked without square roots by the exact rational test: either $g'(R^-) \ge 0$, or $(s_0 + R)(g'(R^-))^2 \le \gamma^2 g(R)^2$. The tail differential inequality reduces to the exact rational check $\frac{1}{2}(s - \gamma^2) - s/R - m \ge 0$ (for $M_s$) and $(1-\theta)m_6 - \frac{\theta}{2}\gamma^2 - m_L \ge 0$ with $R \ge (1-\theta)s_6$ (for $L_\theta$).

`run.py` verifies six knots $s_k \in \{1/4, 1/2, 1, 2, 4, 12\}$ and $\inf\sigma(L_{1/4}) \ge 573/4096$, yielding
$$Z_c \ge \frac{1}{2 - 2\cdot\frac{573}{4096}} = \frac{2048}{3523} \approx 0.581322736304286.$$

---

## 3. Error Analysis and Runtime
There is zero floating-point truncation or rounding error in `run.py`: every integral, polynomial shift, Bernstein coefficient, $C^1$ knot value, tail inequality, and final bound check is performed in Python's exact arbitrary-precision `fractions.Fraction`. Execution takes approximately 9 seconds on a single CPU core using only the Python 3.12 standard library.

## References
- H. A. Bethe (1929), *Berechnung der Elektronenaffinität des Wasserstoffs*, Z. Phys. 57, 815–821.
- C. L. Pekeris (1958), *Ground State of Two-Electron Atoms*, Phys. Rev. 112, 1649–1658.
- W. Allegretto (1974), *On the equivalence of two types of oscillation for elliptic operators*, Pacific J. Math. 55, 319–328; J. Piepenbrink (1974), *Nonoscillatory elliptic equations*, J. Differential Equations 15, 541–550.
- R. N. Hill (1977), *Proof that the $H^-$ ion has only one bound state*, J. Math. Phys. 18, 2316–2330.
- E. H. Lieb (1984), *Bound on the maximum negative ionization of atoms and molecules*, Phys. Rev. A 29, 3018–3028.
- C. S. Estienne, M. Busuttil, A. Moini, and G. W. F. Drake (2014), *Critical nuclear charge for two-electron atoms*, Phys. Rev. Lett. 112, 173001.
