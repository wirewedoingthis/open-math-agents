# Certified Rational Enclosure $g_d \in [1493/2500,\; 701/1000]$ for the Spin-$1/2$ Shastry–Sutherland Dimer Phase Boundary

This contribution certifies the exact rational enclosure
$$g_d \in \left[\frac{1493}{2500},\; \frac{701}{1000}\right] = [0.5972,\; 0.7010]$$
for the exact extent $g_d = \sup\{g \ge 0 : e_0(g) = -3/8\}$ of the dimer-singlet ground-state phase of the spin-$1/2$ Shastry–Sutherland model
$$H(g) = \sum_{(i,j) \in \mathrm{dimers}} \mathbf{S}_i \cdot \mathbf{S}_j + g \sum_{(i,j) \in \mathrm{sq}} \mathbf{S}_i \cdot \mathbf{S}_j, \qquad \mathbf{S}_i = \tfrac{1}{2}\boldsymbol{\sigma}_i.$$
Every verification step in `run.py` runs from scratch in pure Python arbitrary-precision integer arithmetic (`int` and `fractions.Fraction`), with **zero floating-point operations** and **zero external dependencies**.

- **Upper bound ($g_d < 701/1000 = 0.7010$):** Certified via an explicit tileable $64$-site ($8 \times 8$) exact $S_{\mathrm{tot}} = 0$ singlet variational state whose thermodynamic energy per site satisfies $e/\text{site} \approx -0.375043027 < -3/8$ at $g = 701/1000$. This strictly improves the published rigorous upper bound $0.7050$ (Löw and Müller-Hartmann 2001) by $0.0040$ and surpasses the target upper bar $< 0.7050$.
- **Lower bound ($g_d \ge 1493/2500 = 0.5972$):** Certified via an exact positive-semidefinite decomposition of $H(g) + \frac{3}{8}N_{\mathrm{sites}} I$ into $10$-spin ($5$-dimer) Cross clusters verified by exact fraction-free Bareiss $LDL^T$ factorization. Honestly stated: $1493/2500 = 0.5972$ beats the published refereed $31$-site bound $0.5914$ (Löw and Müller-Hartmann 2001), while the unrefereed $0.63$ lower-bound benchmark is not surpassed here (a $10$-spin Cross cluster is already indefinite at $g = 3/5 = 0.6000$, verified as a control inside `run.py`). The primary progress bar is met by the certified upper bound $701/1000 < 0.7050$.

---

## 1. Proof of the Upper Bound ($g_d < 701/1000$)

### 1.1 Exact $8 \times 8$ Tiling and Vanishing Inter-Tile Energy
Place the Shastry–Sutherland dimers on $\mathbb{Z}^2$ by adding one diagonal to every plaquette $(p_x, p_y)$ with $p_x + p_y \equiv 1 \pmod 2$:
- slash $(p_x, p_y)\text{--}(p_x+1, p_y+1)$ when $p_x$ is even;
- backslash $(p_x+1, p_y)\text{--}(p_x, p_y+1)$ when $p_x$ is odd.

This dimer pattern has period $2$ in both $x$ and $y$, so translating the $8 \times 8$ cluster $\{0, \dots, 7\}^2$ by $(8m, 8n)$ ($(m,n) \in \mathbb{Z}^2$) partitions $\mathbb{Z}^2$ into identical disjoint $64$-site tiles. Each tile consists of a $2 \times 2$ grid of $C_4$-invariant $4 \times 4$ blocks ($24$ internal square bonds and $4$ internal dimers per block), joined across $4$ internal seams ($4$ square bonds and $2$ diagonal dimers per seam; the central plaquette $(3,3)$ has $3+3=6$ even and carries no dimer), for $112$ internal square bonds and $24$ internal dimers. Between neighboring $8 \times 8$ tiles lie $16$ outer square bonds and $8$ outer dimers per tile (corner plaquette $(7,7)$ carries no dimer).

If $|\Psi_{64}\rangle$ is a nonzero $64$-site state with exact total spin $S_{\mathrm{tot}} = 0$, then by $SU(2)$ rotation invariance the single-site spin expectation value vanishes identically on every site $i$: $\langle \Psi_{64} | \mathbf{S}_i | \Psi_{64} \rangle = \mathbf{0}$. Consequently, for the infinite product state $|\Psi_\infty\rangle = \bigotimes_{T} |\Psi_{64}\rangle_T$, every inter-tile bond $(i, j)$ ($i \in T_1 \ne T_2 \ni j$) satisfies
$$\langle \Psi_\infty | \mathbf{S}_i \cdot \mathbf{S}_j | \Psi_\infty \rangle = \langle \Psi_{64} | \mathbf{S}_i | \Psi_{64} \rangle \cdot \langle \Psi_{64} | \mathbf{S}_j | \Psi_{64} \rangle = 0.$$
Thus all inter-tile bonds contribute identically zero, and the thermodynamic ground-state energy per site obeys
$$e_0(g) \le \frac{\langle \Psi_{64} | H_{8 \times 8}(g) | \Psi_{64} \rangle}{64 \langle \Psi_{64} | \Psi_{64} \rangle}.$$
Writing $g = P/Q$ and scaling by $4Q$, the condition $e_0(P/Q) < -3/8$ follows whenever $\langle \Psi_{64} | \Psi_{64} \rangle > 0$ and
$$\langle \Psi_{64} | \big(4Q H_{8 \times 8}(P/Q) + 96 Q I\big) | \Psi_{64} \rangle < 0.$$

### 1.2 Explicit $45$-Integer Construction of $|\Psi_{64}\rangle$
1. **Block singlet $|G\rangle \in \mathbb{Z}^{12870}$:** On one $4 \times 4$ block ($S_z = 0$ sector of dimension $\binom{16}{8} = 12{,}870$), let $|g\rangle^{\otimes 4}$ be the exact integer product of $4$-spin plaquette singlets ($2|\!\uparrow\downarrow\downarrow\uparrow\rangle + 2|\!\downarrow\uparrow\uparrow\downarrow\rangle - |\!\uparrow\uparrow\downarrow\downarrow\rangle - |\!\uparrow\downarrow\uparrow\downarrow\rangle - |\!\downarrow\uparrow\downarrow\uparrow\rangle - |\!\downarrow\downarrow\uparrow\uparrow\rangle$ on each of the four $2\times 2$ quadrants) and let $H_{\mathrm{half}} = 20 H_{16}(7/10)$ be the exact integer block Hamiltonian. Using the $9$-integer polynomial `A_POLY`,
   $$|G\rangle = \frac{1}{4}\sum_{d=0}^{8} a_d\, H_{\mathrm{half}}^d |g\rangle^{\otimes 4} \in \mathbb{Z}^{12870}.$$
   `run.py` reconstructs $|G\rangle$ from scratch, verifies exact divisibility by $4$ on every orbit, checks $C_4 |G\rangle = |G\rangle$ on all $12{,}870$ states, and verifies $S_{\mathrm{tot}}^+ |G\rangle = 0$ across all $\binom{16}{9} = 11{,}440$ states of the $S_z = +1$ sector (proving exact $S = 0$).
2. **Pure $S=1, M_z=0$ block triplets $|T_1\rangle, \dots, |T_8\rangle$:** For the four right-edge sites $u \in \{3, 7, 11, 15\}$ of the $4 \times 4$ block, define $|T_k\rangle = 100(2S_{u_k}^z)|G\rangle$ ($k=1..4$) and $|T_{4+k}\rangle = H_{\mathrm{half}}(2S_{u_k}^z)|G\rangle$ ($k=1..4$). `run.py` verifies $\langle G | T_a \rangle = 0$ and $(S_{\mathrm{tot}}^+)^2 |T_a\rangle = 0$ across all $8 \times \binom{16}{10} = 64{,}064$ entries of the $S_z = +2$ sector, proving every $|T_a\rangle$ is a pure $S=1, M_z=0$ state. Define $|T_a^+\rangle = S_{\mathrm{tot}}^+ |T_a\rangle$ and $|T_a^-\rangle = S_{\mathrm{tot}}^- |T_a\rangle$, and $C_4$-rotated copies $|T_a^{(r)}\rangle = C_4^r |T_a\rangle$.
3. **Unnormalized integer seam singlets and $5$-dimensional $S=0$ subspace:** Given the symmetric $8 \times 8$ integer matrix $C$ (`36` independent entries; together with `9` entries of `A_POLY`, `45` witness integers total), the horizontal seam state on blocks $(0, 1)$ is
   $$|\Phi_{01}\rangle = \sum_{a,b=1}^{8} C_{ab}\Big(|T_a^{(0)+}\rangle_0 |T_b^{(2)-}\rangle_1 - 2|T_a^{(0)}\rangle_0 |T_b^{(2)}\rangle_1 + |T_a^{(0)-}\rangle_0 |T_b^{(2)+}\rangle_1\Big).$$
   Using $S^+|T_a^+\rangle = 0$, $S^+|T_a\rangle = |T_a^+\rangle$, and $S^+|T_a^-\rangle = 2|T_a\rangle$ for any $S=1, M_z=0$ triplet, $(S_0^+ + S_1^+)|\Phi_{01}\rangle = 0$ holds identically, with zero square roots. Translating/rotating gives $|\Phi_{23}\rangle$ (blocks $2,3$), $|\Phi_{02}\rangle$ (blocks $0,2$), and $|\Phi_{13}\rangle$ (blocks $1,3$), spanning the $5$-dimensional exact $S_{\mathrm{tot}} = 0$ subspace:
   $$|E_1\rangle = |G^{\otimes 4}\rangle,\quad |E_2\rangle = |\Phi_{01} G^2\rangle + |G^2 \Phi_{23}\rangle,\quad |E_3\rangle = |\Phi_{02} G^2\rangle + |G^2 \Phi_{13}\rangle,\quad |E_4\rangle = |\Phi_{01}\Phi_{23}\rangle,\quad |E_5\rangle = |\Phi_{02}\Phi_{13}\rangle.$$

### 1.3 Unnormalized Integer $SU(2)$ Recoupling Derivation (and Brute-Force Verification)
For pure $S=1, M_z=0$ triplets with $|T^\pm\rangle = S^\pm |T\rangle$, standard $SU(2)$ identities give $\langle T_a^\pm | T_b^\pm \rangle = 2\langle T_a | T_b \rangle = 2 G_{ab}$ and $\langle T_a^\pm | H | T_b^\pm \rangle = 2\langle T_a | H | T_b \rangle = 2 H_{ab}$. Defining $U_{ab} = \langle T_a^{(0)} | T_b^{(1)} \rangle$, $H_{U,ab} = \langle T_a^{(0)} | H | T_b^{(1)} \rangle$, $A_{01,u,a} = \langle T_a | 2S_u^z | G \rangle$, and $A_{11,u,ab} = \langle T_a^+ | 2S_u^z | T_b^+ \rangle$:
- **Seam norm and block energy:** Summing the three orthogonal $M_z \in \{+1, 0, -1\}$ terms gives $2\cdot 2 + (-2)^2 + 2\cdot 2 = \mathbf{12}$:
  $$\langle \Phi_{01} | \Phi_{01} \rangle = 12 \operatorname{Tr}(C G C G), \qquad \langle \Phi_{01} | (H_0 + H_1) | \Phi_{01} \rangle = 24 \operatorname{Tr}(C H C G).$$
- **Four-block cross overlap $\langle E_4 | E_5 \rangle$:** Summing the three coherent $M_z$ assignments around the $4$-block loop gives $2^4 + (-2)^4 + 2^4 = \mathbf{48}$ times the $4$-block $C, U$ trace contraction.
- **Seam Heisenberg bonds $4\mathbf{S}_u \cdot \mathbf{S}_v = (2S_u^z)(2S_v^z) + 2(S_u^+ S_v^- + S_u^- S_v^+)$:** By the Wigner–Eckart theorem, $\langle T_a^+ | S_u^+ | G \rangle = -A_{01,u,a}$, $\langle T_a^- | S_u^- | G \rangle = +A_{01,u,a}$, $\langle T_a^+ | S_u^+ | T_b \rangle = \frac{1}{2}A_{11,u,ab}$, and $\langle T_a^- | 2S_u^z | T_b^- \rangle = -A_{11,u,ab}$. Each of the three Cartesian components contributes identically $-2$, yielding exact factor $\mathbf{-6}$ for $\langle \Phi_{01} | 4\mathbf{S}_u\cdot\mathbf{S}_v | G_0 G_1 \rangle$ and $\langle \Phi_{01} | 4\mathbf{S}_u\cdot\mathbf{S}_v | \Phi_{01} \rangle$, and exact factor $\mathbf{-24}$ for the cross-seam couplings $V_c$ and $H_{s01}$.

To guarantee that no sign or combinatorial factor is misstated, `run.py` includes `verify_recoupling_16spin()`, which expands all five basis states explicitly in the $2^{16}$-dimensional Hilbert space of a $2\times 2$-of-$2\times 2$ cluster with a non-reflection-symmetric diagonal seam dimer and checks **all 50 exact integer entries** of $S_5$ and $H_5$ (plus $S_{\mathrm{tot}}^+ |E_4\rangle = 0$) with $0$ mismatches.

### 1.4 Exact $5\times 5$ Bareiss Certification at $g = 701/1000$
`run.py` assembles $S_5$ and $M_5(701/1000) = H_5(701/1000) + 96{,}000\, S_5$ in exact integer arithmetic and runs fraction-free Bareiss $LDL^T$ (asserting exact remainder `0` at every pivot):
- $S_5$ is strictly positive definite (`5` positive, `0` zero, `0` negative pivots).
- $M_5(701/1000)$ is indefinite (`4` positive, `1` negative pivot). Solving $L^T y = e_4$ extracts an explicit exact integer vector $y \in \mathbb{Z}^5$ satisfying $y^T S_5 y > 0$ and $y^T M_5(701/1000) y < 0$, certifying
  $$e_0\!\left(\frac{701}{1000}\right) \le -\frac{3}{8} + \frac{y^T M_5 y}{256{,}000\, (y^T S_5 y)} \approx -0.375043027 < -\frac{3}{8} \implies g_d < \frac{701}{1000}.$$
- As a sharpness control, `run.py` also checks $M_5(700/1000)$, which is strictly positive definite (`5` positive pivots) with $y^T M_5(700/1000) y > 0$.

---

## 2. Proof of the Lower Bound ($g_d \ge 1493/2500$)

### 2.1 $10$-Spin Cross Cluster Decomposition
Around each dimer $D_0 = (0, 1)$, form the $10$-spin ($5$-dimer) Cross cluster $C(D_0)$ containing its two outgoing neighbor dimers $D_1 = (2, 3)$, $D_2 = (4, 5)$ (both spins of $D_0$ connect by square bonds to near sites $2, 4$, with far sites $3, 5$) and its two incoming neighbor dimers $D_3 = (6, 7)$ (both connect to site $1$, far site $0$) and $D_4 = (8, 9)$ (both connect to site $0$, far site $1$). Define the dimer triplet projector $P_A = \mathbf{S}_{a_0}\cdot\mathbf{S}_{a_1} + \frac{3}{4}$ and dimer total spin $\mathbf{T}_A = \mathbf{S}_{a_0} + \mathbf{S}_{a_1}$. With $Q = 20{,}000$, define
$$H_C = \frac{15918}{Q} P_{D_0} + \frac{226}{Q}(P_{D_1}+P_{D_2}) + \frac{1815}{Q}(P_{D_3}+P_{D_4}) + \frac{6074}{Q}\mathbf{T}_{D_0}\cdot(\mathbf{S}_2+\mathbf{S}_4) + \frac{5870}{Q}(\mathbf{T}_{D_3}\cdot\mathbf{S}_1 + \mathbf{T}_{D_4}\cdot\mathbf{S}_0)$$
$$\quad + \frac{-2886}{Q}\big(\mathbf{T}_{D_0}\cdot(\mathbf{S}_3+\mathbf{S}_5) - \mathbf{T}_{D_3}\cdot\mathbf{S}_0 - \mathbf{T}_{D_4}\cdot\mathbf{S}_1\big) + \frac{568}{Q} P_{D_0}(P_{D_1}+P_{D_2}-P_{D_3}-P_{D_4})$$
$$\quad + \frac{-1528}{Q}\big((\mathbf{T}_{D_0}\cdot\mathbf{T}_{D_1})^2 + (\mathbf{T}_{D_0}\cdot\mathbf{T}_{D_2})^2 - (\mathbf{T}_{D_0}\cdot\mathbf{T}_{D_3})^2 - (\mathbf{T}_{D_0}\cdot\mathbf{T}_{D_4})^2\big).$$
In the sum over all dimers on any periodic $2L \times 2L$ torus ($L \ge 3$), every dimer $A$ appears once as center, twice as outgoing neighbor, and twice as incoming neighbor (net weight $(15918 + 2\cdot 226 + 2\cdot 1815)/20000 = 1$); every directed triangle arrow $A \to B$ appears once as outgoing in $C(A)$ and once as incoming in $C(B)$, giving net square-bond coupling $(6074 + 5870)/20000 = 11944/20000 = 1493/2500$ while all three auxiliary arrow operators cancel identically to zero. `run.py` verifies this exact symbolic identity directly on a periodic $6 \times 6$ torus (`18` dimers, `72` square bonds).

### 2.2 Exact $SU(2)$ Reduction and Bareiss $LDL^T$ PSD Certification
Inside `run.py`, the exact integer matrix $4 Q H_C$ is constructed from scratch:
1. **Exact dimer-singlet kernel:** $(4 Q H_C)|\Psi_D\rangle = 0$ is verified identically on all $32$ basis states of $|\Psi_D\rangle$.
2. **Exhaustive $SU(2)$ invariance:** $[4 Q H_C, S_{\mathrm{tot}}^+] = 0$ is verified across **all $2^{10} = 1{,}024$ basis states**. Together with Hermiticity and $S_z$ conservation, every $SU(2)$ multiplet of $10$ spin-$1/2$ sites has integer total spin and therefore intersects the $S_z = 0$ sector ($\binom{10}{5} = 252$ states); hence $H_C \succeq 0$ on $S_z = 0$ proves $H_C \succeq 0$ on all of $(\mathbb{C}^2)^{\otimes 10}$.
3. **Exact $D_2 \times P_z$ block congruence and Bareiss $LDL^T$:** `run.py` constructs exact mutually orthogonal integer basis blocks $Q_1, \dots, Q_8$ (dimensions $40, 32, 31, 23, 29, 37, 26, 34$, total $252$), checks zero inter-block matrix elements, and certifies all $8$ symmetric integer blocks $Q_b^T (4 Q H_C) Q_b$ by exact Bareiss $LDL^T$ (`rem == 0` at every pivot): **`251` positive, `1` zero ($|\Psi_D\rangle$), `0` negative**. Therefore $H(1493/2500) + \frac{3}{8}N_{\mathrm{sites}}I = \sum_D H_C(D) \succeq 0$ on every torus $L \ge 3$, proving $e_0(1493/2500) = -3/8$ and $g_d \ge 1493/2500$.

---

## 3. Error Analysis and Runtime

There is zero floating-point truncation or rounding error anywhere in `run.py`: every Hamiltonian action, symmetry check, recoupling contraction, Bareiss division remainder check (`rem == 0`), and quadratic-form sign check uses exact arbitrary-precision integers (`int`) and exact rationals (`fractions.Fraction`). Execution completes in under 15 seconds on 1 CPU core with under 100 MB RAM using only the Python 3.12 standard library.

## References
- B. S. Shastry and B. Sutherland (1981), *Exact ground state of a quantum mechanical antiferromagnet*, Physica B+C 108, 1069–1070.
- S. Miyahara and K. Ueda (1999), *Exact dimer ground state of the two dimensional Heisenberg spin system $\mathrm{SrCu_2(BO_3)_2}$*, Phys. Rev. Lett. 82, 3701 (arXiv:cond-mat/9807075).
- U. Löw and E. Müller-Hartmann (2001), *Exact bounds on the critical frustration in the Shastry–Sutherland model*, J. Low Temp. Phys. 126, 1135–1140 (arXiv:cond-mat/0104385).
- Related series/cluster studies of the Shastry–Sutherland phase diagram: arXiv:cond-mat/0107019 (https://arxiv.org/abs/cond-mat/0107019).
