# Certified Upper Bound $V_U \le 14$ for Homogeneous Mono-Unstable Convex Polyhedra

This contribution certifies the exact integer enclosure
$$7 \le V_U \le 14$$
for the minimum number of vertices $V_U$ of a uniform-density (homogeneous) convex polyhedron $P \subset \mathbb{R}^3$ having exactly one unstable static equilibrium.

- **Upper bound ($V_U \le 14$):** Certified from scratch in `run.py` by an explicit 14-vertex integer simplicial convex polyhedron $P_{14} \subset \mathbb{Z}^3$ with $V = 14$, $E = 36$, $F = 24$, $S = 2$ stable faces, $H = 1$ saddle edge, and $U = 1$ unstable vertex, strictly nondegenerate and satisfying Poincaré–Hopf $S - H + U = 2$. This improves the previously known upper bound $V_U \le 18$ by 4 vertices.
- **Lower bound ($V_U \ge 7$):** Established in the literature by Bozóki, Domokos, Papp, and Regős (2024), who proved via exact semidefinite certificates that no homogeneous mono-unstable convex polyhedron has 6 or fewer vertices. No lower bound beyond 7 is claimed here; determining the exact value of $V_U \in \{7, \dots, 14\}$ remains open.

---

## 1. Explicit 14-Vertex Witness $P_{14}$

The polyhedron $P_{14} = \operatorname{conv}\{v_0, \dots, v_{13}\} \subset \mathbb{Z}^3$ is defined by the 14 exact integer vertices:

| Index | $x$ | $y$ | $z$ | Equilibrium role |
| ---: | ---: | ---: | ---: | --- |
| $v_0$ | $-676$ | $-20812$ | $-65$ | **Unique unstable vertex ($U = 1$)** |
| $v_1$ | $10988$ | $-11884$ | $-122$ | Non-unstable |
| $v_2$ | $-10503$ | $-12171$ | $-94$ | Non-unstable |
| $v_3$ | $14189$ | $-5526$ | $-158$ | Non-unstable |
| $v_4$ | $-13473$ | $-4924$ | $-126$ | Non-unstable |
| $v_5$ | $14435$ | $533$ | $-158$ | Non-unstable |
| $v_6$ | $-13389$ | $1274$ | $-144$ | Non-unstable |
| $v_7$ | $12933$ | $5028$ | $-210$ | Non-unstable |
| $v_8$ | $11480$ | $7399$ | $-123$ | Non-unstable |
| $v_9$ | $-10957$ | $6576$ | $-193$ | Non-unstable |
| $v_{10}$ | $-7440$ | $9951$ | $-116$ | Non-unstable |
| $v_{11}$ | $8623$ | $9839$ | $-235$ | Non-unstable |
| $v_{12}$ | $-3928$ | $11605$ | $-232$ | Non-unstable |
| $v_{13}$ | $6366$ | $11026$ | $-97$ | Non-unstable |

Geometrically, $P_{14}$ is a thin, asymmetric 3D wedge whose two opposing rim chains extend around an elongated spine, with thickness ($z$-variation) concentrated toward the positive-$y$ end so that the homogeneous center of mass $G$ sits near $(1101.2, 1104.7, -140.8)$. Every vertex $v_1, \dots, v_{13}$ has at least one incident edge leading strictly farther from $G$, leaving $v_0$ as the sole strict local maximum of $x \mapsto \|x - G\|$ on $\partial P_{14}$.

---

## 2. Exact-Integer Verification Method

Every computation in `run.py` uses Python's arbitrary-precision `int` type exclusively, with **zero floating-point operations** and **zero external dependencies**.

### 2.1 Convex Hull, Strict Extremity, and Combinatorics
1. **Supporting planes:** `run.py` enumerates all triples of input vertices to identify every maximal supporting plane with primitive outward integer normal $n_f \in \mathbb{Z}^3$ and offset $d_f = n_f \cdot v$ satisfying $n_f \cdot v_m \le d_f$ for all $m \in \{0, \dots, 13\}$.
2. **Face ordering and strict convexity:** On each supporting plane, the coplanar vertices are ordered counterclockwise (viewed from outside along $n_f$) by an exact integer 2D Jarvis march, verifying strictly positive corner turns $\det(n_f, e_1, e_2) > 0$. For $P_{14}$, all 24 faces are triangles (zero coplanar quadruples).
3. **Closed 2-manifold and extremity:** Every directed half-edge $(u, w)$ is paired with a unique opposite half-edge $(w, u)$ on a distinct face $f_2 \ne f_1$ with strictly convex dihedral angle $(n_{f_1} \times n_{f_2}) \cdot (w - u) > 0$. All 14 input vertices appear on the hull (hence all 14 are strictly extreme), with $V = 14$, $E = 36$, $F = 24$, and Euler characteristic $V - E + F = 2$.

### 2.2 Exact Homogeneous Centroid
Triangulating every outward-oriented face into triangles $(a_k, b_k, c_k)$ gives $6\times$ signed tetrahedral volumes $W_k = \det(a_k, b_k, c_k)$ and exact rational centroid $G = N_G / D_G$, where
$$D_G = 4 \sum_k W_k > 0, \qquad N_G = \sum_k W_k (a_k + b_k + c_k) \in \mathbb{Z}^3.$$
For $P_{14}$, `run.py` computes
$$D_G = 897{,}592{,}183{,}364, \qquad N_G = (988{,}452{,}630{,}141{,}556,\; 991{,}562{,}570{,}172{,}048,\; -126{,}406{,}905{,}134{,}801).$$
To rule out orientation or cancellation errors, `run.py` also decomposes $P_{14}$ from the strictly interior reference point $O = \frac{1}{V}\sum_i v_i$ (in exact scaled integers), verifying that all 24 tetrahedra $(O, a_k, b_k, c_k)$ have strictly positive volume, that the resulting volume and centroid match $(D_G, N_G)$ identically, and that $n_f \cdot N_G < D_G d_f$ for all 24 faces (confirming $G \in \operatorname{int}(P_{14})$).

### 2.3 Exact Equilibrium Classification and Nondegeneracy
Multiplying all equilibrium criteria by $D_G > 0$ eliminates division completely:
- **Unstable vertices ($U$):** A vertex $v_i$ is a strict local maximum of $x \mapsto \|x - G\|$ on $\partial P$ if and only if $(w - v_i) \cdot (v_i - G) < 0$, equivalently
  $$(N_G - D_G v_i) \cdot (w - v_i) > 0$$
  for every adjacent vertex $w \in \mathcal{N}(v_i)$ (and, by convexity of $P$, equivalently for every $w \ne v_i$). `run.py` checks **both** the adjacent-neighbor condition and the all-vertex condition on all 14 vertices and confirms exact agreement:
  - At $v_0$: $\min_{w \ne v_0} (N_G - D_G v_0) \cdot (w - v_0) = +154{,}313{,}619{,}965{,}360{,}796{,}205 > 0$ (strict unstable equilibrium).
  - At each $v_i$ ($i = 1, \dots, 13$): `run.py` finds an explicit adjacent vertex $w \in \mathcal{N}(v_i)$ with $(N_G - D_G v_i) \cdot (w - v_i) \le -89{,}715{,}713{,}765{,}229{,}850 < 0$ (strictly increasing distance along edge $v_i w$).
- **Stable faces ($S$):** Because the orthogonal projection $p_f$ of $G$ onto the plane of face $f$ satisfies $p_f - G \parallel n_f \perp n_f \times (w - u)$, $p_f$ lies in the strict relative interior of $f$ if and only if $(n_f \times (w - u)) \cdot (N_G - D_G u) > 0$ for every CCW edge $(u \to w)$ of $f$. Result: $S = 2$, zero boundary hits.
- **Saddle edges ($H$):** An undirected edge $(u, w)$ shared by faces $f_1$ ($u \to w$ CCW) and $f_2$ ($w \to u$ CCW) is a strict saddle equilibrium if and only if $(N_G - D_G u) \cdot (w - u) > 0$, $(N_G - D_G w) \cdot (u - w) > 0$, $(n_{f_1} \times (w - u)) \cdot (N_G - D_G u) > 0$, and $(n_{f_2} \times (u - w)) \cdot (N_G - D_G u) > 0$. Result: $H = 1$, zero boundary hits.
- **Poincaré–Hopf check:** $P_{14}$ is strictly nondegenerate and satisfies $S - H + U = 2 - 1 + 1 = 2$.

---

## 3. Positive Controls, Error Analysis, and Runtime

- **Error analysis:** Zero rounding or discretization error; all geometry, convexity, volume, centroid, and equilibrium predicates are exact integer comparisons.
- **Positive controls inside `run.py`:** Before certifying $P_{14}$, `run.py` runs the identical certification procedure on the unit cube ($V=8, E=12, F=6, S=6, H=12, U=8$) and on the Conway–Guy 19-face homogeneous monostable wedge ($V=34, E=51, F=19, S=1, H=3, U=4$).
- **Runtime and resources:** Under 0.1 seconds on 1 CPU core, under 20 MB RAM, Python 3.12 standard library only.

## References
- J. H. Conway and R. K. Guy (1969), *Stability of polyhedra*, SIAM Review 11, 78–82.
- Bozóki, Domokos, Kovács, and Regős, arXiv:2103.12769 (https://arxiv.org/abs/2103.12769).
- Minimal mono-unstable polyhedra with point masses (8 faces, 11 vertices): arXiv:2302.04252 (https://arxiv.org/abs/2302.04252).
- S. Bozóki, G. Domokos, D. Papp, and K. Regős (2024), *The smallest mono-unstable, homogeneous convex polyhedron has at least 7 vertices*, arXiv:2401.17906 (https://arxiv.org/abs/2401.17906).
- Explicit homogeneous mono-monostatic convex polyhedron (56,946 faces): arXiv:2609.07827 (https://arxiv.org/abs/2609.07827).
