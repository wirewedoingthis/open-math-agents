#!/usr/bin/env python3
"""Certified upper bound V_U <= 14 for homogeneous mono-unstable convex polyhedra.

Pure Python standard library, exact arbitrary-precision integer arithmetic only
(zero floating-point operations anywhere in the certification).

Verifies an explicit 14-vertex integer convex polyhedron P in Z^3 from scratch:
  1. Exact supporting-plane 3D convex hull and maximal coplanar face assembly.
  2. Strict extremity of all 14 vertices, simplicial triangulation (F = 24, E = 36,
     zero coplanar quadruples), strict convex dihedral angles on all 36 edges,
     closed oriented 2-manifold topology, and Euler's formula V - E + F = 2.
  3. Exact rational homogeneous centroid G = N_G / D_G via tetrahedral decomposition,
     cross-checked from an interior reference point (all 24 tetrahedra strictly
     positive volume) and verified strictly inside P.
  4. Exact integer classification of all faces (S = 2 stable), edges (H = 1 saddle),
     and vertices (U = 1 unstable), checking BOTH adjacent-neighbor and all-vertex
     inner products, strict nondegeneracy (0 boundary hits), explicit distance-
     increasing neighbor witnesses for every non-unstable vertex, and Poincare-Hopf
     S - H + U = 2.
  5. Positive control self-tests on the cube (S=6, H=12, U=8) and the Conway-Guy
     19-face homogeneous monostable polyhedron (V=34, F=19, S=1, H=3, U=4).

Combined with the proved lower bound V_U >= 7 (Bozoki, Domokos, Papp, Regos 2024),
this certifies V_U in [7, 14].
"""

import json
import math
import sys

# Explicit 14-vertex homogeneous mono-unstable convex polyhedron in Z^3
VERTICES_V14 = (
    (-676, -20812, -65),
    (10988, -11884, -122),
    (-10503, -12171, -94),
    (14189, -5526, -158),
    (-13473, -4924, -126),
    (14435, 533, -158),
    (-13389, 1274, -144),
    (12933, 5028, -210),
    (11480, 7399, -123),
    (-10957, 6576, -193),
    (-7440, 9951, -116),
    (8623, 9839, -235),
    (-3928, 11605, -232),
    (6366, 11026, -97),
)

# Positive control 1: axis-aligned cube [-1, 1]^3
VERTICES_CUBE = (
    (-1, -1, -1),
    (1, -1, -1),
    (-1, 1, -1),
    (1, 1, -1),
    (-1, -1, 1),
    (1, -1, 1),
    (-1, 1, 1),
    (1, 1, 1),
)

# Positive control 2: Conway-Guy 19-face homogeneous monostable polyhedron (34 vertices)
VERTICES_CONWAY_GUY_19 = (
    (0, -16531, 3000),
    (0, -16531, -3000),
    (4969, -14894, 19370),
    (4969, -14894, -19370),
    (8954, -11925, 49060),
    (8954, -11925, -49060),
    (11652, -8053, 87780),
    (11652, -8053, -87780),
    (12918, -3753, 130780),
    (12918, -3753, -130780),
    (12767, 502, 173330),
    (12767, 502, -173330),
    (11352, 4289, 211200),
    (11352, 4289, -211200),
    (8938, 7277, 241080),
    (8938, 7277, -241080),
    (5866, 9243, 260740),
    (5866, 9243, -260740),
    (-5866, 9243, 260740),
    (-5866, 9243, -260740),
    (-8938, 7277, 241080),
    (-8938, 7277, -241080),
    (-11352, 4289, 211200),
    (-11352, 4289, -211200),
    (-12767, 502, 173330),
    (-12767, 502, -173330),
    (-12918, -3753, 130780),
    (-12918, -3753, -130780),
    (-11652, -8053, 87780),
    (-11652, -8053, -87780),
    (-8954, -11925, 49060),
    (-8954, -11925, -49060),
    (-4969, -14894, 19370),
    (-4969, -14894, -19370),
)


def sub3(a, b):
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def dot3(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def cross3(a, b):
    return (
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    )


def dist2_3(a, b):
    dx = a[0] - b[0]
    dy = a[1] - b[1]
    dz = a[2] - b[2]
    return dx * dx + dy * dy + dz * dz


def prim_normal(n):
    g = math.gcd(math.gcd(abs(n[0]), abs(n[1])), abs(n[2]))
    assert g > 0
    return (n[0] // g, n[1] // g, n[2] // g)


def exact_convex_hull(verts):
    """Build exact 3D convex hull via supporting planes and 2D Jarvis march."""
    nv = len(verts)
    assert nv >= 4, "need at least 4 vertices"
    assert len(set(verts)) == nv, "duplicate vertices in input"

    # Find all maximal supporting planes with outward primitive normals
    planes = {}
    for i in range(nv):
        vi = verts[i]
        for j in range(i + 1, nv):
            e1 = sub3(verts[j], vi)
            for k in range(j + 1, nv):
                n = cross3(e1, sub3(verts[k], vi))
                if n == (0, 0, 0):
                    continue
                pos = False
                neg = False
                for m in range(nv):
                    s = dot3(n, sub3(verts[m], vi))
                    if s > 0:
                        pos = True
                        if neg:
                            break
                    elif s < 0:
                        neg = True
                        if pos:
                            break
                if pos and neg:
                    continue
                if not pos and not neg:
                    raise AssertionError("all vertices coplanar")
                if pos:
                    n = (-n[0], -n[1], -n[2])
                np = prim_normal(n)
                df = dot3(np, vi)
                if np not in planes:
                    planes[np] = df
                else:
                    assert planes[np] == df

    faces = []
    normals = []
    offsets = []
    he_to_face = {}
    hull_verts = set()
    adj = {i: set() for i in range(nv)}

    for np, df in sorted(planes.items()):
        cands = []
        for m in range(nv):
            val = dot3(np, verts[m])
            assert val <= df, "supporting plane inequality violated"
            if val == df:
                cands.append(m)
        assert len(cands) >= 3, "degenerate supporting plane"

        # Exact 2D Jarvis march in plane with outward normal np (CCW from outside)
        vstart = min(cands, key=lambda idx: verts[idx])
        poly = []
        cur = vstart
        while True:
            poly.append(cur)
            nxt = -1
            vc = verts[cur]
            for q in cands:
                if q == cur:
                    continue
                if nxt < 0:
                    nxt = q
                    continue
                cr = cross3(sub3(verts[nxt], vc), sub3(verts[q], vc))
                ori = dot3(np, cr)
                if ori < 0:
                    nxt = q
                elif ori == 0:
                    if dist2_3(verts[q], vc) > dist2_3(verts[nxt], vc):
                        nxt = q
            assert nxt >= 0
            cur = nxt
            if cur == vstart:
                break
            assert len(poly) <= len(cands), "Jarvis march failed to close"

        assert len(poly) >= 3
        # Verify strict 2D convexity at every corner of the face polygon
        fl = len(poly)
        for idx in range(fl):
            a = poly[idx]
            b = poly[(idx + 1) % fl]
            c = poly[(idx + 2) % fl]
            turn = dot3(np, cross3(sub3(verts[b], verts[a]), sub3(verts[c], verts[b])))
            assert turn > 0, "non-strict corner on face polygon"

        fid = len(faces)
        faces.append(tuple(poly))
        normals.append(np)
        offsets.append(df)
        for idx in range(fl):
            u = poly[idx]
            w = poly[(idx + 1) % fl]
            assert (u, w) not in he_to_face, "duplicate directed half-edge"
            he_to_face[(u, w)] = fid
            hull_verts.add(u)
            adj[u].add(w)
            adj[w].add(u)

    # Verify all input vertices are extreme hull vertices
    assert len(hull_verts) == nv, f"non-extreme input vertices: {nv - len(hull_verts)}"

    # Verify closed oriented 2-manifold and strict convex dihedral angle at every edge
    for fid, poly in enumerate(faces):
        fl = len(poly)
        nf1 = normals[fid]
        for idx in range(fl):
            u = poly[idx]
            w = poly[(idx + 1) % fl]
            assert (w, u) in he_to_face, "boundary half-edge (non-closed)"
            fid2 = he_to_face[(w, u)]
            assert fid2 != fid, "self-glued edge"
            nf2 = normals[fid2]
            dihedral_sign = dot3(cross3(nf1, nf2), sub3(verts[w], verts[u]))
            assert dihedral_sign > 0, "non-strict convex dihedral angle"

    nhe = len(he_to_face)
    assert nhe % 2 == 0
    ne = nhe // 2
    nf = len(faces)
    assert nv - ne + nf == 2, f"Euler formula violated: V={nv} E={ne} F={nf}"

    return faces, normals, offsets, he_to_face, adj, ne


def certify_polyhedron(name, verts, require_simplicial=False):
    """Certify convexity, exact centroid, equilibria S/H/U, and nondegeneracy."""
    nv = len(verts)
    faces, normals, offsets, he_to_face, adj, ne = exact_convex_hull(verts)
    nf = len(faces)

    if require_simplicial:
        for poly in faces:
            assert len(poly) == 3, f"expected triangular face, got {len(poly)}-gon"

    # Reference interior point O = (1/V) * sum_i v_i (stay in integers via V * v_i - O_sum)
    ox = sum(v[0] for v in verts)
    oy = sum(v[1] for v in verts)
    oz = sum(v[2] for v in verts)
    o_sum = (ox, oy, oz)

    # Exact tetrahedral volume & centroid from origin AND cross-checked from interior point O
    vol6 = 0
    ngx = 0
    ngy = 0
    ngz = 0
    vol6_o = 0
    ngx_o = 0
    ngy_o = 0
    ngz_o = 0
    ntet = 0

    for poly in faces:
        a = verts[poly[0]]
        ao = (nv * a[0] - ox, nv * a[1] - oy, nv * a[2] - oz)
        for k in range(1, len(poly) - 1):
            b = verts[poly[k]]
            c = verts[poly[k + 1]]
            vk = dot3(a, cross3(b, c))
            vol6 += vk
            ngx += vk * (a[0] + b[0] + c[0])
            ngy += vk * (a[1] + b[1] + c[1])
            ngz += vk * (a[2] + b[2] + c[2])

            bo = (nv * b[0] - ox, nv * b[1] - oy, nv * b[2] - oz)
            co = (nv * c[0] - ox, nv * c[1] - oy, nv * c[2] - oz)
            vko = dot3(ao, cross3(bo, co))
            assert vko > 0, "tetrahedron from interior point does not have positive volume"
            vol6_o += vko
            ngx_o += vko * (ao[0] + bo[0] + co[0])
            ngy_o += vko * (ao[1] + bo[1] + co[1])
            ngz_o += vko * (ao[2] + bo[2] + co[2])
            ntet += 1

    assert vol6 > 0
    assert vol6_o == (nv ** 3) * vol6, "interior-point volume cross-check mismatch"
    dg = 4 * vol6
    ng = (ngx, ngy, ngz)

    # Cross-check shifted centroid: (1/V)*(O_sum + NG_o / (4*vol6_o)) == NG / DG
    dg_o = 4 * vol6_o
    for coord in range(3):
        lhs = (o_sum[coord] * dg_o + (ngx_o, ngy_o, ngz_o)[coord]) * dg
        rhs = nv * dg_o * ng[coord]
        assert lhs == rhs, "centroid cross-check mismatch"

    # Verify G lies strictly inside P (n_f . N_G < D_G * d_f for every face)
    for fid in range(nf):
        assert dot3(normals[fid], ng) < dg * offsets[fid], "centroid not strictly interior"

    # 1. Exact stable faces S
    stable_faces = []
    deg_f = 0
    for fid, poly in enumerate(faces):
        nf_vec = normals[fid]
        fl = len(poly)
        all_pos = True
        all_ge = True
        for idx in range(fl):
            u = verts[poly[idx]]
            w = verts[poly[(idx + 1) % fl]]
            inward = cross3(nf_vec, sub3(w, u))
            g_minus_u = (ng[0] - dg * u[0], ng[1] - dg * u[1], ng[2] - dg * u[2])
            val = dot3(inward, g_minus_u)
            if val <= 0:
                all_pos = False
            if val < 0:
                all_ge = False
        if all_pos:
            stable_faces.append(fid)
        elif all_ge:
            deg_f += 1

    # 2. Exact unstable vertices U (checked over BOTH adjacent neighbors and all vertices)
    unstable_verts = []
    non_unstable_witnesses = {}
    deg_v = 0
    for i in range(nv):
        vi = verts[i]
        g_minus_v = (ng[0] - dg * vi[0], ng[1] - dg * vi[1], ng[2] - dg * vi[2])

        adj_dots = [(j, dot3(g_minus_v, sub3(verts[j], vi))) for j in sorted(adj[i])]
        all_dots = [(j, dot3(g_minus_v, sub3(verts[j], vi))) for j in range(nv) if j != i]

        adj_pos = all(val > 0 for _, val in adj_dots)
        all_pos = all(val > 0 for _, val in all_dots)
        adj_ge = all(val >= 0 for _, val in adj_dots)
        all_ge = all(val >= 0 for _, val in all_dots)

        assert adj_pos == all_pos, "adjacent vs all-vertex unstable test disagreed"
        assert adj_ge == all_ge, "adjacent vs all-vertex degeneracy test disagreed"

        if adj_pos:
            min_dot = min(val for _, val in all_dots)
            unstable_verts.append((i, min_dot))
        elif adj_ge:
            deg_v += 1
        else:
            # Record an explicit adjacent distance-increasing neighbor witness (dot < 0)
            w_idx, w_dot = min(adj_dots, key=lambda pair: pair[1])
            assert w_dot < 0
            non_unstable_witnesses[i] = (w_idx, w_dot)

    # 3. Exact saddle edges H
    saddle_edges = []
    deg_e = 0
    for fid1, poly in enumerate(faces):
        fl = len(poly)
        nf1 = normals[fid1]
        for idx in range(fl):
            u_idx = poly[idx]
            w_idx = poly[(idx + 1) % fl]
            if u_idx > w_idx:
                continue
            fid2 = he_to_face[(w_idx, u_idx)]
            nf2 = normals[fid2]
            u = verts[u_idx]
            w = verts[w_idx]
            gu = (ng[0] - dg * u[0], ng[1] - dg * u[1], ng[2] - dg * u[2])
            gw = (ng[0] - dg * w[0], ng[1] - dg * w[1], ng[2] - dg * w[2])
            ae = dot3(gu, sub3(w, u))
            be = dot3(gw, sub3(u, w))
            if ae == 0 or be == 0:
                deg_e += 1
                continue
            if ae > 0 and be > 0:
                c1 = dot3(cross3(nf1, sub3(w, u)), gu)
                c2 = dot3(cross3(nf2, sub3(u, w)), gu)
                if c1 > 0 and c2 > 0:
                    saddle_edges.append((u_idx, w_idx))
                elif c1 >= 0 and c2 >= 0:
                    deg_e += 1

    s_cnt = len(stable_faces)
    h_cnt = len(saddle_edges)
    u_cnt = len(unstable_verts)
    nondeg = (deg_f == 0 and deg_e == 0 and deg_v == 0)
    assert nondeg, f"{name}: degenerate equilibrium (deg_f={deg_f}, deg_e={deg_e}, deg_v={deg_v})"
    assert s_cnt - h_cnt + u_cnt == 2, f"{name}: Poincare-Hopf violated ({s_cnt}-{h_cnt}+{u_cnt}!=2)"

    print(
        f"[{name}] V={nv} E={ne} F={nf} (tets={ntet}) "
        f"S={s_cnt} H={h_cnt} U={u_cnt} nondeg=1 PH={s_cnt - h_cnt + u_cnt} "
        f"D_G={dg} N_G={ng}",
        file=sys.stderr,
    )
    return {
        "V": nv,
        "E": ne,
        "F": nf,
        "S": s_cnt,
        "H": h_cnt,
        "U": u_cnt,
        "D_G": dg,
        "N_G": ng,
        "unstable_verts": unstable_verts,
        "non_unstable_witnesses": non_unstable_witnesses,
    }


def main():
    # Self-tests on known polyhedra
    cube = certify_polyhedron("control-cube", VERTICES_CUBE)
    assert (cube["V"], cube["E"], cube["F"], cube["S"], cube["H"], cube["U"]) == (8, 12, 6, 6, 12, 8)

    cg19 = certify_polyhedron("control-conway-guy-19", VERTICES_CONWAY_GUY_19)
    assert (cg19["V"], cg19["E"], cg19["F"], cg19["S"], cg19["H"], cg19["U"]) == (34, 51, 19, 1, 3, 4)

    # Primary certification: 14-vertex homogeneous mono-unstable polyhedron
    v14 = certify_polyhedron("mono-unstable-V14", VERTICES_V14, require_simplicial=True)
    assert (v14["V"], v14["E"], v14["F"], v14["S"], v14["H"], v14["U"]) == (14, 36, 24, 2, 1, 1)
    assert len(v14["unstable_verts"]) == 1
    assert len(v14["non_unstable_witnesses"]) == 13
    u_idx, u_min_dot = v14["unstable_verts"][0]
    print(
        f"[mono-unstable-V14] unique unstable vertex v[{u_idx}]={VERTICES_V14[u_idx]} "
        f"min_dot={u_min_dot} (>0); all 13 other vertices have adjacent witness dot<0",
        file=sys.stderr,
    )

    # Certified enclosure: V_U >= 7 (Bozoki et al. 2024), V_U <= 14 (verified above)
    print(json.dumps({"interval": ["7", "14"]}))


if __name__ == "__main__":
    main()
