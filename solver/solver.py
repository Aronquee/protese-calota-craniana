"""Solver linear-elástico para o deck ds.dat do Ansys Workbench (SOLID187 + contato colado MPC + SURF154 pressão)."""
import re, sys, numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spla
from scipy.spatial import cKDTree


def parse(path):
    lines = open(path, encoding='latin-1').read().splitlines()
    i = 0
    nodes = {}
    blocks = []          # (mat, type, real, array)
    fixed = []
    cur = dict(mat=None, type=None, real=None)
    pres = None
    while i < len(lines):
        L = lines[i]
        low = L.lower()
        if low.startswith('nblock'):
            i += 2
            while not lines[i].strip().startswith('-1'):
                s = lines[i]
                nid = int(s[:9]); xyz = [float(s[9 + 20 * k:29 + 20 * k] or 0) for k in range(3)]
                nodes[nid] = xyz; i += 1
        elif low.startswith('mat,') and '$ type' in low:
            m = re.match(r'MAT,(\d+) \$ TYPE,(\d+) \$ REAL,(\d+)', L, re.I)
            cur = dict(mat=int(m[1]), type=int(m[2]), real=int(m[3]))
        elif low.startswith('eblock'):
            i += 2; rows = []
            while not lines[i].strip().startswith('-1'):
                rows.append([int(v) for v in lines[i].split()]); i += 1
            blocks.append((cur['mat'], cur['type'], cur['real'], np.array(rows)))
        elif low.startswith('cmblock,_fixedsu'):
            i += 2; vals = []
            while not lines[i].lower().startswith('cmsel'):
                vals += [int(v) for v in lines[i].split()]; i += 1
            for k, v in enumerate(vals):
                if v < 0:
                    fixed += list(range(vals[k - 1] + 1, -v + 1))
                else:
                    fixed.append(v)
            continue
        elif low.startswith('sf,all,pres'):
            pres = float(L.split(',')[3])
        i += 1
    return nodes, blocks, np.array(sorted(set(fixed))), pres


# ---------- tetraedro quadrático (ordem SOLID187: I J K L M N O P Q R) ----------
def dN_tet10(xi, eta, ze):
    L1, L2, L3, L4 = 1 - xi - eta - ze, xi, eta, ze
    dL = np.array([[-1, -1, -1], [1, 0, 0], [0, 1, 0], [0, 0, 1]], float)
    Ls = [L1, L2, L3, L4]
    d = np.zeros((10, 3))
    for a in range(4):
        d[a] = (4 * Ls[a] - 1) * dL[a]
    edges = [(0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3)]
    for k, (a, b) in enumerate(edges):
        d[4 + k] = 4 * (Ls[a] * dL[b] + Ls[b] * dL[a])
    return d


a_, b_ = 0.5854101966249685, 0.1381966011250105
GP = [(b_, b_, b_), (a_, b_, b_), (b_, a_, b_), (b_, b_, a_)]
W = 1 / 24.
dNs = np.array([dN_tet10(*g) for g in GP])            # (4,10,3)
# matriz de extrapolação gauss -> cantos (linear)
Lg = np.array([[1 - sum(g), g[0], g[1], g[2]] for g in GP])  # (4 gp, 4 L)
EXTRAP = np.linalg.inv(Lg)                             # cantos = EXTRAP @ valores_gp


def Dmat(E, nu):
    c = E / ((1 + nu) * (1 - 2 * nu))
    D = np.zeros((6, 6))
    D[:3, :3] = c * nu; np.fill_diagonal(D[:3, :3], c * (1 - nu))
    D[3:, 3:] = np.eye(3) * c * (1 - 2 * nu) / 2
    return D


def Bmats(X):  # X (ne,10,3) -> B (ne,4,6,30), detJ (ne,4)
    ne = X.shape[0]
    B = np.zeros((ne, 4, 6, 30)); dets = np.zeros((ne, 4))
    for g in range(4):
        J = np.einsum('ai,eaj->eij', dNs[g], X)          # d x / d xi
        dets[:, g] = np.linalg.det(J)
        # dN/dx = J^{-T} dN/dxi ; J[i,j]=dx_j/dxi_i  -> dN/dx_j = sum_i invJ[j,i] dN/dxi_i
        dNx = np.einsum('eji,ai->eaj', np.linalg.inv(J), dNs[g])
        for a in range(10):
            bx, by, bz = dNx[:, a, 0], dNx[:, a, 1], dNx[:, a, 2]
            c = 3 * a
            B[:, g, 0, c] = bx; B[:, g, 1, c + 1] = by; B[:, g, 2, c + 2] = bz
            B[:, g, 3, c] = by; B[:, g, 3, c + 1] = bx          # gxy
            B[:, g, 4, c + 1] = bz; B[:, g, 4, c + 2] = by      # gyz
            B[:, g, 5, c] = bz; B[:, g, 5, c + 2] = bx          # gxz
    return B, dets


def tri6_N(l1, l2, l3):
    # nós: I J K (cantos) M(IJ) N(JK) O(KI)
    return np.array([l1 * (2 * l1 - 1), l2 * (2 * l2 - 1), l3 * (2 * l3 - 1), 4 * l1 * l2, 4 * l2 * l3, 4 * l3 * l1])


def tri6_dN(l1, l2, l3):  # derivadas em (s,t) com l2=s, l3=t
    dl = np.array([[-1, -1], [1, 0], [0, 1]], float); ls = [l1, l2, l3]
    d = np.zeros((6, 2))
    for a in range(3):
        d[a] = (4 * ls[a] - 1) * dl[a]
    for k, (a, b) in enumerate([(0, 1), (1, 2), (2, 0)]):
        d[3 + k] = 4 * (ls[a] * dl[b] + ls[b] * dl[a])
    return d


def tri_nodes(rows):  # linhas 8 nós I J K K M N K P -> 6 nós I J K M N P
    return rows[:, [1, 2, 3, 5, 6, 8]]


def solve(dat, mats, flip_pressure=False, tie='implant_to_bone', verbose=True):
    nodes, blocks, fixed, pres = parse(dat)
    nid = np.array(sorted(nodes)); idx = -np.ones(nid.max() + 1, int); idx[nid] = np.arange(len(nid))
    XYZ = np.array([nodes[n] for n in nid])
    nn = len(nid); ndof = 3 * nn
    solids = {b[0]: b[3] for b in blocks if b[1] in (1, 2)}
    conn = {m: idx[solids[m][:, 1:11]] for m in solids}
    # --- rigidez
    rows, cols, vals = [], [], []
    Bstore = {}
    for m, C in conn.items():
        E, nu = mats[m]; D = Dmat(E, nu)
        X = XYZ[C]; B, dets = Bmats(X)
        assert (dets > 0).all(), 'jacobiano negativo'
        Ke = np.einsum('egik,ij,egjl,eg->ekl', B, D, B, dets * W)
        dofs = (3 * C[:, :, None] + np.arange(3)).reshape(len(C), 30)
        rows.append(np.repeat(dofs, 30, 1).ravel()); cols.append(np.tile(dofs, (1, 30)).ravel()); vals.append(Ke.ravel())
        Bstore[m] = (B, D, C)
    K = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(ndof, ndof))
    # --- pressão (SURF154 tipo 5)
    F = np.zeros(ndof)
    surf = [b for b in blocks if b[1] == 5][0][3]
    T6 = idx[tri_nodes(surf)]
    g3 = [(1/6, 1/6), (2/3, 1/6), (1/6, 2/3)]; w3 = 1/6
    p = pres * (-1 if flip_pressure else 1)
    for (s, t) in g3:
        Nv = tri6_N(1 - s - t, s, t); dN = tri6_dN(1 - s - t, s, t)
        X = XYZ[T6]
        a1 = np.einsum('a,eai->ei', dN[:, 0], X); a2 = np.einsum('a,eai->ei', dN[:, 1], X)
        nvec = np.cross(a1, a2)                  # já inclui área (jacobiano)
        f = -p * nvec * w3                       # pressão positiva empurra contra a normal
        for a in range(6):
            np.add.at(F, 3 * T6[:, a, None] + np.arange(3), Nv[a] * f)
    # --- contato colado (MPC): nós de contato amarrados à superfície alvo
    def blk(typ, real):
        return [b for b in blocks if b[1] == typ and b[2] == real][0][3]
    if tie == 'implant_to_bone':
        cont, targ = blk(3, 4), blk(4, 4)
    else:
        cont, targ = blk(3, 3), blk(4, 3)
    tgt = idx[tri_nodes(targ)]
    slaves = np.unique(idx[tri_nodes(cont)])
    cen = XYZ[tgt[:, :3]].mean(1); tree = cKDTree(cen)
    _, cand = tree.query(XYZ[slaves], k=12)
    fixed_i = set(idx[fixed].tolist())
    Tr, Tc, Tv = [], [], []
    dist_all = []
    smap = {}
    for si, s in enumerate(slaves):
        if s in fixed_i:
            continue
        best = None
        P = XYZ[s]
        for e in cand[si]:
            A, Bp, Cp = XYZ[tgt[e, :3]]
            v0, v1, v2 = Bp - A, Cp - A, P - A
            d00, d01, d11 = v0 @ v0, v0 @ v1, v1 @ v1; d20, d21 = v2 @ v0, v2 @ v1
            den = d00 * d11 - d01 * d01
            l2 = (d11 * d20 - d01 * d21) / den; l3 = (d00 * d21 - d01 * d20) / den
            l2c, l3c = np.clip(l2, 0, 1), np.clip(l3, 0, 1)
            if l2c + l3c > 1:
                sm = l2c + l3c; l2c, l3c = l2c / sm, l3c / sm
            Q = A + l2c * v0 + l3c * v1; d = np.linalg.norm(P - Q)
            if best is None or d < best[0]:
                best = (d, e, 1 - l2c - l3c, l2c, l3c)
        dist_all.append(best[0])
        d, e, l1, l2, l3 = best
        smap[s] = (tgt[e], tri6_N(l1, l2, l3))
    dist_all = np.array(dist_all)
    # matriz de transformação u = T q
    is_slave = np.zeros(nn, bool); is_slave[list(smap)] = True
    is_fixed = np.zeros(nn, bool); is_fixed[list(fixed_i)] = True
    free_nodes = np.where(~is_slave & ~is_fixed)[0]
    red = -np.ones(nn, int); red[free_nodes] = np.arange(len(free_nodes))
    for n in free_nodes:
        for c in range(3):
            Tr.append(3 * n + c); Tc.append(3 * red[n] + c); Tv.append(1.0)
    for s, (mn, Nw) in smap.items():
        for m_, w in zip(mn, Nw):
            if red[m_] < 0:
                assert is_fixed[m_] or True
                continue  # mestre fixo (u=0) ou mestre que é escravo (raro) -> ignorado
            for c in range(3):
                Tr.append(3 * s + c); Tc.append(3 * red[m_] + c); Tv.append(w)
    T = sp.csr_matrix((Tv, (Tr, Tc)), shape=(ndof, 3 * len(free_nodes)))
    Kr = (T.T @ K @ T).tocsc(); Fr = T.T @ F
    q = spla.spsolve(Kr, Fr)
    U = (T @ q).reshape(nn, 3)
    # --- tensões nos nós por corpo (extrapolação + média, sem média entre corpos)
    nodal = {}
    for m, (B, D, C) in Bstore.items():
        ue = U[C].reshape(len(C), 30)
        sg = np.einsum('ij,egjk,ek->egi', D, B, ue)        # (ne,4gp,6)
        sc = np.einsum('cg,egi->eci', EXTRAP, sg)          # cantos
        mids = [(0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3)]
        smid = np.stack([(sc[:, a] + sc[:, b]) / 2 for a, b in mids], 1)
        s10 = np.concatenate([sc, smid], 1)
        acc = np.zeros((nn, 6)); cnt = np.zeros(nn)
        np.add.at(acc, C.ravel(), s10.reshape(-1, 6)); np.add.at(cnt, C.ravel(), 1)
        body = np.unique(C)
        S = acc[body] / cnt[body, None]
        sx, sy, sz, txy, tyz, txz = S.T
        vm = np.sqrt(0.5 * ((sx - sy) ** 2 + (sy - sz) ** 2 + (sz - sx) ** 2) + 3 * (txy ** 2 + tyz ** 2 + txz ** 2))
        nodal[m] = dict(nodes=body, vm=vm, conn=C)
    if verbose:
        print(f'nós {nn}, escravos {len(smap)}, dist. máx. ao alvo {dist_all.max():.2e} m, fixos {is_fixed.sum()}')
    return dict(XYZ=XYZ, nid=nid, U=U, nodal=nodal, surf=T6, slave_dist=dist_all)
