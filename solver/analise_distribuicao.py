"""Distribuição da tensão de von Mises no osso para Ti-6Al-4V, PEEK e PMMA.

Resolve os três materiais com solver.py (mesma malha, apoio, pressão e contato colado
do ds.dat do Ansys) nas duas formulações possíveis do contato colado:
  bone_to_implant  - nós do osso amarrados à superfície do implante (usada no relatório)
  implant_to_bone  - nós do implante amarrados à superfície do osso (contato invertido)

Para cada caso guarda, nos pontos de Gauss do osso, a tensão de von Mises, o volume
associado e a distância do centróide do elemento até o implante. Grava dist.pkl,
lido por graficos_distribuicao.py.

Uso: python analise_distribuicao.py caminho/para/ds.dat
"""
import sys, pickle
import numpy as np
from scipy.spatial import cKDTree
from solver import solve, Bmats, Dmat, W

DAT = sys.argv[1] if len(sys.argv) > 1 else '../ansys/projeto 18-11_files/dp0/SYS/MECH/ds.dat'
OSSO = (14e9, 0.30)
IMPLANTES = {'Ti': (1.069e11, 0.323),   # Ti-6Al-4V da biblioteca do Ansys a 22 °C
             'PEEK': (3.8e9, 0.39),
             'PMMA': (2.8e9, 0.37)}

out = {}
for tie in ['bone_to_implant', 'implant_to_bone']:
    for k, imp in IMPLANTES.items():
        mats = {1: OSSO, 2: imp}
        R = solve(DAT, mats, tie=tie, verbose=False)
        XYZ, U = R['XYZ'], R['U']
        C = R['nodal'][1]['conn']                      # elementos do osso
        X = XYZ[C]
        B, dets = Bmats(X)
        ue = U[C].reshape(len(C), 30)
        sg = np.einsum('ij,egjk,ek->egi', Dmat(*mats[1]), B, ue)
        sx, sy, sz, txy, tyz, txz = np.moveaxis(sg, 2, 0)
        vm = np.sqrt(0.5 * ((sx - sy) ** 2 + (sy - sz) ** 2 + (sz - sx) ** 2)
                     + 3 * (txy ** 2 + tyz ** 2 + txz ** 2))
        arvore = cKDTree(XYZ[R['nodal'][2]['nodes']])
        d, _ = arvore.query(X[:, :4].mean(1))
        out[(tie, k)] = dict(vm=vm.ravel(), vol=(dets * W).ravel(), d=np.repeat(d, 4),
                             nodalmax=R['nodal'][1]['vm'].max())
        print(f'{tie:16s} {k:5s} vM máx. nodal no osso = {out[(tie, k)]["nodalmax"]:.0f} Pa')

pickle.dump(out, open('dist.pkl', 'wb'))
