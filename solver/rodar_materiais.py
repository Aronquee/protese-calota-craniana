"""Resolve o modelo para Ti-6Al-4V, PEEK e PMMA a partir do ds.dat do Ansys.

Gera:
  res.pkl     - campos de deslocamento e tensão, lido por render.py
  resumo.csv  - deslocamento e tensão de von Mises máximos por material

Uso: python rodar_materiais.py [caminho/para/ds.dat]

A malha, o apoio fixo, a pressão e o contato colado vêm do ds.dat; só as
propriedades do implante mudam. Qualquer um dos três ds.dat do projeto serve,
porque os três sistemas têm a mesma geometria, malha e carregamento.
"""
import sys, pickle
import numpy as np
from solver import solve

DAT = sys.argv[1] if len(sys.argv) > 1 else '../ansys/projeto 18-11_files/dp0/SYS-2/MECH/ds.dat'
OSSO = (14e9, 0.30)                      # material 1 no ds.dat
IMPLANTES = {                            # material 2 no ds.dat
    'Titanio': (1.069e11, 0.323),        # Ti-6Al-4V da biblioteca do Ansys a 22 °C
    'PEEK': (3.8e9, 0.39),
    'PMMA': (2.8e9, 0.37),
}
# Formulação do contato colado usada no relatório: nós do osso amarrados à
# superfície do implante. A alternativa ('implant_to_bone') muda o máximo nodal
# no osso (ver analise_distribuicao.py e o README).
TIE = 'bone_to_implant'

res, linhas = {}, ['material,E_implante_Pa,nu,desloc_max_implante_m,desloc_max_osso_m,'
                   'vonMises_max_implante_Pa,vonMises_max_osso_Pa']
for nome, (E, nu) in IMPLANTES.items():
    R = solve(DAT, {1: OSSO, 2: (E, nu)}, tie=TIE)
    res[nome] = R
    u = np.linalg.norm(R['U'], axis=1)
    ui, uo = u[R['nodal'][2]['nodes']].max(), u[R['nodal'][1]['nodes']].max()
    si, so = R['nodal'][2]['vm'].max(), R['nodal'][1]['vm'].max()
    linhas.append(f'{nome},{E:.4g},{nu},{ui:.4g},{uo:.4g},{si:.0f},{so:.0f}')
    print(linhas[-1])

pickle.dump(res, open('res.pkl', 'wb'))
open('resumo.csv', 'w').write('\n'.join(linhas) + '\n')
