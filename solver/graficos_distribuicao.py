"""Gráficos da distribuição da tensão de von Mises no osso (Ti x PEEK x PMMA).

Lê dist.pkl (gerado por analise_distribuicao.py) e grava:
  razao_estatisticas_<tema>.png  - razão PEEK/Ti e PMMA/Ti por estatística
  perfil_distancia_<tema>.png    - tensão média no osso por distância ao implante
  tensao_osso_distribuicao.csv   - os números dos dois gráficos

Uso: python graficos_distribuicao.py [claro|escuro]
"""
import sys, pickle
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

tema = sys.argv[1] if len(sys.argv) > 1 else 'claro'
TEMAS = {
    'claro': dict(bg='#FFFFFF', ink='#1A1D23', mute='#5B6270', grid='#E3E5E8',
                  cor={'Ti': '#3B6FD4', 'PEEK': '#C77A12', 'PMMA': '#1E9A84'}),
    'escuro': dict(bg='#14161B', ink='#F1EDE4', mute='#9AA3B2', grid='#2A2F38',
                   cor={'Ti': '#5E8FE0', 'PEEK': '#D98A1F', 'PMMA': '#2BAE97'}),
}
T = TEMAS[tema]
COR = T['cor']
NOME = {'Ti': 'Ti-6Al-4V', 'PEEK': 'PEEK', 'PMMA': 'PMMA'}
plt.rcParams.update({'font.size': 15, 'text.color': T['ink'], 'axes.labelcolor': T['ink'],
                     'xtick.color': T['mute'], 'ytick.color': T['mute'], 'axes.edgecolor': T['grid']})

o = pickle.load(open('dist.pkl', 'rb'))
REL, INV = 'bone_to_implant', 'implant_to_bone'   # REL = formulação usada no relatório


def pct(v, w, q):
    """Percentil ponderado pelo volume dos pontos de Gauss."""
    i = np.argsort(v)
    cw = np.cumsum(w[i]) / w.sum()
    return np.interp(q / 100, cw, v[i])


est = {}
for k in COR:
    r = o[(REL, k)]
    v, w = r['vm'], r['vol']
    est[k] = {'media': np.average(v, weights=w), 'p50': pct(v, w, 50), 'p90': pct(v, w, 90),
              'p99': pct(v, w, 99), 'p999': pct(v, w, 99.9),
              'maxA': o[(REL, k)]['nodalmax'], 'maxB': o[(INV, k)]['nodalmax']}

bins = [0, 1, 2, 4, 8, 16, 1e9]
rot_bins = ['0–1', '1–2', '2–4', '4–8', '8–16', '> 16']
perfil = {}
for k in COR:
    r = o[(REL, k)]
    d = r['d'] * 1e3
    perfil[k] = [np.average(r['vm'][(d >= a) & (d < b)], weights=r['vol'][(d >= a) & (d < b)]) / 1e3
                 for a, b in zip(bins[:-1], bins[1:])]

fmt = lambda v: f'{v:.1f}×'.replace('.', ',')

# --- Figura 1: razões por estatística
chaves = ['media', 'p50', 'p90', 'p99', 'p999', 'maxA', 'maxB']
rotulos = ['média', 'mediana', 'p90', 'p99', 'p99,9', 'máximo\n(contato do\nrelatório)', 'máximo\n(contato\ninvertido)']
fig, ax = plt.subplots(figsize=(13, 6.4), dpi=150, facecolor=T['bg'])
ax.set_facecolor(T['bg'])
x = np.arange(len(chaves)); lw = 0.34
for j, k in enumerate(['PEEK', 'PMMA']):
    rr = [est[k][q] / est['Ti'][q] for q in chaves]
    xs = x + (j - 0.5) * (lw + 0.02)
    ax.bar(xs, rr, lw, color=COR[k], label=f'{k} ÷ Ti', zorder=3)
    for xi, v in zip(xs, rr):
        ax.text(xi, v + 0.05, fmt(v), ha='center', va='bottom', fontsize=13, color=T['ink'])
ax.axhline(1, color=T['mute'], lw=1.2, ls='--', zorder=4, label='igual ao Ti (1×)')
ax.set_xticks(x, rotulos); ax.set_ylim(0, 3.6); ax.set_xlim(-0.6, 6.6)
ax.set_ylabel('tensão no osso ÷ tensão com Ti')
ax.grid(axis='y', color=T['grid'], lw=0.8, zorder=0)
for s in ['top', 'right', 'left']:
    ax.spines[s].set_visible(False)
ax.legend(frameon=False, loc='upper left', fontsize=14)
fig.tight_layout(); fig.savefig(f'razao_estatisticas_{tema}.png', facecolor=T['bg'])

# --- Figura 2: perfil por distância ao implante
fig, ax = plt.subplots(figsize=(13, 6.4), dpi=150, facecolor=T['bg'])
ax.set_facecolor(T['bg'])
for k in COR:
    ax.plot(range(6), perfil[k], '-o', color=COR[k], lw=2.5, ms=9, label=NOME[k], zorder=3)
for i in range(6):
    ax.text(i, perfil['PMMA'][i] * 1.22, fmt(perfil['PEEK'][i] / perfil['Ti'][i]),
            ha='center', color=T['mute'], fontsize=13)
ax.set_yscale('log'); ax.set_ylim(0.02, 2.2); ax.set_xlim(-0.3, 5.4)
ax.set_xticks(range(6), rot_bins)
ax.set_xlabel('distância até o implante (mm)')
ax.set_ylabel('von Mises médio no osso (kPa, log)')
ax.yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f'{v:g}'.replace('.', ',')))
ax.grid(color=T['grid'], lw=0.8, zorder=0)
for s in ['top', 'right', 'left']:
    ax.spines[s].set_visible(False)
ax.legend(frameon=False, loc='upper right', fontsize=14, title='números: PEEK ÷ Ti', title_fontsize=13)
fig.tight_layout(); fig.savefig(f'perfil_distancia_{tema}.png', facecolor=T['bg'])

# --- CSV
nomes = {'media': 'media (ponderada por volume)', 'p50': 'mediana', 'p90': 'p90', 'p99': 'p99', 'p999': 'p99.9',
         'maxA': 'maximo nodal (contato do relatorio: osso amarrado ao implante)',
         'maxB': 'maximo nodal (contato invertido: implante amarrado ao osso)'}
L = ['estatistica,Ti_Pa,PEEK_Pa,PMMA_Pa,PEEK_sobre_Ti,PMMA_sobre_Ti']
for q, n in nomes.items():
    L.append(f'"{n}",{est["Ti"][q]:.0f},{est["PEEK"][q]:.0f},{est["PMMA"][q]:.0f},'
             f'{est["PEEK"][q] / est["Ti"][q]:.2f},{est["PMMA"][q] / est["Ti"][q]:.2f}')
L += ['', 'distancia_ao_implante_mm,Ti_kPa,PEEK_kPa,PMMA_kPa,PEEK_sobre_Ti']
for b, i in zip(['0-1', '1-2', '2-4', '4-8', '8-16', '>16'], range(6)):
    L.append(f'{b},{perfil["Ti"][i]:.3f},{perfil["PEEK"][i]:.3f},{perfil["PMMA"][i]:.3f},'
             f'{perfil["PEEK"][i] / perfil["Ti"][i]:.2f}')
open('tensao_osso_distribuicao.csv', 'w').write('\n'.join(L) + '\n')
