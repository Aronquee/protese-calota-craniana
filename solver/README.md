# Solver Python

Solver linear elástico que lê o arquivo de entrada do Ansys (`ds.dat`) e resolve o mesmo problema fora do Ansys. Ele usa a mesma malha (SOLID187), o mesmo apoio fixo, a mesma pressão (SURF154) e o mesmo contato colado (MPC), e troca só as propriedades dos materiais.

Foi usado porque os sistemas de PEEK e PMMA do Ansys tinham E em Pa em vez de GPa (veja o README principal). Ele foi validado contra o caso do titânio no Ansys:

| Ti-6Al-4V | Ansys | Python | Δ |
|---|---|---|---|
| Deslocamento máx. | 7,08 nm | 7,05 nm | 0,4% |
| von Mises máx. no implante | 74,6 kPa | 76,4 kPa | 2,4% |
| von Mises máx. no osso | 6,16 kPa | 6,35 kPa | 3,1% |

## Arquivos

| Arquivo | O que faz |
|---|---|
| `solver.py` | Lê o `ds.dat`, monta a rigidez (tetraedro quadrático), a pressão e o contato colado, resolve e calcula a tensão de von Mises nos nós |
| `rodar_materiais.py` | Resolve Ti, PEEK e PMMA e grava `res.pkl` e `resumo.csv` |
| `render.py` | Gera os mapas de cores no estilo do Ansys a partir de `res.pkl` (precisa de pyvista) |
| `analise_distribuicao.py` | Tensão de von Mises no osso em todos os pontos de Gauss, com volume e distância até o implante, nas duas formulações do contato colado; grava `dist.pkl` |
| `graficos_distribuicao.py` | Gráficos (tema `claro` ou `escuro`) e CSV da distribuição a partir de `dist.pkl` |

## Contato colado: duas formulações

O contato colado amarra os nós de uma superfície à outra. `tie='bone_to_implant'` amarra os nós do osso à superfície do implante e é a formulação usada nos resultados do relatório. `tie='implant_to_bone'` faz o contrário. O deslocamento e a tensão no implante mudam menos de 1% entre as duas, mas o máximo nodal no osso muda bastante: com PEEK, cai de 18,2 kPa para 11,0 kPa. Por isso o relatório compara os materiais pela distribuição da tensão no osso, e não só pelo máximo.

## Uso

```bash
pip install -r requirements.txt
python rodar_materiais.py
python render.py PEEK PMMA Titanio
python analise_distribuicao.py
python graficos_distribuicao.py claro
```
