# Resultados

| Pasta | Conteúdo | Origem |
|---|---|---|
| `ansys/configuracao/` | Malha final, apoio fixo, pressão de 50 kPa e propriedades dos materiais | Ansys |
| `ansys/titanio/` | Deformação e von Mises (implante, osso, total) com Ti-6Al-4V | Ansys, **válido** |
| `ansys/peek_pmma_invalidos/` | Os mesmos mapas para PEEK e PMMA | Ansys, **inválido**: E digitado em Pa (3,8 Pa e 2,8 Pa) em vez de GPa |
| `solver/peek/`, `solver/pmma/` | Deformação e von Mises de PEEK e PMMA refeitos | Solver Python, **válido** |
| `solver/resumo.csv` | Máximos por material, incluindo Ti no solver Python e no Ansys | Solver Python |
| `distribuicao_tensao_osso/` | Razão PEEK/Ti e PMMA/Ti por estatística e perfil da tensão média no osso por distância ao implante, mais o CSV | `analise_distribuicao.py` + `graficos_distribuicao.py` |

`configuracao/pressao_50kPa.png` é a configuração final da pressão. `pressao_50kPa_versao_anterior.png` é uma configuração anterior, guardada só como registro.

## Distribuição da tensão no osso

| Tensão de von Mises no osso | Ti | PEEK | PMMA | PEEK ÷ Ti |
|---|---|---|---|---|
| média (ponderada por volume) | 185 Pa | 279 Pa | 282 Pa | 1,5× |
| mediana | 122 Pa | 165 Pa | 166 Pa | 1,4× |
| p99 | 1,0 kPa | 1,8 kPa | 1,8 kPa | 1,8× |
| máximo nodal, contato do relatório | 6,3 kPa | 18,2 kPa | 20,5 kPa | 2,9× |
| máximo nodal, contato invertido | 6,0 kPa | 11,0 kPa | 11,7 kPa | 1,8× |

A diferença entre os materiais aparece em todo o osso: 1,4× mesmo a mais de 16 mm do implante, e 1,9× no primeiro milímetro junto à interface. Só o máximo nodal chega a 3×, e ele depende da formulação numérica do contato colado.
