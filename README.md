# Prótese de calota craniana: análise por elementos finitos (Ti-6Al-4V × PEEK × PMMA)

Trabalho em grupo da disciplina de Engenharia Biomédica da UFABC. Analisamos por elementos finitos, no Ansys Workbench, um implante de cranioplastia sob a mesma geometria e o mesmo carregamento, mudando só o material: Ti-6Al-4V, PEEK e PMMA.

**Grupo:** Erika Figueiredo Silva · Felipe Fonseca Machado · Gustavo Oliveira Milan · Matheus Aronque e Silva · Mikaelli de Sousa Amâncio
**Professor:** Ronny Calixto Carbonari

![Conjunto osso + implante, vista explodida](geometria/renders/conjunto_vista_explodida.png)

## Modelo

| Item | Valor |
|---|---|
| Geometria | Caso B0002 do banco MUG500+ (defeito frontotemporal esquerdo), osso recortado em volta do defeito |
| Análise | Static Structural, linear elástica, materiais isotrópicos |
| Malha | 21 489 tetraedros quadráticos (SOLID187), 43 030 nós; facetas de 1,5 mm (implante) e 2,0 mm (osso) |
| Contato | Colado (bonded) entre implante e osso |
| Apoio | Fixo nas faces laterais (de corte) do bloco de osso |
| Carga | Pressão de 50 kPa, em rampa de 0 a 1 s, sobre 122 faces no centro do implante (~10 cm², ≈ 50 N) |
| Materiais | Osso cortical 14 GPa / 0,30 · Ti-6Al-4V 106,9 GPa / 0,32 (a 22 °C) · PEEK 3,8 GPa / 0,39 · PMMA 2,8 GPa / 0,37 |

## Resultados principais

| Resultado (t = 1 s) | Ti-6Al-4V | PEEK | PMMA |
|---|---|---|---|
| Deformação máx. do implante | 7,08 nm | 172 nm | 232 nm |
| von Mises máx. no implante | 74,6 kPa | 77,4 kPa | 77,0 kPa |
| von Mises médio no osso (todo o volume) | 185 Pa | 279 Pa (1,5×) | 282 Pa (1,5×) |
| von Mises máx. nodal no osso | 6,16 kPa | 18,2 kPa | 20,5 kPa |

A tensão no implante quase não muda entre os materiais. Já o osso fica cerca de 1,5 vez mais solicitado com PEEK e PMMA em todo o volume, e cerca de 2 vezes junto à interface. O máximo nodal no osso sugere 3 vezes, mas ele varia cerca de 40% com a formulação do contato colado, então não deve ser usado sozinho para comparar os materiais. Os detalhes estão em [`resultados/distribuicao_tensao_osso`](resultados/distribuicao_tensao_osso) e na seção 5.3 do relatório.

Ti-6Al-4V: Ansys Mechanical. PEEK e PMMA: solver Python deste repositório, que lê o `ds.dat` do Ansys e foi validado contra o caso do titânio (diferença de até ~3%).

## Estrutura

```
.
├── ansys/                        Projeto do Ansys Workbench 2026 R1 Student
│   ├── projeto 18-11.wbpj
│   └── projeto 18-11_files/
├── geometria/
│   ├── tentativa-1/              STLs com faces que se cruzam (descartados)
│   ├── tentativa-2/              STLs com facetas demais (descartados)
│   └── renders/                  Imagens 3D do conjunto e das tentativas
├── solver/                       Solver de elementos finitos em Python e scripts de análise
├── resultados/
│   ├── ansys/                    Prints do Ansys (configuração, titânio, PEEK/PMMA inválidos)
│   ├── solver/                   Mapas de PEEK e PMMA refeitos com o solver Python
│   └── distribuicao_tensao_osso/ Percentis e perfil da tensão no osso nos três materiais
├── relatorio/                    Relatório final (.docx)
└── apresentacao/                 Link para os slides
```

## Como reproduzir

### Ansys

Abra `ansys/projeto 18-11.wbpj` no Ansys Workbench 2026 R1 (Student). Os arquivos de resultado (`*.rst`) não estão no repositório porque são grandes e podem ser regenerados: abra o Mechanical e rode **Solve**.

Os três sistemas usam a mesma geometria, malha, contato e carregamento:

| Sistema | Pasta | Material do implante |
|---|---|---|
| A | `dp0/SYS` | PEEK |
| B | `dp0/SYS-1` | PMMA |
| C | `dp0/SYS-2` | Ti-6Al-4V (biblioteca do Ansys) |

> ⚠️ **PEEK e PMMA no Ansys estão com E em Pa, não em GPa** (3,8 Pa e 2,8 Pa; veja `resultados/ansys/configuracao/material_peek_E_em_Pa.png`). Por isso os resultados de PEEK e PMMA calculados dentro do Ansys são inválidos e foram refeitos com o solver Python. Para corrigir no Ansys, edite o módulo de Young no Engineering Data para 3,8e9 e 2,8e9 Pa e rode Solve.

### Solver Python

```bash
cd solver
pip install -r requirements.txt

python rodar_materiais.py            # resolve Ti, PEEK e PMMA -> res.pkl e resumo.csv
python render.py PEEK PMMA Titanio   # mapas de cores no estilo do Ansys -> out/
python analise_distribuicao.py       # tensão no osso nos pontos de Gauss, 2 formulações de contato -> dist.pkl
python graficos_distribuicao.py claro   # gráficos e CSV da distribuição
```

Os scripts usam por padrão o `ds.dat` dentro de `../ansys/`. Também aceitam outro caminho como primeiro argumento.

## Fonte da geometria

Li, J. et al. *MUG500+: Database of 500 high-resolution healthy human skulls and 29 craniotomy skulls and implants.* Data in Brief 39, 107524 (2021). Repositório: [doi:10.6084/m9.figshare.9616319](https://doi.org/10.6084/m9.figshare.9616319). Licença CC BY 4.0.
