# Projeto do Ansys Workbench

Ansys Workbench 2026 R1 Student. Abra `projeto 18-11.wbpj`; a pasta `projeto 18-11_files/` precisa ficar ao lado dele, com o mesmo nome.

| Sistema | Pasta | Material do implante | Situação |
|---|---|---|---|
| A | `dp0/SYS` | PEEK | E = 3,8 **Pa** (erro de unidade); resultado inválido |
| B | `dp0/SYS-1` | PMMA | E = 2,8 **Pa** (erro de unidade); resultado inválido |
| C | `dp0/SYS-2` | Ti-6Al-4V (biblioteca do Ansys; 106,9 GPa a 22 °C) | Válido |

Os arquivos de resultado (`*.rst`) não estão no repositório. Abra o Mechanical e rode **Solve** para regenerá-los.

O `dp0/SYS*/MECH/ds.dat` é o arquivo de entrada do solver gerado pelo Mechanical. É ele que o solver Python (`../solver`) lê.
