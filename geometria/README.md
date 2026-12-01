# Geometria

Caso B0002 do MUG500+ (Li et al., 2021, CC BY 4.0). Todos os STLs estão em mm, nas coordenadas originais do banco: o implante encaixa no defeito sem precisar ser movido.

A geometria teve três tentativas. Só a terceira foi usada na análise.

| Pasta | Arquivos | Situação |
|---|---|---|
| `tentativa-1/` | `osso_B0002_recorte.stl` (52 650 faces), `implante_B0002_limpo.stl` (12 020 faces) | Descartada: 43 faces com interseção (36 no osso, 7 no implante); a malha não teve qualidade para a análise |
| `tentativa-2/` | `osso_B0002_contato2.stl`, `implante_B0002_remesh2.stl` (~69 mil faces no total) | Descartada: sem interseções, mas com facetas de ~0,6–0,8 mm; os nós estouraram o limite da licença estudantil |
| tentativa 3 | dentro do projeto do Ansys (`ansys/projeto 18-11_files/dp0/SYS*/DM/*.scdocx`) | Final: decimação para facetas de ~1,5 mm (implante) e ~2,0 mm (osso) |

O osso é um bloco recortado em volta do defeito (~78 × 74 mm), com cortes planos: 4 laterais, 1 interno a ~2 cm de profundidade, 2 chanfros a 45° e 1 plano pequeno na base do crânio. O implante mede ~21 × 52 × 57 mm (~4 860 mm³).

`renders/` contém as imagens 3D geradas a partir dos STLs: o conjunto montado e explodido, as interseções da tentativa 1 (círculos vermelhos) e a densidade de facetas da tentativa 2.
