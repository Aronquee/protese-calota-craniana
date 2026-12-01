import pickle, numpy as np, pyvista as pv, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, BoundaryNorm
import warnings; warnings.filterwarnings('ignore')
pv.OFF_SCREEN = True

res = pickle.load(open('res.pkl', 'rb'))
ANSYS = ['#0000ff', '#0080ff', '#00c0ff', '#00e0c0', '#00ff00', '#c0ff00', '#ffff00', '#ff8000', '#ff0000']
cmap = ListedColormap(ANSYS)


def grid(R, mats):
    cells, XYZ = [], R['XYZ']
    for m in mats:
        C = R['nodal'][m]['conn']
        cells.append(np.hstack([np.full((len(C), 1), 10), C]))
    cells = np.vstack(cells)
    used = np.unique(cells[:, 1:]); loc = -np.ones(len(XYZ), int); loc[used] = np.arange(len(used))
    cells[:, 1:] = loc[cells[:, 1:]]
    g = pv.UnstructuredGrid(cells.ravel(), np.full(len(cells), pv.CellType.QUADRATIC_TETRA), XYZ[used])
    g.point_data['gid'] = used
    return g.extract_surface(nonlinear_subdivision=0)


def nodal_field(R, mats, kind):
    nn = len(R['XYZ']); f = np.full(nn, np.nan)
    if kind == 'u':
        f[:] = np.linalg.norm(R['U'], axis=1)
    else:
        for m in mats:  # sem média entre corpos: na interface fica o valor do último corpo
            d = R['nodal'][m]; f[d['nodes']] = d['vm']
    return f


def render(R, mats, kind, title_lines, fname, unit):
    surf = grid(R, mats)
    f = nodal_field(R, mats, kind)
    ids = surf.point_data['gid']
    vals = f[ids]
    if kind == 's' and len(mats) == 2:
        # na interface, mostra o maior dos dois corpos (como o pico que o Mechanical reporta)
        v1 = np.full(len(f), np.nan); v2 = v1.copy()
        v1[R['nodal'][1]['nodes']] = R['nodal'][1]['vm']; v2[R['nodal'][2]['nodes']] = R['nodal'][2]['vm']
        vals = np.fmax(v1, v2)[ids]
    allv = f if not (kind == 's' and len(mats) == 2) else np.fmax(v1, v2)
    body = np.unique(np.concatenate([R['nodal'][m]['nodes'] for m in mats]))
    vmin, vmax = np.nanmin(allv[body]), np.nanmax(allv[body])
    gmax, gmin = body[np.nanargmax(allv[body])], body[np.nanargmin(allv[body])]
    bounds = np.linspace(vmin, vmax, 10)
    surf.point_data['f'] = vals
    p = pv.Plotter(off_screen=True, window_size=(1100, 880))
    p.set_background('#7a7a7a', top='#1e1e1e')
    p.add_mesh(surf, scalars='f', cmap=ANSYS, clim=(vmin, vmax), n_colors=9, show_edges=True,
               edge_color='#101010', line_width=0.4, show_scalar_bar=False, lighting=True,
               interpolate_before_map=True)
    p.camera_position = 'yz'
    p.camera.azimuth = 0
    p.camera.elevation = 0
    p.reset_camera(); p.camera.zoom(1.25)
    # marcadores de máximo e mínimo
    for i, lab, col in [(gmax, 'Max', 'red'), (gmin, 'Min', 'blue')]:
        p.add_point_labels(R['XYZ'][[i]], [lab], point_color=col, point_size=10, font_size=18,
                           text_color='white', shape_color=col, shape_opacity=0.9, always_visible=True)
    p.add_axes(line_width=3, labels_off=False)
    img = p.screenshot(return_img=True); p.close()

    fig = plt.figure(figsize=(13.2, 7.2), dpi=110, facecolor='#2b2b2b')
    ax = fig.add_axes([0.25, 0.0, 0.75, 1.0]); ax.imshow(img); ax.axis('off')
    tx = fig.add_axes([0, 0, 0.25, 1]); tx.axis('off'); tx.set_facecolor('#2b2b2b')
    y = 0.95
    for k, t in enumerate(title_lines):
        tx.text(0.06, y, t, color='white', fontsize=13 if k == 0 else 11, weight='bold' if k == 0 else 'normal', transform=tx.transAxes)
        y -= 0.04
    # legenda estilo Ansys
    lg = fig.add_axes([0.03, 0.30, 0.018, 0.36])
    lg.imshow(np.arange(9)[::-1, None], cmap=cmap, aspect='auto'); lg.set_xticks([]); lg.set_yticks([])
    for s in lg.spines.values(): s.set_color('white')
    fmt = (lambda v: (f'{v:.5g}' if v >= 1e-3 else f'{v:.4e}').replace('.', ',')) if kind == 's' else (lambda v: f'{v:.4e}'.replace('.', ','))
    for k, b in enumerate(bounds):
        yy = 0.30 + 0.36 * k / 9
        lab = fmt(b)
        if k == 9: lab += ' Max'
        if k == 0: lab += ' Min'
        fig.text(0.055, yy - 0.006, lab, color='white', fontsize=10.5, weight='bold' if k in (0, 9) else 'normal')
    fig.text(0.03, 0.22, f'Unidade: {unit}', color='#cccccc', fontsize=10)
    fig.text(0.03, 0.06, 'Reprocessado fora do Ansys a partir do ds.dat\n(mesma malha, engaste, pressão e contato colado)', color='#999999', fontsize=8.5)
    fig.savefig(fname, facecolor=fig.get_facecolor()); plt.close(fig)
    return vmin, vmax


if __name__ == '__main__':
    import sys, os
    os.makedirs('out', exist_ok=True)
    mats_names = {'PEEK': 'PEEK (E = 3,8 GPa; ν = 0,39)', 'PMMA': 'PMMA (E = 2,8 GPa; ν = 0,37)', 'Titanio': 'Ti-6Al-4V (E ≈ 107 GPa)'}
    only = sys.argv[1:] or ['PEEK', 'PMMA']
    summary = {}
    for mat in only:
        R = res[mat]
        jobs = [('Deformação implante', [2], 'u', 'Total Deformation', 'm'),
                ('Deformação osso', [1], 'u', 'Total Deformation', 'm'),
                ('Estresse implante', [2], 's', 'Equivalent (von-Mises) Stress', 'Pa'),
                ('Estresse osso', [1], 's', 'Equivalent (von-Mises) Stress', 'Pa'),
                ('Estresse total', [1, 2], 's', 'Equivalent (von-Mises) Stress', 'Pa')]
        for name, mm, kind, typ, unit in jobs:
            fn = f'out/Resultado - {mat} ({name}) - corrigido.png'
            lo, hi = render(R, mm, kind, ['Static Structural', mats_names[mat], f'Type: {typ}', f'Unit: {unit}', 'Pressão: 50 000 Pa'], fn, unit)
            summary[(mat, name)] = (lo, hi); print(mat, name, lo, hi)
    pickle.dump(summary, open('summary_%s.pkl' % '_'.join(only), 'wb'))
