"""
run_grid.py - Jalankan pipeline untuk tiap titik grid Sulbar (data/grid/titik_grid_sulbar.csv) dengan CSV POWER
masing-masing (data/grid/power_<nama>.csv), lalu gabungkan hasil per titik dan per musim untuk peta zona.

Pakai:  python run_grid.py            # semua titik yang CSV-nya sudah ada
Keluaran: output/grid/<nama>.csv (+ _Vk.csv) dan output/grid/ringkasan_grid.csv (per titik x musim x k_ref)
"""
import os, subprocess, sys, shutil
import numpy as np, pandas as pd

import sys as _sys
if hasattr(_sys.stdout, "reconfigure"):      # konsol/pipa Windows (cp1252) tidak mengenal simbol seperti >=
    _sys.stdout.reconfigure(encoding="utf-8", errors="replace")
from calibrate import load, calibrate, K_REFS
HERE = os.path.dirname(os.path.abspath(__file__)); G = os.path.join(HERE, 'data', 'grid'); OUTG = os.path.join(HERE, 'output', 'grid'); os.makedirs(OUTG, exist_ok=True)
pts = pd.read_csv(os.path.join(G, 'titik_grid_sulbar.csv'))
rows = []
for _, p in pts.iterrows():
    met = os.path.join(G, f'power_{p.nama}.csv')
    if not os.path.exists(met):
        print(f'[lewati] {p.nama}: belum ada {met}'); continue
    out = os.path.join(OUTG, f'{p.nama}.csv')
    if not (os.path.exists(out) and os.path.exists(out.replace('.csv', '_Vk.csv'))):
        print(f'[jalan] {p.nama} ...', flush=True)
        subprocess.run([sys.executable, os.path.join(HERE, 'run_majene.py'), '--start', '2000', '--end', '2030', '--met', met,
                        '--lat', str(p.lat), '--lon', str(p.lon), '--elev', str(p.elev_m), '--tag', f'_grid_{p.nama}'], check=True, cwd=HERE, stdout=subprocess.DEVNULL)
        for suf in ('.csv', '_Vk.csv'):
            shutil.move(os.path.join(HERE, 'output', f'_grid_{p.nama}{suf}'), out.replace('.csv', suf))
        os.remove(os.path.join(HERE, 'output', f'ringkasan__grid_{p.nama}.txt'))
    d, K, V = load(out); d = calibrate(d, K, V)
    mab = d.mabims_topo.astype(bool).values; cl = (d.CLOUD_AMT.values <= 70.0)
    daily = (d.met_source == 'csv').values     # statistik awan hanya dari malam dengan data harian (bukan klimatologi)
    for kref in K_REFS:
        vis = d[f'V_cal_k{kref}'].values >= 0
        for season in ('hujan', 'kemarau'):
            sel = (d.season == season).values; n = (mab & sel).sum(); md = mab & sel & daily; nd = md.sum()
            rows.append(dict(nama=p.nama, lat=p.lat, lon=p.lon, k_ref=kref, delta=round(float(d[f'delta_k{kref}'].iloc[0]), 2), musim=season,
                             k_V_median=d.loc[sel, 'k_total'].median(), AOD_median=d.loc[sel, 'AOD_55'].median(), awan_median=d.loc[sel & daily, 'CLOUD_AMT'].median(),
                             N_mabims=int(n), n_fisis=int((mab & sel & vis).sum()), pct_fisis=100 * (mab & sel & vis).sum() / n,
                             N_mabims_harian=int(nd), n_awan_ok=int((md & cl).sum()), n_fisis_dan_awan=int((md & vis & cl).sum()),
                             pct_awan_ok=100 * (md & cl).sum() / nd, pct_fisis_dan_awan=100 * (md & vis & cl).sum() / nd))
if rows:
    out = pd.DataFrame(rows).round(2); out.to_csv(os.path.join(OUTG, 'ringkasan_grid.csv'), index=False); print(out.to_string(index=False))
else:
    print('Belum ada CSV POWER di data/grid/. Lihat data/grid/URL_UNDUHAN_POWER_SULBAR.txt')
