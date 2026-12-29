"""
cloud_hourly.py - Penyaringan awan dengan CLOUD_AMT per jam (CERES SYN1deg lewat NASA POWER, waktu surya lokal) pada jam senja.

Untuk tiap malam: awan senja = rerata CLOUD_AMT pada jam LST 17 dan 18 (jendela yang memuat sunset dan senja sesudahnya di Majene);
varian: jam 18 saja, dan rerata jam 17-19. Dibandingkan dengan rerata harian yang dipakai sebelumnya.

Pakai:  python cloud_hourly.py   (setelah calibrate.py / revision_analysis.py)
Keluaran: kolom CLOUD_TWI* ditambahkan ke output/hilal_majene_2000_2030_calibrated.csv; ringkasan di output/cloud_hourly_numbers.txt
"""
import os, io
import numpy as np, pandas as pd

import sys as _sys
if hasattr(_sys.stdout, "reconfigure"):      # konsol/pipa Windows (cp1252) tidak mengenal simbol seperti >=
    _sys.stdout.reconfigure(encoding="utf-8", errors="replace")
HERE = os.path.dirname(os.path.abspath(__file__))
buf = io.StringIO()
def P(*a):
    print(*a); print(*a, file=buf)

h = pd.read_csv(os.path.join(HERE, "data", "power_majene_hourly_cloud.csv"), skiprows=9)
h = h.replace(-999.0, np.nan)
h["date"] = pd.to_datetime(dict(year=h.YEAR, month=h.MO, day=h.DY))
piv = h.pivot(index="date", columns="HR", values="CLOUD_AMT")
P("rentang data per jam:", piv.dropna(how="all").index.min().date(), "..", piv.dropna(how="all").index.max().date(), "; hari lengkap:", int(piv.notna().all(axis=1).sum()))
dry = piv.index.month.isin([5, 6, 7, 8, 9, 10])
P("siklus harian rerata (kemarau):", " ".join(f"{hr}:{v:.0f}" for hr, v in piv[dry].mean().items()))
P("siklus harian rerata (hujan):  ", " ".join(f"{hr}:{v:.0f}" for hr, v in piv[~dry].mean().items()))

d = pd.read_csv(os.path.join(HERE, "output", "hilal_majene_2000_2030_calibrated.csv"))
dt = pd.to_datetime(d.date_local)
d["CLOUD_TWI"] = [piv.loc[t, [17, 18]].mean() if t in piv.index else np.nan for t in dt]
d["CLOUD_TWI_18"] = [piv.loc[t, 18] if t in piv.index else np.nan for t in dt]
d["CLOUD_TWI_17_19"] = [piv.loc[t, [17, 18, 19]].mean() if t in piv.index else np.nan for t in dt]
d["CLOUD_DAYMEAN_H"] = [piv.loc[t].mean() if t in piv.index else np.nan for t in dt]
P("sunset WITA min/maks:", d.sunset_wita.min(), d.sunset_wita.max())
mab = d.mabims_topo.astype(bool).values; A = (d.met_source == "csv").values & d.CLOUD_TWI.notna().values
wet = (d.season == "hujan").values
m = mab & A
P(f"malam lolos MABIMS dengan data harian dan per jam: {m.sum()} (hujan {(m & wet).sum()}, kemarau {(m & ~wet).sum()})")
P(f"cek: rerata 24 jam vs CLOUD_AMT harian POWER, korelasi {np.corrcoef(d.CLOUD_DAYMEAN_H[m], d.CLOUD_AMT[m])[0,1]:.3f}, beda rerata {np.mean(d.CLOUD_DAYMEAN_H[m] - d.CLOUD_AMT[m]):+.1f}")
tw, dy = d.CLOUD_TWI.values, d.CLOUD_AMT.values
P(f"awan senja vs harian (malam lolos MABIMS): korelasi {np.corrcoef(tw[m], dy[m])[0,1]:.2f}; median senja hujan {np.median(tw[m & wet]):.0f}, kemarau {np.median(tw[m & ~wet]):.0f}; median harian hujan {np.median(dy[m & wet]):.0f}, kemarau {np.median(dy[m & ~wet]):.0f}")
P(f"rms (senja - harian) = {np.sqrt(np.mean((tw[m] - dy[m])**2)):.1f} poin; senja lebih rendah dari harian pada {100*np.mean(tw[m] < dy[m]):.0f} % malam")
for thr in (50, 70, 90):
    a, b = dy[m] <= thr, tw[m] <= thr
    P(f"ambang {thr}: terbuka harian {100*a.mean():.1f} %, senja {100*b.mean():.1f} %; klasifikasi berbeda pada {100*np.mean(a != b):.1f} % malam (harian tertutup tetapi senja terbuka {int((~a & b).sum())}; harian terbuka tetapi senja tertutup {int((a & ~b).sum())})")
rng = np.random.default_rng(1)
for col, lab in (("CLOUD_TWI", "jam 17-18"), ("CLOUD_TWI_18", "jam 18"), ("CLOUD_TWI_17_19", "jam 17-19"), ("CLOUD_AMT", "harian")):
    c = d[col].values
    P(f"--- {lab}")
    for thr in (30, 50, 60, 70, 80, 90):
        o = c <= thr
        line = f"  <= {thr} %: terbuka hujan {100*o[m & wet].mean():.1f}, kemarau {100*o[m & ~wet].mean():.1f}; di atas ambang & terbuka (hujan/kemarau):"
        for r in (0.25, 0.35, 0.54):
            v = d[f"V_cal_k{r}"].values >= 0
            line += f" k{r}: {100*(v & o)[m & wet].mean():.1f}/{100*(v & o)[m & ~wet].mean():.1f} ({int((v & o & m & wet).sum())}/{int((v & o & m & ~wet).sum())});"
        P(line)
# selang bootstrap untuk ambang 70 %, jam 17-18
o = tw <= 70
for r in (0.25, 0.35, 0.54):
    v = d[f"V_cal_k{r}"].values >= 0; idx = np.where(m & ~wet)[0]
    bs = [100 * (v & o)[rng.choice(idx, len(idx))].mean() for _ in range(2000)]
    P(f"bootstrap kemarau k_ref {r}: {100*(v & o)[idx].mean():.1f} [{np.percentile(bs,2.5):.1f}, {np.percentile(bs,97.5):.1f}]")
idx = np.where(m & ~wet)[0]; bs = [100 * o[rng.choice(idx, len(idx))].mean() for _ in range(2000)]
idw = np.where(m & wet)[0]; bw = [100 * o[rng.choice(idw, len(idw))].mean() for _ in range(2000)]
P(f"bootstrap langit terbuka (70 %): kemarau {100*o[idx].mean():.1f} [{np.percentile(bs,2.5):.1f}, {np.percentile(bs,97.5):.1f}]; hujan {100*o[idw].mean():.1f} [{np.percentile(bw,2.5):.1f}, {np.percentile(bw,97.5):.1f}]")
d.to_csv(os.path.join(HERE, "output", "hilal_majene_2000_2030_calibrated.csv"), index=False)
open(os.path.join(HERE, "output", "cloud_hourly_numbers.txt"), "w", encoding="utf-8").write(buf.getvalue())
