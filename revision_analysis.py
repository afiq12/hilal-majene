"""
revision_analysis.py - Analisis tambahan untuk revisi (v1.1.0): asal data meteorologi, selang kepercayaan bootstrap,
gradien ekstingsi per malam, kesetaraan ofset dengan panjang penjumlahan, sensitivitas langit senja, ambang awan,
himpunan malam bersama dua model langit, dan Monte Carlo ketidakpastian k_V.

Pakai:  python revision_analysis.py        (setelah run_majene.py untuk kedua model langit dan calibrate.py)
Keluaran: output/revision_numbers.txt
"""
import os, sys, io
import numpy as np, pandas as pd

import sys as _sys
if hasattr(_sys.stdout, "reconfigure"):      # konsol/pipa Windows (cp1252) tidak mengenal simbol seperti >=
    _sys.stdout.reconfigure(encoding="utf-8", errors="replace")
from scipy.stats import spearmanr
from calibrate import load, calibrate, delta_for, k_crit, v_at_k, table, K_REFS, Q0, Q_WINDOW
from atmosphere import read_met_csv

HERE = os.path.dirname(os.path.abspath(__file__))
rng = np.random.default_rng(20261226)
NB = 2000
buf = io.StringIO()
def P(*a):
    print(*a); print(*a, file=buf)
def ci(x):
    return f"[{np.percentile(x, 2.5):.2f}, {np.percentile(x, 97.5):.2f}]"

d, K, V = load(os.path.join(HERE, "output", "run_sultan07.csv")); d = calibrate(d, K, V)
d2, K2, V2 = load(os.path.join(HERE, "output", "run_schaefer98.csv")); d2 = calibrate(d2, K2, V2)
n = len(d); ev = d.phys_evaluable.astype(bool).values; mab = d.mabims_topo.astype(bool).values
Vp = d.V_phys.replace(-np.inf, np.nan).values; q = d.yallop_q.values; k = d.k_total.values
wet = (d.season == "hujan").values; dry = ~wet

P("=== 1. Asal data meteorologi per malam")
src = d.met_source.values
date = pd.to_datetime(d.date_local)
cls = np.where(src == "csv", "A: semua harian", np.where(src == "climatology", "C: semua klimatologi bulanan", "B: sebagian klimatologi"))
for c in sorted(set(cls)):
    m = cls == c
    P(f"  {c}: N = {m.sum()}, MABIMS lolos = {(m & mab).sum()}, rentang {date[m].min().date()} .. {date[m].max().date()}")
mB = cls.astype(str) == "B: sebagian klimatologi"
P("  kelas B, tahun 2000 (AOD klimatologi, awan harian):", int((mB & (date.dt.year == 2000)).sum()), "; 2026 (AOD dan awan klimatologi):", int((mB & (date.dt.year == 2026)).sum()))
P("  sumber suku aerosol:", dict(d.k_aerosol_src.value_counts()))
A = cls.astype(str) == "A: semua harian"

P("\n=== 2. Statistik dasar (semua malam; kelas A saja)")
for lab, base in (("semua 384", np.ones(n, bool)), ("kelas A saja (315)", A)):
    P(f"  [{lab}] N = {base.sum()}, dapat dievaluasi = {(base & ev).sum()}, MABIMS lolos = {(base & mab).sum()}, k_V median = {np.median(k[base]):.3f} ({k[base].min():.2f}..{k[base].max():.2f}), rerata {k[base].mean():.3f}")
    m = base & ev
    rho = spearmanr(Vp[m], q[m])[0]; rho_o = spearmanr(Vp[m], d.odeh_V.values[m])[0]
    a, b = np.polyfit(q[m], Vp[m], 1)
    P(f"     Spearman(V,q) = {rho:.3f}, Spearman(V,OdehV) = {rho_o:.3f}; V = {a:.2f} q {b:+.2f}; dV/dk per malam: median {np.nanmedian(d.phys_dVdk[m]):.2f}, rerata {np.nanmean(d.phys_dVdk[m]):.2f}")
    dd = calibrate(d[base].reset_index(drop=True), K, V[base])
    t = table(dd); P(t[t.musim == "semua"][["k_ref", "delta", "N_mabims", "pct_tak_fisis", "pct_fisis_dan_awan", "k_crit_median"]].to_string(index=False))
    t = table(dd); P(t[["k_ref", "musim", "N_mabims", "pct_fisis", "pct_tak_fisis", "pct_awan_ok", "pct_fisis_dan_awan", "k_crit_median", "fisis_tanpa_MABIMS"]].to_string(index=False))
P("  klimatologi (kelas C) saja, 0.35:"); 
P(f"     pct tak fisis kelas C: {100*np.mean(d['V_cal_k0.35'].values[(cls.astype(str)=='C: semua klimatologi bulanan') & mab] < 0):.1f}  (N={((cls.astype(str)=='C: semua klimatologi bulanan') & mab).sum()})")

P("\n=== 3. Bootstrap (2000 ulangan, malam diambil ulang; delta dihitung ulang tiap ulangan)")
idx_ev = np.where(ev)[0]
bs = {kk: [] for kk in ["rho", "rho_o", "a", "b", "s_lin", "dVdk_med", "seasdiff_k"] + [f"below_{r}" for r in K_REFS] + [f"delta_{r}" for r in K_REFS] + [f"sdiff_{r}" for r in K_REFS] + [f"both_dry_{r}" for r in K_REFS] + [f"kcrit_{r}" for r in K_REFS]}
a0, b0 = np.polyfit(q[ev], Vp[ev], 1)
vref = {r: v_at_k(K, V, r) for r in K_REFS}
clok = d.CLOUD_AMT.values <= 70
for _ in range(NB):
    ii = rng.integers(0, n, n)
    e = ii[ev[ii]]
    bs["rho"].append(spearmanr(Vp[e], q[e])[0]); bs["rho_o"].append(spearmanr(Vp[e], d.odeh_V.values[e])[0])
    a, b = np.polyfit(q[e], Vp[e], 1); bs["a"].append(a); bs["b"].append(b)
    res = Vp[e] - (a * q[e] + b); bs["s_lin"].append(np.polyfit(k[e], res, 1)[0])
    bs["dVdk_med"].append(np.nanmedian(d.phys_dVdk.values[e]))
    bs["seasdiff_k"].append(np.median(k[ii][wet[ii]]) - np.median(k[ii][dry[ii]]))
    mm = ii[mab[ii]]
    for r in K_REFS:
        v = vref[r]; loc = e[np.abs(q[e] - Q0) < Q_WINDOW]
        aa, bb = np.polyfit(q[loc], v[loc], 1); dl = -(aa * Q0 + bb); bs[f"delta_{r}"].append(dl)
        below = (Vp[mm] + dl < 0)
        bs[f"below_{r}"].append(100 * below.mean())
        bs[f"sdiff_{r}"].append(100 * ((~below)[dry[mm]].mean() - (~below)[wet[mm]].mean()))
        bs[f"both_dry_{r}"].append(100 * ((~below) & clok[mm])[dry[mm]].mean())
        kc = k_crit(K, V[mm], dl); bs[f"kcrit_{r}"].append(np.nanmedian(kc))
res0 = Vp[ev] - (a0 * q[ev] + b0); s0 = np.polyfit(k[ev], res0, 1)[0]
P(f"  Spearman(V,q) = {spearmanr(Vp[ev], q[ev])[0]:.3f} {ci(bs['rho'])};  Spearman(V,Odeh) = {spearmanr(Vp[ev], d.odeh_V.values[ev])[0]:.3f} {ci(bs['rho_o'])}")
P(f"  V = a q + b: a = {a0:.2f} {ci(bs['a'])}, b = {b0:.2f} {ci(bs['b'])}; rms sisa = {res0.std():.2f}; gradien regresi sisa terhadap k = {s0:.2f} {ci(bs['s_lin'])}")
P(f"  median dV/dk per malam = {np.nanmedian(d.phys_dVdk[ev]):.2f} {ci(bs['dVdk_med'])}; kuartil {np.nanpercentile(d.phys_dVdk[ev],25):.2f}..{np.nanpercentile(d.phys_dVdk[ev],75):.2f}; rentang {np.nanmin(d.phys_dVdk[ev]):.2f}..{np.nanmax(d.phys_dVdk[ev]):.2f}")
P(f"  beda musim median k_V (hujan - kemarau) = {np.median(k[wet]) - np.median(k[dry]):.3f} {ci(bs['seasdiff_k'])}; median hujan {np.median(k[wet]):.3f}, kemarau {np.median(k[dry]):.3f}; rerata {k[wet].mean():.3f} / {k[dry].mean():.3f}")
for r in K_REFS:
    below = d[f"V_cal_k{r}"].values[mab] < 0; vis = ~below
    P(f"  k_ref {r}: delta = {d[f'delta_k{r}'].iloc[0]:.2f} {ci(bs[f'delta_{r}'])}; di bawah ambang = {100*below.mean():.1f} % {ci(bs[f'below_{r}'])}; "
      f"beda musim fisis (kemarau - hujan) = {100*(vis[dry[mab]].mean()-vis[wet[mab]].mean()):.1f} poin {ci(bs[f'sdiff_{r}'])}; fisis&awan kemarau = {100*(vis & clok[mab])[dry[mab]].mean():.1f} {ci(bs[f'both_dry_{r}'])}; k_crit median = {np.nanmedian(d[f'k_crit_k{r}'].values[mab]):.2f} {ci(bs[f'kcrit_{r}'])}")

P("\n=== 4. Pemisahan pengaruh geometri dan ekstingsi")
kbar = k[ev].mean(); vk_bar = v_at_k(K, V, kbar)
P(f"  ekstingsi rerata malam terevaluasi = {kbar:.3f}; sd k = {k[ev].std():.3f}")
P(f"  varians V_phys: total sd = {np.nanstd(Vp[ev]):.2f} dex; geometri saja (V pada k seragam) sd = {np.nanstd(vk_bar[ev]):.2f}; suku ekstingsi (V(k malam) - V(k rerata)) sd = {np.nanstd((Vp - vk_bar)[ev]):.2f}, rentang {np.nanmin((Vp - vk_bar)[ev]):.2f}..{np.nanmax((Vp - vk_bar)[ev]):.2f}")
P(f"  R2 V~q = {np.corrcoef(q[ev], Vp[ev])[0,1]**2:.3f}; R2 V(k seragam)~q = {np.corrcoef(q[ev], vk_bar[ev])[0,1]**2:.3f}; Spearman V(k seragam) vs q = {spearmanr(vk_bar[ev], q[ev])[0]:.3f}")
Xm = d.phys_X.values
P(f"  dV/dk per malam vs -0.4 X: korelasi = {np.corrcoef(d.phys_dVdk[ev], -0.4*Xm[ev])[0,1]:.3f}; median (dV/dk + 0.4X) = {np.nanmedian(d.phys_dVdk[ev] + 0.4*Xm[ev]):.2f}; X median {np.nanmedian(Xm[ev]):.1f} ({np.nanmin(Xm[ev]):.1f}..{np.nanmax(Xm[ev]):.1f})")
alt = d.set_moon_alt_topo.values
for lo, hi in ((3, 5), (5, 8), (8, 99)):
    m = ev & mab & (alt >= lo) & (alt < hi)
    P(f"  tinggi {lo}-{hi} deg (MABIMS lolos): N = {m.sum()}, dV/dk median = {np.nanmedian(d.phys_dVdk[m]):.2f}, X median = {np.nanmedian(Xm[m]):.1f}, V_phys median = {np.nanmedian(Vp[m]):.2f}, di atas ambang tak ditala = {(Vp[m] >= 0).sum()}")

P("\n=== 5. k_crit: penyelesaian langsung vs pendekatan satu gradien (Pers. 14 lama)")
for r in K_REFS:
    kc = d[f"k_crit_k{r}"].values; lin = k + d[f"V_cal_k{r}"].values / abs(s0)
    m = mab & ev
    cens = (kc[m] <= K[0] + 1e-9).sum()
    P(f"  k_ref {r}: median langsung {np.nanmedian(kc[m]):.3f}, linear {np.nanmedian(lin[m]):.3f}; rms beda {np.sqrt(np.nanmean((kc[m]-lin[m])**2)):.3f}; linear negatif pada {(lin[m] < 0).sum()} malam; tersensor (k_crit < 0.05) {cens}; k_crit < k_V: {100*np.mean(kc[m] < k[m]):.1f} %")

P("\n=== 6. Luas target: kesetaraan ofset dengan panjang penjumlahan")
dR = d.phys_ricco_diam_arcmin.values; W = d.set_width_arcmin.values
P(f"  d_R pada saat V maks: median {np.nanmedian(dR[ev]):.1f}' ({np.nanmin(dR[ev]):.1f}..{np.nanmax(dR[ev]):.1f}); panjang efektif median {np.nanmedian(d.phys_len_eff_arcmin[ev]):.1f}'")
for c, lab in (("V_sum_disc", "cakram diameter W'"), ("V_sum_1", "W' x 1'"), ("V_sum_3", "W' x 3'")):
    x = d[c].values
    P(f"  {lab}: V - V_dasar median {np.nanmedian((x - Vp)[ev]):.2f} (sd {np.nanstd((x - Vp)[ev]):.2f}); Spearman vs dasar {spearmanr(x[ev], Vp[ev])[0]:.4f}; Spearman vs q {spearmanr(x[ev], q[ev])[0]:.3f}")
for r in K_REFS:
    dl = d[f"delta_k{r}"].iloc[0]
    # ofset cakram pada k_ref
    v = d[f"V_sum_disc_k{r}"].values; m = ev & (np.abs(q - Q0) < Q_WINDOW); aa, bb = np.polyfit(q[m], v[m], 1); dl_disc = -(aa * Q0 + bb)
    below_disc = (d.V_sum_disc.values[mab] + dl_disc < 0).mean() * 100
    P(f"  k_ref {r}: delta dasar {dl:.2f} -> panjang penjumlahan setara ~ d_R x 10^delta = {np.nanmedian(dR[ev]) * 10**dl:.2f}'; delta untuk luas cakram = {dl_disc:+.2f}; di bawah ambang (cakram, dikalibrasi ulang) = {below_disc:.1f} %")

P("\n=== 7. Langit senja: ketergantungan pada aerosol")
for c, lab in (("V_sky_scat", "faktor (1-10^-0.4kX)"), ("V_sky_g05", "B ~ k^0.5"), ("V_sky_g10", "B ~ k^1")):
    x = d[c].values; P(f"  {lab}: V - V_dasar median {np.nanmedian((x - Vp)[ev]):+.3f}, rentang {np.nanmin((x - Vp)[ev]):+.2f}..{np.nanmax((x - Vp)[ev]):+.2f}; Spearman vs dasar {spearmanr(x[ev], Vp[ev])[0]:.4f}")
P(f"  dV/dk median: dasar {np.nanmedian(d.phys_dVdk[ev]):.2f}; B ~ k^1: {np.nanmedian(d.dVdk_sky_g10[ev]):.2f}")
for var in ("V_sky_g10", "V_sky_scat"):
    out = []
    for r in K_REFS:
        v = d[f"{var}_k{r}"].values; m = ev & (np.abs(q - Q0) < Q_WINDOW); aa, bb = np.polyfit(q[m], v[m], 1); dl = -(aa * Q0 + bb)
        out.append(f"k_ref {r}: delta {dl:+.2f}, di bawah ambang {100*np.mean(d[var].values[mab] + dl < 0):.1f} %")
    P(f"  {var} dikalibrasi ulang: " + "; ".join(out))
P("  faktor (1-10^-0.4kX) pada saat V maks: min {:.3f}, median {:.3f}".format(np.nanmin(1 - 10**(-0.4*k[ev]*Xm[ev])), np.nanmedian(1 - 10**(-0.4*k[ev]*Xm[ev]))))

P("\n=== 8. Dua model langit pada himpunan malam bersama")
ev2 = d2.phys_evaluable.astype(bool).values; com = ev & ev2
P(f"  dapat dievaluasi: Sultan {ev.sum()}, Schaefer98 {ev2.sum()}, bersama {com.sum()}; MABIMS lolos: Sultan-eval {(ev & mab).sum()}, S98-eval {(ev2 & mab).sum()}, bersama {(com & mab).sum()}")
V2p = d2.V_phys.replace(-np.inf, np.nan).values
P(f"  Spearman antar model (bersama) = {spearmanr(Vp[com], V2p[com])[0]:.3f}; dV/dk median Sultan (bersama) {np.nanmedian(d.phys_dVdk[com]):.2f}, S98 {np.nanmedian(d2.phys_dVdk[com]):.2f}; X median saat V maks: Sultan {np.nanmedian(Xm[com]):.1f}, S98 {np.nanmedian(d2.phys_X.values[com]):.1f}")
a2, b2 = np.polyfit(q[ev2], V2p[ev2], 1); P(f"  S98: V = {a2:.2f} q {b2:+.2f}, Spearman {spearmanr(V2p[ev2], q[ev2])[0]:.3f} (N = {ev2.sum()}); dV/dk median {np.nanmedian(d2.phys_dVdk[ev2]):.2f}")
for r in K_REFS:
    m = mab  # penyebut: semua 215 malam lolos MABIMS (malam tak terevaluasi dihitung di bawah ambang)
    b1 = ~(d[f"V_cal_k{r}"].values >= 0); b2_ = ~(d2[f"V_cal_k{r}"].values >= 0)
    mc = mab & com
    P(f"  k_ref {r}: delta Sultan {d[f'delta_k{r}'].iloc[0]:+.2f}, S98 {d2[f'delta_k{r}'].iloc[0]:+.2f}; di bawah ambang /215: Sultan {100*b1[m].mean():.1f}, S98 {100*b2_[m].mean():.1f}; pada himpunan bersama (N={mc.sum()}): Sultan {100*b1[mc].mean():.1f}, S98 {100*b2_[mc].mean():.1f}; klasifikasi sama pada {100*np.mean(b1[mc]==b2_[mc]):.1f} %")
P(f"  nilai tak ditala pada q0, k = 0.54: Sultan {-d['delta_k0.54'].iloc[0]:+.2f}, S98 {-d2['delta_k0.54'].iloc[0]:+.2f}; pada k = 0.25: {-d['delta_k0.25'].iloc[0]:+.2f}, {-d2['delta_k0.25'].iloc[0]:+.2f}")

P("\n=== 9. Ambang awan harian (malam lolos MABIMS)")
cl = d.CLOUD_AMT.values
for thr in (50, 60, 70, 80, 90):
    o = cl <= thr
    line = f"  awan <= {thr} %: langit terbuka hujan {100*o[mab & wet].mean():.1f} %, kemarau {100*o[mab & dry].mean():.1f} %; fisis&terbuka (hujan/kemarau)"
    for r in K_REFS:
        vis = d[f"V_cal_k{r}"].values >= 0
        line += f" k{r}: {100*(vis & o)[mab & wet].mean():.1f}/{100*(vis & o)[mab & dry].mean():.1f};"
    P(line)
P(f"  awan harian pada malam lolos MABIMS: median hujan {np.median(cl[mab & wet]):.0f} %, kemarau {np.median(cl[mab & dry]):.0f} %")
P(f"  kelas A saja, 70 %: terbuka hujan {100*(cl<=70)[mab & wet & A].mean():.1f} (N={(mab & wet & A).sum()}), kemarau {100*(cl<=70)[mab & dry & A].mean():.1f} (N={(mab & dry & A).sum()})")

P("\n=== 10. Monte Carlo ketidakpastian k_V (500 ulangan; delta tetap)")
for sig, bias in ((0.05, 0.0), (0.10, 0.0), (0.0, 0.10), (0.0, -0.10)):
    res = {r: [] for r in K_REFS}
    for _ in range(500 if sig > 0 else 1):
        kp = np.clip(k + bias + rng.normal(0, sig, n) if sig > 0 else k + bias, 0.06, 1.49)
        vv = v_at_k(K, V, kp)
        for r in K_REFS:
            res[r].append(100 * np.mean(~(vv[mab] + d[f"delta_k{r}"].iloc[0] >= 0)))
    P(f"  sigma_k = {sig}, bias = {bias:+.2f}: di bawah ambang " + "; ".join(f"k_ref {r}: {np.mean(res[r]):.1f} (sd {np.std(res[r]):.1f})" for r in K_REFS))
P(f"  sigma_V padanan untuk sigma_k = 0.05 / 0.10: {0.05*abs(np.nanmedian(d.phys_dVdk[ev])):.2f} / {0.10*abs(np.nanmedian(d.phys_dVdk[ev])):.2f} dex")

P("\n=== 11. Jangkar alternatif: batas A/B Yallop (q = +0.216)")
dA = calibrate(d.drop(columns=[c for c in d.columns if c.startswith(('delta_k', 'V_cal_k', 'k_crit_k'))]), K, V, q0=0.216)
for r in K_REFS:
    P(f"  k_ref {r}: delta {dA[f'delta_k{r}'].iloc[0]:+.2f}; di bawah ambang {100*np.mean(~(dA[f'V_cal_k{r}'].values[mab] >= 0)):.1f} %")

P("\n=== 12. Klimatologi bulanan POWER (median harian per bulan) dan variabilitas")
met = read_met_csv(os.path.join(HERE, "data", "power_majene_daily.csv"))
mm = met[met.AOD_55.notna()]
g = mm.groupby(mm.index.month)
for col in ("RH2M", "AOD_55", "CLOUD_AMT"):
    med = g[col].median(); mean = g[col].mean()
    P(f"  {col}: median bulanan {med.min():.2f} (bulan {med.idxmin()}) .. {med.max():.2f} (bulan {med.idxmax()}); rerata bulanan {mean.min():.2f}..{mean.max():.2f}")
P(f"  rentang data: RH {met.RH2M.dropna().index.min().date()}..{met.RH2M.dropna().index.max().date()}; AOD {met.AOD_55.dropna().index.min().date()}..{met.AOD_55.dropna().index.max().date()}; awan {met.CLOUD_AMT.dropna().index.min().date()}..{met.CLOUD_AMT.dropna().index.max().date()}")
da = met.AOD_55.diff().dropna(); P(f"  AOD: sd beda hari-ke-hari / sqrt2 = {da.std()/np.sqrt(2):.3f} (setara k {1.086*da.std()/np.sqrt(2):.3f}); sd anomali terhadap rerata bulanan = {(met.AOD_55 - met.AOD_55.groupby(met.index.month).transform('mean')).std():.3f}")
dr = met.RH2M.diff().dropna(); P(f"  RH: sd beda hari-ke-hari / sqrt2 = {dr.std()/np.sqrt(2):.2f} %; sd anomali bulanan {(met.RH2M - met.RH2M.groupby(met.index.month).transform('mean')).std():.2f} %")
dc = met.CLOUD_AMT.diff().dropna(); P(f"  awan: sd beda hari-ke-hari / sqrt2 = {dc.std()/np.sqrt(2):.1f} %; autokorelasi lag-1 = {met.CLOUD_AMT.autocorr(1):.2f}")
km = d.groupby("month").k_total.median(); P("  k_V median per bulan:", " ".join(f"{m}:{v:.2f}" for m, v in km.items()))
P(f"  k_w median {d.k_water.median():.3f} ({d.k_water.min():.3f}..{d.k_water.max():.3f}); k_a median {d.k_aerosol.median():.3f} ({d.k_aerosol.min():.3f}..{d.k_aerosol.max():.3f})")
P(f"  kelas C: k_V rentang {k[cls.astype(str)=='C: semua klimatologi bulanan'].min():.2f}..{k[cls.astype(str)=='C: semua klimatologi bulanan'].max():.2f}; kelas A sd k = {k[A].std():.3f}, kelas C sd k = {k[cls.astype(str)=='C: semua klimatologi bulanan'].std():.3f}")

P("\n=== 13. Zona dan pita marginal (cek ulang angka naskah)")
P("  MABIMS: topo", mab.sum(), "refr", int(d.mabims_topo_refr.sum()), "geo", int(d.mabims_geo.sum()), "; tak terevaluasi", (~ev).sum(), "; Bulan terbenam dulu", int((d.lag_min <= 0).sum()), "; tak terevaluasi & MABIMS", (mab & ~ev).sum())
z = d.yallop_zone.str[0]; P("  Yallop MABIMS lolos:", dict(z[mab].value_counts().sort_index()), "| gagal:", dict(z[~mab].value_counts().sort_index()))
zo = d.odeh_zone.str[0]; P("  Odeh MABIMS lolos:", dict(zo[mab].value_counts().sort_index()), "| gagal:", dict(zo[~mab].value_counts().sort_index()))
P(f"  q maksimum di antara malam gagal MABIMS: {np.nanmax(q[~mab]):.3f}; q minimum lolos MABIMS: {np.nanmin(q[mab]):.3f}; tinggi/elongasi maksimum malam gagal: {alt[~mab].max():.2f} / {d.set_elong_geo.values[~mab].max():.2f}")
P(f"  malam gagal MABIMS dengan tinggi >= 2 dan elongasi >= 5: {((~mab) & (alt >= 2) & (d.set_elong_geo.values >= 5)).sum()}; V_cal maksimum (k_ref 0.54) malam gagal yang terevaluasi: {np.nanmax(d['V_cal_k0.54'].values[~mab & ev]):.2f}; V_phys maks {np.nanmax(Vp[~mab & ev]):.2f} (N = {(~mab & ev).sum()})")
m35 = mab & (alt < 5)
for r in K_REFS:
    P(f"  pita 3-5 deg (N = {m35.sum()}): di atas ambang terkalibrasi k_ref {r}: {(d[f'V_cal_k{r}'].values[m35] >= 0).sum()}")
with open(os.path.join(HERE, "output", "revision_numbers.txt"), "w", encoding="utf-8") as f:
    f.write(buf.getvalue())
d.to_csv(os.path.join(HERE, "output", "hilal_majene_2000_2030_calibrated.csv"), index=False)
d2.to_csv(os.path.join(HERE, "output", "run_schaefer98_calibrated.csv"), index=False)
