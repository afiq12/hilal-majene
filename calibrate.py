"""
calibrate.py - Kalibrasi titik nol indeks visibilitas fisis dan ekstingsi kritis per malam (v1.1.0).

Titik nol model fisis tidak dapat dipisahkan dari empat besaran yang tidak diketahui secara mandiri: luas penjumlahan
spasial sabit, faktor lapangan F, faktor kecerahan permukaan s, dan tingkat mutlak langit senja. Keempatnya masuk
sebagai SATU ofset aditif delta. Ofset itu ditetapkan secara empiris:

    model dijalankan untuk SEMUA malam dengan ekstingsi seragam k_ref (kurva V_max(k) per malam dari run_majene.py),
    lalu delta(k_ref) dipilih sehingga V_max(k_ref) + delta = 0 pada batas zona B/C Yallop (q0 = -0,014),
    dibaca dari regresi linear lokal V_max(k_ref) terhadap q pada |q - q0| < 0,25.

k_ref (ekstingsi acuan basis data Yallop) tidak diketahui, jadi dilaporkan sebagai pita (0,25; 0,35; 0,54).
Ekstingsi kritis k_crit tiap malam adalah akar V_max(k) + delta = 0, diselesaikan langsung pada kurva malam itu
(bukan dengan satu gradien regresi untuk semua malam).

Pakai:  python calibrate.py output/hilal_majene_2000_2030.csv
"""
import sys
import numpy as np
import pandas as pd

import sys as _sys
if hasattr(_sys.stdout, "reconfigure"):      # konsol/pipa Windows (cp1252) tidak mengenal simbol seperti >=
    _sys.stdout.reconfigure(encoding="utf-8", errors="replace")

Q0 = -0.014          # batas zona B/C Yallop (1997, Tabel 5): batas bawah "terlihat dalam kondisi sempurna"
Q_WINDOW = 0.25
K_REFS = (0.25, 0.35, 0.54)


def load(path):
    d = pd.read_csv(path)
    vk = pd.read_csv(path.replace(".csv", "_Vk.csv"))
    cols = [c for c in vk.columns if c.startswith("Vk_")]
    K = np.array([float(c[3:]) for c in cols])
    V = vk[cols].values.astype(float)
    keep = (d.evening == 1).values
    return d[keep].reset_index(drop=True), K, V[keep]


def v_at_k(K, V, k):
    """V_max tiap malam pada ekstingsi k (skalar atau larik per malam), interpolasi linear pada kisi."""
    k = np.broadcast_to(np.asarray(k, float), (V.shape[0],))
    out = np.full(V.shape[0], np.nan)
    for i in range(V.shape[0]):
        if np.isfinite(V[i]).all():
            out[i] = np.interp(k[i], K, V[i])
    return out


def delta_for(d, K, V, kref, q0=Q0, idx=None):
    """Ofset delta(k_ref): -(V_max(k_ref) pada q0), regresi linear lokal. idx = subset baris (bootstrap)."""
    v = v_at_k(K, V, kref); q = d.yallop_q.values
    m = np.isfinite(v) & (np.abs(q - q0) < Q_WINDOW)
    if idx is not None:
        sel = idx[m[idx]]
    else:
        sel = np.where(m)[0]
    a, b = np.polyfit(q[sel], v[sel], 1)
    return -(a * q0 + b)


def k_crit(K, V, delta):
    """Akar V_max(k) + delta = 0 per malam. NaN bila malam tak dapat dievaluasi; K[0] / K[-1] sebagai batas sensor."""
    out = np.full(V.shape[0], np.nan)
    for i in range(V.shape[0]):
        y = V[i] + delta
        if not np.isfinite(y).all():
            continue
        if y[0] < 0:
            out[i] = K[0]            # tidak terlihat bahkan pada k = 0,05 (disensor kiri)
        elif y[-1] > 0:
            out[i] = K[-1]           # terlihat bahkan pada k = 1,5 (disensor kanan)
        else:
            out[i] = np.interp(0.0, y[::-1], K[::-1])   # y menurun monoton terhadap k
    return out


def calibrate(d, K, V, krefs=K_REFS, q0=Q0):
    d = d.copy()
    ok = d.phys_evaluable.astype(bool).values
    for kref in krefs:
        delta = delta_for(d, K, V, kref, q0)
        d[f"delta_k{kref}"] = delta
        d[f"V_cal_k{kref}"] = np.where(ok, d.V_phys.replace(-np.inf, np.nan) + delta, np.nan)
        d[f"k_crit_k{kref}"] = k_crit(K, V, delta)
    return d


def table(d, krefs=K_REFS, cloud_max=70.0, mask=None):
    rows = []
    mab = d.mabims_topo.astype(bool).values
    base = np.ones(len(d), bool) if mask is None else mask
    cl_ok = (d.CLOUD_AMT.values <= cloud_max)
    for kref in krefs:
        vis = (d[f"V_cal_k{kref}"].values >= 0)
        for season in ("semua", "hujan", "kemarau"):
            sel = base & (np.ones(len(d), bool) if season == "semua" else (d.season == season).values)
            n = int((mab & sel).sum())
            rows.append(dict(k_ref=kref, delta=round(float(d[f"delta_k{kref}"].iloc[0]), 2), musim=season, N_mabims=n,
                             pct_fisis=round(100 * (mab & sel & vis).sum() / max(n, 1), 1),
                             pct_tak_fisis=round(100 * (mab & sel & ~vis).sum() / max(n, 1), 1),
                             pct_awan_ok=round(100 * (mab & sel & cl_ok).sum() / max(n, 1), 1),
                             pct_fisis_dan_awan=round(100 * (mab & sel & vis & cl_ok).sum() / max(n, 1), 1),
                             fisis_tanpa_MABIMS=int((~mab & sel & vis).sum()),
                             k_crit_median=round(float(np.nanmedian(d.loc[mab & sel, f"k_crit_k{kref}"])), 2)))
    return pd.DataFrame(rows)


if __name__ == "__main__":
    path = sys.argv[1] if len(sys.argv) > 1 else "output/hilal_majene_2000_2030.csv"
    d, K, V = load(path)
    d = calibrate(d, K, V)
    print(table(d).to_string(index=False))
    out = path.replace(".csv", "_calibrated.csv")
    d.to_csv(out, index=False)
    print("Tersimpan:", out)
