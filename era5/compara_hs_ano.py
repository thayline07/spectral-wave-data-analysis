import os
import pickle
import sys
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

# Hs do ERA5 (3 em 3 horas, ano inteiro) contra o Hs da boia, para as três boias.

base_era = os.path.expanduser("~/Desktop/ic/era5")
base_dados = os.path.expanduser(
    "~/Desktop/ic/espectral-wave-data/spectral-wave-data-analysis-main/dados")

boias = {"41004": 2025, "41040": 2019, "46080": 2025}
BOIA_INFO = {
    "41004": ("Edisto, Carolina do Sul", 32.502, -79.099),
    "41040": ("Atlântico Norte, a leste das Pequenas Antilhas", 14.568, -53.037),
    "46080": ("Portlock Bank, Golfo do Alasca", 57.910, -150.129),
}
fmin, fmax = 0.0345, 0.485
dtheta = np.radians(15.0)


def descricao(boia):
    nome, lat, lon = BOIA_INFO[boia]
    coord = f"{abs(lat):.2f}°N, {abs(lon):.2f}°W".replace(".", ",")
    return f"Boia {boia}, {nome} ({coord})"


def pareia(t_era, v_era, t_boia, v_boia):
    era = pd.DataFrame({"t": pd.to_datetime(t_era).astype("datetime64[ns]"), "era5": v_era})
    b = pd.DataFrame({"t": t_boia.astype("datetime64[ns]"), "boia": v_boia}).sort_values("t")
    return pd.merge_asof(era.sort_values("t"), b, on="t", direction="nearest",
                         tolerance=pd.Timedelta("20min")).dropna()


def estat(par):
    x, y = par["boia"].to_numpy(), par["era5"].to_numpy()
    return len(par), np.mean(y - x), np.sqrt(np.mean((y - x) ** 2)), np.corrcoef(x, y)[0, 1]


# python compara_hs_ano.py 41004 41040  -> só as boias indicadas
escolhidas = sys.argv[1:] or list(boias)

resumo = []
for boia, ano in boias.items():
    if boia not in escolhidas:
        continue
    npz = os.path.join(base_era, f"era5_{boia}_{ano}_01_3h.npz")
    pkl = os.path.join(base_dados, f"{boia}_{ano}", f"dados_{boia}_{ano}.pkl")
    if not (os.path.exists(npz) and os.path.exists(pkl)):
        print(f"{boia}: arquivo não encontrado ({npz if not os.path.exists(npz) else pkl}), pulando")
        continue

    e = np.load(npz)
    S, freq_e, tempos = e["S"], e["freq"], e["tempos"]
    E_f = S.sum(axis=1) * dtheta
    Hs_era5 = 4.0 * np.sqrt(np.trapezoid(E_f, x=freq_e, axis=1))

    with open(pkl, "rb") as f:
        w = pickle.load(f)["w"]
    freq_b = np.array([float(c) for c in w.columns[5:]])
    df = np.append(np.diff(freq_b), np.diff(freq_b)[-1])
    esp_b = w.iloc[:, 5:].to_numpy(dtype=float)
    Hs_boia = 4.0 * np.sqrt((esp_b * df).sum(axis=1))
    t_boia = pd.to_datetime(dict(year=w["#YY"], month=w["MM"], day=w["DD"],
                                 hour=w["hh"], minute=w["mm"]))

    par = pareia(tempos, Hs_era5, t_boia, Hs_boia)
    n, em, rmse, r = estat(par)
    x, y = par["boia"].to_numpy(), par["era5"].to_numpy()
    print(f"\n=== Boia {boia} ({ano}), ponto ERA5 {float(e['lat_no'])}, {float(e['lon_no'])}")
    print(f"N = {n} (de {len(tempos)} horários do ERA5)")
    print(f"erro médio (ERA5 - boia) = {em:+.3f} m")
    print(f"RMSE = {rmse:.3f} m")
    print(f"r = {r:.3f}")
    print(f"Hs máximo: boia {x.max():.2f} m | ERA5 {y.max():.2f} m")

    m_e = (freq_e >= fmin) & (freq_e <= fmax)
    m_b = (freq_b >= fmin) & (freq_b <= fmax)
    Hs_era5_c = 4.0 * np.sqrt(np.trapezoid(E_f[:, m_e], x=freq_e[m_e], axis=1))
    Hs_boia_c = 4.0 * np.sqrt((esp_b[:, m_b] * df[m_b]).sum(axis=1))
    nc, emc, rmsec, rc = estat(pareia(tempos, Hs_era5_c, t_boia, Hs_boia_c))
    print(f"faixa comum {fmin} a {fmax} Hz: N = {nc} | erro médio = {emc:+.3f} m | "
          f"RMSE = {rmsec:.3f} m | r = {rc:.3f}")
    resumo.append((boia, n, em, rmse, r))

    lim = 1.05 * max(x.max(), y.max())
    plt.figure(figsize=(6, 6))
    plt.scatter(x, y, s=6, alpha=0.4)
    plt.plot([0, lim], [0, lim], "k--", linewidth=1, label="$y = x$")
    plt.xlim(0, lim); plt.ylim(0, lim)
    plt.xlabel(f"$H_s$ da boia {boia} (m)")
    plt.ylabel("$H_s$ do ERA5 (m)")
    linha = f"N = {n} | erro médio = {em:+.2f} m | RMSE = {rmse:.2f} m | r = {r:.3f}".replace(".", ",")
    plt.title(f"{descricao(boia)}, {ano}\n{linha}", fontsize=9)
    plt.legend(); plt.grid(alpha=0.4)
    plt.savefig(os.path.join(base_era, f"dispersao_hs_era5_{boia}_ano.png"),
                dpi=300, bbox_inches="tight")
    plt.close()

    plt.figure(figsize=(11, 4))
    plt.plot(par["t"], par["boia"], linewidth=0.7, label=f"Boia {boia}")
    plt.plot(par["t"], par["era5"], linewidth=0.7, label="ERA5")
    plt.ylabel("$H_s$ (m)")
    plt.title(f"{descricao(boia)}, {ano}", fontsize=10)
    plt.legend(); plt.grid(alpha=0.4)
    plt.gcf().autofmt_xdate()
    plt.savefig(os.path.join(base_era, f"serie_hs_era5_{boia}_ano.png"),
                dpi=300, bbox_inches="tight")
    plt.close()

print("\nResumo (faixa completa):")
print("boia    N   erro médio (m)  RMSE (m)   r")
for b, n, em, rm, rr in resumo:
    print(f"{b}  {n:4d}  {em:+13.3f}  {rm:8.3f}  {rr:.3f}")
