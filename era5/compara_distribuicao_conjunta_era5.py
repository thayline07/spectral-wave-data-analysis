import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
import os
import pickle
import numpy as np
import pandas as pd


NO_ERA5 = {"41004": (32.5, -79.0), "41040": (14.5, -53.0), "46080": (58.0, -150.0)}
# boias e anos do ERA5 (as que ainda não têm o .npz são puladas)
BOIA_INFO = {"41004": ("Edisto, Carolina do Sul", 32.502, -79.099),
             "41040": ("Atlântico Norte, a leste das Pequenas Antilhas", 14.568, -53.037),
             "46080": ("Portlock Bank, Golfo do Alasca", 57.910, -150.129)}

ano_era5 = {"41004": 2025, "41040": 2019, "46080": 2025}


def descricao(boia):
    nome, lat, lon = BOIA_INFO[boia]
    coord = f"{abs(lat):.2f}°N, {abs(lon):.2f}°W".replace(".", ",")
    return f"Boia {boia}, {nome} ({coord})"

TP_MIN, TP_MAX, HS_MIN, HS_MAX = 5.0, 15.0, 1.0, 6.0
g, dHs = 9.81, 0.25


def bordas_tp(freq):
    v = np.sort(1.0 / freq)
    m = (v[:-1] + v[1:]) / 2
    return np.concatenate([[v[0] - (m[0] - v[0])], m, [v[-1] + (v[-1] - m[-1])]])


def carrega_pares(boia, ano):
    arquivo_npz = os.path.expanduser(f"~/Desktop/ic/era5/era5_{boia}_{ano}_01_3h.npz") 
    pkl = os.path.expanduser(
        f"~/Desktop/ic/espectral-wave-data/spectral-wave-data-analysis-main/"
        f"dados/{boia}_{ano}/dados_{boia}_{ano}.pkl")
    if not os.path.exists(arquivo_npz):
        print(f"{boia}: {arquivo_npz} não encontrado, pulando")
        return None


    e = np.load(arquivo_npz)
    S, freq_e = e["S"], e["freq"]
    t_e = pd.to_datetime(e["tempos"])
    E_e = S.sum(axis=1) * (np.pi / 12)                 # energia por frequência
    Hs_e = 4 * np.sqrt(np.trapezoid(E_e, x=freq_e, axis=1))
    Tp_e = 1.0 / freq_e[np.argmax(E_e, axis=1)]
    print(f"\n=== Boia {boia} ({ano}) ===")
    print(f"ERA5: {len(Hs_e)} instantes, de {t_e[0]:%d/%m/%Y %H:%M} a {t_e[-1]:%d/%m/%Y %H:%M}")

    
    with open(pkl, "rb") as f:
        df = pickle.load(f)["w"]
    freq_b = np.array([float(c) for c in df.columns[5:]])
    E_b = df.iloc[:, 5:].to_numpy(dtype=float)
    larg = np.append(np.diff(freq_b), np.diff(freq_b)[-1])
    Hs_b = 4 * np.sqrt(np.sum(E_b * larg, axis=1))
    Tp_b = 1.0 / freq_b[np.argmax(E_b, axis=1)]
    t_b = pd.to_datetime(dict(year=df["#YY"], month=df["MM"], day=df["DD"],
                              hour=df["hh"], minute=df["mm"]))
    print(f"Boia: {len(Hs_b)} registros")

   
    d_e = pd.DataFrame({"t": t_e.astype("datetime64[ns]"), "Hs_e": Hs_e, "Tp_e": Tp_e})
    d_b = pd.DataFrame({"t": t_b.astype("datetime64[ns]").values,
                        "Hs_b": Hs_b, "Tp_b": Tp_b}).sort_values("t")
    par = pd.merge_asof(d_e.sort_values("t"), d_b, on="t",
                        direction="nearest", tolerance=pd.Timedelta("20min")).dropna()
    print(f"pares: {len(par)} de {len(d_e)} instantes do ERA5")
    return par, freq_e


pares = {b: r for b, a in ano_era5.items() if (r := carrega_pares(b, a)) is not None}

# caixas, eixos e escala de cor comuns
hs_max = max(max(p["Hs_e"].max(), p["Hs_b"].max()) for p, _ in pares.values())
tp_max = max(max(p["Tp_e"].max(), p["Tp_b"].max()) for p, _ in pares.values())
borda_hs = np.arange(0, np.ceil(max(hs_max, HS_MAX) / dHs) * dHs + dHs, dHs)

contagens = {}
for boia, (par, freq_e) in pares.items():
    bt = bordas_tp(freq_e)
    for nome, (h, t) in {"boia": (par["Hs_b"], par["Tp_b"]),
                         "era5": (par["Hs_e"], par["Tp_e"])}.items():
        contagens[(boia, nome)] = (np.histogram2d(h, t, bins=[borda_hs, bt])[0], bt, h.values, t.values)
vmax = max(c.max() for c, _, _, _ in contagens.values())   # mesma escala em todas as figuras
print(f"\nescala de cor comum: de 1 a {int(vmax)} registros | "
      f"eixos: Hs até {borda_hs[-1]} m, Tp até {tp_max + 2:.1f} s")


for (boia, nome), (c, borda_tp, Hs_, Tp_) in contagens.items():
    ano = ano_era5[boia]
    esb = Hs_ / (g * Tp_ ** 2 / (2 * np.pi))
    dentro = (Hs_ >= HS_MIN) & (Hs_ <= HS_MAX) & (Tp_ >= TP_MIN) & (Tp_ <= TP_MAX)
    print(f"{boia} {nome}: dentro do retângulo {100 * dentro.mean():.1f}% | "
          f"Hs < 1 m {100 * (Hs_ < HS_MIN).mean():.1f}% | Tp < 5 s {100 * (Tp_ < TP_MIN).mean():.1f}% | "
          f"esbeltez mediana {np.median(esb):.4f}, máx {esb.max():.4f}")

    plt.figure(figsize=(8, 6))
    pc = plt.pcolormesh(borda_hs, borda_tp, np.ma.masked_where(c == 0, c).T,
                        cmap="viridis", norm=LogNorm(vmin=1, vmax=vmax))
    plt.colorbar(pc, label="Número de registros por caixa (escala logarítmica)")
    plt.gca().add_patch(plt.Rectangle((HS_MIN, TP_MIN), HS_MAX - HS_MIN, TP_MAX - TP_MIN,
                                      fill=False, edgecolor="red", linewidth=2,
                                      label="conjunto sintético (FNO)"))
    tpc = np.linspace(2, tp_max + 2, 300)
    Lpc = g * tpc ** 2 / (2 * np.pi)
    for s in [0.01, 0.02, 0.04]:
        plt.plot(s * Lpc, tpc, "k--", lw=1, alpha=0.6)
    plt.plot(esb.max() * Lpc, tpc, "r:", lw=1.5, label=f"esbeltez máxima ({esb.max():.3f})")
    plt.xlim(0, borda_hs[-1]); plt.ylim(2, tp_max + 2)
    plt.xlabel("$H_s$ (m)"); plt.ylabel("$T_p$ (s)")
    if nome == "boia":
        cab = descricao(boia)
    else:
        la, lo = NO_ERA5[boia]
        no = f"{abs(la):.1f}°N, {abs(lo):.1f}°W".replace(".", ",")
        cab = f"ERA5 no ponto de grade {no}, próximo à b{descricao(boia)[1:]}"
    plt.title(f"{cab}\n{ano}, instantes pareados: $H_s$ e $T_p$", fontsize=10)
    plt.legend(loc="upper right", fontsize=8)
    plt.savefig(f"hist2d_pareado_{nome}_{boia}_{ano}.png", dpi=300, bbox_inches="tight")
    plt.close()
