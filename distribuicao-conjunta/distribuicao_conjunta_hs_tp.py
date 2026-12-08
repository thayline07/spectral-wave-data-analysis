import os
import pickle
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm

BASE = os.path.expanduser(
    "~/Desktop/ic/espectral-wave-data/spectral-wave-data-analysis-main/dados")

BOIA_INFO = {"41004": ("Edisto, Carolina do Sul", 32.502, -79.099),
             "41040": ("Atlântico Norte, a leste das Pequenas Antilhas", 14.568, -53.037),
             "46080": ("Portlock Bank, Golfo do Alasca", 57.910, -150.129)}

boias = {"41004": [2023, 2024, 2025],
         "41040": [2019, 2020, 2021],
         "46080": [2023, 2024, 2025]}

ano_era5 = {"41004": 2025, "41040": 2019, "46080": 2025}


def descricao(boia):
    nome, lat, lon = BOIA_INFO[boia]
    coord = f"{abs(lat):.2f}°N, {abs(lon):.2f}°W".replace(".", ",")
    return f"Boia {boia}, {nome} ({coord})"


# faixas do conjunto sintético do FNO 
TP_MIN, TP_MAX = 5.0, 15.0
HS_MIN, HS_MAX = 1.0, 6.0
SO_ANO_ERA5 = False   # False: período completo | True: só o ano baixado do ERA5
dHs = 0.25

def le_hs_tp(boia, anos):
    Hs_l, Tp_l = [], []
    for ano in anos:
        caminho = os.path.join(BASE, f"{boia}_{ano}", f"dados_{boia}_{ano}.pkl")
        with open(caminho, "rb") as f:
            df = pickle.load(f)["w"]
        fr = np.array([float(c) for c in df.columns[5:]])
        E = df.iloc[:, 5:].to_numpy(dtype=float)
        larg = np.append(np.diff(fr), np.diff(fr)[-1])
        Hs_l.append(4 * np.sqrt(np.sum(E * larg, axis=1)))
        Tp_l.append(1.0 / fr[np.argmax(E, axis=1)])
    return np.concatenate(Hs_l), np.concatenate(Tp_l), fr

pre = {b: le_hs_tp(b, [ano_era5[b]] if SO_ANO_ERA5 else a) for b, a in boias.items()}
HS_MAX_COMUM = max(max(h.max() for h, _, _ in pre.values()), HS_MAX)
TP_MAX_COMUM = max(t.max() for _, t, _ in pre.values())
borda_hs_comum = np.arange(0, np.ceil(HS_MAX_COMUM / dHs) * dHs + dHs, dHs)
VMAX_COMUM = 0
for h, t, fr in pre.values():
    v = np.sort(1.0 / fr)
    m = (v[:-1] + v[1:]) / 2
    bt = np.concatenate([[v[0] - (m[0] - v[0])], m, [v[-1] + (v[-1] - m[-1])]])
    VMAX_COMUM = max(VMAX_COMUM, np.histogram2d(h, t, bins=[borda_hs_comum, bt])[0].max())
print(f"escala de cor comum: de 1 a {int(VMAX_COMUM)} registros | "
      f"eixos: Hs até {borda_hs_comum[-1]} m, Tp até {TP_MAX_COMUM + 2:.1f} s")

for boia, anos in boias.items():
    if SO_ANO_ERA5:
        anos = [ano_era5[boia]]
    sufixo = f"{anos[0]}" if len(anos) == 1 else f"{anos[0]}-{anos[-1]}"

    print(f"\n=== Boia {boia} ===")

    Hs_todos, Tp_todos, freq_ref = [], [], None
    for ano in anos:
        caminho = os.path.join(BASE, f"{boia}_{ano}", f"dados_{boia}_{ano}.pkl")
        with open(caminho, "rb") as f:
            df = pickle.load(f)["w"]
        freq = np.array([float(c) for c in df.columns[5:]])
        if freq_ref is None:
            freq_ref = freq
        elif not np.array_equal(freq, freq_ref):
            print(f"  AVISO: {ano} tem frequências diferentes do primeiro ano")
        E = df.iloc[:, 5:].to_numpy(dtype=float)
        larg = np.append(np.diff(freq), np.diff(freq)[-1])
        m0 = np.sum(E * larg, axis=1)
        Hs_ano = 4 * np.sqrt(m0)
        Tp_ano = 1.0 / freq[np.argmax(E, axis=1)]
        print(f"  {ano}: {len(Hs_ano)} registros | Hs máx {np.nanmax(Hs_ano):.2f} m | "
              f"NaN em E: {int(np.isnan(E).any(axis=1).sum())}")
        Hs_todos.append(Hs_ano)
        Tp_todos.append(Tp_ano)
    Hs = np.concatenate(Hs_todos)
    Tp = np.concatenate(Tp_todos)
    print(f"  total: {len(Hs)} | Hs mediana {np.nanmedian(Hs):.2f}, máx {np.nanmax(Hs):.2f} m | "
          f"Tp mediana {np.nanmedian(Tp):.1f}, máx {np.nanmax(Tp):.1f} s")

    # caixas
    tp_possiveis = np.sort(1.0 / freq_ref)
    meios = (tp_possiveis[:-1] + tp_possiveis[1:]) / 2
    borda_tp = np.concatenate([[tp_possiveis[0] - (meios[0] - tp_possiveis[0])],
                               meios,
                               [tp_possiveis[-1] + (tp_possiveis[-1] - meios[-1])]])
    borda_hs = borda_hs_comum

    # contagem e figura
    contagem, _, _ = np.histogram2d(Hs, Tp, bins=[borda_hs, borda_tp])
    print(f"  soma das caixas: {int(contagem.sum())} | caixa mais cheia: {int(contagem.max())}")

    dentro = (Hs >= HS_MIN) & (Hs <= HS_MAX) & (Tp >= TP_MIN) & (Tp <= TP_MAX)
    print(f"  dentro do retângulo sintético: {int(dentro.sum())} de {len(Hs)} "
          f"({100 * dentro.mean():.1f}%)")
    print(f"  fora por Hs < {HS_MIN}: {100 * (Hs < HS_MIN).mean():.1f}% | "
          f"Hs > {HS_MAX}: {100 * (Hs > HS_MAX).mean():.1f}% | "
          f"Tp < {TP_MIN}: {100 * (Tp < TP_MIN).mean():.1f}% | "
          f"Tp > {TP_MAX}: {100 * (Tp > TP_MAX).mean():.1f}%")

    # esbeltez de cada registro
    g = 9.81
    Lp = g * Tp ** 2 / (2 * np.pi)
    esb = Hs / Lp
    esb_max = esb.max()
    esb_999 = np.percentile(esb, 99.9)
    print(f"  esbeltez Hs/Lp: mediana {np.median(esb):.4f} | percentil 99,9 {esb_999:.4f} | "
          f"máx {esb_max:.4f}")

    # parte do retângulo mais esbelta que os dados
    # como Hs e Tp são sorteados de forma uniforme e independente, a fração da área
    # é igual à fração das amostras de treino nessa região
    hh, tt = np.meshgrid(np.linspace(HS_MIN, HS_MAX, 1000),
                         np.linspace(TP_MIN, TP_MAX, 1000))
    esb_ret = hh / (g * tt ** 2 / (2 * np.pi))
    print(f"  área do retângulo com esbeltez acima do máximo observado: "
          f"{100 * (esb_ret > esb_max).mean():.1f}%")
    print(f"  área do retângulo com esbeltez acima do percentil 99,9: "
          f"{100 * (esb_ret > esb_999).mean():.1f}%")

    plt.figure(figsize=(8, 6))
    contagem_m = np.ma.masked_where(contagem == 0, contagem)
    pc = plt.pcolormesh(borda_hs, borda_tp, contagem_m.T, cmap="viridis", norm=LogNorm(vmin=1, vmax=VMAX_COMUM))
    plt.colorbar(pc, label="Número de registros por caixa (escala logarítmica)")

    plt.gca().add_patch(plt.Rectangle((HS_MIN, TP_MIN), HS_MAX - HS_MIN, TP_MAX - TP_MIN, fill=False, edgecolor="red", linewidth=2, label="conjunto sintético (FNO)"))

    tp_curva = np.linspace(2, 25, 300)
    Lp_curva = g * tp_curva ** 2 / (2 * np.pi)
    for s in [0.01, 0.02, 0.04]:
        plt.plot(s * Lp_curva, tp_curva, "k--", lw=1, alpha=0.6)
        tp_lab = min(np.nanmax(Tp) + 1, np.sqrt(0.95 * borda_hs[-1] * 2 * np.pi / (g * s)))
        plt.annotate(f"{s}", (s * g * tp_lab ** 2 / (2 * np.pi), tp_lab),
                     fontsize=8, ha="right", va="bottom")
    plt.plot(esb_max * Lp_curva, tp_curva, "r:", lw=1.5,
             label=f"esbeltez máxima observada ({esb_max:.3f})")
    plt.xlim(0, borda_hs[-1])
    plt.ylim(2, TP_MAX_COMUM + 2)
    plt.legend(loc="upper right", fontsize=8)
    plt.xlabel("$H_s$ (m)")
    plt.ylabel("$T_p$ (s)")
    plt.title(f"{descricao(boia)}, {sufixo}\ndistribuição conjunta de $H_s$ e $T_p$", fontsize=10)
    plt.savefig(f"hist2d_hs_tp_{boia}_{sufixo}.png", dpi=300, bbox_inches="tight")
    plt.close()
