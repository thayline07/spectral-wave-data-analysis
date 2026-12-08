import os
import pickle
import numpy as np
import matplotlib.pyplot as plt
from scipy.signal import find_peaks

# Fração de registros bimodais em cada caixa de (Hs, Tp).
# Um registro é bimodal se existe um pico, além do principal, com pelo menos FRAC_ALTURA da
# altura do principal, separado dele por um vale e a uma distância mínima em frequência.

BASE = os.path.expanduser("~/Desktop/ic/espectral-wave-data/spectral-wave-data-analysis-main/dados")

BOIA_INFO = {"41004": ("Edisto, Carolina do Sul", 32.502, -79.099),
             "41040": ("Atlântico Norte, a leste das Pequenas Antilhas", 14.568, -53.037),
             "46080": ("Portlock Bank, Golfo do Alasca", 57.910, -150.129)}

boias = {"41004": [2023, 2024, 2025],
         "41040": [2019, 2020, 2021],
         "46080": [2023, 2024, 2025]}

FRAC_ALTURA = 0.20
FRAC_VALE = 0.50
RAZAO_FREQ_MIN = 1.3
MIN_REG = 10
dHs = 0.25
TP_MIN, TP_MAX, HS_MIN, HS_MAX = 5.0, 15.0, 1.0, 6.0


def descricao(boia):
    nome, lat, lon = BOIA_INFO[boia]
    coord = f"{abs(lat):.2f}°N, {abs(lon):.2f}°W".replace(".", ",")
    return f"Boia {boia}, {nome} ({coord})"


def eh_bimodal(E, freq):
    picos, _ = find_peaks(E)
    if len(picos) < 2:
        return False
    p0 = picos[np.argmax(E[picos])]
    for p in picos:
        if p == p0 or E[p] < FRAC_ALTURA * E[p0]:
            continue
        if max(freq[p], freq[p0]) / min(freq[p], freq[p0]) < RAZAO_FREQ_MIN:
            continue
        a, b = sorted((p, p0))
        if E[a:b + 1].min() <= FRAC_VALE * E[p]:
            return True
    return False


def bordas_tp(freq):
    v = np.sort(1.0 / freq)
    m = (v[:-1] + v[1:]) / 2
    return np.concatenate([[v[0] - (m[0] - v[0])], m, [v[-1] + (v[-1] - m[-1])]])


resultados = {}
for boia, anos in boias.items():
    Hs_l, Tp_l, bi_l, freq_ref, usados = [], [], [], None, []
    for ano in anos:
        caminho = os.path.join(BASE, f"{boia}_{ano}", f"dados_{boia}_{ano}.pkl")
        if not os.path.exists(caminho):
            print(f"{boia} {ano}: {caminho} não encontrado, pulando")
            continue
        with open(caminho, "rb") as f:
            df = pickle.load(f)["w"]
        freq = np.array([float(c) for c in df.columns[5:]])
        if freq_ref is None:
            freq_ref = freq
        E = df.iloc[:, 5:].to_numpy(dtype=float)
        larg = np.append(np.diff(freq), np.diff(freq)[-1])
        Hs_l.append(4 * np.sqrt(np.sum(E * larg, axis=1)))
        Tp_l.append(1.0 / freq[np.argmax(E, axis=1)])
        bi_l.append(np.array([eh_bimodal(linha, freq) for linha in E]))
        usados.append(ano)
    if not Hs_l:
        continue
    Hs, Tp, bi = np.concatenate(Hs_l), np.concatenate(Tp_l), np.concatenate(bi_l)
    anos = usados
    resultados[boia] = (Hs, Tp, bi, freq_ref, anos)

    dentro = (Hs >= HS_MIN) & (Hs <= HS_MAX) & (Tp >= TP_MIN) & (Tp <= TP_MAX)
    print(f"\n=== Boia {boia} ({anos[0]}-{anos[-1]}) ===")
    print(f"  registros: {len(Hs)} | bimodais: {int(bi.sum())} ({100 * bi.mean():.1f}%)")
    print(f"  fração bimodal dentro do retângulo sintético: {100 * bi[dentro].mean():.1f}% | "
          f"fora: {100 * bi[~dentro].mean():.1f}%")

# eixos comuns às boias
HS_MAX_COMUM = max(max(r[0].max() for r in resultados.values()), HS_MAX)
TP_MAX_COMUM = max(r[1].max() for r in resultados.values())
borda_hs = np.arange(0, np.ceil(HS_MAX_COMUM / dHs) * dHs + dHs, dHs)

for boia, (Hs, Tp, bi, freq_ref, anos) in resultados.items():
    borda_tp = bordas_tp(freq_ref)
    total, _, _ = np.histogram2d(Hs, Tp, bins=[borda_hs, borda_tp])
    n_bi, _, _ = np.histogram2d(Hs[bi], Tp[bi], bins=[borda_hs, borda_tp])
    with np.errstate(invalid="ignore", divide="ignore"):
        fracao = n_bi / total
    fracao = np.ma.masked_where(total < MIN_REG, fracao)

    plt.figure(figsize=(8, 6))
    pc = plt.pcolormesh(borda_hs, borda_tp, fracao.T, cmap="magma_r", vmin=0, vmax=1)
    plt.colorbar(pc, label="Fração de registros bimodais na caixa")
    plt.gca().add_patch(plt.Rectangle((HS_MIN, TP_MIN), HS_MAX - HS_MIN, TP_MAX - TP_MIN,
                                      fill=False, edgecolor="tab:blue", linewidth=2,
                                      label="conjunto sintético (FNO)"))
    plt.xlim(0, borda_hs[-1])
    plt.ylim(2, TP_MAX_COMUM + 2)
    plt.xlabel("$H_s$ (m)")
    plt.ylabel("$T_p$ (s)")
    plt.title(f"{descricao(boia)}, {anos[0]}-{anos[-1]}\nfração de registros bimodais "
              f"(2º pico ≥ {100 * FRAC_ALTURA:.0f}% do principal, com vale e separação em frequência)",
              fontsize=9)
    plt.legend(loc="upper right", fontsize=8)
    plt.savefig(f"bimodal_hs_tp_{boia}_{anos[0]}-{anos[-1]}.png", dpi=300, bbox_inches="tight")
    plt.close()
