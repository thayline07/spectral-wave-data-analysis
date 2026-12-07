import numpy as np
from scipy.signal import find_peaks

# Testa os critérios de bimodalidade em espectros sintéticos cuja resposta é conhecida:
# um JONSWAP (unimodal) ou a soma de dois JONSWAP com períodos diferentes (bimodal).

rng = np.random.default_rng(0)
N = 2000                 # espectros de cada tipo
GL = 20                  # graus de liberdade do ruído (escolha do teste)

tp_possiveis = np.array([2.06, 2.15, 2.25, 2.35, 2.47, 2.6, 2.74, 2.86, 2.94, 3.03, 3.12,
                         3.23, 3.33, 3.45, 3.57, 3.7, 3.85, 4.0, 4.17, 4.35, 4.55, 4.76, 5.0,
                         5.26, 5.56, 5.88, 6.25, 6.67, 7.14, 7.69, 8.33, 9.09, 10.0, 10.81,
                         11.43, 12.12, 12.9, 13.79, 14.81, 16.0, 17.39, 19.05, 21.05, 23.53,
                         26.67, 30.77, 50.0])
freq = np.sort(1.0 / tp_possiveis)       # as 47 frequências do NDBC


def jonswap(f, Hs, Tp, gamma):
    fp = 1 / Tp
    sigma = np.where(f <= fp, 0.07, 0.09)
    E = f ** -5 * np.exp(-1.25 * (fp / f) ** 4) * gamma ** np.exp(-(f - fp) ** 2 / (2 * sigma ** 2 * fp ** 2))
    return E * (Hs / 4) ** 2 / np.trapezoid(E, f)


def como_boia(E):
    # ruído de estimativa espectral e arredondamento para duas casas, como nos arquivos
    return np.round(E * rng.chisquare(GL, E.size) / GL, 2)


def altura(E, frac):
    picos, _ = find_peaks(E)
    if len(picos) < 2:
        return False
    h = np.sort(E[picos])[::-1]
    return h[1] >= frac * h[0]


def novo(E, frac_altura=0.20, frac_vale=0.50, razao_min=1.3):
    picos, _ = find_peaks(E)
    if len(picos) < 2:
        return False
    p0 = picos[np.argmax(E[picos])]
    for p in picos:
        if p == p0 or E[p] < frac_altura * E[p0]:
            continue
        if max(freq[p], freq[p0]) / min(freq[p], freq[p0]) < razao_min:
            continue
        a, b = sorted((p, p0))
        if E[a:b + 1].min() <= frac_vale * E[p]:
            return True
    return False


uni, bi = [], []
for _ in range(N):
    uni.append(como_boia(jonswap(freq, rng.uniform(0.5, 4), rng.uniform(4, 15), rng.uniform(1, 5))))
    tp1 = rng.uniform(10, 16)                    # marulho
    tp2 = tp1 / rng.uniform(1.6, 2.5)            # vaga, período bem menor
    hs1, hs2 = rng.uniform(0.5, 3), rng.uniform(0.5, 3)
    bi.append(como_boia(jonswap(freq, hs1, tp1, 3.3) + jonswap(freq, hs2, tp2, 3.3)))

criterios = {"altura >= 20%": lambda E: altura(E, 0.20),
             "altura >= 40%": lambda E: altura(E, 0.40),
             "novo (20% + vale + distância)": novo}
print(f"{'critério':32s} {'unimodais chamados de bimodais':>32s} {'bimodais detectados':>21s}")
for nome, c in criterios.items():
    falso = np.mean([c(E) for E in uni])
    acerto = np.mean([c(E) for E in bi])
    print(f"{nome:32s} {100 * falso:31.1f}% {100 * acerto:20.1f}%")
