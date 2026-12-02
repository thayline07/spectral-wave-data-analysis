import datetime as dt
import os
import sys
import time

# Uso:
#   python era5-baixar-ano.py --lista
#   python era5-baixar-ano.py
#   python era5-baixar-ano.py --parte 1/2   (e --parte 2/2 em outro terminal)

boias = {
    "41004": (32.5, -79.0, 2025),
    "41040": (14.5, -53.0, 2019),
    "46080": (58.0, -150.0, 2025),
}

horas = "/".join(f"{h:02d}:00:00" for h in range(0, 24, 3))
espera_fila = 600
tentativas_rede = 5
fatais = ("cost limits", "403", "400", "invalid", "not valid", "forbidden", "disabled")


def blocos_do_ano(ano, max_dias=10):
    d, ultimo, saida = dt.date(ano, 1, 1), dt.date(ano, 12, 31), []
    while d <= ultimo:
        f = min(d + dt.timedelta(days=max_dias - 1), ultimo)
        saida.append((d, f))
        d = f + dt.timedelta(days=1)
    return saida


def agora():
    return dt.datetime.now().strftime("%d/%m %H:%M:%S")


def pedir(c, boia, ano, ini, fim, pasta):
    lat, lon, _ = boias[boia]
    arquivo = os.path.join(pasta, f"era5_{boia}_{ano}_d{ini:%m%d}-{fim:%m%d}_3h.grib")
    if os.path.exists(arquivo):
        return "existe"
    pedido = {
        "class": "ea",
        "stream": "wave",
        "type": "an",
        "levtype": "sfc",
        "expver": "1",
        "param": "251.140",
        "direction": "1/to/24",
        "frequency": "1/to/30",
        "date": f"{ini:%Y-%m-%d}/to/{fim:%Y-%m-%d}",
        "time": horas,
        "grid": "0.5/0.5",
        "area": f"{lat}/{lon}/{lat}/{lon}",
        "format": "grib",
    }
    tmp = arquivo + ".tmp"
    falhas = 0
    while True:
        try:
            c.retrieve("reanalysis-era5-complete", pedido, tmp)
            os.rename(tmp, arquivo)
            return "baixado"
        except Exception as erro:
            msg = str(erro)
            if "queued requests" in msg:
                print(f"[{agora()}] fila cheia, esperando {espera_fila // 60} min", flush=True)
                time.sleep(espera_fila)
            elif any(f in msg.lower() for f in fatais):
                print(f"[{agora()}] erro no pedido: {msg}", flush=True)
                raise
            else:
                falhas += 1
                print(f"[{agora()}] erro ({falhas}/{tentativas_rede}): {msg}", flush=True)
                if falhas >= tentativas_rede:
                    return "falhou"
                time.sleep(espera_fila)


lista = [(b, boias[b][2], ini, fim) for b in boias for ini, fim in blocos_do_ano(boias[b][2])]
if "--parte" in sys.argv:
    k, n = (int(x) for x in sys.argv[sys.argv.index("--parte") + 1].split("/"))
    lista = lista[k - 1::n]

if "--lista" in sys.argv:
    for n, (b, ano, ini, fim) in enumerate(lista, 1):
        print(f"{n:3d}  {b}  {ini:%d/%m/%Y} a {fim:%d/%m/%Y}  ({(fim - ini).days + 1} dias)")
    print(f"\ntotal: {len(lista)} pedidos")
    sys.exit()

import cdsapi

c = cdsapi.Client()
falharam = []
for n, (b, ano, ini, fim) in enumerate(lista, 1):
    pasta = f"era5-{b}-{ano}-3em3h"
    os.makedirs(pasta, exist_ok=True)
    t0 = time.time()
    print(f"[{agora()}] {n}/{len(lista)}  {b}  {ini:%d/%m} a {fim:%d/%m/%Y}", flush=True)
    r = pedir(c, b, ano, ini, fim, pasta)
    print(f"[{agora()}]   {r} ({(time.time() - t0) / 60:.0f} min)", flush=True)
    if r == "falhou":
        falharam.append((b, ini, fim))

print(f"\n[{agora()}] fim. Blocos que falharam: {len(falharam)}", flush=True)
for b, ini, fim in falharam:
    print("  ", b, ini, fim, flush=True)