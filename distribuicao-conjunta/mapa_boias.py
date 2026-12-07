import matplotlib.pyplot as plt
import cartopy.crs as ccrs
import cartopy.feature as cfeature

boias = {
    "41004": ("Edisto, Carolina do Sul", 32.502, -79.099),
    "41040": ("Leste das Pequenas Antilhas", 14.568, -53.037),
    "46080": ("Portlock Bank, Golfo do Alasca", 57.910, -150.129),
}

proj = ccrs.Robinson(central_longitude=-100)
fig = plt.figure(figsize=(11, 6))
ax = plt.axes(projection=proj)
ax.set_global()
ax.add_feature(cfeature.OCEAN, facecolor="#eef2f5")
ax.add_feature(cfeature.LAND, facecolor="#e6e0d6", edgecolor="#b5ab9c", linewidth=0.5)
gl = ax.gridlines(draw_labels=True, linestyle=":", color="gray", linewidth=0.5,
                  xlocs=range(-180, 181, 60), ylocs=range(-60, 61, 30))
gl.top_labels = gl.right_labels = False

desloc = {"41004": (3, 2, "left"), "41040": (-3, -7, "right"), "46080": (3, 2, "left")}
for num, (nome, lat, lon) in boias.items():
    ax.plot(lon, lat, "o", color="#2c6e8f", markersize=7, transform=ccrs.PlateCarree())
    dx, dy, ha = desloc[num]
    coord = f"{abs(lat):.2f}°N, {abs(lon):.2f}°W".replace(".", ",")
    ax.text(lon + dx, lat + dy, f"{nome}\n{num} ({coord})", fontsize=8, ha=ha,
            transform=ccrs.PlateCarree())

plt.savefig("mapa_boias.png", dpi=300, bbox_inches="tight")
plt.savefig("mapa_boias.pdf", bbox_inches="tight")
plt.close()
