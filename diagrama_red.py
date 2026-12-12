# -*- coding: utf-8 -*-
"""diagrama_red.py - Figura de la arquitectura de la red neuronal (Seccion 6.10.7)."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

AZUL = "#2F6DB5"; GRIS = "#F2F2F2"; BORDE = "#8C8C8C"; TXT = "#262626"; TXT2 = "#595959"
plt.rcParams["font.family"] = "DejaVu Sans"
fig, ax = plt.subplots(figsize=(8, 5))
ax.set_xlim(0, 100); ax.set_ylim(0, 62.5); ax.axis("off")


def caja(x, y, w, h, titulo, detalle="", fc=GRIS, ec=BORDE, tc=TXT, dc=TXT2):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0,rounding_size=1.2", fc=fc, ec=ec, lw=0.9))
    if detalle:
        ax.text(x + w / 2, y + h - 2.6, titulo, ha="center", va="center", fontsize=7.6, color=tc, fontweight="bold")
        ax.text(x + w / 2, y + (h - 4.2) / 2, detalle, ha="center", va="center", fontsize=6.3, color=dc, linespacing=1.3)
    else:
        ax.text(x + w / 2, y + h / 2, titulo, ha="center", va="center", fontsize=7.6, color=tc, fontweight="bold",
                linespacing=1.2)


def flecha(p0, p1, rad=0.0, etiqueta=None, pos=None):
    ax.add_patch(FancyArrowPatch(p0, p1, arrowstyle="-|>", mutation_scale=8, color=BORDE, lw=0.9,
                                 connectionstyle=f"arc3,rad={rad}", shrinkA=0, shrinkB=0))
    if etiqueta:
        x, y = pos if pos else ((p0[0] + p1[0]) / 2, (p0[1] + p1[1]) / 2 - 2.2)
        ax.text(x, y, etiqueta, ha="center", va="center", fontsize=5.8, color=TXT2)


# fila 1: rama convolucional
y1, h1 = 42, 13
ax.text(0, 58.5, "Rama convolucional: forma del latido", fontsize=8.5, fontweight="bold", color=TXT)
caja(0, y1, 16, h1, "Latido mediano", "12 derivaciones\n90 muestras\n(cada 10 ms)", fc="white")
caja(21, y1, 16, h1, "Convolución 1", "32 filtros de 7\nmuestras (70 ms)\nBN · ReLU · máx.")
caja(42, y1, 16, h1, "Convolución 2", "64 filtros de 5\n(unos 100 ms)\nBN · ReLU · máx.")
caja(63, y1, 16, h1, "Convolución 3", "64 filtros de 3\n(unos 120 ms)\nBN · ReLU")
caja(84, y1, 16, h1, "Promedio", "global: un valor\npor filtro\n(64 valores)")
m1 = y1 + h1 / 2
flecha((16, m1), (21, m1), etiqueta="12 × 90")
flecha((37, m1), (42, m1), etiqueta="32 × 45")
flecha((58, m1), (63, m1), etiqueta="64 × 22")
flecha((79, m1), (84, m1), etiqueta="64 × 22")

# fila 2: rama densa y union
y2, h2 = 18, 13
ax.text(0, 34.5, "Rama densa: mediciones", fontsize=8.5, fontweight="bold", color=TXT)
caja(0, y2, 37, h2, "Variables numéricas", "onda P · resto del ECG · cocientes ·\nresumen de la forma · indicadores de faltante",
     fc="white")
caja(42, y2, 16, h2, "Capa densa", "64 neuronas\nReLU · dropout 0,3")
caja(63, y2, 16, h2, "Concatenación", "64 + 64 =\n128 valores")
caja(84, y2, 16, h2, "Capa densa", "32 neuronas\nReLU · dropout 0,3")
m2 = y2 + h2 / 2
flecha((37, m2), (42, m2))
flecha((58, m2), (63, m2), etiqueta="64")
flecha((79, m2), (84, m2), etiqueta="128")
flecha((90, y1), (71, y2 + h2), rad=0.0, etiqueta="64", pos=(83.5, 37.6))

# salida
caja(84, 0, 16, 10, "Salida", "riesgo de FA", fc=AZUL, ec=AZUL, tc="white", dc="white")
flecha((92, y2), (92, 10))

ax.text(0, 4.5, "BN: normalización por lotes · ReLU: activación que anula los valores negativos ·\n"
                "máx.: reducción por máximo (divide la longitud por 2) · debajo de cada flecha, tamaño de los datos",
        fontsize=5.8, color=TXT2, va="center", linespacing=1.4)

fig.savefig("fig_cl_09_arquitectura_red.png", dpi=300, bbox_inches="tight")
print("Guardado: fig_cl_09_arquitectura_red.png")