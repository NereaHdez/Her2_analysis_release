"""Estilo común de las figuras (ancho Springer).

- Ancho: 174 mm (doble columna) u 84 mm (columna); alto máximo ~234 mm.
- Tipografía sans (Liberation Sans = métrica de Arial; Nimbus Sans = Helvetica), 7 pt texto, 6 pt ticks,
  letras de panel 8 pt negrita minúscula. Fuentes TrueType incrustadas.
- Líneas finas (0,5-0,75 pt), sin rejilla de fondo, ejes superior y derecho fuera.
- Un color fijo por concepto (grupos, subtipos PAM50, lobulillar, número de copias). Las paletas se comprueban con
  `validar()`: banda de luminosidad, croma, separación con daltonismo (matrices de Machado) y contraste.
"""
import json
import os

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np

MM = 1 / 25.4
ANCHO2 = 174 * MM          # doble columna Springer
ANCHO1 = 84 * MM           # una columna Springer
OUT = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(os.path.dirname(OUT), "reanalisis", "resultados")

# ── color: cada concepto con su color fijo en todas las figuras (validado con validar()) ──────────────
GL = "#D9962E"             # IHC-negativo, ARNm bajo (GL−): ámbar claro
GH = "#93400F"             # IHC-negativo, ARNm alto (GH−): óxido (más ERBB2, más oscuro)
POS = "#4D4D4D"            # IHC-positivos (GL+, GH+), en neutros
POS_CLARO = "#A6A6A6"
GRUPO = {"GL-": GL, "GH-": GH, "GL+": POS_CLARO, "GH+": POS}
ETIQ = {"GL-": "GL$^{-}$", "GH-": "GH$^{-}$", "GL+": "GL$^{+}$", "GH+": "GH$^{+}$"}
IHC = ["#F3E0C2", "#E9C08A", "#D99A4E", "#B5652A", "#7A3410"]       # 0, 1+, 2+/ISH−, 2+/ISH+, 3+ (secuencial)
PAM50 = {"LumA": "#2166AC", "LumB": "#5DA5D8", "Her2": "#D6609E", "Basal": "#8B2E7A", "Normal": "#A6A6A6",
         "Unclassified": "#FFFFFF"}
LUMA = PAM50["LumA"]
ILC = "#3B8F4F"            # lobular (ILC): verde, validado junto a PAM50 y GL/GH (todas las parejas)
CN = {-1: "#9CC3E4", 0: "#E3E3E3", 1: "#E8A56A", 2: "#B2182B"}     # pérdida, neutro, ganancia, amplificación
TINTA = "#222222"
TINTA2 = "#5A5A5A"
GRIS = "#9A9A9A"
GRIS_CLARO = "#D9D9D9"


MIN_FS = 5.6                 # mínimo legible a 180 mm (las revistas de Nature piden >= 5 pt)


def _suelo_letra():
    import matplotlib.text as mtext
    if getattr(mtext.Text, "_suelo", False):
        return
    orig = mtext.Text.set_fontsize

    def set_fontsize(self, fontsize):
        try:
            if fontsize is not None and not isinstance(fontsize, str) and float(fontsize) < MIN_FS:
                fontsize = MIN_FS
        except (TypeError, ValueError):
            pass
        orig(self, fontsize)
    mtext.Text.set_fontsize = set_fontsize
    mtext.Text.set_size = set_fontsize
    mtext.Text._suelo = True


def aplicar():
    _suelo_letra()
    mpl.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Liberation Sans", "Nimbus Sans", "Arial", "Helvetica", "DejaVu Sans"],
        "font.size": 7, "axes.labelsize": 7, "axes.titlesize": 7, "xtick.labelsize": 6, "ytick.labelsize": 6,
        "legend.fontsize": 6, "legend.frameon": False, "legend.handlelength": 1.2, "legend.borderaxespad": 0.2,
        "axes.linewidth": 0.6, "axes.edgecolor": TINTA, "axes.labelcolor": TINTA, "text.color": TINTA,
        "xtick.color": TINTA, "ytick.color": TINTA, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
        "xtick.major.size": 2.5, "ytick.major.size": 2.5, "xtick.major.pad": 2, "ytick.major.pad": 2,
        "axes.spines.top": False, "axes.spines.right": False, "axes.grid": False,
        "lines.linewidth": 0.9, "lines.markersize": 3.5, "patch.linewidth": 0.5,
        "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
        "savefig.dpi": 600, "figure.dpi": 150, "savefig.bbox": "tight", "savefig.pad_inches": 0.02,
        "axes.titlepad": 3, "axes.labelpad": 2,
    })


def letra(ax, s, dx=-0.02, dy=1.02, fig=None):
    """Letra de panel (a, b, c...) en negrita, arriba a la izquierda, en coordenadas de la figura."""
    fig = fig or ax.figure
    bb = ax.get_position()
    fig.text(bb.x0 + dx, bb.y1 + (dy - 1) * bb.height + 0.004, s, fontsize=8, fontweight="bold", va="bottom", ha="right")


def titulo(ax, s):
    ax.set_title(s, loc="left", fontsize=7, fontweight="bold", color=TINTA)


def sg(x, d=2):
    """Número con signo y menos tipográfico (U+2212), no el guion del teclado."""
    t = f"{x:+.{d}f}"
    if float(t) == 0:                    # el cero, sin signo
        t = f"{0:.{d}f}"
    return t.replace("-", "−")


def guardar(fig, nombre):
    for ext in ("pdf", "png"):
        fig.savefig(f"{OUT}/{nombre}.{ext}", dpi=600 if ext == "png" else None,
                    metadata={"CreationDate": None} if ext == "pdf" else None)      # PDF reproducible (sin fecha)
    plt.close(fig)
    print("->", f"{OUT}/{nombre}.pdf")


def J(path):
    return json.load(open(path))


# ── validador de paletas ─────────────────────────────────
_MACHADO = {
    "protan": np.array([[0.152286, 1.052583, -0.204868], [0.114503, 0.786281, 0.099216], [-0.003882, -0.048116, 1.051998]]),
    "deutan": np.array([[0.367322, 0.860646, -0.227968], [0.280085, 0.672501, 0.047413], [-0.011820, 0.042940, 0.968881]]),
    "tritan": np.array([[1.255528, -0.076749, -0.178779], [-0.078411, 0.930809, 0.147602], [0.004733, 0.691367, 0.303900]]),
}


def _lin(h):
    c = np.array([int(h[i:i + 2], 16) / 255 for i in (1, 3, 5)])
    return np.where(c <= 0.04045, c / 12.92, ((c + 0.055) / 1.055) ** 2.4)


def _oklab(rgb):
    r, g, b = rgb
    l = np.cbrt(0.4122214708 * r + 0.5363325363 * g + 0.0514459929 * b)
    m = np.cbrt(0.2119034982 * r + 0.6806995451 * g + 0.1073969566 * b)
    s = np.cbrt(0.0883024619 * r + 0.2817188376 * g + 0.6299787005 * b)
    return np.array([0.2104542553 * l + 0.7936177850 * m - 0.0040720468 * s,
                     1.9779984951 * l - 2.4285922050 * m + 0.4505937099 * s,
                     0.0259040371 * l + 0.7827717662 * m - 0.8086757660 * s])


def _dE(h1, h2, kind=None):
    f = (lambda h: np.clip(_MACHADO[kind] @ _lin(h), 0, 1)) if kind else _lin
    return 100 * np.linalg.norm(_oklab(f(h1)) - _oklab(f(h2)))


def _contrast(h1, h2):
    L = lambda h: 0.2126 * _lin(h)[0] + 0.7152 * _lin(h)[1] + 0.0722 * _lin(h)[2]  # noqa: E731
    a, b = sorted([L(h1), L(h2)], reverse=True)
    return (a + 0.05) / (b + 0.05)


def validar(pal, surface="#FFFFFF", pairs="adjacent"):
    n = len(pal)
    prs = [(i, i + 1) for i in range(n - 1)] if pairs == "adjacent" else [(i, j) for i in range(n) for j in range(i + 1, n)]
    L = {h: _oklab(_lin(h))[0] for h in pal}
    C = {h: float(np.hypot(*_oklab(_lin(h))[1:])) for h in pal}
    band = [h for h in pal if not 0.43 <= L[h] <= 0.77]
    lowc = [h for h in pal if C[h] < 0.10]
    cvd = min((_dE(pal[i], pal[j], k), k, pal[i], pal[j]) for k in ("protan", "deutan") for i, j in prs)
    nor = min((_dE(pal[i], pal[j]), pal[i], pal[j]) for i, j in prs)
    low = [(h, round(_contrast(h, surface), 2)) for h in pal if _contrast(h, surface) < 3]
    ok = (not band) and (not lowc) and cvd[0] >= 6 and nor[0] >= 15
    print(f"banda L: {'PASS' if not band else 'FAIL ' + str([(h, round(L[h], 2)) for h in band])}")
    print(f"croma:   {'PASS' if not lowc else 'FAIL ' + str(lowc)}")
    print(f"CVD:     {'PASS' if cvd[0] >= 8 else 'WARN' if cvd[0] >= 6 else 'FAIL'} peor {cvd[2]}-{cvd[3]} dE {cvd[0]:.1f} ({cvd[1]})")
    print(f"normal:  {'PASS' if nor[0] >= 15 else 'FAIL'} peor {nor[1]}-{nor[2]} dE {nor[0]:.1f}")
    print(f"contraste: {'PASS' if not low else 'relieve (etiquetas visibles) ' + str(low)}")
    return ok


if __name__ == "__main__":
    print("GL-/GH- + PAM50 (sin normal):"); validar([PAM50[k] for k in ("LumA", "LumB", "Her2", "Basal")] + [GL, GH], pairs="all")
    print("número de copias:"); validar([CN[-1], CN[1], CN[2]], pairs="all")
