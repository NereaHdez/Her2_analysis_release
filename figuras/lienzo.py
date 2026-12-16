"""Lienzo en milímetros y piezas de dibujo de las figuras: tarjetas gris cálido sin borde, radio 1 mm, franja de
color fina recortada a la tarjeta, pastillas planas con tinte y letras de panel fuera."""
import re

import matplotlib.pyplot as plt
from matplotlib.patches import Arc, Circle, Ellipse, FancyArrowPatch, FancyBboxPatch, Rectangle

import estilo as E

TARJETA = "#f2f2ef"
REJILLA = "#E3E3E3"   # líneas guía de los ejes (figuras v6)
SOBRIO = False   # True (figuras v6): sin tarjeta, franja ni pastillas; título corto en negro y nada más


def tinte(h, f=0.80):
    """Mezcla un color con blanco (f = proporción de blanco)."""
    r, g, b = (int(h[i:i + 2], 16) for i in (1, 3, 5))
    return "#{:02x}{:02x}{:02x}".format(*(round(c + (255 - c) * f) for c in (r, g, b)))


class Lienzo:
    def __init__(self, wmm, hmm):
        self.W, self.H = wmm, hmm
        self.fig = plt.figure(figsize=(wmm * E.MM, hmm * E.MM), facecolor="white")
        self.A = self.fig.add_axes([0, 0, 1, 1])
        self.A.set_xlim(0, wmm)
        self.A.set_ylim(0, hmm)
        self.A.axis("off")

    def ax(self, x, y, w, h):
        return self.fig.add_axes([x / self.W, y / self.H, w / self.W, h / self.H])

    def letra(self, x, y, s):
        self._letras = getattr(self, "_letras", []) + [(x, y)]
        self.A.text(x, y, s, fontsize=8, weight="bold", color=E.TINTA, va="top", ha="left")

    def t(self, x, y, s, **kw):
        kw.setdefault("fontsize", 6.3)
        kw.setdefault("color", E.TINTA)
        kw.setdefault("va", "top")
        return self.A.text(x, y, s, **kw)

    def tarjeta(self, x, y, w, h, titulo, color, frase=None):
        if SOBRIO:          # solo el título del panel, en negro; la explicación va en el pie
            cand = [(lx, ly) for lx, ly in getattr(self, "_letras", []) if abs(lx - x) < 8 and 0 < ly - (y + h) < 8]
            if cand:            # en la línea de la letra, justo a su derecha
                lx, ly = min(cand, key=lambda c: abs(c[0] - x))
                self.t(lx + 4.2, ly - 0.45, titulo, fontsize=6.5, weight="bold")
            else:
                self.t(x + 1.8, y + h - 2.4, titulo, fontsize=6.5, weight="bold")
            return
        bx = FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0,rounding_size=1.0", fc=TARJETA, ec="none", zorder=0)
        self.A.add_patch(bx)
        st = Rectangle((x, y + h - 0.9), w, 0.9, fc=color, ec="none", zorder=1)
        self.A.add_patch(st)
        st.set_clip_path(bx)
        self.t(x + 1.8, y + h - 2.4, titulo, fontsize=6.8, weight="bold", color=color)
        if frase:
            self.t(x + 1.8, y + h - 6.6, frase, fontsize=6.0, linespacing=1.25)

    def pastilla(self, xr, y, s, color, fs=5.8):
        """Pastilla plana que acaba en xr (derecha), centrada en y. Con SOBRIO, texto llano en el color."""
        if SOBRIO:
            self.A.text(xr, y, s, fontsize=fs, color=color, ha="right", va="center", zorder=3)
            return xr - 0.98 * len(s) * fs / 5.8
        w = 2.2 + 0.98 * len(re.sub(r"\$\^\{(.)\}\$", r"\1", s)) * fs / 5.8 + (1.6 if "$" in s else 0)
        self.A.add_patch(FancyBboxPatch((xr - w, y - 1.8), w, 3.6, boxstyle="round,pad=0,rounding_size=0.7",
                                        fc=tinte(color, 0.78), ec="none", zorder=2))
        self.A.text(xr - w / 2, y, s, fontsize=fs, color=color, ha="center", va="center", zorder=3)
        return xr - w

    def rejilla(self, ax, eje="y"):
        """Rejilla muy clara detrás de los datos, en las marcas principales del eje (figuras v6)."""
        ax.grid(axis=eje, color=REJILLA, lw=0.35, zorder=0)
        ax.set_axisbelow(True)

    def flecha(self, p0, p1, col=E.GRIS, lw=0.7):
        self.A.add_patch(FancyArrowPatch(p0, p1, arrowstyle="-|>,head_length=2.2,head_width=1.3", color=col, lw=lw,
                                         shrinkA=0, shrinkB=0, mutation_scale=1.6))

    def guardar(self, nombre):
        for ext in ("pdf", "png"):
            self.fig.savefig(f"{E.OUT}/{nombre}.{ext}", dpi=600 if ext == "png" else None,
                             metadata={"CreationDate": None} if ext == "pdf" else None)
        plt.close(self.fig)
        print("->", f"{E.OUT}/{nombre}.png")


# ── células teñidas para la IHC de HER2 ───────────────────────────────────────────────────────────────────
HEMATOX = "#5B5A8C"          # núcleos (hematoxilina)
CITO = "#F4EFEA"             # citoplasma, casi blanco
DAB = {0: None, 1: "#C9A47E", 2: "#9A5A2C", 3: "#5A2A10"}
SENAL = "#C0392B"            # señales de ERBB2 en la ISH


def celulas(L, cx, cy, nivel, ish=None, s=1.0):
    """Tres células: membrana según el nivel de IHC (0, 1+ incompleta y débil, 2+ completa moderada, 3+ completa fuerte);
    ish = número de señales de ERBB2 por núcleo (None = sin dibujar)."""
    A = L.A
    w, h = 4.4 * s, 5.4 * s
    for k in (-1, 0, 1):
        x = cx + k * (w + 0.5 * s)
        A.add_patch(Ellipse((x, cy), w, h, fc=CITO, ec="#C8C2BC", lw=0.35, zorder=3))
        if nivel == 1:     # débil e incompleta: arcos sueltos
            for a0 in (20, 150, 260):
                A.add_patch(Arc((x, cy), w, h, theta1=a0, theta2=a0 + 70, color=DAB[1], lw=1.0, zorder=4))
        elif nivel >= 2:
            A.add_patch(Ellipse((x, cy), w, h, fc="none", ec=DAB[nivel], lw=1.0 if nivel == 2 else 1.9, zorder=4))
        A.add_patch(Ellipse((x, cy - 0.2 * s), 2.0 * s, 2.3 * s, fc=HEMATOX, ec="none", alpha=0.85, zorder=5))
        if ish:
            pos = [(-0.45, 0.35), (0.4, -0.3), (0.35, 0.5), (-0.4, -0.45), (0.0, 0.05), (-0.05, -0.75), (0.6, 0.1), (-0.6, 0.0)]
            for dx, dy in pos[:ish]:
                A.add_patch(Circle((x + dx * s, cy - 0.2 * s + dy * s), 0.22 * s, fc=SENAL, ec="none", zorder=6))
