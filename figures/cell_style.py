"""cell_style.py - the ONE style contract for the JTM figures (Python port of CREED's cell_style.R / v4 layout rules).

Geometry   : design at final size on a 174 mm wide page (height <= 235 mm); slots in mm from the page top-left;
             grid columns x = 1 / 44 / 89 / 132 (41 mm sub-columns, 84 mm halves, 172 mm full), 3 mm row gaps.
Lettering  : 8 pt bold uppercase at (slot.x + 0.6, slot.y + 0.8) mm, outside the plot area; reading order L->R, T->B.
Typography : Arial only; axis title 7 pt, tick 6 pt, legend 6 pt (title 7), column header 7 pt regular, min 6 pt;
             bold only for letters / table headers / schematic labels; sentence case; true minus (U+2212); genes italic.
Ink        : black text and axes, 0.4 pt axes, 0.3 pt ticks of 1 mm, no grid, no panel background, no in-panel titles.
Colour     : Okabe-Ito roles (see ROLE); fills = 35 % tint of the mark; context grey #D9D9D9; missing #E5E5E5;
             diverging blue-white-vermilion (symmetric), fraction white->blue, expression Reds.
Marks      : numbers travel with the mark (values on bars, in heat-map cells >= 4.5 mm, in dot tables); thin lines.
Receipts   : every panel writes its display data to figures/receipts/<Figure>_<panel>.csv; the page QA report lists
             slots, coverage, reading order and printed-number counts.
"""
import json, re
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.colors import LinearSegmentedColormap, to_rgb, to_hex
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Rectangle, Circle

# ------------------------------------------------------------------ constants
PAGE_W, PAGE_MAX_H = 174.0, 235.0
GX = {"c1": 1, "c2": 44, "c3": 89, "c4": 132}; GW = {"sub": 41, "half": 84, "full": 172}
PT = dict(letter=8, axis_title=7, tick=6, legend=6, legend_title=7, header=7, value=6, minimum=6)
LW = dict(axis=0.4, tick=0.3, line=0.5, err=0.4, thin=0.3, km=0.8)
FONT = "Arial"
INK, CONTEXT, MISSING, REF = "#000000", "#D9D9D9", "#E5E5E5", "#BDBDBD"
OI = dict(black="#000000", orange="#E69F00", skyblue="#56B4E9", green="#009E73", yellow="#F0E442", blue="#0072B2", vermilion="#D55E00", purple="#CC79A7", grey="#7F7F7F")


def tint(hex_, a=0.35):
    r, g, b = (np.array(to_rgb(hex_)) * 255); f = lambda c: 255 - (255 - c) * a
    return to_hex((f(r) / 255, f(g) / 255, f(b) / 255))


# role palette (one hue serves one entity family across all figures)
ROLE = {
    "class": {"Immune-low": OI["grey"], "Lymphoid-dominant": OI["blue"], "Myeloid-dominant": OI["vermilion"], "Immune-high": OI["green"]},
    "axis": {"L": OI["blue"], "M": OI["vermilion"], "MLI": OI["purple"], "total": OI["grey"]},
    "state": {"C1Q+ TAM": OI["vermilion"], "SPP1+ TAM": OI["orange"], "Kupffer-like": OI["purple"], "FCN1+ monocyte": OI["blue"], "cDC1": OI["green"], "cDC2": OI["skyblue"], "pDC": OI["yellow"], "Neutrophil": "#4D4D4D", "Mast": OI["grey"], "Cycling": "#000000", "Other myeloid": "#BDBDBD"},
    "cohort_shape": {"TCGA": "o", "GSE14520": "s", "GSE76427": "^", "CHCC-HBV": "D"},
    "thorsson": {"C1": OI["orange"], "C2": OI["vermilion"], "C3": OI["green"], "C4": OI["blue"], "C5": OI["skyblue"], "C6": OI["purple"]},
    "schematic": {"input": "#D9E2F2", "model": "#E1EFD8", "compute": "#FEF1CB", "experiment": "#FAE4D5", "output": "#F1E7F0", "container": "#F2F2F2", "edge": "#172C51"},
}
CLASSES = ["Immune-low", "Lymphoid-dominant", "Myeloid-dominant", "Immune-high"]
CLASS_SHORT = {"Immune-low": "Imm.-low", "Lymphoid-dominant": "Lymph.-dom.", "Myeloid-dominant": "Myel.-dom.", "Immune-high": "Imm.-high"}
DIV = LinearSegmentedColormap.from_list("div", [OI["blue"], "#FFFFFF", OI["vermilion"]])
FRAC = LinearSegmentedColormap.from_list("frac", ["#FFFFFF", OI["blue"]])
GREEN = LinearSegmentedColormap.from_list("green", ["#FFFFFF", OI["green"]])
REDS = plt.get_cmap("Reds")
MAGMA = plt.get_cmap("magma")


def setup():
    assert any(f.name == FONT for f in font_manager.fontManager.ttflist), "Arial not available"
    plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": [FONT], "font.size": PT["tick"], "axes.titlesize": PT["header"], "axes.labelsize": PT["axis_title"], "xtick.labelsize": PT["tick"], "ytick.labelsize": PT["tick"],
                         "legend.fontsize": PT["legend"], "legend.title_fontsize": PT["legend_title"], "axes.edgecolor": INK, "axes.linewidth": LW["axis"], "xtick.major.width": LW["tick"], "ytick.major.width": LW["tick"],
                         "xtick.major.size": 2.83, "ytick.major.size": 2.83, "xtick.major.pad": 1.5, "ytick.major.pad": 1.5, "xtick.color": INK, "ytick.color": INK, "axes.labelcolor": INK, "text.color": INK, "axes.labelpad": 2.0,
                         "axes.spines.top": False, "axes.spines.right": False, "axes.grid": False, "axes.facecolor": "none", "figure.facecolor": "white", "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
                         "legend.frameon": False, "legend.handlelength": 1.2, "legend.handletextpad": 0.5, "legend.labelspacing": 0.3, "legend.columnspacing": 0.9, "legend.borderaxespad": 0.2, "lines.linewidth": LW["line"], "patch.linewidth": LW["thin"],
                         "axes.unicode_minus": True, "mathtext.default": "regular"})


MINUS = "−"
def fmt(x, role="metric"):
    if x is None or (isinstance(x, float) and not np.isfinite(x)): return "n/a"
    if role == "matrix": s = f"{x:.2f}"
    elif role == "r": s = f"{x:.2f}"
    elif role == "pct": s = f"{x:.1f}%"
    elif role == "pct0": s = f"{x:.0f}%"
    elif role == "count": s = f"{int(round(x)):,}"
    elif role == "p": s = "P < 0.001" if x < 0.001 else f"P = {x:.2g}" if x < 0.01 else f"P = {x:.3f}" if x < 0.1 else f"P = {x:.2f}"
    elif role == "fdr": s = "FDR < 0.001" if x < 0.001 else f"FDR = {x:.2g}" if x < 0.01 else f"FDR = {x:.3f}" if x < 0.1 else f"FDR = {x:.2f}"
    elif role == "hr": s = f"{x:.2f}"
    elif role == "metric3": s = f"{x:.3g}"
    else: s = f"{x:.3g}"
    if re.fullmatch(r"-0(\.0+)?%?", s): s = s[1:]                                       # a value that rounds to zero carries no sign
    return s.replace("-", MINUS)


# ------------------------------------------------------------------ page
class Page:
    """A figure page laid out in mm. Slots are registered with letters; QA runs at export."""
    def __init__(self, name, h_mm, w_mm=PAGE_W, out_dir=None):
        assert w_mm <= PAGE_W + 1e-9 and h_mm <= PAGE_MAX_H + 1e-9, f"page {w_mm} x {h_mm} exceeds 174 x 235 mm"
        self.name, self.W, self.H = name, w_mm, h_mm
        self.fig = plt.figure(figsize=(w_mm / 25.4, h_mm / 25.4), dpi=150)
        self.slots, self.receipts, self.printed = [], {}, {}
        self.out = Path(out_dir) if out_dir else Path("figures"); (self.out / "receipts").mkdir(parents=True, exist_ok=True); (self.out / "qa").mkdir(exist_ok=True)

    def slot(self, letter, x, y, w, h, left=9.5, right=1.5, top=4.0, bottom=7.5, lettered=True):
        """Register a slot and return the data axes placed inside it with mm margins (left/right/top/bottom)."""
        assert x >= 0 and y >= 0 and x + w <= self.W + 1e-9 and y + h <= self.H + 1e-9, f"slot {letter} outside page"
        for s in self.slots:
            if x < s["x"] + s["w"] - 1e-9 and s["x"] < x + w - 1e-9 and y < s["y"] + s["h"] - 1e-9 and s["y"] < y + h - 1e-9: raise ValueError(f"slots overlap: {letter} and {s['letter']}")
        self.slots.append(dict(letter=letter, x=x, y=y, w=w, h=h, lettered=lettered))
        if lettered: self.fig.text((x + 0.6) / self.W, 1 - (y + 0.8) / self.H, letter, ha="left", va="top", fontsize=PT["letter"], fontweight="bold", color=INK)
        return self.axes(x + left, y + top, w - left - right, h - top - bottom)

    def axes(self, x, y, w, h, **kw):
        ax = self.fig.add_axes([x / self.W, 1 - (y + h) / self.H, w / self.W, h / self.H], **kw); return ax

    def tiles(self, letter, x, y, w, h, ncol, nrow=1, left=9.5, right=1.5, top=4.0, bottom=7.5, gap=3.0, header=None):
        """Register a slot holding ncol x nrow tiles (shared margins); returns a list of axes row-major. Optional 7 pt column headers."""
        self.slot(letter, x, y, w, h, left, right, top, bottom); ax0 = self.fig.axes[-1]; ax0.remove()
        iw, ih = (w - left - right - gap * (ncol - 1)) / ncol, (h - top - bottom - gap * (nrow - 1)) / nrow
        axes = []
        for r in range(nrow):
            for c in range(ncol):
                ax = self.axes(x + left + c * (iw + gap), y + top + r * (ih + gap), iw, ih); axes.append(ax)
                if header and r == 0: self.text_mm(x + left + c * (iw + gap) + iw / 2, y + top - 0.8, header[c], size=PT["header"], ha="center", va="bottom", bold=True)
        return axes

    def text_mm(self, x, y, s, size=PT["tick"], ha="left", va="top", bold=False, color=INK, rotation=0, italic=False):
        assert size >= PT["minimum"], f"text below 6 pt: {s!r}"
        return self.fig.text(x / self.W, 1 - y / self.H, s, fontsize=size, ha=ha, va=va, fontweight="bold" if bold else "normal", style="italic" if italic else "normal", color=color, rotation=rotation)

    def header(self, ax, s):
        """7 pt regular column header centred above the axes (allowed; titles are not)."""
        ax.text(0.5, 1.02, s, transform=ax.transAxes, ha="center", va="bottom", fontsize=PT["header"], fontweight="bold")

    def colorbar(self, mappable, x, y, w=2.0, h=15.0, title=None, ticks=None, fmt_="{:.2g}", horizontal=False):
        cax = self.axes(x, y, w, h); cb = self.fig.colorbar(mappable, cax=cax, orientation="horizontal" if horizontal else "vertical")
        cb.outline.set_linewidth(LW["tick"]); cb.ax.tick_params(labelsize=PT["tick"], width=LW["tick"], length=1.5, pad=1)
        if ticks is not None: cb.set_ticks(ticks); cb.set_ticklabels([fmt_.format(t).replace("-", MINUS) for t in ticks])
        if title:                                                                    # starts at the bar (never reaches back over the panel), kept on the page
            t = self.text_mm(x, y - 0.8, title, size=PT["tick"], ha="left", va="bottom")
            wmm = t.get_window_extent(self.fig.canvas.get_renderer()).width / self.fig.dpi * 25.4
            if x + wmm > self.W - 0.4: t.set_x((self.W - 0.4 - wmm) / self.W)
        return cb

    def class_key(self, x, y, order, colors, lw=LW["km"]):
        """One-line colour key at page position (x, y) mm, shared by several Kaplan-Meier panels."""
        h = [plt.Line2D([0], [0], color=colors[k], linewidth=lw) for k in order]
        return self.fig.legend(h, order, loc="upper left", bbox_to_anchor=(x / self.W, 1 - y / self.H), ncol=len(order), frameon=False, fontsize=PT["legend"], handlelength=1.6, columnspacing=1.4, borderaxespad=0, borderpad=0)

    def receipt(self, letter, df, note=""):
        self.receipts[letter] = df; n = 0
        if isinstance(df, pd.DataFrame): df.to_csv(self.out / "receipts" / f"{self.name}_{letter}.csv", index=False)
        return df

    def count_printed(self, letter, n): self.printed[letter] = self.printed.get(letter, 0) + n

    def export(self, dpi=600):
        L = [s for s in self.slots if s["lettered"]]; qa = []
        letters = sorted(s["letter"] for s in L)
        rows_sorted = sorted(L, key=lambda s: (round(s["y"] / 5), s["x"])); order = "".join(s["letter"] for s in rows_sorted)
        if order != "".join(letters): qa.append(f"FAIL reading order is {order}")
        cov = sum(s["w"] * s["h"] for s in self.slots) / ((self.W - 2) * (self.H - 2)); qa.append(f"{'WARN' if cov < .80 else 'INFO'} slot coverage {cov:.0%}")
        if self.H < 220 and len(L) >= 8: qa.append(f"WARN page height {self.H} mm < 220 mm")
        for s in L:
            if s["w"] < 27 or s["h"] < 28: qa.append(f"WARN panel {s['letter']} smaller than 27.5 x 28 mm ({s['w']} x {s['h']})")
        total_printed = sum(self.printed.values()); qa.append(f"{'INFO' if total_printed >= 80 else 'WARN'} printed numbers on page: {total_printed} ({', '.join(f'{k}={v}' for k, v in sorted(self.printed.items()))})")
        for t in self.fig.findobj(matplotlib.text.Text):
            if t.get_text().strip() and t.get_fontsize() < PT["minimum"] - 1e-6: qa.append(f"FAIL text below 6 pt: {t.get_text()[:30]!r} ({t.get_fontsize():.1f} pt)")
        qa.append(f"INFO {len(L)} lettered slots {letters}; page {self.W} x {self.H} mm")
        (self.out / "qa" / f"{self.name}_layout.json").write_text(json.dumps({"page": [self.W, self.H], "slots": self.slots, "qa": qa, "printed": self.printed}, indent=1))
        self.fig.savefig(self.out / f"{self.name}.pdf", dpi=dpi, facecolor="white"); self.fig.savefig(self.out / f"{self.name}.png", dpi=dpi, facecolor="white")
        print(f"ASSEMBLED {self.name} {self.W} x {self.H} mm; " + " | ".join(qa)); plt.close(self.fig); return qa


# ------------------------------------------------------------------ axes helpers
def style(ax, grid=False):
    for sp in ["top", "right"]: ax.spines[sp].set_visible(False)
    for sp in ["left", "bottom"]: ax.spines[sp].set_linewidth(LW["axis"]); ax.spines[sp].set_color(INK)
    ax.tick_params(width=LW["tick"], length=2.83, colors=INK, labelsize=PT["tick"], pad=1.5)


def stats_block(ax, lines, x=0.02, y=0.98, ha="left"):
    ax.text(x, y, "\n".join(lines), transform=ax.transAxes, ha=ha, va="top", fontsize=PT["value"], linespacing=1.15)


def ref_line(ax, v, axis="y"):
    (ax.axhline if axis == "y" else ax.axvline)(v, color=REF, linewidth=LW["err"], linestyle=(0, (2, 2)), zorder=0)


def bars(ax, labels, values, colors, orient="v", fmt_role="metric", err=None, width=0.68, value_offset=0.015, label_rotation=0, printed=True, edge=None):
    """Bars with the value printed at the bar end. Returns number of printed values."""
    idx = np.arange(len(values)); vals = np.asarray(values, float); n = 0
    if orient == "v":
        ax.bar(idx, vals, width=width, color=colors, edgecolor=edge, linewidth=LW["thin"] if edge else 0)
        if err is not None: ax.errorbar(idx, vals, yerr=err, fmt="none", ecolor=INK, elinewidth=LW["err"], capsize=0)
        span = (np.nanmax(np.abs(vals)) if np.isfinite(np.nanmax(np.abs(vals))) else 1) or 1
        for i, v in enumerate(vals):
            if printed and np.isfinite(v): top = v + (err[i] if err is not None and np.ndim(err) == 1 else 0); ax.text(i, top + span * value_offset, fmt(v, fmt_role), ha="center", va="bottom", fontsize=PT["value"]); n += 1
        ax.set_xticks(idx); ax.set_xticklabels(labels, rotation=label_rotation, ha="right" if label_rotation else "center")
    else:
        ax.barh(idx, vals, height=width, color=colors, edgecolor=edge, linewidth=LW["thin"] if edge else 0)
        if err is not None: ax.errorbar(vals, idx, xerr=err, fmt="none", ecolor=INK, elinewidth=LW["err"], capsize=0)
        span = (np.nanmax(np.abs(vals)) if np.isfinite(np.nanmax(np.abs(vals))) else 1) or 1
        for i, v in enumerate(vals):
            if printed and np.isfinite(v): ax.text(v + span * value_offset * (1 if v >= 0 else -1), i, fmt(v, fmt_role), ha="left" if v >= 0 else "right", va="center", fontsize=PT["value"]); n += 1
        ax.set_yticks(idx); ax.set_yticklabels(labels); ax.invert_yaxis()
    style(ax); return n


def violins(ax, groups, colors, labels, widths=0.72, print_median=True, points=False, label_rotation=0):
    """Violin + inner box (white) + median tick; median printed above each violin."""
    data = [np.asarray(g, float) for g in groups]; data = [g[np.isfinite(g)] for g in data]; pos = np.arange(1, len(data) + 1); n = 0; labs = []
    vp = ax.violinplot(data, positions=pos, widths=widths, showmeans=False, showextrema=False, showmedians=False)
    for body, c in zip(vp["bodies"], colors): body.set_facecolor(tint(c)); body.set_edgecolor(c); body.set_linewidth(LW["thin"]); body.set_alpha(1)
    for i, (g, c) in enumerate(zip(data, colors)):
        if len(g) == 0: continue
        q1, med, q3 = np.percentile(g, [25, 50, 75]); lo, hi = g[g >= q1 - 1.5 * (q3 - q1)].min(), g[g <= q3 + 1.5 * (q3 - q1)].max()
        ax.plot([pos[i], pos[i]], [lo, hi], color=INK, linewidth=LW["thin"]); ax.add_patch(Rectangle((pos[i] - 0.06, q1), 0.12, q3 - q1, facecolor="white", edgecolor=INK, linewidth=LW["thin"], zorder=3))
        ax.plot([pos[i] - 0.06, pos[i] + 0.06], [med, med], color=INK, linewidth=0.9, zorder=4)
        if print_median: labs.append(ax.text(pos[i], np.max(g) + 0.03 * (np.nanmax(np.concatenate(data)) - np.nanmin(np.concatenate(data))), fmt(med, "matrix"), ha="center", va="bottom", fontsize=PT["value"])); n += 1
        if points: rng = np.random.default_rng(0); ax.scatter(pos[i] + rng.uniform(-0.18, 0.18, len(g)), g, s=1.2, color=INK, alpha=0.35, linewidths=0, zorder=2)
    ax.set_xticks(pos); ax.set_xticklabels(labels, rotation=label_rotation, ha="right" if label_rotation else "center"); style(ax)
    if len(labs) > 1:                                                                # neighbouring median labels at similar heights are nudged apart horizontally
        ax.set_xlim(ax.get_xlim()); r = ax.figure.canvas.get_renderer(); inv = ax.transData.inverted()
        for a, b in zip(labs[:-1], labs[1:]):
            ea, eb = a.get_window_extent(r), b.get_window_extent(r); ov = ea.x1 + 3 - eb.x0
            if ov > 0 and ea.y0 < eb.y1 and eb.y0 < ea.y1:
                dx = inv.transform((ov / 2, 0))[0] - inv.transform((0, 0))[0]; a.set_x(a.get_position()[0] - dx); b.set_x(b.get_position()[0] + dx)
    return n


def heatmap(ax, M, cmap=DIV, vmin=None, vmax=None, fmt_role="matrix", cell_mm=None, print_values=None, text_dark_threshold=0.55, row_labels=None, col_labels=None, col_rotation=0, italic_rows=False, square=False):
    """Heat map with values printed in cells when they are >= 4.5 mm (or when print_values=True). M: DataFrame."""
    A = M.to_numpy(float); vmin = np.nanmin(A) if vmin is None else vmin; vmax = np.nanmax(A) if vmax is None else vmax
    im = ax.imshow(np.ma.masked_invalid(A), cmap=cmap, vmin=vmin, vmax=vmax, aspect="equal" if square else "auto", interpolation="nearest"); im.cmap.set_bad(MISSING)
    ax.set_xticks(range(A.shape[1])); ax.set_yticks(range(A.shape[0])); ax.set_xticklabels(col_labels if col_labels is not None else M.columns, rotation=col_rotation, ha="right" if col_rotation else "center"); ax.set_yticklabels(row_labels if row_labels is not None else M.index, style="italic" if italic_rows else "normal")
    ax.tick_params(length=0, pad=1.5); [sp.set_visible(False) for sp in ax.spines.values()]
    n = 0
    if print_values is None: print_values = (cell_mm is not None and cell_mm >= 4.5)
    if print_values:
        norm = (A - vmin) / (vmax - vmin + 1e-12)
        for i in range(A.shape[0]):
            for j in range(A.shape[1]):
                v = A[i, j]
                if not np.isfinite(v): ax.text(j, i, "n/a", ha="center", va="center", fontsize=PT["value"], color=INK); continue
                rgb = np.array(im.cmap(norm[i, j])[:3]); lum = 0.299 * rgb[0] + 0.587 * rgb[1] + 0.114 * rgb[2]
                ax.text(j, i, fmt(v, fmt_role), ha="center", va="center", fontsize=PT["value"], color="white" if lum < text_dark_threshold else INK); n += 1
    return im, n


def dot_table(ax, df, value_cols, fmt_role="matrix", cmap=FRAC, vmin=None, vmax=None, best="max", row_labels=None, col_labels=None, diameter=0.78):
    """Rows = entities, columns = metrics; circle fill = column-normalised value; value printed inside; best per column ringed."""
    A = df[value_cols].to_numpy(float); n = 0
    for j, c in enumerate(value_cols):
        col = A[:, j]; lo, hi = (np.nanmin(col), np.nanmax(col)) if vmin is None else (vmin, vmax); norm = (col - lo) / (hi - lo + 1e-12)
        bi = (np.nanargmax(col) if best == "max" else np.nanargmin(col)) if best else None
        for i, v in enumerate(col):
            if not np.isfinite(v): ax.text(j, i, "n/a", ha="center", va="center", fontsize=PT["value"]); continue
            rgb = cmap(norm[i]); ax.add_patch(Circle((j, i), diameter / 2, facecolor=rgb, edgecolor=OI["vermilion"] if bi == i else "#969696", linewidth=0.7 if bi == i else LW["thin"]))
            lum = 0.299 * rgb[0] + 0.587 * rgb[1] + 0.114 * rgb[2]; ax.text(j, i, fmt(v, fmt_role), ha="center", va="center", fontsize=PT["value"], color="white" if lum < 0.55 else INK); n += 1
    ax.set_xlim(-0.6, len(value_cols) - 0.4); ax.set_ylim(len(df) - 0.4, -0.6); ax.set_aspect("equal")
    ax.set_xticks(range(len(value_cols))); ax.set_xticklabels(col_labels or value_cols); ax.xaxis.tick_top(); ax.set_yticks(range(len(df))); ax.set_yticklabels(row_labels if row_labels is not None else df.index)
    ax.tick_params(length=0, pad=1.5); [sp.set_visible(False) for sp in ax.spines.values()]; return n


def stacked_pct(ax, F, colors, orient="v", min_print=5.0, labels=None, width=0.68, pct_sign=True):
    """100 % stacked bars from a DataFrame of fractions (rows = bars, columns = segments); % printed in segments >= min_print."""
    F = F.div(F.sum(axis=1), axis=0) * 100; idx = np.arange(len(F)); bottom = np.zeros(len(F)); n = 0
    for col in F.columns:
        v = F[col].to_numpy()
        if orient == "v": ax.bar(idx, v, bottom=bottom, width=width, color=colors[col], edgecolor="white", linewidth=0.4)
        else: ax.barh(idx, v, left=bottom, height=width, color=colors[col], edgecolor="white", linewidth=0.4)
        for i, val in enumerate(v):
            if val >= min_print:
                rgb = np.array(to_rgb(colors[col])); lum = 0.299 * rgb[0] + 0.587 * rgb[1] + 0.114 * rgb[2]
                lab_ = fmt(val, "pct0") if pct_sign else f"{val:.0f}"
                (ax.text(i, bottom[i] + val / 2, lab_, ha="center", va="center", fontsize=PT["value"], color="white" if lum < 0.55 else INK) if orient == "v" else ax.text(bottom[i] + val / 2, i, lab_, ha="center", va="center", fontsize=PT["value"], color="white" if lum < 0.55 else INK)); n += 1
        bottom += v
    if orient == "v": ax.set_xticks(idx); ax.set_xticklabels(labels if labels is not None else F.index); ax.set_ylim(0, 100); ax.set_ylabel("Tumours (%)")
    else: ax.set_yticks(idx); ax.set_yticklabels(labels if labels is not None else F.index); ax.set_xlim(0, 100); ax.invert_yaxis(); ax.set_xlabel("Tumours (%)")
    style(ax); return n


def forest(ax, rows, xlim=(0.4, 3.0), text_x=1.03, ref=1.0, print_text=True, ms=3.2):
    """rows: DataFrame with label, HR, lo, hi, color, marker; prints 'HR (lo–hi)' at the right (6 pt)."""
    y = np.arange(len(rows))[::-1]; n = 0
    for yi, (_, r) in zip(y, rows.iterrows()):
        if not np.isfinite(r.HR): continue
        ax.plot([r.lo, r.hi], [yi, yi], color=r.get("color", INK), linewidth=LW["err"], solid_capstyle="butt")
        ax.plot([r.HR], [yi], marker=r.get("marker", "o"), ms=ms, color=r.get("color", INK), markeredgecolor="white", markeredgewidth=0.3, linestyle="none", zorder=3)
        if print_text: ax.text(text_x, yi, f"{fmt(r.HR,'hr')} ({fmt(r.lo,'hr')}–{fmt(r.hi,'hr')})", transform=ax.get_yaxis_transform(), va="center", ha="left", fontsize=PT["value"], clip_on=False); n += 1
    ref_line(ax, ref, "x"); ax.set_xscale("log"); ax.set_xlim(*xlim); ax.set_yticks(y); ax.set_yticklabels(rows.label); ax.set_ylim(-0.6, len(rows) - 0.4)
    ticks = [t for t in [0.25, 0.5, 0.7, 1, 1.5, 2, 3, 4] if xlim[0] <= t <= xlim[1]]; ax.set_xticks(ticks); ax.set_xticklabels([f"{t:g}" for t in ticks]); ax.xaxis.set_minor_locator(matplotlib.ticker.NullLocator()); style(ax)
    for tl, (_, r) in zip(ax.get_yticklabels(), rows.iterrows()):
        if not np.isfinite(r.HR): tl.set_fontweight("bold"); tl.set_color(r.get("color", INK)); tl.set_fontsize(PT["axis_title"])
    return n


def km(ax, df, t, e, group, colors, order, max_years=10, unit=365.25, legend=True, censor=True, lw=LW["km"]):
    """Kaplan-Meier curves by group (lifelines); legend entries carry n; returns dict of medians."""
    from lifelines import KaplanMeierFitter
    med = {}
    for g in order:
        s = df[(df[group] == g) & df[t].gt(0) & df[e].notna()]
        if len(s) < 5: continue
        k = KaplanMeierFitter().fit(s[t] / unit, s[e]); sf = k.survival_function_; ax.step(sf.index, sf.iloc[:, 0], where="post", color=colors[g], linewidth=lw, label=f"{g} (n = {len(s)})")
        if censor:
            c = s[s[e] == 0][t] / unit; ax.plot(c, k.predict(c), "|", color=colors[g], ms=2.5, mew=0.5)
        med[g] = k.median_survival_time_
    ax.set_xlim(0, max_years); ax.set_ylim(0, 1.0); ax.set_yticks([0, 0.25, 0.5, 0.75, 1.0]); style(ax)
    if legend: ax.legend(loc="lower left", fontsize=PT["legend"], handlelength=1.2)
    return med


def risk_table(ax, df, t, e, group, colors, order, unit=365.25, offset_mm=7.8, row_mm=2.3, header="No. at risk"):
    """Numbers at risk under a Kaplan-Meier axes: one row per group in the group colour, one column per x tick (same filter as km())."""
    from matplotlib.transforms import blended_transform_factory
    fig = ax.figure; H = fig.get_figheight() * 25.4; bb = ax.get_position(); lo, hi = ax.get_xlim()
    times = [float(x) for x in ax.get_xticks() if lo - 1e-9 <= x <= hi + 1e-9]; ax.set_xticks(times)
    tr = blended_transform_factory(ax.transData, fig.transFigure); y0 = bb.y0 - offset_mm / H
    fig.text(bb.x0, y0, header, ha="left", va="top", fontsize=PT["value"], color=INK); n, r, rows = 0, 0, []
    for g in order:
        s = df[(df[group] == g) & df[t].gt(0) & df[e].notna()]
        if len(s) < 5: continue
        r += 1; tt = (s[t] / unit).to_numpy()
        for x in times:
            k = int((tt >= x - 1e-9).sum()); ax.text(x, y0 - r * row_mm / H, f"{k}", transform=tr, ha="center", va="top", fontsize=PT["value"], color=colors[g], clip_on=False); n += 1; rows.append((g, x, k))
    return n, pd.DataFrame(rows, columns=["group", "time_years", "n_at_risk"])


def scatter_fit(ax, x, y, color, s=3, alpha=0.75, fit=True, stats="spearman", label_n=True, ribbon=True):
    from scipy.stats import spearmanr, pearsonr
    x = np.asarray(x, float); y = np.asarray(y, float); ok = np.isfinite(x) & np.isfinite(y); x, y = x[ok], y[ok]
    ax.scatter(x, y, s=s, color=color, alpha=alpha, linewidths=0, rasterized=len(x) > 2000)
    lines = []
    if stats == "spearman": r, p = spearmanr(x, y); lines.append(f"Spearman ρ = {fmt(r,'r')}")
    else: r, p = pearsonr(x, y); lines.append(f"Pearson r = {fmt(r,'r')}")
    lines.append(fmt(p, "p") if len(x) < 1000 else f"n = {len(x):,}")
    if fit:
        b = np.polyfit(x, y, 1); xs = np.linspace(x.min(), x.max(), 50); ax.plot(xs, np.polyval(b, xs), color=INK, linewidth=LW["line"])
        if ribbon:
            res = y - np.polyval(b, x); se = res.std(ddof=2) * np.sqrt(1 / len(x) + (xs - x.mean()) ** 2 / ((x - x.mean()) ** 2).sum()); ax.fill_between(xs, np.polyval(b, xs) - 1.96 * se, np.polyval(b, xs) + 1.96 * se, color=INK, alpha=0.12, linewidth=0)
    stats_block(ax, lines); style(ax); return r, p


def umap_tile(ax, xy, colors, s=0.6, alpha=0.8, arrow=True, label=("UMAP 1", "UMAP 2")):
    ax.scatter(xy[:, 0], xy[:, 1], s=s, c=colors, alpha=alpha, linewidths=0, rasterized=True); ax.set_xticks([]); ax.set_yticks([]); [sp.set_visible(False) for sp in ax.spines.values()]
    if arrow:
        x0, y0 = ax.get_xlim()[0], ax.get_ylim()[0]; dx = (ax.get_xlim()[1] - x0) * 0.18; dy = (ax.get_ylim()[1] - y0) * 0.18
        ax.annotate("", xy=(x0 + dx, y0), xytext=(x0, y0), arrowprops=dict(arrowstyle="-|>", lw=0.5, color=INK, mutation_scale=4)); ax.annotate("", xy=(x0, y0 + dy), xytext=(x0, y0), arrowprops=dict(arrowstyle="-|>", lw=0.5, color=INK, mutation_scale=4))
        ax.text(x0 + dx / 2, y0 - dy * 0.12, label[0], ha="center", va="top", fontsize=PT["value"]); ax.text(x0 - dx * 0.08, y0 + dy / 2, label[1], ha="right", va="center", fontsize=PT["value"], rotation=90)


def legend_right(ax, handles, labels, title=None, ncol=1, x=1.02, y=1.0):
    return ax.legend(handles, labels, loc="upper left", bbox_to_anchor=(x, y), fontsize=PT["legend"], title=title, title_fontsize=PT["legend_title"], ncol=ncol, frameon=False, handlelength=1.0, handletextpad=0.5, borderaxespad=0, labelspacing=0.35)


def marker_handles(colors, order, marker="o", ms=3.2):
    return [plt.Line2D([0], [0], marker=marker, linestyle="none", color=colors[k], ms=ms, markeredgewidth=0) for k in order]


def patch_handles(colors, order): return [Rectangle((0, 0), 1, 1, facecolor=colors[k], edgecolor="none") for k in order]


# ------------------------------------------------------------------ schematic primitives (axes in mm: xlim 0..w, ylim h..0)
def schematic_axes(page, letter, x, y, w, h):
    ax = page.slot(letter, x, y, w, h, left=1.0, right=1.0, top=4.0, bottom=1.0); ax.set_xlim(0, w - 2); ax.set_ylim(h - 5, 0); ax.axis("off"); return ax


def box(ax, x, y, w, h, text, fill=None, edge=None, size=PT["header"], bold=True, rounded=1.5, sub=None, subsize=6.5):
    fill = fill or ROLE["schematic"]["input"]; edge = edge or ROLE["schematic"]["edge"]
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle=f"round,pad=0,rounding_size={rounded}", facecolor=fill, edgecolor=edge, linewidth=0.6))
    if sub: ax.text(x + w / 2, y + h * 0.36, text, ha="center", va="center", fontsize=size, fontweight="bold" if bold else "normal"); ax.text(x + w / 2, y + h * 0.72, sub, ha="center", va="center", fontsize=subsize)
    else: ax.text(x + w / 2, y + h / 2, text, ha="center", va="center", fontsize=size, fontweight="bold" if bold else "normal", linespacing=1.1)


def arrow(ax, x0, y0, x1, y1, label=None, dashed=False):
    ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle="-|>", mutation_scale=5, linewidth=0.6, color=INK, linestyle=(0, (2, 1.2)) if dashed else "solid", shrinkA=0, shrinkB=0))
    if label: ax.text((x0 + x1) / 2, min(y0, y1) - 0.6, label, ha="center", va="bottom", fontsize=PT["value"])


def word_count(ax):
    """Schematic word budget: whitespace tokens that contain a letter or digit (pure punctuation such as = − · is not counted)."""
    return sum(1 for t in ax.texts for tok in t.get_text().split() if re.search(r"[A-Za-z0-9]", tok))


# ------------------------------------------------------------------ CREED-style schematic glyphs (grey stage backdrops, data-matrix tiles, dashed "applied" boxes)
GREY_RAMP = ["#F0F0F0", "#D9D9D9", "#BDBDBD", "#969696", "#737373"]


def backdrop(ax, x, y, w, h, title=None, sub=None, fill="#F2F2F2", r=1.5):
    """Grey rounded stage panel (no border) with a bold 7 pt title at its top-left and an optional 6 pt note at its top-right."""
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle=f"round,pad=0,rounding_size={r}", facecolor=fill, edgecolor="none", zorder=0))
    if title: ax.text(x + 2.0, y + 1.4, title, ha="left", va="top", fontsize=PT["header"], fontweight="bold", zorder=1)
    if sub: ax.text(x + w - 2.0, y + 1.5, sub, ha="right", va="top", fontsize=PT["tick"], zorder=1)


def matrix_glyph(ax, x, y, w, h, nrow=9, ncol=7, seed=0, bands=None, gap=0.25, dashed=False, base=None):
    """Expression-matrix glyph: nrow x ncol grey tiles; rows listed in bands={row: colour} are tinted in that role colour."""
    rng = np.random.default_rng(seed); cw, ch = (w - gap * (ncol - 1)) / ncol, (h - gap * (nrow - 1)) / nrow; base = base or GREY_RAMP
    for i in range(nrow):
        for j in range(ncol):
            lvl = int(rng.integers(0, len(base))); col = base[lvl]
            if bands and i in bands: col = tint(bands[i], 0.25 + 0.65 * lvl / (len(base) - 1))
            ax.add_patch(Rectangle((x + j * (cw + gap), y + i * (ch + gap)), cw, ch, facecolor=col, edgecolor="none", zorder=2))
    if dashed: ax.add_patch(Rectangle((x - 0.7, y - 0.7), w + 1.4, h + 1.4, facecolor="none", edgecolor=INK, linewidth=0.5, linestyle=(0, (2, 1.2)), zorder=3))


def dbox(ax, x, y, w, h, text, edge=INK, fill="white", size=PT["header"], bold=False, rounded=1.2, dashed=True):
    """Rounded box with a dashed (applied / virtual) or solid edge and centred text."""
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle=f"round,pad=0,rounding_size={rounded}", facecolor=fill, edgecolor=edge, linewidth=0.6, linestyle=(0, (2, 1.2)) if dashed else "solid", zorder=2))
    ax.text(x + w / 2, y + h / 2, text, ha="center", va="center", fontsize=size, fontweight="bold" if bold else "normal", zorder=3)


def mini_scatter(ax, x, y, w, h, X, Y, colors, xmed=None, ymed=None, s=1.1, dashed=False, seed=0, n=150):
    """Tiny data scatter inside a w x h mm frame (schematic axes, y downwards): points coloured by class, dotted median lines."""
    X, Y = np.asarray(X, float), np.asarray(Y, float); colors = np.asarray(colors); ok = np.isfinite(X) & np.isfinite(Y); X, Y, colors = X[ok], Y[ok], colors[ok]
    rng = np.random.default_rng(seed); idx = rng.choice(len(X), size=min(n, len(X)), replace=False)
    lo_x, hi_x = np.percentile(X, [1, 99]); lo_y, hi_y = np.percentile(Y, [1, 99])
    fx = lambda v: x + 0.6 + (np.clip(v, lo_x, hi_x) - lo_x) / (hi_x - lo_x) * (w - 1.2); fy = lambda v: y + h - 0.6 - (np.clip(v, lo_y, hi_y) - lo_y) / (hi_y - lo_y) * (h - 1.2)
    ax.add_patch(Rectangle((x, y), w, h, facecolor="white", edgecolor=INK, linewidth=0.5, linestyle=(0, (2, 1.2)) if dashed else "solid", zorder=1))
    if xmed is not None: ax.plot([fx(xmed)] * 2, [y, y + h], color=REF, linewidth=0.45, linestyle=(0, (1.2, 1)), zorder=2)
    if ymed is not None: ax.plot([x, x + w], [fy(ymed)] * 2, color=REF, linewidth=0.45, linestyle=(0, (1.2, 1)), zorder=2)
    ax.scatter(fx(X[idx]), fy(Y[idx]), s=s, c=colors[idx], linewidths=0, zorder=3)


def line_key(ax, x, y, items, seg=4.5, gap=1.0):
    """Inline key of line styles: items = [(label, dashed_bool), ...] drawn left to right from (x, y) in mm."""
    for label, dashed in items:
        ax.plot([x, x + seg], [y, y], color=INK, linewidth=0.6, linestyle=(0, (2, 1.2)) if dashed else "solid"); ax.text(x + seg + gap, y, label, va="center", ha="left", fontsize=PT["tick"])
        x += seg + gap + 1.9 * len(label) + 3.0


def lum(hex_):
    r, g, b = to_rgb(hex_); return 0.299 * r + 0.587 * g + 0.114 * b
