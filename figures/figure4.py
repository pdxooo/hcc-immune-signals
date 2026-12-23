"""Figure 4 - Shared macrophage module (cell_style contract, 174 x 225 mm, A-H)."""
import sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent)); import cell_style as cs
cs.setup(); ROOT = Path(__file__).resolve().parents[1] / "original"; R = ROOT / "results"; S = R / "scrna"; X = R / "scrna_extras"; F = Path(__file__).resolve().parents[1] / "output"; ST = cs.ROLE["state"]
pg = cs.Page("Figure4", h_mm=225, out_dir=F)
STATES = ["C1Q+ TAM", "SPP1+ TAM", "Kupffer-like", "FCN1+ monocyte", "cDC1", "cDC2", "pDC", "Neutrophil", "Mast", "Cycling", "Other myeloid"]
obs = {t: pd.read_csv(S / f"{t}_myeloid_obs.csv", index_col=0) for t in ["GSE149614", "GSE151530"]}; obs = {t: o[o.myeloid_state != "Doublet/ambient"] for t, o in obs.items()}

# ---- A / B UMAP tiles with legends (identity in the legend, not in the panel)
for letter, x0, tag in [("A", 1, "GSE149614"), ("B", 89, "GSE151530")]:
    ax = pg.slot(letter, x0, 1, 84, 58, left=2, right=30, top=4, bottom=2); o = obs[tag]; rng = np.random.default_rng(0); idx = rng.permutation(len(o))
    cs.umap_tile(ax, o[["umap1", "umap2"]].to_numpy()[idx], [ST[s] for s in o.myeloid_state.values[idx]], s=0.5)
    present = [s for s in STATES if (o.myeloid_state == s).sum() > 0]; counts = o.myeloid_state.value_counts()
    cs.legend_right(ax, cs.marker_handles(ST, present, ms=3.5), [f"{s} ({counts[s]:,})" for s in present], title=f"{tag} (n = {len(o):,})", x=1.02, y=1.0)
    pg.receipt(letter, o[["umap1", "umap2", "myeloid_state", "sample_id", "tissue"]].reset_index()); pg.count_printed(letter, len(present) + 1)

# ---- C marker dot plots (two datasets)
genes = ["CD5L", "MARCO", "VSIG4", "TIMD4", "C1QA", "C1QB", "APOE", "TREM2", "FOLR2", "SPP1", "FN1", "VEGFA", "GPNMB", "FCN1", "S100A8", "VCAN", "LYZ", "CLEC9A", "XCR1", "CD1C", "FCER1A", "LILRA4", "MKI67", "TPSAB1", "CSF1R", "CD163"]
axes = pg.tiles("C", 1, 62, 172, 56, ncol=2, left=22, right=14, top=4, bottom=14, gap=24, header=["GSE149614", "GSE151530"]); rec = []
for ax, tag in zip(axes, ["GSE149614", "GSE151530"]):
    d = pd.read_csv(X / f"{tag}_marker_dotplot.csv"); states = [s for s in STATES if s in set(d.state)]; g = [x for x in genes if x in set(d.gene)]
    mean = d.pivot(index="state", columns="gene", values="mean_log1p").reindex(index=states, columns=g); frac = d.pivot(index="state", columns="gene", values="fraction_expressing").reindex(index=states, columns=g)
    mz = mean.div(mean.max(axis=0) + 1e-9, axis=1)   # scaled per gene (0-1 of the maximal state)
    for i, s_ in enumerate(states):
        for j, ge in enumerate(g):
            ax.scatter(j, i, s=1 + 24 * frac.loc[s_, ge], color=cs.REDS(0.15 + 0.85 * mz.loc[s_, ge]), linewidths=0.30, edgecolors="#969696")
    ax.set_xlim(-0.6, len(g) - 0.4); ax.set_ylim(len(states) - 0.5, -0.5); ax.set_xticks(range(len(g))); ax.set_xticklabels(g, rotation=90, style="italic"); ax.set_yticks(range(len(states))); ax.set_yticklabels(states); ax.tick_params(length=0, pad=1.5); [sp.set_visible(False) for sp in ax.spines.values()]
    rec.append(d.assign(dataset=tag))
# legends for size and colour (once, to the right of the second tile)
hx = 173 - 12; pg.text_mm(hx, 66, "Fraction\nexpressing", size=cs.PT["value"])
for k, fr in enumerate([0.25, 0.5, 1.0]): pg.fig.add_artist(cs.plt.Line2D([hx / pg.W + 0.004], [1 - (73 + 4 * k) / pg.H], marker="o", ms=np.sqrt(1 + 24 * fr), color=cs.REDS(0.9), linestyle="none", markeredgecolor="#969696", markeredgewidth=0.30)); pg.text_mm(hx + 3.5, 73 + 4 * k - 1.0, f"{fr:.2f}", size=cs.PT["value"])
sm = cs.plt.cm.ScalarMappable(cmap=cs.REDS, norm=cs.plt.Normalize(0, 1)); pg.colorbar(sm, hx + 1, 92, h=14, title="Scaled mean", ticks=[0, 1], fmt_="{:.0f}")
pg.receipt("C", pd.concat(rec)); pg.count_printed("C", 5)

# ---- D module score by state (violins), E module by compartment, F paired composition
axes = pg.tiles("D", 1, 121, 84, 52, ncol=2, left=9.5, right=1.5, bottom=15, gap=5, header=["GSE149614", "GSE151530"]); rec = []
for ax, tag in zip(axes, ["GSE149614", "GSE151530"]):
    o = obs[tag]; order = [s for s in STATES if (o.myeloid_state == s).sum() >= 40]; n = cs.violins(ax, [o.loc[o.myeloid_state == s, "TAM_module"] for s in order], [ST[s] for s in order], [s.replace(" monocyte", " mono.").replace("Other myeloid", "Other") for s in order], label_rotation=45, print_median=True)
    ax.set_ylabel("Macrophage module score" if tag == "GSE149614" else ""); comp = pd.read_csv(S / f"{tag}_module_by_compartment.csv").set_index("compartment"); tkey = "T/NK" if tag == "GSE149614" else "T cells"; cs.ref_line(ax, comp.loc[tkey, "TAM_module_median"]); rec.append(o.groupby("myeloid_state").TAM_module.describe().assign(dataset=tag).reset_index()); pg.count_printed("D", n)
pg.receipt("D", pd.concat(rec))
ax = pg.slot("E", 89, 121, 41, 52, left=22, right=2, bottom=14); rows = []
for tag, keys in [("GSE149614", ["Myeloid", "T/NK", "B", "Endothelial", "Fibroblast", "Hepatocyte"]), ("GSE151530", ["TAMs", "T cells", "B cells", "TECs", "CAFs", "Malignant cells"])]:
    comp = pd.read_csv(S / f"{tag}_module_by_compartment.csv").set_index("compartment"); rows.append(comp.reindex(keys).TAM_module_median.rename(tag).reset_index(drop=True))
E = pd.concat(rows, axis=1); E.index = ["Myeloid / TAM", "T / NK", "B", "Endothelial", "Fibroblast / CAF", "Hepatocyte / malignant"]; y = np.arange(len(E))[::-1]; n = 0
for k, tag in enumerate(["GSE149614", "GSE151530"]):
    ax.barh(y + (0.19 if k == 0 else -0.19), E[tag], height=0.36, color=cs.OI["vermilion"] if k == 0 else cs.tint(cs.OI["vermilion"], 0.5))
    for yi, v in zip(y + (0.19 if k == 0 else -0.19), E[tag]): ax.text((v if v >= 0 else 0) + 0.012, yi, cs.fmt(v, "matrix"), va="center", ha="left", fontsize=cs.PT["value"]); n += 1
ax.set_yticks(y); ax.set_yticklabels(E.index); ax.axvline(0, color=cs.INK, linewidth=cs.LW["thin"]); ax.set_xlabel("Median module score"); ax.set_xlim(-0.42, 0.78); cs.style(ax)
ax.legend(cs.patch_handles({"a": cs.OI["vermilion"], "b": cs.tint(cs.OI["vermilion"], 0.5)}, ["a", "b"]), ["GSE149614", "GSE151530"], loc="upper center", bbox_to_anchor=(0.4, -0.3), ncol=2, fontsize=cs.PT["legend"], handlelength=0.9, columnspacing=0.8, borderaxespad=0); pg.receipt("E", E.reset_index()); pg.count_printed("E", n)
ax = pg.slot("F", 132, 121, 41, 52, left=9.5, right=1, bottom=15); comp = pd.read_csv(S / "GSE149614_myeloid_composition_by_patient_tissue.csv"); tests = pd.read_csv(S / "GSE149614_composition_tests.csv")
tum = comp[comp.tissue == "Tumor"].set_index("patient_id"); nor = comp[comp.tissue == "Adjacent normal"].set_index("patient_id"); pats = tum.index.intersection(nor.index); show = ["Kupffer-like", "C1Q+ TAM", "SPP1+ TAM", "FCN1+ monocyte"]; x0 = 0; n = 0; rec = []
for st in show:
    tv, nv = nor.loc[pats, st].fillna(0) * 100, tum.loc[pats, st].fillna(0) * 100
    for a_, b_ in zip(tv, nv): ax.plot([x0, x0 + 0.7], [a_, b_], color=cs.CONTEXT, linewidth=0.5, zorder=1)
    ax.scatter(np.full(len(pats), x0), tv, s=6, color=cs.OI["grey"], zorder=3, linewidths=0); ax.scatter(np.full(len(pats), x0 + 0.7), nv, s=6, color=ST[st], zorder=3, linewidths=0)
    test = tests[(tests.state == st) & tests.test.str.startswith("paired")].iloc[0]
    q_label = "q=" + f"{test.q_bh:.2g}".removeprefix("0")
    ax.text(x0 + 0.35, max(tv.max(), nv.max()) + 3, q_label, ha="center", va="bottom", fontsize=cs.PT["value"]); n += 1
    rec.append(pd.DataFrame({"patient": pats, "state": st, "adjacent_pct": tv.values, "tumour_pct": nv.values,
                             "raw_p": test.p, "q_bh": test.q_bh, "BH_family_n": int(test.family_n_tests),
                             "n_paired_patients": int(test.n_patients)}))
    x0 += 1.6
ax.set_xticks([k * 1.6 + 0.35 for k in range(len(show))]); ax.set_xticklabels([s.replace(" monocyte", " mono.") for s in show], rotation=45, ha="right"); ax.set_ylabel("% of myeloid cells (N → T)"); ax.set_ylim(0, 80); cs.style(ax); pg.receipt("F", pd.concat(rec)); pg.count_printed("F", n)

# ---- G pseudotime (monocyte -> TAM) with module score and state composition
axes = pg.tiles("G", 1, 176, 84, 48, ncol=1, nrow=2, left=9.5, right=1.5, top=4, bottom=7.5, gap=1.5); rec = []
for tag, col, mk in [("GSE149614", cs.OI["vermilion"], "o"), ("GSE151530", cs.OI["blue"], "s")]:
    b = pd.read_csv(X / f"{tag}_pseudotime_bins.csv"); axes[0].plot(b.pt_bin, b.TAM_module_median, marker=mk, ms=2.6, color=col, linewidth=cs.LW["line"], label=tag); axes[0].fill_between(b.pt_bin, b.TAM_module_q25, b.TAM_module_q75, color=col, alpha=0.15, linewidth=0); rec.append(b.assign(dataset=tag))
axes[0].set_ylabel("Module\nscore"); axes[0].set_xticks([]); axes[0].legend(loc="lower right", fontsize=cs.PT["legend"]); cs.style(axes[0]); axes[0].spines["bottom"].set_visible(False)
b = pd.read_csv(X / "GSE149614_pseudotime_bins.csv"); bottom = np.zeros(len(b)); n = 0
for st in ["FCN1+ monocyte", "SPP1+ TAM", "C1Q+ TAM", "Kupffer-like"]:
    if st in b.columns: v = b[st].to_numpy() * 100; axes[1].bar(b.pt_bin, v, bottom=bottom, color=ST[st], width=0.85, edgecolor="white", linewidth=0.3); bottom += v
axes[1].set_xlabel("Pseudotime decile (GSE149614; root = FCN1+ monocytes)"); axes[1].set_ylabel("% of cells"); axes[1].set_xticks(range(1, 11)); cs.style(axes[1])
pg.receipt("G", pd.concat(rec)); pg.count_printed("G", 0)

# ---- H ligand-receptor pairs from TAM states to CD8 T cells (prioritized by LIANA)
ax = pg.slot("H", 89, 176, 84, 48, left=30, right=20, top=4, bottom=12); generic = ("HLA-", "B2M", "RPL", "RPS", "CD99", "ITGB2", "ADGRE5", "APP"); rows = []
for tag in ["GSE149614", "GSE151530"]:
    lr = pd.read_csv(X / f"{tag}_liana_cd8_significant.csv"); lr = lr[(lr.target == "CD8 T") & lr.source.isin(["C1Q+ TAM", "SPP1+ TAM", "Kupffer-like"])]
    lr = lr[~lr.ligand_complex.str.startswith(generic) & ~lr.receptor_complex.str.startswith(generic)]; lr["pair"] = lr.ligand_complex + " → " + lr.receptor_complex; lr["dataset"] = tag; rows.append(lr)
lr = pd.concat(rows); top = lr.groupby("pair").magnitude_rank.min().sort_values().head(12).index.tolist(); lr = lr[lr.pair.isin(top)]
cols = [(t, s) for t in ["GSE149614", "GSE151530"] for s in ["C1Q+ TAM", "SPP1+ TAM", "Kupffer-like"] if ((lr.dataset == t) & (lr.source == s)).any()]
for j, (t, s_) in enumerate(cols):
    sub = lr[(lr.dataset == t) & (lr.source == s_)].drop_duplicates("pair").set_index("pair")
    for i, pr in enumerate(top):
        if pr in sub.index: r = sub.loc[pr]; ax.scatter(j, i, s=4 + 16 * min(1, -np.log10(max(r.magnitude_rank, 1e-6)) / 4), color=ST[s_], linewidths=0.30, edgecolors="#969696")
ax.set_xlim(-0.6, len(cols) - 0.4); ax.set_ylim(len(top) - 0.5, -0.5); ax.set_xticks(range(len(cols))); ax.set_xticklabels([s_ for t, s_ in cols], rotation=45, ha="right", fontsize=cs.PT["tick"]); ax.set_yticks(range(len(top))); ax.set_yticklabels([p.replace("_", "/") for p in top], style="italic"); ax.tick_params(length=0, pad=1.5); [sp.set_visible(False) for sp in ax.spines.values()]
from matplotlib.transforms import blended_transform_factory as _btf             # dataset of each column: bracket + name above the columns
_tr = _btf(ax.transData, ax.transAxes); _ah = ax.get_position().height * pg.H
for _tag in dict.fromkeys(t for t, s_ in cols):
    _ix = [k for k, (t, s_) in enumerate(cols) if t == _tag]; _y = 1 + 0.6 / _ah
    ax.plot([min(_ix) - 0.35, max(_ix) + 0.35], [_y, _y], transform=_tr, color=cs.INK, linewidth=cs.LW["thin"], clip_on=False)
    ax.text((min(_ix) + max(_ix)) / 2, _y + 0.4 / _ah, _tag, transform=_tr, ha="center", va="bottom", fontsize=cs.PT["value"])
pg.text_mm(154.2, 181, "LIANA pairs in\nthe top 5% for\nboth magnitude\nand specificity\n\nDot size reflects\nmagnitude rank", size=cs.PT["value"]); pg.receipt("H", lr[["dataset", "source", "target", "pair", "magnitude_rank", "specificity_rank"]]); pg.count_printed("H", 0)
assert len(lr)==25 and lr.pair.nunique()==10 and (lr[['specificity_rank','magnitude_rank']]<0.05).all().all()
pg.export()
for letter in 'ABCDEFGH':
    a=pd.read_csv(Path(__file__).resolve().parents[1]/f"sources/Figure4-{letter}.csv") if letter in 'DEGH' else None
    if a is not None:
        b=pd.read_csv(F/f"receipts/Figure4_{letter}.csv")
        pd.testing.assert_frame_equal(a,b,atol=1e-10,rtol=1e-10,check_dtype=False)
