"""Diagnostic plots and outcome-blind case selection for step 06."""

import numpy as np
import pandas as pd
import rasterio
from matplotlib import colormaps
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure
from matplotlib.patches import Rectangle
from matplotlib.ticker import MaxNLocator
from rasterio.windows import Window


NAMES = {"idw": "IDW", "ridge": "Ridge", "rf_full": "Random forest", "rf_no_idw": "Forest without IDW"}
COLORS = {"idw": "#24668a", "ridge": "#c15d20", "rf_full": "#28806a", "rf_no_idw": "#82569a"}
MARKERS = {"idw": "o", "ridge": "s", "rf_full": "^", "rf_no_idw": "D"}


def raster_patch(ds, gap, pad):
    side = int(gap.size_cells)
    window = Window(int(gap.col_start)-pad, int(gap.row_start)-pad, side+2*pad, side+2*pad)
    return ds.read(1, window=window, masked=True, boundless=True).filled(np.nan)


def choose_cases(root, gaps, cfg):
    pad = cfg["case_context_cells"]
    candidates = []
    for folder, group in gaps.groupby("raster_dir"):
        with rasterio.open(root / folder / "lst_c.tif") as ds:
            for gap in group.reset_index().itertuples(index=False):
                outer = raster_patch(ds, gap, pad)
                n = int(gap.size_cells)
                outer[pad:pad+n, pad:pad+n] = np.nan
                visible = outer[np.isfinite(outer)]
                share = len(visible) / (outer.size - n*n)
                if share >= cfg["minimum_visible_context_fraction"]:
                    candidates.append(dict(gap_id=gap.gap_id, date=gap.date, size_m=gap.size_m,
                                           valid_fraction=gap.valid_fraction, water_fraction=gap.flagged_water_cells/(n*n),
                                           context_visible_fraction=share, context_sd_c=float(visible.std())))
    pool = pd.DataFrame(candidates)
    if pool.empty:
        raise ValueError("No test gaps have enough visible context for the case maps")

    def closest(frame, column, q):
        if frame.empty:
            raise ValueError(f"No eligible case for {column}")
        distance = (frame[column] - frame[column].quantile(q)).abs()
        return frame.assign(deviation=distance).sort_values(["deviation", "gap_id"]).iloc[0].drop("deviation")

    uniform = pool[(pool.size_m == cfg["uniform_case_size_m"]) & (pool.water_fraction == 0)
                   & (pool.valid_fraction >= cfg["uniform_minimum_target_fraction"])]
    first = closest(uniform, "context_sd_c", cfg["uniform_context_sd_quantile"]).to_dict()
    water = pool[(pool.size_m == cfg["water_case_size_m"]) & (pool.water_fraction > 0) & (pool.date != first["date"])]
    second = closest(water, "water_fraction", cfg["water_fraction_quantile"]).to_dict()
    return pd.DataFrame([dict(case="uniform_context", eligible_cases=len(uniform), **first),
                         dict(case="water_edge", eligible_cases=len(water), **second)])


def distance_plot(table, labels, path):
    fig = Figure(figsize=(12.2, 7.2), layout="constrained")
    FigureCanvasAgg(fig)
    axes = fig.subplots(2, 2, sharex="col", sharey="row", gridspec_kw={"height_ratios": [2.2, 1]})
    for j, size in enumerate(sorted(table.size_m.unique())):
        part = table[table.size_m == size]
        positions = np.arange(len(labels))
        coverage = []
        for model, name in NAMES.items():
            data = part[part.model == model].set_index("group").reindex(labels)
            axes[0, j].plot(positions, data.mae_c, color=COLORS[model], marker=MARKERS[model],
                            markersize=5, label=name, linewidth=1.8)
            coverage.append(data.coverage.to_numpy(dtype=float)*100)
        ax = axes[1, j]
        if all(np.allclose(coverage[0], x, equal_nan=True) for x in coverage[1:]):
            ax.plot(positions, coverage[0], "o-", color="#445665", label="All four methods")
        else:
            for (model, name), values in zip(NAMES.items(), coverage, strict=True):
                ax.plot(positions, values, color=COLORS[model], marker=MARKERS[model], label=name)
        axes[0, j].set_title(f"{size} m square gaps", loc="left", weight="bold")
        ax.set_xticks(positions, [f"{label}\n{int(count):,} / {int(days)}" for label, count, days in
                                 zip(labels, data.targets, data.dates_with_targets, strict=True)], fontsize=8)
        ax.set_xlabel("Nearest visible land (m)\nTargets / dates per bin", fontsize=9)
        ax.set_ylim(-4, 107)
        ax.legend(loc="lower left", frameon=False, fontsize=8)
        for a in axes[:, j]:
            a.spines[["top", "right"]].set_visible(False)
            a.grid(axis="y", alpha=.22)
            a.tick_params(length=3)
    max_mae = table.mae_c.max()
    axes[0, 0].set_ylim(0, max(0.1, float(max_mae) * 1.08) if np.isfinite(max_mae) else 1)
    axes[0, 0].set_ylabel("Date-mean MAE (°C)")
    axes[1, 0].set_ylabel("Date-mean coverage (%)")
    axes[0, 0].legend(frameon=False, fontsize=8, loc="best")
    fig.suptitle("Reconstruction error and coverage by distance to visible land", weight="bold")
    fig.savefig(path, dpi=165)


def paired_plot(paired, path):
    fig = Figure(figsize=(8.6, 4.4), layout="constrained")
    FigureCanvasAgg(fig)
    ax = fig.subplots()
    models = ["ridge", "rf_full", "rf_no_idw"]
    days = sorted(paired.date.unique())
    ax.axhline(0, color="#425466", lw=1)
    for i, model in enumerate(models):
        data = paired[(paired.model == model) & (paired.reference == "idw")].set_index("date").loc[days]
        ax.scatter(np.arange(len(days)) + .14*(i-1), data.delta_mae_c, color=COLORS[model],
                   marker=MARKERS[model], s=45, label=NAMES[model], zorder=3)
    ax.set_xticks(range(len(days)), days)
    ax.set_xlim(-.45, len(days)-.55)
    ax.set_ylabel("MAE difference from IDW (°C)")
    ax.set_title("Error differences on the same held-out dates", loc="left", weight="bold")
    ax.set_xlabel("Negative values favour the displayed model")
    ax.spines[["top","right"]].set_visible(False)
    ax.grid(axis="y", alpha=.2)
    ax.legend(frameon=False, fontsize=9)
    fig.savefig(path, dpi=165)


def case_maps(root, gaps, cases, pixels, cfg, out):
    pad = cfg["case_context_cells"]
    roles = {"uniform_context": "Low-variability surroundings", "water_edge": "Gap containing flagged water"}
    for case in cases.itertuples():
        gap = gaps.loc[case.gap_id]
        sub = pixels[pixels.gap_id == case.gap_id]
        n = int(gap.size_cells)
        with rasterio.open(root / gap.raster_dir / "lst_c.tif") as ds:
            original = raster_patch(ds, gap, pad)
            cell = ds.res[0]
        rows = sub.row.to_numpy() - gap.row_start + pad
        cols = sub.col.to_numpy() - gap.col_start + pad
        if not np.array_equal(original[rows, cols], sub.y_lst_c.to_numpy()):
            raise ValueError(f"Case labels do not match step-02 reference: {case.gap_id}")
        masked = original.copy()
        masked[pad:pad+n, pad:pad+n] = np.nan
        models = cfg["case_models"]
        temps = np.concatenate([original.ravel(), *[sub[f"pred_{m}_c"].to_numpy() for m in models]])
        vmin, vmax = np.nanmin(temps), np.nanmax(temps)
        errors = np.abs(sub[[f"error_{m}_c" for m in models]].to_numpy())
        emax = max(0.1, float(errors[np.isfinite(errors)].max(initial=0)))
        sides = (-pad*cell, (pad+n)*cell, -pad*cell, (pad+n)*cell)
        for m in models:
            filled = masked.copy()
            filled[rows, cols] = sub[f"pred_{m}_c"]
            error = np.full(original.shape, np.nan)
            error[rows, cols] = sub[f"error_{m}_c"].abs()
            fig = Figure(figsize=(12.4, 4.0), layout="constrained")
            FigureCanvasAgg(fig)
            grid = fig.add_gridspec(2, 4, height_ratios=[14, 1])
            for j, (arr, title) in enumerate(zip((original, masked, filled, error),
                    ("Reference LST", "Whole square masked", f"{NAMES[m]} reconstruction", "Absolute error"), strict=True)):
                ax = fig.add_subplot(grid[0, j])
                cm = colormaps["inferno" if j < 3 else "Blues"].with_extremes(bad="#dadde0")
                im = ax.imshow(arr, origin="upper", extent=sides, interpolation="nearest", cmap=cm,
                               vmin=vmin if j < 3 else 0, vmax=vmax if j < 3 else emax)
                ax.add_patch(Rectangle((0,0), n*cell, n*cell, fill=False, ec="#17b6ba", lw=1.3))
                ax.set_title(title, fontsize=10)
                ax.set_xticks([0, n*cell], ["0", f"{n*cell:g} m"])
                ax.set_yticks([])
                ax.tick_params(labelsize=8, length=2)
                if j in (2,3):
                    cb = fig.colorbar(im, cax=fig.add_subplot(grid[1, :3] if j==2 else grid[1, 3]),
                                      orientation="horizontal")
                    cb.set_label("Land surface temperature (°C)" if j==2 else "Absolute error (°C)", fontsize=9)
                    cb.locator = MaxNLocator(5)
                    cb.update_ticks()
            fig.suptitle(f"{roles[case.case]}   |   {case.date}   ·   {int(gap.size_m)} m gap   ·   "
                         f"{len(sub)} targets\nGray = no value shown    ·    Outline = artificial gap",
                         fontsize=12, weight="bold")
            fig.savefig(out / f"case_{case.case}_{m}.png", dpi=160)
