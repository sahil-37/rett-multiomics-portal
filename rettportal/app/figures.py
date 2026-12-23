"""Plotly figures. Colours follow genotype everywhere and are never reused."""

import numpy as np
import pandas as pd
import plotly.graph_objects as go
from plotly.subplots import make_subplots

INK, MUTED, GRID, FAINT = "#191919", "#666666", "#e6e6e6", "#d4d4d4"
GENOTYPE = {"CTRL": "#257de0", "MUT": "#f47230"}
LABEL = {"CTRL": "Control", "MUT": "MECP2 mutant"}
SEQUENTIAL = ["#e4e4e4", "#b6d5f8", "#84b9f3", "#338ced", "#1b64be", "#0e3d7e"]


def _style(fig: go.Figure, height: int, **layout) -> go.Figure:
    fig.update_layout(
        height=height,
        paper_bgcolor="white",
        plot_bgcolor="white",
        font={"family": "system-ui, sans-serif", "size": 13, "color": INK},
        margin={"l": 60, "r": 20, "t": 40, "b": 50},
        hoverlabel={"bgcolor": "white"},
        legend={
            "orientation": "h",
            "y": 1.02,
            "yanchor": "bottom",
            "x": 0,
            "itemsizing": "constant",
        },
        **layout,
    )
    fig.update_xaxes(gridcolor=GRID, zeroline=False, linecolor=GRID, title_font_color=MUTED)
    fig.update_yaxes(gridcolor=GRID, zeroline=False, linecolor=GRID, title_font_color=MUTED)
    return fig


def message(text: str, height: int = 260) -> go.Figure:
    fig = _style(go.Figure(), height)
    fig.update_xaxes(visible=False).update_yaxes(visible=False)
    return fig.add_annotation(
        text=text,
        showarrow=False,
        font={"color": MUTED, "size": 14},
        xref="paper",
        yref="paper",
        x=0.5,
        y=0.5,
    )


def _umap_axes(fig: go.Figure) -> go.Figure:
    fig.update_xaxes(visible=False)
    return fig.update_yaxes(visible=False)


def umap_types(cells: pd.DataFrame, highlight: str | None) -> go.Figure:
    """Cell types are named on the map; colour only marks the chosen one.

    Eight or more hues in one scatter cannot all be told apart, so labels
    carry identity.
    """
    fig = go.Figure()
    chosen = cells["cell_type"] == highlight
    for mask, colour, size in ((~chosen, FAINT, 3), (chosen, "#6a4ce2", 4)):
        d = cells[mask]
        fig.add_scattergl(
            x=d["umap_1"],
            y=d["umap_2"],
            mode="markers",
            showlegend=False,
            marker={"size": size, "color": colour, "opacity": 0.7},
            customdata=d[["cell_type", "sample"]],
            hovertemplate="%{customdata[0]}<br>%{customdata[1]}<extra></extra>",
        )
    for name, d in cells.groupby("cell_type"):
        fig.add_annotation(
            x=d["umap_1"].median(),
            y=d["umap_2"].median(),
            text=name,
            showarrow=False,
            font={"size": 12, "color": INK},
            bgcolor="rgba(255,255,255,0.8)",
        )
    return _umap_axes(_style(fig, 520))


def umap_expression(cells: pd.DataFrame, values: np.ndarray, gene: str) -> go.Figure:
    """Control and mutant cells side by side on one colour scale."""
    top = float(np.percentile(values[values > 0], 99)) if (values > 0).any() else 1.0
    titles = [f"{LABEL[g]} ({(cells['genotype'] == g).sum():,} cells)" for g in GENOTYPE]
    fig = make_subplots(
        1, 2, subplot_titles=titles, shared_xaxes=True, shared_yaxes=True, horizontal_spacing=0.02
    )
    for i, g in enumerate(GENOTYPE, 1):
        idx = np.flatnonzero((cells["genotype"] == g).to_numpy())
        idx = idx[np.argsort(values[idx], kind="stable")]  # expressing cells drawn on top
        d = cells.iloc[idx]
        fig.add_scattergl(
            row=1,
            col=i,
            x=d["umap_1"],
            y=d["umap_2"],
            mode="markers",
            showlegend=False,
            marker={"size": 3, "color": values[idx], "coloraxis": "coloraxis"},
            customdata=d["cell_type"],
            hovertemplate="%{customdata}<br>%{marker.color:.2f}<extra></extra>",
        )
    _style(
        fig,
        420,
        coloraxis={
            "colorscale": SEQUENTIAL,
            "cmin": 0,
            "cmax": top,
            "colorbar": {"title": f"{gene}<br>log norm.", "thickness": 12},
        },
    )
    return _umap_axes(fig)


def umap_filter(
    cells: pd.DataFrame, values: np.ndarray, passing: np.ndarray, gene: str, by_genotype: bool
) -> go.Figure:
    """Cells that pass are coloured by gene level or genotype; the rest stay grey."""
    fig = go.Figure()

    def add(mask, name=None, **marker):
        d = cells[mask]
        fig.add_scattergl(
            x=d["umap_1"],
            y=d["umap_2"],
            mode="markers",
            marker={"size": 4} | marker,
            name=name,
            showlegend=name is not None,
            customdata=d[["cell_type", "sample"]],
            hovertemplate="%{customdata[0]}<br>%{customdata[1]}<extra></extra>",
            unselected={"marker": {"opacity": 0.25}},
        )

    add(~passing, size=3, color=FAINT)
    if by_genotype:
        # One trace holds both groups, so neither group hides the other.
        colours = cells.loc[passing, "genotype"].map(GENOTYPE)
        add(passing, color=colours, opacity=0.6)
        for g, colour in GENOTYPE.items():
            fig.add_scatter(
                x=[None],
                y=[None],
                mode="markers",
                name=LABEL[g],
                marker={"size": 9, "color": colour},
            )
    else:
        top = float(np.percentile(values[values > 0], 99)) if (values > 0).any() else 1.0
        bar = {"title": f"{gene}<br>log norm.", "thickness": 12}
        add(
            passing,
            color=values[passing],
            colorscale=SEQUENTIAL[1:],
            cmin=0,
            cmax=top,
            colorbar=bar,
        )
    for name, d in cells.groupby("cell_type"):
        fig.add_annotation(
            x=d["umap_1"].median(),
            y=d["umap_2"].median(),
            text=name,
            showarrow=False,
            font={"size": 11, "color": INK},
            bgcolor="rgba(255,255,255,0.75)",
        )
    # A constant uirevision keeps zoom and the drawn region when filters change.
    _style(fig, 540, dragmode="lasso", uirevision="map")
    return _umap_axes(fig)


def strip(d: pd.DataFrame, by: str, y_title: str, tickformat: str | None = None) -> go.Figure:
    """One dot per sample with a bar at the group mean, control beside mutant."""
    order = sorted(d[by].unique())
    fig = go.Figure()
    for k, g in enumerate(GENOTYPE):
        s = d[d["genotype"] == g]
        x = s[by].map({c: i for i, c in enumerate(order)}) + (-0.17 if k == 0 else 0.17)
        spread = s.groupby(by).cumcount() - (s.groupby(by)["value"].transform("size") - 1) / 2
        fig.add_scatter(
            x=x + spread * 0.035,
            y=s["value"],
            mode="markers",
            name=LABEL[g],
            marker={"size": 9, "color": GENOTYPE[g], "line": {"width": 1, "color": "white"}},
            customdata=s["sample"],
            hovertemplate="%{customdata}<br>%{y:.3~f}<extra></extra>",
        )
        for c, v in s.groupby(by)["value"].mean().items():
            at = order.index(c) + (-0.17 if k == 0 else 0.17)
            fig.add_shape(
                type="line",
                x0=at - 0.13,
                x1=at + 0.13,
                y0=v,
                y1=v,
                line={"color": INK, "width": 1.5},
            )
    _style(fig, 380)
    fig.update_xaxes(
        tickvals=list(range(len(order))),
        showgrid=False,
        ticktext=[c.replace(" ", "<br>", 1) for c in order],
    )
    return fig.update_yaxes(title=y_title, tickformat=tickformat)


def volcano(d: pd.DataFrame, alpha: float, min_fc: float) -> go.Figure:
    d = d.dropna(subset=["pvalue", "log2fc"]).copy()
    if d.empty:
        return message("No test results for this selection.")
    d["y"] = -np.log10(d["pvalue"].clip(lower=1e-300))
    hit = (d["padj"] < alpha) & (d["log2fc"].abs() >= min_fc)
    groups = (
        (~hit, "Not significant", FAINT, 5),
        (hit & (d["log2fc"] < 0), "Lower in mutant", "#257de0", 8),
        (hit & (d["log2fc"] > 0), "Higher in mutant", "#ec4647", 8),
    )
    fig = go.Figure()
    for mask, name, colour, size in groups:
        s = d[mask]
        fig.add_scattergl(
            x=s["log2fc"],
            y=s["y"],
            mode="markers",
            name=f"{name} ({len(s):,})",
            marker={"size": size, "color": colour},
            customdata=s["gene"].fillna("no gene symbol"),
            hovertemplate="%{customdata}<br>log2FC %{x:.2f}<br>-log10 p %{y:.1f}<extra></extra>",
        )
    label = pd.concat([d[hit].head(8), d[d["gene"] == "MECP2"]]).drop_duplicates()
    for r in label.dropna(subset=["gene"]).itertuples():
        fig.add_annotation(
            x=r.log2fc, y=r.y, text=r.gene, showarrow=False, yshift=11, font={"size": 11}
        )
    _style(fig, 480)
    fig.update_xaxes(title="log2 fold change, mutant over control")
    return fig.update_yaxes(title="-log10 p-value")


def concordance(j: pd.DataFrame, x_title: str, y_title: str, alpha: float = 0.05) -> go.Figure:
    both = (j["pvalue_rna"] < alpha) & (j["pvalue_protein"] < alpha)
    fig = go.Figure()
    for mask, name, colour, size in (
        (~both, "Other genes", FAINT, 5),
        (both, f"p < {alpha} in both", "#6a4ce2", 8),
    ):
        s = j[mask]
        fig.add_scattergl(
            x=s["log2fc_rna"],
            y=s["log2fc_protein"],
            mode="markers",
            name=f"{name} ({len(s):,})",
            marker={"size": size, "color": colour},
            customdata=s["gene"],
            hovertemplate="%{customdata}<br>RNA %{x:.2f}<br>Protein %{y:.2f}<extra></extra>",
        )
    label = pd.concat([j[both].sort_values("pvalue_protein").head(8), j[j["gene"] == "MECP2"]])
    for r in label.drop_duplicates("gene").itertuples():
        fig.add_annotation(
            x=r.log2fc_rna,
            y=r.log2fc_protein,
            text=r.gene,
            showarrow=False,
            yshift=11,
            font={"size": 11},
        )
    fig.add_hline(y=0, line_color=MUTED, line_width=1)
    fig.add_vline(x=0, line_color=MUTED, line_width=1)
    _style(fig, 520)
    fig.update_xaxes(title=x_title)
    return fig.update_yaxes(title=y_title)
