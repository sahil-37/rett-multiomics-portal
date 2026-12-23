"""Linked views: a gene threshold and a drawn region both narrow the same set of cells."""

import dash
from dash import Input, Output, State, callback, clientside_callback, dcc, html, no_update

from rettportal.app import figures, selection, ui
from rettportal.app import queries as q

dash.register_page(__name__, path="/filter", name="Filter cells", order=2)

EVERY = "All cell types"
LEVEL, CONDITION = "Gene level", "Condition"


def layout(**_):
    return [
        html.H1("Filter cells"),
        html.P(
            "Pick a gene and a minimum level, then draw around cells on the map. The count and "
            "the chart below follow both choices.",
            className="lede",
        ),
        html.Div(
            [
                ui.field(
                    "Gene symbol",
                    dcc.Dropdown(id="flt-gene", options=["SATB2"], value="SATB2", clearable=False),
                ),
                ui.field(
                    "Minimum level (log normalised)",
                    dcc.Slider(
                        id="flt-min",
                        min=0,
                        max=4,
                        step=0.1,
                        value=0.5,
                        marks={i: str(i) for i in range(5)},
                        tooltip={"placement": "bottom"},
                    ),
                    320,
                ),
                ui.field("Colour by", ui.dropdown("flt-colour", [LEVEL, CONDITION], LEVEL), 160),
                ui.field("Cell type", ui.dropdown("flt-type", [EVERY, *q.cell_types()], EVERY)),
            ],
            className="controls",
        ),
        ui.section(
            "Cells on the map",
            html.P(id="flt-text", className="finding"),
            dcc.Graph(id="flt-umap", config=ui.GRAPH | {"modeBarButtonsToRemove": []}),
            note="Drag to draw a region. Double-click the map to clear it.",
        ),
        ui.section(
            "Share of cells at or above the minimum",
            ui.graph("flt-share"),
            note="One dot per sample, counting only cells inside the region and the chosen "
            "cell type. Groups with fewer than 20 cells in a sample are left out.",
        ),
        dcc.Store(id="flt-region"),
    ]


# A drawn region can hold tens of thousands of cells. Only its outline goes to
# the server, which works out the cells itself.
clientside_callback(
    """(s) => s && s.lassoPoints ? {x: s.lassoPoints.x, y: s.lassoPoints.y}
        : s && s.range ? {x: [s.range.x[0], s.range.x[1], s.range.x[1], s.range.x[0]],
                          y: [s.range.y[0], s.range.y[0], s.range.y[1], s.range.y[1]]}
        : null""",
    Output("flt-region", "data"),
    Input("flt-umap", "selectedData"),
)


@callback(
    Output("flt-gene", "options"), Input("flt-gene", "search_value"), State("flt-gene", "value")
)
def suggest(text, current):
    if not text:
        return no_update
    found = q.search_genes(text)
    return found if current in found else [*found, current]


@callback(
    Output("flt-umap", "figure"),
    Input("flt-gene", "value"),
    Input("flt-min", "value"),
    Input("flt-type", "value"),
    Input("flt-colour", "value"),
)
def draw(gene, minimum, cell_type, colour):
    values = q.expression(gene)
    if values is None:
        return figures.message(f"{gene} was not measured in the RNA data.")
    cells = q.cells()
    chosen = selection.of_type(cells, None if cell_type == EVERY else cell_type)
    passing = chosen & selection.at_least(values, minimum)
    return figures.umap_filter(cells, values, passing, gene, colour == CONDITION)


@callback(
    Output("flt-text", "children"),
    Output("flt-share", "figure"),
    Input("flt-gene", "value"),
    Input("flt-min", "value"),
    Input("flt-type", "value"),
    Input("flt-region", "data"),
)
def summarise(gene, minimum, cell_type, region):
    values = q.expression(gene)
    if values is None:
        return "", figures.message(f"{gene} was not measured in the RNA data.")
    cells = q.cells()
    pool = selection.of_type(cells, None if cell_type == EVERY else cell_type)
    if region:
        pool &= selection.inside(cells[["umap_1", "umap_2"]].to_numpy(), region)
    n, passing = int(pool.sum()), int((pool & selection.at_least(values, minimum)).sum())
    where = "in the region" if region else "on the map"
    level = "any detected" if minimum == 0 else f"{minimum:g} or more"
    text = f"{passing:,} of {n:,} cells {where} have {level} {gene}"
    text += f" ({passing / n:.0%})." if n else "."
    share = selection.share_passing(cells, pool, selection.at_least(values, minimum))
    if share.empty:
        return text, figures.message("Too few cells in this selection to compare samples.")
    return text, figures.strip(share, "cell_type", f"Cells with {gene}", ".0%")
