import dash
from dash import Input, Output, callback, html

from rettportal.app import figures, ui
from rettportal.app import queries as q

dash.register_page(__name__, path="/cells", name="Cell types", order=1)


def layout(**_):
    types = q.cell_types()
    return [
        html.H1("Cell types"),
        html.P(
            "Cells are grouped by overall expression, then each group is named by the "
            "marker genes it expresses most specifically.",
            className="lede",
        ),
        html.Div(
            ui.field("Highlight a cell type", ui.dropdown("cells-type", types, types[-1])),
            className="controls",
        ),
        ui.section(
            "Map of all cells",
            ui.graph("cells-umap"),
            note="Nearby cells have similar expression. Distances between far-apart "
            "groups carry no meaning.",
        ),
        ui.section(
            "Share of each sample's cells",
            ui.graph("cells-share"),
            note="One dot per sample, with a bar at the mean.",
        ),
    ]


@callback(Output("cells-umap", "figure"), Input("cells-type", "value"))
def umap(cell_type):
    return figures.umap_types(q.cells(), cell_type)


@callback(Output("cells-share", "figure"), Input("cells-type", "id"))
def share(_):
    c = q.cells()
    n = c.groupby("sample")["cell_type"].value_counts(normalize=True).unstack(fill_value=0)
    d = n.stack().rename("value").reset_index()
    d["genotype"] = d["sample"].map(c.drop_duplicates("sample").set_index("sample")["genotype"])
    return figures.strip(d, "cell_type", "Share of cells", ".0%")
