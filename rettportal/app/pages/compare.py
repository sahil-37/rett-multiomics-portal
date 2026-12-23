import dash
from dash import Input, Output, callback, html

from rettportal import concordance
from rettportal.app import figures, ui
from rettportal.app import queries as q

dash.register_page(__name__, path="/compare", name="RNA vs protein", order=5)


def layout(**_):
    types, days = q.tested_cell_types(), q.timepoints()
    return [
        html.H1("Do RNA and protein change together?"),
        html.P(
            "Each dot is a gene measured in both studies. Dots in the top right and bottom "
            "left change in the same direction.",
            className="lede",
        ),
        html.Div(
            [
                ui.field("RNA cell type", ui.dropdown("cmp-type", types, types[-1]), 300),
                ui.field("Protein timepoint", ui.dropdown("cmp-day", days, days[-1]), 180),
            ],
            className="controls",
        ),
        ui.section(
            "Change in RNA against change in protein",
            html.P(id="cmp-text", className="finding"),
            ui.graph("cmp-scatter"),
            note="The studies used different patients, culture systems and ages, so weak "
            "agreement is expected and is not evidence against either one.",
        ),
    ]


@callback(
    Output("cmp-scatter", "figure"),
    Output("cmp-text", "children"),
    Input("cmp-type", "value"),
    Input("cmp-day", "value"),
)
def show(cell_type, day):
    j = concordance.join_changes(q.rna_de(cell_type), q.protein_de(day)).dropna(
        subset=["log2fc_rna", "log2fc_protein"]
    )
    if j.empty:
        return figures.message("No genes were tested in both."), ""
    s = concordance.summarise(j)
    text = f"{s['n_genes']:,} genes were tested in both. "
    if s["rho"] is not None:
        text += f"The rank correlation of their changes is {s['rho']:.2f}. "
    if s["n_both"]:
        text += (
            f"{s['n_same']} of the {s['n_both']} genes with p < 0.05 in both move the "
            f"same way (p = {s['sign_p']:.2g} against a coin flip)."
        )
    return figures.concordance(j, f"RNA log2FC, {cell_type}", f"Protein log2FC, {day}"), text
