import dash
from dash import Input, Output, callback, dcc, html

from rettportal.app import figures, ui
from rettportal.app import queries as q

dash.register_page(__name__, path="/differential", name="Mutant vs control", order=4)


def layout(**_):
    types = q.tested_cell_types()
    options = [{"label": f"RNA: {c}", "value": f"rna|{c}"} for c in types] + [
        {"label": f"Protein: {t}", "value": f"protein|{t}"} for t in q.timepoints()
    ]
    return [
        html.H1("Mutant versus control"),
        html.P(
            "RNA is tested on per-sample totals with DESeq2. Protein is tested with a "
            "moderated t-test that adjusts for the TMT mixture.",
            className="lede",
        ),
        html.Div(
            [
                ui.field(
                    "Comparison",
                    dcc.Dropdown(
                        id="de-set",
                        options=options,
                        clearable=False,
                        value=f"rna|{types[-1]}",
                    ),
                    340,
                ),
                ui.field("Adjusted p below", ui.dropdown("de-alpha", [0.01, 0.05, 0.1], 0.05), 150),
                ui.field("Minimum |log2FC|", ui.dropdown("de-fc", [0, 0.25, 0.5, 1], 0), 150),
            ],
            className="controls",
        ),
        ui.section(
            "All tested genes", html.P(id="de-text", className="note"), ui.graph("de-volcano")
        ),
        ui.section("Results table", html.Div(id="de-table")),
    ]


@callback(
    Output("de-volcano", "figure"),
    Output("de-table", "children"),
    Output("de-text", "children"),
    Input("de-set", "value"),
    Input("de-alpha", "value"),
    Input("de-fc", "value"),
)
def show(selection, alpha, min_fc):
    layer, name = selection.split("|", 1)
    d = q.rna_de(name) if layer == "rna" else q.protein_de(name)
    hits = int(((d["padj"] < alpha) & (d["log2fc"].abs() >= min_fc)).sum())
    text = f"{hits:,} of {len(d):,} pass the thresholds."
    if layer == "rna" and len(d):
        text += f" Based on {d['n_ctrl'][0]} control and {d['n_mut'][0]} mutant samples."
    shown = d.drop(columns=["n_ctrl", "n_mut"], errors="ignore")
    return figures.volcano(d, alpha, min_fc), ui.table(shown, "de-grid", 460), text
