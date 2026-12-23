import dash
from dash import Input, Output, State, callback, dcc, html, no_update

from rettportal.app import figures, ui
from rettportal.app import queries as q

dash.register_page(__name__, path="/gene", name="Gene explorer", order=3)


def layout(symbol: str = "MECP2", **_):
    return [
        html.H1("Gene explorer"),
        html.P(
            "Look up one gene across cell types and across protein timepoints.", className="lede"
        ),
        html.Div(
            ui.field(
                "Gene symbol",
                dcc.Dropdown(
                    id="gene",
                    options=[symbol],
                    value=symbol,
                    clearable=False,
                    placeholder="Type a symbol",
                ),
            ),
            className="controls",
        ),
        ui.section("RNA in single cells", ui.graph("gene-umap")),
        ui.section(
            "RNA per sample and cell type",
            ui.graph("gene-rna"),
            note="Counts are summed over all cells of a type, so each dot is one organoid. The "
            "organoids come from two patients.",
        ),
        ui.section(
            "Protein per sample over differentiation",
            ui.graph("gene-protein"),
            note="Loading and TMT mixture differences are removed. Days 9 and 15 are averaged "
            "because the two labels look swapped in one mixture.",
        ),
        ui.section("Mutant versus control tests", html.Div(id="gene-tests")),
    ]


@callback(Output("gene", "options"), Input("gene", "search_value"), State("gene", "value"))
def suggest(text, current):
    if not text:
        return no_update
    found = q.search_genes(text)
    return found if current in found else [*found, current]


@callback(
    Output("gene-umap", "figure"),
    Output("gene-rna", "figure"),
    Output("gene-protein", "figure"),
    Output("gene-tests", "children"),
    Input("gene", "value"),
)
def show(gene):
    values, rna, prot = q.expression(gene), q.pseudobulk(gene), q.protein_abundance(gene)
    umap = (
        figures.message(f"{gene} was not measured in the RNA data.")
        if values is None
        else figures.umap_expression(q.cells(), values, gene)
    )
    rna_fig = (
        figures.message(f"{gene} was not measured in the RNA data.")
        if rna.empty
        else figures.strip(rna, "cell_type", "log2 counts per million")
    )
    if prot.empty:
        prot_fig = figures.message(f"{gene} was not quantified in the protein data.")
    else:
        # Several UniProt entries can share a gene; show the most complete one.
        best = prot["accession"].value_counts().idxmax()
        prot_fig = figures.strip(
            prot[prot["accession"] == best], "timepoint", f"log2 abundance ({best})"
        )
    tests = q.gene_tests(gene)
    grid = (
        html.P(f"{gene} was too low to test in either dataset.", className="note")
        if tests.empty
        else ui.table(tests, "gene-table", 400)
    )
    return umap, rna_fig, prot_fig, grid
