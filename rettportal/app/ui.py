import dash_ag_grid as dag
import pandas as pd
from dash import dcc, html

GRAPH = {"displaylogo": False, "modeBarButtonsToRemove": ["lasso2d", "select2d", "autoScale2d"]}


def graph(id_: str) -> dcc.Loading:
    return dcc.Loading(dcc.Graph(id=id_, config=GRAPH), type="dot", color="#666666", delay_show=300)


def section(title: str, *children, note: str | None = None) -> html.Section:
    head = [html.H2(title)] + ([html.P(note, className="note")] if note else [])
    return html.Section([*head, *children])


def field(label: str, control, width: int = 260) -> html.Div:
    return html.Div(
        [html.Label(label, htmlFor=control.id), control], className="field", style={"width": width}
    )


def dropdown(id_: str, options: list[str], value: str | None, **kw) -> dcc.Dropdown:
    return dcc.Dropdown(id=id_, options=options, value=value, clearable=False, **kw)


_NUMBER = {
    "log2fc": "d3.format('.2f')(params.value)",
    "base_mean": "d3.format(',.0f')(params.value)",
    "pvalue": "d3.format('.1e')(params.value)",
    "padj": "d3.format('.1e')(params.value)",
}
_NAMES = {
    "log2fc": "log2FC",
    "pvalue": "p-value",
    "padj": "Adjusted p",
    "base_mean": "Mean count",
    "gene": "Gene",
    "accession": "UniProt",
    "layer": "Layer",
    "context": "Cell type or day",
}


def table(d: pd.DataFrame, id_: str, height: int = 420) -> dag.AgGrid:
    cols = [
        {
            "field": c,
            "headerName": _NAMES.get(c, c),
            **(
                {
                    "valueFormatter": {"function": f"params.value == null ? '' : {_NUMBER[c]}"},
                    "type": "rightAligned",
                    "filter": "agNumberColumnFilter",
                }
                if c in _NUMBER
                else {}
            ),
        }
        for c in d.columns
    ]
    return dag.AgGrid(
        id=id_,
        columnDefs=cols,
        rowData=d.astype(object).where(d.notna(), None).to_dict("records"),
        defaultColDef={"sortable": True, "filter": True, "flex": 1, "minWidth": 90},
        dashGridOptions={"rowHeight": 32, "headerHeight": 36},
        style={"height": height, "width": "100%"},
    )
