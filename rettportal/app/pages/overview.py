import dash
from dash import html

from rettportal.app import queries as q
from rettportal.app import ui

dash.register_page(__name__, path="/", name="Overview", order=0)


def layout(**_):
    s, ds = q.samples(), q.datasets()
    rna = s[s["cells_kept"].notna()]
    tiles = [
        (f"{len(q.cells()):,}", "cells after quality control"),
        (f"{len(rna)}", "organoids, from two patients"),
        (f"{len(s) - len(rna)}", "protein profiles, from one patient"),
        (f"{len(q.cell_types())}", "cell types"),
    ]
    qc = rna[["name", "line", "genotype", "timepoint", "cells_raw", "cells_kept"]].rename(
        columns={
            "name": "Sample",
            "line": "Line",
            "genotype": "Genotype",
            "timepoint": "Age",
            "cells_raw": "Cells before QC",
            "cells_kept": "Cells kept",
        }
    )
    return [
        html.H1("What changes in human neural cells when MECP2 is mutated?"),
        html.P(
            "Rett syndrome is caused mainly by mutations in one gene, MECP2. This portal "
            "puts public single-cell RNA and protein measurements of patient-derived cells "
            "side by side with matched controls.",
            className="lede",
        ),
        html.Div(
            [html.Div([html.B(v), html.Span(t)], className="tile") for v, t in tiles],
            className="tiles",
        ),
        ui.section(
            "Data sources",
            *[
                html.P(
                    [
                        html.A(r.dataset_id, href=r.url, target="_blank"),
                        f" ({r.modality}). {r.title}. {r.model_system}",
                    ]
                )
                for r in ds.itertuples()
            ],
            note="The two studies used different patients, culture systems and ages. The portal "
            "compares the direction of change between them and never merges their values.",
        ),
        ui.section("Cells kept per sample", ui.table(qc, "qc-table", 380)),
    ]
