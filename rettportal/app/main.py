"""Dash entry point. Run with ``python -m rettportal.app.main`` or gunicorn."""

import os
from pathlib import Path

import dash
from dash import dcc, html

HERE = Path(__file__).parent
app = dash.Dash(
    __name__,
    use_pages=True,
    pages_folder=str(HERE / "pages"),
    assets_folder=str(HERE / "assets"),
    title="Rett multi-omics portal",
)
server = app.server


@server.get("/healthz")
def healthz():
    from rettportal.app import queries

    return {"status": "ok", "datasets": len(queries.datasets())}


def layout():
    pages = sorted(dash.page_registry.values(), key=lambda p: p["order"])
    return html.Div(
        [
            html.Header(
                [
                    html.Strong("Rett multi-omics portal"),
                    html.Nav([dcc.Link(p["name"], href=p["path"]) for p in pages]),
                ]
            ),
            html.Main(dash.page_container),
        ]
    )


app.layout = layout

if __name__ == "__main__":
    app.run(host="127.0.0.1", port=int(os.environ.get("PORT", "8050")))
