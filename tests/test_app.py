import numpy as np
import pytest

pytestmark = pytest.mark.usefixtures("database")


@pytest.fixture(scope="module")
def pages():
    from rettportal.app import main

    return main


def test_expression_vector_lines_up_with_cells(pages):
    from rettportal.app import queries as q

    v, c = q.expression("SATB2"), q.cells()
    assert len(v) == len(c) and (np.diff(c["cell_id"]) == 1).all()
    upper = (c["cell_type"] == "Upper-layer neurons").to_numpy()
    assert v[upper].mean() > 5 * v[~upper].mean()


def test_every_stored_value_survives_the_load(pages):
    from rettportal.app import queries as q
    from tests import synthetic

    counts = synthetic.single_cell(80)
    gene = counts[:, "UPGENE"].X.toarray().ravel()
    assert (q.expression("UPGENE") > 0).sum() == (gene > 0).sum()
    frame = q._frame("SELECT sum(cardinality(cell_ids)) AS n FROM gene_expression")
    kept = np.asarray((counts.X > 0).sum(axis=0)).ravel() >= 10
    assert frame["n"][0] == counts[:, kept].X.nnz


def test_gene_search_is_prefix_only_and_escapes_wildcards(pages):
    from rettportal.app import queries as q

    assert "MECP2" in q.search_genes("mec")
    assert q.search_genes("%") == [] and q.search_genes("_") == []
    assert q.expression("'; DROP TABLE gene; --") is None


def test_connections_are_read_only(pages):
    import psycopg

    from rettportal.app import queries as q

    with pytest.raises(psycopg.errors.ReadOnlySqlTransaction), q._pool().connection() as conn:
        conn.execute("DELETE FROM protein_de")


def test_every_page_renders(pages):
    client = pages.server.test_client()
    assert client.get("/healthz").json == {"status": "ok", "datasets": 2}
    import dash

    for page in dash.page_registry.values():
        layout = page["layout"]
        assert layout() if callable(layout) else layout


def test_callbacks(pages):
    from rettportal.app import queries as q
    from rettportal.app.pages import cells, compare, differential, gene

    assert len(cells.umap(q.cell_types()[0]).data) == 2
    assert len(cells.share(None).data) == 2
    for g in ("MECP2", "SATB2", "NOT-A-GENE"):
        assert len(gene.show(g)) == 4
    for s in (f"rna|{q.tested_cell_types()[0]}", f"protein|{q.timepoints()[-1]}"):
        assert "pass the thresholds" in differential.show(s, 0.05, 0)[2]
    assert "tested in both" in compare.show(q.tested_cell_types()[0], q.timepoints()[-1])[1]


def test_filter_page_follows_the_gene_the_type_and_the_region(pages):
    from rettportal.app import queries as q
    from rettportal.app.pages import filter as page

    c = q.cells()
    everything = {"x": [-1e3, 1e3, 1e3, -1e3], "y": [-1e3, -1e3, 1e3, 1e3]}
    whole = page.summarise("SATB2", 0.5, page.EVERY, None)[0]
    assert page.summarise("SATB2", 0.5, page.EVERY, everything)[0] == whole.replace(
        "on the map", "in the region"
    )
    upper = page.summarise("SATB2", 0, "Upper-layer neurons", None)[0]
    assert f"of {(c['cell_type'] == 'Upper-layer neurons').sum():,} cells" in upper
    nothing = {"x": [900, 901, 901], "y": [900, 900, 901]}
    assert page.summarise("SATB2", 0, page.EVERY, nothing)[0].startswith("0 of 0 cells")
    for colour in (page.LEVEL, page.CONDITION):
        fig = page.draw("SATB2", 0.5, page.EVERY, colour)
        assert sum(len(t.x) for t in fig.data if t.type == "scattergl") == len(c)
