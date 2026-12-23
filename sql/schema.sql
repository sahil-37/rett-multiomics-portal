-- Results are written once by the pipeline and only read by the app.
DROP TABLE IF EXISTS protein_de, protein_abundance, protein, rna_de, rna_pseudobulk,
    gene_expression, cell, cluster_score, gene, sample, dataset CASCADE;

CREATE TABLE dataset (
    dataset_id   text PRIMARY KEY,          -- public accession, e.g. GSE297594
    modality     text NOT NULL CHECK (modality IN ('scRNA-seq', 'proteomics')),
    title        text NOT NULL,
    model_system text NOT NULL,
    url          text NOT NULL
);

CREATE TABLE sample (
    sample_id  integer GENERATED ALWAYS AS IDENTITY PRIMARY KEY,
    dataset_id text NOT NULL REFERENCES dataset,
    name       text NOT NULL,
    line       text NOT NULL,
    genotype   text NOT NULL CHECK (genotype IN ('CTRL', 'MUT')),
    timepoint  text NOT NULL,
    batch      text NOT NULL,
    cells_raw  integer,
    cells_kept integer,
    UNIQUE (dataset_id, name)
);

-- The shared key between the two modalities.
CREATE TABLE gene (
    gene_id integer PRIMARY KEY,
    symbol  text NOT NULL UNIQUE
);
CREATE INDEX gene_symbol_prefix ON gene (upper(symbol) text_pattern_ops);

CREATE TABLE cell (
    cell_id   integer PRIMARY KEY,          -- 0-based; the position used in gene_expression
    sample_id integer NOT NULL REFERENCES sample,
    cluster   text NOT NULL,
    cell_type text NOT NULL,
    umap_1    real NOT NULL,
    umap_2    real NOT NULL,
    n_genes   integer NOT NULL,
    pct_mt    real NOT NULL
);

CREATE TABLE cluster_score (
    cluster  text NOT NULL,
    marker_set text NOT NULL,
    score    real NOT NULL,
    PRIMARY KEY (cluster, marker_set)
);

-- A cell-by-gene table would need a row for every non-zero count (tens of
-- millions). The app always asks for one gene across all cells, so each gene
-- is one row holding its non-zero cells and values: one index lookup per plot.
CREATE TABLE gene_expression (
    gene_id  integer PRIMARY KEY REFERENCES gene,
    cell_ids integer[] NOT NULL,
    lognorm  real[] NOT NULL,
    CHECK (cardinality(cell_ids) = cardinality(lognorm))
);

CREATE TABLE rna_pseudobulk (
    gene_id   integer NOT NULL REFERENCES gene,
    cell_type text NOT NULL,
    sample_id integer NOT NULL REFERENCES sample,
    log2_cpm  real NOT NULL,
    PRIMARY KEY (gene_id, cell_type, sample_id)
);

CREATE TABLE rna_de (
    cell_type text NOT NULL,
    gene_id   integer NOT NULL REFERENCES gene,
    base_mean real, log2fc real, se real, stat real,
    pvalue    double precision, padj double precision,
    n_ctrl    integer NOT NULL, n_mut integer NOT NULL,
    PRIMARY KEY (cell_type, gene_id)
);
CREATE INDEX rna_de_gene ON rna_de (gene_id);

CREATE TABLE protein (
    protein_id integer PRIMARY KEY,
    accession  text NOT NULL UNIQUE,        -- UniProt
    gene_id    integer REFERENCES gene
);
CREATE INDEX protein_gene ON protein (gene_id);

CREATE TABLE protein_abundance (
    protein_id integer NOT NULL REFERENCES protein,
    sample_id  integer NOT NULL REFERENCES sample,
    log2_abundance real NOT NULL,
    PRIMARY KEY (protein_id, sample_id)
);

CREATE TABLE protein_de (
    timepoint  text NOT NULL,
    protein_id integer NOT NULL REFERENCES protein,
    log2fc real, stat real,
    pvalue double precision, padj double precision,
    PRIMARY KEY (timepoint, protein_id)
);
CREATE INDEX protein_de_protein ON protein_de (protein_id);
