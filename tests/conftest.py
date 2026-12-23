import os

import pytest

from rettportal import load, proteomics, singlecell
from tests import synthetic


@pytest.fixture(scope="session")
def database():
    """Load synthetic data into TEST_DATABASE_URL, whose contents are replaced."""
    dsn = os.environ.get("TEST_DATABASE_URL")
    if not dsn:
        pytest.skip("TEST_DATABASE_URL is not set")
    synthetic.load_database(dsn, load, proteomics, singlecell)
    os.environ["DATABASE_URL"] = dsn
    return dsn
