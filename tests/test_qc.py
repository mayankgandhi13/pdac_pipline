import anndata as ad
import numpy as np
import pandas as pd
import pytest
from scipy import sparse

from pdac.qc import QCConfig, add_qc_metrics, check_raw_counts, flag_cells, is_outlier, qc_sample


def make_counts(n_cells=300, n_genes=400, seed=0):
    rng = np.random.default_rng(seed)
    genes = [f"MT-G{i}" for i in range(10)] + [f"RPL{i}" for i in range(10)] + [
        f"GENE{i}" for i in range(n_genes - 20)]
    x = rng.poisson(3.0, size=(n_cells, n_genes)).astype(np.float32)
    x[:, :10] = rng.poisson(0.5, size=(n_cells, 10))  # ~2% mito
    a = ad.AnnData(sparse.csr_matrix(x), var=pd.DataFrame(index=genes))
    a.obs_names = [f"c{i}" for i in range(n_cells)]
    return a


def test_is_outlier_flags_both_sides_and_handles_zero_mad():
    v = np.array([10, 10, 11, 9, 10, 100, -80], dtype=float)
    out = is_outlier(v, nmads=5)
    assert out.tolist() == [False] * 5 + [True, True]
    assert is_outlier(v, nmads=5, side="high").tolist() == [False] * 5 + [True, False]
    assert not is_outlier(np.ones(5), nmads=1).any()


def test_check_raw_counts_rejects_normalised_data():
    a = make_counts()
    check_raw_counts(a)
    a.X = a.X * 0.37
    with pytest.raises(ValueError):
        check_raw_counts(a)


def test_add_qc_metrics_detects_mito_and_ribo():
    a = make_counts()
    add_qc_metrics(a)
    assert a.var["mt"].sum() == 10 and a.var["ribo"].sum() == 10
    assert {"pct_counts_mt", "pct_counts_ribo", "total_counts"} <= set(a.obs.columns)


def test_mito_floor_keeps_low_mito_cells():
    a = make_counts()
    add_qc_metrics(a)
    # All cells are ~2% mito, so a 3-MAD cutoff could be just above 2%; the floor
    # must stop the filter from removing these healthy cells.
    flags = flag_cells(a, QCConfig(min_counts=0, min_genes=0))
    assert flags["high_mt"].sum() == 0


def test_qc_sample_removes_damaged_and_empty_cells():
    a = make_counts()
    x = a.X.toarray()
    x[0, :10] = 400  # dying cell: mostly mitochondrial reads
    x[1, :] = 0
    x[1, 50] = 3  # near-empty droplet
    a.X = sparse.csr_matrix(x)
    kept, summary = qc_sample(a, "s1", QCConfig(run_doublets=False))
    assert "c0" not in kept.obs_names and "c1" not in kept.obs_names
    assert summary["cells_in"] == 300
    assert summary["cells_out"] == kept.n_obs
    assert summary["fail_high_mt"] >= 1 and summary["fail_low_counts"] >= 1


def test_high_mito_cells_with_many_genes_are_kept():
    # A healthy high-mito population (12% mito, more genes than average) must
    # survive; equally high-mito cells with few genes (damaged) must not.
    rng = np.random.default_rng(1)
    a = make_counts(n_cells=400, seed=1)
    x = a.X.toarray()
    x[:, :10] = rng.poisson(0.05, size=(400, 10))  # most cells ~0% mito
    x[:40, :10] = 22   # rich, high-mito cells: ~12% mito
    x[40:80, :10] = 8  # damaged: same mito share, but few genes
    x[40:80, 20:300] = 0
    a.X = sparse.csr_matrix(x)
    add_qc_metrics(a)
    flags = flag_cells(a, QCConfig(min_counts=0, min_genes=0))
    assert flags["high_mt"].iloc[:40].sum() == 0
    assert flags["high_mt"].iloc[40:80].all()
