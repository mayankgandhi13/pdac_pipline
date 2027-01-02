import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

from pdac.annotate import (
    UNASSIGNED, annotate_clusters, call_states, detected_marker_sets, mixing_table,
    same_batch_fraction,
)


def _toy_mixing_adata():
    # Two cell types; one batch-separated in X_pca, mixed after "harmony"; the
    # other mixed in both. Batch key is "section".
    rng = np.random.default_rng(0)
    obs = pd.DataFrame({
        "cell_type": ["A"] * 100 + ["B"] * 100,
        "section": (["s1"] * 50 + ["s2"] * 50) * 2,
    }, index=[f"c{i}" for i in range(200)])
    sep = np.vstack([rng.normal(0, 1, (50, 4)), rng.normal(30, 1, (50, 4))])
    mixed = rng.normal(0, 1, (100, 4))
    a = ad.AnnData(X=np.zeros((200, 2), np.float32), obs=obs)
    a.obsm["X_pca"] = np.vstack([sep, mixed]).astype(np.float32)
    a.obsm["X_pca_harmony"] = np.vstack([mixed, mixed]).astype(np.float32)
    return a


def test_mixing_table_reports_batch_separation():
    a = _toy_mixing_adata()
    mix = mixing_table(a, ["A", "B"], batch_key="section", batch_name="sections", k=10)
    assert list(mix["sections"]) == [2, 2]
    row_a = mix.set_index("cell_type").loc["A"]
    # A is batch-separated before, mixed after; B is mixed throughout.
    assert row_a["before_harmony"] == 1.0
    assert row_a["after_harmony"] < 0.75
    assert abs(mix.set_index("cell_type").loc["B", "before_harmony"] - 0.5) < 0.2


def test_mixing_table_subsample_is_bounded():
    a = _toy_mixing_adata()
    mix = mixing_table(a, ["A"], batch_key="section", k=10, max_cells=40)
    assert int(mix.loc[0, "cells"]) == 100  # reports the true count, not the subsample


def test_annotate_clusters_unassigns_two_lineage_cluster():
    # Cluster "d" scores clearly for both lineages (e.g. doublets): unassigned only
    # when max_runner_up is set.
    cluster = pd.Series(["e", "e", "d", "d"])
    z = pd.DataFrame({"Epi": [1.0, 1.0, 0.4, 0.4], "Fib": [-1.0, -1.0, 0.6, 0.6]})
    labels, _ = annotate_clusters(cluster, z)
    assert labels.tolist() == ["Epi", "Epi", "Fib", "Fib"]
    labels, _ = annotate_clusters(cluster, z, max_runner_up=0.25)
    assert labels.tolist() == ["Epi", "Epi", UNASSIGNED, UNASSIGNED]


def test_detected_marker_sets_drops_absent_lineage():
    # Genes A, B are detected in every cell of cluster 0; C is in one cell of 20 and
    # D in none, so the C+D set (an absent cell type) is dropped.
    counts = np.zeros((40, 4))
    counts[:20, :2] = 3
    counts[0, 2] = 1
    adata = ad.AnnData(X=sparse.csr_matrix(counts),
                       var=pd.DataFrame(index=["A", "B", "C", "D"]))
    adata.layers["counts"] = adata.X.copy()
    cluster = pd.Series(["0"] * 20 + ["1"] * 20)
    kept = detected_marker_sets(adata, {"real": ["A", "B"], "absent": ["C", "D"]}, cluster)
    assert list(kept) == ["real"]


def test_same_batch_fraction_separated_vs_mixed():
    rng = np.random.default_rng(0)
    batch = np.repeat(["a", "b"], 50)
    separated = np.vstack([rng.normal(0, 1, (50, 2)), rng.normal(20, 1, (50, 2))])
    mixed = rng.normal(0, 1, (100, 2))
    assert same_batch_fraction(separated, batch, k=10).mean() == 1.0
    assert 0.3 < same_batch_fraction(mixed, batch, k=10).mean() < 0.7


def test_call_states():
    a = pd.Series([3.0, 0.0, 0.0, 1.0])
    b = pd.Series([0.0, 3.0, 0.0, 1.0])
    calls = call_states(a, b, ("classical", "basal-like"), margin=0.5)
    assert calls.tolist() == ["classical", "basal-like", "mixed", "mixed"]
