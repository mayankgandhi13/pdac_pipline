import numpy as np
import pandas as pd

from pdac.spatial import (
    UNASSIGNED, annotate_clusters, call_niches, nearest_distance, neighbor_composition,
)


def test_nearest_distance():
    src = np.array([[0.0, 0.0], [10.0, 0.0]])
    dst = np.array([[3.0, 4.0], [10.0, 1.0]])
    assert np.allclose(nearest_distance(src, dst), [5.0, 1.0])
    assert np.isnan(nearest_distance(src, np.empty((0, 2)))).all()


def test_annotate_clusters_picks_best_and_unassigns_weak():
    cluster = pd.Series(["a", "a", "b", "b", "c", "c"])
    z = pd.DataFrame({"Tumor": [2, 2, -1, -1, 0.1, 0.0],
                      "CAF": [-1, -1, 1.5, 1.0, 0.0, 0.1]})
    labels, table = annotate_clusters(cluster, z, min_score=0.25)
    assert labels.tolist() == ["Tumor", "Tumor", "CAF", "CAF", UNASSIGNED, UNASSIGNED]
    assert table.shape == (3, 2)


def test_annotate_clusters_unassigns_mixed_signal():
    # Cluster "m" scores equally for tumour and CAF: a mixed cluster, not tumour.
    cluster = pd.Series(["t", "t", "m", "m"])
    z = pd.DataFrame({"Tumor": [1.5, 1.5, 0.7, 0.66], "CAF": [-1, -1, 0.68, 0.66]})
    labels, _ = annotate_clusters(cluster, z, min_score=0.25, min_margin=0.1)
    assert labels.tolist() == ["Tumor", "Tumor", UNASSIGNED, UNASSIGNED]


def test_neighbor_composition_stays_within_section():
    # Two sections at the same coordinates: neighbours must not cross sections.
    coords = np.array([[0, 0], [1, 0], [2, 0], [0, 0], [1, 0], [2, 0]], dtype=float)
    labels = np.array(["T", "T", "T", "C", "C", "C"])
    groups = np.array(["s1"] * 3 + ["s2"] * 3)
    comp = neighbor_composition(coords, labels, groups, ["T", "C"], k=2)
    assert np.allclose(comp[:3], [[1, 0]] * 3)
    assert np.allclose(comp[3:], [[0, 1]] * 3)


def test_call_niches_separates_distinct_compositions():
    comp = np.vstack([np.tile([0.9, 0.1], (20, 1)), np.tile([0.1, 0.9], (20, 1))])
    niches = call_niches(comp, n_niches=2, seed=0)
    assert len(set(niches[:20])) == 1 and len(set(niches[20:])) == 1
    assert niches[0] != niches[-1]
