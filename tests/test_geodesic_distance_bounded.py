"""Unit tests for PyGeodesicAlgorithmExact.geodesicDistanceBounded().

Independent of any downstream project - only pygeodesic, numpy and pytest.
Uses small, deterministic, hand-built meshes rather than the large fixture
files a downstream integration might use, so this suite runs in well under
a second and needs no external data.
"""
import numpy as np
import pytest

import pygeodesic.geodesic as geodesic


# ---------------------------------------------------------------------------
# fixtures: small, deterministic, flat meshes
# ---------------------------------------------------------------------------

def _grid_mesh(n=10, spacing=1.0):
    """An n x n flat triangular grid in the z=0 plane, two triangles per
    quad. Vertex (r, c) has index r*n + c.
    """
    xs, ys = np.meshgrid(np.arange(n) * spacing, np.arange(n) * spacing)
    points = np.stack([xs.ravel(), ys.ravel(), np.zeros(n * n)], axis=1)
    faces = []
    for r in range(n - 1):
        for c in range(n - 1):
            i0 = r * n + c
            i1 = i0 + 1
            i2 = i0 + n
            i3 = i2 + 1
            faces.append([i0, i1, i2])
            faces.append([i1, i3, i2])
    return points, np.asarray(faces, dtype=np.int32)


@pytest.fixture()
def grid():
    points, faces = _grid_mesh(n=10, spacing=1.0)
    return geodesic.PyGeodesicAlgorithmExact(points, faces), points, faces


# ---------------------------------------------------------------------------
# ordinary use, and equality with the existing unbounded geodesicDistance()
# ---------------------------------------------------------------------------

def test_ordinary_path_matches_unbounded(grid):
    geoalg, points, faces = grid
    source, target = 0, 99  # opposite corners of the 10x10 grid

    ref_alg = geodesic.PyGeodesicAlgorithmExact(points, faces)
    ref_distance, ref_path = ref_alg.geodesicDistance(source, target)

    distance, path = geoalg.geodesicDistanceBounded(source, target, 20.0)

    assert distance == pytest.approx(ref_distance, abs=1e-9)
    assert path.shape == ref_path.shape
    np.testing.assert_allclose(path, ref_path)


@pytest.mark.parametrize("factor", [1.01, 2.0, 100.0])
def test_larger_bounds_agree_with_each_other(grid, factor):
    """A larger bound must never change the answer - it only ever costs
    (never saves) propagation time. Regression guard for that invariant."""
    geoalg, points, faces = grid
    source, target = 0, 99

    baseline_alg = geodesic.PyGeodesicAlgorithmExact(points, faces)
    baseline_distance, baseline_path = baseline_alg.geodesicDistanceBounded(
        source, target, 15.0)

    other_alg = geodesic.PyGeodesicAlgorithmExact(points, faces)
    distance, path = other_alg.geodesicDistanceBounded(
        source, target, 15.0 * factor)

    assert distance == pytest.approx(baseline_distance, abs=1e-9)
    np.testing.assert_allclose(path, baseline_path)


# ---------------------------------------------------------------------------
# degenerate and geometric edge cases
# ---------------------------------------------------------------------------

def test_same_vertex(grid):
    geoalg, points, faces = grid
    distance, path = geoalg.geodesicDistanceBounded(42, 42, 1.0)
    assert distance == 0.0
    np.testing.assert_allclose(path, [points[42]])


def test_same_triangle(grid):
    """Two vertices of the same face: the geodesic is the straight edge
    between them, one mesh edge long."""
    geoalg, points, faces = grid
    face = faces[0]
    source, target = int(face[0]), int(face[1])

    ref_alg = geodesic.PyGeodesicAlgorithmExact(points, faces)
    ref_distance, _ = ref_alg.geodesicDistance(source, target)

    distance, path = geoalg.geodesicDistanceBounded(source, target, 5.0)
    assert distance == pytest.approx(ref_distance, abs=1e-9)
    assert path.shape[0] >= 2


def test_path_along_a_mesh_edge(grid):
    """Source and target are adjacent vertices in the same grid row - the
    exact geodesic runs straight along that mesh edge, and (like the
    existing geodesicDistance()) the two endpoints are exactly the two
    mesh vertices, in whichever order trace_back() itself returns them -
    that ordering is an existing property of geodesicDistance(), not
    something this method changes. See test_ordinary_path_matches_unbounded
    for the general "matches geodesicDistance() exactly" check."""
    geoalg, points, faces = grid
    source, target = 0, 1  # (row 0, col 0) -> (row 0, col 1)

    distance, path = geoalg.geodesicDistanceBounded(source, target, 3.0)
    assert distance == pytest.approx(1.0, abs=1e-9)  # grid spacing is 1.0
    assert path.shape[0] == 2
    endpoints = {tuple(path[0]), tuple(path[-1])}
    assert endpoints == {tuple(points[source]), tuple(points[target])}


# ---------------------------------------------------------------------------
# max_distance relative to the true geodesic distance
# ---------------------------------------------------------------------------

def test_max_distance_smaller_than_true_distance_does_not_truncate(grid):
    """The documented, load-bearing property: an under-estimate costs
    propagation time, never correctness."""
    geoalg, points, faces = grid
    source, target = 0, 99

    ref_alg = geodesic.PyGeodesicAlgorithmExact(points, faces)
    true_distance, true_path = ref_alg.geodesicDistance(source, target)

    tiny_alg = geodesic.PyGeodesicAlgorithmExact(points, faces)
    distance, path = tiny_alg.geodesicDistanceBounded(
        source, target, true_distance * 0.01)

    assert distance == pytest.approx(true_distance, abs=1e-9)
    np.testing.assert_allclose(path, true_path)


def test_max_distance_equal_to_true_distance(grid):
    geoalg, points, faces = grid
    source, target = 0, 99

    ref_alg = geodesic.PyGeodesicAlgorithmExact(points, faces)
    true_distance, true_path = ref_alg.geodesicDistance(source, target)

    exact_alg = geodesic.PyGeodesicAlgorithmExact(points, faces)
    distance, path = exact_alg.geodesicDistanceBounded(
        source, target, true_distance)

    assert distance == pytest.approx(true_distance, abs=1e-9)
    np.testing.assert_allclose(path, true_path)


def test_max_distance_larger_than_true_distance(grid):
    geoalg, points, faces = grid
    source, target = 0, 99

    ref_alg = geodesic.PyGeodesicAlgorithmExact(points, faces)
    true_distance, true_path = ref_alg.geodesicDistance(source, target)

    loose_alg = geodesic.PyGeodesicAlgorithmExact(points, faces)
    distance, path = loose_alg.geodesicDistanceBounded(
        source, target, true_distance * 10.0)

    assert distance == pytest.approx(true_distance, abs=1e-9)
    np.testing.assert_allclose(path, true_path)


# ---------------------------------------------------------------------------
# invalid input
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("bad_max_distance", [0.0, -1.0, float("inf"), float("nan")])
def test_invalid_max_distance_is_refused(grid, bad_max_distance):
    geoalg, points, faces = grid
    distance, path = geoalg.geodesicDistanceBounded(0, 1, bad_max_distance)
    assert distance is None
    assert path is None


def test_invalid_indices_are_refused(grid):
    geoalg, points, faces = grid
    n_vertices = points.shape[0]

    distance, path = geoalg.geodesicDistanceBounded(-1, 1, 1.0)
    assert distance is None and path is None

    distance, path = geoalg.geodesicDistanceBounded(0, n_vertices, 1.0)
    assert distance is None and path is None


# ---------------------------------------------------------------------------
# unreachable target - documented limitation, not exercised here
# ---------------------------------------------------------------------------

@pytest.mark.skip(reason=(
    "A target on a mesh with no path to the source (a different connected "
    "component) cannot be exercised safely here: constructing "
    "PyGeodesicAlgorithmExact over a multi-component mesh trips an "
    "assertion in the underlying Mesh::verify() (geodesic_mesh.h) and "
    "aborts the whole process rather than raising a Python exception. "
    "This is a pre-existing property of mesh construction, independent of "
    "geodesicDistanceBounded() - propagate()/trace_back() are never "
    "reached. Not something this change introduces or can fix; skipped "
    "rather than silently omitted."))
def test_unreachable_target():
    pass


# ---------------------------------------------------------------------------
# existing APIs unchanged
# ---------------------------------------------------------------------------

def test_geodesic_distance_unchanged(grid):
    geoalg, points, faces = grid
    distance, path = geoalg.geodesicDistance(0, 99)
    assert distance > 0.0
    assert path.shape[1] == 3


def test_geodesic_distances_unchanged(grid):
    geoalg, points, faces = grid
    distances, best_source = geoalg.geodesicDistances(
        np.array([0], dtype=np.int32))
    assert distances.shape[0] == points.shape[0]
    assert distances[0] == 0.0
