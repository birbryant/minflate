"""Smoke tests: inflate knot complements along a meridian frame and check the result."""

import pytest
import regina

from meridian_frame import meridian_frame
from minflate import inflate

# Isomorphism signatures of SnapPy's triangulations of these knot complements,
# so the tests run without SnapPy installed.
KNOTS = {
    "3_1": "cPcbbbadu",
    "4_1": "cPcbbbiht",
    "5_2": "dLQbcccdero",
    "6_1": "eLPkbcddddcwjb",
    "6_3": "gLLPQccdefffhggaacv",
    "7_4": "gLvQQbefdfefmexnaxk",
    "8_20": "fvPQcceddeeccwssc",
}
HYPERBOLIC = ["4_1", "5_2", "6_1", "6_3", "7_4", "8_20"]


def inflate_knot(name):
    tri = regina.Triangulation3.fromIsoSig(KNOTS[name])
    mf = meridian_frame(tri)
    assert mf is not None, "no meridian frame found"
    inflated = regina.Triangulation3(tri)
    bands, pyramid, crossings = inflate(inflated, [mf["branch1"], mf["branch2"]])
    return tri, inflated, bands, pyramid, crossings


@pytest.mark.parametrize("name", list(KNOTS))
def test_inflation_is_one_vertex_triangulation_with_torus_boundary(name):
    tri, T, bands, pyramid, crossings = inflate_knot(name)
    assert T.isValid() and T.isOrientable()
    assert not T.isIdeal()
    assert T.countVertices() == 1
    # the cusp has become a boundary torus made of two triangles
    assert T.countBoundaryComponents() == 1
    bc = T.boundaryComponent(0)
    assert bc.eulerChar() == 0 and bc.isOrientable() and bc.size() == 2
    assert T.homology() == tri.homology()
    # every new tetrahedron is a band, pyramid or crossing tetrahedron
    assert T.size() == tri.size() + sum(len(b) for b in bands) + len(pyramid) + len(crossings)


@pytest.mark.parametrize("name", HYPERBOLIC)
def test_inflation_is_isometric_to_original(name):
    snappy = pytest.importorskip("snappy")
    tri, T, *_ = inflate_knot(name)
    T.finiteToIdeal()                          # cone the boundary torus back to a cusp
    assert snappy.Manifold(T.snapPea()).is_isometric_to(snappy.Manifold(tri.snapPea()))
