# minflate

Python tools for [Regina](https://regina-normal.github.io/) 7 that inflate a
one-cusped ideal triangulation along a two-branch frame, following Jaco and
Rubinstein's inflations of ideal triangulations [JR]. The package also finds
*meridian frames*: frames whose first branch is a single normal arc that is a
meridian of the knot.

The result is a one-vertex triangulation of the compact manifold (for example,
the knot exterior). Its boundary torus is made of two triangles.

## Contents

| File | Purpose |
| --- | --- |
| `minflate.py` | `inflate(tri, frame)` inflates `tri` along `frame`. It adds band tetrahedra, the branch pyramid, crossing tetrahedra and any branch-point crossing. |
| `meridian_frame.py` | `meridian_frame(tri)` finds a frame for `inflate`. Its first branch is a meridian loop arc, and its second branch is as short as possible. |
| `meridian_arc.py` | Helper functions. One lists the loop arcs of the vertex link. Another tests whether filling along an arc gives S³, which means the arc is a meridian. |
| `examples/inflate_knot.py` | Example script you can run from the command line. |
| `tests/` | Smoke tests, run with pytest. |

## Requirements

- Python 3.9 or later
- [Regina](https://regina-normal.github.io/) 7 (`pip install regina`)
- [SnapPy](https://snappy.computop.org/), optional. You need it only to load manifolds by name, such as `5_2` or `m004` (`pip install snappy`).

## Installation

```bash
pip install git+https://github.com/USERNAME/inflate.git
```

To install with SnapPy:

```bash
pip install "inflate[snappy] @ git+https://github.com/USERNAME/inflate.git"
```

To work on the code, clone the repository and install it in editable mode:

```bash
git clone https://github.com/USERNAME/inflate.git
cd inflate
pip install -e ".[snappy,test]"
```

## Quick start

```python
import regina
from meridian_frame import meridian_frame
from minflate import inflate

tri = regina.Triangulation3.fromIsoSig("cPcbbbiht")   # figure-eight knot complement
mf = meridian_frame(tri)                              # orients tri in place
frame = [mf["branch1"], mf["branch2"]]

inflated = regina.Triangulation3(tri)                 # inflate() works in place: copy first
bands, pyramid, crossings = inflate(inflated, frame)

print(inflated.size(), inflated.isValid(), inflated.countBoundaryFacets())
# 10 True 2
```

You can also run the example script from the command line:

```bash
python examples/inflate_knot.py                        # figure-eight knot
python examples/inflate_knot.py --isosig dLQbcccdero   # 5_2
python examples/inflate_knot.py --snappy 6_3           # needs SnapPy
```

## Conventions

- **`inflate()` modifies the triangulation you pass in.** Copy it first with `regina.Triangulation3(tri)`.
- Both `meridian_frame()` and `inflate()` call `tri.orient()` first. Frames refer to the labelling of the oriented triangulation.
- An arc is `[i, a, b]`. It is the normal arc in face `a` (the face opposite vertex `a`) of tetrahedron `i` that cuts off the corner at vertex `b`. The tetrahedron that names an arc is chosen by the right-hand rule, so the name also records which way the arc runs.
- A frame is `[branch1, branch2]`, and each branch is a list of arcs. The branches are oriented around the branch point by the right-hand rule, with the thumb pointing into the cusp. The docstring of `minflate.py` has a picture.
- `meridian_frame()` returns `None` if no loop arc of the vertex link is a meridian.
- `inflate()` raises `NotImplementedError` if the frame has a crossing configuration it cannot handle yet. Pass `force=True` to inflate anyway.

## Tests

```bash
pip install -e ".[test]"
pytest
```

The tests inflate several knot complements. Each result must be a valid one-vertex
triangulation with a two-triangle torus boundary and the same homology as the
original. If SnapPy is installed, the tests also check that each result is
isometric to the original manifold.

## Citing

If you use this code, please cite it with the **Cite this repository** button
on GitHub, which is generated from `CITATION.cff`. Please also cite [JR].

## References

[JR] W. Jaco and J. H. Rubinstein, *Inflations of ideal triangulations*,
[arXiv:1302.6921](https://arxiv.org/abs/1302.6921).

## License

MIT. See [LICENSE](LICENSE).
