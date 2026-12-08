# Delaunay Triangulations for Geometric Algorithms

Group project for **Computational Complexity** (UFV).

Authors: María Carlota Abad Esteban, Alejandra Álvarez Suarez, Claudia de la Serna Sanz, Catalina Lara Merello and Adriana Soria Franco.

In this project we build the Delaunay triangulation of a set of points (with an initial triangulation and Lawson's edge-flip algorithm), we get the Voronoi diagram from it, and we use both structures to solve four problems: closest pair (P1), Euclidean minimum spanning tree (P2), nearest-neighbour query (P3) and largest empty circle with centre in a window (P4).

## Files

- `group_project.py`: all the code of the project (geometric predicates, data structure, initial triangulation, Lawson's algorithm, Voronoi diagram, P1–P4 and the functions to draw the figures).
- `delaunay_tests.py`: automated tests for the triangulation.
- `voronoi_tests.py`: automated tests for the Voronoi diagram.
- `experiments.py`: the experiments.
- `flips.png`, `delaunay_voronoi.png`, `problems.png`, `experiments.png`: the figures that the code creates.

## Dependencies

You only need Python 3 and matplotlib:

```
pip install matplotlib
```

## How to run it

```
python group_project.py
```

It creates 15 random points (seed 0), builds the Delaunay triangulation and prints the number of triangles, flips and in-circle tests, and whether the result is Delaunay. It also saves three figures: `flips.png` (the triangulation after 0, 2, 5 flips and at the end), `delaunay_voronoi.png` (Delaunay triangulation and Voronoi diagram) and `problems.png` (P1, P2, P3 and P4 on 25 random points).

To run the tests:

```
python delaunay_tests.py
python voronoi_tests.py
```

If everything is correct they print `OK: tests pass` and `Voronoi tests pass`.

## Input format

The input is a list of distinct points with integer coordinates, written as tuples `(x, y)`:

```python
points = [(0, 0), (4, 0), (4, 4), (0, 4), (2, 1)]
```

The function `random_points(n, seed)` creates `n` random integer points between 0 and 100. With the same seed it always gives the same points.

The code assumes that the points are in general position (no three points on the same line and no four points on the same circle).

## How to reproduce the experiments

```
python experiments.py
```

It takes a few seconds. It uses fixed seeds, so it always gives the same results.

- For three distributions of points (uniform, clustered and on a circle), sizes n = 50, 100, 200, 400, 800 and 1600, and 3 seeds each, it prints the average number of flips, in-circle tests, and the time of the initial triangulation and of Lawson's algorithm. It saves the plots in `experiments.png`.
- For n = 100, 200, 400 and 800 uniform points, it prints the time of P1 with Delaunay and with brute force, the time of P2, and the time of one P3 query with Delaunay and with a direct scan (200 queries).
