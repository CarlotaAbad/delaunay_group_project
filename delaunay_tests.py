import math
from group_project import orient, initial_triangulation, lawson, is_delaunay, random_points, closest_pair

def check_valid(triangles, pts, hull):
    n, h = len(pts), len(hull)
    assert all(orient(*(pts[i] for i in t.v)) > 0 for t in triangles)
    assert len(triangles) == 2 * n - 2 - h
    assert {i for t in triangles for i in t.v} == set(range(n))


def test_square_with_inner_point():
    triangles, pts, hull = initial_triangulation([(0, 0), (4, 0), (4, 4), (0, 4), (2, 1)])
    lawson(triangles, pts)
    check_valid(triangles, pts, hull)
    assert is_delaunay(triangles, pts)

def test_random_sets():
    for seed in range(30):
        for n in (3, 10, 50):
            triangles, pts, hull = initial_triangulation(random_points(n, seed))
            lawson(triangles, pts)
            check_valid(triangles, pts, hull)
            assert is_delaunay(triangles, pts)

def test_closest_pair():
    points = [(0, 0), (4, 0), (4, 4), (0, 4), (2, 1)]
    triangles, pts, hull = initial_triangulation(points)
    lawson(triangles, pts, max_flips=None)
    pair, distance = closest_pair(triangles, pts)
    assert abs(distance - math.sqrt(5)) < 1e-9

if __name__ == "__main__":
    test_square_with_inner_point()
    test_random_sets()
    test_closest_pair()
    print("OK: tests pass")