from group_project import build_voronoi, initial_triangulation, lawson

def test_voronoi():
    points = [(0, 0), (4, 0), (4, 4), (0, 4), (2, 1)]

    triangles, pts, hull = initial_triangulation(points)
    lawson(triangles, pts)

    vertices, edges, rays = build_voronoi(triangles, pts)

    assert len(vertices) == len(triangles)
    assert len(rays) == len(hull)
    assert len(edges) == sum(1 for t in triangles for s in t.neighbors if s is not None) // 2

    print("Voronoi tests pass")

test_voronoi()