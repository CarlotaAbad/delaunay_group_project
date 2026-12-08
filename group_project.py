import random
import matplotlib.pyplot as plt
import math

def orient (a, b, c):#Indica si tres puntos están en sentido antihorario (+), horario (-) o alineados (0).
    ax, ay = a
    bx, by = b
    cx, cy = c
    return (bx - ax) * (cy - ay) - (by - ay) * (cx - ax)

def lift (p): #Añade un tercer punto para crear el triángulo en 3d
    x, y = p
    return (x, y, x*x + y*y)

def incircle (a, b, c, d): #Dice si d está dentro de la circunferencia de a, b, c pero solo si están en sentido antihorario.
    A, B, C, D = (lift(p) for p in (a, b, c, d))

    ux, uy, uz = (A[i] - D[i] for i in range(3))
    vx, vy, vz = (B[i] - D[i] for i in range(3))
    wx, wy, wz = (C[i] - D[i] for i in range(3))

    return (ux * (vy*wz - vz*wy) - uy * (vx*wz - vz*wx) + uz * (vx*wy - vy*wx))

def circumcenter(a, b, c):#Encuentra el centro de la circunferencia.
    ax, ay = a
    ux, uy = b[0] - ax, b[1] - ay
    vx, vy = c[0] - ax, c[1] - ay

    det = ux * vy - uy * vx
    if det == 0:
        raise ValueError("The points are collinear.")

    u2 = ux * ux + uy * uy
    v2 = vx * vx + vy * vy
    d = 2 * det

    ox = (u2 * vy - v2 * uy) / d
    oy = (v2 * ux - u2 * vx) / d
    return (ax + ox, ay + oy)

class Triangle: #Crear triángulos
    def __init__(self, v0, v1, v2):
        self.v = [v0, v1, v2] #guarda sus tres vértices
        self.neighbors = [None, None, None] #guarda sus tres vecinos (uno por cada vértice)

def link_triangles (t1, edge_u, edge_v, t2): #Enlazar triángulos que comparten arista
    for i in range(3):
        if t1.v[i] != edge_u and t1.v[i] != edge_v:
            t1.neighbors[i] = t2
            break
    for j in range(3):
        if t2.v[j] != edge_u and t2.v[j] != edge_v:
            t2.neighbors[j] = t1
            break

def initial_triangulation(points): #Crear una primera triangulación (no de Delaunay todavía)
    n = len(points)
    pts = sorted(points, key=lambda p:(p[0], p[1])) #ordenar los puntos por orden creciente en el eje x
    p0, p1, p2 = pts[0], pts[1], pts[2]
    o = orient(p0, p1, p2) #asegurar q los puntos estén en sentido antihorario

    if o > 0: #lo están
        t0 = Triangle(0, 1, 2)
        hull = [(0, 1, t0), (1, 2, t0), (2, 0, t0)] #envolvente convexa
    elif o == 0: #están alineados
        raise ValueError ("The first three points are collinear")
    else: #no lo están
        t0 = Triangle(0, 2, 1) #invertimos el orden de los vértices al crear el triángulo
        hull = [(0, 2, t0), (2, 1, t0), (1, 0, t0)] #envolvente convexa

    triangles = [t0]

    for k in range(3, n): #recorre los puntos que quedan sin añadir (del 3 al n-1)
        pk = pts[k]
        m = len(hull)

        visible = [orient(pts[u], pts[v], pk) < 0 for (u, v, _) in hull] #devuleve valor booleano para decir si el punto pk está en la región visible de las aristas u, v

        start = None
        for i in range(m): #recorre los puntos de la envolvente convexa
            if visible[i] and not visible[(i - 1) % m]: #comprueba si un punto es visible y su anterior no para saber que ahí empieza la región visible
                start = i #guarda ese punto como principio de la región visible
                break

        visible_edges = [] #guarda las aristas en la región visible de pk
        idx = start
        while visible[idx]:
            visible_edges.append(hull[idx])
            idx = (idx + 1) % m
        end = idx #guarda el punto con el que acaba esta región visible

        new_triangles = [] #almacena los triángulos que se crean desde pk
        for (u, v, adj_tri) in visible_edges:
            new_t = Triangle(u, k, v)
            triangles.append(new_t)
            new_triangles.append(new_t)
            link_triangles(new_t, u, v, adj_tri)

        for j in range(len(new_triangles) - 1):
            shared_vertex = visible_edges[j][1] #encuentra el vértice que comparten dos triángulos consecutivos
            link_triangles(new_triangles[j], k, shared_vertex, new_triangles[j + 1]) #enlaza los nuevos triángulos

        first_u = visible_edges[0][0] #primer vértice de la zona visible
        last_v = visible_edges[-1][1] #útimo vértice de la zona visible (la segunda coordenada está en 1 porque se refiere al final de la arista)

        new_hull = [(first_u, k, new_triangles[0]), (k, last_v, new_triangles[-1])]
        curr = end
        while curr != start:
            new_hull.append(hull[curr])
            curr = (curr + 1) % m

        hull = new_hull #actualizar envolvente convexa

    return triangles, pts, hull

#2.3 Algoritmo de Lawsons
def index_of(tri, other): #busca el índice de un determinado triángulo vecino
    for k in range(3):
        if tri.neighbors[k] is other:
            return k
    return None

def replace_neighbor(tri, old, new): #cambia el triángulo vecino cuando se realizan cambios en la triangulación
    if tri is None:
        return
    k = index_of(tri, old)
    tri.neighbors[k] = new

def lawson(triangles, pts, max_flips=None):
    flips = 0 #mide los flips
    tests = 0 #mide los tests

    candidates = [] #almacena las parejas de triángulos vecinos que comparten una arista y necesitan ser evaluados
    position = {id(t): k for k, t in enumerate(triangles)}
    for t in triangles:
        for s in t.neighbors:
            if s is not None and position[id(t)] < position[id(s)]:
                candidates.append((t, s))

    while candidates and (max_flips is None or flips < max_flips):
        t, s = candidates.pop()

        i = index_of(t, s)
        j = index_of(s, t)
        if i is None or j is None:
            continue

        a = t.v[i]
        b = t.v[(i + 1) % 3]
        c = t.v[(i + 2) % 3]
        d = s.v[j]

        tests += 1
        if incircle(pts[a], pts[b], pts[c], pts[d]) <= 0:
            continue

        if orient(pts[a], pts[b], pts[d]) <= 0 or orient(pts[a], pts[d], pts[c]) <= 0:
            continue

        tb = t.neighbors[(i + 1) % 3]
        tc = t.neighbors[(i + 2) % 3]
        sc = s.neighbors[(j + 1) % 3]
        sb = s.neighbors[(j + 2) % 3]

        t.v = [a, b, d]
        t.neighbors = [sc, s, tc]
        s.v = [a, d, c]
        s.neighbors = [sb, tb, t]

        replace_neighbor(sc, s, t)   # b-d ahora pertenece a t
        replace_neighbor(tb, t, s)   # c-a ahora pertenece a s

        flips += 1

        for neighbor, tri in ((tc, t), (sc, t), (sb, s), (tb, s)):
            if neighbor is not None:
                candidates.append((tri, neighbor))

    return flips, tests


def is_delaunay(triangles, pts):
    for t in triangles:
        a, b, c = (pts[i] for i in t.v)
        for p in range(len(pts)):
            if p in t.v:
                continue
            if incircle(a, b, c, pts[p]) > 0:
                return False
    return True

def random_points(n, seed):
    random.seed(seed)
    points = set()
    while len(points) < n:
        points.add((random.randint(0, 100), random.randint(0, 100)))
    return list(points)

def draw(triangles, pts, title, ax):
    for t in triangles:
        cicle = t.v + [t.v[0]]
        ax.plot([pts[i][0] for i in cicle], [pts[i][1] for i in cicle], "k-", linewidth=0.8)
    ax.scatter([p[0] for p in pts], [p[1] for p in pts], color="orange", zorder=3)
    ax.set_title(title)
    ax.set_aspect("equal")

def build_voronoi(triangles, pts):
    """Construye el diagrama de Voronoi a partir de la triangulación de Delaunay.

    Devuelve:
      vertices: lista de circuncentros; vertices[k] es el de triangles[k]
      edges:    aristas acotadas, como parejas (i, j) de índices de vertices
      rays:     semirrectas, como (i, (dx, dy)): salen de vertices[i] en esa dirección
    """
    index = {id(t): k for k, t in enumerate(triangles)}

    vertices = [circumcenter(pts[t.v[0]], pts[t.v[1]], pts[t.v[2]]) for t in triangles]
    edges = []
    rays = []

    for k, t in enumerate(triangles):
        for i in range(3):
            s = t.neighbors[i]
            u = pts[t.v[(i + 1) % 3]]
            v = pts[t.v[(i + 2) % 3]]

            if s is None:
                rays.append((k, (v[1] - u[1], -(v[0] - u[0]))))
            elif k < index[id(s)]:
                edges.append((k, index[id(s)]))
    return vertices, edges, rays


def draw_voronoi(vertices, edges, rays, ax, window):
    xmin, xmax, ymin, ymax = window
    length = 10 * max(xmax - xmin, ymax - ymin)

    for i, j in edges:
        ax.plot([vertices[i][0], vertices[j][0]],
                [vertices[i][1], vertices[j][1]], "r-", linewidth=1.2)
    for i, (dx, dy) in rays:
        norm = (dx ** 2 + dy ** 2) ** 0.5
        x0, y0 = vertices[i]
        ax.plot([x0, x0 + length * dx / norm], [y0, y0 + length * dy / norm], "r--", linewidth=1.2)
    ax.scatter([v[0] for v in vertices], [v[1] for v in vertices], color="red", marker="s", s=12, zorder=3)
    ax.set_xlim(xmin, xmax)
    ax.set_ylim(ymin, ymax)

def closest_pair(triangles, pts):
    edges = set()

    for t in triangles: #Obtener todas las aristas de Delaunay sin repetirlas
        a, b, c = t.v
        edges.add(tuple(sorted((a, b))))
        edges.add(tuple(sorted((b, c))))
        edges.add(tuple(sorted((c, a))))

    min_distance = float("inf")
    closest = None

    for i, j in edges: # Buscar la arista de menor longitud
        x1, y1 = pts[i]
        x2, y2 = pts[j]

        distance_squared = (x2 - x1)**2 + (y2 - y1)**2

        if distance_squared < min_distance:
            min_distance = distance_squared
            closest = (pts[i], pts[j])

    return closest, math.sqrt(min_distance)

def find(parent, x):
    if parent[x] != x:
        parent[x] = find(parent, parent[x])
    return parent[x]

def union(parent, rank, x, y):
    root_x = find(parent, x)
    root_y = find(parent, y)

    if root_x == root_y:
        return False

    if rank[root_x] < rank[root_y]:
        parent[root_x] = root_y
    elif rank[root_x] > rank[root_y]:
        parent[root_y] = root_x
    else:
        parent[root_y] = root_x
        rank[root_x] += 1

    return True

def minimum_spanning_tree(triangles, pts):
    edges = set()

    for t in triangles:
        a, b, c = t.v
        edges.add(tuple(sorted((a, b))))
        edges.add(tuple(sorted((b, c))))
        edges.add(tuple(sorted((c, a))))

    weighted_edges = []

    for i, j in edges:
        x1, y1 = pts[i]
        x2, y2 = pts[j]

        distance = math.hypot(x2 - x1, y2 - y1)
        weighted_edges.append((distance, i, j))

    weighted_edges.sort()

    n = len(pts)
    parent = list(range(n))
    rank = [0] * n

    mst = []
    total_length = 0

    for distance, i, j in weighted_edges:
        if union(parent, rank, i, j):
            mst.append((i, j))
            total_length += distance

            if len(mst) == n - 1:
                break

    return mst, total_length

def adjacency(triangles, n):
    adj = [set() for _ in range(n)]

    for t in triangles:
        for i in range(3):
            a, b = t.v[i], t.v[(i + 1) % 3]
            adj[a].add(b); adj[b].add(a)

    return adj

def nearest_neighbor(q, pts, adj, start=0):
    d = lambda i: math.dist(q, pts[i])
    cur = start

    while True:
        best = min(adj[cur], key=d)
        if d(best) >= d(cur):
            return cur, d(cur)
        cur = best

def _hits(P, Q, w):
    xmin, xmax, ymin, ymax = w
    out = []

    for k, bounds in ((0, (xmin, xmax)), (1, (ymin, ymax))):
        if Q[k] != P[k]:
            for c in bounds:
                t = (c - P[k]) / (Q[k] - P[k])
                x, y = P[0] + t * (Q[0] - P[0]), P[1] + t * (Q[1] - P[1])
                if 0 <= t <= 1 and xmin - 1e-9 <= x <= xmax + 1e-9 and ymin - 1e-9 <= y <= ymax + 1e-9:
                    out.append((x, y))

    return out

def largest_empty_circle(voronoi, pts, w, adj):
    xmin, xmax, ymin, ymax = w
    V, E, R = voronoi
    segs = [(V[i], V[j]) for i, j in E]

    for i, (dx, dy) in R:  # semirrectas -> segmento largo que seguro alcanza W
        L = math.dist(V[i], (xmin, ymin)) + (xmax - xmin) + (ymax - ymin)
        n = math.hypot(dx, dy)
        segs.append((V[i], (V[i][0] + L * dx / n, V[i][1] + L * dy / n)))

    cands = [v for v in V if xmin <= v[0] <= xmax and ymin <= v[1] <= ymax]
    cands += [(x, y) for x in (xmin, xmax) for y in (ymin, ymax)]

    for P, Q in segs:
        cands += _hits(P, Q, w)

    return max(((c, nearest_neighbor(c, pts, adj)[1]) for c in cands), key=lambda r: r[1])

if __name__ == "__main__":
    n = 15
    seed = 0
    points = random_points(n, seed)

    limits = [0, 2, 5, None]
    fig, axes = plt.subplots(1, 4, figsize=(16, 4))
    for i in range(4):
        ax = axes[i]
        k = limits[i]
        triangles, pts, hull = initial_triangulation(points)
        flips, tests = lawson(triangles, pts, max_flips=k)
        draw(triangles, pts, f"{flips} flips", ax)
    fig.savefig("flips.png", dpi=150)

    print(f"Points: {n}  |  Triangles: {len(triangles)}")
    print(f"Flips: {flips}  |  Tests in-circle: {tests}")
    print("Is it Delaunay?", is_delaunay(triangles, pts))

    vertices, edges, rays = build_voronoi(triangles, pts)
    fig, axes = plt.subplots(1, 2, figsize=(12, 5))
    draw(triangles, pts, "Delaunay triangulation", axes[0])
    draw_voronoi(vertices, edges, rays, axes[1], (-10, 110, -10, 110))
    axes[1].set_title("Voronoi diagram")
    fig.savefig("delaunay_voronoi.png", dpi=150)

    tri, pts, hull = initial_triangulation(random_points(25, 3)); lawson(tri, pts)
    adj, W, q = adjacency(tri, len(pts)), (-10, 110, -10, 110), (30.5, 70.2)
    V, E, Rr = build_voronoi(tri, pts)
    fig, ax = plt.subplots(2, 2, figsize=(11, 11))
    
    for a in ax.flat: draw(tri, pts, "", a)
    draw_voronoi(V, E, Rr, ax[0][0], W); ax[0][0].set_title("Delaunay + Voronoi")
    (p, r), d = closest_pair(tri, pts); ax[0][1].plot(*zip(p, r), "b-", lw=3); ax[0][1].set_title(f"P1 d={d:.2f}")
    mst, L = minimum_spanning_tree(tri, pts)
    
    for i, j in mst: ax[1][0].plot(*zip(pts[i], pts[j]), "g-", lw=2.5)
    ax[1][0].set_title(f"P2 MST L={L:.1f}")
    draw_voronoi(V, E, Rr, ax[1][1], W)
    i, dq = nearest_neighbor(q, pts, adj); ax[1][1].plot(*zip(q, pts[i]), "b-"); ax[1][1].plot(*q, "bx")
    c, rad = largest_empty_circle((V, E, Rr), pts, W, adj)
    ax[1][1].add_patch(plt.Circle(c, rad, fill=False, color="blue")); ax[1][1].set_title(f"P3 (x) y P4 (circle r={rad:.1f})")
    fig.savefig("problems.png", dpi=130)