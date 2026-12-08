import math, random, time
import matplotlib.pyplot as plt
from group_project import initial_triangulation, lawson, closest_pair, minimum_spanning_tree, nearest_neighbor, adjacency

R = 10**6
def uniform(rnd):  return (rnd.randint(0, R), rnd.randint(0, R))
def cluster(rnd):  return (int(rnd.gauss(R/2, R/10)), int(rnd.gauss(R/2, R/10)))
def circle(rnd):
    a = rnd.uniform(0, 6.2832); return (int(R/2 + R/2.1*math.cos(a)), int(R/2 + R/2.1*math.sin(a)))
DISTS = {"uniform": uniform, "cluster": cluster, "circunference": circle}

def instance(gen, n, seed):
    rnd, d = random.Random(seed), {}
    while len(d) < n: p = gen(rnd); d.setdefault(p[0], p)  # x distintas: evita 3 primeros colineales
    return list(d.values())

def timed(f, *a):
    t = time.perf_counter(); r = f(*a); return r, time.perf_counter() - t

sizes, seeds = [50, 100, 200, 400, 800, 1600], range(3)
res = {k: {m: [] for m in ("flips", "tests", "init", "lawson")} for k in DISTS}
for name, gen in DISTS.items():
    for n in sizes:
        acc = {m: 0 for m in res[name]}
        for s in seeds:
            (tri, pts, _), t1 = timed(initial_triangulation, instance(gen, n, s))
            (fl, te), t2 = timed(lawson, tri, pts)
            for m, v in zip(acc, (fl, te, t1, t2)): acc[m] += v / len(seeds)
        for m in acc: res[name][m].append(acc[m])
        print(name, n, {m: round(v, 4) for m, v in acc.items()})

fig, ax = plt.subplots(1, 3, figsize=(15, 4))
for k, (m, title) in enumerate((("flips", "Flips"), ("tests", "Tests in-circle"), ("lawson", "Time Lawson (s)"))):
    for name in DISTS: ax[k].loglog(sizes, res[name][m], "o-", label=name)
    ax[k].set(title=title, xlabel="n"); ax[k].legend()
fig.savefig("experiments.png", dpi=130)

print("\nn  | P1 Delaunay / brute | P2 Delaunay | P3 per consultation(s)")
rnd = random.Random(0)
for n in (100, 200, 400, 800):
    tri, pts, _ = initial_triangulation(instance(uniform, n, 0)); lawson(tri, pts); adj = adjacency(tri, n)
    qs = [(rnd.uniform(0, R), rnd.uniform(0, R)) for _ in range(200)]
    _, a = timed(closest_pair, tri, pts)
    _, b = timed(lambda: min(math.dist(p, q) for p in pts for q in pts if p != q))
    _, c = timed(minimum_spanning_tree, tri, pts)
    _, d = timed(lambda: [nearest_neighbor(q, pts, adj) for q in qs])
    _, e = timed(lambda: [min(math.dist(q, p) for p in pts) for q in qs])
    print(f"{n:4d} | {a:.5f} / {b:.5f} | P2 {c:.5f} | {d/200:.7f} / {e/200:.7f}")
