"""Probleme commun : un camion s'arrete, ses drones livrent les colis un par un.
On minimise le makespan (instant ou le dernier drone est revenu au camion).

Formulation indexee par le temps :
  x[i,k,t] = 1 si le drone k commence la livraison du colis i a l'instant t
  z[tau]   = 1 si le makespan vaut tau

H =        sum_tau tau * z[tau]                                     (objectif)
    + A * sum_i (sum_{k,t} x[i,k,t] - 1)^2                          (chaque colis une fois)
    + A * (sum_tau z[tau] - 1)^2                                    (un seul makespan)
    + A * sum_k sum_{(i,t),(j,s) qui se chevauchent} x[i,k,t] x[j,k,s]   (un colis a la fois)
    + A * sum_{i,k,t} x[i,k,t] * sum_{tau < t + d_i} z[tau]         (fin avant le makespan)
    + A * sum_{(i,j) in P} sum x[i,.,t] x[j,.,s] pour s < t + d_i   (precedence i avant j)
"""
import itertools, json, math, random, sys, time
import dimod
from dwave.samplers import SimulatedAnnealingSampler

# Parametres physiques (une unite de temps = 1 minute)
V_CROISIERE = 15.0   # m/s
V_VERTICALE = 3.0    # m/s
ALTITUDE = 50.0      # m
T_DEPOT = 30.0       # s pour poser le colis


def duree(dist_m):
    """montee + aller + descente/depot + remontee + retour + descente, en minutes."""
    s = 4 * ALTITUDE / V_VERTICALE + 2 * dist_m / V_CROISIERE + T_DEPOT
    return max(1, math.ceil(s / 60))


def instance(n, seed):
    rnd = random.Random(seed)
    d = []
    for _ in range(n):
        r = 3000 * math.sqrt(rnd.random())   # client uniforme dans un disque de 3 km
        d.append(duree(r))
    return d


def lpt(d, m):
    """Heuristique LPT (plus long d'abord) : borne superieure du makespan."""
    charge = [0] * m
    for di in sorted(d, reverse=True):
        k = charge.index(min(charge))
        charge[k] += di
    return max(charge)


def optimum(d, m):
    """Optimum exact par enumeration des affectations (petites instances)."""
    best = sum(d)
    for aff in itertools.product(range(m), repeat=len(d)):
        if aff[0] != 0:          # symetrie : le colis 0 va au drone 0
            continue
        charge = [0] * m
        for i, k in enumerate(aff):
            charge[k] += d[i]
        best = min(best, max(charge))
    return best


def build_bqm(d, m, T, A, prec=()):
    n = len(d)
    bqm = dimod.BinaryQuadraticModel("BINARY")
    X = {(i, k, t): f"x_{i}_{k}_{t}" for i in range(n) for k in range(m)
         for t in range(T - d[i] + 1)}
    Z = {tau: f"z_{tau}" for tau in range(1, T + 1)}
    for tau, v in Z.items():
        bqm.add_variable(v, tau)
    for v in X.values():
        bqm.add_variable(v, 0.0)
    for i in range(n):
        bqm.add_linear_equality_constraint(
            [(X[key], 1) for key in X if key[0] == i], lagrange_multiplier=A, constant=-1)
    bqm.add_linear_equality_constraint([(v, 1) for v in Z.values()],
                                       lagrange_multiplier=A, constant=-1)
    # un seul colis a la fois par drone
    keys = list(X)
    for a in range(len(keys)):
        i, k, t = keys[a]
        for b in range(a + 1, len(keys)):
            j, k2, s = keys[b]
            if k2 != k or i == j:
                continue
            if t < s + d[j] and s < t + d[i]:
                bqm.add_quadratic(X[keys[a]], X[keys[b]], A)
    # la livraison doit finir avant le makespan choisi
    for (i, k, t), v in X.items():
        for tau in range(1, t + d[i]):
            bqm.add_quadratic(v, Z[tau], A)
    # precedence : le colis j ne part pas avant le retour du colis i
    for i, j in prec:
        for (i1, k1, t), v in X.items():
            if i1 != i:
                continue
            for (j1, k2, s), w in X.items():
                if j1 == j and s < t + d[i]:
                    bqm.add_quadratic(v, w, A)
    return bqm, X, Z


def decode(sample, d, m, X, Z, prec=()):
    starts = {}
    for (i, k, t), v in X.items():
        if sample[v]:
            starts.setdefault(i, []).append((k, t))
    if len(starts) != len(d) or any(len(s) != 1 for s in starts.values()):
        return None
    for i, j in itertools.combinations(range(len(d)), 2):
        (ki, ti), (kj, tj) = starts[i][0], starts[j][0]
        if ki == kj and ti < tj + d[j] and tj < ti + d[i]:
            return None
    for i, j in prec:
        if starts[j][0][1] < starts[i][0][1] + d[i]:
            return None
    return max(starts[i][0][1] + d[i] for i in starts)


def run(n, m, seed, A_mult=1.0, reads=200, sweeps=2000, marge=1.25):
    d = instance(n, seed)
    opt = optimum(d, m)
    T = math.ceil(marge * lpt(d, m))   # horizon avec marge : le makespan reste a optimiser
    bqm, X, Z = build_bqm(d, m, T, A_mult * T)
    t0 = time.time()
    ss = SimulatedAnnealingSampler().sample(bqm, num_reads=reads, num_sweeps=sweeps, seed=seed)
    dt = time.time() - t0
    cms = [decode(s, d, m, X, Z) for s in ss.samples()]
    ok = [c for c in cms if c is not None]
    return dict(n=n, m=m, d=d, opt=opt, T=T, nx=len(X), nz=len(Z),
                quad=bqm.num_interactions, feas=len(ok) / reads,
                best=min(ok) if ok else None,
                pct_opt=sum(c == opt for c in ok) / reads, time=dt)


def exemple():
    """Exemple du rapport : 4 colis, 2 drones, d = (3, 2, 2, 3)."""
    d, m = [3, 2, 2, 3], 2
    bqm, X, Z = build_bqm(d, m, 6, 6.0)
    ss = SimulatedAnnealingSampler().sample(bqm, num_reads=100, num_sweeps=2000, seed=1)
    best = ss.first.sample
    print("variables", bqm.num_variables, "interactions", bqm.num_interactions)
    print("makespan", decode(best, d, m, X, Z),
          sorted(k for k, v in X.items() if best[v]))
    # avec precedence : colis 2 (indice 1) apres colis 1 (indice 0)
    bqm, X, Z = build_bqm(d, m, 7, 7.0, prec=[(0, 1)])
    ss = SimulatedAnnealingSampler().sample(bqm, num_reads=100, num_sweeps=2000, seed=1)
    best = ss.first.sample
    print("avec precedence 1->2 : makespan", decode(best, d, m, X, Z, [(0, 1)]),
          sorted(k for k, v in X.items() if best[v]))


if __name__ == "__main__":
    exemple()
    res = []
    for n, m in [(4, 2), (6, 2), (6, 3), (8, 3), (10, 3)]:
        r = run(n, m, seed=42)
        res.append(r)
        print({k: v for k, v in r.items() if k != "d"}, file=sys.stderr)
    for A in (0.5, 1, 2, 5):
        r = run(8, 3, seed=42, A_mult=A)
        r["A_mult"] = A
        res.append(r)
        print("A", A, r["feas"], r["best"], r["opt"], file=sys.stderr)
    json.dump(res, open("results_makespan.json", "w"), indent=1)
