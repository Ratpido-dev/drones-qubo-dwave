"""Probleme commun : livraison de colis par drones depuis un camion arrete.

Par rapport a makespan_qubo.py :
  - duree d'une livraison avec des vitesses differentes selon la phase
    (montee / descente, avec ou sans colis, croisiere chargee ou a vide) ;
  - instances plus etendues (rayon de 3, 6 et 10 km) et durees de variance 5 ou 10 ;
  - pas de temps adapte a la distance et erreur de discretisation mesuree ;
  - deux formulations QUBO : avec variables z (makespan dans l'objectif) et
    par descente sur l'horizon (suite de QUBO de faisabilite) ;
  - batterie : nombre maximal de colis par charge, ou energie par colis ;
  - methode exacte (MILP, CBC) et methode approchee (LPT) pour comparaison.

Lancement : python livraison.py   (ecrit results_livraison.json)
"""
import itertools, json, math, random, sys, time
from multiprocessing import Pool

import dimod, pulp
from dwave.samplers import SimulatedAnnealingSampler

ALT = 50.0                 # altitude de croisiere (m)
V_MONTEE_CHARGE = 2.0      # m/s, decollage avec colis (le plus lent)
V_DESCENTE_CHARGE = 3.0    # m/s, descente vers le client avec colis
V_MONTEE_VIDE = 3.0        # m/s, remontee apres depot
V_DESCENTE_VIDE = 4.0      # m/s, atterrissage sur le camion
V_CROISIERE_CHARGE = 12.0  # m/s, aller avec colis
V_CROISIERE_VIDE = 18.0    # m/s, retour sans colis
T_DEPOT = 30.0             # s

READS, SWEEPS = 100, 2000


def duree_s(dist_m):
    """Duree d'une livraison (s) avec des vitesses differentes par phase."""
    return (ALT / V_MONTEE_CHARGE + dist_m / V_CROISIERE_CHARGE + ALT / V_DESCENTE_CHARGE
            + T_DEPOT
            + ALT / V_MONTEE_VIDE + dist_m / V_CROISIERE_VIDE + ALT / V_DESCENTE_VIDE)


def duree_s_ancienne(dist_m, v=15.0, vz=3.0):
    """Formule du rapport a mi-parcours : une seule vitesse verticale et horizontale."""
    return 4 * ALT / vz + 2 * dist_m / v + T_DEPOT


def energie(dist_m, masse_kg):
    """Energie d'une livraison en % de batterie (modele simple, lineaire)."""
    return round(8 + 6 * dist_m / 1000 * (1 + 0.3 * masse_kg))


def instance_disque(n, R_km, seed):
    rnd = random.Random(seed)
    dist = [R_km * 1000 * math.sqrt(rnd.random()) for _ in range(n)]
    masse = [round(rnd.uniform(0.5, 2.5), 1) for _ in range(n)]
    return dict(dist=dist, masse=masse, d_s=[duree_s(x) for x in dist])


def instance_variance(n, var, seed, moy=8.0):
    """Durees (en minutes) tirees selon une loi normale de moyenne moy et de variance var."""
    rnd = random.Random(seed)
    d = [max(1, round(rnd.gauss(moy, math.sqrt(var)))) for _ in range(n)]
    return dict(d_s=[60.0 * x for x in d])


def discretise(d_s, pas_min):
    return [max(1, math.ceil(x / (60 * pas_min) - 1e-9)) for x in d_s]


def lpt(d, m, cap=None, w=None):
    """Plus long d'abord ; cap = capacite par drone (en nombre ou en energie w)."""
    w = w or [1] * len(d)
    charge, conso, aff = [0] * m, [0] * m, [None] * len(d)
    for i in sorted(range(len(d)), key=lambda i: -d[i]):
        cand = [k for k in range(m) if cap is None or conso[k] + w[i] <= cap]
        if not cand:
            return None, None
        k = min(cand, key=lambda k: charge[k])
        charge[k] += d[i]; conso[k] += w[i]; aff[i] = k
    return max(charge), aff


def milp_affectation(d, m, cap=None, w=None, limite=60):
    """Optimum exact (durees reelles) : P||Cmax, avec batterie eventuelle."""
    n = len(d)
    w = w or [1] * n
    p = pulp.LpProblem("pcmax", pulp.LpMinimize)
    y = {(i, k): pulp.LpVariable(f"y_{i}_{k}", cat="Binary") for i in range(n) for k in range(m)}
    C = pulp.LpVariable("C", lowBound=0)
    p += C
    for i in range(n):
        p += pulp.lpSum(y[i, k] for k in range(m)) == 1
    for k in range(m):
        p += pulp.lpSum(d[i] * y[i, k] for i in range(n)) <= C
        if cap is not None:
            p += pulp.lpSum(w[i] * y[i, k] for i in range(n)) <= cap
    p += y[0, 0] == 1                       # symetrie entre drones identiques
    t = time.time()
    st = p.solve(pulp.PULP_CBC_CMD(msg=0, timeLimit=limite))
    if pulp.LpStatus[st] != "Optimal":
        return None, time.time() - t
    return pulp.value(C), time.time() - t


def milp_temps(u, m, T, prec=(), limite=120):
    """Optimum exact du probleme discretise, formulation indexee par le temps (precedence)."""
    n = len(u)
    p = pulp.LpProblem("ti", pulp.LpMinimize)
    x = {(i, k, t): pulp.LpVariable(f"x_{i}_{k}_{t}", cat="Binary")
         for i in range(n) for k in range(m) for t in range(T - u[i] + 1)}
    C = pulp.LpVariable("C", lowBound=0)
    p += C
    for i in range(n):
        p += pulp.lpSum(v for (a, _, _), v in x.items() if a == i) == 1
    for k in range(m):
        for t in range(T):
            p += pulp.lpSum(v for (i, kk, s), v in x.items()
                            if kk == k and s <= t < s + u[i]) <= 1
    for (i, k, t), v in x.items():
        p += C >= (t + u[i]) * v
    S = {i: pulp.lpSum(t * v for (a, _, t), v in x.items() if a == i) for i in range(n)}
    for i, j in prec:
        p += S[j] >= S[i] + u[i]
    t0 = time.time()
    st = p.solve(pulp.PULP_CBC_CMD(msg=0, timeLimit=limite))
    if pulp.LpStatus[st] != "Optimal":
        return None, time.time() - t0
    return round(pulp.value(C)), time.time() - t0


def liste_precedence(u, m, prec):
    """Heuristique de liste : ordre LPT compatible avec la precedence."""
    n = len(u)
    preds = {j: [i for i, jj in prec if jj == j] for j in range(n)}
    fin, libre, faits = {}, [0] * m, set()
    while len(faits) < n:
        dispo = [j for j in range(n) if j not in faits and all(i in faits for i in preds[j])]
        j = max(dispo, key=lambda j: u[j])
        pret = max([fin[i] for i in preds[j]], default=0)
        k = min(range(m), key=lambda k: max(libre[k], pret))
        debut = max(libre[k], pret)
        fin[j] = debut + u[j]; libre[k] = fin[j]; faits.add(j)
    return max(fin.values())


def build_bqm(u, m, T, A, avec_z=True, prec=(), cap=None, w=None):
    """x_{i,k,t} = 1 si le drone k commence le colis i a l'instant t (t + u_i <= T)."""
    n = len(u)
    bqm = dimod.BinaryQuadraticModel("BINARY")
    X = {(i, k, t): f"x_{i}_{k}_{t}" for i in range(n) for k in range(m)
         for t in range(T - u[i] + 1)}
    for v in X.values():
        bqm.add_variable(v, 0.0)
    Z = {}
    if avec_z:
        Z = {tau: f"z_{tau}" for tau in range(1, T + 1)}
        for tau, v in Z.items():
            bqm.add_variable(v, tau)
        bqm.add_linear_equality_constraint([(v, 1) for v in Z.values()],
                                           lagrange_multiplier=A, constant=-1)
        for (i, k, t), v in X.items():
            for tau in range(1, t + u[i]):
                bqm.add_quadratic(v, Z[tau], A)
    for i in range(n):
        bqm.add_linear_equality_constraint(
            [(X[key], 1) for key in X if key[0] == i], lagrange_multiplier=A, constant=-1)
    par_drone = {k: [key for key in X if key[1] == k] for k in range(m)}
    for k, keys in par_drone.items():
        for a in range(len(keys)):
            i, _, t = keys[a]
            for b in range(a + 1, len(keys)):
                j, _, s = keys[b]
                if i != j and t < s + u[j] and s < t + u[i]:
                    bqm.add_quadratic(X[keys[a]], X[keys[b]], A)
    for i, j in prec:
        for (i1, _, t), v in X.items():
            if i1 != i:
                continue
            for (j1, _, s), vv in X.items():
                if j1 == j and s < t + u[i]:
                    bqm.add_quadratic(v, vv, A)
    if cap is not None:
        w = w or [1] * n
        wbar = sum(w) / n
        for k, keys in par_drone.items():
            bqm.add_linear_inequality_constraint(
                [(X[key], w[key[0]]) for key in keys],
                lagrange_multiplier=A / wbar ** 2, label=f"bat_{k}", ub=cap)
    return bqm, X, Z


def decode(sample, u, m, X, prec=(), cap=None, w=None):
    dep = {}
    for (i, k, t), v in X.items():
        if sample[v]:
            dep.setdefault(i, []).append((k, t))
    if len(dep) != len(u) or any(len(s) != 1 for s in dep.values()):
        return None
    dep = {i: s[0] for i, s in dep.items()}
    for i, j in itertools.combinations(range(len(u)), 2):
        (ki, ti), (kj, tj) = dep[i], dep[j]
        if ki == kj and ti < tj + u[j] and tj < ti + u[i]:
            return None
    for i, j in prec:
        if dep[j][1] < dep[i][1] + u[i]:
            return None
    if cap is not None:
        w = w or [1] * len(u)
        for k in range(m):
            if sum(w[i] for i in dep if dep[i][0] == k) > cap:
                return None
    return dep


def makespan_reel(dep, d_s, m):
    """Makespan en minutes avec les durees reelles : chaque drone enchaine ses colis."""
    return max(sum(d_s[i] for i in dep if dep[i][0] == k) for k in range(m)) / 60


def sa(bqm, seed):
    return SimulatedAnnealingSampler().sample(bqm, num_reads=READS, num_sweeps=SWEEPS, seed=seed)


def fin_brute(dep, u):
    return max(dep[i][1] + u[i] for i in dep)


def fin_compacte(dep, u, m):
    """Sans precedence, on supprime les attentes : chaque drone enchaine ses colis."""
    return max(sum(u[i] for i in dep if dep[i][0] == k) for k in range(m))


def qubo_z(u, d_s, m, seed, marge=1.25, **kw):
    T = math.ceil(marge * lpt(u, m)[0])
    bqm, X, Z = build_bqm(u, m, T, A=T, avec_z=True, **kw)
    t0 = time.time()
    ss = sa(bqm, seed)
    dt = time.time() - t0
    sols = [decode(s, u, m, X, **kw) for s in ss.samples()]
    ok = [s for s in sols if s is not None]
    best = min(ok, key=lambda dep: fin_brute(dep, u)) if ok else None
    return dict(T=T, nvar=bqm.num_variables, nquad=bqm.num_interactions,
                feas=len(ok) / len(sols),
                cmax=None if best is None else fin_brute(best, u),
                compact=None if not ok else min(fin_compacte(d, u, m) for d in ok),
                reel=None if not ok else min(makespan_reel(d, d_s, m) for d in ok), t=dt)


def qubo_descente(u, d_s, m, seed, T0=None, prec=(), **kw):
    """Suite de QUBO de faisabilite : on baisse l'horizon tant qu'une solution est trouvee.
    Si aucune solution n'est trouvee a l'horizon de depart, on l'augmente (au plus +25 %)."""
    T = T0 or lpt(u, m)[0]
    Tmax = math.ceil(1.25 * T)
    lb = max(math.ceil(sum(u) / m), max(u))
    best, appels, t_tot, taille, feas0, monte = None, 0, 0.0, None, None, 0
    while lb <= T <= Tmax:
        bqm, X, _ = build_bqm(u, m, T, A=1.0, avec_z=False, prec=prec, **kw)
        if taille is None:
            taille = (bqm.num_variables, bqm.num_interactions)
        t0 = time.time()
        ss = sa(bqm, seed)
        t_tot += time.time() - t0
        appels += 1
        sols = [decode(s, u, m, X, prec=prec, **kw) for s in ss.samples()]
        ok = [s for s in sols if s is not None]
        if feas0 is None:
            feas0 = len(ok) / len(sols)
        if not ok:
            if best is not None:
                break
            T += 1; monte += 1
            continue
        val = (lambda d: fin_brute(d, u)) if prec else (lambda d: fin_compacte(d, u, m))
        cand = min(ok, key=val)
        best = cand
        T = val(cand) - 1
    return dict(nvar=taille[0], nquad=taille[1], feas=feas0, appels=appels, monte=monte,
                t=t_tot,
                cmax=None if best is None else (fin_brute(best, u) if prec else fin_compacte(best, u, m)),
                reel=None if best is None else makespan_reel(best, d_s, m))


PAS = {3: 1, 6: 2, 10: 3}


def exp_distance(args):
    n, m, R, seed = args
    inst = instance_disque(n, R, seed)
    d_s = inst["d_s"]
    u = discretise(d_s, PAS[R])
    opt_reel, t_milp = milp_affectation([x / 60 for x in d_s], m)
    lpt_reel = lpt([x / 60 for x in d_s], m)[0]
    return dict(exp="distance", n=n, m=m, R=R, pas=PAS[R], seed=seed, u=u,
                dmin=min(d_s) / 60, dmax=max(d_s) / 60,
                opt_reel=opt_reel, t_milp=t_milp, lpt_reel=lpt_reel,
                opt_disc=milp_affectation(u, m)[0], lpt_disc=lpt(u, m)[0],
                z=qubo_z(u, d_s, m, seed), desc=qubo_descente(u, d_s, m, seed))


def exp_variance(args):
    n, m, var, seed = args
    d_s = instance_variance(n, var, seed)["d_s"]
    u = discretise(d_s, 1)
    return dict(exp="variance", n=n, m=m, var=var, seed=seed, u=u,
                opt=milp_affectation(u, m)[0], lpt=lpt(u, m)[0],
                z=qubo_z(u, d_s, m, seed), desc=qubo_descente(u, d_s, m, seed))


def exp_pas(args):
    """Meme instance (R = 6 km) avec un pas de 1, 2 ou 3 minutes."""
    n, m, pas, seed = args
    d_s = instance_disque(n, 6, seed)["d_s"]
    u = discretise(d_s, pas)
    opt_reel = milp_affectation([x / 60 for x in d_s], m)[0]
    return dict(exp="pas", n=n, m=m, pas=pas, seed=seed, u=u, opt_reel=opt_reel,
                opt_disc_min=pas * milp_affectation(u, m)[0],
                desc=qubo_descente(u, d_s, m, seed))


def exp_batterie(args):
    """mode "colis" : param = K ; mode "energie" : E = param x energie totale / m."""
    n, m, mode, param, seed = args
    inst = instance_disque(n, 3, seed)
    d_s = inst["d_s"]
    u = discretise(d_s, 1)
    w = [1] * n if mode == "colis" else [energie(x, y) for x, y in zip(inst["dist"], inst["masse"])]
    cap = param if mode == "colis" else math.ceil(param * sum(w) / m)
    opt = milp_affectation(u, m, cap=cap, w=w)[0]
    h = lpt(u, m, cap=cap, w=w)[0]
    T0 = h if h is not None else math.ceil(1.25 * lpt(u, m)[0])
    sans = milp_affectation(u, m)[0]
    return dict(exp="batterie", n=n, m=m, mode=mode, param=param, cap=cap, seed=seed, u=u, w=w,
                opt=opt, opt_sans=sans, lpt=h,
                desc=qubo_descente(u, d_s, m, seed, T0=T0, cap=cap, w=w))


def exp_precedence(args):
    n, m, npre, seed = args
    d_s = instance_disque(n, 3, seed)["d_s"]
    u = discretise(d_s, 1)
    rnd = random.Random(seed + 7)
    prec = set()
    while len(prec) < npre:
        i, j = sorted(rnd.sample(range(n), 2))
        prec.add((i, j))
    prec = sorted(prec)
    h = liste_precedence(u, m, prec)
    opt, t_milp = milp_temps(u, m, h, prec)
    return dict(exp="precedence", n=n, m=m, npre=npre, seed=seed, u=u, prec=prec,
                opt=opt, t_milp=t_milp, liste=h,
                desc=qubo_descente(u, d_s, m, seed, T0=h, prec=prec))


def exemple():
    d, m = [3, 2, 2, 3], 2
    print("exemple", qubo_z(d, [60 * x for x in d], m, 1, marge=1.0))
    print("exemple + precedence", qubo_descente(d, [60 * x for x in d], m, 1, T0=7, prec=[(0, 1)]))


def tableau_durees():
    lignes = []
    for km in (0.5, 1, 2, 3, 6, 10):
        x = 1000 * km
        lignes.append(dict(km=km, ancienne=duree_s_ancienne(x) / 60, nouvelle=duree_s(x) / 60,
                           aller=(ALT / V_MONTEE_CHARGE + x / V_CROISIERE_CHARGE
                                  + ALT / V_DESCENTE_CHARGE) / 60,
                           retour=(ALT / V_MONTEE_VIDE + x / V_CROISIERE_VIDE
                                   + ALT / V_DESCENTE_VIDE) / 60))
    return lignes


def relance(nom):
    """Relance une seule serie et la remplace dans results_livraison.json."""
    out = json.load(open("results_livraison.json"))
    f = globals()[nom]
    with Pool(8) as pool:
        out[nom] = pool.map(f, TACHES[nom])
    json.dump(out, open("results_livraison.json", "w"), indent=1)


SEEDS = range(1, 6)
TACHES = {
    "exp_batterie": [(n, 3, mode, cap, s) for n in (8, 10)
                     for mode, cap in (("colis", math.ceil(n / 3)), ("colis", math.ceil(n / 3) + 1),
                                       ("energie", 1.05), ("energie", 1.2))
                     for s in SEEDS],
}


if __name__ == "__main__" and len(sys.argv) > 1:
    relance(sys.argv[1])
elif __name__ == "__main__":
    exemple()
    seeds = range(1, 6)
    taches = {
        exp_distance: [(n, 3, R, s) for R in (3, 6, 10) for n in (6, 8, 10, 12) for s in seeds],
        exp_variance: [(n, 3, v, s) for v in (5, 10) for n in (6, 8, 10, 12) for s in seeds],
        exp_pas: [(10, 3, p, s) for p in (1, 2, 3) for s in seeds],
        exp_batterie: [(n, 3, mode, cap, s) for n in (8, 10)
                       for mode, cap in (("colis", math.ceil(n / 3)), ("colis", math.ceil(n / 3) + 1),
                                         ("energie", 1.05), ("energie", 1.2))
                       for s in seeds],
        exp_precedence: [(n, 3, p, s) for n in (6, 8) for p in (2, 4) for s in seeds],
    }
    out = dict(durees=tableau_durees(), params=dict(reads=READS, sweeps=SWEEPS))
    with Pool(8) as pool:
        for f, args in taches.items():
            t0 = time.time()
            out[f.__name__] = pool.map(f, args)
            print(f.__name__, len(args), "instances", round(time.time() - t0), "s", flush=True)
            json.dump(out, open("results_livraison.json", "w"), indent=1)
