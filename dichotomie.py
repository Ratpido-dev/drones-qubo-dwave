"""Descente sur l'horizon contre recherche dichotomique.

La formulation B resout une suite de QUBO de faisabilite H_B(T). La descente part d'un horizon
realisable et repart de C - 1 a chaque solution de makespan C. La dichotomie encadre le plus petit
horizon realisable entre la borne inferieure lb et l'horizon de depart, et teste le milieu.
Les deux sont comparees en partant de LPT et en partant d'une borne grossiere
(somme des durees / nombre de drones + plus longue duree), sur les instances de exp_distance.

Lancement : python dichotomie.py   (ecrit results_dichotomie.json)
"""
import json, math, time
from multiprocessing import Pool

from livraison import (PAS, build_bqm, decode, discretise, fin_compacte, instance_disque, lpt,
                       sa)


def resout(u, m, T, seed):
    """Un appel au recuit sur H_B(T) : meilleur makespan compacte trouve, ou None."""
    bqm, X, _ = build_bqm(u, m, T, A=1.0, avec_z=False)
    t0 = time.time()
    ss = sa(bqm, seed)
    dt = time.time() - t0
    ok = [s for s in (decode(x, u, m, X) for x in ss.samples()) if s is not None]
    return (min(fin_compacte(s, u, m) for s in ok) if ok else None), dt, bqm.num_variables


def descente(u, m, seed, T0):
    lb = max(math.ceil(sum(u) / m), max(u))
    T, best, appels, t, nv = T0, None, 0, 0.0, []
    while T >= lb:
        c, dt, n = resout(u, m, T, seed)
        appels += 1; t += dt; nv.append(n)
        if c is None:
            if best is not None:
                break
            T += 1
            continue
        best, T = c, c - 1
    return dict(cmax=best, appels=appels, t=t, nvar_max=max(nv))


def dichotomie(u, m, seed, T0):
    lb = max(math.ceil(sum(u) / m), max(u))
    best, appels, t, nv = None, 0, 0.0, []
    T = T0
    while best is None:                      # premier horizon realisable
        c, dt, n = resout(u, m, T, seed)
        appels += 1; t += dt; nv.append(n)
        best = c
        T += 1
    lo, hi = lb, best                        # le plus petit horizon realisable est dans [lo, hi]
    while lo < hi:
        mid = (lo + hi) // 2
        c, dt, n = resout(u, m, mid, seed)
        appels += 1; t += dt; nv.append(n)
        if c is None:
            lo = mid + 1
        else:
            best = hi = c
    return dict(cmax=best, appels=appels, t=t, nvar_max=max(nv))


def exp(args):
    n, m, R, seed = args
    u = discretise(instance_disque(n, R, seed)["d_s"], PAS[R])
    lb = max(math.ceil(sum(u) / m), max(u))
    T_lpt = lpt(u, m)[0]
    T_gros = math.ceil(sum(u) / m) + max(u)
    return dict(n=n, m=m, R=R, seed=seed, lb=lb, lpt=T_lpt, gros=T_gros,
                desc_lpt=descente(u, m, seed, T_lpt), dicho_lpt=dichotomie(u, m, seed, T_lpt),
                desc_gros=descente(u, m, seed, T_gros), dicho_gros=dichotomie(u, m, seed, T_gros))


if __name__ == "__main__":
    taches = [(n, 3, R, s) for R in (3, 6, 10) for n in (6, 8, 10, 12) for s in range(1, 6)]
    t0 = time.time()
    with Pool(8) as pool:
        out = pool.map(exp, taches)
    json.dump(out, open("results_dichotomie.json", "w"), indent=1)
    print("dichotomie", len(taches), "instances", round(time.time() - t0), "s")
