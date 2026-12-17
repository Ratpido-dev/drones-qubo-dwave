"""Affectation sous batterie : recalibrage de la penalisation desequilibree.

On reprend les instances de drone_qubo.py et on balaie les coefficients (l1, l2) de
la penalite  -l1*h + l2*h^2  (h = B - sum e x, normalise par la consommation moyenne),
a comparer avec l'encodage par bits d'ecart (A = 2 cmax).
Lancement : python recalibrage.py   (ecrit results_recalibrage.json)
"""
import json, time
from multiprocessing import Pool
from dwave.samplers import SimulatedAnnealingSampler
from drone_qubo import instance, milp, qubo, evaluate

TAILLES = [(5, 2), (10, 3), (15, 4), (20, 5)]
L1 = (0.5, 1.0, 2.0, 4.0)
L2 = (0.05, 0.1, 0.25, 0.5, 1.0)


def essai(args):
    n, m, mode, lam = args
    c, e, B = instance(n, m, seed=n * 10 + m)
    opt, _ = milp(n, m, c, e, B)
    cmax = max(c.values())
    bqm = qubo(n, m, c, e, B, A=2 * cmax, mode=mode, lam=lam or (0.96, 0.0371))
    t = time.time()
    ss = SimulatedAnnealingSampler().sample(bqm, num_reads=200, num_sweeps=2000, seed=1)
    rate, gap = evaluate(ss, n, m, c, e, B, opt)
    return dict(n=n, m=m, mode=mode, lam=lam, nvar=bqm.num_variables,
                feas=round(100 * rate, 1), gap=None if gap is None else round(gap, 1),
                t=round(time.time() - t, 2))


if __name__ == "__main__":
    taches = [(n, m, "slack", None) for n, m in TAILLES]
    taches += [(n, m, "unbal", (0.96, 0.0371)) for n, m in TAILLES]
    taches += [(n, m, "unbal", (a, b)) for n, m in TAILLES for a in L1 for b in L2]
    with Pool(4) as pool:
        res = pool.map(essai, taches)
    json.dump(res, open("results_recalibrage.json", "w"), indent=1)
    for r in res:
        print(r)
