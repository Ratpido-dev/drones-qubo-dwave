"""Affectation multi-drones sous contrainte de batterie : MILP vs QUBO.

x[i,j] = 1 si la tache i est confiee au drone j.
min  sum c[i,j] x[i,j]
s.c. sum_j x[i,j] = 1                (chaque tache faite une fois)
     sum_i e[i,j] x[i,j] <= B[j]      (batterie du drone j)

Lancement : python drone_qubo.py   (ecrit results.json)
"""
import math, random, time, json, sys
import dimod, pulp
from dwave.samplers import SimulatedAnnealingSampler


def instance(n, m, seed):
    rnd = random.Random(seed)
    depots = [(rnd.uniform(0, 10), rnd.uniform(0, 10)) for _ in range(m)]
    tasks = [(rnd.uniform(0, 10), rnd.uniform(0, 10)) for _ in range(n)]
    c, e = {}, {}
    for i, t in enumerate(tasks):
        for j, d in enumerate(depots):
            dist = math.dist(t, d)
            c[i, j] = round(2 * dist, 1)               # cout = aller-retour (km)
            e[i, j] = max(1, round(3 * dist + rnd.randint(2, 6)))  # energie (%)
    # batterie : ~ 1.3 x la charge moyenne pour rendre la contrainte active
    tot = sum(min(e[i, j] for j in range(m)) for i in range(n))
    B = [math.ceil(1.3 * tot / m)] * m
    return c, e, B


def milp(n, m, c, e, B):
    p = pulp.LpProblem("gap", pulp.LpMinimize)
    x = {(i, j): pulp.LpVariable(f"x_{i}_{j}", cat="Binary") for i in range(n) for j in range(m)}
    p += pulp.lpSum(c[k] * x[k] for k in x)
    for i in range(n):
        p += pulp.lpSum(x[i, j] for j in range(m)) == 1
    for j in range(m):
        p += pulp.lpSum(e[i, j] * x[i, j] for i in range(n)) <= B[j]
    t = time.time()
    p.solve(pulp.PULP_CBC_CMD(msg=0))
    return pulp.value(p.objective), time.time() - t


def qubo(n, m, c, e, B, A, mode="slack", lam=(0.96, 0.0371), norm=True):
    ebar = sum(e.values()) / len(e) if norm else 1.0   # normalisation de la contrainte
    bqm = dimod.BinaryQuadraticModel("BINARY")
    for (i, j), v in c.items():
        bqm.add_variable(f"x_{i}_{j}", v)
    for i in range(n):
        bqm.add_linear_equality_constraint(
            [(f"x_{i}_{j}", 1) for j in range(m)], lagrange_multiplier=A, constant=-1)
    for j in range(m):
        terms = [(f"x_{i}_{j}", e[i, j]) for i in range(n)]
        if mode == "slack":
            bqm.add_linear_inequality_constraint(
                terms, lagrange_multiplier=A / ebar**2, label=f"bat_{j}", ub=B[j])
        else:  # penalisation desequilibree : h = B - sum e x >= 0
            l1, l2 = lam
            h = dimod.BinaryQuadraticModel({v: -w for v, w in terms}, {}, B[j], "BINARY")
            bqm += (-A * l1 / ebar) * h
            bqm += (A * l2 / ebar**2) * (h * h)
    return bqm


def evaluate(sampleset, n, m, c, e, B, opt):
    feas, best = 0, None
    for s in sampleset.samples():
        ok = all(sum(s[f"x_{i}_{j}"] for j in range(m)) == 1 for i in range(n)) and \
             all(sum(e[i, j] * s[f"x_{i}_{j}"] for i in range(n)) <= B[j] for j in range(m))
        if ok:
            feas += 1
            val = sum(c[i, j] * s[f"x_{i}_{j}"] for i in range(n) for j in range(m))
            best = val if best is None else min(best, val)
    rate = feas / len(sampleset)
    gap = None if best is None else 100 * (best - opt) / opt
    return rate, gap


def main():
    sizes = [(5, 2), (8, 3), (10, 3), (12, 4), (15, 4), (20, 5)]
    factors = [0.5, 1, 2, 5, 10]
    sa = SimulatedAnnealingSampler()
    out = {"size": [], "penalty": []}
    for (n, m) in sizes:
        c, e, B = instance(n, m, seed=n * 10 + m)
        opt, t_milp = milp(n, m, c, e, B)
        cmax = max(c.values())
        bq_s = qubo(n, m, c, e, B, A=2 * cmax, mode="slack")
        bq_u = qubo(n, m, c, e, B, A=2 * cmax, mode="unbal")
        row = dict(n=n, m=m, x=n * m, B=B[0],
                   slack_vars=len(bq_s.variables) - n * m,
                   vars_slack=len(bq_s.variables), quad_slack=bq_s.num_interactions,
                   vars_unbal=len(bq_u.variables), quad_unbal=bq_u.num_interactions,
                   opt=round(opt, 1), t_milp=round(t_milp, 3))
        out["size"].append(row)
        print(row, flush=True)
        for mode in ("slack", "unbal"):
            for f in factors:
                bqm = qubo(n, m, c, e, B, A=f * cmax, mode=mode)
                t = time.time()
                ss = sa.sample(bqm, num_reads=200, num_sweeps=2000, seed=1)
                dt = time.time() - t
                rate, gap = evaluate(ss, n, m, c, e, B, opt)
                r = dict(n=n, m=m, mode=mode, factor=f, feas=round(100 * rate, 1),
                         gap=None if gap is None else round(gap, 1), t=round(dt, 2))
                out["penalty"].append(r)
                print(r, flush=True)
    json.dump(out, open(sys.argv[1] if len(sys.argv) > 1 else "results.json", "w"), indent=1)


if __name__ == "__main__":
    main()
