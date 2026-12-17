"""Spectacle de drones en 3D : changer de figure sans collision.

x[i,j] = 1 si le drone i (position p_i) rejoint le point q_j de la figure suivante.
Tous les drones partent ensemble et arrivent ensemble, en ligne droite.
Deux trajectoires i->j et k->l sont en conflit si leur distance minimale au cours du vol
est inferieure a la distance de securite.

Methodes comparees :
  - hongrois sur la distance (exact pour la distance totale, ignore les collisions) ;
  - hongrois sur le carre de la distance (methode de Turpin et al.) ;
  - MILP (CBC) : distance totale minimale sous contraintes d'anticollision (exact) ;
  - QUBO resolu par recuit simule.

Lancement : python spectacle3d.py   (ecrit results_spectacle3d.json)
           python spectacle3d.py fig.pdf   (ajoute la figure de la section 5)
"""
import json, math, sys, time
from multiprocessing import Pool

import numpy as np
import dimod, pulp
from dwave.samplers import SimulatedAnnealingSampler
from scipy.optimize import linear_sum_assignment
from scipy.spatial.transform import Rotation

ECART = 3.0       # espacement des drones dans une figure (m)
SECU = 2.0        # distance de securite (m)
READS, SWEEPS = 100, 2000


def grille_sol(n):
    c = math.ceil(math.sqrt(n))
    pts = [(ECART * (a % c), ECART * (a // c), 0.0) for a in range(n)]
    pts = np.array(pts)
    return pts - [pts[:, 0].mean(), pts[:, 1].mean(), 0]


def sphere(n, centre=(0, 0, 25)):
    r = ECART * math.sqrt(n / (4 * math.pi)) * 1.15 if n > 4 else ECART
    k = np.arange(n) + 0.5
    phi = np.arccos(1 - 2 * k / n)
    th = math.pi * (1 + 5 ** 0.5) * k
    return np.c_[r * np.cos(th) * np.sin(phi), r * np.sin(th) * np.sin(phi),
                 r * np.cos(phi)] + centre


def cube(n, centre=(0, 0, 25)):
    c = math.ceil(n ** (1 / 3))
    pts = np.array([(a, b, e) for a in range(c) for b in range(c) for e in range(c)][:n], float)
    pts = ECART * (pts - pts.mean(0))
    return pts + centre


def transition(nom, n, seed):
    rnd = np.random.default_rng(seed)
    rot = Rotation.random(random_state=seed)
    if nom == "sol-sphere":
        P = grille_sol(n)
        Q = sphere(n)
    else:                                     # sphere -> cube tourne
        P = sphere(n)
        Q = cube(n)
    c = Q.mean(0)
    Q = rot.apply(Q - c) + c + rnd.uniform(-0.3, 0.3, Q.shape)
    return P, Q


VITESSE = 5.0     # m/s, vitesse commune en mode "vitesse"


def conflits(P, Q, mode="vitesse", retards=(0.0,)):
    """Couples de trajectoires en conflit (distance minimale < SECU).
    Une trajectoire est (i, j, r) : le drone i rejoint le point j en partant a l'instant r.
    mode "synchro" : tous partent a 0 et arrivent ensemble (vitesses differentes) ;
    mode "vitesse" : tous volent a VITESSE ; un drone arrive reste en vol stationnaire.
    Le mouvement relatif est lineaire par morceaux entre les instants de depart et
    d'arrivee : on calcule le minimum exact sur chaque morceau.
    Renvoie une liste de (i, j, a, k, l, b), a et b indices de retard."""
    n = len(P)
    D = Q[None, :, :] - P[:, None, :]
    L = np.linalg.norm(D, axis=-1)
    Tm = np.ones_like(L) if mode == "synchro" else np.maximum(L / VITESSE, 1e-9)
    R = np.array(retards)
    out = []
    for i in range(n):
        for k in range(i + 1, n):
            # dimensions : (j, a, l, b)
            ra = R[None, :, None, None]; rb = R[None, None, None, :]
            Ta = Tm[i][:, None, None, None]; Tb = Tm[k][None, None, :, None]
            ts = np.stack(np.broadcast_arrays(0 * ra * Tb, ra + 0 * Tb, ra + Ta + 0 * rb,
                                              rb + 0 * Ta, rb + Tb + 0 * ra), -1)
            ts = np.sort(ts, -1)
            fa = np.clip((ts - ra[..., None]) / Ta[..., None], 0, 1)
            fb = np.clip((ts - rb[..., None]) / Tb[..., None], 0, 1)
            pa = P[i] + fa[..., None] * D[i][:, None, None, None, None, :]
            pb = P[k] + fb[..., None] * D[k][None, None, :, None, None, :]
            r = pa - pb
            r0, r1 = r[..., :-1, :], r[..., 1:, :]
            w = r1 - r0
            ww = (w * w).sum(-1)
            s_ = np.clip(-(w * r0).sum(-1) / np.where(ww > 0, ww, 1), 0, 1)
            dmin = np.linalg.norm(r0 + s_[..., None] * w, axis=-1).min(-1)
            for j, ia, l, ib in zip(*np.nonzero(dmin < SECU)):
                if j != l:
                    out.append((i, int(j), int(ia), k, int(l), int(ib)))
    return out


def couts(P, Q, retards, mode):
    """Cout d'une trajectoire = instant d'arrivee (s) ; en mode synchro, la distance."""
    L = np.linalg.norm(P[:, None, :] - Q[None, :, :], axis=-1)
    if mode == "synchro":
        return L[..., None] + 0 * np.array(retards)
    return L[..., None] / VITESSE + np.array(retards)


def nb_collisions(aff, conf):
    """aff[i] = (j, a)."""
    return sum(1 for i, j, a, k, l, b in conf if aff[i] == (j, a) and aff[k] == (l, b))


def hongrois(M):
    r, c = linear_sum_assignment(M)
    aff = [None] * len(M)
    for i, j in zip(r, c):
        aff[i] = (int(j), 0)
    return aff


def milp(C, conf, limite=600):
    n, _, nr = C.shape
    p = pulp.LpProblem("show", pulp.LpMinimize)
    x = {(i, j, a): pulp.LpVariable(f"x_{i}_{j}_{a}", cat="Binary")
         for i in range(n) for j in range(n) for a in range(nr)}
    p += pulp.lpSum(float(C[key]) * v for key, v in x.items())
    for i in range(n):
        p += pulp.lpSum(x[i, j, a] for j in range(n) for a in range(nr)) == 1
        p += pulp.lpSum(x[j, i, a] for j in range(n) for a in range(nr)) == 1
    for i, j, a, k, l, b in conf:
        p += x[i, j, a] + x[k, l, b] <= 1
    t = time.time()
    st = p.solve(pulp.PULP_CBC_CMD(msg=0, timeLimit=limite))
    dt = time.time() - t
    statut = pulp.LpStatus[st]
    if statut == "Optimal" and p.sol_status != 1:
        statut = "Limite de temps"
    if statut not in ("Optimal", "Limite de temps"):
        return None, None, dt, statut
    aff = [None] * n
    for (i, j, a), v in x.items():
        if v.value() > 0.5:
            aff[i] = (j, a)
    return float(sum(C[i, j, a] for i, (j, a) in enumerate(aff))), aff, dt, statut


def qubo(C, conf, A, B):
    n, _, nr = C.shape
    bqm = dimod.BinaryQuadraticModel("BINARY")
    v = lambda i, j, a: f"x_{i}_{j}_{a}"
    for i in range(n):
        for j in range(n):
            for a in range(nr):
                bqm.add_variable(v(i, j, a), float(C[i, j, a]))
    for i in range(n):
        bqm.add_linear_equality_constraint([(v(i, j, a), 1) for j in range(n) for a in range(nr)],
                                           lagrange_multiplier=A, constant=-1)
        bqm.add_linear_equality_constraint([(v(j, i, a), 1) for j in range(n) for a in range(nr)],
                                           lagrange_multiplier=A, constant=-1)
    for i, j, a, k, l, b in conf:
        bqm.add_quadratic(v(i, j, a), v(k, l, b), B)
    return bqm


def decode(s, n, nr):
    aff = [None] * n
    for i in range(n):
        js = [(j, a) for j in range(n) for a in range(nr) if s[f"x_{i}_{j}_{a}"]]
        if len(js) != 1:
            return None
        aff[i] = js[0]
    return aff if len({j for j, _ in aff}) == n else None


def resout_qubo(C, conf, f, seed):
    n, _, nr = C.shape
    cmax = float(C.max())
    bqm = qubo(C, conf, A=f * cmax, B=f * cmax)
    t = time.time()
    ss = SimulatedAnnealingSampler().sample(bqm, num_reads=READS, num_sweeps=SWEEPS, seed=seed)
    dt = time.time() - t
    perm, ok, best, best_aff = 0, 0, None, None
    for s in ss.samples():
        aff = decode(s, n, nr)
        if aff is None:
            continue
        perm += 1
        if nb_collisions(aff, conf) == 0:
            ok += 1
            cout = float(sum(C[i, j, a] for i, (j, a) in enumerate(aff)))
            if best is None or cout < best:
                best, best_aff = cout, aff
    return dict(nvar=bqm.num_variables, nquad=bqm.num_interactions, perm=perm / READS,
                feas=ok / READS, best=best, t=dt), best_aff


def figure(chemin, n=12, seed=1):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    P, Q = transition("sol-sphere", n, seed)
    L = np.linalg.norm(P[:, None, :] - Q[None, :, :], axis=-1)
    conf = conflits(P, Q, "vitesse", RETARDS)
    conf0 = [c for c in conf if c[2] == 0 and c[5] == 0]
    a1 = hongrois(L)
    _, a3, _, _ = milp(couts(P, Q, RETARDS, "vitesse"), conf)
    rouge = set()
    for i, j, a, k, l, b in conf0:
        if a1[i] == (j, a) and a1[k] == (l, b):
            rouge |= {i, k}
    fig = plt.figure(figsize=(10, 4.4))
    for p, (aff, titre) in enumerate([(a1, "Distance minimale, d\u00e9parts simultan\u00e9s"),
                                      (a3, "Sans collision, d\u00e9parts d\u00e9cal\u00e9s")]):
        ax = fig.add_subplot(1, 2, p + 1, projection="3d")
        ax.scatter(*P.T, c="0.3", s=12)
        ax.scatter(*Q.T, c="#266ecd", s=12)
        for i in range(n):
            j, r = aff[i]
            q = Q[j]
            if p == 0:
                col, lw, ls = ("#c0392b", 1.8, "-") if i in rouge else ("0.55", 0.9, "-")
            else:
                col, lw, ls = ("#e67e22", 1.6, "--") if r > 0 else ("0.55", 0.9, "-")
            ax.plot([P[i][0], q[0]], [P[i][1], q[1]], [P[i][2], q[2]], c=col, lw=lw, ls=ls)
        ax.set_title(titre, fontsize=10)
        ax.set_xlabel("x (m)"); ax.set_ylabel("y (m)"); ax.set_zlabel("z (m)")
        ax.view_init(elev=14, azim=-58)
    fig.tight_layout()
    fig.savefig(chemin, bbox_inches="tight")
    print("figure :", nb_collisions(a1, conf0), "collisions (hongrois), drones retardes :",
          sum(1 for _, r in a3 if r > 0))


RETARDS = (0.0, 3.0, 6.0)


def experience(args):
    nom, n, seed, facteurs, mode, retards = args
    P, Q = transition(nom, n, seed)
    C = couts(P, Q, retards, mode)
    conf = conflits(P, Q, mode, retards)
    conf0 = [c for c in conf if c[2] == 0 and c[5] == 0]
    L = np.linalg.norm(P[:, None, :] - Q[None, :, :], axis=-1)
    a1 = hongrois(L)
    a2 = hongrois(L ** 2)
    opt, aff, t_milp, statut = milp(C, conf)
    r = dict(nom=nom, mode=mode, n=n, seed=seed, nr=len(retards), nconf=len(conf),
             h_dist=dict(cout=float(sum(C[i, j, 0] for i, (j, _) in enumerate(a1))),
                         coll=nb_collisions(a1, conf0)),
             h_carre=dict(cout=float(sum(C[i, j, 0] for i, (j, _) in enumerate(a2))),
                          coll=nb_collisions(a2, conf0)),
             borne=float(sum(C[i, j, 0] for i, (j, _) in enumerate(a1))),
             milp=dict(cout=opt, t=t_milp, statut=statut,
                       retardes=None if aff is None else sum(1 for _, a in aff if a > 0)),
             qubo={})
    for f in facteurs:
        r["qubo"][str(f)] = resout_qubo(C, conf, f, seed)[0]
    return r


if __name__ == "__main__":
    taches = []
    for nom in ("sol-sphere", "sphere-cube"):
        for n in (6, 9, 12, 16, 20):
            for sd in range(1, 6):
                taches.append((nom, n, sd, (1.0, 2.0), "synchro", (0.0,)))
                taches.append((nom, n, sd, (1.0, 2.0), "vitesse", (0.0,)))
                if n <= 16 and nom == "sol-sphere":
                    taches.append((nom, n, sd, (1.0, 2.0), "vitesse", RETARDS))
    t0 = time.time()
    with Pool(8) as pool:
        res = pool.map(experience, taches, chunksize=1)
    json.dump(res, open("results_spectacle3d.json", "w"), indent=1)
    print("spectacle", len(taches), "instances", round(time.time() - t0), "s")
    if len(sys.argv) > 1:
        figure(sys.argv[1])
