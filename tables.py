"""Genere les tableaux LaTeX du rapport final a partir des fichiers results_*.json.
Lancement : python tables.py   (ecrit tables/*.tex)
"""
import json, os, statistics as st
from collections import defaultdict

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "tables")
os.makedirs(OUT, exist_ok=True)


def fr(x, nd=1):
    """Nombre au format francais."""
    if x is None:
        return "-"
    s = f"{x:,.{nd}f}".replace(",", " ").replace(".", ",")
    return s.replace(" ", "\\,")


def ent(x):
    return fr(x, 0)


def ecrire(nom, texte):
    open(os.path.join(OUT, nom + ".tex"), "w").write(texte)


def moy(L, f):
    v = [f(x) for x in L]
    v = [a for a in v if a is not None]
    return st.mean(v) if v else None


L = json.load(open("results_livraison.json"))

lignes = "\n".join(
    f"    {fr(r['km'], 1 if r['km'] < 1 else 0)} & {fr(r['ancienne'])} & {fr(r['aller'])} & "
    f"{fr(r['retour'])} & {fr(r['nouvelle'])} \\\\" for r in L["durees"])
ecrire("durees", r"""\begin{table}[htbp]
  \centering\small\setlength{\tabcolsep}{4pt}
  \caption{Durée d'une livraison (minutes) selon la distance du client.}\label{tab:durees}
  \begin{tabular}{@{}rrrrr@{}}
    \toprule
    Distance (km) & Ancienne formule & Aller chargé & Retour à vide & Nouvelle formule \\
    \midrule
""" + lignes + r"""
    \bottomrule
  \end{tabular}
\end{table}
""")

g = defaultdict(list)
for x in L["exp_distance"]:
    g[(x["R"], x["n"])].append(x)
rows_t, rows_q = [], []
for (R, n) in sorted(g):
    G = g[(R, n)]
    pas = G[0]["pas"]
    rows_t.append(
        f"    {R} & {n} & {pas} & {fr(moy(G, lambda x: x['dmin']))}-{fr(moy(G, lambda x: x['dmax']))} & "
        f"{ent(moy(G, lambda x: x['z']['nvar']))} & {ent(moy(G, lambda x: x['z']['nquad']))} & "
        f"{ent(moy(G, lambda x: x['desc']['nvar']))} & {ent(moy(G, lambda x: x['desc']['nquad']))} & "
        f"{ent(100 * moy(G, lambda x: x['desc']['feas']))}~\\% \\\\")
    nl = sum(x["lpt_disc"] == x["opt_disc"] for x in G)
    nzb = sum(x["z"]["cmax"] == x["opt_disc"] for x in G)
    nzc = sum(x["z"]["compact"] == x["opt_disc"] for x in G)
    nd = sum(x["desc"]["cmax"] == x["opt_disc"] for x in G)
    err = moy(G, lambda x: 100 * (x["desc"]["reel"] - x["opt_reel"]) / x["opt_reel"]
              if x["desc"]["reel"] else None)
    rows_q.append(
        f"    {R} & {n} & {fr(moy(G, lambda x: x['opt_disc']))} & {nl}/5 & {nzb}/5 & {nzc}/5 & {nd}/5 & "
        f"{fr(moy(G, lambda x: x['desc']['t']), 0)} & {fr(moy(G, lambda x: x['opt_reel']))} & {fr(err)}~\\% \\\\")
    if n == 12 and R != 10:
        rows_t.append("    \\midrule")
        rows_q.append("    \\midrule")

ecrire("distance_taille", r"""\begin{table}[htbp]
  \centering\small\setlength{\tabcolsep}{4pt}
  \caption{Taille des QUBO selon le rayon de livraison (3 drones, moyenne sur 5 instances). Le pas
  de temps est de 1, 2 et 3 minutes pour des rayons de 3, 6 et 10~km.}\label{tab:taille_commun}
  \begin{tabular}{@{}rrrrrrrrr@{}}
    \toprule
    & & & & \multicolumn{2}{c}{Formulation A} & \multicolumn{3}{c}{Formulation B} \\
    \cmidrule(lr){5-6}\cmidrule(l){7-9}
    $R$ (km) & Colis & Pas (min) & Durées (min) & Var. & Termes quad. & Var. & Termes quad. & Réalisables \\
    \midrule
""" + "\n".join(rows_t) + r"""
    \bottomrule
  \end{tabular}
\end{table}
""")

ecrire("distance_qualite", r"""\begin{table}[htbp]
  \centering\small\setlength{\tabcolsep}{4pt}
  \caption{Qualité des solutions selon le rayon de livraison : nombre d'instances (sur 5) où la
  méthode atteint l'optimum du problème discrétisé, temps de recuit de la formulation B, et perte
  due à la discrétisation.}\label{tab:qualite_commun}
  \begin{tabular}{@{}rrrrrrrrrr@{}}
    \toprule
    & & Optimum & \multicolumn{4}{c}{Optimum atteint} & Temps B & Optimum réel & Écart réel \\
    \cmidrule(lr){4-7}
    $R$ (km) & Colis & (pas) & LPT & A brut & A compacté & B & (s) & (min) & de B \\
    \midrule
""" + "\n".join(rows_q) + r"""
    \bottomrule
  \end{tabular}
\end{table}
""")
print("durees, distance ok")

if "exp_variance" in L:
    g = defaultdict(list)
    for x in L["exp_variance"]:
        g[(x["var"], x["n"])].append(x)
    rows = []
    for (v, n) in sorted(g):
        G = g[(v, n)]
        nl = sum(x["lpt"] == x["opt"] for x in G)
        nzc = sum(x["z"]["compact"] == x["opt"] for x in G)
        nd = sum(x["desc"]["cmax"] == x["opt"] for x in G)
        echec = sum(x["desc"]["cmax"] is None for x in G)
        rows.append(
            f"    {v} & {n} & {ent(moy(G, lambda x: x['desc']['nvar']))} & "
            f"{ent(moy(G, lambda x: x['desc']['nquad']))} & {ent(100 * moy(G, lambda x: x['desc']['feas']))}~\\% & "
            f"{fr(moy(G, lambda x: x['opt']))} & {nl}/5 & {nzc}/5 & {nd}/5 \\\\")
        if n == 12 and v == 5:
            rows.append("    \\midrule")
    ecrire("variance", r"""\begin{table}[htbp]
  \centering\small\setlength{\tabcolsep}{4pt}
  \caption{Durées tirées selon une loi normale de moyenne 8 minutes et de variance 5 ou 10 (3 drones,
  pas d'une minute, 5 instances par ligne).}\label{tab:variance}
  \begin{tabular}{@{}rrrrrrrrr@{}}
    \toprule
    & & \multicolumn{3}{c}{Formulation B} & Optimum & \multicolumn{3}{c}{Optimum atteint} \\
    \cmidrule(lr){3-5}\cmidrule(l){7-9}
    Variance & Colis & Var. & Termes quad. & Réalisables & (min) & LPT & A compacté & B \\
    \midrule
""" + "\n".join(rows) + r"""
    \bottomrule
  \end{tabular}
\end{table}
""")
    print("variance ok")

if "exp_pas" in L:
    g = defaultdict(list)
    for x in L["exp_pas"]:
        g[x["pas"]].append(x)
    rows = []
    for p in sorted(g):
        G = g[p]
        rows.append(
            f"    {p} & {ent(moy(G, lambda x: x['desc']['nvar']))} & {ent(moy(G, lambda x: x['desc']['nquad']))} & "
            f"{ent(100 * moy(G, lambda x: x['desc']['feas']))}~\\% & "
            f"{fr(moy(G, lambda x: x['opt_reel']))} & {fr(moy(G, lambda x: x['opt_disc_min']))} & "
            f"{fr(moy(G, lambda x: x['desc']['reel']))} & {fr(moy(G, lambda x: x['desc']['t']), 0)} \\\\")
    ecrire("pas", r"""\begin{table}[htbp]
  \centering\small\setlength{\tabcolsep}{4pt}
  \caption{Effet du pas de temps (10 colis, 3 drones, rayon de 6~km, moyenne sur 5 instances).
  Le makespan réel est recalculé avec les durées exactes.}\label{tab:pas}
  \begin{tabular}{@{}rrrrrrrr@{}}
    \toprule
    Pas & Var. & Termes & Réalisables & Optimum réel & Optimum discret & Makespan réel & Temps \\
    (min) & & quad. & & (min) & (min) & QUBO B (min) & (s) \\
    \midrule
""" + "\n".join(rows) + r"""
    \bottomrule
  \end{tabular}
\end{table}
""")
    print("pas ok")

if "exp_batterie" in L:
    g = defaultdict(list)
    for x in L["exp_batterie"]:
        g[(x["n"], x["mode"], x["param"])].append(x)
    rows = []
    for (n, mode, cap) in sorted(g, key=lambda k: (k[0], k[1] != "colis", k[2])):
        G = g[(n, mode, cap)]
        lib = f"$K = {cap}$" if mode == "colis" else f"$E = {fr(cap, 2).replace(',', '{,}')}\\,\\bar{{E}}$"
        nf = sum(x["opt"] is not None for x in G)
        nopt = sum(x["opt"] is not None and x["desc"]["cmax"] == x["opt"] for x in G)
        nlpt = sum(x["opt"] is not None and x["lpt"] == x["opt"] for x in G)
        lpt_ech = sum(x["lpt"] is None for x in G)
        actif = sum(x["opt"] is not None and x["opt"] > x["opt_sans"] for x in G)
        trouve = sum(x["desc"]["cmax"] is not None for x in G)
        rows.append(
            f"    {n} & {lib} & {ent(moy(G, lambda x: x['desc']['nvar']))} & {ent(moy(G, lambda x: x['desc']['nquad']))} & "
            f"{ent(100 * moy(G, lambda x: x['desc']['feas']))}~\\% & {fr(moy(G, lambda x: x['opt']))} & "
            f"{fr(moy(G, lambda x: x['opt_sans'] if x['opt'] is not None else None))} & {actif}/{nf} & {nlpt}/{nf} ({lpt_ech}) & {trouve}/{nf} & {nopt}/{nf} \\\\")
        if n == 8 and mode == "energie" and cap == 1.2:
            rows.append("    \\midrule")
    ecrire("batterie", r"""\begin{table}[htbp]
  \centering\small\setlength{\tabcolsep}{4pt}
  \caption{Problème commun avec batterie (3 drones, rayon de 3~km, formulation B, 5 instances par
  ligne). $K$ : nombre maximal de colis par charge ; $E$ : énergie par charge, exprimée en
  fonction de $\bar{E}$, énergie totale des colis divisée par le nombre de drones. Entre parenthèses :
  nombre d'échecs de LPT. Une instance de la ligne $E = 1{,}05\,\bar{E}$ à 8 colis n'a pas de
  solution : elle est exclue des moyennes.}\label{tab:batterie}
  \resizebox{\textwidth}{!}{%
  \begin{tabular}{@{}rlrrrrrrrrr@{}}
    \toprule
    & & & & & Optimum & Optimum & Batterie & LPT & \multicolumn{2}{c}{QUBO B} \\
    \cmidrule(l){10-11}
    Colis & Batterie & Var. & Termes quad. & Réalisables & (min) & sans batt. & active & optimal & solution & optimal \\
    \midrule
""" + "\n".join(rows) + r"""
    \bottomrule
  \end{tabular}}
\end{table}
""")
    print("batterie ok")

if "exp_precedence" in L:
    g = defaultdict(list)
    for x in L["exp_precedence"]:
        g[(x["n"], x["npre"])].append(x)
    rows = []
    for (n, p) in sorted(g):
        G = g[(n, p)]
        nl = sum(x["liste"] == x["opt"] for x in G)
        nd = sum(x["desc"]["cmax"] == x["opt"] for x in G)
        rows.append(
            f"    {n} & {p} & {ent(moy(G, lambda x: x['desc']['nvar']))} & {ent(moy(G, lambda x: x['desc']['nquad']))} & "
            f"{ent(100 * moy(G, lambda x: x['desc']['feas']))}~\\% & {fr(moy(G, lambda x: x['opt']))} & "
            f"{fr(moy(G, lambda x: x['t_milp']), 1)} & {nl}/5 & {nd}/5 \\\\")
    ecrire("precedence", r"""\begin{table}[htbp]
  \centering\small\setlength{\tabcolsep}{4pt}
  \caption{Problème commun avec précédence (3 drones, rayon de 3~km, 5 instances par ligne).
  L'optimum est calculé par la formulation indexée par le temps avec CBC.}\label{tab:precedence}
  \begin{tabular}{@{}rrrrrrrrr@{}}
    \toprule
    & Couples & \multicolumn{3}{c}{Formulation B} & Optimum & Temps & \multicolumn{2}{c}{Optimum atteint} \\
    \cmidrule(lr){3-5}\cmidrule(l){8-9}
    Colis & de précédence & Var. & Termes quad. & Réalisables & (min) & CBC (s) & liste & B \\
    \midrule
""" + "\n".join(rows) + r"""
    \bottomrule
  \end{tabular}
\end{table}
""")
    print("precedence ok")

if os.path.exists("results_spectacle3d.json"):
    S = json.load(open("results_spectacle3d.json"))
    g = defaultdict(list)
    for r in S:
        g[(r["mode"], r["nr"], r["nom"], r["n"])].append(r)

    def ecart(q, x):
        if q["best"] is None or x["milp"]["cout"] is None:
            return None
        return 100 * (q["best"] - x["milp"]["cout"]) / x["milp"]["cout"]

    rows = []
    for nom, lib in (("sol-sphere", "sol $\\to$ sphère"), ("sphere-cube", "sphère $\\to$ cube")):
        for n in (6, 9, 12, 16, 20):
            G = g[("synchro", 1, nom, n)]
            q1 = lambda x: x["qubo"]["1.0"]
            q2 = lambda x: x["qubo"]["2.0"]
            rows.append(
                f"    {lib if n == 6 else ''} & {n} & {ent(q1(G[0])['nvar'])} & {ent(moy(G, lambda x: q1(x)['nquad']))} & "
                f"{fr(moy(G, lambda x: 100 * x['nconf'] / (n * n * (n - 1) ** 2 / 2)), 0)}~\\% & "
                f"{sum(x['h_dist']['coll'] for x in G)} & {fr(moy(G, lambda x: x['milp']['t']), 1)} & "
                f"{ent(100 * moy(G, lambda x: q1(x)['feas']))}~\\% & {fr(moy(G, lambda x: ecart(q1(x), x)))}~\\% & "
                f"{ent(100 * moy(G, lambda x: q2(x)['feas']))}~\\% & {fr(moy(G, lambda x: ecart(q2(x), x)))}~\\% \\\\")
        if nom == "sol-sphere":
            rows.append("    \\midrule")
    ecrire("spectacle_synchro", r"""\begin{table}[htbp]
  \centering\small\setlength{\tabcolsep}{4pt}
  \caption{Spectacle en 3D, trajectoires synchronisées (tous les drones arrivent ensemble). Moyennes
  sur 5 instances ; collisions : total sur les 5 instances pour la méthode hongroise ; écart : coût
  de la meilleure solution réalisable du QUBO par rapport à l'optimum (MILP).}\label{tab:spectacle_synchro}
  \resizebox{\textwidth}{!}{%
  \begin{tabular}{@{}lrrrrrrrrrr@{}}
    \toprule
    & & & & Couples & Collisions & Temps & \multicolumn{2}{c}{QUBO, $A = B = \cmax$} & \multicolumn{2}{c}{QUBO, $A = B = 2\cmax$} \\
    \cmidrule(lr){8-9}\cmidrule(l){10-11}
    Transition & $n$ & Var. & Termes & en conflit & hongrois & CBC (s) & Réalis. & Écart & Réalis. & Écart \\
    \midrule
""" + "\n".join(rows) + r"""
    \bottomrule
  \end{tabular}}
\end{table}
""")

    rows = []
    for n in (6, 9, 12, 16, 20):
        G0 = g[("vitesse", 1, "sol-sphere", n)]
        G = g[("vitesse", 3, "sol-sphere", n)]
        coll = f"{fr(moy(G0, lambda x: x['h_dist']['coll']))}"
        inf0 = sum(x["milp"]["statut"] == "Infeasible" for x in G0)
        if not G:
            rows.append(f"    {n} & {coll} & {inf0}/5 & \\multicolumn{{8}}{{c}}{{non testé}} \\\\")
            continue
        q1 = lambda x: x["qubo"]["1.0"]
        lim = sum(x["milp"]["statut"] == "Limite de temps" for x in G)
        rows.append(
            f"    {n} & {coll} & {inf0}/5 & {ent(q1(G[0])['nvar'])} & {ent(moy(G, lambda x: q1(x)['nquad']))} & "
            f"{fr(moy(G, lambda x: x['milp']['retardes']))} & "
            f"+{fr(moy(G, lambda x: 100 * (x['milp']['cout'] - x['borne']) / x['borne']), 0)}~\\% & "
            f"{fr(moy(G, lambda x: x['milp']['t']), 0)}{'*' if lim else ''} & "
            f"{ent(100 * moy(G, lambda x: q1(x)['feas']))}~\\% & {fr(moy(G, lambda x: ecart(q1(x), x)))}~\\% & "
            f"{fr(moy(G, lambda x: q1(x)['t']), 0)} \\\\")
    ecrire("spectacle_vitesse", r"""\begin{table}[htbp]
  \centering\small\setlength{\tabcolsep}{4pt}
  \caption{Spectacle en 3D, passage du sol à la sphère à vitesse commune (5~m/s), avec trois instants
  de départ possibles (0, 3 ou 6~s). Moyennes sur 5 instances. Surcoût : temps d'arrivée cumulé de
  la solution sans collision par rapport à la solution hongroise, qui a des collisions. * : CBC
  arrêté à la limite de 600~s sans preuve d'optimalité ; l'écart du QUBO est alors mesuré par
  rapport à la meilleure solution trouvée par CBC.}\label{tab:spectacle_vitesse}
  \begin{tabular}{@{}rrrrrrrrrrr@{}}
    \toprule
    & \multicolumn{2}{c}{Départs simultanés} & \multicolumn{8}{c}{Départs décalés (3 instants)} \\
    \cmidrule(lr){2-3}\cmidrule(l){4-11}
    & Collisions & MILP & & & Drones & Surcoût & Temps & \multicolumn{3}{c}{QUBO, $A = B = \cmax$} \\
    \cmidrule(l){9-11}
    $n$ & hongrois & infaisable & Var. & Termes & retardés & & CBC (s) & Réalis. & Écart & Temps (s) \\
    \midrule
""" + "\n".join(rows) + r"""
    \bottomrule
  \end{tabular}
\end{table}
""")
    print("spectacle ok")

if os.path.exists("results_recalibrage.json"):
    Rc = json.load(open("results_recalibrage.json"))
    rows = []
    for n, m in ((5, 2), (10, 3), (15, 4), (20, 5)):
        sl = [r for r in Rc if (r["n"], r["m"]) == (n, m) and r["mode"] == "slack"][0]
        pub = [r for r in Rc if (r["n"], r["m"]) == (n, m) and r["mode"] == "unbal" and r["lam"] == [0.96, 0.0371]][0]
        grid = [r for r in Rc if (r["n"], r["m"]) == (n, m) and r["mode"] == "unbal" and r["lam"] != [0.96, 0.0371]]
        ok = [r for r in grid if r["gap"] is not None]
        best = max(ok, key=lambda r: (r["feas"], -r["gap"])) if ok else None
        bestg = min(ok, key=lambda r: (r["gap"], -r["feas"])) if ok else None
        f = lambda r: "- & -" if r is None else (f"{fr(r['feas'], 0)}~\\% & " + ("-" if r['gap'] is None else f"{fr(r['gap'])}~\\%"))
        lam = lambda r: "-" if r is None else f"({fr(r['lam'][0], 1)} ; {fr(r['lam'][1], 2)})"
        rows.append(f"    ${n}\\times{m}$ & {sl['nvar']} & {f(sl)} & {pub['nvar']} & {f(pub)} & {lam(best)} & {f(best)} \\\\")
    ecrire("recalibrage", r"""\begin{table}[htbp]
  \centering\small\setlength{\tabcolsep}{4pt}
  \caption{Affectation sous batterie : bits d'écart, pénalisation déséquilibrée avec les coefficients
  publiés, et meilleurs coefficients $(\lambda_1 ; \lambda_2)$ trouvés par balayage (part de tirages
  réalisables, puis écart à l'optimum de CBC).}\label{tab:recalibrage}
  \begin{tabular}{@{}lrrrrrrlrr@{}}
    \toprule
    & \multicolumn{3}{c}{Bits d'écart} & \multicolumn{3}{c}{Déséquilibrée, publiés} & \multicolumn{3}{c}{Déséquilibrée, recalibrée} \\
    \cmidrule(lr){2-4}\cmidrule(lr){5-7}\cmidrule(l){8-10}
    Tâches $\times$ drones & Var. & Réalis. & Écart & Var. & Réalis. & Écart & $(\lambda_1 ; \lambda_2)$ & Réalis. & Écart \\
    \midrule
""" + "\n".join(rows) + r"""
    \bottomrule
  \end{tabular}
\end{table}
""")
    print("recalibrage ok")

if os.path.exists("results_dichotomie.json"):
    Dc = json.load(open("results_dichotomie.json"))
    opt = {(x["R"], x["n"], x["seed"]): x["opt_disc"] for x in L["exp_distance"]}
    rows = []
    for n in (6, 8, 10, 12):
        G = [x for x in Dc if x["n"] == n]
        c = []
        for dep in ("lpt", "gros"):
            for meth in ("desc", "dicho"):
                k = f"{meth}_{dep}"
                c.append(f"{fr(moy(G, lambda x: x[k]['appels']))} & {fr(moy(G, lambda x: x[k]['t']), 0)}")
        nopt = [sum(x[f"{m}_{d}"]["cmax"] == opt[(x["R"], x["n"], x["seed"])] for x in G)
                for d in ("lpt", "gros") for m in ("desc", "dicho")]
        rows.append(f"    {n} & {fr(moy(G, lambda x: x['lb']))} & {fr(moy(G, lambda x: x['lpt']))} & "
                    f"{fr(moy(G, lambda x: x['gros']))} & " + " & ".join(c) +
                    f" & {min(nopt)}/{len(G)} \\\\")
    ecrire("dichotomie", r"""\begin{table}[htbp]
  \centering\small\setlength{\tabcolsep}{3.5pt}
  \caption{Formulation B : descente sur l'horizon contre recherche dichotomique, en partant de
  l'horizon de LPT ou d'une borne grossière (3 drones, rayons de 3, 6 et 10~km, 15 instances par
  ligne). Horizons en pas de temps ; nombre moyen de QUBO résolus et temps total de recuit (s).}\label{tab:dichotomie}
  \begin{tabular}{@{}rrrrrrrrrrrrr@{}}
    \toprule
    & \multicolumn{3}{c}{Horizon} & \multicolumn{4}{c}{Départ LPT} & \multicolumn{4}{c}{Départ grossier} & Optimum \\
    \cmidrule(lr){2-4}\cmidrule(lr){5-8}\cmidrule(lr){9-12}
    & & & & \multicolumn{2}{c}{Descente} & \multicolumn{2}{c}{Dichotomie} & \multicolumn{2}{c}{Descente} & \multicolumn{2}{c}{Dichotomie} & atteint \\
    Colis & Borne inf. & LPT & Grossier & QUBO & s & QUBO & s & QUBO & s & QUBO & s & (les 4) \\
    \midrule
""" + "\n".join(rows) + r"""
    \bottomrule
  \end{tabular}
\end{table}
""")
    print("dichotomie ok")
