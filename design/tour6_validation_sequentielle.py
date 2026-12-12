#!/usr/bin/env python
"""Tour 6 (11 décembre 2026) — Claude : validation Monte-Carlo du plan séquentiel du papier IV (R4-2026-01).

Simule la procédure du § 8 du brouillon de pré-enregistrement : quatre tests unilatéraux, Holm graphique
(poids 0,3 / 0,3 / 0,3 / 0,1, redistribution à parts égales), dépense Hwang–Shih–DeCani γ = −2 par test,
trois analyses (DR1, DR2, relevé final), futilité non contraignante. Rapporte le risque familial (probabilité de
rejeter au moins une hypothèse vraie) avec son incertitude Monte-Carlo, la puissance et les probabilités d'arrêt.

  Couche A : statistiques gaussiennes canoniques (mouvement brownien par test, corrélation ρ entre tests).
  Couche B : hôtes simulés réobservés d'une parution à l'autre (reconstructions, changements d'étiquette et de
             classe d'isolement, D_n4000 remesuré), estimateurs simplifiés et information estimée.

Ajouts après le premier passage, hors inscription (signalés dans le rapport) : variante « Student », variante sans
dépense à DR1 et diagnostic brownien de la couche B, pour expliquer un risque familial supérieur à 2,5 %.
Aucune donnée n'est lue : seulement les hypothèses de conception des producteurs tour 4, tour 5 et R-2026-27
(paper/values/). Les effectifs DESI et les paramètres de la couche B sont des cupcakes.
Exécution depuis la racine de CG_4 : python -m cg4 --only claude_tour6_validation_sequentielle
"""
import itertools
import re

import numpy as np
from scipy import special, stats

from cg4 import paths as cg4_paths
from cg4.values import value_store

VALUES = value_store("claude_tour6_validation_sequentielle", source=__file__)
SEED = 20261211
ALPHA = 0.025                            # risque familial unilatéral
GAMMA = -2.0                             # Hwang–Shih–DeCani
WEIGHTS = np.array([0.3, 0.3, 0.3, 0.1])  # (i), (ii), (iii), (iv)
TESTS = ("i", "ii", "iii", "iv")
LOOKS = ("dr1", "dr2", "final")
M, K = len(TESTS), len(LOOKS)
PC_MIN = 0.10                            # seuil de futilité (puissance conditionnelle)
N_A = 200_000                            # tirages par configuration, couche A (nul global ; 100 000 aux nuls partiels)
N_B_BASE, N_B = 12000, 3000              # couche B : nul global au cas de base, autres configurations
N_PILOT = 300
rng = np.random.default_rng(SEED)
norm = stats.norm


def raw(name):
    text = (cg4_paths.VALUES_DIR / f"{name}.tex").read_text(encoding="utf-8")
    return {k: float(v) for k, v in re.findall(r"\\defval\{([a-z0-9_]+)\}.*?% raw=([-+0-9.eE]+)", text)}


T4, T5, CDN = raw("claude_tour4_preenregistrement_plan"), raw("claude_tour5_test_iv_puissance"), raw("claude_centroid_dn4000")
N_CG4 = np.array([T4[f"scenario_cg4_{k}"] for k in LOOKS])
N_EXT = np.array([T4[f"scenario_external_{k}"] for k in LOOKS])
# Effectif (en unités d'échantillon) qui atteint l'information maximale I_max de chaque test.
N_MAX = np.array([T4["n_sequential_smooth"], T4["n_sequential_external"], T4["n_sequential_interaction"],
                  T5["t5iv_n_fixed_w10"]])
N_TEST = np.array([N_CG4, N_EXT, N_CG4, N_CG4])            # (M, K)
R_PLAN = N_TEST / N_MAX[:, None]                            # I_k / I_max attendus
Z80 = norm.ppf(0.80)
THETA = np.array([np.sqrt(T4["obf_inflation"]) * (norm.isf(ALPHA / 3) + Z80)] * 3
                 + [norm.isf(ALPHA * WEIGHTS[3]) + Z80])    # EMI / SE_max : z attendu à I_max sous l'EMI


def spend(t, a):
    return a * (1 - np.exp(-GAMMA * t)) / (1 - np.exp(-GAMMA))


def tau_of(r):
    """Fractions de dépense du § 8 : min(1, I_k/I_max), et 1 à la dernière analyse."""
    t = np.minimum(1.0, r).astype(float)
    t[..., -1] = 1.0
    return t


# ----------------------------------------------------------------------------------------------------------
# Frontières : intégration numérique récursive (Armitage–McPherson–Rowe), vectorisée sur les tirages.
# ----------------------------------------------------------------------------------------------------------
NG, LO, HI = 61, -8.0, 8.0
_U = np.linspace(0.0, 1.0, NG)
_SIMPSON = np.ones(NG)
_SIMPSON[1:-1:2], _SIMPSON[2:-1:2] = 4.0, 2.0
_SIMPSON /= 3.0
SKIP_RATIO = 0.995      # garde numérique : un gain d'information < 0,5 % est traité comme une baisse (analyse sautée)


def boundaries(info, tau, alpha):
    """Frontières c (R, K) pour des informations info (R, K), des fractions de dépense tau (R, K) et des niveaux
    alpha (R,). Corrélations sqrt(I_j/I_k) tirées de info. Une analyse dont l'information ne croît pas est sautée :
    frontière infinie, aucune dépense, et elle n'entre pas dans les corrélations suivantes."""
    info, tau = np.atleast_2d(info).astype(float), np.atleast_2d(tau).astype(float)
    R = info.shape[0]
    alpha = np.broadcast_to(np.asarray(alpha, float), (R,))
    c = np.full((R, K), np.inf)
    spent = spend(tau[:, 0], alpha)
    c[:, 0] = norm.isf(spent)
    up = np.minimum(c[:, 0], HI)
    y = LO + (up - LO)[:, None] * _U
    w = ((up - LO) / (NG - 1))[:, None] * _SIMPSON * norm.pdf(y)      # densité × poids d'intégration
    i_last, t_last = info[:, 0].copy(), tau[:, 0].copy()
    for k in range(1, K):
        skip = info[:, k] <= i_last / SKIP_RATIO
        ratio = np.where(skip, 0.5, i_last / np.where(skip, 1.0, info[:, k]))
        r, s = np.sqrt(ratio), np.sqrt(1 - ratio)
        t_now = np.where(skip, t_last, np.maximum(tau[:, k], t_last))
        target = spend(t_now, alpha) - spend(t_last, alpha)
        live = (~skip) & (target > 1e-12)

        def crossing(cc):
            return (w * special.ndtr((r[:, None] * y - cc[:, None]) / s[:, None])).sum(1)

        lo_c, hi_c = np.full(R, -3.0), np.full(R, 15.0)
        for _ in range(55):
            mid = 0.5 * (lo_c + hi_c)
            above = crossing(mid) > target
            lo_c, hi_c = np.where(above, mid, lo_c), np.where(above, hi_c, mid)
        ck = np.where(live, 0.5 * (lo_c + hi_c), np.inf)
        c[:, k] = ck
        if k == K - 1:
            break
        up = np.minimum(ck, HI)
        y_new = LO + (up - LO)[:, None] * _U
        kern = np.exp(-0.5 * ((y_new[:, :, None] - r[:, None, None] * y[:, None, :]) / s[:, None, None]) ** 2)
        kern /= np.sqrt(2 * np.pi) * s[:, None, None]
        dens = np.einsum("rij,rj->ri", kern, w)
        w_new = ((up - LO) / (NG - 1))[:, None] * _SIMPSON * dens
        keep = skip[:, None]
        y, w = np.where(keep, y, y_new), np.where(keep, w, w_new)
        i_last = np.where(skip, i_last, info[:, k])
        t_last = np.where(skip, t_last, t_now)
    return c


def boundaries_chunked(info, tau, alpha, chunk=400):
    out = [boundaries(info[i:i + chunk], tau[i:i + chunk], np.broadcast_to(alpha, info.shape[:1])[i:i + chunk])
           for i in range(0, info.shape[0], chunk)]
    return np.concatenate(out)


# ----------------------------------------------------------------------------------------------------------
# Holm graphique à redistribution égale : poids après rejet d'un ensemble (indépendants de l'ordre).
# ----------------------------------------------------------------------------------------------------------
def graph_weights(w0):
    table = np.zeros((2 ** M, M))
    for mask in range(2 ** M):
        orders = set()
        for order in itertools.permutations([j for j in range(M) if mask >> j & 1]):
            w = w0.astype(float).copy()
            alive = np.ones(M, bool)
            for j in order:
                alive[j] = False
                w[alive] += w[j] / alive.sum() if alive.any() else 0.0
                w[j] = 0.0
            orders.add(tuple(np.round(w, 12)))
        assert len(orders) == 1, "poids dépendant de l'ordre des rejets"
        table[mask] = orders.pop()
    return table


W_TABLE = graph_weights(WEIGHTS)                # (16, M)


def bound_table(info, tau):
    """C[r, i, mask, k] : frontières du test i au niveau ALPHA × W_TABLE[mask, i]. info, tau : (R, M, K)."""
    R = info.shape[0]
    C = np.full((R, M, 2 ** M, K), np.inf)
    for i in range(M):
        levels = {}
        for mask in range(2 ** M):
            if mask >> i & 1:
                continue
            levels.setdefault(round(W_TABLE[mask, i], 12), []).append(mask)
        for wl, masks in levels.items():
            cb = boundaries_chunked(info[:, i], tau[:, i], ALPHA * wl)
            for mask in masks:
                C[:, i, mask] = cb
    return C


def final_bound_planned():
    """c_K de la puissance conditionnelle : frontière finale aux fractions prévues, au niveau courant."""
    out = np.full((M, 2 ** M), np.inf)
    for i in range(M):
        for mask in range(2 ** M):
            if not mask >> i & 1:
                out[i, mask] = boundaries(R_PLAN[i][None], tau_of(R_PLAN[i])[None], ALPHA * W_TABLE[mask, i])[0, -1]
    return out


CK_PLAN = final_bound_planned()


def run_procedure(Z, C, tau, futility=True, futile_releases_alpha=False):
    """Applique le plan à Z (R, M, K). Renvoie le rejet par test et l'analyse du rejet ou de l'arrêt (−1 sinon)."""
    R = Z.shape[0]
    rej = np.zeros((R, M), bool)
    fut = np.zeros((R, M), bool)
    look_rej = np.full((R, M), -1)
    look_fut = np.full((R, M), -1)
    bits = 1 << np.arange(M)
    rows = np.arange(R)[:, None]
    cols = np.arange(M)[None, :]
    for k in range(K):
        while True:
            gone = rej | fut if futile_releases_alpha else rej
            mask = (gone * bits).sum(1)
            ck = C[rows, cols, mask[:, None], k]
            new = ~rej & ~fut & (Z[:, :, k] > ck)
            if not new.any():
                break
            rej |= new
            look_rej[new] = k
        if futility and k < K - 1:
            gone = rej | fut if futile_releases_alpha else rej
            mask = (gone * bits).sum(1)
            t = tau[:, :, k]
            cK = CK_PLAN[cols, mask[:, None]]
            with np.errstate(divide="ignore", invalid="ignore"):
                pc = norm.cdf((Z[:, :, k] * np.sqrt(t) + THETA * (1 - t) - cK) / np.sqrt(1 - t))
            stop = ~rej & ~fut & (t < 1) & (pc < PC_MIN)
            fut |= stop
            look_fut[stop] = k
    return rej, look_rej, look_fut


def wilson(x, n):
    p = x / n
    h = 1.959964 * np.sqrt(p * (1 - p) / n + 1.959964 ** 2 / (4 * n ** 2)) / (1 + 1.959964 ** 2 / n)
    centre = (p + 1.959964 ** 2 / (2 * n)) / (1 + 1.959964 ** 2 / n)
    return p, centre - h, centre + h


def fwer(rej, truth):
    """truth : (M,) booléen, True si H_i est vraie (effet nul)."""
    x = (rej[:, truth]).any(1).sum() if truth.any() else 0
    return wilson(x, rej.shape[0])


def fmt_ci(p):
    return f"{100 * p[0]:.2f} % [{100 * p[1]:.2f} ; {100 * p[2]:.2f}]"


# ==========================================================================================================
print("=" * 104)
print("0. Hypothèses et contrôle positif des frontières")
print("=" * 104)
print("Effectifs (cupcake) : CG4 " + "/".join(f"{x:.0f}" for x in N_CG4) + ", cœurs externe seul "
      + "/".join(f"{x:.0f}" for x in N_EXT) + " ; effectif à I_max : " + " / ".join(f"{x:.0f}" for x in N_MAX))
for i, name in enumerate(TESTS):
    print(f"  ({name:3s}) I_k/I_max attendu = " + " / ".join(f"{x:.3f}" for x in R_PLAN[i])
          + f" ; t_k = " + " / ".join(f"{x:.3f}" for x in tau_of(R_PLAN[i])) + f" ; θ = EMI/SE_max = {THETA[i]:.3f}")
t_tour4 = np.array([T4[f"planned_information_{k}"] for k in LOOKS])
check = boundaries(t_tour4[None], t_tour4[None], ALPHA / 3)[0]
ref = np.array([T4[f"hsd_planned_bound_{k}"] for k in LOOKS])
print("Frontières HSD γ = −2, α/3, t = " + "/".join(f"{x:.2f}" for x in t_tour4) + " : "
      + " / ".join(f"{x:.3f}" for x in check) + "  (tour 4 : " + " / ".join(f"{x:.3f}" for x in ref) + ")")
assert np.max(np.abs(check - ref)) < 0.01, "contrôle positif des frontières échoué"
for look, x in zip(LOOKS, check):
    VALUES.add(f"t6mc_check_bound_{look}", x, 2)
# Test seul, sans recyclage ni corrélation : risque de type I = α × poids
inc = np.diff(np.concatenate([[0.0], R_PLAN[3]]))
S = np.cumsum(rng.standard_normal((N_A, K)) * np.sqrt(inc), axis=1)
z_iv = S / np.sqrt(R_PLAN[3])
c_iv = boundaries(R_PLAN[3][None], tau_of(R_PLAN[3])[None], ALPHA * WEIGHTS[3])[0]
p_single = wilson((z_iv > c_iv).any(1).sum(), N_A)
print(f"Test (iv) seul au niveau α × 0,1 = {100 * ALPHA * WEIGHTS[3]:.2f} % : frontières "
      + " / ".join(f"{x:.2f}" for x in c_iv) + f" ; risque simulé {fmt_ci(p_single)}")
VALUES.add("t6mc_single_iv_typei", 100 * p_single[0], 3, note="percent; nominal 0.25")
print("Poids de Holm après rejets (redistribution égale, indépendants de l'ordre) : vérifié sur les 16 ensembles.")

# ==========================================================================================================
print("\n" + "=" * 104)
print("1. Couche A — statistiques canoniques, corrélation ρ entre tests, 200 000 tirages par configuration")
print("=" * 104)
INFO_A = np.broadcast_to(R_PLAN, (1, M, K))
TAU_A = tau_of(R_PLAN)[None]
C_A = bound_table(INFO_A, TAU_A)                     # (1, M, 16, K)
C_A_naive = bound_table(TAU_A, TAU_A)                # variante (a) : corrélations tirées de t_k
F = N_TEST / N_TEST[:, -1:]                          # fractions d'échantillon, pour la corrélation entre tests
for i, name in enumerate(TESTS):
    print(f"  ({name:3s}) frontières au poids initial : " + " / ".join(f"{x:.2f}" for x in C_A[0, i, 0])
          + "  (corrélations tirées de t_k : " + " / ".join(f"{x:.2f}" for x in C_A_naive[0, i, 0]) + ")")
    for look, x in zip(LOOKS, C_A[0, i, 0]):
        VALUES.add(f"t6mc_bound_{name}_{look}", x, 2)


def draw_a(rho, effect, n=N_A):
    """Z (n, M, K) : mouvement brownien par test en fractions d'échantillon, part commune ρ entre tests."""
    def paths():
        steps = rng.standard_normal((n, M, K)) * np.sqrt(np.diff(np.concatenate([np.zeros((M, 1)), F], 1)))
        return np.cumsum(steps, 2) / np.sqrt(F)
    common = rng.standard_normal((n, 1, K)) * np.sqrt(np.diff(np.concatenate([np.zeros((M, 1)), F], 1)))[None]
    common = np.cumsum(common, 2) / np.sqrt(F)
    Z = np.sqrt(rho) * common + np.sqrt(1 - rho) * paths()
    return Z + (effect * THETA)[None, :, None] * np.sqrt(R_PLAN)[None]


def tauA(n):
    return np.broadcast_to(TAU_A, (n, M, K))


CA = np.broadcast_to(C_A, (N_A,) + C_A.shape[1:])
CA_naive = np.broadcast_to(C_A_naive, (N_A,) + C_A.shape[1:])
results_a = {}
for rho in (0.0, 0.3, 0.6):
    tag = f"rho{int(10 * rho)}"
    Z = draw_a(rho, np.zeros(M))
    truth = np.ones(M, bool)
    rows = []
    for label, kw, Ctab in (("règle proposée, futilité ignorée", dict(futility=False), CA),
                            ("règle proposée, futilité appliquée", dict(futility=True), CA),
                            ("variante (a) : corrélations de t_k", dict(futility=False), CA_naive),
                            ("variante (b) : α des tests futiles redistribué",
                             dict(futility=True, futile_releases_alpha=True), CA)):
        rej, _, _ = run_procedure(Z, Ctab, tauA(N_A), **kw)
        rows.append((label, fwer(rej, truth)))
    print(f"ρ = {rho:.1f}, nul global :")
    for label, p in rows:
        print(f"    {label:48s} risque familial {fmt_ci(p)}")
    VALUES.add(f"t6mc_a_fwer_global_{tag}", 100 * rows[0][1][0], 2, note="percent")
    VALUES.add(f"t6mc_a_fwer_global_{tag}_hi", 100 * rows[0][1][2], 2)
    VALUES.add(f"t6mc_a_fwer_global_fut_{tag}", 100 * rows[1][1][0], 2)
    VALUES.add(f"t6mc_a_fwer_global_naive_{tag}", 100 * rows[2][1][0], 2)
    VALUES.add(f"t6mc_a_fwer_global_badfut_{tag}", 100 * rows[3][1][0], 2)
    # Nuls partiels : chaque sous-ensemble non vide d'effets réels, à 1 et 3 fois l'EMI
    worst = (0.0, None)
    for strength in (1.0, 3.0):
        for r_ in range(1, M):
            for S_ in itertools.combinations(range(M), r_):
                eff = np.zeros(M)
                eff[list(S_)] = strength
                Zp = draw_a(rho, eff, N_A // 2)
                truth = eff == 0
                for kw in (dict(futility=False), dict(futility=True, futile_releases_alpha=True)):
                    rej, _, _ = run_procedure(Zp, CA[:N_A // 2], tauA(N_A // 2), **kw)
                    p = fwer(rej, truth)
                    key = ("bad" if kw.get("futile_releases_alpha") else "ok")
                    if key == "ok" and p[0] > worst[0]:
                        worst = (p[0], ("+".join(TESTS[j] for j in S_), strength, p))
                    results_a.setdefault((rho, key), []).append(p[0])
    p = worst[1][2]
    print(f"    nuls partiels (28 configurations, 100 000 tirages) : risque familial maximal {fmt_ci(p)}, "
          f"effets réels ({worst[1][0]}) à {worst[1][1]:.0f} × EMI ; variante (b) : maximum "
          f"{100 * max(results_a[(rho, 'bad')]):.2f} %")
    VALUES.add(f"t6mc_a_fwer_partial_max_{tag}", 100 * p[0], 2)
    VALUES.add(f"t6mc_a_fwer_partial_max_{tag}_hi", 100 * p[2], 2)

# Puissance et arrêts, tous les effets à l'EMI, ρ = 0,3
Z = draw_a(0.3, np.ones(M))
rej, lr, lf = run_procedure(Z, CA, tauA(N_A), futility=True)
rej_nf, lr_nf, _ = run_procedure(Z, CA, tauA(N_A), futility=False)
print("\nTous les effets à l'EMI, ρ = 0,3 (futilité appliquée ; entre parenthèses sans futilité) :")
for i, name in enumerate(TESTS):
    cum = [(lr[:, i] == k).mean() for k in range(K)]
    futs = [(lf[:, i] == k).mean() for k in range(K - 1)]
    print(f"  ({name:3s}) rejet à DR1 / DR2 / final : " + " / ".join(f"{100 * x:.1f} %" for x in cum)
          + f" ; puissance {100 * rej[:, i].mean():.1f} % ({100 * rej_nf[:, i].mean():.1f} %) ; arrêt futilité DR1 / DR2 : "
          + " / ".join(f"{100 * x:.1f} %" for x in futs))
    VALUES.add_percent(f"t6mc_a_power_{name}", rej[:, i].mean())
print(f"  au moins un rejet : {100 * rej.any(1).mean():.1f} %")
VALUES.add_percent("t6mc_a_power_any", rej.any(1).mean())
Z0 = draw_a(0.3, np.zeros(M))
_, _, lf0 = run_procedure(Z0, CA, tauA(N_A), futility=True)
print("Nul global, ρ = 0,3 : arrêt pour futilité à DR1 / DR2 par test : "
      + " | ".join(f"({n}) " + " / ".join(f"{100 * (lf0[:, i] == k).mean():.0f} %" for k in range(K - 1))
                   for i, n in enumerate(TESTS)))
for i, name in enumerate(TESTS):
    VALUES.add_percent(f"t6mc_a_null_futile_{name}", (lf0[:, i] >= 0).mean())


# ==========================================================================================================
print("\n" + "=" * 104)
print("2. Couche B — hôtes simulés réobservés (cupcake), estimateurs simplifiés, information estimée")
print("=" * 104)
PI_CG = CDN["cdn_cores_cg"] / (CDN["cdn_cores_cg"] + CDN["cdn_cores_ctrl"])
H_W = int(round(N_CG4[-1] / PI_CG))                   # hôtes de la fenêtre au relevé final
P_ENTRY = np.diff(np.concatenate([[0.0], N_CG4 / N_CG4[-1]]))
PI_EXT, PI_INT = 0.04, 0.50                            # classes d'isolement des cœurs parents de (ii) (cupcake)
H_2 = int(round(N_EXT[-1] / PI_EXT))
SLOPE_BGG = CDN["cdn_bgg_common"]                      # gradient commun de D_n4000 par dex
Q_FLIP = 0.30                                          # CG4 → Control4C quand un cœur est reconstruit (cupcake)
SIG_MEAS = 0.07                                        # bruit de remesure du D_n4000 à chaque parution (cupcake)
P_DECISIVE = 0.5                                       # satellites classés de façon décisive (cupcake)
print(f"Fenêtre : {H_W} hôtes, part CG4 {PI_CG:.3f} (R-2026-27), entrée DR1/DR2/final "
      + "/".join(f"{x:.2f}" for x in P_ENTRY) + f" ; (ii) : {H_2} cœurs parents, externe seul {PI_EXT}, "
      f"interne seul {PI_INT} ; bascule CG4 → Control4C à la reconstruction {Q_FLIP} ; remesure D_n4000 σ = {SIG_MEAS}")


def sim_survey(p_rec, delta):
    """Une réalisation : z (M, K), information estimée (M, K) et degrés de liberté (M, K) d'une référence de
    Student (hôtes CG4 − 1 pour (i), (iii), (iv) ; Welch–Satterthwaite pour (ii)). delta : effets en unités de données."""
    # --- hôtes de la fenêtre, 3 satellites chacun
    entry = rng.choice(K, H_W, p=P_ENTRY)
    cg = rng.random(H_W) < PI_CG
    u = 0.5 * rng.standard_normal(H_W)
    nsat = 3 * H_W
    host = np.repeat(np.arange(H_W), 3)

    def new_sats(idx):
        a = rng.standard_normal(idx.size) + u[host[idx]]
        return dict(a=a, x=1.9 + 0.25 * rng.standard_normal(idx.size), U=rng.random(idx.size),
                    dec=rng.random(idx.size) < P_DECISIVE, e0=0.35 - 0.03 * a + 0.17 * rng.standard_normal(idx.size),
                    d0=1.62 + 0.15 * a + 0.12 * rng.standard_normal(idx.size))

    sats = new_sats(np.arange(nsat))
    # --- cœurs parents de (ii)
    entry2 = rng.choice(K, H_2, p=P_ENTRY)
    cls = rng.choice(3, H_2, p=[PI_EXT, PI_INT, 1 - PI_EXT - PI_INT])     # 0 externe seul, 1 interne seul, 2 autre
    a2 = rng.standard_normal((H_2, 3)) + 0.5 * rng.standard_normal((H_2, 1))
    U2, dec2 = rng.random((H_2, 3)), rng.random((H_2, 3)) < P_DECISIVE
    z = np.zeros((M, K))
    info = np.zeros((M, K))
    df = np.zeros((M, K))
    for k in range(K):
        if k > 0:
            seen = entry < k
            rec = seen & (rng.random(H_W) < p_rec[k - 1])
            if rec.any():
                pick = 3 * np.flatnonzero(rec) + rng.integers(0, 3, rec.sum())
                for key, val in new_sats(pick).items():
                    sats[key][pick] = val
                flip = np.where(cg[rec], rng.random(rec.sum()) < Q_FLIP,
                                rng.random(rec.sum()) < Q_FLIP * PI_CG / (1 - PI_CG))
                cg[np.flatnonzero(rec)[flip]] ^= True
            rec2 = (entry2 < k) & (rng.random(H_2) < p_rec[k - 1])
            cls[rec2] = rng.choice(3, rec2.sum(), p=[PI_EXT, PI_INT, 1 - PI_EXT - PI_INT])
            a2[rec2, 0] = rng.standard_normal(rec2.sum())
        on = entry[host] <= k
        lab = cg[host]
        df[[0, 2, 3], k] = np.unique(host[on & lab]).size - 1
        xc = sats["x"] - 1.9
        d4 = sats["d0"] + SLOPE_BGG * xc - delta[3] * lab * xc + SIG_MEAS * rng.standard_normal(nsat)
        q = d4 >= 1.6
        smooth = sats["U"] < np.clip(norm.cdf(0.6 * sats["a"]) + delta[0] * lab, 0, 1)
        ell = sats["e0"] - delta[2] * (lab & q)
        # (i) fraction lisse par satellite, CG4 − Control4C, erreurs groupées par hôte
        diff, var = 0.0, 0.0
        for sign, arm in ((1, lab), (-1, ~lab)):
            sel = on & arm & sats["dec"]
            n_h = np.bincount(host[sel], minlength=H_W)
            y_h = np.bincount(host[sel], weights=smooth[sel], minlength=H_W)
            g = n_h > 0
            m = y_h.sum() / n_h.sum()
            diff += sign * m
            var += ((y_h[g] - m * n_h[g]) ** 2).sum() / n_h.sum() ** 2 * g.sum() / (g.sum() - 1)
        z[0, k], info[0, k] = diff / np.sqrt(var), 1 / var
        # (iii) interaction Q × CG4 sur l'ellipticité, signe inversé
        diff, var = 0.0, 0.0
        for sign, arm in ((1, lab), (-1, ~lab)):
            infl = np.zeros(H_W)
            for qs, qsign in ((True, 1), (False, -1)):
                sel = on & arm & (q == qs)
                n_h = np.bincount(host[sel], minlength=H_W)
                y_h = np.bincount(host[sel], weights=ell[sel], minlength=H_W)
                m = y_h.sum() / n_h.sum()
                diff += sign * qsign * m
                infl += qsign * (y_h - m * n_h) / n_h.sum()
            g = np.bincount(host[on & arm], minlength=H_W) > 0
            var += (infl[g] ** 2).sum() * g.sum() / (g.sum() - 1)
        z[2, k], info[2, k] = -diff / np.sqrt(var), 1 / var
        # (iv) pente de D_n4000 en log R_cen, CG4 − Control4C, signe inversé
        diff, var = 0.0, 0.0
        for sign, arm in ((1, lab), (-1, ~lab)):
            sel = on & arm
            xs, ys, hs = xc[sel], d4[sel], host[sel]
            xd = xs - xs.mean()
            sxx = (xd ** 2).sum()
            b = (xd * (ys - ys.mean())).sum() / sxx
            infl = np.bincount(hs, weights=xd * (ys - ys.mean() - b * xd), minlength=H_W) / sxx
            g = np.bincount(hs, minlength=H_W) > 0
            diff += sign * b
            var += (infl[g] ** 2).sum() * g.sum() / (g.sum() - 1)
        z[3, k], info[3, k] = -diff / np.sqrt(var), 1 / var
        # (ii) fraction lisse moyenne par cœur, externe seul − interne seul (Welch)
        on2 = entry2 <= k
        p2 = np.clip(norm.cdf(0.6 * a2) + delta[1] * (cls == 0)[:, None], 0, 1)
        sm2 = (U2 < p2) & dec2
        nd = dec2.sum(1)
        frac = np.where(nd > 0, sm2.sum(1) / np.maximum(nd, 1), np.nan)
        e_, i_ = frac[on2 & (cls == 0) & (nd > 0)], frac[on2 & (cls == 1) & (nd > 0)]
        var = e_.var(ddof=1) / e_.size + i_.var(ddof=1) / i_.size
        z[1, k], info[1, k] = (e_.mean() - i_.mean()) / np.sqrt(var), 1 / var
        ve, vi = e_.var(ddof=1) / e_.size, i_.var(ddof=1) / i_.size
        df[1, k] = var ** 2 / (ve ** 2 / (e_.size - 1) + vi ** 2 / (i_.size - 1))
    return z, info, df


def sim_many(n, p_rec, delta):
    zs, infos, dfs = zip(*(sim_survey(p_rec, delta) for _ in range(n)))
    return np.array(zs), np.array(infos), np.array(dfs)


def student(z, df):
    """Variante ajoutée après le premier passage : z ramené à l'échelle normale par une référence de Student."""
    return norm.isf(stats.t.sf(z, df))


P_REC = {"base": (0.20, 0.10), "nested": (0.0, 0.0), "stress": (0.40, 0.40)}
z_pilot, info_pilot, _ = sim_many(N_PILOT, P_REC["base"], np.zeros(M))
se_final = np.sqrt(1 / info_pilot[:, :, -1]).mean(0)
I_MAX_B = (1 / se_final ** 2) / R_PLAN[:, -1]           # même I_final/I_max que le plan
EMI_B = THETA / np.sqrt(I_MAX_B)                         # EMI en unités de données de la couche B
print("Pilote (300 tirages, nul) : SE finale moyenne " + " / ".join(f"{x:.4g}" for x in se_final)
      + " ; EMI en unités jouets " + " / ".join(f"{x:.4g}" for x in EMI_B))
print("  I_k/I_max moyen du pilote : " + " | ".join(
    f"({n}) " + "/".join(f"{x:.3f}" for x in (info_pilot[:, i] / I_MAX_B[i]).mean(0)) for i, n in enumerate(TESTS))
      + "  (plan : " + " | ".join("/".join(f"{x:.3f}" for x in R_PLAN[i]) for i in range(M)) + ")")


def evaluate_b(z, info, truth, label):
    """Risque familial (futilité ignorée, puis appliquée) ; renvoie aussi rejets et arrêts avec futilité."""
    r = info / I_MAX_B[None, :, None]
    tau = tau_of(r)
    C = bound_table(info, tau)
    rej, _, _ = run_procedure(z, C, tau, futility=False)
    rej_f, lr_f, lf_f = run_procedure(z, C, tau, futility=True)
    out = dict(rej=rej_f, lr=lr_f, lf=lf_f, single=[], drop=(np.diff(info, axis=2) <= 0).any(2).mean(0),
               capped=(r[:, :, :-1] >= 1).any(2).mean(0))
    if truth.any():
        out["p"], out["p_f"] = fwer(rej, truth), fwer(rej_f, truth)
        out["single"] = [wilson((z[:, i] > C[:, i, 0]).any(1).sum(), z.shape[0]) for i in range(M)]
        print(f"  {label:62s} risque familial {fmt_ci(out['p'])} ; avec futilité {100 * out['p_f'][0]:.2f} %")
    return out


print("Les z simulés ont un léger excès de queue aux petits effectifs (DR1). Variante « Student », ajoutée après "
      "le premier passage et non inscrite : z ramené à l'échelle normale par une loi de Student.")
for case in ("base", "nested", "stress"):
    n = N_B_BASE if case == "base" else N_B
    z, info, df = sim_many(n, P_REC[case], np.zeros(M))
    if case == "base":
        corr_t = [np.corrcoef(z[:, i, 1], z[:, i, 2])[0, 1] for i in range(M)]
        expect = np.sqrt(info[:, :, 1] / info[:, :, 2]).mean(0)
        cross = np.corrcoef(z[:, :, -1].T)
        print("  Corrélation DR2–final des z sous le nul (simulée / brownienne attendue) : " + " | ".join(
            f"({n_}) {a:.2f}/{b:.2f}" for n_, a, b in zip(TESTS, corr_t, expect)))
        print("  Corrélation entre tests au relevé final : (i)–(iii) {:.2f}, (i)–(iv) {:.2f}, (iii)–(iv) {:.2f}, "
              "(i)–(ii) {:.2f}".format(cross[0, 2], cross[0, 3], cross[2, 3], cross[0, 1]))
        print("  Écart-type des z sous le nul, DR1 / DR2 / final : " + " | ".join(
            f"({n_}) " + "/".join(f"{x:.3f}" for x in z[:, i].std(0)) for i, n_ in enumerate(TESTS)))
        print("  Degrés de liberté médians de la référence de Student, DR1 / DR2 / final : " + " | ".join(
            f"({n_}) " + "/".join(f"{x:.0f}" for x in np.median(df[:, i], 0)) for i, n_ in enumerate(TESTS)))
        for i, n_ in enumerate(TESTS):
            VALUES.add(f"t6mc_b_corr_dr2_final_{n_}", corr_t[i], 2)
            VALUES.add(f"t6mc_b_z_sd_dr1_{n_}", z[:, i, 0].std(), 3)
    res = evaluate_b(z, info, np.ones(M, bool), f"nul global, p_rec = {P_REC[case]} ({n} tirages)")
    res_t = evaluate_b(student(z, df), info, np.ones(M, bool), "    même chose, variante Student")
    print("      baisse d'information entre parutions : " + " / ".join(f"{100 * x:.2f} %" for x in res["drop"])
          + " ; t_k plafonné à 1 avant A3 : " + " / ".join(f"{100 * x:.2f} %" for x in res["capped"]))
    for tag, rr in (("", res), ("_student", res_t)):
        VALUES.add(f"t6mc_b_fwer_global_{case}{tag}", 100 * rr["p"][0], 2, note="percent")
        VALUES.add(f"t6mc_b_fwer_global_{case}{tag}_lo", 100 * rr["p"][1], 2)
        VALUES.add(f"t6mc_b_fwer_global_{case}{tag}_hi", 100 * rr["p"][2], 2)
    if case == "base":
        print("      risque de chaque test seul, sans recyclage (nominal " + " / ".join(
            f"{100 * ALPHA * w:.2f}" for w in WEIGHTS) + " %) : normal " + " / ".join(
            f"{100 * p[0]:.2f}" for p in res["single"]) + " ; Student " + " / ".join(
            f"{100 * p[0]:.2f}" for p in res_t["single"]) + " %")
        for i, n_ in enumerate(TESTS):
            VALUES.add(f"t6mc_b_single_{n_}", 100 * res["single"][i][0], 2)
            VALUES.add(f"t6mc_b_single_student_{n_}", 100 * res_t["single"][i][0], 2)
        VALUES.add_percent("t6mc_b_info_drop_max", res["drop"].max())
        # Diagnostic : mêmes informations estimées, z remplacés par un mouvement brownien exact
        info3 = np.tile(info, (3, 1, 1))                 # trois trajectoires par tirage
        inc = np.diff(np.concatenate([np.zeros((3 * n, M, 1)), info3], 2), axis=2)
        zg = np.cumsum(rng.standard_normal(info3.shape) * np.sqrt(inc), 2) / np.sqrt(info3)
        res_g = evaluate_b(zg, info3, np.ones(M, bool), f"    diagnostic : z browniens exacts, mêmes informations ({3 * n})")
        VALUES.add("t6mc_b_fwer_global_brownian", 100 * res_g["p"][0], 2)
        tail = (z > 3.2).mean(0) / norm.sf(3.2)
        print("      P(z > 3,2) simulée / normale, DR1 / DR2 / final : " + " | ".join(
            f"({n_}) " + "/".join(f"{x:.2f}" for x in tail[i]) for i, n_ in enumerate(TESTS)))
        VALUES.add("t6mc_b_tail_ratio_dr1", tail[:, 0].mean(), 1)
        VALUES.add("t6mc_b_tail_ratio_dr2", tail[:, 1].mean(), 1)
        # Variante : aucune dépense à DR1 (A1 réservée à la futilité et à l'étalonnage)
        tau0 = tau_of(info / I_MAX_B[None, :, None])
        tau0[:, :, 0] = 0.0
        C0 = bound_table(info, tau0)
        for tag, zz in (("", z), ("_student", student(z, df))):
            rej0, _, _ = run_procedure(zz, C0, tau0, futility=False)
            p0 = fwer(rej0, np.ones(M, bool))
            print(f"    {'sans dépense à DR1' + (', Student' if tag else ''):60s}   risque familial {fmt_ci(p0)}")
            VALUES.add(f"t6mc_b_fwer_global_nodr1{tag}", 100 * p0[0], 2)
            VALUES.add(f"t6mc_b_fwer_global_nodr1{tag}_hi", 100 * p0[2], 2)

delta = EMI_B * np.array([2.0, 2.0, 2.0, 0.0])
z, info, df = sim_many(N_B, P_REC["base"], delta)
for tag, zz in (("", z), ("_student", student(z, df))):
    res = evaluate_b(zz, info, delta == 0, f"(i)–(iii) à 2 × EMI, (iv) nul ({N_B} tirages){tag and ', Student'}")
    VALUES.add(f"t6mc_b_fwer_partial{tag}", 100 * res["p"][0], 2)
    VALUES.add(f"t6mc_b_fwer_partial{tag}_hi", 100 * res["p"][2], 2)

z, info, df = sim_many(N_B, P_REC["base"], EMI_B)
for tag, zz in (("", z), ("_student", student(z, df))):
    res = evaluate_b(zz, info, np.zeros(M, bool), "")
    rej, lr, lf = res["rej"], res["lr"], res["lf"]
    print(f"  Tous les effets à l'EMI ({N_B} tirages{tag and ', Student'}), futilité appliquée :")
    for i, name in enumerate(TESTS):
        stops = [(lr[:, i] == k).mean() for k in range(K)]
        futs = [(lf[:, i] == k).mean() for k in range(K - 1)]
        print(f"    ({name:3s}) rejet à DR1 / DR2 / final : " + " / ".join(f"{100 * x:.1f} %" for x in stops)
              + f" ; puissance {100 * rej[:, i].mean():.1f} % ; futilité DR1 / DR2 : "
              + " / ".join(f"{100 * x:.1f} %" for x in futs))
        VALUES.add_percent(f"t6mc_b_power_{name}{tag}", rej[:, i].mean())
        if not tag:
            for look, x in zip(LOOKS, stops):
                VALUES.add_percent(f"t6mc_b_stop_{name}_{look}", x)
    print(f"    au moins un rejet : {100 * rej.any(1).mean():.1f} %")

VALUES.write()
