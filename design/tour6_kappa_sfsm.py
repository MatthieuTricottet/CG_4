#!/usr/bin/env python
"""Tour 6 (11 décembre 2026) — Claude : réponse continue SFSM des tests (i) et (ii), échelle κ (R4-2026-03).

  1. Puissance des tests (i) et (ii) en binaire GZ DESI (≥ 0,8) et en SFSM continu, avec les erreurs types SDSS de
     R-2026-18 (fragment CG_3 gemini_desi_baselines.tex) au lieu de l'erreur type GZ1 de tour4 ; seuil de κ au-delà
     duquel le continu l'emporte.
  2. Calibration inscrite de κ, sans étiquette : décalage du SFSM moyen par point de fraction de galaxies précoces,
     ancré sur la classe GZ1 (E/S) des satellites du parent SDSS gelé (z ≤ 0,0452), bras réunis.
  3. EMI continues (5 κ et 8 κ points de SFSM), erreurs types cibles et puissance sous κ_bas, κ retenu et κ_haut.
Aucun contraste CG4 − témoins n'est calculé : la colonne `sample` n'est lue que pour la sous-fenêtre réunie.
Exécution depuis la racine de CG_4 : python -m cg4 --only claude_tour6_kappa_sfsm
"""
from __future__ import annotations

import re

import numpy as np
import pandas as pd
from scipy import optimize, stats

from cg3 import paths  # CG_3 : tables SDSS gelées
from cg3.zcompletion import nearest
from cg4 import paths as cg4_paths
from cg4.values import value_store

VALUES = value_store("claude_tour6_kappa_sfsm", source=__file__)
ALPHA = 0.025
WEIGHT = 0.3                              # poids initial de (i) et (ii) avec (iv) au poids 0,1
T_PLAN = np.array([0.17, 0.45, 1.0])
N_CG4 = np.array([80, 200, 440])          # cupcake, tour 4
N_EXT = np.array([45, 112, 250])          # cupcake, tour 4
EMI_BIN = {"i": 5.0, "ii": 8.0}           # EMI binaires du brouillon v0.6 (points)
MR_MAX = -19.31
SMOOTH_CUT = 0.8
MATCH_ARCSEC = 3.0
N_BOOT, SEED = 3999, 20261211
Z95 = stats.norm.ppf(0.975)


# ---------------------------------------------------------------- plan séquentiel (mêmes fonctions que tour 4/5)
def corr(t):
    t = np.asarray(t)
    return np.sqrt(np.minimum.outer(t, t) / np.maximum.outer(t, t))


def hsd(t, a):
    return a * (1 - np.exp(2 * t)) / (1 - np.exp(2))


def boundaries(t, a):
    c = []
    for k in range(len(t)):
        target = hsd(t[k], a)
        if k == 0:
            c.append(stats.norm.isf(target))
            continue
        mvn = stats.multivariate_normal(mean=np.zeros(k + 1), cov=corr(t[:k + 1]))
        c.append(optimize.brentq(lambda x: (1 - mvn.cdf(np.array(c + [x]))) - target, 0.5, 8.0))
    return np.array(c)


def power(theta, t, c):
    """Puissance cumulée ; theta : z attendu à t = 1."""
    return np.array([1 - stats.multivariate_normal(mean=theta * np.sqrt(t[:k]), cov=corr(t[:k])).cdf(c[:k])
                     for k in range(1, len(t) + 1)])


def final_power(sigma1, emi, n):
    t = n / n[-1]
    return power(emi / (sigma1 / np.sqrt(n[-1])), t, boundaries(t, ALPHA * WEIGHT))


def theta80(t, a):
    c = boundaries(t, a)
    return optimize.brentq(lambda th: power(th, t, c)[-1] - 0.8, 0.5, 10.0)


def raw_values(path):
    return {k: float(v) for k, v in re.findall(r"\\defval\{([a-z0-9_]+)\}.*?% raw=([-+0-9.eE]+)", path.read_text())}


print("=" * 96)
print("1. Binaire GZ DESI ≥ 0,8 contre SFSM continu : erreurs types SDSS de R-2026-18")
print("=" * 96)
desib = raw_values(paths.PROJECT_ROOT / "paper" / "values" / "gemini_desi_baselines.tex")
cdn = raw_values(cg4_paths.VALUES_DIR / "claude_centroid_dn4000.tex")
n_cg4_sdss = int(cdn["cdn_cores_cg"])     # CG4 de la fenêtre sous les définitions transportables (R-2026-27)
se = lambda key: (desib[f"{key}_hi"] - desib[f"{key}_lo"]) / (2 * Z95)
sigma1 = {
    ("i", "bin"): se("desib_c1_smooth_150") * np.sqrt(n_cg4_sdss),
    ("i", "cont"): se("desib_c1_sfsm_150") * np.sqrt(n_cg4_sdss),
    ("ii", "bin"): se("desib_c2_ext_vs_int") * np.sqrt(desib["desib_c2_cont_ext_only"]),  # par cœur « externe seul » du parent
    ("ii", "cont"): se("desib_c2_sfsm_ext_vs_int") * np.sqrt(desib["desib_c2_cont_ext_only"]),
}
units = {"i": N_CG4, "ii": N_EXT}
bridge_gap = desib["desib_bridge_smooth_in_e"] - desib["desib_bridge_smooth_in_s"]
print(f"Base SDSS : {n_cg4_sdss} CG4 (cupcake : nombre de R-2026-27, supposé égal dans R-2026-18) ; "
      f"{int(desib['desib_c2_cont_ext_only'])} cœurs « externe seul ».")
breakeven = {}
for test in ("i", "ii"):
    n = units[test]
    sb, sc = sigma1[(test, "bin")], sigma1[(test, "cont")]
    pw = final_power(sb, EMI_BIN[test], n)
    se_b, se_c = sb / np.sqrt(n[-1]), sc / np.sqrt(n[-1])
    breakeven[test] = bridge_gap * sc / sb
    print(f"({test}) binaire : SE finale {se_b:.2f} pts, puissance à l'EMI {EMI_BIN[test]:.0f} pts "
          + "/".join(f"{x:.0%}" for x in pw) + f" ; SFSM : SE finale {se_c:.2f} pt de score ; "
          f"continu meilleur si κ > {breakeven[test]:.2f}")
    VALUES.add(f"t6k_se_bin_{test}", se_b, 2)
    VALUES.add(f"t6k_se_cont_{test}", se_c, 2)
    VALUES.add_percent(f"t6k_power_bin_{test}", pw[-1])
    VALUES.add(f"t6k_breakeven_{test}", breakeven[test], 2)

print("\n" + "=" * 96)
print("2. Calibration de κ (inscription R4-2026-03) : satellites du parent SDSS, bras réunis, sans étiquette")
print("=" * 96)
sats = pd.read_csv(paths.PARENT_SATELLITES, dtype={"objid": str, "specobjid": str})
gz = pd.read_csv(paths.WP0_FETCHED / "gz_desi.tsv", sep="\t", comment="#",
                 usecols=["RAJ2000", "DEJ2000", "SFSM", "SFFDF"])
gz = gz.apply(pd.to_numeric, errors="coerce").dropna().reset_index(drop=True)
idx, ok = nearest(sats.RA, sats.Dec, gz.RAJ2000, gz.DEJ2000, MATCH_ARCSEC)
sats["sfsm"] = np.where(ok, gz.SFSM.to_numpy(dtype=float)[idx], np.nan)
sats["sffdf"] = np.where(ok, gz.SFFDF.to_numpy(dtype=float)[idx], np.nan)
s = sats[(sats.M_r <= MR_MAX) & sats.sfsm.notna()].reset_index(drop=True)
s["is_e"] = s.es_label.eq("E")
s["is_s"] = s.es_label.eq("S")
s["decisive"] = (s.sfsm >= SMOOTH_CUT) | (s.sffdf >= SMOOTH_CUT)
s["ztier"] = pd.qcut(s.z, 3, labels=["bas", "milieu", "haut"])
print(f"{len(s)} satellites (M_r ≤ {MR_MAX}, GZ DESI à < {MATCH_ARCSEC:.0f}″) dans {s.Group.nunique()} hôtes ; "
      "bornes des tiers de z : " + " / ".join(f"{x:.4f}" for x in s.z.quantile([0, 1/3, 2/3, 1])))

# Contrôle positif : pont GZ1 → GZ DESI de R-2026-18
dec_e = s[s.is_e & s.decisive]
p_smooth_e = float((dec_e.sfsm >= SMOOTH_CUT).mean())
print(f"Contrôle positif : P(SFSM ≥ 0,8 | GZ1 E, décisif) = {p_smooth_e:.1%} (R-2026-18 : "
      f"{desib['desib_bridge_smooth_in_e']:.1%}, sur M_r ≤ {MR_MAX} et satellites des cœurs)")
VALUES.add_percent("t6k_bridge_smooth_in_e", p_smooth_e, 1)


def stats_of(frame, w=None):
    w = np.ones(len(frame)) if w is None else w
    sf, e, sp = frame.sfsm.to_numpy(), frame.is_e.to_numpy(), frame.is_s.to_numpy()
    k_hi = np.average(sf[e], weights=w[e]) - np.average(sf[sp], weights=w[sp])
    f_cls = np.average((e | sp).astype(float), weights=w)
    k_lo = f_cls * k_hi
    sd = np.sqrt(np.cov(sf, aweights=w)) if w.sum() > 1 else np.nan
    dec = np.average(frame.decisive.to_numpy(dtype=float), weights=w)
    return np.array([k_hi, f_cls, k_lo, 0.5 * (k_lo + k_hi), sd, dec])


NAMES = ("kappa_hi", "f_cls", "kappa_lo", "kappa", "sd_sfsm", "decisive")
subsets = {"tout": s, **{f"z_{t}": s[s.ztier.eq(t)] for t in ("bas", "milieu", "haut")}}
if "in_window" in s and "sample" in s:
    subsets["fenetre"] = s[s.in_window.astype(bool) & s["sample"].isin(["CG4", "Control4C"])]
rng = np.random.default_rng(SEED)
results = {}
for tag, frame in subsets.items():
    frame = frame.reset_index(drop=True)
    hosts = pd.Index(frame.Group.unique())
    pos = hosts.get_indexer(frame.Group)
    draws = rng.multinomial(len(hosts), np.full(len(hosts), 1 / len(hosts)), size=N_BOOT)
    est = stats_of(frame)
    boot = np.array([stats_of(frame, draws[b, pos].astype(float)) for b in range(N_BOOT)])
    lo, hi = np.nanquantile(boot, [0.025, 0.975], axis=0)
    results[tag] = (est, lo, hi)
    print(f"[{tag:8s}] n = {len(frame):4d} : " + " ; ".join(
        f"{nm} {e:.3f} [{a:.3f}, {b:.3f}]" for nm, e, a, b in zip(NAMES, est, lo, hi)))
    for nm, e, a, b in zip(NAMES, est, lo, hi):
        if nm in ("f_cls", "decisive"):
            VALUES.add_percent(f"t6k_{tag}_{nm}", e, 0)
        else:
            VALUES.add_estimate(f"t6k_{tag}_{nm}", e, a, b, 3)
    VALUES.add_count(f"t6k_{tag}_n", len(frame))

zmid = s.groupby("ztier", observed=True).z.median().to_numpy()
khi = np.array([results[f"z_{t}"][0][0] for t in ("bas", "milieu", "haut")])
slope = np.polyfit(zmid, khi, 1)[0]
print(f"Pente de κ_haut en z (trois tiers, descriptive) : {slope:+.2f} par unité de z, "
      f"soit {slope * 0.035:+.3f} de z = {zmid[-1]:.3f} à z ≈ {zmid[-1] + 0.035:.3f} (extrapolation indicative)")
VALUES.add("t6k_kappa_hi_zslope", slope, 2)

print("\n" + "=" * 96)
print("3. EMI continues, erreurs types cibles et puissance finale (κ du tiers supérieur en z, règle inscrite)")
print("=" * 96)
est_top = results["z_haut"][0]
kappa = round(float(est_top[3]), 2)
th = theta80(T_PLAN, ALPHA * WEIGHT)
print(f"κ retenu = {kappa:.2f} (κ_bas {est_top[2]:.3f}, κ_haut {est_top[0]:.3f}) ; θ(80 %, HSD γ = −2, α × {WEIGHT}) = {th:.3f}")
VALUES.add("t6k_kappa_used", kappa, 2)
for test in ("i", "ii"):
    sc, n = sigma1[(test, "cont")], units[test]
    emi = EMI_BIN[test] * kappa
    VALUES.add(f"t6k_emi_{test}", emi, 2)
    VALUES.add(f"t6k_target_se_{test}", emi / th, 2)
    flag = "" if kappa > breakeven[test] else "  ← sous le seuil : choix de la réponse à rouvrir (règle inscrite)"
    for lab, k in (("κ_bas", est_top[2]), ("κ retenu", kappa), ("κ_haut", est_top[0])):
        pw = final_power(sc, EMI_BIN[test] * k, n)
        print(f"({test}) {lab:8s} = {k:.3f} : EMI {EMI_BIN[test] * k:.2f} pts SFSM, SE cible {EMI_BIN[test] * k / th:.2f}, "
              "puissance " + "/".join(f"{x:.0%}" for x in pw))
        tag = {"κ_bas": "lo", "κ retenu": "used", "κ_haut": "hi"}[lab]
        VALUES.add_percent(f"t6k_power_cont_{test}_{tag}", pw[-1])
    print(flag) if flag else None

VALUES.write()
