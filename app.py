
"""
PileFlex — application Streamlit
Calcul élastique FHWA et vérifications de rupture B1, B2 et cercles de Mohr.
Le calcul plastique Mohr-Coulomb sécant est supprimé.
"""

import math
import os
from datetime import datetime
from io import BytesIO
from xml.sax.saxutils import escape

import matplotlib
from matplotlib.figure import Figure
import numpy as np
import pandas as pd
import streamlit as st

G_ACC = 9.81
GAMMA_EAU = 9.81
REF = "A (encastré parfait)"
NAN = float("nan")
INF = float("inf")


# =============================================================================
# MOTEUR DE CALCUL
# =============================================================================

def gazetas_fhwa_surface(E, nu, B, L):
    G = E / (2 * (1 + nu))
    ratio = B / L

    Kz0 = G * L / (1 - nu) * (0.73 + 1.54 * ratio**0.75)
    Ky0 = G * L / (2 - nu) * (2 + 2.5 * ratio**0.85)

    Kx0 = (
        G * L / (2 - nu) * (2 + 2.5 * ratio**0.85)
        - G * L / (0.75 - nu) * (0.1 * (1 - ratio))
    )

    Ix = L * B**3 / 12
    Iy = B * L**3 / 12

    Kthx0 = (
        G / (1 - nu) * Ix**0.75
        * (L / B)**0.25 * (2.4 + 0.5 * B / L)
    )

    Kthy0 = (
        G / (1 - nu) * Iy**0.75
        * (3 * (L / B)**0.15)
    )

    return {
        "G": G,
        "Kx0": Kx0,
        "Ky0": Ky0,
        "Kz0": Kz0,
        "Kthx0": Kthx0,
        "Kthy0": Kthy0,
        "Ix": Ix,
        "Iy": Iy
    }


def facteurs_encastrement_fhwa(B, L, d, D):

    if d > min(B, L):
        raise ValueError(
            "La figure 9-6 ne doit pas être utilisée si d > min(B, L)."
        )

    if D <= 0 or d <= 0 or D - d / 2 <= 0:
        raise ValueError(
            "Vérifier les valeurs de D et d."
        )

    ez = (
        1 + 0.095 * (D / B) * (1 + 1.3 * B / L)
    ) * (
        1 + 0.2 * (
            ((2 * L + 2 * B) / (L * B)) * d
        )**0.67
    )

    terme_h = (
        ((D - d / 2) * 16 * (L + B) * d)
        / (B * L**2)
    )**0.4

    ey = (
        1 + 0.15 * (2 * D / B)**0.5
    ) * (1 + 0.52 * terme_h)

    ex = (
        1 + 0.15 * (2 * D / L)**0.5
    ) * (1 + 0.52 * terme_h)

    ethetax = 1 + 2.52 * (d / B) * (
        1 + 2 * (d / B)
        * (d / D)**(-0.20)
        * (B / L)**0.50
    )

    ethetay = 1 + 0.92 * (2 * d / L)**0.60 * (
        1.5 + (2 * d / L)**1.9 * (d / D)**(-0.60)
    )

    return {
        "ez": ez,
        "ex": ex,
        "ey": ey,
        "ethetax": ethetax,
        "ethetay": ethetay
    }


def facteurs_portance(phi_deg):

    p = math.radians(phi_deg)

    if abs(phi_deg) < 1e-10:
        return 1.0, 5.14, 0.0

    Nq = (
        math.exp(math.pi * math.tan(p))
        * math.tan(math.pi / 4 + p / 2)**2
    )

    Nc = (Nq - 1) / math.tan(p)
    Ng = 2 * (Nq + 1) * math.tan(p)

    return Nq, Nc, Ng


def portance(s, B, L, Bx, Lx, V, H):

    phi = s["phi"]
    p = math.radians(phi)

    c = s["c"]
    gam = s["gamma"]
    q = s["q"]

    if Bx <= 0 or Lx <= 0:
        raise ValueError("Dimensions de fondation invalides.")

    if V <= 0:
        raise ValueError("La charge verticale V doit être positive.")

    A = Bx * Lx

    Nq, Nc, Ng = facteurs_portance(phi)

    ratio = B / L

    sq = 1 + ratio * math.sin(p)
    sg = 1 - 0.3 * ratio

    sc = (
        (sq * Nq - 1) / (Nq - 1)
        if abs(Nq - 1) > 1e-10 else 1.0
    )

    delta = math.degrees(math.atan2(abs(H), V))

    ic = (1 - delta / 90)**2
    iq = (1 - delta / 90)**2

    if abs(phi) < 1e-10:

        if delta > 1e-10:
            raise ValueError(
                "La formule de iγ n'est pas définie pour φ' = 0 et δ > 0."
            )

        ig = 1.0

    else:

        if delta > phi:
            raise ValueError(
                f"δ = {delta:.2f}° est supérieur à φ' = {phi:.2f}°."
            )

        ig = (1 - delta / phi)**2

    qu = (
        c * Nc * sc * ic
        + q * Nq * sq * iq
        + 0.5 * gam * B * Ng * sg * ig
    )

    return qu * A, qu, (Nq, Nc, Ng)


def boussinesq_coin(a, b, z):

    m = a / z
    n = b / z

    r2 = m * m + n * n + 1

    t1 = (
        2 * m * n * math.sqrt(r2)
        / (r2 + m * m * n * n)
        * (r2 + 1) / r2
    )

    t2 = math.atan2(
        2 * m * n * math.sqrt(r2),
        r2 - m * m * n * n
    )

    return (t1 + t2) / (4 * math.pi)


# =============================================================================
# CALCUL PRINCIPAL
# =============================================================================

def calculer(p):

    B, L, d, D = p["B"], p["L"], p["d"], p["D"]
    Dp, Hp = p["Dp"], p["Hp"]

    Ec = p["Ec"]
    gamma_c = p["gamma_c"]

    FH = p["FH"]
    FV = p["FV"]
    e_FV = p["e_FV"]
    axe_FH = p["axe"]

    nu_sol = p["nu"]
    c_sol = p["c"]
    phi_sol = p["phi"]

    gamma_unsat = p["gamma_unsat"]
    gamma_sat = p["gamma_sat"]

    z_nappe = p["z_nappe"]
    N_PDELTA = p["N_pdelta"]

    if min(B, L, d, D, Dp, Hp, Ec, gamma_c) <= 0:
        raise ValueError("Les dimensions et propriétés doivent être positives.")

    if axe_FH not in ("x", "y"):
        raise ValueError("La direction de FH doit être x ou y.")

    if d > min(B, L):
        raise ValueError("d > min(B,L) : hors domaine FHWA.")

    if not 0 <= nu_sol < 0.5:
        raise ValueError("Coefficient de Poisson invalide.")

    if not 0 <= phi_sol < 90:
        raise ValueError("Angle de frottement invalide.")

    if FH < 0:
        raise ValueError("FH doit être positif.")

    if not p["sols"]:
        raise ValueError("Au moins une vitesse Vs est nécessaire.")

    avert = []

    # Paramètres du sol

    gamma_sub = gamma_sat - GAMMA_EAU

    if z_nappe is None or z_nappe >= D:
        gamma_base = gamma_unsat
        q_base = gamma_unsat * D
    else:
        gamma_base = gamma_sub
        q_base = (
            gamma_unsat * z_nappe
            + gamma_sub * (D - z_nappe)
        )

    rho_sol = gamma_unsat * 1000.0 / G_ACC

    sols = {}

    for nom, Vs in p["sols"].items():

        if Vs <= 0:
            raise ValueError(f"Vitesse Vs invalide pour {nom}.")

        G_Pa = rho_sol * Vs**2
        G_kPa = G_Pa / 1000.0

        E_kPa = 2.0 * G_kPa * (1.0 + nu_sol)

        sols[nom] = {
            "Vs": Vs,
            "rho": rho_sol,
            "G": G_kPa,
            "E": E_kPa,
            "nu": nu_sol,
            "c": c_sol,
            "phi": phi_sol,
            "gamma": gamma_base,
            "q": q_base
        }

    # Caractéristiques pile et semelle

    Ap = math.pi * Dp**2 / 4
    Wp = Ap * Hp * gamma_c

    Ip = math.pi * Dp**4 / 64
    EI = Ec * Ip

    Ws = B * L * d * gamma_c

    hs = D - d

    As = B * L - Ap

    Ps = As * hs * gamma_unsat

    N = FV + Wp + Ws + Ps

    if N <= 0:
        raise ValueError("Effort vertical total N invalide.")

    if hs < 0:
        avert.append(
            "D < d : le poids des terres sur la semelle devient négatif."
        )

    M_FH_pile = FH * Hp
    M_FV = FV * e_FV

    Mb = M_FH_pile + M_FV
    M = FH * (Hp + d) + M_FV

    delta_p = FH * Hp**3 / (3 * EI)

    m_t = FV / G_ACC
    m_p = Wp / G_ACC
    m_s = Ws / G_ACC

    m_eff_A = m_t + 0.236 * m_p
    m_eff_sol = m_eff_A + m_s

    # Réponse élastique

    def reponse(Kh, Kz, Ktheta, m_eff):

        u_f = FH / Kh if Kh > 0 else 0.0

        theta = M / Ktheta if Ktheta > 0 else 0.0

        u_rotation = (Hp + d) * theta

        u_total = delta_p + u_f + u_rotation

        d_pile = (FV * Hp) / (Ec * Ap)

        d_semelle = N / Kz if Kz > 0 else 0.0

        K_eff = FH / u_total if u_total > 0 else NAN

        T = (
            2 * math.pi * math.sqrt(m_eff / K_eff)
            if K_eff > 0 else NAN
        )

        return {
            "u_f": u_f,
            "theta": theta,
            "u_rotation": u_rotation,
            "u_total": u_total,
            "d_pile": d_pile,
            "d_semelle": d_semelle,
            "d_total": d_pile + d_semelle,
            "K_eff": K_eff,
            "T": T,
            "f": 1 / T if T > 0 else NAN,
            "m_eff": m_eff
        }

    e_fhwa = facteurs_encastrement_fhwa(B, L, d, D)

    elas = {
        REF: reponse(0, 0, 0, m_eff_A)
    }

    K_fhwa = {}

    for nom, s in sols.items():

        surf = gazetas_fhwa_surface(
            s["E"], s["nu"], B, L
        )

        k = {
            "surface": surf,
            "Kx": surf["Kx0"] * e_fhwa["ex"],
            "Ky": surf["Ky0"] * e_fhwa["ey"],
            "Kz": surf["Kz0"] * e_fhwa["ez"],
            "Kthx": surf["Kthx0"] * e_fhwa["ethetax"],
            "Kthy": surf["Kthy0"] * e_fhwa["ethetay"]
        }

        K_fhwa[nom] = k

        Kh, Ktheta = (
            (k["Kx"], k["Kthy"])
            if axe_FH == "x"
            else (k["Ky"], k["Kthx"])
        )

        elas[nom] = reponse(
            Kh, k["Kz"], Ktheta, m_eff_sol
        )

    # Effet P-Delta

    pdelta = {}

    for nom, r in elas.items():

        uf = r["u_f"]

        delta_rel_1 = r["u_total"] - uf

        if nom == REF:
            Ktheta = 0.0
        else:
            k = K_fhwa[nom]
            Ktheta = (
                k["Kthy"]
                if axe_FH == "x"
                else k["Kthx"]
            )

        a_pile = Hp**2 / (2 * EI)

        a_rotation = (
            (Hp + d) / Ktheta
            if Ktheta > 0 else 0.0
        )

        a_pdelta = a_pile + a_rotation

        denom = 1.0 - N_PDELTA * a_pdelta

        if denom <= 0:

            M2 = NAN
            theta_2 = NAN
            delta_rel_2 = NAN
            u_total_2 = NAN
            Mb_2 = NAN
            M_semelle_2 = NAN

            avert.append(
                f"P-Delta — {nom} : instabilité, résultats non exploitables."
            )

        else:

            M2 = N_PDELTA * delta_rel_1 / denom

            theta_2 = (
                (M + M2) / Ktheta
                if Ktheta > 0 else 0.0
            )

            delta_rel_2 = delta_rel_1 + M2 * a_pdelta

            u_total_2 = uf + delta_rel_2

            Mb_2 = Mb + M2
            M_semelle_2 = M + M2

        pdelta[nom] = {
            "u_f": uf,
            "delta_rel_1": delta_rel_1,
            "delta_rel_2": delta_rel_2,
            "M2": M2,
            "Mb_1": Mb,
            "Mb_2": Mb_2,
            "M_semelle_1": M,
            "M_semelle_2": M_semelle_2,
            "theta_1": r["theta"],
            "theta_2": theta_2,
            "u_total_1": r["u_total"],
            "u_total_2": u_total_2,
            "denom_stabilite": denom
        }

    # Vérification B1

    e_res = abs(M / N)

    Bp = B - 2 * e_res

    if Bp <= 0:
        raise ValueError("Largeur effective B' invalide.")

    A_eff = Bp * L

    q_moy = N / (B * L)

    qmax = q_moy * (1 + 6 * e_res / B)
    qmin = q_moy * (1 - 6 * e_res / B)

    tiers_central = e_res <= B / 6

    if tiers_central:

        statut_b1 = (
            "Résultante dans le tiers central : "
            "contact entièrement comprimé."
        )

    else:

        statut_b1 = (
            "Excentricité hors tiers central : "
            "décollement partiel possible."
        )

        avert.append(statut_b1)

    # Vérification B2

    mc = {}
    erreur_portance = None

    for nom, s in sols.items():

        Nq, Nc, Ng = facteurs_portance(s["phi"])

        try:

            Rv, qu, _ = portance(
                s, B, L, Bp, L, N, FH
            )

            FSv = Rv / N

        except ValueError as exc:

            Rv = NAN
            qu = NAN
            FSv = NAN

            erreur_portance = str(exc)

        tan_phi_i = math.tan(
            math.radians(s["phi"])
        )

        HR = s["c"] * A_eff + N * tan_phi_i

        FSh = HR / FH if FH != 0 else INF

        Vult, _, _ = portance(
            s, B, L, B, L, 1.0, 0.0
        )

        Hult = s["c"] * As + N * tan_phi_i

        Mult = (
            N * B / 2 * (1 - N / Vult)
            if Vult > N else NAN
        )

        M_renv = FH * (Hp + d)

        e_renv = M_renv / N

        M_stab = N * (B / 2 - e_renv)

        FS_rev = (
            M_stab / M_renv
            if M_renv > 0 else INF
        )

        mc[nom] = {
            "Nq": Nq,
            "Nc": Nc,
            "Ng": Ng,
            "qu": qu,
            "Rv": Rv,
            "FSv": FSv,
            "HR": HR,
            "FSh": FSh,
            "Vult": Vult,
            "Hult": Hult,
            "Mult": Mult,
            "M_renv": M_renv,
            "M_stab": M_stab,
            "FS_rev": FS_rev,
            "e": e_renv,
            "verification_e": e_renv <= B / 6
        }

    if erreur_portance:
        avert.append(
            f"Portance sous charge inclinée non calculable : {erreur_portance}"
        )

    # Cercles de Mohr

    mohr = {}

    z = B / 2

    for nom, s in sols.items():

        ph = math.radians(s["phi"])

        sv0 = s["gamma"] * (D + z)

        qn = N / As - s["gamma"] * D

        dsv = (
            4 * qn
            * boussinesq_coin(B / 2, L / 2, z)
        )

        dsh = s["nu"] / (1 - s["nu"]) * dsv

        s1 = sv0 + dsv

        s3 = (1 - math.sin(ph)) * sv0 + dsh

        cen = (s1 + s3) / 2
        rad = (s1 - s3) / 2

        rad_f = (
            cen * math.sin(ph)
            + s["c"] * math.cos(ph)
        )

        mohr[nom] = {
            "sv0": sv0,
            "dsv": dsv,
            "s1": s1,
            "s3": s3,
            "centre": cen,
            "rayon": rad,
            "rayon_limite": rad_f,
            "FS": rad_f / rad if rad > 0 else NAN,
            "c": s["c"],
            "phi": s["phi"]
        }

    v = {
        "Ap": Ap,
        "Wp": Wp,
        "Ip": Ip,
        "EI": EI,
        "Ws": Ws,
        "As": As,
        "Ps": Ps,
        "N": N,
        "M_FH_pile": M_FH_pile,
        "M_FV": M_FV,
        "Mb": Mb,
        "M": M,
        "delta_p": delta_p,
        "m_t": m_t,
        "m_p": m_p,
        "m_s": m_s,
        "m_eff_A": m_eff_A,
        "m_eff_sol": m_eff_sol,
        "gamma_base": gamma_base,
        "q_base": q_base,
        "e_res": e_res,
        "B": B,
        "Bp": Bp,
        "A_eff": A_eff,
        "q_moy": q_moy,
        "qmax": qmax,
        "qmin": qmin,
        "tiers_central": tiers_central,
        "statut_b1": statut_b1,
        "N_pdelta": N_PDELTA,
        "axe": axe_FH
    }

    return {
        "v": v,
        "e_fhwa": e_fhwa,
        "K_fhwa": K_fhwa,
        "elas": elas,
        "pdelta": pdelta,
        "mc": mc,
        "mohr": mohr,
        "interface": (N / A_eff, FH / A_eff),
        "avertissements": avert
    }


# =============================================================================
# FORMATAGE DES NOMBRES
# =============================================================================

def fmt_num(x):

    if x is None:
        return "—"

    if isinstance(x, (bool, np.bool_)):
        return "Oui" if x else "Non"

    if isinstance(x, str):
        return x

    try:
        xf = float(x)
    except (TypeError, ValueError):
        return str(x)

    if math.isnan(xf):
        return "—"

    if math.isinf(xf):
        return "∞" if xf > 0 else "−∞"

    if xf == 0:
        return "0"

    a = abs(xf)

    if a >= 1e4:
        s = f"{xf:,.0f}"
    elif a >= 100:
        s = f"{xf:,.2f}"
    elif a >= 1:
        s = f"{xf:.3f}"
    else:
        s = f"{xf:.{3 - math.floor(math.log10(a))}f}"

    return s.replace(",", " ")


def fmt_rotation(x):
    """
    Affiche une rotation sous la forme :
    coefficient × 10⁻⁷ rad.

    La valeur de départ reste exprimée en radians.
    Seul son affichage est transformé.
    """

    if x is None:
        return "—"

    try:
        xf = float(x)
    except (TypeError, ValueError):
        return str(x)

    if not math.isfinite(xf):
        return "—"

    coefficient = xf / 1e-7

    return f"{coefficient:.3f} × 10⁻⁷"


# =============================================================================
# DONNÉES DU PROJET
# =============================================================================

def donnees_projet(p):

    nappe = p["z_nappe"]

    lignes = [
        ("Largeur de la semelle B", p["B"], "m"),
        ("Longueur de la semelle L", p["L"], "m"),
        ("Épaisseur de la semelle d", p["d"], "m"),
        ("Profondeur de la base D", p["D"], "m"),
        ("Diamètre de la pile Dp", p["Dp"], "m"),
        ("Hauteur de la pile Hp", p["Hp"], "m"),
        ("Module du béton Ec", p["Ec"], "kN/m²"),
        ("Poids volumique du béton γc", p["gamma_c"], "kN/m³"),
        ("Charge horizontale FH", p["FH"], "kN"),
        ("Charge verticale FV", p["FV"], "kN"),
        ("Excentricité signée e_FV", p["e_FV"], "m"),
        ("Direction de FH", p["axe"], ""),
        ("Coefficient de Poisson ν", p["nu"], ""),
        ("Cohésion effective c'", p["c"], "kPa"),
        ("Angle de frottement φ'", p["phi"], "°"),
        ("Poids volumique non saturé", p["gamma_unsat"], "kN/m³"),
        ("Poids volumique saturé", p["gamma_sat"], "kN/m³"),
        (
            "Profondeur de la nappe",
            nappe if nappe is not None else "non prise en compte",
            "m" if nappe is not None else ""
        ),
        ("Effort normal P-Delta", p["N_pdelta"], "kN")
    ]

    lignes += [
        (f"Vitesse de cisaillement {nom}", Vs, "m/s")
        for nom, Vs in p["sols"].items()
    ]

    lignes += [
        (
            f"Module de cisaillement Gmax {nom}",
            (p["gamma_unsat"] * 1000.0 / G_ACC) * Vs**2 / 1e6,
            "MPa"
        )
        for nom, Vs in p["sols"].items()
    ]

    lignes += [
        (
            f"Module de Young équivalent Es {nom}",
            2.0 * (p["gamma_unsat"] * 1000.0 / G_ACC)
            * Vs**2 * (1.0 + p["nu"]) / 1e6,
            "MPa"
        )
        for nom, Vs in p["sols"].items()
    ]

    return pd.DataFrame(
        lignes,
        columns=["Paramètre", "Valeur", "Unité"]
    )


# =============================================================================
# TABLEAUX DES RÉSULTATS
# =============================================================================

def tableaux(r):

    v = r["v"]
    elas = r["elas"]
    pdelta = r["pdelta"]
    mc = r["mc"]

    T = {}

    T["Caracteristiques"] = (
        "Caractéristiques pile / semelle",
        pd.DataFrame([
            ("Section de la pile Ap", v["Ap"], "m²"),
            ("Poids de la pile Wp", v["Wp"], "kN"),
            ("Inertie de la pile Ip", v["Ip"], "m⁴"),
            ("Rigidité en flexion EI", v["EI"] / 1000, "MN·m²"),
            ("Poids de la semelle Ws", v["Ws"], "kN"),
            ("Surface semelle hors pile As", v["As"], "m²"),
            ("Poids des terres Ps", v["Ps"], "kN"),
            ("Effort vertical total N", v["N"], "kN"),
            ("Moment FH·Hp", v["M_FH_pile"], "kN·m"),
            ("Moment FV·e_FV", v["M_FV"], "kN·m"),
            ("Moment à la base de la pile Mb", v["Mb"], "kN·m"),
            ("Moment à la base de la semelle M", v["M"], "kN·m"),
            ("Flèche de la pile", v["delta_p"] * 1000, "mm"),
            ("Poids volumique sous la base γ", v["gamma_base"], "kN/m³"),
            ("Contrainte des terres q", v["q_base"], "kPa")
        ], columns=["Grandeur", "Valeur", "Unité"])
    )

    T["Masses"] = (
        "Composition des masses",
        pd.DataFrame([
            ("FV/g", v["m_t"], "t"),
            ("Masse de la pile mp", v["m_p"], "t"),
            ("Contribution modale 0,236·mp", 0.236 * v["m_p"], "t"),
            ("Masse de la semelle ms", v["m_s"], "t"),
            ("Masse effective encastrée", v["m_eff_A"], "t"),
            ("Masse effective avec semelle mobile", v["m_eff_sol"], "t")
        ], columns=["Grandeur", "Valeur", "Unité"])
    )

    noms_f = {
        "ez": "e_z",
        "ex": "e_x",
        "ey": "e_y",
        "ethetax": "e_θx",
        "ethetay": "e_θy"
    }

    T["Facteurs_FHWA"] = (
        "Facteurs d'encastrement FHWA",
        pd.DataFrame([
            (noms_f[k], val)
            for k, val in r["e_fhwa"].items()
        ], columns=["Facteur", "Valeur"])
    )

    T["Rigidites_FHWA"] = (
        "Rigidités FHWA",
        pd.DataFrame([
            {
                "Sol": nom,
                "G (MPa)": k["surface"]["G"] / 1000,
                "Kx surface (MN/m)": k["surface"]["Kx0"] / 1000,
                "Kx encastré (MN/m)": k["Kx"] / 1000,
                "Ky surface (MN/m)": k["surface"]["Ky0"] / 1000,
                "Ky encastré (MN/m)": k["Ky"] / 1000,
                "Kz encastré (MN/m)": k["Kz"] / 1000,
                "Kθx (MN·m/rad)": k["Kthx"] / 1000,
                "Kθy (MN·m/rad)": k["Kthy"] / 1000
            }
            for nom, k in r["K_fhwa"].items()
        ])
    )

    T["Reponse_elastique"] = (
        "Réponse élastique : déplacements, rotation, tassements",
        pd.DataFrame([
            {
                "Modèle": nom,
                "Δ flexion pile (mm)": v["delta_p"] * 1000,
                "u translation (mm)": e["u_f"] * 1000,
                "θ semelle (rad)": e["theta"],
                "u rotation (mm)": e["u_rotation"] * 1000,
                "u total tête (mm)": e["u_total"] * 1000,
                "Raccourcissement pile (mm)": e["d_pile"] * 1000,
                "Tassement semelle (mm)": e["d_semelle"] * 1000,
                "Tassement total (mm)": e["d_total"] * 1000
            }
            for nom, e in elas.items()
        ])
    )

    T["Periode"] = (
        "Période propre",
        pd.DataFrame([
            {
                "Modèle": nom,
                "m_eff (t)": e["m_eff"],
                "Keff (MN/m)": e["K_eff"] / 1000,
                "T (s)": e["T"],
                "f (Hz)": e["f"]
            }
            for nom, e in elas.items()
        ])
    )

    T["P_Delta"] = (
        "Effet du second ordre P-Delta",
        pd.DataFrame([
            {
                "Modèle": nom,
                "N P-Delta (kN)": v["N_pdelta"],
                "u tête 1er ordre (mm)": x["u_total_1"] * 1000,
                "u semelle (mm)": x["u_f"] * 1000,
                "Δu 1er ordre (mm)": x["delta_rel_1"] * 1000,
                "M2 (kN·m)": x["M2"],
                "Mb 1er ordre (kN·m)": x["Mb_1"],
                "Mb 2e ordre (kN·m)": x["Mb_2"],
                "M semelle 1er ordre (kN·m)": x["M_semelle_1"],
                "M semelle 2e ordre (kN·m)": x["M_semelle_2"],
                "θ 1er ordre (rad)": x["theta_1"],
                "θ 2e ordre (rad)": x["theta_2"],
                "u tête 2e ordre (mm)": x["u_total_2"] * 1000,
                "1 − N·a": x["denom_stabilite"]
            }
            for nom, x in pdelta.items()
        ])
    )

    T["B1_Excentricite"] = (
        "B1 — Excentricité résultante et surface effective",
        pd.DataFrame([
            ("Excentricité résultante e", v["e_res"], "m"),
            ("B/6", v["B"] / 6, "m"),
            ("B/2", v["B"] / 2, "m"),
            ("Contrainte moyenne q", v["q_moy"], "kPa"),
            ("q max", v["qmax"], "kPa"),
            ("q min", v["qmin"], "kPa"),
            ("Largeur effective B'", v["Bp"], "m"),
            ("Surface effective A'", v["A_eff"], "m²"),
            ("N/A'", v["N"] / v["A_eff"], "kPa"),
            ("Résultante dans le tiers central",
             "Oui" if v["tiers_central"] else "Non", "")
        ], columns=["Grandeur", "Valeur", "Unité"])
    )

    T["B2_Portance"] = (
        "B2 — Portance, glissement et renversement",
        pd.DataFrame([
            {
                "Sol": nom,
                "Nq": m["Nq"],
                "Nc": m["Nc"],
                "Nγ": m["Ng"],
                "qu (kPa)": m["qu"],
                "Rv (kN)": m["Rv"],
                "FS portance": m["FSv"],
                "HR (kN)": m["HR"],
                "FS glissement": m["FSh"],
                "M renversant (kN·m)": m["M_renv"],
                "M stabilisant (kN·m)": m["M_stab"],
                "FS renversement": m["FS_rev"],
                "e (m)": m["e"],
                "Tiers central": "Oui" if m["verification_e"] else "Non",
                "Vult (kN)": m["Vult"],
                "Hult (kN)": m["Hult"],
                "Mult (kN·m)": m["Mult"]
            }
            for nom, m in mc.items()
        ])
    )

    T["Cercles_Mohr"] = (
        "Cercles de Mohr",
        pd.DataFrame([
            {
                "Sol": nom,
                "σ'v0 (kPa)": m["sv0"],
                "Δσv (kPa)": m["dsv"],
                "σ'1 (kPa)": m["s1"],
                "σ'3 (kPa)": m["s3"],
                "Centre (kPa)": m["centre"],
                "Rayon (kPa)": m["rayon"],
                "Rayon limite (kPa)": m["rayon_limite"],
                "FS illustratif": m["FS"]
            }
            for nom, m in r["mohr"].items()
        ])
    )

    return T


# =============================================================================
# FIGURES
# =============================================================================

TITRES_FIGURES = {
    "fig_elastique": "Déplacement en tête et période : encastrement parfait et sol élastique",
    "fig_rotations": "Rotation de la semelle : 1er et 2e ordre",
    "fig_mb": "Moment à la base de la pile : 1er et 2e ordre",
    "fig_ms": "Moment à la base de la semelle : 1er et 2e ordre",
    "fig_m2": "Moment additionnel M2 dû à l'effet P-Delta",
    "fig_fs": "Coefficients de sécurité indicatifs",
    "fig_mohr": "Cercles de Mohr"
}


def _png(fig):

    buf = BytesIO()

    fig.savefig(
        buf,
        format="png",
        dpi=130,
        bbox_inches="tight"
    )

    return buf.getvalue()


def _barres(ax, x, valeurs, largeur, label, fmt):

    hauteurs = [
        val if math.isfinite(val) else 0.0
        for val in valeurs
    ]

    textes = [
        fmt.format(val) if math.isfinite(val) else fmt_num(val)
        for val in valeurs
    ]

    b = ax.bar(
        x,
        hauteurs,
        largeur,
        label=label
    )

    ax.bar_label(
        b,
        labels=textes,
        fontsize=8
    )


def _habiller(ax, x, noms, ylabel, titre=None, rotation=10):

    ax.set_xticks(
        x,
        noms,
        rotation=rotation
    )

    ax.set_ylabel(ylabel)

    if titre:
        ax.set_title(titre)

    ax.grid(axis="y", alpha=0.3)
    ax.legend()


def _comparaison(
    noms,
    v1,
    v2,
    lab1,
    lab2,
    ylabel,
    titre,
    fmt
):

    fig = Figure(figsize=(9, 4.8))

    ax = fig.subplots()

    x = np.arange(len(noms))

    w = 0.36

    _barres(ax, x - w / 2, v1, w, lab1, fmt)
    _barres(ax, x + w / 2, v2, w, lab2, fmt)

    _habiller(
        ax,
        x,
        noms,
        ylabel,
        titre
    )

    fig.tight_layout()

    return _png(fig)


def figures(r):

    elas = r["elas"]
    pdelta = r["pdelta"]
    mc = r["mc"]

    out = {}

    noms = list(elas)

    x = np.arange(len(noms))

    fig = Figure(figsize=(13, 4.8))

    axs = fig.subplots(1, 2)

    for ax, (cle, fac, lab) in zip(
        axs,
        [
            ("u_total", 1000, "Déplacement horizontal en tête (mm)"),
            ("T", 1, "Période propre estimée T (s)")
        ]
    ):

        _barres(
            ax,
            x,
            [elas[n][cle] * fac for n in noms],
            0.55,
            "Réponse élastique",
            "{:.3f}"
        )

        _habiller(
            ax,
            x,
            noms,
            lab,
            rotation=12
        )

    fig.suptitle(
        "Comparaison : encastrement parfait et fondations sur sol élastique"
    )

    fig.tight_layout()

    out["fig_elastique"] = _png(fig)

    noms = list(pdelta)

    col = lambda cle: [
        pdelta[n][cle] for n in noms
    ]

    # ROTATIONS : affichage en coefficient × 10⁻⁷

    out["fig_rotations"] = _comparaison(
        noms,
        [
            x / 1e-7 if math.isfinite(x) else NAN
            for x in col("theta_1")
        ],
        [
            x / 1e-7 if math.isfinite(x) else NAN
            for x in col("theta_2")
        ],
        "1er ordre",
        "2e ordre",
        "Rotation de la semelle (×10⁻⁷ rad)",
        TITRES_FIGURES["fig_rotations"],
        "{:.3f}"
    )

    out["fig_mb"] = _comparaison(
        noms,
        col("Mb_1"),
        col("Mb_2"),
        "1er ordre",
        "2e ordre",
        "Moment (kN·m)",
        TITRES_FIGURES["fig_mb"],
        "{:.2f}"
    )

    out["fig_ms"] = _comparaison(
        noms,
        col("M_semelle_1"),
        col("M_semelle_2"),
        "1er ordre",
        "2e ordre",
        "Moment (kN·m)",
        TITRES_FIGURES["fig_ms"],
        "{:.2f}"
    )

    fig = Figure(figsize=(9, 4.8))

    ax = fig.subplots()

    x = np.arange(len(noms))

    _barres(
        ax,
        x,
        col("M2"),
        0.5,
        "Moment M2",
        "{:.2f}"
    )

    _habiller(
        ax,
        x,
        noms,
        "M2 (kN·m)",
        TITRES_FIGURES["fig_m2"]
    )

    fig.tight_layout()

    out["fig_m2"] = _png(fig)

    noms = list(mc)

    fig = Figure(figsize=(9, 4.8))

    ax = fig.subplots()

    x = np.arange(len(noms))

    w = 0.36

    _barres(
        ax,
        x - w / 2,
        [mc[n]["FSv"] for n in noms],
        w,
        "Portance Rv/N",
        "{:.2f}"
    )

    _barres(
        ax,
        x + w / 2,
        [mc[n]["FSh"] for n in noms],
        w,
        "Glissement HR/FH",
        "{:.2f}"
    )

    ax.axhline(
        1.0,
        color="black",
        lw=1,
        ls="--",
        label="FS = 1"
    )

    _habiller(
        ax,
        x,
        noms,
        "Coefficient de sécurité indicatif",
        "Vérifications Mohr–Coulomb simplifiées",
        0
    )

    fig.tight_layout()

    out["fig_fs"] = _png(fig)

    sig_i, tau_i = r["interface"]

    fig = Figure(
        figsize=(5 * len(r["mohr"]), 4.8)
    )

    axs = np.atleast_1d(
        fig.subplots(1, len(r["mohr"]))
    )

    t = np.linspace(0, np.pi, 200)

    for axm, (nom, m) in zip(
        axs,
        r["mohr"].items()
    ):

        ph = math.radians(m["phi"])

        axm.plot(
            m["centre"] + m["rayon"] * np.cos(t),
            m["rayon"] * np.sin(t),
            label="Cercle de Mohr"
        )

        axm.plot(
            m["centre"] + m["rayon_limite"] * np.cos(t),
            m["rayon_limite"] * np.sin(t),
            ":",
            label="Cercle limite"
        )

        sig = np.linspace(
            0,
            max(
                m["centre"] + m["rayon_limite"],
                sig_i
            ) * 1.1,
            100
        )

        axm.plot(
            sig,
            m["c"] + sig * math.tan(ph),
            "k",
            label="τ = c' + σ'·tan φ'"
        )

        axm.plot(
            sig_i,
            tau_i,
            "o",
            label="Interface"
        )

        fs = (
            f"{m['FS']:.2f}"
            if math.isfinite(m["FS"])
            else "—"
        )

        axm.set_title(
            f"{nom} | FS illustratif = {fs}"
        )

        axm.set_xlabel("σ' (kPa)")
        axm.set_ylabel("τ (kPa)")

        axm.set_xlim(left=0)
        axm.set_ylim(bottom=0)

        axm.grid(alpha=0.3)

    axs[0].legend(fontsize=7)

    fig.tight_layout()

    out["fig_mohr"] = _png(fig)

    return out


# =============================================================================
# EXPORT PDF
# =============================================================================

def _polices_pdf():

    from reportlab.lib.fonts import addMapping
    from reportlab.pdfbase import pdfmetrics
    from reportlab.pdfbase.ttfonts import TTFont

    try:

        if "DejaVu" not in pdfmetrics.getRegisteredFontNames():

            dossier = os.path.join(
                matplotlib.get_data_path(),
                "fonts",
                "ttf"
            )

            pdfmetrics.registerFont(
                TTFont(
                    "DejaVu",
                    os.path.join(dossier, "DejaVuSans.ttf")
                )
            )

            pdfmetrics.registerFont(
                TTFont(
                    "DejaVu-Bold",
                    os.path.join(dossier, "DejaVuSans-Bold.ttf")
                )
            )

            pdfmetrics.registerFont(
                TTFont(
                    "DejaVu-Oblique",
                    os.path.join(dossier, "DejaVuSans-Oblique.ttf")
                )
            )

            addMapping("DejaVu", 0, 0, "DejaVu")
            addMapping("DejaVu", 1, 0, "DejaVu-Bold")
            addMapping("DejaVu", 0, 1, "DejaVu-Oblique")
            addMapping("DejaVu", 1, 1, "DejaVu-Bold")

        return (
            "DejaVu",
            "DejaVu-Bold",
            "DejaVu-Oblique"
        )

    except Exception:

        return (
            "Helvetica",
            "Helvetica-Bold",
            "Helvetica-Oblique"
        )


def rapport_pdf(params, r, tabs, imgs):

    from reportlab.lib import colors
    from reportlab.lib.enums import TA_RIGHT
    from reportlab.lib.pagesizes import A4
    from reportlab.lib.styles import ParagraphStyle, getSampleStyleSheet
    from reportlab.lib.units import mm
    from reportlab.lib.utils import ImageReader
    from reportlab.pdfbase.pdfmetrics import stringWidth

    from reportlab.platypus import (
        Image,
        KeepTogether,
        Paragraph,
        SimpleDocTemplate,
        Spacer,
        Table,
        TableStyle
    )

    normale, grasse, italique = _polices_pdf()

    styles = getSampleStyleSheet()

    for nom in (
        "Title",
        "Heading1",
        "Heading2",
        "Heading3"
    ):
        styles[nom].fontName = grasse

    h1 = ParagraphStyle(
        "h1",
        parent=styles["Heading1"],
        fontSize=14,
        spaceBefore=10,
        textColor=colors.HexColor("#12304A"),
        keepWithNext=1
    )

    h3 = ParagraphStyle(
        "h3",
        parent=styles["Heading3"],
        fontSize=10,
        spaceBefore=6,
        spaceAfter=3
    )

    texte = ParagraphStyle(
        "texte",
        parent=styles["Normal"],
        fontName=normale,
        fontSize=8.5,
        leading=11
    )

    note = ParagraphStyle(
        "note",
        parent=texte,
        fontName=italique,
        textColor=colors.HexColor("#444444")
    )

    alerte = ParagraphStyle(
        "alerte",
        parent=texte,
        textColor=colors.HexColor("#8A4B00")
    )

    cellule = ParagraphStyle(
        "cellule",
        parent=texte,
        fontSize=6.8,
        leading=8.2
    )

    cellule_num = ParagraphStyle(
        "cellule_num",
        parent=cellule,
        alignment=TA_RIGHT
    )

    entete = ParagraphStyle(
        "entete",
        parent=cellule,
        fontName=grasse,
        textColor=colors.white
    )

    buf = BytesIO()

    doc = SimpleDocTemplate(
        buf,
        pagesize=A4,
        leftMargin=15 * mm,
        rightMargin=15 * mm,
        topMargin=14 * mm,
        bottomMargin=16 * mm,
        title="Rapport PileFlex",
        author="PileFlex"
    )

    W = doc.width

    def table(df):

        if df.shape[1] > 9:

            df = df.set_index(
                df.columns[0]
            ).T.reset_index()

            df.columns = (
                ["Grandeur"]
                + [str(c) for c in df.columns[1:]]
            )

        lignes = [
            list(row)
            for row in df.itertuples(index=False)
        ]

        colonnes_rotation = {
            "θ semelle (rad)",
            "θ 1er ordre (rad)",
            "θ 2e ordre (rad)"
        }

        textes = [
            [
                fmt_rotation(x)
                if str(nom) in colonnes_rotation
                else fmt_num(x)
                for nom, x in zip(df.columns, ligne)
            ]
            for ligne in lignes
        ]

        marge = 8

        largeurs = []

        for j, nom in enumerate(df.columns):

            corps = max(
                (
                    stringWidth(
                        t[j],
                        normale,
                        cellule.fontSize
                    )
                    for t in textes
                ),
                default=0
            )

            mot = max(
                (
                    stringWidth(
                        m,
                        grasse,
                        entete.fontSize
                    )
                    for m in str(nom).split()
                ),
                default=0
            )

            largeurs.append(
                max(corps, mot, 18) + marge
            )

        if sum(largeurs) > W:

            excedent = sum(largeurs) - W

            largeurs[0] = max(
                largeurs[0] - excedent,
                0.22 * W
            )

            if sum(largeurs) > W:

                largeurs = [
                    w * W / sum(largeurs)
                    for w in largeurs
                ]

        data = [[
            Paragraph(escape(str(c)), entete)
            for c in df.columns
        ]]

        for ligne, ligne_txt in zip(lignes, textes):

            data.append([
                Paragraph(
                    escape(t),
                    cellule_num
                    if isinstance(x, (int, float, np.floating))
                    and not isinstance(x, (bool, np.bool_))
                    else cellule
                )
                for x, t in zip(ligne, ligne_txt)
            ])

        tbl = Table(
            data,
            colWidths=largeurs,
            repeatRows=1,
            hAlign="LEFT"
        )

        tbl.setStyle(TableStyle([
            ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#12304A")),
            ("ROWBACKGROUNDS", (0, 1), (-1, -1), [
                colors.white,
                colors.HexColor("#F1F6F8")
            ]),
            ("GRID", (0, 0), (-1, -1), 0.25, colors.HexColor("#B8C7D1")),
            ("VALIGN", (0, 0), (-1, -1), "MIDDLE"),
            ("TOPPADDING", (0, 0), (-1, -1), 2),
            ("BOTTOMPADDING", (0, 0), (-1, -1), 2),
            ("LEFTPADDING", (0, 0), (-1, -1), 3),
            ("RIGHTPADDING", (0, 0), (-1, -1), 3)
        ]))

        return tbl

    def image(cle, fraction=1.0):

        png = imgs[cle]

        iw, ih = ImageReader(
            BytesIO(png)
        ).getSize()

        w = W * fraction

        return Image(
            BytesIO(png),
            width=w,
            height=w * ih / iw
        )

    story = [
        Paragraph(
            "PileFlex — Rapport de calcul préliminaire",
            styles["Title"]
        ),
        Paragraph(
            escape(
                f"Généré le {datetime.now():%d/%m/%Y à %H:%M}. "
                "Pile de pont : étude élastique FHWA et approche "
                "simplifiée Mohr–Coulomb."
            ),
            texte
        ),
        Spacer(1, 6)
    ]

    def bloc_tableau(cle):

        titre, df = tabs[cle]

        story.append(
            KeepTogether([
                Paragraph(escape(titre), h3),
                table(df),
                Spacer(1, 6)
            ])
        )

    def bloc_figure(cle, fraction=0.85):

        story.append(
            KeepTogether([
                Paragraph(
                    escape(TITRES_FIGURES[cle]),
                    h3
                ),
                image(cle, fraction),
                Spacer(1, 6)
            ])
        )

    if r["avertissements"]:

        story.append(
            Paragraph("Avertissements", h1)
        )

        story += [
            Paragraph("• " + escape(a), alerte)
            for a in r["avertissements"]
        ]

    story.append(
        Paragraph("1. Données du projet", h1)
    )

    story.append(
        KeepTogether([
            table(donnees_projet(params)),
            Spacer(1, 6)
        ])
    )

    story.append(
        Paragraph("2. Caractéristiques pile / semelle", h1)
    )

    for cle in ("Caracteristiques", "Masses"):
        bloc_tableau(cle)

    story.append(
        Paragraph("3. Calcul élastique", h1)
    )

    story.append(
        Paragraph(
            "Rigidités FHWA, réponse élastique, période propre "
            "et effet du second ordre P-Delta.",
            texte
        )
    )

    for cle in (
        "Facteurs_FHWA",
        "Rigidites_FHWA",
        "Reponse_elastique",
        "Periode"
    ):
        bloc_tableau(cle)

    story.append(
        Paragraph(
            "T = 2π·√(m_eff/K_eff), avec m_eff en tonnes et K_eff en kN/m.",
            note
        )
    )

    bloc_figure("fig_elastique", 1.0)

    bloc_tableau("P_Delta")

    story.append(
        Paragraph(
            "Un dénominateur 1 − N·a nul ou négatif indique "
            "une instabilité.",
            note
        )
    )

    for cle in (
        "fig_rotations",
        "fig_mb",
        "fig_ms",
        "fig_m2"
    ):
        bloc_figure(cle, 0.75)

    story.append(
        Paragraph("4. Vérification de la rupture", h1)
    )

    story.append(
        Paragraph(
            "Vérifications à la rupture selon le critère de "
            "Mohr–Coulomb τf = c' + σ'·tan φ'.",
            texte
        )
    )

    bloc_tableau("B1_Excentricite")

    story.append(
        Paragraph(
            escape(r["v"]["statut_b1"]),
            texte
        )
    )

    story.append(Spacer(1, 4))

    bloc_tableau("B2_Portance")

    bloc_figure("fig_fs", 0.75)

    bloc_tableau("Cercles_Mohr")

    bloc_figure("fig_mohr", 1.0)

    story.append(
        Paragraph("Références et limites", h1)
    )

    story.append(
        Paragraph(
            escape(
                "FHWA-NHI-11-032 (2011), chapitre 9, figures 9-5 et 9-6 : "
                "rigidités de fondation et facteurs d'encastrement. "
                "Gazetas, G. (1991), Formulas and Charts for Impedances "
                "of Surface and Embedded Foundations."
            ),
            texte
        )
    )

    story.append(Spacer(1, 4))

    story.append(
        Paragraph(
            escape(
                "Ce rapport restitue les formulations programmées "
                "dans le notebook source. Les vérifications de rupture "
                "sont simplifiées et doivent être confrontées aux "
                "données géotechniques et aux normes applicables."
            ),
            note
        )
    )

    def pied(canvas, doc_):

        canvas.saveState()

        canvas.setFont(normale, 7.5)
        canvas.setFillColor(colors.grey)

        canvas.drawString(
            15 * mm,
            8 * mm,
            "PileFlex — rapport de calcul préliminaire"
        )

        canvas.drawRightString(
            A4[0] - 15 * mm,
            8 * mm,
            f"Page {doc_.page}"
        )

        canvas.restoreState()

    doc.build(
        story,
        onFirstPage=pied,
        onLaterPages=pied
    )

    return buf.getvalue()


# =============================================================================
# EXPORT EXCEL
# =============================================================================

def classeur_excel(params, tabs):

    buf = BytesIO()

    with pd.ExcelWriter(
        buf,
        engine="openpyxl"
    ) as xw:

        donnees_projet(params).to_excel(
            xw,
            sheet_name="Donnees",
            index=False
        )

        for cle, (_, df) in tabs.items():

            # Copie du tableau pour ne pas modifier les données de calcul
            df_export = df.copy()

            # Conversion des rotations en coefficients × 10⁻⁷
            for col in df_export.columns:

                nom = str(col).strip().lower()

                est_rotation = (
                    "θ" in nom
                    or "theta" in nom
                    or "rotation" in nom
                )

                if est_rotation:

                    df_export[col] = (
                        pd.to_numeric(
                            df_export[col],
                            errors="coerce"
                        ) / 1e-7
                    )

                    df_export = df_export.rename(
                        columns={
                            col: f"{col} (coefficient × 10⁻⁷)"
                        }
                    )

            df_export.to_excel(
                xw,
                sheet_name=cle[:31],
                index=False
            )

        for ws in xw.book.worksheets:

            for colonne in ws.columns:

                largeur = max(
                    len(str(c.value))
                    if c.value is not None else 0
                    for c in colonne
                )

                ws.column_dimensions[
                    colonne[0].column_letter
                ].width = min(
                    max(largeur + 2, 10),
                    50
                )

    return buf.getvalue()


# =============================================================================
# CACHE
# =============================================================================

@st.cache_data(show_spinner=False)
def resultats(params):

    r = calculer(params)

    return r, tableaux(r)


@st.cache_data(show_spinner="Tracé des figures…")
def images(params):

    r, _ = resultats(params)

    return figures(r)


@st.cache_data(show_spinner="Préparation du rapport PDF…")
def pdf_bytes(params):

    r, tabs = resultats(params)

    return rapport_pdf(
        params,
        r,
        tabs,
        images(params)
    )


@st.cache_data(show_spinner=False)
def excel_bytes(params):

    _, tabs = resultats(params)

    return classeur_excel(
        params,
        tabs
    )


# =============================================================================
# INTERFACE STREAMLIT
# =============================================================================

def afficher(df):
    """
    Affiche les rotations sous la forme coefficient × 10⁻⁷.
    Les valeurs numériques du calcul ne sont pas modifiées.
    """

    df = df.copy()

    for col in df.columns:

        nom = str(col).strip().lower()

        est_rotation = (
            "θ" in nom
            or "theta" in nom
            or "rotation" in nom
        )

        if est_rotation:

            df[col] = df[col].map(fmt_rotation)

        elif df[col].dtype == object:

            df[col] = df[col].map(fmt_num)

    st.dataframe(
        df,
        hide_index=True,
        width="stretch"
    )


def afficher_tableau(tabs, cle):

    titre, df = tabs[cle]

    st.markdown(f"**{titre}**")

    afficher(df)


def noms_sols(vitesses):

    return {
        f"Sol {i} (Vs = {Vs:g} m/s)": float(Vs)
        for i, Vs in enumerate(vitesses, start=1)
    }


# =============================================================================
# CONFIGURATION
# =============================================================================

st.set_page_config(
    page_title="PileFlex",
    page_icon="🏗️",
    layout="wide"
)

st.markdown("""
<style>

.block-container {
    padding-top: 1.4rem;
    max-width: 1450px;
}

[data-testid="stSidebar"] {
    background: #10283d;
}

[data-testid="stSidebar"] h1,
[data-testid="stSidebar"] h2,
[data-testid="stSidebar"] h3,
[data-testid="stSidebar"] [data-testid="stWidgetLabel"] p,
[data-testid="stSidebar"] [data-testid="stCheckbox"] p,
[data-testid="stSidebar"] [data-testid="stCaptionContainer"] {
    color: #f3f7fa;
}

h1, h2, h3 {
    color: #12304a;
}

div[data-testid="stMetric"] {
    background: #f1f6f8;
    padding: 14px;
    border-radius: 12px;
    border: 1px solid #dbe6ec;
}

</style>
""", unsafe_allow_html=True)


# =============================================================================
# TITRE
# =============================================================================

st.title("🏗️ PileFlex")

st.caption(
    "Étude préliminaire d'une pile de pont et de sa fondation "
    "— calcul élastique FHWA et vérifications de rupture"
)


# =============================================================================
# PARAMÈTRES LATÉRAUX
# =============================================================================

with st.sidebar:

    st.header("Données du projet")

    st.subheader("Géométrie")

    B = st.number_input(
        "Largeur semelle B (m)",
        0.1, 100.0, 4.0, 0.1
    )

    L = st.number_input(
        "Longueur semelle L (m)",
        0.1, 100.0, 4.0, 0.1
    )

    d = st.number_input(
        "Épaisseur semelle d (m)",
        0.1, 50.0, 1.3, 0.1
    )

    D = st.number_input(
        "Profondeur base D (m)",
        0.1, 100.0, 2.0, 0.1,
        help="Profondeur de la base de la semelle sous le terrain naturel."
    )

    Dp = st.number_input(
        "Diamètre pile Dp (m)",
        0.1, 20.0, 1.5, 0.1
    )

    Hp = st.number_input(
        "Hauteur pile Hp (m)",
        0.1, 100.0, 8.0, 0.1,
        help="Hauteur de la pile au-dessus de la semelle."
    )

    st.subheader("Matériaux et charges")

    Ec = st.number_input(
        "Module béton Ec (kN/m²)",
        1000.0, 1e9, 30_000_000.0, 100_000.0,
        format="%.0f"
    )

    gamma_c = st.number_input(
        "Poids volumique béton (kN/m³)",
        1.0, 50.0, 25.0, 0.5
    )

    FH = st.number_input(
        "Charge horizontale FH (kN)",
        0.0, 1e7, 50.0, 5.0
    )

    FV = st.number_input(
        "Charge verticale FV (kN)",
        0.0, 1e7, 500.0, 10.0
    )

    e_FV = st.number_input(
        "Excentricité signée e_FV (m)",
        -20.0, 20.0, 0.0, 0.05,
        help="+e_FV : moment dans le même sens que FH·Hp ; "
             "−e_FV : sens opposé."
    )

    axe = st.selectbox(
        "Direction de FH",
        ["x", "y"]
    )

    st.subheader("Sol")

    nu = st.number_input(
        "Coefficient de Poisson ν",
        0.0, 0.49, 0.30, 0.01
    )

    c = st.number_input(
        "Cohésion effective c' (kPa)",
        0.0, 10000.0, 15.0, 1.0
    )

    phi = st.number_input(
        "Angle de frottement φ' (°)",
        0.0, 89.0, 25.0, 1.0
    )

    gamma_unsat = st.number_input(
        "Poids volumique non saturé (kN/m³)",
        1.0, 40.0, 18.0, 0.5
    )

    gamma_sat = st.number_input(
        "Poids volumique saturé (kN/m³)",
        1.0, 40.0, 20.0, 0.5
    )

    nappe_active = st.checkbox(
        "Prendre en compte une nappe",
        False
    )

    z_nappe = (
        st.number_input(
            "Profondeur nappe depuis terrain (m)",
            0.0, 100.0, 1.0, 0.1
        )
        if nappe_active else None
    )

    st.subheader("Sols étudiés — vitesses de cisaillement")

    st.caption(
        "Les modules Gmax et Es sont calculés automatiquement à partir de Vs."
    )

    vs1 = st.number_input(
        "Vitesse Vs du sol 1 (m/s)",
        1.0, 3000.0, 65.0, 1.0
    )

    vs2 = st.number_input(
        "Vitesse Vs du sol 2 (m/s)",
        1.0, 3000.0, 102.0, 1.0
    )

    vs3 = st.number_input(
        "Vitesse Vs du sol 3 (m/s)",
        1.0, 3000.0, 145.0, 1.0
    )

    vs4 = st.number_input(
        "Vitesse Vs du sol 4 (m/s)",
        1.0, 3000.0, 800.0, 1.0
    )

    N_pdelta = st.number_input(
        "Effort normal P-Delta (kN)",
        0.0, 1e7, 500.0, 10.0
    )

    lancer = st.button(
        "⚙️ Lancer les calculs",
        type="primary",
        width="stretch"
    )


# =============================================================================
# DONNÉES DE CALCUL
# =============================================================================

params = {
    "B": B,
    "L": L,
    "d": d,
    "D": D,
    "Dp": Dp,
    "Hp": Hp,
    "Ec": Ec,
    "gamma_c": gamma_c,
    "FH": FH,
    "FV": FV,
    "e_FV": e_FV,
    "axe": axe,
    "nu": nu,
    "c": c,
    "phi": phi,
    "gamma_unsat": gamma_unsat,
    "gamma_sat": gamma_sat,
    "z_nappe": z_nappe,
    "sols": noms_sols([
        vs1,
        vs2,
        vs3,
        vs4
    ]),
    "N_pdelta": N_pdelta
}


# =============================================================================
# EXÉCUTION DES CALCULS
# =============================================================================

if lancer or "params_calc" not in st.session_state:

    try:

        resultats(params)

        st.session_state.params_calc = params

    except Exception as exc:

        st.error(
            f"Calcul impossible avec ces données : {exc}"
        )

        if "params_calc" not in st.session_state:
            st.stop()


p_calc = st.session_state.params_calc

r, tabs = resultats(p_calc)

imgs = images(p_calc)

v = r["v"]


if params != p_calc:

    st.warning(
        "Les données du panneau latéral ont changé depuis le dernier calcul. "
        "Cliquez sur « Lancer les calculs » pour les mettre à jour."
    )


for message in r["avertissements"]:

    st.warning(message)


# =============================================================================
# ONGLETS
# =============================================================================

onglets = st.tabs([
    "Vue générale",
    "Calcul élastique",
    "Vérification de la rupture",
    "Rapport et exports"
])


# =============================================================================
# ONGLET 1 — VUE GÉNÉRALE
# =============================================================================

with onglets[0]:

    c1, c2, c3, c4 = st.columns(4)

    c1.metric(
        "Effort vertical total N",
        f"{fmt_num(v['N'])} kN"
    )

    c2.metric(
        "Moment à la base de la pile",
        f"{fmt_num(v['Mb'])} kN·m"
    )

    c3.metric(
        "Moment à la base de la semelle",
        f"{fmt_num(v['M'])} kN·m"
    )

    c4.metric(
        "Flèche propre de la pile",
        f"{fmt_num(v['delta_p'] * 1000)} mm"
    )

    g1, g2 = st.columns([3, 2])

    with g1:

        afficher_tableau(
            tabs,
            "Caracteristiques"
        )

    with g2:

        afficher_tableau(
            tabs,
            "Masses"
        )

    with st.expander("Données utilisées pour ce calcul"):

        afficher(
            donnees_projet(p_calc)
        )


# =============================================================================
# ONGLET 2 — CALCUL ÉLASTIQUE
# =============================================================================

with onglets[1]:

    st.caption(
        "Partie A du notebook : pile Euler–Bernoulli, ressorts FHWA "
        "à rigidités constantes, réponse globale, période propre "
        "et effet du second ordre."
    )

    st.subheader(
        "1. Rigidités FHWA — figures 9-5 et 9-6"
    )

    f1, f2 = st.columns([1, 3])

    with f1:

        afficher_tableau(
            tabs,
            "Facteurs_FHWA"
        )

    with f2:

        afficher_tableau(
            tabs,
            "Rigidites_FHWA"
        )

    st.subheader(
        "2. Réponse élastique — déplacements, rotations, tassements et période"
    )

    afficher_tableau(
        tabs,
        "Reponse_elastique"
    )

    afficher_tableau(
        tabs,
        "Periode"
    )

    st.caption(
        "T = 2π·√(m_eff/K_eff), avec m_eff en tonnes et K_eff en kN/m. "
        "Le cas encastré parfait n'a ni translation ni rotation de la semelle."
    )

    st.image(
        imgs["fig_elastique"],
        width="stretch"
    )

    st.subheader(
        "3. Effet du second ordre — P-Delta"
    )

    afficher_tableau(
        tabs,
        "P_Delta"
    )

    st.caption(
        "Δu = déplacement en tête par rapport à la translation de la semelle ; "
        f"N P-Delta = {fmt_num(v['N_pdelta'])} kN."
    )

    st.warning(
        "Un dénominateur 1 − N·a nul ou négatif indique "
        "une instabilité dans cette formulation simplifiée."
    )

    p1, p2 = st.columns(2)

    p1.image(
        imgs["fig_rotations"],
        width="stretch"
    )

    p2.image(
        imgs["fig_m2"],
        width="stretch"
    )

    p3, p4 = st.columns(2)

    p3.image(
        imgs["fig_mb"],
        width="stretch"
    )

    p4.image(
        imgs["fig_ms"],
        width="stretch"
    )


# =============================================================================
# ONGLET 3 — VÉRIFICATION DE LA RUPTURE
# =============================================================================

with onglets[2]:

    st.caption(
        "Partie B du notebook : vérifications à la rupture "
        "selon le critère de Mohr–Coulomb τf = c' + σ'·tan φ'."
    )

    st.subheader(
        "B1 — Excentricité et contraintes"
    )

    afficher_tableau(
        tabs,
        "B1_Excentricite"
    )

    (
        st.success
        if v["tiers_central"]
        else st.warning
    )(v["statut_b1"])

    st.subheader(
        "B2 — Portance, glissement et renversement"
    )

    afficher_tableau(
        tabs,
        "B2_Portance"
    )

    st.caption(
        "Facteurs de sécurité indicatifs, à confronter "
        "à la méthode de calcul réglementaire retenue."
    )

    b1, b2 = st.columns([3, 2])

    b1.image(
        imgs["fig_fs"],
        width="stretch"
    )

    st.subheader(
        "Cercles de Mohr"
    )

    afficher_tableau(
        tabs,
        "Cercles_Mohr"
    )

    st.image(
        imgs["fig_mohr"],
        width="stretch"
    )


# =============================================================================
# ONGLET 4 — RAPPORT ET EXPORTS
# =============================================================================

with onglets[3]:

    st.subheader(
        "Exporter les résultats"
    )

    st.write(
        "Le rapport PDF contient les données, tous les tableaux et toutes "
        "les figures, les avertissements et les limites d'utilisation. "
        "Le classeur Excel contient une feuille par tableau."
    )

    try:

        st.download_button(
            "📄 Télécharger le rapport PDF",
            data=pdf_bytes(p_calc),
            file_name="Rapport_PileFlex.pdf",
            mime="application/pdf",
            type="primary"
        )

    except Exception as exc:

        st.error(
            f"Export PDF indisponible : {exc}"
        )

    try:

        st.download_button(
            "📊 Télécharger les résultats (Excel)",
            data=excel_bytes(p_calc),
            file_name="Resultats_PileFlex.xlsx",
            mime=(
                "application/vnd.openxmlformats-officedocument."
                "spreadsheetml.sheet"
            )
        )

    except Exception as exc:

        st.error(
            f"Export Excel indisponible : {exc}"
        )


# =============================================================================
# PIED DE PAGE
# =============================================================================

st.divider()

st.caption(
    "PileFlex — Outil d'aide à l'étude préliminaire. "
    "Les résultats ne remplacent ni une étude géotechnique complète "
    "ni une validation par un ingénieur qualifié."
)