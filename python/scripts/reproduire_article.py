"""Reproduction of the results of the article (Python version of
inst/scripts/reproduire_article.R).

    Ballah Houssein, Galharret and Hanafi (2026),
    "VOSA : analyse des saliences a variance optimisee dans le modele INDSCAL".

Data (not distributed with the package; put the files in DOSSIER_DONNEES):
  - Datafusionnetdata.mat : metabolomic data fusion, colorectal cancer / adenoma
      (Bro et al., 2013, Metabolomics 9, 3-8); requires scipy.
  - CRC_metadonnees.csv   : status and pairs of the 94 patients (rows i and i + 47
      are the adenoma and the cancer of the same pair).
  - potato_multibloc_full.csv : Potato data (Thygesen et al., 2001), as in the
      R package multiblock (all blocks, one column per variable).
  - breast_TCGA.csv : breast.TCGA training data of the R package mixOmics
      (columns 1-200 mRNA, 201-384 miRNA, 385-526 proteins).
  - NIRsoil.mat : NIR soil data (Rinnan and Rinnan, 2007, Soil Biology & Biochemistry
      39, 1664-1673; "NIR soil" data set, University of Copenhagen), 108 x 1050,
      400 to 2498 nm by 2 nm.
The wine data (Williams and Langron, 1984; reproduced in Appendix 6 of Hanafi and
Qannari, 2008, Journal de la SFdS 149(2), 75-97) are given in this script.

Usage:  python reproduire_article.py [dossier_donnees] [dossier_resultats] [fr|en]

The random starts differ from those of R: the solutions of INDORT and VOSA are
the same up to the sign and to local optima; CPCA, STATIS and the canonical
factorization are identical.
"""

import os
import pickle
import platform
import sys

import numpy as np
import pandas as pd

import vosa as vs

DOSSIER_DONNEES = sys.argv[1] if len(sys.argv) > 1 else "donnees"
DOSSIER_RESULTATS = sys.argv[2] if len(sys.argv) > 2 else "resultats_python"
vs.vosa_langue(sys.argv[3] if len(sys.argv) > 3 else "fr")
GRAINE = 2026
os.makedirs(DOSSIER_RESULTATS, exist_ok=True)


def fichier(nom):
    return os.path.join(DOSSIER_DONNEES, nom)


def sortie(nom):
    return os.path.join(DOSSIER_RESULTATS, nom)


def ecrire_csv(tab, nom):
    vs.traduire(tab).to_csv(sortie(nom), index=False)


# ------------------------------------------------------------------ data ----
jeux = {}

# CRC (metabolomic data fusion): biomarkers and fluorescence scaled, NMR centred only
from scipy.io import loadmat  # noqa: E402

mat = loadmat(fichier("Datafusionnetdata.mat"), squeeze_me=True, struct_as_record=False)
Xcrc = np.asarray(mat["Data"].data, float)          # 94 x 476
jeux["CRC"] = {"Biomarqueurs": vs.bloc_W(Xcrc[:, 0:2]),
               "Fluorescence": vs.bloc_W(Xcrc[:, 2:21]),
               "RMN CPMG": vs.bloc_W(Xcrc[:, 21:222], sc=False),
               "RMN NOESY": vs.bloc_W(Xcrc[:, 222:476], sc=False)}
meta_crc = pd.read_csv(fichier("CRC_metadonnees.csv"))

# Potato: blocks centred only
pot = pd.read_csv(fichier("potato_multibloc_full.csv"), index_col=0)
blocs_pot = ["Chemical", "Compression", "NIRraw", "NIRcooked", "CPMGraw",
             "CPMGcooked", "FIDraw", "FIDcooked", "Sensory"]
jeux["Potato"] = {b: vs.bloc_W(pot.loc[:, [c for c in pot.columns if c.startswith(b + ".")]], sc=False)
                  for b in blocs_pot}

# breast.TCGA: variables scaled
tcga = pd.read_csv(fichier("breast_TCGA.csv")).values
jeux["breast.TCGA"] = {"ARNm": vs.bloc_W(tcga[:, 0:200]),
                       "miARN": vs.bloc_W(tcga[:, 200:384]),
                       "proteines": vs.bloc_W(tcga[:, 384:526])}

# Wines: 8 port wines, 4 judges in free-choice profiling (4, 3, 4 and 3 descriptors,
# scale 0 to 10); blocks centred only
vins = [[[7, 0, 5, 8], [5, 6, 6, 3], [7, 2, 5, 5], [5, 7, 7, 4], [5, 7, 6, 4], [6, 8, 6, 1], [5, 4, 10, 3], [6, 6, 6, 5]],
        [[4, 0, 5], [3, 6, 5], [3, 3, 7], [1, 6, 3], [2, 5, 5], [1, 5, 4], [0, 4, 2], [2, 6, 4]],
        [[7, 4, 2, 6], [2, 0, 6, 6], [6, 3, 4, 7], [2, 0, 6, 4], [5, 1, 5, 6], [3, 0, 5, 5], [2, 0, 4, 3], [4, 0, 4, 5]],
        [[9, 7, 9], [8, 6, 7], [10, 6, 7], [7, 7, 8], [8, 7, 8], [8, 8, 10], [6, 5, 10], [8, 9, 10]]]
jeux["Vins"] = {f"Juge {i + 1}": vs.bloc_W(np.array(x, float), sc=False) for i, x in enumerate(vins)}

# NIR soil: SNV, then three spectral blocks, centred only
Xnir = np.asarray(loadmat(fichier("NIRsoil.mat"), squeeze_me=True, struct_as_record=False)["soil"].data, float)
assert Xnir.shape[1] == 1050
lo = np.arange(400, 2499, 2)
Xnir = (Xnir - Xnir.mean(1, keepdims=True)) / Xnir.std(1, ddof=1, keepdims=True)
jeux["NIR soil"] = {"Visible": vs.bloc_W(Xnir[:, lo <= 798], sc=False),
                    "NIR court": vs.bloc_W(Xnir[:, (lo >= 800) & (lo <= 1098)], sc=False),
                    "NIR": vs.bloc_W(Xnir[:, lo >= 1100], sc=False)}


# ------------------------------------------------------------------ fits ----
def methodes(S, R):
    rng = np.random.default_rng(GRAINE)
    return {"CPCA": vs.cpca(S, R=R),
            "INDORT": vs.indort(S, R=R, nstart=20, seed=rng),
            "VOSA": vs.vosa(S, R=R, nstart=20, seed=rng),
            "STATIS": vs.statis(S, R=R, normalisation="trace")}


fits = {j: {"R1": methodes(S, 1), "R2": methodes(S, 2), "R3": methodes(S, 3)} for j, S in jeux.items()}


# ------------------------------------------------------ tables of saliences ----
def tab_saliences(r):
    lignes = []
    for j, S in jeux.items():
        f = fits[j][f"R{r}"]
        tab = pd.DataFrame({"jeu": j, "bloc": list(S.keys()), "PI": f["CPCA"].plafonds.values})
        for m, fit in f.items():
            for d in range(r):
                tab[m if r == 1 else f"{m}{d + 1}"] = fit.saliences.iloc[:, d].values
        lignes.append(tab)
    return pd.concat(lignes, ignore_index=True)


ecrire_csv(tab_saliences(1), "saliences_R1.csv")
ecrire_csv(tab_saliences(2), "saliences_R2.csv")

nc = pd.DataFrame([{"jeu": j, "R": r, "methode": m,
                    "niveau2": fit.resume.niveau2.mean(), "contraste": fit.resume.contraste.mean(),
                    "rho_indort": fits[j]["R1"]["INDORT"].resume.rho[0]}
                   for j in jeux for r in (1, 2) for m, fit in fits[j][f"R{r}"].items()])
ecrire_csv(nc, "niveau_contraste.csv")

# ---------------------------------------------------------- heterogeneity ----
het = []
for j, S in jeux.items():
    for r in (1, 2, 3):
        for m, fit in fits[j][f"R{r}"].items():
            h = vs.heterogeneite(S, fit)
            het.append({"jeu": j, "R": r, "methode": m, "H": h.H, "H_relative": h.H_relative,
                        "indice_RV": h.indice_RV, "part_restituee": h.part_restituee.sum()})
ecrire_csv(pd.DataFrame(het), "heterogeneite.csv")

# ratios of the text (R = 1): rho, level and contrast of INDORT, gain of VOSA and its bound
indic = []
for j, S in jeux.items():
    f = fits[j]["R1"]
    a2 = {m: fit.resume.niveau2.mean() for m, fit in f.items()}
    v = {m: fit.resume.contraste.mean() for m, fit in f.items()}
    rho = a2["INDORT"] / v["INDORT"]
    da = 1 - a2["VOSA"] / a2["INDORT"]
    indic.append({"jeu": j, "rho": rho, "niveau_INDORT_sur_CPCA": np.sqrt(a2["INDORT"] / a2["CPCA"]),
                  "niveau_INDORT_sur_plafonds": np.sqrt(a2["INDORT"]) / f["CPCA"].plafonds.mean(),
                  "contraste_INDORT_sur_VOSA": v["INDORT"] / v["VOSA"],
                  "contraste_INDORT_sur_H": float(vs.heterogeneite(S, f["INDORT"]).part_restituee.sum()),
                  "part_niveau_INDORT": a2["INDORT"] / (a2["INDORT"] + v["INDORT"]),
                  "gain_contraste": v["VOSA"] / v["INDORT"] - 1, "perte_niveau": da, "borne": rho * da})
ecrire_csv(pd.DataFrame(indic), "indicateurs.csv")

# VOSA versus the first principal component of each block
from vosa._outils import _preparer_S, _saliences, _eigh_decroissant, _depart_aleatoire  # noqa: E402
from vosa.methodes import _blocs_B, _spa_un_depart  # noqa: E402

cp1 = []
for j, S in jeux.items():
    Sp = _preparer_S(S, True)
    d = vs.diagnostic_blocs(fits[j]["R1"]["VOSA"], S)
    b = d.iloc[int(d.cos2_cp1.idxmax())]
    Vcp = []
    for Sk in Sp:
        A = _saliences(Sp, _eigh_decroissant(Sk)[1][:, :1])
        Vcp.append(float(((A - A.mean()) ** 2).mean()))
    cp1.append({"jeu": j, "bloc_proche": b.bloc, "cos2": b.cos2_cp1, "fraction_plafond": b.fraction_plafond,
                "blocs_au_dessus": int(d.au_dessus_niveau.sum()),
                "gain_sur_meilleure_cp1": fits[j]["R1"]["VOSA"].resume.contraste.mean() / max(Vcp) - 1})
ecrire_csv(pd.DataFrame(cp1), "vosa_cp1.csv")

# performance of SPA: alpha = 1/2 and 1, R = 1 to 3, 50 random starts, tolerance 1e-6
perf = []
for j, S in jeux.items():
    Sp = _preparer_S(S, True)
    n = Sp[0].shape[0]
    for alpha in (0.5, 1.0):
        B = _blocs_B(Sp, alpha)
        for R in (1, 2, 3):
            rng = np.random.default_rng(GRAINE)
            res = [_spa_un_depart(B, _depart_aleatoire(rng, n, R), 1000, 1e-6) for _ in range(50)]
            F = np.array([r["F"] for r in res])
            conv = np.array([r["converge"] for r in res])
            it = np.array([r["iterations"] for r in res])
            perf.append({"jeu": j, "alpha": alpha, "R": R, "converges_pct": 100 * conv.mean(),
                         "iterations_mediane": float(np.median(it[conv])) if conv.any() else np.nan,
                         "meilleur_optimum_pct": 100 * np.mean(np.abs(F - F.max()) <= 1e-6 * abs(F.max()))})
ecrire_csv(pd.DataFrame(perf), "performance_spa.csv")

diag_vosa = pd.concat([vs.diagnostic_blocs(fits[j]["R1"]["VOSA"], S).assign(jeu=j)
                       for j, S in jeux.items()], ignore_index=True)
ecrire_csv(diag_vosa, "diagnostic_blocs_VOSA.csv")

# --------------------------------------------- path and relative bounds ----
bornes = []
for j, S in jeux.items():
    ch = vs.chemin_spa(S, alphas=np.round(np.arange(0.5, 1.00001, 0.01), 10), nstart=10, seed=GRAINE)
    bornes.append(vs.borne_relative(ch).assign(jeu=j))
bornes = pd.concat(bornes, ignore_index=True)
ecrire_csv(bornes, "borne_relative.csv")

# --------------------------------------- CRC: paired t tests (47 pairs) ----
N_P = 47
assert (meta_crc["paire"].values[:N_P] == meta_crc["paire"].values[N_P:2 * N_P]).all()


def test_crc(f, libelle):
    from scipy import stats
    out = []
    for m, fit in f.items():
        s = np.sqrt(N_P) * fit.U[:, 0]
        tt = stats.ttest_rel(s[N_P:2 * N_P], s[:N_P])
        out.append({"blocs": libelle, "methode": m, "t": tt.statistic, "ddl": N_P - 1, "p": tt.pvalue})
    return out


crc4 = test_crc(fits["CRC"]["R1"], "4 blocs")
rng = np.random.default_rng(GRAINE)
S3 = {k: v for k, v in jeux["CRC"].items() if k != "Biomarqueurs"}
f3 = {"CPCA": vs.cpca(S3), "INDORT": vs.indort(S3, nstart=20, seed=rng),
      "VOSA": vs.vosa(S3, nstart=20, seed=rng), "STATIS": vs.statis(S3, normalisation="trace")}
crc3 = test_crc(f3, "sans biomarqueurs")
ecrire_csv(pd.DataFrame(crc4 + crc3), "crc_test_apparie.csv")

# ------------------------------------------ canonical factorization ----
fc = {j: {r: {m: vs.factorisation_canonique(fit) for m, fit in fr.items()}
          for r, fr in fj.items()} for j, fj in fits.items()}
with open(sortie("factorisation_canonique.pkl"), "wb") as fh:
    pickle.dump(fc, fh)
for j in fc:
    for r in (1, 2, 3):
        D = pd.concat({m: f.D for m, f in fc[j][f"R{r}"].items()}, axis=1)
        D.columns = [f"{m}_{d}" for m, d in D.columns]
        ecrire_csv(D.reset_index(names="bloc"), f"factorisation_D_{j}_R{r}.csv")
    V = fc[j]["R1"]["VOSA"].V
    ecrire_csv(pd.concat([pd.DataFrame({"bloc": b, "variable": np.arange(1, len(v) + 1),
                                        "chargement": v[:, 0]}) for b, v in V.items()]),
               f"chargements_VOSA_{j}.csv")

# --------------------------------------------------------------- figures ----
import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

fig, ax = plt.subplots(2, 5, figsize=(21, 8))
for i, r in enumerate((1, 2)):
    for k, j in enumerate(jeux):
        vs.plot_niveau_contraste(fits[j][f"R{r}"], ax=ax[i, k],
                                 main=f"{j}, R = {r} (rho = {fits[j]['R1']['INDORT'].resume.rho[0]:.2f})")
fig.tight_layout()
fig.savefig(sortie("niveau_contraste.pdf"))

fig, ax = plt.subplots(1, 5, figsize=(21, 4))
for k, j in enumerate(jeux):
    vs.plot_borne_relative(bornes[bornes.jeu == j], ax=ax[k], main=j)
fig.tight_layout()
fig.savefig(sortie("borne_relative.pdf"))

fig, ax = plt.subplots(1, 5, figsize=(21, 4.5))
for k, j in enumerate(jeux):
    fits[j]["R1"]["VOSA"].plot(ax=ax[k], main=j)
fig.tight_layout()
fig.savefig(sortie("saliences_VOSA.pdf"))

fig, ax = plt.subplots(5, 3, figsize=(13, 21))
for k, j in enumerate(jeux):
    f = fc[j]["R2"]["VOSA"]
    vs.plot_D(f, ax=ax[k, 0], main=f"{j} - D_k (saliences)")
    vs.plot_U(f, groupes=meta_crc["statut"].values if j == "CRC" else None, ax=ax[k, 1], main=f"{j} - U")
    vs.plot_V(f, bloc=int(np.argmax(f.D.iloc[:, 0].values)), dims=1, ax=ax[k, 2])
fig.tight_layout()
fig.savefig(sortie("factorisation_VOSA.pdf"))
plt.close("all")

with open(sortie("versions.txt"), "w") as fh:
    fh.write(f"Python {platform.python_version()}, vosa {vs.__version__}, numpy {np.__version__}, "
             f"pandas {pd.__version__}, matplotlib {matplotlib.__version__}\n")
print("Results written in", os.path.abspath(DOSSIER_RESULTATS))
