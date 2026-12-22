## =============================================================================
## Reproduction of the results of the article
##   Ballah Houssein, Galharret and Hanafi (2026),
##   "VOSA : analyse des saliences a variance optimisee dans le modele INDSCAL".
##
## Package vosa 1.1.0. Script location after installation:
##   system.file("scripts", "reproduire_article.R", package = "vosa")
##
## Data (not distributed with the package; put the files in 'dossier_donnees'):
##   - Datafusionnetdata.mat : metabolomic data fusion, colorectal cancer / adenoma
##       (Bro et al., 2013, Metabolomics 9, 3-8; "Metabolomic data fusion" data set,
##       University of Copenhagen); requires the package R.matlab.
##   - CRC_metadonnees.csv   : status and pairs of the 94 patients (rows i and i + 47
##       are the adenoma and the cancer of the same pair).
##   - potato_multibloc_full.csv : Potato data (Thygesen et al., 2001), as in the
##       R package multiblock (all blocks, one column per variable).
##   - breast_TCGA.csv : breast.TCGA training data of the R package mixOmics
##       (columns 1-200 mRNA, 201-384 miRNA, 385-526 proteins).
##   - NIRsoil.mat : NIR soil data (Rinnan and Rinnan, 2007, Soil Biology & Biochemistry
##       39, 1664-1673; "NIR soil" data set, University of Copenhagen), 108 x 1050,
##       400 to 2498 nm by 2 nm; requires the package R.matlab.
## The wine data (Williams and Langron, 1984; reproduced in Appendix 6 of Hanafi and
## Qannari, 2008, Journal de la SFdS 149(2), 75-97) are given in this script.
##
## The random starts of R differ from those of Python: the tables of saliences, ratios,
## heterogeneity and bounds are identical, but the performance of SPA (number of iterations,
## share of the starts reaching the best optimum) depends on the starts; the values of the
## article are those of python/scripts/reproduire_article.py.
##
## Language: set 'langue' below to "fr" or "en"; printed results, plot labels and
## CSV column names follow it (see ?vosa_langue). Objects keep French element names.
##
## Outputs (in 'dossier_resultats'):
##   - saliences_R1.csv, saliences_R2.csv   : tables of saliences (ceilings PI included)
##   - niveau_contraste.csv                 : squared level and contrast of each method
##   - heterogeneite.csv                    : H and share of H reproduced by each method (R = 1 to 3)
##   - indicateurs.csv                      : rho, level and contrast ratios, relative gain
##                                            of contrast and its bound (R = 1)
##   - vosa_cp1.csv                         : VOSA versus the best first principal component
##                                            of a block (closest block, gain in contrast)
##   - performance_spa.csv                  : performance of SPA (alpha = 1/2 and 1, R = 1 to 3,
##                                            50 random starts)
##   - diagnostic_blocs_VOSA.csv            : VOSA component versus block principal components
##   - borne_relative.csv                   : relative contrast gain and bounds (corollary 2)
##   - crc_test_apparie.csv                 : paired t tests cancer / adenoma (CRC)
##   - factorisation_canonique.rds          : canonical factorizations X_k = U D_k V_k' + E_k
##                                            of every fit (all data sets, methods, R = 1, 2)
##   - factorisation_D_<data>_R<r>.csv      : diagonal terms d_kr of the D_k for each method
##   - chargements_VOSA_<data>.csv          : loadings V_k of the first VOSA dimension
##   - figures *.pdf (including factorisation_VOSA.pdf: D_k, U and V_k), and sessionInfo.txt
## =============================================================================

library(vosa)

dossier_donnees   <- "donnees"          # <- adapt
dossier_resultats <- "resultats"        # <- adapt
refaire_simulation <- FALSE             # TRUE: also rerun the simulation study (long)
graine <- 2026
langue <- "fr"                          # "fr" or "en": language of printed results,
                                        #   plot labels and CSV column names
vosa_langue(langue)
dir.create(dossier_resultats, showWarnings = FALSE, recursive = TRUE)
fichier <- function(...) file.path(dossier_donnees, ...)
sortie  <- function(...) file.path(dossier_resultats, ...)
ecrire_csv <- function(x, file, ...) utils::write.csv(traduire(x), file, ...)

## ---------------------------------------------------------------- data ----
jeux <- list()

## CRC (metabolomic data fusion): biomarkers and fluorescence scaled, NMR centred only
if (!requireNamespace("R.matlab", quietly = TRUE)) stop("Install the package R.matlab.")
mat <- R.matlab::readMat(fichier("Datafusionnetdata.mat"))
Xcrc <- mat$Data$data                    # 94 x 476 (as in the analysis script of the article)
jeux$CRC <- list(
  Biomarqueurs = bloc_W(Xcrc[, 1:2]),
  Fluorescence = bloc_W(Xcrc[, 3:21]),
  `RMN CPMG`   = bloc_W(Xcrc[, 22:222], sc = FALSE),
  `RMN NOESY`  = bloc_W(Xcrc[, 223:476], sc = FALSE))
meta_crc <- utils::read.csv(fichier("CRC_metadonnees.csv"))

## Potato: blocks centred only
pot <- utils::read.csv(fichier("potato_multibloc_full.csv"), row.names = 1)
blocs_pot <- c("Chemical", "Compression", "NIRraw", "NIRcooked", "CPMGraw",
               "CPMGcooked", "FIDraw", "FIDcooked", "Sensory")
jeux$Potato <- lapply(blocs_pot, function(b)
  bloc_W(pot[, startsWith(names(pot), paste0(b, ".")), drop = FALSE], sc = FALSE))
names(jeux$Potato) <- blocs_pot

## breast.TCGA: variables scaled
tcga <- utils::read.csv(fichier("breast_TCGA.csv"))
jeux$breast.TCGA <- list(ARNm      = bloc_W(tcga[, 1:200]),
                         miARN     = bloc_W(tcga[, 201:384]),
                         proteines = bloc_W(tcga[, 385:526]))

## Wines: 8 port wines, 4 judges in free-choice profiling (4, 3, 4 and 3 descriptors,
## scale 0 to 10); blocks centred only
vins <- list(
  `Juge 1` = matrix(c(7,0,5,8, 5,6,6,3, 7,2,5,5, 5,7,7,4, 5,7,6,4, 6,8,6,1, 5,4,10,3, 6,6,6,5), 8, byrow = TRUE),
  `Juge 2` = matrix(c(4,0,5, 3,6,5, 3,3,7, 1,6,3, 2,5,5, 1,5,4, 0,4,2, 2,6,4), 8, byrow = TRUE),
  `Juge 3` = matrix(c(7,4,2,6, 2,0,6,6, 6,3,4,7, 2,0,6,4, 5,1,5,6, 3,0,5,5, 2,0,4,3, 4,0,4,5), 8, byrow = TRUE),
  `Juge 4` = matrix(c(9,7,9, 8,6,7, 10,6,7, 7,7,8, 8,7,8, 8,8,10, 6,5,10, 8,9,10), 8, byrow = TRUE))
jeux$Vins <- lapply(vins, bloc_W, sc = FALSE)

## NIR soil: SNV, then three spectral blocks, centred only
Xnir <- R.matlab::readMat(fichier("NIRsoil.mat"))$soil$data
stopifnot(ncol(Xnir) == 1050)
lo <- seq(400, 2498, by = 2)
Xnir <- t(apply(Xnir, 1, function(x) (x - mean(x)) / stats::sd(x)))
jeux$`NIR soil` <- list(Visible     = bloc_W(Xnir[, lo <= 798], sc = FALSE),
                        `NIR court` = bloc_W(Xnir[, lo >= 800 & lo <= 1098], sc = FALSE),
                        NIR         = bloc_W(Xnir[, lo >= 1100], sc = FALSE))

## ------------------------------------------------------------- fits ----
methodes <- function(S, R) {
  set.seed(graine)
  list(CPCA   = cpca(S, R = R),
       INDORT = indort(S, R = R, nstart = 20),
       VOSA   = vosa(S, R = R, nstart = 20),
       STATIS = statis(S, R = R, normalisation = "trace"))
}
fits <- lapply(jeux, function(S) list(R1 = methodes(S, 1), R2 = methodes(S, 2), R3 = methodes(S, 3)))

## ------------------------------------------------- tables of saliences ----
tab_saliences <- function(r) {
  do.call(rbind, lapply(names(jeux), function(j) {
    f <- fits[[j]][[paste0("R", r)]]
    A <- do.call(cbind, lapply(names(f), function(m) {
      a <- f[[m]]$saliences
      colnames(a) <- if (r == 1) m else paste0(m, seq_len(r))
      a
    }))
    data.frame(jeu = j, bloc = names(jeux[[j]]), PI = f$CPCA$plafonds, A,
               row.names = NULL, check.names = FALSE)
  }))
}
ecrire_csv(tab_saliences(1), sortie("saliences_R1.csv"), row.names = FALSE)
ecrire_csv(tab_saliences(2), sortie("saliences_R2.csv"), row.names = FALSE)

nc <- do.call(rbind, lapply(names(jeux), function(j) do.call(rbind, lapply(1:2, function(r) {
  f <- fits[[j]][[paste0("R", r)]]
  do.call(rbind, lapply(names(f), function(m)
    data.frame(jeu = j, R = r, methode = m,
               niveau2 = mean(f[[m]]$resume$niveau2),
               contraste = mean(f[[m]]$resume$contraste),
               rho_indort = fits[[j]]$R1$INDORT$resume$rho)))
}))))
ecrire_csv(nc, sortie("niveau_contraste.csv"), row.names = FALSE)

## --------------------------------------------------------- heterogeneity ----
het <- do.call(rbind, lapply(names(jeux), function(j) do.call(rbind, lapply(1:3, function(r) {
  f <- fits[[j]][[paste0("R", r)]]
  do.call(rbind, lapply(names(f), function(m) {
    h <- heterogeneite(jeux[[j]], f[[m]])
    data.frame(jeu = j, R = r, methode = m, H = h$H, H_relative = h$H_relative,
               indice_RV = h$indice_RV, part_restituee = sum(h$part_restituee))
  }))
}))))
ecrire_csv(het, sortie("heterogeneite.csv"), row.names = FALSE)

## ratios of the text (R = 1): rho, level and contrast of INDORT, gain of VOSA and its bound
indic <- do.call(rbind, lapply(names(jeux), function(j) {
  f <- fits[[j]]$R1
  a2 <- vapply(f, function(x) mean(x$resume$niveau2), 0)
  v  <- vapply(f, function(x) mean(x$resume$contraste), 0)
  rho <- a2[["INDORT"]] / v[["INDORT"]]
  da <- 1 - a2[["VOSA"]] / a2[["INDORT"]]
  data.frame(jeu = j, rho = rho,
             niveau_INDORT_sur_CPCA = sqrt(a2[["INDORT"]] / a2[["CPCA"]]),
             niveau_INDORT_sur_plafonds = sqrt(a2[["INDORT"]]) / mean(f$CPCA$plafonds),
             contraste_INDORT_sur_VOSA = v[["INDORT"]] / v[["VOSA"]],
             contraste_INDORT_sur_H = sum(heterogeneite(jeux[[j]], f$INDORT)$part_restituee),
             part_niveau_INDORT = a2[["INDORT"]] / (a2[["INDORT"]] + v[["INDORT"]]),
             gain_contraste = v[["VOSA"]] / v[["INDORT"]] - 1, perte_niveau = da, borne = rho * da)
}))
ecrire_csv(indic, sortie("indicateurs.csv"), row.names = FALSE)

## VOSA versus the first principal component of each block
vosa_cp1 <- do.call(rbind, lapply(names(jeux), function(j) {
  S <- jeux[[j]]
  d <- diagnostic_blocs(fits[[j]]$R1$VOSA, S)
  b <- which.max(d$cos2_cp1)
  Vcp <- vapply(S, function(Sk) {
    v1 <- eigen(Sk / sum(diag(Sk)), symmetric = TRUE)$vectors[, 1, drop = FALSE]
    a <- vapply(S, function(Sl) drop(crossprod(v1, Sl %*% v1)) / sum(diag(Sl)), 0)
    mean((a - mean(a))^2)
  }, 0)
  data.frame(jeu = j, bloc_proche = d$bloc[b], cos2 = d$cos2_cp1[b], fraction_plafond = d$fraction_plafond[b],
             blocs_au_dessus = sum(d$au_dessus_niveau),
             gain_sur_meilleure_cp1 = mean(fits[[j]]$R1$VOSA$resume$contraste) / max(Vcp) - 1)
}))
ecrire_csv(vosa_cp1, sortie("vosa_cp1.csv"), row.names = FALSE)

## performance of SPA: alpha = 1/2 and 1, R = 1 to 3, 50 random starts, tolerance 1e-6
perf <- do.call(rbind, lapply(names(jeux), function(j) {
  S <- lapply(jeux[[j]], function(Sk) Sk / sum(diag(Sk)))
  n <- nrow(S[[1]])
  do.call(rbind, lapply(c(0.5, 1), function(alpha) {
    B <- vosa:::.blocs_B(S, alpha)
    do.call(rbind, lapply(1:3, function(R) {
      set.seed(graine)
      res <- lapply(1:50, function(i) vosa:::.spa_un_depart(B, qr.Q(qr(matrix(stats::rnorm(n * R), n, R))), 1000, 1e-6))
      Fv <- vapply(res, `[[`, 0, "F"); conv <- vapply(res, `[[`, TRUE, "converge")
      it <- vapply(res, `[[`, 0, "iterations")
      data.frame(jeu = j, alpha = alpha, R = R, converges_pct = 100 * mean(conv),
                 iterations_mediane = if (any(conv)) stats::median(it[conv]) else NA,
                 meilleur_optimum_pct = 100 * mean(abs(Fv - max(Fv)) <= 1e-6 * abs(max(Fv))))
    }))
  }))
}))
ecrire_csv(perf, sortie("performance_spa.csv"), row.names = FALSE)

diag_vosa <- do.call(rbind, lapply(names(jeux), function(j)
  cbind(jeu = j, diagnostic_blocs(fits[[j]]$R1$VOSA, jeux[[j]]))))
ecrire_csv(diag_vosa, sortie("diagnostic_blocs_VOSA.csv"), row.names = FALSE)

## ------------------------------------------- path and relative bounds ----
bornes <- do.call(rbind, lapply(names(jeux), function(j) {
  ch <- chemin_spa(jeux[[j]], alphas = seq(0.5, 1, by = 0.01), nstart = 10, seed = graine)
  cbind(jeu = j, borne_relative(ch))
}))
ecrire_csv(bornes, sortie("borne_relative.csv"), row.names = FALSE)

## ------------------------------------- CRC: paired t tests (47 pairs) ----
n_p <- 47
stopifnot(all(meta_crc$paire[1:n_p] == meta_crc$paire[n_p + 1:n_p]))
test_crc <- function(S, f, libelle) {
  do.call(rbind, lapply(names(f), function(m) {
    s <- sqrt(n_p) * f[[m]]$U[, 1]
    tt <- stats::t.test(s[n_p + 1:n_p], s[1:n_p], paired = TRUE)
    data.frame(blocs = libelle, methode = m, t = unname(tt$statistic),
               ddl = unname(tt$parameter), p = tt$p.value)
  }))
}
crc4 <- test_crc(jeux$CRC, fits$CRC$R1, "4 blocs")
set.seed(graine)
S3 <- jeux$CRC[-1]
f3 <- list(CPCA = cpca(S3), INDORT = indort(S3, nstart = 20),
           VOSA = vosa(S3, nstart = 20), STATIS = statis(S3, normalisation = "trace"))
crc3 <- test_crc(S3, f3, "sans biomarqueurs")
ecrire_csv(rbind(crc4, crc3), sortie("crc_test_apparie.csv"), row.names = FALSE)

## ----------------------------------------- canonical factorization ----
fc <- lapply(fits, function(fj) lapply(fj, function(fr) lapply(fr, factorisation_canonique)))
saveRDS(fc, sortie("factorisation_canonique.rds"))
for (j in names(fc)) for (r in 1:3) {
  fr <- fc[[j]][[paste0("R", r)]]
  D <- do.call(cbind, lapply(names(fr), function(m) {
    d <- fr[[m]]$D
    colnames(d) <- paste0(m, "_", colnames(d))
    d
  }))
  ecrire_csv(data.frame(bloc = rownames(D), D, check.names = FALSE),
                   sortie(sprintf("factorisation_D_%s_R%d.csv", j, r)), row.names = FALSE)
}
for (j in names(fc)) {
  V <- fc[[j]]$R1$VOSA$V
  ecrire_csv(do.call(rbind, lapply(names(V), function(b)
    data.frame(bloc = b, variable = seq_len(nrow(V[[b]])), chargement = V[[b]][, 1]))),
    sortie(sprintf("chargements_VOSA_%s.csv", j)), row.names = FALSE)
}

## -------------------------------------------------------------- figures ----
grDevices::pdf(sortie("niveau_contraste.pdf"), width = 16, height = 6.5)
graphics::par(mfrow = c(2, 5))
for (r in 1:2) for (j in names(jeux))
  plot_niveau_contraste(fits[[j]][[paste0("R", r)]],
                        main = sprintf("%s, R = %d (rho = %.2f)", j, r, fits[[j]]$R1$INDORT$resume$rho))
grDevices::dev.off()

grDevices::pdf(sortie("borne_relative.pdf"), width = 16, height = 3.5)
graphics::par(mfrow = c(1, 5))
for (j in names(jeux)) plot_borne_relative(bornes[bornes$jeu == j, ], main = j)
grDevices::dev.off()

grDevices::pdf(sortie("crc_indort_vosa.pdf"), width = 8, height = 4)
graphics::par(mfrow = c(1, 2))
statut <- factor(meta_crc$statut)
for (m in c("INDORT", "VOSA")) {
  s <- sqrt(n_p) * fits$CRC$R1[[m]]$U[, 1]
  graphics::boxplot(s ~ statut, main = m, ylab = "score x sqrt(n)")
  graphics::stripchart(s ~ statut, vertical = TRUE, method = "jitter", add = TRUE, pch = 16, cex = 0.6)
}
grDevices::dev.off()

grDevices::pdf(sortie("saliences_VOSA.pdf"), width = 16, height = 4)
graphics::par(mfrow = c(1, 5), mar = c(8, 4, 3, 1))
for (j in names(jeux)) plot(fits[[j]]$R1$VOSA, main = j)
grDevices::dev.off()


## figures of the canonical factorization (VOSA, R = 2): D_k, U and V_k
grDevices::pdf(sortie("factorisation_VOSA.pdf"), width = 10, height = 16)
graphics::par(mfrow = c(5, 3), mar = c(7, 4, 3, 1))
for (j in names(jeux)) {
  f <- fc[[j]]$R2$VOSA
  plot_D(f, main = paste(j, "- D_k (saliences)"))
  plot_U(f, groupes = if (j == "CRC") meta_crc$statut else NULL, main = paste(j, "- U"))
  b <- which.max(f$D[, 1])                       # block that carries the first VOSA dimension
  plot_V(f, bloc = b, dims = 1)
}
grDevices::dev.off()

## ------------------------------------------------ simulation (optional) ----
if (refaire_simulation) {
  ## Question 1: precision of the first dimension of g_alpha as a function of alpha
  scenarios <- list(S1 = c(0.15, 0.15, 0, 0), S2 = c(0.30, 0.30, 0, 0), S3 = c(0.30, 0, 0, 0))
  alphas <- seq(0, 1, by = 0.05)
  set.seed(graine)
  sim1 <- do.call(rbind, lapply(names(scenarios), function(sc) do.call(rbind, lapply(1:40, function(rep) {
    s <- simuler_blocs(pi_d = scenarios[[sc]])
    ch <- chemin_spa(blocs_vers_S(s$X), alphas = alphas, nstart = 8)
    data.frame(scenario = sc, rep = rep, alpha = alphas,
               cos2 = vapply(ch$solutions, function(f) sum(f$U[, 1] * s$t_d)^2, 0))
  }))))
  ecrire_csv(sim1, sortie("simulation_alpha.csv"), row.names = FALSE)
  ## Question 2: precision as a function of the heterogeneity H, R = 1 to 4
  sim2 <- do.call(rbind, lapply(c(1, 2), function(m) do.call(rbind, lapply(c(0, .05, .1, .15, .2, .3), function(pd)
    do.call(rbind, lapply(1:20, function(rep) {
      s <- simuler_blocs(pi_d = c(rep(pd, m), rep(0, 4 - m)))
      S <- blocs_vers_S(s$X)
      do.call(rbind, lapply(1:4, function(R) {
        U <- list(CPCA = cpca(S, R)$U, STATIS = statis(S, R)$U,
                  INDORT = indort(S, R, nstart = 8)$U, VOSA = vosa(S, R, nstart = 8)$U)
        data.frame(m = m, pi_d = pd, rep = rep, H = heterogeneite(S)$H, R = R,
                   methode = names(U), precision = vapply(U, function(u) sum(crossprod(u, s$t_d)^2), 0))
      }))
    }))))))
  ecrire_csv(sim2, sortie("simulation_heterogeneite.csv"), row.names = FALSE)
}

writeLines(utils::capture.output(utils::sessionInfo()), sortie("sessionInfo.txt"))
message("Results written in ", normalizePath(dossier_resultats))
