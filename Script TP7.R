## ----setup, include = FALSE---------------------------------------------------
knitr::opts_chunk$set(message = FALSE, warning = FALSE, fig.width = 8, fig.height = 5.5)


## ----preparation--------------------------------------------------------------
library(sf)
library(spdep)

racine <- normalizePath(getwd(), winslash = "/")
while (!dir.exists(file.path(racine, "03_donnees"))) {
  parent <- dirname(racine)
  if (parent == racine) stop("Ouvrez ce fichier depuis le dossier tp-pays-cameroun ou l'un de ses sous-dossiers.")
  racine <- parent
}
don <- file.path(racine, "03_donnees")
arr <- st_transform(st_read(file.path(don, "senegal_indicateurs.gpkg"), "arrondissements", quiet = TRUE), 32628)
dep <- st_transform(st_read(file.path(don, "senegal_indicateurs.gpkg"), "departements", quiet = TRUE), 32628)
nb <- poly2nb(arr, queen = TRUE)
lw <- nb2listw(nb, style = "W")
set.seed(20270101)


## ----lisa---------------------------------------------------------------------
x <- arr$acces_pied_min
# À FAIRE : Calculer les LISA par 9 999 permutations conditionnelles (localmoran_perm)
lm_perm <- localmoran_perm(x, lw, nsim = 9999, zero.policy = TRUE,iseed = 20270101)

head(lm_perm)
# À FAIRE : Extraire le quadrant de chaque arrondissement (attribut "quadr", colonne "mean") et la p-valeur simulée
# Quadrant de chaque arrondissement (colonne "mean")
arr$quadrant <- attr(lm_perm, "quadr")$mean

# P-valeur simulée
arr$p_sim <- lm_perm[, "Pr(z != E(Ii)) Sim"]


## ----carte_lisa---------------------------------------------------------------
carte_lisa <- function(p, seuil = 0.05, titre = "") {
  classe <- ifelse(p < seuil, arr$quadrant, "non significatif")
  couleurs <- c("High-High" = "#C0392B", "Low-Low" = "#2E6DB4", "High-Low" = "#F5B7A8",
                "Low-High" = "#A9C8EC", "non significatif" = "#EEEEEE")
  plot(st_geometry(arr), col = couleurs[classe], border = "white", main = titre)
  legend("bottomleft", legend = paste0(names(couleurs), " (", table(factor(classe, names(couleurs))), ")"),
         fill = couleurs, bty = "n", cex = 0.75)
}
carte_lisa(arr$p_sim, titre = "Grappes LISA du temps d'accès (p < 0,05, sans correction)")


## ----correction, fig.width = 11, fig.height = 4.5-----------------------------
# À FAIRE : Corriger les p-valeurs par Bonferroni et par Benjamini-Hochberg (p.adjust), puis compter les unités significatives
# Corrections pour comparaisons multiples
arr$p_bonf <- p.adjust(arr$p_sim, method = "bonferroni")
arr$p_bh   <- p.adjust(arr$p_sim, method = "BH")

# Nombre d'unités significatives au seuil de 5 %
sapply(list("Sans correction"    = arr$p_sim,
            "Bonferroni"         = arr$p_bonf,
            "Benjamini-Hochberg" = arr$p_bh),
       function(p) sum(p < 0.05, na.rm = TRUE))

par(mfrow = c(1, 2), mar = c(1, 1, 2, 1))
carte_lisa(arr$p_bonf, titre = "Bonferroni")
carte_lisa(arr$p_bh, titre = "Benjamini-Hochberg")
par(mfrow = c(1, 1))


## ----joincounts---------------------------------------------------------------
nb_dep <- poly2nb(dep, queen = TRUE)
# À FAIRE : Créer la variable dichotomique (facteur noir / blanc), puis faire joincount.test et joincount.multi (style "B")
# Noir = temps d'accès supérieur à la médiane, blanc = sinon
dep$bin <- factor(ifelse(dep$acces_pied_min > median(dep$acces_pied_min, na.rm = TRUE),
                         "noir", "blanc"),
                  levels = c("blanc", "noir"))

# Matrice de poids en style "B" (binaire)
lw_dep <- nb2listw(nb_dep, style = "B", zero.policy = TRUE)

# Tests des joints
joincount.test(dep$bin, lw_dep, zero.policy = TRUE)
joincount.multi(dep$bin, lw_dep, zero.policy = TRUE)


## ----regression---------------------------------------------------------------
# À FAIRE : Estimer log(temps d'accès) ~ log(densité) + pluie (en centaines de mm) par les MCO
modele <- lm(log(arr$acces_pied_min)~log(arr$densite)+arr$pluie_normale_mm)
summary(modele)
# À FAIRE : Tester l'autocorrélation des résidus (lm.morantest), puis les tests du multiplicateur de Lagrange (lm.RStests)

# Matrice de poids standardisée en ligne
lw_arr_w <- nb2listw(poly2nb(arr, queen = TRUE), style = "W", zero.policy = TRUE)

# Autocorrélation des résidus (I de Moran)
lm.morantest(modele, lw_arr_w, zero.policy = TRUE)

# Tests du multiplicateur de Lagrange
tests_lm <- lm.RStests(modele, lw_arr_w, zero.policy = TRUE,
                       test = "all")
summary(tests_lm)

## ----carte_residus------------------------------------------------------------
arr$residu <- residuals(modele)
plot(arr["residu"], breaks = "quantile", nbreaks = 6, pal = hcl.colors(6, "RdBu", rev = TRUE),
     main = "Résidus de la régression (quantiles)")

