#!/usr/bin/env Rscript
# Supplementary figure -- GENIE3 against scRank networks on the four AML
# cohorts of the Zeng et al. 2025 atlas (same identities, 55 targets,
# antagonist mode).
#   figS_zeng_method
#     A log10 score of every identity x target pair, scRank against GENIE3
#     B Spearman between the two methods, per cohort, at four levels
#       (all pairs, target mean, identity offset, target-specific effect)
#     C identity offset, scRank against GENIE3, coloured by cells used
#     D stem specificity, scRank against GENIE3 (mean over cohorts)
#     E malignant minus matched normal, per target, scRank against GENIE3
# The decomposition is the one of fig2_zeng.R: log10 score ~ target +
# identity, fitted per cohort and method; the target-specific effect is its
# residual.
#
# Inputs  : ../data/Zeng2025/<method>/<ds>/perbscore_all_targets.txt
#           zeng2025/<method>/<ds>/cell_counts.tsv
#           zeng2025/<method>/target_effects.tsv  (written by fig2_zeng.R)
# Outputs : ../Fig/figS_zeng_method.{pdf,png}, zeng_method_stats.txt,
#           zeng2025/method_comparison.tsv
#
# Run from publication/analysis, after fig2_zeng.R genie3 and scrank:
#   Rscript figS_zeng.R

suppressMessages({ library(data.table); library(ggplot2); library(patchwork) })
set.seed(1)
out <- file("zeng_method_stats.txt", "w")
say <- function(...) { cat(..., "\n", sep = ""); cat(..., "\n", sep = "", file = out) }

# ---- palette (dataviz reference palette, as the other figures) ----------
ink <- "#1f1e1c"; ink2 <- "#52514e"; grid <- "#e6e5e1"; muted <- "#b9b8b3"
seq_ramp <- c("#cde2fb", "#86b6ef", "#3987e5", "#1c5cab", "#0d366b")
dsn <- c("beneyto", "lasry", "naldini", "vangalen")
ds_lab <- c(beneyto = "Beneyto", lasry = "Lasry", naldini = "Naldini", vangalen = "van Galen")
ds_col <- c(beneyto = "#2a78d6", lasry = "#eb6834", naldini = "#1baf7a", vangalen = "#eda100")
methods <- c("genie3", "scrank")
theme_np <- theme_minimal(base_size = 7.5) +
  theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = grid, linewidth = .3),
        axis.text = element_text(colour = ink2), plot.title = element_text(face = "bold", size = 8),
        plot.subtitle = element_text(size = 6, colour = ink2),
        plot.title.position = "plot", legend.key.size = unit(8, "pt"))
rho <- function(a, b) cor(a, b, method = "spearman", use = "pairwise.complete.obs")
no_score <- function(x) x == 0 | x < 1e-6 * median(x[x > 0])
has_repel <- requireNamespace("ggrepel", quietly = TRUE)
label_layer <- function(dat, x, y) {
  if (has_repel)
    ggrepel::geom_text_repel(data = dat, aes(.data[[x]], .data[[y]], label = target), size = 2.1, colour = ink,
                             segment.size = .2, segment.colour = muted, min.segment.length = 0, max.overlaps = 30, seed = 1)
  else geom_text(data = dat, aes(.data[[x]], .data[[y]], label = target), size = 2.1, vjust = -.7, colour = ink)
}

# ---- scores and decomposition, per method and cohort ---------------------
load_method <- function(m) {
  d <- rbindlist(lapply(dsn, function(k) fread(file.path("../data/Zeng2025", m, k, "perbscore_all_targets.txt"))[, ds := k]))
  d[, `:=`(lg = log10(perb_score), floor = no_score(perb_score)), by = ds]
  cc <- rbindlist(lapply(dsn, function(k) fread(file.path("zeng2025", m, k, "cell_counts.tsv"))[, ds := k]))[, cell_type := gsub(" ", "_", Identity)]
  d <- merge(d, cc[, .(ds, cell_type, cells = `Cells used`)], by = c("ds", "cell_type"))
  dd <- d[floor == FALSE]
  dd[, res := resid(lm(lg ~ target + cell_type)), by = ds]
  ide <- dd[, { fit <- lm(lg ~ 0 + cell_type + target); co <- coef(fit)[grep("^cell_type", names(coef(fit)))]
                .(cell_type = sub("cell_type", "", names(co)), eff = co - mean(co)) }, by = ds]
  tm <- dd[, .(tmean = mean(lg)), by = .(ds, target)]
  list(d = d[, .(ds, cell_type, target, lg, floor, cells)], res = dd[, .(ds, cell_type, target, res)], ide = ide, tm = tm,
       te = fread(file.path("zeng2025", m, "target_effects.tsv")))
}
M <- setNames(lapply(methods, load_method), methods)

pairs <- merge(M$genie3$d, M$scrank$d, by = c("ds", "cell_type", "target"), suffixes = c("_g", "_s"))
say("################ GENIE3 vs scRank, Zeng 2025 atlas, four cohorts")
say("identity x target pairs in both runs: ", nrow(pairs), "; identities: ", uniqueN(pairs[, paste(ds, cell_type)]),
    " (GENIE3 ", uniqueN(M$genie3$d[, paste(ds, cell_type)]), ", scRank ", uniqueN(M$scrank$d[, paste(ds, cell_type)]), ")")
say("no score: GENIE3 ", sum(pairs$floor_g), ", scRank ", sum(pairs$floor_s), ", both ", sum(pairs$floor_g & pairs$floor_s))
# the runs differ in settings: scRank caps each identity at fewer cells and offers fewer genes
dc <- unique(pairs[, .(ds, cell_type, cells_g, cells_s)])
say("cells used differ for ", dc[cells_g != cells_s, .N], " identities (max per identity: GENIE3 ", max(dc$cells_g), ", scRank ", max(dc$cells_s), ")")
low <- M$scrank$d[floor == FALSE, .(med = median(lg), cells = cells[1]), by = .(ds, cell_type)][, low := med < -8]
say("scRank identities in the low-score regime (median log10 score < -8): ", low[low == TRUE, .N], "/", nrow(low),
    " (median cells ", low[low == TRUE, median(cells)], " vs ", low[low == FALSE, median(cells)], "): ",
    paste(low[low == TRUE][order(ds), paste(ds_lab[ds], cell_type)], collapse = ", "))
sp <- pairs[!floor_g & !floor_s]

lev <- c("All pairs", "Target mean", "Identity offset", "Target-specific")
agree <- rbindlist(lapply(dsn, function(k) {
  a <- sp[ds == k]
  tm <- merge(M$genie3$tm[ds == k], M$scrank$tm[ds == k], by = "target")
  ie <- merge(M$genie3$ide[ds == k], M$scrank$ide[ds == k], by = "cell_type")
  rs <- merge(M$genie3$res[ds == k], M$scrank$res[ds == k], by = c("cell_type", "target"))
  data.table(ds = k, level = factor(lev, lev),
             r = c(rho(a$lg_g, a$lg_s), rho(tm$tmean.x, tm$tmean.y), rho(ie$eff.x, ie$eff.y), rho(rs$res.x, rs$res.y)))
}))
for (l in lev) say(sprintf("Spearman GENIE3 vs scRank, %s: %s (median %.2f)", l,
                           paste(agree[level == l, sprintf("%s %.2f", ds_lab[ds], r)], collapse = ", "), agree[level == l, median(r)]))

ie <- merge(M$genie3$ide, M$scrank$ide, by = c("ds", "cell_type"), suffixes = c("_g", "_s"))
ie <- merge(ie, unique(pairs[, .(ds, cell_type, cells = cells_g, cells_s)]), by = c("ds", "cell_type"))
ie[, malig := grepl("-like$", cell_type)]
say("identity offset vs cells used, Spearman (pooled): GENIE3 ", sprintf("%.2f", ie[, rho(eff_g, cells)]),
    ", scRank ", sprintf("%.2f", ie[, rho(eff_s, cells_s)]))
say("identity offset span (log10), per cohort: GENIE3 ", paste(ie[, sprintf("%.2f", diff(range(eff_g))), by = ds]$V1, collapse = "/"),
    "; scRank ", paste(ie[, sprintf("%.2f", diff(range(eff_s))), by = ds]$V1, collapse = "/"))

te <- merge(M$genie3$te[, .(target, stem_g = stem, class_g = stem_class, mal_g = mal, pmal_g = p_mal)],
            M$scrank$te[, .(target, stem_s = stem, class_s = stem_class, mal_s = mal, pmal_s = p_mal)], by = "target")
te[is.na(class_g), class_g := ""][is.na(class_s), class_s := ""]
te[, joint := grepl(";", target)]
sgn <- function(a, b) sum(sign(a) == sign(b), na.rm = TRUE)
say("\nstem specificity, Spearman over targets: ", sprintf("%.2f", te[, rho(stem_g, stem_s)]),
    "; same sign: ", te[, sgn(stem_g, stem_s)], "/", nrow(te))
say("stem class (same sign in all cohorts, P<0.05) -- GENIE3: ", paste(te[class_g != "", sprintf("%s %s", target, class_g)], collapse = ", "))
say("stem class -- scRank: ", paste(te[class_s != "", sprintf("%s %s", target, class_s)], collapse = ", "))
say("same class in both: ", paste(te[class_g != "" & class_g == class_s, target], collapse = ", "))
say("malignant minus normal, Spearman over targets: ", sprintf("%.2f", te[, rho(mal_g, mal_s)]),
    "; same sign: ", te[, sgn(mal_g, mal_s)], "/", nrow(te))
bm <- c("KIT", "FLT3", "CD33")
say("blast markers malignant minus normal (GENIE3 / scRank): ",
    paste(te[target %in% bm, sprintf("%s %+.2f / %+.2f", target, mal_g, mal_s)], collapse = ", "))
key <- c("IL3RA", "KDM1A", "KIT", "PSMB5", "CDK8", "HMGCR", "AURKA", "AURKB", "PLK1", "BCL2")
say("key targets, stem specificity (GENIE3 / scRank): ",
    paste(te[target %in% key][order(-stem_g), sprintf("%s %+.2f / %+.2f", target, stem_g, stem_s)], collapse = ", "))

# ---- panels ---------------------------------------------------------------
pA <- ggplot(sp, aes(lg_g, lg_s, colour = ds)) +
  geom_point(size = .35, alpha = .35, stroke = 0) +
  scale_colour_manual(values = ds_col, labels = ds_lab, name = NULL) +
  guides(colour = guide_legend(override.aes = list(size = 1.6, alpha = 1))) +
  labs(x = expression(log[10]~score~"(GENIE3)"), y = expression(log[10]~score~"(scRank)"),
       title = "A  Every identity x target pair",
       subtitle = sprintf("Spearman %.2f-%.2f per cohort", min(agree[level == "All pairs", r]), max(agree[level == "All pairs", r]))) +
  theme_np + theme(legend.position = "inside", legend.position.inside = c(0.02, 0.02), legend.justification = c(0, 0),
                   legend.background = element_rect(fill = "white", colour = NA))

pB <- ggplot(agree, aes(level, r)) +
  geom_hline(yintercept = 0, colour = muted, linewidth = .3) +
  stat_summary(fun = median, fun.min = median, fun.max = median, geom = "crossbar", width = .55, linewidth = .3, colour = ink2) +
  geom_point(aes(colour = ds), size = 1.6, position = position_jitter(width = .12, height = 0, seed = 1)) +
  scale_colour_manual(values = ds_col, labels = ds_lab, guide = "none") +
  scale_y_continuous(limits = c(min(0, agree$r), 1)) +
  labs(x = NULL, y = "Spearman, GENIE3 vs scRank", title = "B  Agreement by level") +
  theme_np + theme(axis.text.x = element_text(angle = 25, hjust = 1))

pC <- ggplot(ie, aes(eff_g, eff_s)) +
  geom_abline(linetype = "dashed", colour = muted, linewidth = .3) +
  geom_point(aes(fill = log10(cells), shape = malig), size = 1.8, stroke = .25, colour = "white") +
  scale_fill_gradientn(colours = seq_ramp, name = expression(log[10]~cells)) +
  scale_shape_manual(values = c(`FALSE` = 21, `TRUE` = 24), labels = c("normal", "malignant"), name = NULL) +
  guides(shape = guide_legend(override.aes = list(fill = "#3987e5", colour = "#3987e5")), fill = guide_colourbar(order = 1)) +
  labs(x = "identity offset (GENIE3)", y = "identity offset (scRank)", title = "C  Identity offsets",
       subtitle = sprintf("vs cells used: GENIE3 %.2f, scRank %.2f", ie[, rho(eff_g, cells)], ie[, rho(eff_s, cells_s)])) +
  theme_np

cls_col <- c(both = "#0d366b", one = "#86b6ef", none = muted)
te[, cls := factor(fifelse(class_g != "" & class_g == class_s, "both", fifelse(class_g != "" | class_s != "", "one", "none")), names(cls_col))]
pD <- ggplot(te, aes(stem_g, stem_s)) +
  geom_hline(yintercept = 0, colour = grid, linewidth = .3) + geom_vline(xintercept = 0, colour = grid, linewidth = .3) +
  geom_abline(linetype = "dashed", colour = muted, linewidth = .3) +
  geom_point(aes(colour = cls, shape = joint), size = 1.5) +
  scale_colour_manual(values = cls_col, labels = c(both = "same class in both", one = "classified in one", none = "neither"),
                      name = NULL, drop = FALSE) +
  scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 1), labels = c("single", "joint"), name = NULL) +
  label_layer(te[target %in% key], "stem_g", "stem_s") +
  labs(x = "stem specificity (GENIE3)", y = "stem specificity (scRank)", title = "D  Stem specificity",
       subtitle = sprintf("Spearman %.2f; same sign %d/%d", te[, rho(stem_g, stem_s)], te[, sgn(stem_g, stem_s)], nrow(te))) +
  theme_np

te[, grp := factor(fifelse(target %in% bm, "blast marker", "other"), c("blast marker", "other"))]
pE <- ggplot(te, aes(mal_g, mal_s)) +
  geom_hline(yintercept = 0, colour = grid, linewidth = .3) + geom_vline(xintercept = 0, colour = grid, linewidth = .3) +
  geom_abline(linetype = "dashed", colour = muted, linewidth = .3) +
  geom_point(aes(colour = grp, shape = joint), size = 1.5) +
  scale_colour_manual(values = c(`blast marker` = "#eb6834", other = muted), name = NULL) +
  scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 1), guide = "none") +
  label_layer(te[target %in% c(bm, "IL3RA", "KDM1A", "BCL2")], "mal_g", "mal_s") +
  labs(x = "malignant - normal (GENIE3)", y = "malignant - normal (scRank)", title = "E  Malignant against normal",
       subtitle = sprintf("Spearman %.2f; same sign %d/%d", te[, rho(mal_g, mal_s)], te[, sgn(mal_g, mal_s)], nrow(te))) +
  theme_np

fig <- (pA | pB | pC) / (pD | pE) + plot_layout(heights = c(1, 1.15))
for (ext in c("pdf", "png")) ggsave(file.path("../Fig", paste0("figS_zeng_method.", ext)), fig, width = 180, height = 150, units = "mm", dpi = 300)
fwrite(te[, .(target, stem_genie3 = stem_g, stem_scrank = stem_s, class_genie3 = class_g, class_scrank = class_s,
              mal_genie3 = mal_g, mal_scrank = mal_s)], "zeng2025/method_comparison.tsv", sep = "\t")
close(out)
