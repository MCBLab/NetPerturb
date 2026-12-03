#!/usr/bin/env Rscript
# Supplementary figure -- seed stability of the van Galen 2019 benchmark
# (Fig. 2 settings: test_vangalen profile, antagonist mode, 55 targets,
# n_cells 2000, min_cells 500, n_hvg 1000), five seeds per network method.
# --seed changes which cells DOWNSAMPLE keeps and the method's own random
# draws (GENIE3's forests; scRank's Constr_net subsampling and tensor
# integration), so seed-to-seed spread is the run-to-run noise a reader should
# expect from the pipeline at these settings.
#   A  per-target Spearman across identities, every pair of seeds
#   B  how many of the five seeds give a target the same top identity
#   C  malignant-like minus matched normal identity, per pair and seed
#   D  seed-to-seed SD of a pair's log10 score vs its spread across identities
#
# Inputs  : ../data/vangalen2021/seeds/<method>_seed<k>/perbscore_all_targets.txt
#           (benchmark_runs/seed_runs/vangalen_<method>_seed<k>/rank_scores)
# Outputs : ../Fig/figS_seed_stability.{pdf,png}, seed_stability_stats.txt
#
# Run from publication/analysis:  Rscript figS_seed_stability.R

suppressMessages({ library(data.table); library(ggplot2); library(patchwork) })
methods <- c("genie3", "scrank"); method_lab <- c(genie3 = "GENIE3", scrank = "scRank")
seeds <- 1:5
out <- file("seed_stability_stats.txt", "w")
say <- function(...) { cat(..., "\n", sep = ""); cat(..., "\n", sep = "", file = out) }

# ---- palette / theme (same as fig2_vangalen.R) ----------------------------
col_m <- c(GENIE3 = "#2a78d6", scRank = "#eb6834"); ink2 <- "#52514e"; grid <- "#e6e5e1"
theme_np <- theme_minimal(base_size = 7.5) +
  theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = grid, linewidth = .3),
        axis.text = element_text(colour = ink2), plot.title = element_text(face = "bold", size = 8),
        plot.title.position = "plot", legend.key.size = unit(8, "pt"))
# "No score", as in fig2_vangalen.R: exact zero, or below 1e-6 x the run's median.
no_score <- function(x) x == 0 | x < 1e-6 * median(x[x > 0])

pairs <- data.table(normal = c("HSC", "Prog", "GMP", "ProMono", "Mono", "cDC"),
                    like   = c("HSC-like", "Prog-like", "GMP-like", "ProMono-like", "Mono-like", "cDC-like"))

all <- rbindlist(lapply(methods, function(m) rbindlist(lapply(seeds, function(s) {
  x <- fread(sprintf("../data/vangalen2021/seeds/%s_seed%d/perbscore_all_targets.txt", m, s))
  x[, `:=`(method = method_lab[[m]], seed = s, lg = log10(perb_score), floor = no_score(perb_score))]
  x[, rk := frank(-perb_score, ties.method = "min"), by = target][]
}))))
all[floor == TRUE, lg := NA_real_]
seed_pairs <- CJ(s1 = seeds, s2 = seeds)[s1 < s2]

say("################ van Galen 2019 seed stability: ", length(seeds), " seeds x ", length(methods), " methods, ",
    uniqueN(all$target), " targets x ", uniqueN(all$cell_type), " identities")

stats <- list()
for (M in method_lab) {
  d <- all[method == M]
  say("\n======== ", M)
  say("no-score pairs per seed: ", paste(d[, sum(floor), by = seed]$V1, collapse = ", "),
      "; no-score in all 5 seeds: ", d[, all(floor), by = .(target, cell_type)][V1 == TRUE, .N],
      ", in 1-4 seeds (unstable): ", d[, sum(floor), by = .(target, cell_type)][V1 > 0 & V1 < 5, .N])

  # global and per-target rank agreement between every pair of seeds
  w <- dcast(d, target + cell_type ~ seed, value.var = "lg")
  glob <- seed_pairs[, .(rho = { a <- w[[as.character(s1)]]; b <- w[[as.character(s2)]]; ok <- !is.na(a) & !is.na(b)
                               cor(a[ok], b[ok], method = "spearman") }), by = .(s1, s2)]
  say(sprintf("all pairs pooled, Spearman of log10 score between seeds: median %.3f (range %.3f-%.3f over %d seed pairs)",
              median(glob$rho), min(glob$rho), max(glob$rho), nrow(glob)))
  pt <- seed_pairs[, {
    a <- w[, .(target, x = get(as.character(s1)), y = get(as.character(s2)))]
    a[!is.na(x) & !is.na(y), .(rho = if (.N >= 5) cor(x, y, method = "spearman") else NA_real_, n = .N), by = target]
  }, by = .(s1, s2)]
  say(sprintf("per target, Spearman across identities: median %.3f (IQR %.3f-%.3f; 5th pct %.3f; %d target x seed-pair values)",
              median(pt$rho, na.rm = TRUE), quantile(pt$rho, .25, na.rm = TRUE), quantile(pt$rho, .75, na.rm = TRUE),
              quantile(pt$rho, .05, na.rm = TRUE), sum(!is.na(pt$rho))))
  # the same, on the target-specific part: each seed's residual after a
  # target + identity fit (the identity offset of Fig. 2C removed)
  d[!is.na(lg), res := resid(lm(lg ~ target + cell_type)), by = seed]
  wr <- dcast(d, target + cell_type ~ seed, value.var = "res")
  ptr <- seed_pairs[, {
    a <- wr[, .(target, x = get(as.character(s1)), y = get(as.character(s2)))]
    a[!is.na(x) & !is.na(y), .(rho = if (.N >= 5) cor(x, y, method = "spearman") else NA_real_, n = .N), by = target]
  }, by = .(s1, s2)]
  globr <- seed_pairs[, .(rho = { a <- wr[[as.character(s1)]]; b <- wr[[as.character(s2)]]; ok <- !is.na(a) & !is.na(b)
                                cor(a[ok], b[ok], method = "spearman") }), by = .(s1, s2)]
  say(sprintf("identity offsets removed (target + identity residual): pooled Spearman between seeds median %.3f; per target across identities median %.3f (IQR %.3f-%.3f)",
              median(globr$rho), median(ptr$rho, na.rm = TRUE), quantile(ptr$rho, .25, na.rm = TRUE), quantile(ptr$rho, .75, na.rm = TRUE)))
  worst <- pt[, .(med = median(rho, na.rm = TRUE)), by = target][order(med)][1:5]
  say("least stable targets (median per-target Spearman): ", paste(sprintf("%s %.2f", worst$target, worst$med), collapse = ", "))

  # top identity
  top <- d[rk == 1, .(cell_type = paste(sort(cell_type), collapse = "/")), by = .(target, seed)]
  ta <- top[, .(modal = names(which.max(table(cell_type))), n_modal = max(table(cell_type))), by = target]
  say("targets whose top identity is the same in all 5 seeds: ", ta[n_modal == 5, .N], "/", nrow(ta),
      "; in >= 4: ", ta[n_modal >= 4, .N], "; distribution of seeds sharing the modal top: ",
      paste(sprintf("%d:%d", 5:1, sapply(5:1, function(k) ta[n_modal == k, .N])), collapse = " "))
  if (ta[n_modal < 4, .N]) say("  unstable top identity: ", paste(ta[n_modal < 4][order(n_modal), sprintf("%s (%s %d/5)", target, modal, n_modal)], collapse = ", "))
  t3 <- d[rk <= 3, .(set = list(sort(cell_type))), by = .(target, seed)]
  j3 <- seed_pairs[, {
    a <- t3[seed == s1]; b <- t3[seed == s2][match(a$target, target)]
    .(jac = mapply(function(x, y) length(intersect(x, y)) / length(union(x, y)), a$set, b$set))
  }, by = .(s1, s2)]
  say(sprintf("top-3 identities, Jaccard between seeds: median %.2f, mean %.2f; identical top-3 set in %.0f%% of target x seed-pair comparisons",
              median(j3$jac), mean(j3$jac), 100 * mean(j3$jac == 1)))
  say("targets whose top identity is malignant (-like), per seed: ",
      paste(d[rk == 1 & grepl("-like$", cell_type), uniqueN(target), by = seed]$V1, collapse = ", "))

  # seed noise vs identity signal
  sdp <- d[, .(sd_seed = if (sum(!is.na(lg)) == 5) sd(lg) else NA_real_, mean_lg = mean(lg)), by = .(target, cell_type)]
  sdi <- sdp[!is.na(sd_seed), .(sd_ident = sd(mean_lg)), by = target]
  ratio <- merge(sdp[!is.na(sd_seed), .(sd_seed = median(sd_seed)), by = target], sdi, by = "target")
  say(sprintf("SD of a pair's log10 score across seeds: median %.3f (90th pct %.3f); SD across identities of a target's seed-mean score: median %.3f; ratio (seed / identity) median %.2f",
              median(sdp$sd_seed, na.rm = TRUE), quantile(sdp$sd_seed, .9, na.rm = TRUE), median(sdi$sd_ident, na.rm = TRUE),
              median(ratio$sd_seed / ratio$sd_ident, na.rm = TRUE)))
  vd <- d[!is.na(lg)][, if (.N == 5) .SD, by = .(target, cell_type)]
  fit <- anova(lm(lg ~ target * cell_type, data = vd))
  say(sprintf("variance of log10 score (pairs scored in all 5 seeds): target %.1f%%, identity %.1f%%, target x identity %.1f%%, residual (seed) %.2f%%",
              100 * fit["target", "Sum Sq"] / sum(fit[, "Sum Sq"]), 100 * fit["cell_type", "Sum Sq"] / sum(fit[, "Sum Sq"]),
              100 * fit["target:cell_type", "Sum Sq"] / sum(fit[, "Sum Sq"]), 100 * fit["Residuals", "Sum Sq"] / sum(fit[, "Sum Sq"])))

  # identity offsets (Fig. 2C) per seed
  offs <- rbindlist(lapply(seeds, function(s) {
    cf <- coef(lm(lg ~ target + cell_type, data = d[seed == s & !is.na(lg)])); ce <- cf[grep("^cell_type", names(cf))]
    data.table(seed = s, identity = c("B", sub("cell_type", "", names(ce))), offset = c(0, unname(ce)))
  }))
  wo <- dcast(offs, identity ~ seed, value.var = "offset")
  orho <- seed_pairs[, .(rho = cor(wo[[as.character(s1)]], wo[[as.character(s2)]], method = "spearman")), by = .(s1, s2)]
  say(sprintf("identity offsets (target + identity fit): Spearman between seeds min %.3f, median %.3f; span per seed %s",
              min(orho$rho), median(orho$rho), paste(sprintf("%.2f", offs[, diff(range(offset)), by = seed]$V1), collapse = ", ")))

  # malignant-like minus matched normal (Fig. 2B)
  dd <- rbindlist(lapply(seeds, function(s) {
    ws <- dcast(d[seed == s], target ~ cell_type, value.var = "lg")
    rbindlist(lapply(seq_len(nrow(pairs)), function(i) data.table(seed = s, target = ws$target, pair = pairs$like[i],
                                                                   diff = ws[[pairs$like[i]]] - ws[[pairs$normal[i]]])))
  }))[!is.na(diff)]
  pd <- dd[, .(median = median(diff), higher = sum(diff > 0), n = .N, p = wilcox.test(diff, mu = 0, exact = FALSE)$p.value), by = .(pair, seed)]
  for (pp in pairs$like) {
    x <- pd[pair == pp][order(seed)]
    say(sprintf("%-13s minus normal, median per seed: %s; malignant higher %s; p < 0.05 in %d/5 seeds",
                pp, paste(sprintf("%+.2f", x$median), collapse = " "), paste(sprintf("%d/%d", x$higher, x$n), collapse = " "), sum(x$p < .05)))
  }
  sg <- dd[, .(n = .N, agree = abs(sum(sign(diff))) == .N), by = .(target, pair)][n == 5]
  say(sprintf("target x pair differences scored in all 5 seeds: %d; same sign in all 5: %.0f%%", nrow(sg), 100 * mean(sg$agree)))
  pool <- dd[, .(med = median(diff), share = mean(diff > 0)), by = seed]
  say("pooled over pairs, median malignant minus normal per seed: ", paste(sprintf("%+.2f (%.0f%% higher)", pool$med, 100 * pool$share), collapse = ", "))

  stats[[M]] <- list(pt = pt[, method := M], ptr = ptr[, method := M], ta = ta[, method := M], pd = pd[, method := M],
                     sdp = merge(sdp, sdi, by = "target")[, method := M])
}

# ---- between methods, for scale --------------------------------------------
say("\n======== GENIE3 vs scRank, same seed (for scale)")
x <- dcast(all, target + cell_type + seed ~ method, value.var = "lg")
xm <- x[!is.na(GENIE3) & !is.na(scRank), .(rho = if (.N >= 5) cor(GENIE3, scRank, method = "spearman") else NA_real_), by = .(target, seed)]
say(sprintf("per target, Spearman across identities between methods: median %.2f (vs within-method seed-to-seed: GENIE3 %.2f, scRank %.2f)",
            median(xm$rho, na.rm = TRUE), median(stats$GENIE3$pt$rho, na.rm = TRUE), median(stats$scRank$pt$rho, na.rm = TRUE)))
close(out)

# ---- figure -----------------------------------------------------------------
pt <- rbind(rbindlist(lapply(stats, `[[`, "pt"))[, kind := "Raw score"],
            rbindlist(lapply(stats, `[[`, "ptr"))[, kind := "Identity offsets removed"])[!is.na(rho)]
pt[, kind := factor(kind, levels = c("Raw score", "Identity offsets removed"))]
pA <- ggplot(pt, aes(method, rho, colour = method)) +
  geom_hline(yintercept = 0, colour = ink2, linewidth = .3) +
  geom_jitter(width = .2, height = 0, size = .5, alpha = .35, stroke = 0) +
  geom_boxplot(width = .35, outlier.shape = NA, fill = NA, colour = ink2, linewidth = .3) +
  scale_colour_manual(values = col_m, guide = "none") +
  facet_wrap(~kind) +
  labs(title = "A  Identity ranking, seed vs seed", x = NULL, y = "Spearman across identities\n(per target, 10 seed pairs)") +
  theme_np + theme(strip.text = element_text(face = "bold", size = 6.5))

ta <- rbindlist(lapply(stats, `[[`, "ta"))[, .N, by = .(method, n_modal)]
ta <- merge(CJ(method = method_lab, n_modal = 1:5), ta, all.x = TRUE)[is.na(N), N := 0L]
pB <- ggplot(ta, aes(factor(n_modal, levels = 5:1), N, fill = method)) +
  geom_col(position = position_dodge(width = .8), width = .75, colour = "white", linewidth = .3) +
  scale_fill_manual(values = col_m, name = NULL) +
  labs(title = "B  Same top identity", x = "Seeds sharing the target's modal top identity (of 5)", y = "Targets") +
  theme_np + theme(legend.position = "inside", legend.position.inside = c(.85, .85), panel.grid.major.x = element_blank())

pd <- rbindlist(lapply(stats, `[[`, "pd"))
pd[, pair := factor(sub("-like", "", pair), levels = sub("-like", "", pairs$like))]
pC <- ggplot(pd, aes(pair, median, colour = method)) +
  geom_hline(yintercept = 0, colour = ink2, linewidth = .3) +
  geom_point(position = position_jitterdodge(jitter.width = .15, dodge.width = .6, seed = 1), size = 1.2, alpha = .8, stroke = 0) +
  scale_colour_manual(values = col_m, name = NULL) +
  labs(title = "C  Malignant-like minus normal, per seed", x = NULL, y = "Median log10 difference\n(over targets)") +
  theme_np + theme(legend.position = "none")

sdp <- rbindlist(lapply(stats, `[[`, "sdp"))[!is.na(sd_seed)]
pD <- ggplot(sdp, aes(sd_ident, sd_seed, colour = method)) +
  geom_abline(slope = 1, intercept = 0, colour = ink2, linewidth = .3, linetype = "22") +
  geom_point(size = .5, alpha = .3, stroke = 0) +
  scale_colour_manual(values = col_m, guide = "none") +
  facet_wrap(~method, scales = "free") +
  labs(title = "D  Seed noise vs identity signal", x = "SD of target's score across identities (log10)", y = "SD of pair's score across seeds (log10)") +
  theme_np + theme(strip.text = element_text(face = "bold", size = 7))

fig <- (pA | pB) / (pC | pD)
dir.create("../Fig", showWarnings = FALSE)
ggsave("../Fig/figS_seed_stability.pdf", fig, width = 180, height = 130, units = "mm")
ggsave("../Fig/figS_seed_stability.png", fig, width = 180, height = 130, units = "mm", dpi = 300, bg = "white")
