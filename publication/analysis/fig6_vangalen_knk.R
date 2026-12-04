#!/usr/bin/env Rscript
# Figure 6 -- the virtual knockout track (scTenifoldKnk) on van Galen 2019,
# with the authors' own labels: 19 identities x 55 targets, n_cells 2,000,
# 50 random-gene null knockouts per identity (--sctknk_null 50).
#   A  how often a gene is called in an identity's knockouts, raw vs. null-calibrated
#   B  network-wide effect of a knockout against the edges it removes, both as
#      percentiles of the identity's random-gene knockouts
#   C  null-calibrated hits per knockout against the edges it removes
#   D  target-level knockout effect against the scRank rank score of the same data
#   E  network-wide effect, every identity x target pair
#
# Inputs  : ../data/vangalen2021/sctknk_isolated/sctenifoldknk_status.txt
#           ../data/vangalen2021/sctknk_isolated/hit_recurrence.tsv
#             (per identity x gene: knockouts calling it; rebuilt from the run's
#              ~1 GB sctenifoldknk_all_targets.txt when that file is given as
#              the first argument)
#           ../data/vangalen2021/{scrank,genie3}/perbscore_all_targets.txt
#           ../data/vangalen2021/sctknk_isolated/execution_trace.txt
# Outputs : ../Fig/fig6_vangalen_knk.{pdf,png}, vangalen_knk_stats.txt
#
# Run from publication/analysis:  Rscript fig6_vangalen_knk.R [sctenifoldknk_all_targets.txt]

suppressMessages({ library(data.table); library(ggplot2); library(patchwork) })
dd <- "../data/vangalen2021/sctknk_isolated"
out <- file("vangalen_knk_stats.txt", "w")
say <- function(...) { cat(..., "\n", sep = ""); cat(..., "\n", sep = "", file = out) }

col_a <- "#2a78d6"; col_b <- "#eb6834"; ink2 <- "#52514e"; grid <- "#e6e5e1"
seq_ramp <- c("#cde2fb", "#86b6ef", "#3987e5", "#1c5cab", "#0d366b")
theme_np <- theme_minimal(base_size = 7.5) +
  theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = grid, linewidth = .3),
        axis.text = element_text(colour = ink2), plot.title = element_text(face = "bold", size = 8),
        plot.title.position = "plot", legend.key.size = unit(8, "pt"))

# ---- per identity x gene recurrence of calls ------------------------------
# A gene is "called" by scTenifoldKnk's own test when p.adj < 0.05, and by the
# null calibration when p_null_adj < 0.05 with z_null > 0 (the definition the
# pipeline's summary and status tables use).
rec_file <- file.path(dd, "hit_recurrence.tsv")
full <- commandArgs(trailingOnly = TRUE)[1]
if (!is.na(full)) {
  dr <- fread(full, select = c("cell_type", "target", "gene", "p.adj", "z_null", "p_null_adj"))
  nko <- dr[, .(n_knockouts = uniqueN(target)), by = cell_type]
  rec <- merge(dr[, .(raw = sum(p.adj < .05, na.rm = TRUE), null = sum(p_null_adj < .05 & z_null > 0, na.rm = TRUE)), by = .(cell_type, gene)],
               nko, by = "cell_type")[raw > 0 | null > 0]
  fwrite(rec, rec_file, sep = "\t"); rm(dr)
}
rec <- fread(rec_file)
st  <- fread(file.path(dd, "sctenifoldknk_status.txt"))
for (v in c("hits_raw", "hits_null", "effect_pct", "out_strength_pct")) set(st, j = v, value = as.double(st[[v]]))
ok  <- st[status == "ok"][, joint := grepl(";", target)]

say("################ van Galen 2019, scTenifoldKnk virtual knockout, ", unique(na.omit(st$n_null)), " null knockouts per identity")
say("knockouts: ", nrow(st), " (", uniqueN(st$cell_type), " identities x ", uniqueN(st$target), " targets); run: ", nrow(ok),
    "; skipped (no outgoing edge): ", st[status != "ok", .N], " (", paste(st[status != "ok", paste(target, cell_type)], collapse = ", "), ")")
say("genes tested per knockout: ", paste(range(ok$n_tested), collapse = "-"), " (median ", median(ok$n_tested), ")")
say("calls per knockout, raw: median ", median(ok$hits_raw), " (", paste(range(ok$hits_raw), collapse = "-"), "), ", sum(ok$hits_raw > 0), " knockouts with >=1, total ", sum(ok$hits_raw))
say("calls per knockout, null-calibrated: median ", median(ok$hits_null), " (", paste(range(ok$hits_null), collapse = "-"), "), ", sum(ok$hits_null > 0), " knockouts with >=1, total ", sum(ok$hits_null))

rl <- melt(rec, id.vars = c("cell_type", "gene", "n_knockouts"), measure.vars = c("raw", "null"), variable.name = "call", value.name = "n")[n > 0]
rl[, frac := n / n_knockouts]
for (k in c("raw", "null")) {
  x <- rl[call == k]
  say(sprintf("%s calls: %d identity x gene combinations; share of calls on genes called in >=50%% of the identity's knockouts %.1f%%, >=25%% %.1f%%; median recurrence of a call %.2f",
              k, nrow(x), 100 * x[frac >= .5, sum(n)] / sum(x$n), 100 * x[frac >= .25, sum(n)] / sum(x$n), x[, median(rep(frac, n))]))
}
say("genes called in every knockout of an identity (raw): ", rl[call == "raw" & frac == 1, .N], "; e.g. ",
    paste(head(rl[call == "raw" & frac == 1][order(cell_type), paste0(gene, " (", cell_type, ")")], 8), collapse = ", "))
say("most recurrent null-calibrated calls: ", paste(head(rl[call == "null"][order(-frac), sprintf("%s in %s %.0f%%", gene, cell_type, 100 * frac)], 5), collapse = ", "))

say(sprintf("Spearman(effect_pct, out_strength_pct) = %.2f; effect_pct >= 95: %d knockouts, <= 5: %d",
            cor(ok$effect_pct, ok$out_strength_pct, method = "spearman"), ok[effect_pct >= 95, .N], ok[effect_pct <= 5, .N]))
say(sprintf("median effect_pct: single genes %.0f, joint targets %.0f; median out_strength_pct %.0f vs %.0f",
            ok[joint == FALSE, median(effect_pct)], ok[joint == TRUE, median(effect_pct)], ok[joint == FALSE, median(out_strength_pct)], ok[joint == TRUE, median(out_strength_pct)]))
tg <- ok[, .(eff = mean(effect_pct), str = mean(out_strength_pct), hits = median(hits_null)), by = .(target, joint)][order(-eff)]
say("single genes by mean effect_pct, top: ", paste(tg[joint == FALSE][1:6, sprintf("%s %.0f", target, eff)], collapse = ", "),
    "; bottom: ", paste(tg[joint == FALSE][order(eff)][1:6, sprintf("%s %.0f", target, eff)], collapse = ", "))

ok[, bin := cut(out_strength_pct, c(-1, 10, 25, 50, 75, 90, 100), labels = c("0-10", "10-25", "25-50", "50-75", "75-90", "90-100"))]
b <- ok[, .(n = .N, med = median(hits_null), gt100 = sum(hits_null > 100)), by = bin][order(bin)]
say("null-calibrated calls by out_strength_pct bin (n, median, >100): ", paste(sprintf("%s: %d, %g, %d", b$bin, b$n, b$med, b$gt100), collapse = "; "))
say(sprintf("knockouts with >100 null-calibrated calls: %d (%.0f%%), holding %.0f%% of all calls; %d of them at out_strength_pct <= 10; Spearman(hits_null, out_strength_pct) = %.2f",
            ok[hits_null > 100, .N], 100 * ok[hits_null > 100, .N] / nrow(ok), 100 * ok[hits_null > 100, sum(hits_null)] / sum(ok$hits_null),
            ok[hits_null > 100 & out_strength_pct <= 10, .N], cor(ok$hits_null, ok$out_strength_pct, method = "spearman")))
say("most calls: ", paste(ok[order(-hits_null)][1:6, sprintf("%s in %s %d (out_strength_pct %d)", target, cell_type, hits_null, out_strength_pct)], collapse = ", "))
ib <- ok[, .(med = median(hits_null)), by = cell_type][order(-med)]
say("median null-calibrated calls per identity, highest: ", paste(ib[1:4, sprintf("%s %g", cell_type, med)], collapse = ", "))

# Rank score of the same identities and targets (scRank, the paper's
# rank-score run; GENIE3 reported for comparison). scRank scores carry a large
# identity-wide offset (Fig. 2C), so each identity's offset from a target +
# identity fit is removed first; a target's rank score is then its mean
# offset-free log10 score over the identities scored by both tracks.
no_score <- function(x) x == 0 | x < 1e-6 * median(x[x > 0])
rank_vs_ko <- function(meth) {
  g <- fread(sprintf("../data/vangalen2021/%s/perbscore_all_targets.txt", meth))[!no_score(perb_score), .(cell_type, target, lg = log10(perb_score))]
  cf <- coef(lm(lg ~ target + cell_type, data = g)); ce <- cf[grep("^cell_type", names(cf))]
  g[, lg := lg - c(setNames(0, sort(unique(cell_type))[1]), setNames(unname(ce), sub("cell_type", "", names(ce))))[cell_type]]
  m <- merge(ok, g, by = c("cell_type", "target"))
  tm <- m[, .(lg = mean(lg), eff = mean(effect_pct), hits = mean(hits_null)), by = .(target, joint)]
  say(sprintf("vs %s rank score, identity offsets removed (%d pairs scored by both): Spearman with effect_pct %.2f per pair, %.2f per target (mean over identities); with null-calibrated calls %.2f per pair, %.2f per target",
              meth, nrow(m), cor(m$lg, m$effect_pct, method = "spearman"), cor(tm$lg, tm$eff, method = "spearman"),
              cor(m$lg, m$hits_null, method = "spearman"), cor(tm$lg, tm$hits, method = "spearman")))
  ct_all <- cor.test(tm$lg, tm$eff, method = "spearman", exact = FALSE)
  ct_sg  <- cor.test(tm[joint == FALSE]$lg, tm[joint == FALSE]$eff, method = "spearman", exact = FALSE)
  ct_pr  <- cor.test(m$lg, m$effect_pct, method = "spearman", exact = FALSE)
  say(sprintf("  per target: all %d targets rho %.2f (P = %.1e); single genes only (%d) rho %.2f (P = %.1e); per pair P = %.1e",
              nrow(tm), ct_all$estimate, ct_all$p.value, tm[joint == FALSE, .N], ct_sg$estimate, ct_sg$p.value, ct_pr$p.value))
  list(tm = tm, rho = list(all = ct_all, sg = ct_sg, pair = ct_pr, n_pair = nrow(m)))
}
rk <- rank_vs_ko("scrank"); tm <- rk$tm
invisible(rank_vs_ko("genie3"))

pairs <- data.table(normal = c("HSC", "Prog", "GMP", "ProMono", "Mono", "cDC"),
                    like   = c("HSC-like", "Prog-like", "GMP-like", "ProMono-like", "Mono-like", "cDC-like"))
mm <- merge(merge(pairs, ok[, .(normal = cell_type, target, eN = effect_pct)], by = "normal", allow.cartesian = TRUE),
            ok[, .(like = cell_type, target, eL = effect_pct)], by = c("like", "target"))
say(sprintf("malignant vs normal counterpart, effect_pct: %d comparisons, malignant higher in %.0f%%, median difference %+.0f, signed-rank P = %.2f",
            nrow(mm), 100 * mean(mm$eL > mm$eN), median(mm$eL - mm$eN), wilcox.test(mm$eL, mm$eN, paired = TRUE)$p.value))
bl <- mm[target %in% c("KIT", "FLT3", "CD33") & normal %in% c("HSC", "Prog", "GMP")]
say(sprintf("blast markers (KIT, FLT3, CD33) in HSC/Prog/GMP pairs: median difference %+.0f (%d of %d higher in the malignant identity)",
            median(bl$eL - bl$eN), sum(bl$eL > bl$eN), nrow(bl)))

tr_file <- file.path(dd, "execution_trace.txt")
if (file.exists(tr_file)) {
  tr <- fread(tr_file)[, proc := sub(" .*", "", name)]
  tosec <- function(s) vapply(s, function(x) { p <- regmatches(x, gregexpr("[0-9.]+[a-z]+", x))[[1]]
    sum(vapply(p, function(q) as.numeric(sub("[a-z]+$", "", q)) * c(h = 3600, m = 60, s = 1, ms = .001)[[sub("^[0-9.]+", "", q)]], 0)) }, 0)
  tr[, rt := tosec(realtime)][, cpu := as.numeric(sub("%", "", `%cpu`)) / 100]
  ct <- tr[grepl("SCTENIFOLDKNK", proc), .(n = .N, cpu_h = sum(rt * cpu, na.rm = TRUE) / 3600, med_min = median(rt) / 60, max_h = max(rt) / 3600), by = proc]
  say("cost: ", paste(sprintf("%s %d tasks, %.0f CPU-h, median %.1f min, longest %.1f h", ct$proc, ct$n, ct$cpu_h, ct$med_min, ct$max_h), collapse = "; "))
}

# ---- figure ------------------------------------------------------------------
call_lab <- c(raw = "scTenifoldKnk test", null = "Null-calibrated")
rl[, call_f := factor(call_lab[as.character(call)], call_lab)]
pA <- ggplot(rl, aes(frac, weight = n, fill = call_f)) +
  geom_histogram(breaks = seq(0, 1, .05), position = "identity", alpha = .75, colour = NA) +
  facet_wrap(~call_f, ncol = 1, scales = "free_y") +
  scale_fill_manual(values = c(col_b, col_a), guide = "none") +
  scale_x_continuous(labels = scales::percent) +
  labs(x = "Share of the identity's knockouts calling the gene", y = "Calls", title = "A  Recurrence of calls") +
  theme_np + theme(strip.text = element_text(size = 7, hjust = 0))

ok[, kind := factor(ifelse(joint, "joint target", "single gene"), c("single gene", "joint target"))]
pB <- ggplot(ok, aes(out_strength_pct, effect_pct, colour = kind)) +
  geom_abline(linetype = 2, colour = ink2, linewidth = .3) +
  geom_point(size = .6, alpha = .5) +
  scale_colour_manual(values = c(col_a, col_b), name = NULL) +
  scale_x_continuous(limits = c(0, 100)) + scale_y_continuous(limits = c(0, 100)) +
  labs(x = "Edges removed, percentile of null", y = "Network moved, percentile of null", title = "B  Network moved vs. edges removed") +
  theme_np + theme(legend.position = "inside", legend.position.inside = c(.22, .88), legend.background = element_rect(fill = "white", colour = NA))

pC <- ggplot(ok, aes(out_strength_pct, hits_null + 1)) +
  geom_hline(yintercept = 101, linetype = 2, colour = ink2, linewidth = .3) +
  geom_point(aes(colour = kind), size = .6, alpha = .5, show.legend = FALSE) +
  scale_colour_manual(values = c(col_a, col_b)) +
  scale_y_log10(breaks = c(1, 11, 101, 1001), labels = c(0, 10, 100, 1000)) +
  labs(x = "Edges removed, percentile of null", y = "Null-calibrated calls", title = "C  Calls per knockout") + theme_np

lab_t <- c("FLT3", "EIF4A1", "DNMT1", "BCL2", "KIT", "CD33", "IL3RA", "CDK8", "MEN1", "MTOR", "FLT3;DNMT1", "CDK8;CDK19")
tm[, kind := factor(ifelse(joint, "joint target", "single gene"), c("single gene", "joint target"))]
fmt_p <- function(p) if (p < 1e-3) sprintf("italic(P)*' = '*%s", sub("e-0?", "%*%10^-", sprintf("%.0e", p))) else sprintf("italic(P)*' = %.3f'", p)
rh <- rk$rho
lab_d <- c(sprintf("'All targets: '*rho*' = %.2f, '*%s", rh$all$estimate, fmt_p(rh$all$p.value)),
           sprintf("'Single genes: '*rho*' = %.2f, '*%s", rh$sg$estimate, fmt_p(rh$sg$p.value)),
           sprintf("'Identity x target pairs (n = %d): '*rho*' = %.2f'", rh$n_pair, rh$pair$estimate))
pD <- ggplot(tm, aes(lg, eff)) +
  geom_smooth(method = "lm", formula = y ~ x, colour = ink2, fill = grid, linewidth = .4, alpha = .8) +
  geom_smooth(data = tm[joint == FALSE], method = "lm", formula = y ~ x, se = FALSE, colour = col_a, linewidth = .35, linetype = 2) +
  geom_point(aes(colour = kind), size = 1) +
  annotate("text", x = min(tm$lg), y = c(101, 95, 89), hjust = 0, vjust = 1, label = lab_d, parse = TRUE, size = 2.1,
           colour = c(ink2, col_a, ink2)) +
  scale_y_continuous(breaks = seq(20, 80, 20)) +
  ggrepel::geom_text_repel(data = tm[target %in% lab_t], aes(label = target, colour = kind), size = 1.9, min.segment.length = 0, segment.size = .2,
                           box.padding = .25, max.overlaps = Inf, seed = 1, show.legend = FALSE) +
  scale_colour_manual(values = c(col_a, col_b), guide = "none") +
  labs(x = expression("scRank rank score, offset-free mean "*log[10]), y = "Network moved, mean percentile", title = "D  Knockout vs. scRank rank score, per target") + theme_np

id_order <- c("B", "Plasma", "T", "CTL", "NK", "earlyEry", "lateEry", as.vector(rbind(pairs$normal, pairs$like)))
t_order <- c(tg[joint == FALSE, target], tg[joint == TRUE, target])
hv <- CJ(cell_type = id_order, target = t_order)[st[, .(cell_type, target, effect_pct)], on = c("cell_type", "target"), effect_pct := i.effect_pct]
hv[, `:=`(cell_type = factor(cell_type, rev(id_order)), target = factor(target, t_order))]
pE <- ggplot(hv, aes(target, cell_type, fill = effect_pct)) +
  geom_tile(colour = "white", linewidth = .3) +
  scale_fill_gradientn(colours = seq_ramp, na.value = "#f0efec", limits = c(0, 100), name = "Network\nmoved,\npercentile") +
  labs(x = NULL, y = NULL, title = "E  Network moved by each knockout, as a percentile of random-gene knockouts") + theme_np +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = .5, size = 5.5), axis.text.y = element_text(size = 6), panel.grid = element_blank())

fig <- (pA | pB) / (pC | pD) / pE + plot_layout(heights = c(1, 1, 1.35))
ggsave("../Fig/fig6_vangalen_knk.pdf", fig, width = 7.1, height = 8.6, device = cairo_pdf)
ggsave("../Fig/fig6_vangalen_knk.png", fig, width = 7.1, height = 8.6, dpi = 300, bg = "white")
close(out)
