# 03_benchmark.R — чи відтворюють публічні референси класів A–E напрямок змін сполуки X?
# Запуск з кореня репозиторію (після 02_build_reference.R):
#   Rscript extras/bonus_reference_benchmark/03_benchmark.R
# Вхід : data/external/lincs_a549_48h/reference_built.rds ; results/compoundX_profile_full.csv (агреговані числа X із репозиторію)
# Вихід: extras/bonus_reference_benchmark/results/{class_benchmark.csv, reference_checks.csv, figures/fig1_*.png, fig2_*.png}
# Лише базовий R. Порівнюємо ЛИШЕ знаки змін (A549 ≠ MDA-MB-231, інше ПЗ і барвники).
#
# Логіка (після незалежного рев'ю):
#  1. Сполука X дає «сигнатуру»: площа клітини ↑, площа ядра ↑, середня інтенсивність ДНК ↓ (EC80).
#  2. Для кожного класу беремо дозу з падінням кількості клітин −40…−5 % (найвища доза у вікні): одна точка на сполуку.
#  3. ГОЛОВНИЙ ТЕСТ: частка членів класу з сигнатурою проти очікуваної в сполук поза класами з ТАКИМ САМИМ падінням
#     кількості клітин (для кожного члена — пул сполук із |Δ кількості| ≤ 4 в.п.). Нуль — точний розподіл
#     Пуассона–біноміальний (без Монте-Карло). Поправка Бонферроні на 5 класів.
#  4. Один поріг для всіх ознак. Головний — лише знак (t = 0): порівнюємо тільки напрямки (інша лінія, інше ПЗ).
#     Чутливість: |z| ≥ 0,5 та |z| ≥ 1 (тоді «плоска» ознака — |z| < t). Результат для B залежить від порогу — див. README.
#  5. Шум DMSO — всередині рядка плашки (градієнт між рядками шумом не вважаємо). DMSO у батчі лише в рядках A, B, F, J.
set.seed(20261219)   # нуль рахується точно; зерно лишено за стилем репозиторію

EXT <- file.path("data", "external", "lincs_a549_48h")
RES <- file.path("extras", "bonus_reference_benchmark", "results")
FIG <- file.path(RES, "figures")
fx  <- file.path("results", "compoundX_profile_full.csv")
if (!file.exists(file.path(EXT, "reference_built.rds"))) stop("Спершу 02_build_reference.R (запуск з кореня репозиторію)")
if (!file.exists(fx)) stop("Немає ", fx, ": запустіть з кореня репозиторію")
dir.create(FIG, recursive = TRUE, showWarnings = FALSE)

d    <- readRDS(file.path(EXT, "reference_built.rds"))
FEAT <- c("cell_area", "nuc_area", "nuc_dna_mean", "nuc_dna_int", "cell_mito_mean")
CLS  <- c("A", "B", "C", "D", "E_mTOR")      # родина для поправки Бонферроні (m = 5)
MFAM <- length(CLS)

# ---------- 1. Напрямок змін X (EC80, % до DMSO) із репозиторного файлу ----------
xp   <- read.csv(fx, stringsAsFactors = FALSE)
xmap <- c(cell_area = "Cells Area wv5", nuc_area = "Nuclei Area wv1", nuc_dna_mean = "Nuclei Intensity wv1",
          nuc_dna_int = "DNA_area_x_meanInt_proxy", cell_mito_mean = "Cells Intensity (Cell) wv5",
          count = "Nuclei Nuclei Count wv1")
xe   <- xp[xp$dose == "EC80", ]
xpct <- setNames(xe$pct[match(xmap, xe$feature)], names(xmap))
stopifnot(!anyNA(xpct))
xdir <- ifelse(xpct >= 5, "up", ifelse(xpct <= -5, "down", "flat"))     # |Δ| < 5 % вважаємо «плоским»
stopifnot(identical(unname(xdir[FEAT]), c("up", "up", "down", "flat", "down")))   # сторож: сигнатура в коді = сигнатура у файлі X
cat("X, EC80, % до DMSO:\n"); print(round(xpct, 2))

# ---------- 2. Шум DMSO у публічних планшетах ----------
dm       <- d[d$Metadata_broad_sample == "DMSO" & !is.na(d$count_pct), ]
sd_all   <- sd(dm$count_pct)
sd_row   <- sqrt(mean(tapply(dm$count_pct, dm$well_row, var)))                                # всередині рядка плашки
sd_prr   <- sqrt(mean(tapply(dm$count_pct, paste(dm$Metadata_Plate_Map_Name, dm$well_row), var), na.rm = TRUE))
row_mean <- tapply(dm$count_pct, dm$well_row, mean)                                           # градієнт між рядками
cat(sprintf("DMSO: SD загальна %.1f %%, всередині рядка %.1f %%, всередині плашка×рядок %.1f %%; середні по рядках %.1f…%.1f %%\n",
            sd_all, sd_row, sd_prr, min(row_mean), max(row_mean)))

# ---------- 3. Бібліотека, вибір дози ----------
lib <- d[d$Metadata_broad_sample != "DMSO" & !d$is_control, ]
pick <- function(df, cnt, lo, hi) {                         # найвища доза у вікні [lo, hi] — одна точка на сполуку
  v <- df[[cnt]]; w <- df[which(v >= lo & v <= hi), ]
  w <- w[order(w$cid, -w$dose_uM), ]
  w[!duplicated(w$cid), ]
}
groups <- function(sel, drop = NULL) {
  g <- list(A = sel[sel$class_core %in% "A", ], B = sel[sel$class_core %in% "B", ],
            C = sel[sel$class_core %in% "C", ], D = sel[sel$class_core %in% "D", ],
            E_mTOR = sel[sel$class_core %in% "E" & sel$moa_E_sub %in% "mTOR", ],
            E_protsyn = sel[sel$class_core %in% "E" & sel$moa_E_sub %in% "protein_synthesis", ])
  if (!is.null(drop)) g$E_mTOR <- g$E_mTOR[!g$E_mTOR$compound %in% drop, ]
  g
}

# ---------- 4. Тести: один поріг t для всіх ознак ----------
tests_for <- function(t) list(
  signature3        = function(g) g$cell_area >= t & g$nuc_area >= t & g$nuc_dna_mean <= -t,    # ГОЛОВНИЙ
  signature4_mito   = function(g) g$cell_area >= t & g$nuc_area >= t & g$nuc_dna_mean <= -t & g$cell_mito_mean <= -t,
  cell_area_up      = function(g) g$cell_area >= t,
  nuc_area_up       = function(g) g$nuc_area >= t,
  nuc_dna_mean_down = function(g) g$nuc_dna_mean <= -t,
  nuc_dna_int_flat  = function(g) abs(g$nuc_dna_int) < t,          # має сенс лише при t > 0
  mito_down         = function(g) g$cell_mito_mean <= -t)
tests_for <- local({ f <- tests_for; function(t) { l <- f(t); if (t <= 0) l$nuc_dna_int_flat <- NULL; l } })

# Розподіл Пуассона–біноміальний: сума незалежних Бернуллі з імовірностями p (точно, динамічне програмування)
pbin <- function(p) { r <- 1; for (q in p) r <- c(r * (1 - q), 0) + c(0, r * q); r }

# Очікувана імовірність сигнатури для кожного члена
exp_prob <- function(g, pool, ind, cnt, tol, method) {
  if (method == "logistic") {                         # гладка залежність від падіння кількості, без вікон
    fit <- glm(ind ~ x, family = binomial, data = data.frame(ind = ind, x = pool[[cnt]]))
    return(as.numeric(predict(fit, newdata = data.frame(x = g[[cnt]]), type = "response")))
  }
  sapply(g[[cnt]], function(cc) {                     # зіставлення за кількістю клітин: |Δ| ≤ tol в.п.
    i <- which(abs(pool[[cnt]] - cc) <= tol)
    if (length(i) < 10) i <- order(abs(pool[[cnt]] - cc))[1:10]   # запасний варіант: 10 найближчих
    mean(ind[i])
  })
}

fmt_p <- function(p) ifelse(is.na(p), "—", ifelse(p < 0.001, "<0,001", sub("\\.", ",", format(round(p, 3), nsmall = 3))))

run_one <- function(r) {
  sel  <- pick(lib, r$cnt, r$lo, r$hi)
  pool <- sel[is.na(sel$class), ]                     # сполуки поза класами (і без сумнівних анотацій)
  G    <- groups(sel, r$drop)
  tf   <- tests_for(r$t)[r$tests]
  out  <- list()
  for (cl in names(G)) {
    g <- G[[cl]]; n <- nrow(g)
    for (tn in names(tf)) {
      f <- tf[[tn]]; ind <- f(pool)
      row <- data.frame(analysis = r$id, selection = r$sel, threshold_z = r$t, tol_pp = r$tol,
                        method = r$method, test = tn, class = cl, n = n, n_hit = NA_integer_, frac_obs = NA_real_,
                        frac_exp_matched = NA_real_, exp_lo = NA_real_, exp_hi = NA_real_, frac_pool_unmatched = mean(ind),
                        p_enrich = NA_real_, p_deplete = NA_real_, p_bonf5_enrich = NA_real_, p_bonf5_deplete = NA_real_,
                        median_count = if (n) median(g[[r$cnt]]) else NA_real_)
      for (ft in FEAT) row[[paste0("median_z_", ft)]] <- if (n) median(g[[ft]]) else NA_real_
      if (n > 0) {
        k <- sum(f(g)); p <- exp_prob(g, pool, ind, r$cnt, r$tol, r$method); pd <- pbin(p); cdf <- cumsum(pd)
        row$n_hit <- k; row$frac_obs <- k / n; row$frac_exp_matched <- mean(p)
        row$exp_lo <- (which(cdf >= 0.025)[1] - 1) / n; row$exp_hi <- (which(cdf >= 0.975)[1] - 1) / n
        row$p_enrich  <- sum(pd[(k + 1):(n + 1)])      # P(K ≥ k) при нулі: «частіше, ніж очікувано»
        row$p_deplete <- sum(pd[1:(k + 1)])            # P(K ≤ k) при нулі: «рідше, ніж очікувано»
        if (tn %in% c("signature3", "signature4_mito") && cl %in% CLS) {
          row$p_bonf5_enrich <- min(1, MFAM * row$p_enrich); row$p_bonf5_deplete <- min(1, MFAM * row$p_deplete)
        }
      }
      row$members <- if (r$id == "primary" && tn == "signature3") paste(sort(g$compound), collapse = ";") else NA_character_
      out[[length(out) + 1]] <- row
    }
  }
  bg <- data.frame(analysis = r$id, selection = r$sel, threshold_z = r$t, tol_pp = r$tol, method = r$method,
                   test = "signature3", class = "background", n = nrow(pool), n_hit = sum(tests_for(r$t)$signature3(pool)))
  bg$frac_obs <- bg$n_hit / bg$n; bg$median_count <- median(pool[[r$cnt]])
  out[[length(out) + 1]] <- bg
  do.call(rbind, lapply(out, function(z) { miss <- setdiff(names(out[[1]]), names(z)); for (m in miss) z[[m]] <- NA; z[names(out[[1]])] }))
}

all2 <- c("signature3", "signature4_mito")
base <- list(sel = "window_-40_-5", cnt = "count_pct", lo = -40, hi = -5, t = 0, tol = 4, method = "matched", tests = all2)
mk   <- function(id, ...) { r <- base; r$id <- id; a <- list(...); for (n in names(a)) r[n] <- list(a[[n]]); r }
runs <- list(
  mk("primary", tests = names(tests_for(0))),
  mk("sens_threshold_0.5",           t = 0.5, tests = names(tests_for(0.5))),
  mk("sens_threshold_1",             t = 1,   tests = names(tests_for(1))),
  mk("sens_window_-25_-5",           sel = "window_-25_-5", lo = -25),
  mk("sens_window_-60_-5",           sel = "window_-60_-5", lo = -60),
  mk("sens_tol_2",                   tol = 2),
  mk("sens_tol_8",                   tol = 8),
  mk("sens_logistic_null",           tol = NA, method = "logistic"),
  mk("sens_E_without_salirasib",     drop = "salirasib"),
  mk("sens_window_-25_-5_threshold_0.5", sel = "window_-25_-5", lo = -25, t = 0.5),
  mk("sens_tol_2_threshold_0.5",     t = 0.5, tol = 2),
  mk("sens_logistic_null_threshold_0.5", t = 0.5, tol = NA, method = "logistic"))
res <- do.call(rbind, lapply(runs, run_one))

# ---------- 5. Вердикт (правило наперед: Бонферроні на 5 класів, поріг 0,05; дивитись рядок analysis == "primary") ----------
verdict <- function(n, pe, pd) {
  if (is.na(n) || n == 0) return("немає членів у дозовому вікні")
  if (!is.na(pd) && pd < 0.05) return("рідше, ніж очікувано (негатив)")
  if (!is.na(pe) && pe < 0.05) return("частіше, ніж очікувано")
  if (n < 8) "відмінності від очікуваного не виявлено (потужність низька, n<8)" else "відмінності від очікуваного не виявлено"
}
res$verdict <- NA_character_
ip <- which(res$test == "signature3" & res$class %in% c(CLS, "E_protsyn"))     # для кожного аналізу; головний — analysis == "primary"
res$verdict[ip] <- mapply(verdict, res$n[ip], res$p_bonf5_enrich[ip], res$p_bonf5_deplete[ip])

num <- sapply(res, is.numeric)
res[num] <- lapply(res[num], function(v) signif(v, 4))
write.csv(res, file.path(RES, "class_benchmark.csv"), row.names = FALSE, na = "")

# ---------- 6. Контрольні числа ----------
prim <- res[res$analysis == "primary", ]
sel1 <- pick(lib, "count_pct", -40, -5); pool1 <- sel1[is.na(sel1$class), ]
sg   <- tests_for(0)$signature3
chk <- rbind(
  data.frame(key = "lincs_compounds_library",   value = length(unique(lib$cid)), note = "без DMSO і контролів планшетів"),
  data.frame(key = "lincs_compound_dose_pairs", value = nrow(lib), note = "сполука × доза (6 доз 0,04–10 мкМ)"),
  data.frame(key = "lincs_plate_controls_excluded_rows", value = sum(d$is_control), note = paste(unique(d$compound[d$is_control]), collapse = "; ")),
  data.frame(key = "lincs_dmso_wells", value = nrow(dm), note = "консенсусні профілі DMSO"),
  data.frame(key = "selected_compounds_window_-40_-5", value = nrow(sel1), note = "одна доза на сполуку"),
  data.frame(key = "background_pool_n", value = nrow(pool1), note = "сполуки поза класами у вікні"),
  data.frame(key = "background_median_count_pct", value = round(median(pool1$count_pct), 1), note = "% до DMSO"),
  data.frame(key = "background_signature_rate_unmatched", value = round(mean(sg(pool1)), 3), note = "лише знак; без зіставлення за кількістю клітин"),
  data.frame(key = paste0("X_EC80_pct_", names(xpct)), value = round(unname(xpct), 2), note = paste0("% до DMSO; напрямок: ", xdir)),
  data.frame(key = "dmso_count_sd_total_pct", value = round(sd_all, 2), note = "SD між усіма DMSO-лунками (включає градієнт рядків)"),
  data.frame(key = "dmso_count_sd_within_row_pct", value = round(sd_row, 2), note = "SD всередині рядка плашки: шум для порівняння з X"),
  data.frame(key = "dmso_count_sd_within_platemap_row_pct", value = round(sd_prr, 2), note = "SD всередині плашка×рядок"),
  data.frame(key = paste0("dmso_row_mean_pct_", names(row_mean)), value = round(unname(row_mean), 1), note = "середня кількість у DMSO по рядку плашки, % до медіани плашки"),
  data.frame(key = "X_count_drop_in_dmso_within_row_sd", value = round(unname(xpct["count"]) / sd_row, 2), note = "падіння кількості клітин X / SD всередині рядка"),
  data.frame(key = "dmso_signature_rate_t0",   value = round(mean(sg(d[d$Metadata_broad_sample == "DMSO", ])), 3), note = "частка DMSO-лунок із сигнатурою (лише знак)"),
  data.frame(key = "dmso_signature_rate_t0.5", value = round(mean(tests_for(0.5)$signature3(d[d$Metadata_broad_sample == "DMSO", ])), 3), note = "те саме, поріг |z| ≥ 0,5"),
  data.frame(key = "dmso_rows_present", value = length(row_mean), note = paste("рядки плашки з DMSO:", paste(names(row_mean), collapse = ", "))))
write.csv(chk, file.path(RES, "reference_checks.csv"), row.names = FALSE)

cat("\n== ГОЛОВНИЙ ТЕСТ (signature3, лише знак, зіставлення ±4 в.п.) ==\n")
pt <- prim[prim$test == "signature3" & prim$class != "background", c("class", "n", "n_hit", "frac_obs", "frac_exp_matched", "frac_pool_unmatched", "p_enrich", "p_deplete", "p_bonf5_enrich", "p_bonf5_deplete", "verdict")]
print(pt, row.names = FALSE)
cat("\n== Чутливість: signature3, p_enrich / p_deplete ==\n")
st <- res[res$test == "signature3" & res$class %in% CLS & res$analysis != "primary", c("analysis", "class", "n", "n_hit", "frac_exp_matched", "p_enrich", "p_deplete")]
print(st, row.names = FALSE)

# ---------- 7. Рисунки (200 dpi) ----------
dev_png <- function(f, w, h) png(file.path(FIG, f), width = w * 200, height = h * 200, res = 200)   # тип пристрою — за замовчуванням платформи
cols <- c(A = "#1b9e77", B = "#d95f02", C = "#7570b3", D = "#e7298a", E_mTOR = "#66a61e")
labs <- c(A = "A  мікротрубочки", B = "B  інгібітори HDAC", C = "C  топоізомерази", D = "D  Aurora / PLK", E_mTOR = "E  mTOR")

# Рисунок 1: спостережено проти очікуваного при тому самому падінні кількості клітин
pr <- prim[prim$test == "signature3" & prim$class %in% CLS, ]; pr <- pr[match(CLS, pr$class), ]
dev_png("fig1_observed_vs_expected.png", 11, 6)
par(mar = c(4.8, 9.5, 5, 15), family = "sans")
y <- rev(seq_along(CLS))
plot(NA, xlim = c(0, 1), ylim = c(0.5, length(CLS) + 0.5), yaxt = "n", xaxt = "n", xlab = "", ylab = "", bty = "n")
axis(1, at = seq(0, 1, 0.2), labels = paste0(seq(0, 100, 20), " %"))
abline(v = seq(0, 1, 0.2), col = "grey93")
segments(pr$exp_lo, y, pr$exp_hi, y, lwd = 11, col = "grey82", lend = 1)
segments(pr$frac_exp_matched, y - 0.22, pr$frac_exp_matched, y + 0.22, lwd = 3, col = "grey40")
points(pr$frac_pool_unmatched, y, pch = 4, col = "grey25", cex = 1.1, lwd = 1.6)
points(pr$frac_obs, y, pch = 19, col = cols[CLS], cex = 2.4)
axis(2, at = y, labels = labs[CLS], las = 1, tick = FALSE, cex.axis = 1.05)
text(1.04, y + 0.12, sprintf("%d з %d", pr$n_hit, pr$n), adj = 0, xpd = NA, font = 2, cex = 1.05)
text(1.04, y - 0.22, sprintf("p (Бонф.): частіше %s, рідше %s", fmt_p(pr$p_bonf5_enrich), fmt_p(pr$p_bonf5_deplete)), adj = 0, xpd = NA, cex = 0.78)
mtext("Частка сполук класу, що повторюють сигнатуру X", side = 1, line = 3.2, cex = 0.95)
mtext("Сигнатура X: площа клітини росте, площа ядра росте, середня інтенсивність ДНК падає (лише знаки)", side = 3, line = 2.6, adj = 0, cex = 1.05, font = 2)
mtext(sprintf("LINCS A549, 48 год; доза з падінням кількості клітин −40…−5 %%. Сіра смуга: очікування (95 %%) для сполук поза класами з тим самим падінням кількості (±4 в.п.).\nКружок: клас. Чорна риска: середнє очікуване. Хрестик: частка серед усіх сполук без зіставлення (старий нуль). Поправка Бонферроні на %d класів.", MFAM),
      side = 3, line = 0.2, adj = 0, cex = 0.72, col = "grey30")
dev.off()

# Рисунок 2: чому потрібне зіставлення за кількістю клітин
dev_png("fig2_background_vs_cellcount.png", 10, 6.5)
par(mar = c(4.8, 4.8, 5, 1.5), family = "sans")
brk <- seq(-40, -5, by = 5); mid <- brk[-1] - 2.5
bin <- cut(pool1$count_pct, brk, include.lowest = TRUE)
bn <- as.vector(table(bin)); bk <- as.vector(tapply(sg(pool1), bin, sum)); bp <- bk / bn
ci <- t(sapply(seq_along(bn), function(i) if (bn[i] > 0) binom.test(bk[i], bn[i])$conf.int else c(NA, NA)))
plot(NA, xlim = c(-41, -4), ylim = c(-0.1, 1.1), xlab = "Зміна кількості клітин у вибраній дозі, % до DMSO", ylab = "Частка сполук із сигнатурою X", yaxt = "n")
axis(2, at = seq(0, 1, 0.2), labels = paste0(seq(0, 100, 20), " %"), las = 1)
rect(xpct["count"] - sd_row, -1, xpct["count"] + sd_row, 2, col = "#00000012", border = NA)
segments(xpct["count"], -0.1, xpct["count"], 1.0, lty = 2, col = "grey30")
text(xpct["count"], 1.085, sprintf("X: %s %%\n(смуга: ±SD шуму DMSO всередині рядка, %s %%)", sub("-", "−", sub("\\.", ",", sprintf("%.1f", xpct["count"]))), sub("\\.", ",", sprintf("%.1f", sd_row))), cex = 0.7, adj = c(0.5, 1), col = "grey25")
segments(mid, ci[, 1], mid, ci[, 2], col = "grey55", lwd = 2)
points(mid, bp, pch = 21, bg = "white", col = "grey25", cex = pmax(1, sqrt(bn) / 3.2), lwd = 1.8)
text(mid, ci[, 1] - 0.045, paste0("n=", bn), cex = 0.62, col = "grey35")
fit <- glm(ind ~ x, family = binomial, data = data.frame(ind = sg(pool1), x = pool1$count_pct))
xx <- seq(-40, -5, length.out = 100); lines(xx, predict(fit, data.frame(x = xx), type = "response"), col = "grey25", lwd = 2)
G1 <- groups(sel1)
for (cl in CLS) { g <- G1[[cl]]; if (!nrow(g)) next; h <- sg(g)
  set.seed(1); points(g$count_pct + runif(nrow(g), -0.4, 0.4), ifelse(h, 1, 0) + ifelse(h, -0.03, 0.03),
                      pch = 19, col = adjustcolor(cols[cl], 0.85), cex = 1.35) }
legend(x = -41, y = 0.43, legend = c(sub("  ", ": ", labs[CLS]), "всі сполуки поза класами (біни 5 в.п.)"), pch = c(rep(19, 5), 21), pt.bg = "white",
       col = c(cols[CLS], "grey25"), bty = "n", cex = 0.78, title = "Точки внизу / вгорі: члени класу без / із сигнатурою")
mtext("Сигнатура X частішає зі спадом кількості клітин навіть поза класами", side = 3, line = 2.7, adj = 0, cex = 1.0, font = 2)
mtext("Тому клас треба порівнювати зі сполуками з такою самою кількістю клітин, а не з усією бібліотекою (крива: логістична регресія по фону).", side = 3, line = 1.1, adj = 0, cex = 0.75, col = "grey30")
dev.off()

cat("\nГотово:", normalizePath(RES), "\n")
