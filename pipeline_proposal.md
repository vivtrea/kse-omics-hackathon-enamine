# Початковий план аналізу (чернетка)

> Архівний документ. Частину рішень свідомо змінено в `main_task.Rmd` — див.
> розділ 0 цього ноутбука («Що і чому змінено»). Таблиця нижче — перелік кроків,
> методів, джерел і ризиків; код у каркасі ілюстративний.

| № | Крок | Метод | Функції | Джерело | Ризик |
|---|---|---|---|---|---|
| 1 | Warm-up, фільтри ознак | дисперсія, CV у DMSO, кореляційний фільтр | `var`, `sd`, `caret::findCorrelation` | завдання, Bray 2016 | `findCorrelation` вилучає ознаку за середньою кореляцією, інше правило, ніж «залишити одну з пари», тому зазначте правило |
| 2 | Нормалізація | z-score і робастний (медіана/MAD) | базові `median`, `mad` (за замовчуванням коефіцієнт 1.4826) | Bray 2016 | MAD по 4 DMSO-лунках нестабільний, додайте нижню межу розкиду |
| 3 | Сила ефекту | RMS z-score, евклідова та косинусна відстань | базові `sqrt(mean(z^2))`, `dist` | завдання | RMS по всіх ознаках розбавляє сигнал, якщо змінюються кілька ознак |
| 4 | Відстань у просторі PC | Махаланобіс зі стисканням коваріації | `prcomp`, `corpcor::cov.shrink`, `mahalanobis` | Nyffeler 2020/2023 | 4 контролі, використовуйте мало PC та стискання |
| 5 | Чи є ефект | mAP-подібна метрика + пермутаційний тест | власна функція (офіційного `copairs` на R немає) | Kalinin 2025 | з 4+4 лунок є лише 70 пермутацій, мінімальне p ≈ 0,014 |
| 6 | Відтворюваність | медіана попарних кореляцій реплік | `cor`, `combn` | завдання | для слабких умов шумить |
| 7 | Залежність від концентрації | порядок метрики за EC20/EC50/EC90, ранжування | `cor(..., method="spearman")`, візуалізація `ggplot2` | EPA-підхід | це 3 номінальні рівні, а не реальні концентрації, тому підгонка BMC (`drc::drm`) не має сенсу, застосуйте лише перевірку монотонності |
| 8 | Вплив щільності клітин | частка дисперсії ознак, що пояснює log(кількість ядер) | `lm`, `broom::glance` | Springer 2025 | у сильних умов кількість і ефект змішані |
| 9 | Які структури змінюються | агрегація |z| за каналом і типом ознаки | `dplyr::group_by`, `tidyr::pivot_longer` | EPA-категорії | залежить від того, як ви розкладете назви ознак |
| 10 | Розрізнення сполук | kNN з перехресною перевіркою, регуляризована логістична регресія | `class::knn.cv`, `glmnet::cv.glmnet` | Caicedo 2017 | сусідні репліки завищують точність, тестуйте також «залишити одну концентрацію» |
| 11 | Візуалізація | кластеризована теплова карта з анотацією, PCA | `ComplexHeatmap`, `pheatmap`, `ggplot2` | Bray 2016 | UMAP на 52 точках нестійкий |
| 12 | Корекція партій | не застосовується | `harmony` (існує, але потребує кількох партій) | Arevalo 2024 | один планшет |

## Каркас коду

```r
library(tidyverse); library(caret); library(corpcor)

# 1. Дані та метадані
df <- read_csv("data/main-task/CP_4T1summary_by_well_raw_data_main_task.csv")

cond_map <- tribble(
  ~Row, ~compound,  ~dose,
  "B", "DMSO",     "ctrl",
  "C", "Piperine", "EC90", "D", "Piperine", "EC50", "E", "Piperine", "EC20",
  "F", "Cmpd1",    "EC90", "G", "Cmpd1",    "EC50", "H", "Cmpd1",    "EC20",
  "I", "Cmpd2",    "EC90", "J", "Cmpd2",    "EC50", "O", "Cmpd2",    "EC20",
  "L", "Cmpd3",    "EC90", "M", "Cmpd3",    "EC50", "N", "Cmpd3",    "EC20"
)
meta <- df %>% select(Row, Column, `WELL LABEL`) %>%
  left_join(cond_map, by = "Row") %>%
  mutate(cond = paste(compound, dose))

X <- df %>% select(where(is.numeric), -Column, -Z, -T) %>% as.matrix()
is_dmso <- meta$compound == "DMSO"
cnt <- df[["Nuclei Nuclei Count wv1"]]

# 2. Крок 1 warm-up: кількість клітин
cells <- meta %>% mutate(n = cnt) %>%
  group_by(cond) %>%
  summarise(mean_n = mean(n), cv = sd(n)/mean(n)*100) %>%
  mutate(pct_dmso = mean_n / mean(cnt[is_dmso]) * 100)

# 3. Крок 2 warm-up: фільтри
X <- X[, apply(X, 2, var) > 0]
cv_dmso <- apply(X[is_dmso, ], 2, function(x) abs(sd(x)/mean(x))*100)
X <- X[, cv_dmso >= 0.1]
drop <- findCorrelation(cor(X), cutoff = 0.95)   # зафіксуйте правило вилучення
if (length(drop)) X <- X[, -drop]
ncol(X)  # зазначити у звіті

# 4. Нормалізація: класична та робастна
z_classic <- scale(X, center = colMeans(X[is_dmso, ]),
                      scale  = apply(X[is_dmso, ], 2, sd))
med <- apply(X[is_dmso, ], 2, median)
s   <- apply(X[is_dmso, ], 2, mad)                 # constant = 1.4826
s   <- pmax(s, quantile(s[s > 0], 0.05))           # нижня межа розкиду
z_rob <- sweep(sweep(X, 2, med, "-"), 2, s, "/")

# 5. Профіль, сила ефекту, відтворюваність
profile <- function(Z) apply(Z, 2, function(v) tapply(v, meta$cond, median)) # cond x feature
strength <- function(P) sqrt(rowMeans(P^2))
repro <- function(Z) sapply(split(seq_len(nrow(Z)), meta$cond), function(i) {
  cm <- cor(t(Z[i, ])); median(cm[lower.tri(cm)])
})

# 6. Махаланобіс у просторі PC зі стисканням (4 DMSO -> мало PC)
pc  <- prcomp(z_rob, center = TRUE, scale. = FALSE)
k   <- 5
S   <- pc$x[, 1:k]
cov_s <- cov.shrink(S[is_dmso, ])                  # стискання
maha  <- mahalanobis(S, colMeans(S[is_dmso, ]), as.matrix(cov_s))
maha_cond <- tapply(sqrt(maha), meta$cond, median)

# 7. mAP-подібна активність з пермутацією
cos_sim <- function(A) { A <- A/sqrt(rowSums(A^2)); A %*% t(A) }
ap_one <- function(sim, pos) {
  o <- order(sim, decreasing = TRUE); y <- pos[o]
  mean((cumsum(y)/seq_along(y))[y])
}
map_activity <- function(Z, idx_c, idx_d) {
  idx <- c(idx_c, idx_d)
  Sm  <- cos_sim(Z[idx, ])
  stat <- function(l) mean(sapply(which(l), function(q)
    ap_one(Sm[q, -q], l[-q])))
  obs <- stat(seq_along(idx) %in% seq_along(idx_c))
  # точний тест: усі choose(8, 4) = 70 призначень міток (а не випадкові
  # перемішування — різних призначень усього 70, решта були б повторами)
  assignments <- combn(length(idx), length(idx_c), simplify = FALSE)
  null <- vapply(assignments, function(a) stat(seq_along(idx) %in% a), numeric(1))
  c(mAP = obs, p = mean(null >= obs))   # спостережене призначення входить у 70
}

# 8. Вплив щільності: яку частку дисперсії ознак пояснює log(кількість ядер)
r2 <- apply(z_rob, 2, function(y) summary(lm(y ~ log(cnt)))$r.squared)
density_driven <- names(r2)[r2 > 0.5]

# 9. Структури: |z| за каналом і типом ознаки
feat_info <- tibble(feature = colnames(z_rob)) %>%
  mutate(channel = str_extract(feature, "wv\\d"),
         object  = word(feature, 1),
         type = case_when(
           str_detect(feature, "Entropy|Energy|Run Length|Non-Uniformity") ~ "texture",
           str_detect(feature, "Area|Perimeter|Elongation|Compactness|Form Factor") ~ "morphology",
           str_detect(feature, "Count") ~ "count",
           TRUE ~ "intensity/other"))
P <- profile(z_rob)
struct <- as_tibble(P, rownames = "cond") %>%
  pivot_longer(-cond, names_to = "feature", values_to = "z") %>%
  left_join(feat_info, by = "feature") %>%
  group_by(cond, channel, type) %>% summarise(mean_abs_z = mean(abs(z)), .groups = "drop")
```

## Нюанси

- **Назви ознак:** у назвах є пробіли (`Nuclei Nuclei Count wv1`). `readr::read_csv` їх зберігає, `read.csv` перетворив би на крапки. Зверніть на це увагу в регулярних виразах.
- **Тип ознаки (п. 9):** регулярні вирази для `type` підібрані за описом у завданні. Перевірте їх на реальних назвах стовпців, бо там можуть бути інші формулювання.
- **Правило для `findCorrelation`:** воно відрізняється від формулювання warm-up, тому зазначте це у звіті, щоб журі не вважало розбіжність помилкою.
- **mAP (п. 7):** це спрощена реалізація ідеї, а не копія `copairs`. У звіті називайте її «mAP-подібною».
- **Крива «концентрація-відповідь»:** три номінальні рівні EC не дозволяють коректно підігнати модель, тому залишено лише перевірку порядку та монотонності.
