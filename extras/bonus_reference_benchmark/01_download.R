# 01_download.R — ЯВНЕ завантаження публічних даних LINCS Cell Painting (A549, 48 год)
#
# Скрипт НІЧОГО не завантажує без підтвердження. Запуск з кореня репозиторію:
#   Rscript extras/bonus_reference_benchmark/01_download.R          # лише показати, що буде завантажено
#   Rscript extras/bonus_reference_benchmark/01_download.R --yes    # завантажити (~62 МБ)
#   Rscript extras/bonus_reference_benchmark/01_download.R --yes --only=cell_count,samples   # лише малі файли
# (замість --yes можна задати змінну середовища BONUS_DOWNLOAD=yes)
#
# Джерело: github.com/broadinstitute/lincs-cell-painting (дзеркало Cell Painting Gallery
#   cpg0004-lincs, Bray et al. 2017), ліцензія CC0. Файли великі зберігаються в Git LFS,
#   тому для консенсусного профілю береться media.githubusercontent.com.
# Призначення: data/external/lincs_a549_48h/ (каталог data/ уже в .gitignore — у репозиторій не потрапить).
# Кожен файл перевіряється за розміром і md5 (значення зафіксовані нижче).
set.seed(20261219)   # у цьому скрипті випадковості немає; зерно лишено за стилем репозиторію

EXT  <- file.path("data", "external", "lincs_a549_48h")
RAW  <- "https://raw.githubusercontent.com/broadinstitute/lincs-cell-painting/master/"
LFS  <- "https://media.githubusercontent.com/media/broadinstitute/lincs-cell-painting/master/"
files <- data.frame(
  key  = c("consensus", "cell_count", "samples"),
  url  = c(paste0(LFS, "consensus/2016_04_01_a549_48hr_batch1/2016_04_01_a549_48hr_batch1_consensus_median_dmso.csv.gz"),
           paste0(LFS, "profiles/cell_count/2016_04_01_a549_48hr_batch1_metadata_cell_count_summary.tsv.gz"),
           paste0(RAW, "metadata/moa/clue/repurposing_samples_20200324.txt")),
  dest = c("consensus_median_dmso.csv.gz", "cell_count_summary.tsv.gz", "repurposing_samples_20200324.txt"),
  size = c(58833815, 1058707, 2459986),
  md5  = c("cfd02145b5bd1728bb3f693d80a8442d", "0e190960738b925bd3c9d3b7ba8531e2", "44067d6ea0e63c70f51e0469d60232ec"),
  stringsAsFactors = FALSE)

args <- commandArgs(trailingOnly = TRUE)
yes  <- "--yes" %in% args || identical(tolower(Sys.getenv("BONUS_DOWNLOAD")), "yes")
only <- sub("^--only=", "", args[grepl("^--only=", args)])
if (length(only)) {
  only <- strsplit(only, ",")[[1]]
  if (!all(only %in% files$key)) stop("--only: допустимі значення ", paste(files$key, collapse = ", "))
  files <- files[files$key %in% only, ]
}

check <- function(path, size, md5) file.exists(path) && file.size(path) == size && unname(tools::md5sum(path)) == md5

cat("Каталог призначення:", EXT, "\n")
files$present <- mapply(function(d, s, m) check(file.path(EXT, d), s, m), files$dest, files$size, files$md5)
for (i in seq_len(nrow(files)))
  cat(sprintf("  %-34s %7.1f МБ  %s\n", files$dest[i], files$size[i] / 1e6,
              if (files$present[i]) "вже є, md5 збігається" else "потрібно завантажити"))
todo <- files[!files$present, ]
if (!nrow(todo)) { cat("Усе вже на місці. Далі: 02_build_reference.R\n"); quit(save = "no") }

cat(sprintf("\nДо завантаження: %.1f МБ з github.com/broadinstitute/lincs-cell-painting (CC0).\n", sum(todo$size) / 1e6))
if (!yes) {
  cat("Нічого не завантажено. Щоб завантажити, повторіть із --yes (або BONUS_DOWNLOAD=yes).\n")
  quit(save = "no")
}

dir.create(EXT, recursive = TRUE, showWarnings = FALSE)
options(timeout = 900)
for (i in seq_len(nrow(todo))) {
  dest <- file.path(EXT, todo$dest[i]); tmp <- paste0(dest, ".part")
  cat("Завантаження:", todo$dest[i], "...\n")
  ok <- tryCatch(download.file(todo$url[i], tmp, mode = "wb", quiet = TRUE) == 0, error = function(e) { cat("  помилка:", conditionMessage(e), "\n"); FALSE })
  if (!ok || !check(tmp, todo$size[i], todo$md5[i])) {
    if (file.exists(tmp)) file.remove(tmp)
    stop("Файл ", todo$dest[i], " не завантажено або не збігається за розміром/md5 (джерело могло змінитися).")
  }
  file.rename(tmp, dest)
  cat("  ок, md5 збігається\n")
}
cat("Готово. Далі: Rscript extras/bonus_reference_benchmark/02_build_reference.R\n")
