# 02_build_reference.R — еталонні профілі з публічного LINCS Cell Painting (A549, 48 год)
# Запуск з кореня репозиторію (після 01_download.R --yes):
#   Rscript extras/bonus_reference_benchmark/02_build_reference.R
# Вхід : data/external/lincs_a549_48h/{consensus_median_dmso.csv.gz, cell_count_summary.tsv.gz, repurposing_samples_20200324.txt}
# Вихід: data/external/lincs_a549_48h/reference_built.rds (проміжний файл, у git не потрапляє)
# Лише базовий R. Дані організаторів (X) тут не використовуються.
set.seed(20261219)   # випадковості в цьому скрипті немає; зерно лишено за стилем репозиторію

EXT    <- file.path("data", "external", "lincs_a549_48h")
f_cons <- file.path(EXT, "consensus_median_dmso.csv.gz")
f_cc   <- file.path(EXT, "cell_count_summary.tsv.gz")
f_smp  <- file.path(EXT, "repurposing_samples_20200324.txt")
miss <- c(f_cons, f_cc, f_smp)[!file.exists(c(f_cons, f_cc, f_smp))]
if (length(miss)) stop("Немає файлів:\n  ", paste(miss, collapse = "\n  "),
                       "\nСпершу: Rscript extras/bonus_reference_benchmark/01_download.R --yes (з кореня репозиторію)")

# ---- 1. Ознаки: CellProfiler (LINCS) ↔ IN Carta (X) ----
feat <- c(cell_area = "Cells_AreaShape_Area", nuc_area = "Nuclei_AreaShape_Area",
          nuc_dna_mean = "Nuclei_Intensity_MeanIntensity_DNA",
          nuc_dna_int = "Nuclei_Intensity_IntegratedIntensity_DNA",
          cell_mito_mean = "Cells_Intensity_MeanIntensity_Mito")
hdr  <- strsplit(readLines(gzfile(f_cons), n = 1), ",")[[1]]
keep <- c("Metadata_Plate_Map_Name", "Metadata_broad_sample", "Metadata_pert_well",
          "Metadata_mmoles_per_liter", "Metadata_dose_recode", "Metadata_moa", feat)
d <- read.csv(gzfile(f_cons), colClasses = ifelse(hdr %in% keep, NA, "NULL"), stringsAsFactors = FALSE)
names(d)[match(feat, names(d))] <- names(feat)
# Стовпець називається «mmoles_per_liter», але містить мкМ (максимум 10) — перейменовуємо, щоб не плутати.
names(d)[names(d) == "Metadata_mmoles_per_liter"] <- "dose_uM"
d$well_row <- sub("[0-9]+$", "", d$Metadata_pert_well)
d$well_col <- as.integer(sub("^[A-Z]+", "", d$Metadata_pert_well))

# ---- 2. Кількість клітин: % до медіани DMSO тієї ж плашки, потім медіана по плашках-репліках ----
cc <- read.csv(gzfile(f_cc), stringsAsFactors = FALSE)   # файл із розширенням .tsv, але розділювач — кома
cc$is_dmso <- cc$broad_sample == "" | is.na(cc$broad_sample)
dm_med <- tapply(cc$cell_count[cc$is_dmso], cc$Metadata_Plate[cc$is_dmso], median)
cc$count_pct <- 100 * (cc$cell_count / dm_med[cc$Metadata_Plate] - 1)
cc$key <- paste(cc$plate_map_name, cc$well_position)
d$key  <- paste(d$Metadata_Plate_Map_Name, d$Metadata_pert_well)
d$count_pct <- as.numeric(tapply(cc$count_pct, cc$key, median)[d$key])
d$n_plates  <- as.integer(tapply(cc$count_pct, cc$key, length)[d$key])
d$key <- NULL
cat("Рядків без кількості клітин:", sum(is.na(d$count_pct)), "з", nrow(d), "\n")

# ---- 3. Назви сполук (Drug Repurposing Hub) ----
s <- read.delim(f_smp, comment.char = "!", stringsAsFactors = FALSE)
map <- rbind(data.frame(id = substr(s$broad_id, 1, 13), nm = s$pert_iname),
             do.call(rbind, lapply(seq_len(nrow(s)), function(i) {
               dep <- strsplit(s$deprecated_broad_id[i], "\\|")[[1]]
               if (length(dep) == 0 || all(dep == "")) NULL else data.frame(id = substr(dep, 1, 13), nm = s$pert_iname[i])
             })))
map <- map[!duplicated(map$id), ]
is_dmso <- d$Metadata_broad_sample == "DMSO"
d$cid <- substr(d$Metadata_broad_sample, 1, 13)
d$compound <- map$nm[match(d$cid, map$id)]
d$compound[is_dmso] <- "DMSO"
d$compound[is.na(d$compound)] <- d$cid[is.na(d$compound)]      # без імені — лишаємо BRD-ідентифікатор
d$cid[is_dmso] <- paste0("DMSO_", d$Metadata_Plate_Map_Name, "_", d$Metadata_pert_well)[is_dmso]

# ---- 4. Контролі планшетів ----
# У батчі є сполуки, що повторюються на кожній плашці (bortezomib, MG-132): рядків у них більше, ніж доз.
# Це не бібліотечні сполуки — виключаємо явно (раніше їх відсікало лише вікно кількості клітин).
n_rows <- table(d$cid[!is_dmso]); n_dose <- as.integer(names(which.max(table(n_rows))))   # типово 6 доз
ctrl <- names(n_rows)[n_rows > n_dose]
d$is_control <- d$cid %in% ctrl
cat("Доз на сполуку (мода):", n_dose, "| контролі планшетів:", paste(unique(d$compound[d$is_control]), collapse = ", "),
    "(", sum(d$is_control), "рядків )\n")

# ---- 5. Класи: правило на рядку MoA (стовпець Metadata_moa консенсусного файлу — анотація Drug Repurposing Hub) ----
m <- tolower(ifelse(is.na(d$Metadata_moa), "", d$Metadata_moa))
rule <- list(A = "tubulin|microtubule", B = "hdac inhibitor", C = "topoisomerase inhibitor",
             D = "aurora kinase inhibitor|plk inhibitor", E = "mtor inhibitor|protein synthesis inhibitor")
d$class <- NA_character_
for (k in names(rule)) { hit <- grepl(rule[[k]], m); d$class[hit & is.na(d$class)] <- k }
d$n_class_hits <- rowSums(sapply(names(rule), function(k) grepl(rule[[k]], m)))
# Сполуки, анотація яких біологічно сумнівна для людських клітин. Список зафіксовано ДО бенчмарку.
flag_terms <- c("cinoxacin", "enoxacin", "pazufloxacin",              # бактеріальні хінолони (C)
                "dimesna",                                             # уропротектор (A)
                "erythromycin-ethylsuccinate",                         # бактеріальний макролід (E)
                "mercaptopurine", "phenylacetylglutamine",             # пуриновий антагоніст / метаболіт (E)
                "valproic-acid", "phenylbutyrate",                     # слабкі мМ-інгібітори HDAC (B)
                "clindamycin", "retapamulin", "clofoctol",             # антибактеріальні «інгібітори синтезу білка» (E)
                "secnidazole")                                         # антипротозойний нітроімідазол (A)
d$flagged    <- d$compound %in% flag_terms
d$class_core <- ifelse(d$flagged, NA, d$class)
d$moa_E_sub  <- ifelse(d$class %in% "E", ifelse(grepl("mtor", m), "mTOR", "protein_synthesis"), NA)

saveRDS(d, file.path(EXT, "reference_built.rds"))

lib <- d[!is_dmso & !d$is_control, ]
cat("\nБібліотека (без DMSO і контролів): ", length(unique(lib$cid)), "сполук,", nrow(lib), "пар сполука-доза;",
    "DMSO-лунок:", sum(is_dmso), "\n")
u <- unique(lib[!is.na(lib$class), c("cid", "class", "flagged", "n_class_hits")])
cat("Сполук у класах (рядки — клас, стовпці — чи позначено сумнівною анотацією):\n"); print(table(u$class, u$flagged))
cat("Сполук, що потрапили у >1 клас:", sum(u$n_class_hits > 1), "\n")
cat("Збережено:", file.path(EXT, "reference_built.rds"), "\nДалі: Rscript extras/bonus_reference_benchmark/03_benchmark.R\n")
