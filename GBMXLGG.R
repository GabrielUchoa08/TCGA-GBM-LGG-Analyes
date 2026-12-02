library(tidyverse)
library(skimr)
library(tableone)

na_txt <- c("NA", "", "Not Reported", "not reported", "unknown", "Unknown")

preparar_coorte <- function(arquivo, coorte) {
  cols_remover <- c(
    # sem informação
    "diagnoses.morphology", "diagnoses.site_of_resection_or_biopsy",
    "diagnoses.synchronous_malignancy",
    # quase só NA
    "diagnoses.prior_malignancy", "demographic.country_of_residence_at_enrollment",
    "treatments.clinical_trial_indicator", "treatments.course_number",
    "treatments.initial_disease_status", "treatments.treatment_outcome",
    # redundantes
    "demographic.days_to_birth", "demographic.age_at_index",
    "diagnoses.icd_10_code", "treatments.treatment_type_administered",
    # administrativas
    "cases.consent_type", "cases.days_to_consent",
    # doses, ciclos, via e local
    "treatments.prescribed_dose", "treatments.prescribed_dose_units",
    "treatments.treatment_dose", "treatments.treatment_dose_units",
    "treatments.number_of_cycles", "treatments.number_of_fractions",
    "treatments.route_of_administration", "treatments.treatment_anatomic_sites"
  )
  
  clinic <- read_csv(arquivo, na = na_txt, show_col_types = FALSE) %>%
    select(-any_of(cols_remover))
  
  
  if (!"diagnoses.days_to_last_follow_up" %in% names(clinic)) {
    clinic$diagnoses.days_to_last_follow_up <- NA_real_
  }
  
  pacientes <- clinic %>%
    select(cases.submitter_id, cases.lost_to_followup,
           starts_with("demographic."), starts_with("diagnoses.")) %>%
    distinct(cases.submitter_id, .keep_all = TRUE) %>%
    mutate(
      coorte        = coorte,
      idade_dx_anos = diagnoses.age_at_diagnosis / 365.25,
      obito         = demographic.vital_status == "Dead",
      
      tempo_dias    = coalesce(demographic.days_to_death,
                               diagnoses.days_to_last_follow_up),
      tempo_meses   = tempo_dias / 30.44
    )
  
  tratamentos <- clinic %>%
    select(cases.submitter_id, starts_with("treatments.")) %>%
    mutate(coorte = coorte, across(everything(), as.character))
  
  list(clinic = clinic, pacientes = pacientes, tratamentos = tratamentos)
}

gbm <- preparar_coorte("clinic_GBM.csv", "GBM")
lgg <- preparar_coorte("clinic_LGG.csv", "LGG")

pacientes_all <- bind_rows(gbm$pacientes, lgg$pacientes)
trat_all      <- bind_rows(gbm$tratamentos, lgg$tratamentos)


pacientes_all %>% count(coorte, name = "n_pacientes")      
trat_all %>% count(coorte, name = "n_linhas")              

ncol(gbm$clinic)   
ncol(lgg$clinic)   
nrow(gbm$pacientes); nrow(lgg$pacientes) 

pacientes_all %>%
  group_by(coorte) %>%
  summarise(across(everything(), ~ round(mean(is.na(.x)) * 100, 1))) %>%
  pivot_longer(-coorte, names_to = "variavel", values_to = "pct_NA") %>%
  pivot_wider(names_from = coorte, values_from = pct_NA) %>%
  arrange(desc(LGG)) %>%
  print(n = Inf)


ggplot(pacientes_all, aes(idade_dx_anos, fill = coorte)) +
  geom_histogram(bins = 30, alpha = 0.7, position = "identity") +
  facet_wrap(~ coorte, ncol = 1) +
  labs(x = "Idade ao diagnóstico (anos)", y = "Pacientes")

ggplot(pacientes_all, aes(coorte, tempo_meses, fill = coorte)) +
  geom_boxplot(na.rm = TRUE) +
  labs(x = NULL, y = "Tempo de acompanhamento (meses)")

pacientes_all <- pacientes_all %>%
  mutate(
    raca = case_when(
      is.na(demographic.race)     ~ NA_character_,
      demographic.race == "white" ~ "branca",
      TRUE                        ~ "não branca"
    )
  )

pacientes_all %>% count(coorte, demographic.race, raca)

pacientes_all %>%
  select(coorte, demographic.sex_at_birth, demographic.vital_status, raca) %>%
  pivot_longer(-coorte, names_to = "variavel", values_to = "categoria") %>%
  mutate(categoria = replace_na(categoria, "NA")) %>%
  count(coorte, variavel, categoria) %>%
  ggplot(aes(n, categoria, fill = coorte)) +
  geom_col(position = "dodge") +
  facet_wrap(~ variavel, scales = "free_y", ncol = 1)


vars <- c("idade_dx_anos", "demographic.sex_at_birth", "demographic.race",
          "demographic.ethnicity", "demographic.vital_status",
          "diagnoses.year_of_diagnosis", "tempo_meses")

tab1 <- CreateTableOne(vars = vars, strata = "coorte",
                       data = pacientes_all, addOverall = TRUE)
print(tab1, nonnormal = "tempo_meses", showAllLevels = TRUE, missing = TRUE)


trat_all %>%
  filter(!is.na(treatments.treatment_type)) %>%
  count(coorte, treatments.treatment_type, sort = TRUE) %>%
  print(n = 30)

trat_all %>%
  filter(!is.na(treatments.submitter_id)) %>%
  count(coorte, cases.submitter_id) %>%
  group_by(coorte) %>%
  summarise(mediana = median(n), maximo = max(n))

# Cramér's V: força da associação entre duas categóricas (0 a 1)
cramer_v <- function(tab) {
  chi <- suppressWarnings(chisq.test(tab, correct = FALSE)$statistic)
  unname(sqrt(chi / (sum(tab) * (min(dim(tab)) - 1))))
}

# Distribuição do tecido dentro de cada coorte
pacientes_all %>%
  count(coorte, diagnoses.tissue_or_organ_of_origin) %>%
  group_by(coorte) %>%
  mutate(pct = round(n / sum(n) * 100, 1)) %>%
  arrange(coorte, desc(n)) %>%
  print(n = Inf)

# Teste e força da associação (Fisher simulado, pois há categorias pequenas)
tab_tec <- table(pacientes_all$diagnoses.tissue_or_organ_of_origin,
                 pacientes_all$coorte)
tab_tec
fisher.test(tab_tec, simulate.p.value = TRUE, B = 10000)
cramer_v(tab_tec)

# Gráfico (proporção dentro da coorte)
pacientes_all %>%
  filter(!is.na(diagnoses.tissue_or_organ_of_origin)) %>%
  count(coorte, diagnoses.tissue_or_organ_of_origin) %>%
  group_by(coorte) %>%
  mutate(pct = n / sum(n) * 100) %>%
  ggplot(aes(pct, diagnoses.tissue_or_organ_of_origin, fill = coorte)) +
  geom_col(position = "dodge") +
  labs(x = "% dos pacientes da coorte", y = NULL)

# Só no LGG: localização e subtipo (mais informativo que o tecido de origem)
lgg_p <- pacientes_all %>% filter(coorte == "LGG")
table(lgg_p$diagnoses.primary_diagnosis, lgg_p$diagnoses.sites_of_involvement)
table(lgg_p$diagnoses.primary_diagnosis, lgg_p$diagnoses.tumor_grade)

trat_pac <- trat_all %>%
  filter(!is.na(treatments.treatment_type)) %>%
  group_by(cases.submitter_id) %>%
  summarise(
    n_tratamentos = n(),
    quimio = any(str_detect(treatments.treatment_type, "Chemotherapy")),
    radio  = any(str_detect(treatments.treatment_type, "Radiation")),
    alvo   = any(str_detect(treatments.treatment_type, "Targeted")),
    .groups = "drop"
  )

pacientes_all <- pacientes_all %>%
  left_join(trat_pac, by = "cases.submitter_id")

# Quem aparece com NA aqui não tem tratamento registrado (≠ não recebeu)
sum(is.na(pacientes_all$quimio))

# % que recebeu cada tipo, por coorte
pacientes_all %>%
  group_by(coorte) %>%
  summarise(across(c(quimio, radio, alvo), ~ round(mean(.x, na.rm = TRUE) * 100, 1)))

# Associação com status vital e com o tipo de câncer
table(pacientes_all$quimio, pacientes_all$demographic.vital_status, pacientes_all$coorte)
table(pacientes_all$radio,  pacientes_all$coorte)
fisher.test(table(pacientes_all$quimio, pacientes_all$coorte))

n_pac <- pacientes_all %>%
  filter(!is.na(quimio)) %>%
  count(coorte, name = "n_pac")

trat_all %>%
  filter(!is.na(treatments.treatment_type)) %>%
  distinct(coorte, cases.submitter_id, treatments.treatment_type) %>%  # 1 por paciente
  count(coorte, treatments.treatment_type, name = "n") %>%
  left_join(n_pac, by = "coorte") %>%
  mutate(pct = n / n_pac * 100) %>%
  ggplot(aes(pct, reorder(treatments.treatment_type, pct), fill = coorte)) +
  geom_col(position = "dodge") +
  labs(x = "% dos pacientes da coorte", y = NULL, fill = "Coorte",
       title = "Pacientes por tipo de tratamento")

