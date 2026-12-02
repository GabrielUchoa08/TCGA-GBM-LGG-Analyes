pkgs <- (c("tidyverse", "skimr", "finalfit"))

pkg.check <- lapply(pkgs, FUN = function(x) {
  if (!require(x, character.only = TRUE)) {
    BiocManager::install(x, dependencies = TRUE)
    library(x, character.only = TRUE)
  }
})

rm(pkgs, pkg.check)

library(tidyverse)
library(skimr)
library(finalfit)

# Project: TCGA-GBM e TCGA-LGG (Glioma and Glioblastoma)
# Disease Type: Brain Cancer (Glioma and Glioblastoma)
# getProjectSummary("TCGA-GBM", "TCGA-LGG")

# carregar o arquivo clinical.tsv do GDC portal
clinic_LGG.raw <- read_delim("C:/Users/Gabriel Uchôa/Documents/IC - TCGA/cohort_LGG.tsv", 
                             delim = "\t", escape_double = FALSE, trim_ws = TRUE, na = "\'--")
clinic_GBM.raw <- read_delim("C:/Users/Gabriel Uchôa/Documents/IC - TCGA/cohort_GBM.tsv", 
                             delim = "\t", escape_double = FALSE, trim_ws = TRUE, na = "\'--")

clinic_LGG <- clinic_LGG.raw
clinic_GBM <- clinic_GBM.raw

#checar os dados clinicos
class(clinic_LGG)
class(clinic_GBM)
dim(clinic_LGG)
dim(clinic_GBM)

# funçao para identificar ausencias
verificar_ausencias <- function(data) {
  
# identificar os valores
contar_valores <- function(x) {
    # considera apenas colunas do tipo character ou factor
    if (!is.character(x) && !is.factor(x)) {
      return(c(tracos = 0, texto_NA = 0, vazios = 0))
    }
    
    x <- as.character(x)
    c(tracos = sum(trimws(x) %in% c("-", "–", "—"), na.rm = TRUE),
      texto_NA = sum(toupper(trimws(x)) == "NA", na.rm = TRUE),
      vazios = sum(trimws(x) == "", na.rm = TRUE))
  }
  
# aplicar a função a todas as colunas
resultado <- as.data.frame(
    t(vapply(data, contar_valores, numeric(3))))
  
# adicionar o nome das variáveis
resultado$variavel <- rownames(resultado)
rownames(resultado) <- NULL
  
# reorganizar as colunas
resultado <- resultado[, c("variavel", "tracos", "texto_NA", "vazios")]
  
  return(resultado)
}

verificar_ausencias(clinic_LGG)
verificar_ausencias(clinic_GBM)

verificar_ausencias(clinic_LGG) |>
  filter(tracos > 0 | texto_NA > 0 | vazios > 0)
verificar_ausencias(clinic_GBM) |>
  filter(tracos > 0 | texto_NA > 0 | vazios > 0)

#Pré-processamento dos dados

# remover colunas NA
# colunas somente com NAs
na_count <- colSums(is.na(clinic_LGG))
sum(na_count == nrow(clinic_LGG))

na_count <- colSums(is.na(clinic_GBM))
sum(na_count == nrow(clinic_GBM))

# usando tidyverse
clinic_LGG |>
  summarise(across(everything(), ~ all(is.na(.)))) |>
  rowSums()

clinic_GBM |>
  summarise(across(everything(), ~ all(is.na(.)))) |>
  rowSums()

# NAs nas colunas
na_LGG.summary <- data.frame(
  variable = names(clinic_LGG),
  n_NA = colSums(is.na(clinic_LGG)),
  percent_NA = round(colSums(is.na(clinic_LGG)) / nrow(clinic_LGG) * 100, 2))

na_LGG.summary <- na_LGG.summary |>
  arrange(desc(percent_NA))

# remover cols somente com NAs
clinic_LGG <- clinic_LGG |>
  select(where(~ !all(is.na(.x))))

# colunas removidas
removed_cols_NA_LGG <- setdiff(names(clinic_LGG.raw), names(clinic_LGG))
# removed_cols_NA
dim(clinic_LGG)

# NAs nas colunas
na_GBM.summary <- data.frame(
  variable = names(clinic_GBM),
  n_NA = colSums(is.na(clinic_GBM)),
  percent_NA = round(colSums(is.na(clinic_GBM)) / nrow(clinic_GBM) * 100, 2))

na_GBM.summary <- na_GBM.summary |>
  arrange(desc(percent_NA))

# remover cols somente com NAs
clinic_GBM <- clinic_GBM |>
  select(where(~ !all(is.na(.x))))

# colunas removidas
removed_cols_NA_GBM <- setdiff(names(clinic_GBM.raw), names(clinic_GBM))
# removed_cols_NA
dim(clinic_GBM)

# observaçoes duplicadas
sum(duplicated(clinic_LGG))
sum(duplicated(clinic_GBM))

# remover var unicas
skim(clinic_LGG)

# colunas com apenas um valor distinto (character, logical or numeric)
list_LGG.unique <- clinic_LGG |>
  summarise(across(everything(), ~ n_distinct(.x, na.rm = TRUE))) |>
  select(where(~ .x == 1)) |>
  names()

list_LGG.unique

# remover var unicas
skim(clinic_GBM)

# colunas com apenas um valor distinto (character, logical or numeric)
list_GBM.unique <- clinic_GBM |>
  summarise(across(everything(), ~ n_distinct(.x, na.rm = TRUE))) |>
  select(where(~ .x == 1)) |>
  names()

list_GBM.unique

# remover variáves
clinic_LGG <- clinic_LGG |>
  select(-all_of(list_LGG.unique))

# seleciona colunas onde # valores distintos > 1
clinic_LGG <- clinic_LGG |>
     select(where(~ n_distinct(.x, na.rm = TRUE) > 1))

dim(clinic_LGG)

# remover variáves
clinic_GBM<- clinic_GBM |>
  select(-all_of(list_GBM.unique))

# seleciona colunas onde # valores distintos > 1
clinic_GBM <- clinic_GBM |>
     select(where(~ n_distinct(.x, na.rm = TRUE) > 1))

dim(clinic_GBM)

# remover var com muitos NAs 
# verificar NAs 
clinic_LGG.na <- clinic_LGG |>
  summarise(across(everything(), ~ sum(is.na(.x)))) |>
  pivot_longer(
    everything(),
    names_to = "variavel",
    values_to = "n_NA") |>
  mutate(
    n_total = nrow(clinic_LGG),
    n_validos = n_total - n_NA,
    perc_NA = round(n_NA / n_total * 100, 1),
    perc_validos = round(n_validos / n_total * 100, 1)) |>
  arrange(desc(perc_NA))

head(clinic_LGG.na)

# verificar NAs 
clinic_GBM.na <- clinic_GBM |>
  summarise(across(everything(), ~ sum(is.na(.x)))) |>
  pivot_longer(
    everything(),
    names_to = "variavel",
    values_to = "n_NA") |>
  mutate(
    n_total = nrow(clinic_GBM),
    n_validos = n_total - n_NA,
    perc_NA = round(n_NA / n_total * 100, 1),
    perc_validos = round(n_validos / n_total * 100, 1)) |>
  arrange(desc(perc_NA))

head(clinic_GBM.na)

# checar variaveis e estabeler um ponto de corte
list_LGG.nas <- clinic_LGG |> 
  select(where(~ sum(is.na(.x)) > 145)) |>
  names()

list_LGG.nas

list_GBM.nas <- clinic_GBM |> 
  select(where(~ sum(is.na(.x)) > 145)) |>
  names()

list_GBM.nas

# remover variaveis com mais de 145 NAs 
clinic_LGG <- clinic_LGG |>
  select(where(~ sum(is.na(.x)) < 145))

dim(clinic_LGG)

clinic_GBM <- clinic_GBM |>
  select(where(~ sum(is.na(.x)) < 145))

dim(clinic_GBM)

# Verificar variáveis
# variaveis diagnostico 
grep("primary|diagnosis",
     names(clinic_LGG),
     value = TRUE,
     ignore.case = TRUE)

grep("primary|diagnosis",
     names(clinic_GBM),
     value = TRUE,
     ignore.case = TRUE)

table(clinic_LGG$diagnoses.diagnosis_is_primary_disease, useNA = "ifany")
table(clinic_GBM$diagnoses.diagnosis_is_primary_disease, useNA = "ifany")

# verificnado a classificação do diagnóstico
table(clinic_LGG$diagnoses.classification_of_tumor, useNA = "ifany")
table(clinic_GBM$diagnoses.classification_of_tumor, useNA = "ifany")

# fitrar diagnosticos primarios
clinic_LGG <- clinic_LGG |>
  filter(diagnoses.diagnosis_is_primary_disease == "TRUE")

clinic_GBM <- clinic_GBM |>
  filter(diagnoses.diagnosis_is_primary_disease == "TRUE")

# conferir
table(clinic_LGG$diagnoses.diagnosis_is_primary_disease, useNA = "ifany")
table(clinic_GBM$diagnoses.diagnosis_is_primary_disease, useNA = "ifany")

dim(clinic_LGG)
dim(clinic_GBM)

# filtrar tipos de doença
table(clinic_LGG.raw$cases.disease_type, useNA = "ifany")
table(clinic_GBM$cases.disease_type, useNA = "ifany")

# checar vital_status
table(clinic_LGG$demographic.vital_status, useNA = "ifany")
table(clinic_GBM$demographic.vital_status, useNA = "ifany")

# filtrando valores desconhecidos
clinic_LGG <- clinic_LGG |>
  filter(demographic.vital_status != "Unknown") |>
  droplevels()

dim(clinic_LGG)

clinic_GBM <- clinic_GBM |>
  filter(demographic.vital_status != "Unknown") |>
  droplevels()

dim(clinic_GBM)

# verificando a quantidade de observações por ID
n_distinct(clinic_LGG$cases.submitter_id)
n_distinct(clinic_GBM$cases.submitter_id)

# sumario observaçoes por submitter_id
clinic_LGG |>
  count(cases.submitter_id) |>
  summarise(
    n_casos = n(),
    n_observacoes = sum(n),
    minimo = min(n),
    maximo = max(n),
    media = round(mean(n), 2))

clinic_GBM |>
  count(cases.submitter_id) |>
  summarise(
    n_casos = n(),
    n_observacoes = sum(n),
    minimo = min(n),
    maximo = max(n),
    media = round(mean(n), 2))

# observaçoes por submitter_id
clinic_LGG |>
  group_by(cases.submitter_id) |>
  summarise(n = n(), .groups = "drop") |>
  arrange(desc(n))

clinic_GBM |>
  group_by(cases.submitter_id) |>
  summarise(n = n(), .groups = "drop") |>
  arrange(desc(n))

# valores diferentes em cols por submitter_id
multiples_LGG <- clinic_LGG |>
  group_by(cases.submitter_id) |>
  summarise(across(
    -matches("submitter_id$"),
    ~ n_distinct(.x, na.rm = TRUE)),
    .groups = "drop") 

View(multiples_LGG) 

# valores diferentes em cols por submitter_id
multiples_GBM <- clinic_GBM |>
  group_by(cases.submitter_id) |>
  summarise(across(
    -matches("submitter_id$"),
    ~ n_distinct(.x, na.rm = TRUE)),
    .groups = "drop") 

View(multiples_GBM) 

# Variaveis de estadiamento
clinic_LGG |>
  select_if(is.character) |>
  skim()

# variaveis __id 
list_LGG.id <- grep("_id",
                names(clinic_LGG),
                value = TRUE,
                ignore.case = TRUE)
list_LGG.id 

clinic_GBM |>
  select_if(is.character) |>
  skim()

# variaveis __id 
list_GBM.id <- grep("_id",
                    names(clinic_GBM),
                    value = TRUE,
                    ignore.case = TRUE)
list_GBM.id 

# identificar variaveis _id não informativas (verificar cada uma)
remove_LGG.id <- setdiff(list_LGG.id,
                     c("cases.submitter_id",
                       "treatments.submitter_id"))

# selecionar variaveis _id
clinic_LGG <- clinic_LGG |>
  select(-all_of(remove_LGG.id))

dim(clinic_LGG)

remove_GBM.id <- setdiff(list_GBM.id,
                         c("cases.submitter_id",
                           "treatments.submitter_id"))

# selecionar variaveis _id
clinic_GBM <- clinic_GBM |>
  select(-all_of(remove_GBM.id))

dim(clinic_GBM)


# classificaçao AJCC
clinic_LGG.raw |>
  summarise(
    clinical_NA = sum(is.na(diagnoses.ajcc_clinical_stage)),
    pathologic_NA = sum(is.na(diagnoses.ajcc_pathologic_stage)),
    total = n())

clinic_GBM.raw |>
  summarise(
    clinical_NA = sum(is.na(diagnoses.ajcc_clinical_stage)),
    pathologic_NA = sum(is.na(diagnoses.ajcc_pathologic_stage)),
    total = n())

# identificar variaveis AJCC
list_LGG.ajcc <- grep(
  "ajcc",
  names(clinic_LGG.raw),
  value = TRUE,
  ignore.case = TRUE
)
list_LGG.ajcc

list_GBM.ajcc <- grep(
  "ajcc",
  names(clinic_GBM.raw),
  value = TRUE,
  ignore.case = TRUE
)
list_GBM.ajcc

# identificar variaveis AJCC T, M, N
remove_LGG.ajcc <- setdiff(list_LGG.ajcc,
                       c("diagnoses.ajcc_clinical_stage",
                         "diagnoses.ajcc_pathologic_stage"))

# remover variaveis
clinic_LGG.raw <- clinic_LGG.raw |>
  select(-all_of(remove_LGG.ajcc))

dim(clinic_LGG.raw)

# identificar variaveis AJCC T, M, N
remove_GBM.ajcc <- setdiff(list_GBM.ajcc,
                           c("diagnoses.ajcc_clinical_stage",
                             "diagnoses.ajcc_pathologic_stage"))

# remover variaveis
clinic_GBM.raw <- clinic_GBM.raw |>
  select(-all_of(remove_GBM.ajcc))

dim(clinic_GBM.raw)

# AJUSTE DE DADOS
# ajuste de tipo
clinic_LGG <- clinic_LGG |>
  mutate_if(is.character, as.factor) |>
  mutate(cases.submitter_id = as.character(cases.submitter_id),
         treatments.submitter_id = as.character(treatments.submitter_id)) 

# reorganizar cases.submitter_id
clinic_LGG <- clinic_LGG |>
  relocate(cases.submitter_id)

# checar variáveis com valores únicos, novamente
list_LGG.unique2 <- clinic_LGG |>
  summarise(across(everything(), ~ n_distinct(.x, na.rm = TRUE))) |>
  select(where(~ .x == 1)) |>
  names()

list_LGG.unique2

# ajuste de tipo
clinic_GBM <- clinic_GBM |>
  mutate_if(is.character, as.factor) |>
  mutate(cases.submitter_id = as.character(cases.submitter_id),
         treatments.submitter_id = as.character(treatments.submitter_id)) 

# reorganizar cases.submitter_id
clinic_GBM <- clinic_GBM |>
  relocate(cases.submitter_id)

# checar variáveis com valores únicos, novamente
list_GBM.unique2 <- clinic_GBM |>
  summarise(across(everything(), ~ n_distinct(.x, na.rm = TRUE))) |>
  select(where(~ .x == 1)) |>
  names()

list_GBM.unique2

# remover variáves
clinic_LGG <- clinic_LGG |>
  select(-all_of(list_LGG.unique2))


# verificar categorias vazias e agrupar, caso necessario
clinic_LGG |>
  select_if(is.factor) |>
  skim()

# remover variáves
clinic_GBM <- clinic_GBM |>
  select(-all_of(list_GBM.unique2))

# verificar categorias vazias e agrupar, caso necessario
clinic_GBM |>
  select_if(is.factor) |>
  skim()

summary(clinic_LGG)
summary(clinic_GBM)

dim(clinic_LGG)
dim(clinic_GBM)

#TABELA DESCRITIVA
library(finalfit)

# incluir todas as variaveis
explanatory.all <- clinic_LGG |>
   select(-c(cases.submitter_id, treatments.submitter_id)) |>
   names()

# levels com distribuiçoes estreitas
warnings()

# selecionar Variaveis
explanatory_LGG <- c(
  "demographic.age_at_index",
  "demographic.sex_at_birth",
  "demographic.race",
  "demographic.vital_status",
  "diagnoses.primary_diagnosis",
  #"diagnoses.ajcc_pathologic_stage",
  "diagnoses.tissue_or_organ_of_origin",
  #"diagnoses.prior_malignancy",
  "treatments.treatment_or_therapy",
  "treatments.treatment_type")

# tabela descritiva
tab_LGG.clinic1 <- clinic_LGG|>
  summary_factorlist(
    dependent = NULL,
    explanatory = explanatory_LGG,
    cont = "median",
    na_include = TRUE)

# tab.clinic1

knitr::kable(
  tab_LGG.clinic1,
  row.names = FALSE,
  align = c("l", "l", "r"))

# incluir todas as variaveis
explanatory.all <- clinic_GBM |>
  select(-c(cases.submitter_id, treatments.submitter_id)) |>
  names()

# levels com distribuiçoes estreitas
warnings()

# selecionar Variaveis
explanatory_GBM <- c(
  "demographic.age_at_index",
  "demographic.sex_at_birth",
  "demographic.race",
  "demographic.vital_status",
  "diagnoses.primary_diagnosis",
  #"diagnoses.ajcc_pathologic_stage",
  "diagnoses.tissue_or_organ_of_origin",
  #"diagnoses.prior_malignancy",
  "treatments.treatment_or_therapy",
  "treatments.treatment_type")

# tabela descritiva
tab_GBM.clinic1 <- clinic_GBM |>
  summary_factorlist(
    dependent = NULL,
    explanatory = explanatory_GBM,
    cont = "median",
    na_include = TRUE)

# tab.clinic1

knitr::kable(
  tab_GBM.clinic1,
  row.names = FALSE,
  align = c("l", "l", "r"))

# Tratamentos registrados por paciente
clinic_LGG.treatment <- clinic_LGG |>
  filter(
    !is.na(treatments.treatment_or_therapy) |
      !is.na(treatments.treatment_type)) |>
  distinct(
    cases.submitter_id,
    treatments.treatment_or_therapy,
    treatments.treatment_type)

head(clinic_LGG.treatment)

clinic_GBM.treatment <- clinic_GBM |>
  filter(
    !is.na(treatments.treatment_or_therapy) |
      !is.na(treatments.treatment_type)) |>
  distinct(
    cases.submitter_id,
    treatments.treatment_or_therapy,
    treatments.treatment_type)

head(clinic_GBM.treatment)

# frequencias de treatment_or_therapy
tab_LGG.therapy <- clinic_LGG.treatment |>
  filter(!is.na(treatments.treatment_or_therapy)) |>
  group_by(treatments.treatment_or_therapy) |>
  summarise(
    n = n_distinct(cases.submitter_id),
    .groups = "drop") |>
  mutate(percent = round(n / n_distinct(clinic_LGG$cases.submitter_id) * 100, 1))

tab_LGG.therapy

tab_GBM.therapy <- clinic_GBM.treatment |>
  filter(!is.na(treatments.treatment_or_therapy)) |>
  group_by(treatments.treatment_or_therapy) |>
  summarise(
    n = n_distinct(cases.submitter_id),
    .groups = "drop") |>
  mutate(percent = round(n / n_distinct(clinic_GBM$cases.submitter_id) * 100, 1))

tab_GBM.therapy

# frequencias de treatment_type
tab_LGG.type <- clinic_LGG.treatment |>
  filter(!is.na(treatments.treatment_type)) |>
  group_by(treatments.treatment_type) |>
  summarise(
    n = n_distinct(cases.submitter_id),
    .groups = "drop") |>
  mutate(percent = round(n / n_distinct(clinic_LGG$cases.submitter_id) * 100, 1))

tab_LGG.type

tab_GBM.type <- clinic_GBM.treatment |>
  filter(!is.na(treatments.treatment_type)) |>
  group_by(treatments.treatment_type) |>
  summarise(
    n = n_distinct(cases.submitter_id),
    .groups = "drop") |>
  mutate(percent = round(n / n_distinct(clinic_GBM$cases.submitter_id) * 100, 1))

tab_GBM.type

# SALVANDO ARQUIVO
# se etiver trabalhando com mais de um projeto, identifique o arquivo adequadamente (clinic_uvm.csv) 
write_csv(clinic_LGG, "clinic_LGG.csv")
write_csv(clinic_GBM, "clinic_GBM.csv")

 # sessionInfo()