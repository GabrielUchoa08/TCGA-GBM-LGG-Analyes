pkgs <- (c("tidyverse", "skimr", "corrplot", "finalfit", "tableone"))

pkg.check <- lapply(pkgs, FUN = function(x) {
  if (!require(x, character.only = TRUE)) {
    BiocManager::install(x, dependencies = TRUE)
    library(x, character.only = TRUE)
  }
})

rm(pkgs, pkg.check)

library(tidyverse)
library(skimr)
library(corrplot)

clinic_LGG.raw <- read_delim("C:/Users/Gabriel Uchôa/Documents/IC - TCGA/cohort_LGG.tsv", 
                         delim = "\t", escape_double = FALSE, trim_ws = TRUE, na = "\'--")
clinic_GBM.raw <- read_delim("C:/Users/Gabriel Uchôa/Documents/IC - TCGA/cohort_GBM.tsv", 
                             delim = "\t", escape_double = FALSE, trim_ws = TRUE, na = "\'--")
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

verificar_ausencias(clinic_GBM.raw)
verificar_ausencias(clinic_LGG.raw)

# colunas somente com NAs
na_count <- colSums(is.na(clinic_GBM.raw))
sum(na_count == nrow(clinic_GBM.raw))

na_count <- colSums(is.na(clinic_LGG.raw))
sum(na_count == nrow(clinic_LGG.raw))

# usando tidyverse
 clinic_GBM.raw |>
   summarise(across(everything(), ~ all(is.na(.)))) |>
   rowSums()

# NAs nas colunas
na.summary <- data.frame(
  variable = names(clinic_GBM.raw),
  n_NA = colSums(is.na(clinic_GBM.raw)),
  percent_NA = round(colSums(is.na(clinic_GBM.raw)) / nrow(clinic_GBM.raw) * 100, 2))

na.summary <- na.summary |>
  arrange(desc(percent_NA))

# função remover cols somente com NAs (nao outras notaçoes!)
remove_na_cols <- function(data) {
  data |>
    select(where(~ !all(is.na(.x))))
}

clinic_GBM.raw <- remove_na_cols(clinic_GBM.raw)

# colunas removidas
removed_cols <- setdiff(names(clinic_GBM.raw), names(clinic_GBM.raw))

# removed_cols
dim(clinic_GBM.raw)

# usando tidyverse
clinic_LGG.raw |>
  summarise(across(everything(), ~ all(is.na(.)))) |>
  rowSums()

# NAs nas colunas
na.summary <- data.frame(
  variable = names(clinic_LGG.raw),
  n_NA = colSums(is.na(clinic_LGG.raw)),
  percent_NA = round(colSums(is.na(clinic_LGG.raw)) / nrow(clinic_LGG.raw) * 100, 2))

na.summary <- na.summary |>
  arrange(desc(percent_NA))

# função remover cols somente com NAs (nao outras notaçoes!)
remove_na_cols <- function(data) {
  data |>
    select(where(~ !all(is.na(.x))))
}

clinic_LGG.raw <- remove_na_cols(clinic_LGG.raw)

# colunas removidas
removed_cols <- setdiff(names(clinic_LGG.raw), names(clinic_LGG.raw))

# removed_cols
dim(clinic_LGG.raw)

# variaveis diagnostico 
grep("primary|diagnosis",
     names(clinic_GBM.raw),
     value = TRUE,
     ignore.case = TRUE)

grep("primary|diagnosis",
     names(clinic_LGG.raw),
     value = TRUE,
     ignore.case = TRUE)

table(clinic_GBM.raw$diagnoses.diagnosis_is_primary_disease, useNA = "ifany")
table(clinic_LGG.raw$diagnoses.diagnosis_is_primary_disease, useNA = "ifany")

table(clinic_GBM.raw$diagnoses.classification_of_tumor, useNA = "ifany")
table(clinic_LGG.raw$diagnoses.classification_of_tumor, useNA = "ifany")

# fitrar diagnosticos primarios
clinic_GBM.raw <- clinic_GBM.raw |>
  filter(diagnoses.diagnosis_is_primary_disease == "TRUE")

# conferir
table(clinic_GBM.raw$diagnoses.diagnosis_is_primary_disease, useNA = "ifany")

# fitrar diagnosticos primarios
clinic_LGG.raw <- clinic_LGG.raw |>
  filter(diagnoses.diagnosis_is_primary_disease == "TRUE")

# conferir
table(clinic_LGG.raw$diagnoses.diagnosis_is_primary_disease, useNA = "ifany")
  
dim(clinic_GBM.raw)
dim(clinic_LGG.raw)

# filtrar tipos de doença
table(clinic_GBM.raw$cases.disease_type, useNA = "ifany")
table(clinic_LGG.raw$cases.disease_type, useNA = "ifany")


# sumario observaçoes por submitter_id
clinic_GBM.raw |>
  count(cases.submitter_id) |>
  summarise(
    n_casos = n(),
    n_observacoes = sum(n),
    minimo = min(n),
    maximo = max(n),
    media = round(mean(n), 2))
# sumario observaçoes por submitter_id
clinic_LGG.raw |>
  count(cases.submitter_id) |>
  summarise(
    n_casos = n(),
    n_observacoes = sum(n),
    minimo = min(n),
    maximo = max(n),
    media = round(mean(n), 2))

# observaçoes por submitter_id
clinic_GBM.raw |>
  group_by(cases.submitter_id) |>
  summarise(n = n(), .groups = "drop") |>
  arrange(desc(n))

# observaçoes por submitter_id
clinic_LGG.raw |>
  group_by(cases.submitter_id) |>
  summarise(n = n(), .groups = "drop") |>
  arrange(desc(n))

# utilizando R Base
# clinic |>
#   count(cases.submitter_id, sort = TRUE) |>
#   print(n = 20)

# valores diferentes em cols por submitter_id
multiples_GBM <- clinic_GBM.raw |>
  group_by(cases.submitter_id) |>
  summarise(across(
    -matches("submitter_id$"),
    ~ n_distinct(.x, na.rm = TRUE)),
    .groups = "drop")

View(multiples_GBM)

# valores diferentes em cols por submitter_id
multiples_LGG <- clinic_GBM.raw |>
  group_by(cases.submitter_id) |>
  summarise(across(
    -matches("submitter_id$"),
    ~ n_distinct(.x, na.rm = TRUE)),
    .groups = "drop")

View(multiples_LGG)

# colunas com apenas um valor distinto (character, logical or numeric)
list.unique_GBM <- clinic_GBM.raw |>
  summarise(across(everything(), ~ n_distinct(.x, na.rm = TRUE))) |>
  select(where(~ .x == 1)) |>
  names()

list.unique_GBM

# colunas com apenas um valor distinto (character, logical or numeric)
list.unique_LGG <- clinic_LGG.raw |>
  summarise(across(everything(), ~ n_distinct(.x, na.rm = TRUE))) |>
  select(where(~ .x == 1)) |>
  names()

list.unique_LGG

# remover colunas
clinic_GBM.raw <- clinic_GBM.raw |>
  select(-all_of(list.unique))

# seleciona colunas onde # valores distintos > 1
# clinic <- clinic |>
#    select(where(~ n_distinct(.x, na.rm = TRUE) > 1))

dim(clinic_GBM.raw)

# remover colunas
clinic_LGG.raw <- clinic_LGG.raw |>
  select(-all_of(list.unique))

# seleciona colunas onde # valores distintos > 1
# clinic <- clinic |>
#    select(where(~ n_distinct(.x, na.rm = TRUE) > 1))

dim(clinic_LGG.raw)

# clinic |>
#   select_if(is.character) |>
#   skim()

# variaveis __id 
list_GBM.id <- grep("_id",
                names(clinic_GBM.raw),
                value = TRUE,
                ignore.case = TRUE)
list_GBM.id 

list_LGG.id <- grep("_id",
                    names(clinic_LGG.raw),
                    value = TRUE,
                    ignore.case = TRUE)
list_LGG.id 

# identificar variaveis _id não informativas (verificar cada uma)
remove_GBM.id <- setdiff(list_GBM.id,
                     c("cases.submitter_id",
                       "treatments.submitter_id"))

# selecionar variaveis _id
clinic_GBM.raw <- clinic_GBM.raw |>
  select(-all_of(remove.id))

dim(clinic_GBM.raw)

# identificar variaveis _id não informativas (verificar cada uma)
remove_LGG.id <- setdiff(list_LGG.id,
                         c("cases.submitter_id",
                           "treatments.submitter_id"))

# selecionar variaveis _id
clinic_LGG.raw <- clinic_LGG.raw |>
  select(-all_of(remove.id))

dim(clinic_LGG.raw)

# identificar variaveis AJCC
list.ajcc <- grep(
  "ajcc",
  names(clinic),
  value = TRUE,
  ignore.case = TRUE
)

# Numerical variables
clinic_GBM.raw |>
  select_if(is.numeric) |>
  skim()

# Numerical variables
clinic_LGG.raw |>
  select_if(is.numeric) |>
  skim()

# manter variaveis com mais de 33 observações validas e mais de um valor distinto 
# ponto de corte arbitrario, a partir do resultado acima
clinic_GBM <- clinic_GBM.raw |>
  select(where(~ sum(!is.na(.x)) > 33 && n_distinct(.x, na.rm = TRUE) > 1))

dim(clinic_GBM)

clinic_LGG <- clinic_LGG.raw |>
  select(where(~ sum(!is.na(.x)) > 33 && n_distinct(.x, na.rm = TRUE) > 1))

dim(clinic_LGG)

clinic.numeric <- clinic |>
  select(where(is.numeric)) 

# verificar valores validos
clinic_GBM.numeric <- clinic_GBM |>
  select(where(is.numeric)) 

clinic_GBM.numeric |>
  summarise(across(everything(), ~ sum(!is.na(.x)))) |>
  pivot_longer(
    everything(),
    names_to = "variavel",
    values_to = "n_validos") |>
  arrange(n_validos)

# verificar valores validos
clinic_LGG.numeric <- clinic_LGG |>
  select(where(is.numeric)) 

clinic_LGG.numeric |>
  summarise(across(everything(), ~ sum(!is.na(.x)))) |>
  pivot_longer(
    everything(),
    names_to = "variavel",
    values_to = "n_validos") |>
  arrange(n_validos)

# manter variaveis com mais de 33 observações validas e mais de um valor distinto 
# ponto de corte arbitrario, a partir do resultado acima
clinic_GBM <- clinic_GBM |>
  select(where(~ sum(!is.na(.x)) > 33 && n_distinct(.x, na.rm = TRUE) > 1))

dim(clinic_GBM)

# manter variaveis com mais de 33 observações validas e mais de um valor distinto 
# ponto de corte arbitrario, a partir do resultado acima
clinic_LGG <- clinic_LGG |>
  select(where(~ sum(!is.na(.x)) > 33 && n_distinct(.x, na.rm = TRUE) > 1))

dim(clinic_LGG)


# Calcular correlações
cor_matrix_GBM <- cor(
  clinic_GBM.numeric,
  use = "pairwise.complete.obs",
  method = "pearson"
)

# Calcular correlações
cor_matrix_LGG <- cor(
  clinic_LGG.numeric,
  use = "pairwise.complete.obs",
  method = "pearson"
)

#limpando os dados para trabalhar com a matriz de correlação
sum(is.na(cor_matrix_GBM))
vars_com_na_GBM <- rownames(cor_matrix_GBM)[rowSums(is.na(cor_matrix_GBM)) > 0]
vars_com_na_GBM

cor_limpa_GBM <- cor_matrix_GBM
while (anyNA(cor_limpa_GBM)) {
  pior <- which.max(rowSums(is.na(cor_limpa_GBM)))
  cor_limpa_GBM <- cor_limpa_GBM[-pior, -pior, drop = FALSE]
}

# Conferir o que foi removido
dim(cor_limpa_GBM)
setdiff(rownames(cor_matrix_GBM), rownames(cor_limpa_GBM))

#criando a matriz de correlação
corrplot::corrplot(
  cor_limpa_GBM,
  method = "color",
  type = "upper",
  order = "hclust",
  addCoef.col = "black",
  number.cex = 0.7,
  tl.col = "black",
  tl.srt = 45,
  diag = FALSE
)

#limpando os dados para trabalhar com a matriz de correlação
sum(is.na(cor_matrix_LGG))
vars_com_na_LGG <- rownames(cor_matrix_LGG)[rowSums(is.na(cor_matrix_LGG)) > 0]
vars_com_na_LGG

cor_limpa_LGG <- cor_matrix_LGG
while (anyNA(cor_limpa_LGG)) {
  pior <- which.max(rowSums(is.na(cor_limpa_LGG)))
  cor_limpa_LGG <- cor_limpa_LGG[-pior, -pior, drop = FALSE]
}

# Conferir o que foi removido
dim(cor_limpa_LGG)
setdiff(rownames(cor_matrix_LGG), rownames(cor_limpa_LGG))

corrplot::corrplot(
  cor_limpa_LGG,
  method = "color",
  type = "upper",
  order = "hclust",
  addCoef.col = "black",
  number.cex = 0.7,
  tl.col = "black",
  tl.srt = 45,
  diag = FALSE
)


calcular_cor_GBM <- function(data, min_n = 33) {
  
  # selecionar variaveis com dados suficientes
  data <- data |>
    select(where(is.numeric)) |>
    select(where(~ sum(!is.na(.x)) >= min_n &
                   n_distinct(.x, na.rm = TRUE) > 1))
  
  if (ncol(data) < 2) {
    message("Menos de duas variáveis disponíveis.")
    return(NULL)
  }
  
  # matriz de dados
  x <- as.matrix(data)
  
  # numero de observaçoes completas para cada par
  n_matrix <- crossprod(1L * !is.na(x))
  
  # matriz de correlaçao
  cor_limpa_GBM <- suppressWarnings(
    cor(
      x,
      use = "pairwise.complete.obs",
      method = "pearson"
    )
  )
  
  # excluir correlaçoes com menos de 33 observaçoes
  cor_limpa_GBM[n_matrix < min_n] <- NA_real_
  list(correlacao = cor_limpa_GBM, n_observacoes = n_matrix)
}


# Aplicar para variaveis demograficas e diagnosticas
clinic_GBM.demographic <- clinic_GBM |>
  select(where(is.numeric), -starts_with("treatments."))

names(clinic_GBM.demographic)


calcular_cor_LGG <- function(data, min_n = 33) {
  
  # selecionar variaveis com dados suficientes
  data <- data |>
    select(where(is.numeric)) |>
    select(where(~ sum(!is.na(.x)) >= min_n &
                   n_distinct(.x, na.rm = TRUE) > 1))
  
  if (ncol(data) < 2) {
    message("Menos de duas variáveis disponíveis.")
    return(NULL)
  }
  
  # matriz de dados
  x <- as.matrix(data)
  
  # numero de observaçoes completas para cada par
  n_matrix <- crossprod(1L * !is.na(x))
  
  # matriz de correlaçao
  cor_limpa_LGG <- suppressWarnings(
    cor(
      x,
      use = "pairwise.complete.obs",
      method = "pearson"
    )
  )
  
  # excluir correlaçoes com menos de 33 observaçoes
  cor_limpa_LGG[n_matrix < min_n] <- NA_real_
  list(correlacao = cor_limpa_LGG, n_observacoes = n_matrix)
}


# Aplicar para variaveis demograficas e diagnosticas
clinic_LGG.demographic <- clinic_GBM |>
  select(where(is.numeric), -starts_with("treatments."))

names(clinic_LGG.demographic)

resultado_GBM.demographic <- calcular_cor_GBM(clinic_GBM.demographic)

corrplot(
  resultado_GBM.demographic$correlacao,
  method = "color",
  type = "upper",
  order = "original",
  addCoef.col = "black",
  number.cex = 0.7,
  tl.col = "black",
  tl.srt = 45,
  diag = FALSE,
  na.label = " ",
  title = "Variáveis demográficas e diagnósticas (GBM)",
  mar = c(0, 0, 2, 0))

resultado_LGG.demographic <- calcular_cor_LGG(clinic_LGG.demographic)

corrplot(
  resultado_LGG.demographic$correlacao,
  method = "color",
  type = "upper",
  order = "original",
  addCoef.col = "black",
  number.cex = 0.7,
  tl.col = "black",
  tl.srt = 45,
  diag = FALSE,
  na.label = " ",
  title = "Variáveis demográficas e diagnósticas (LGG)",
  mar = c(0, 0, 2, 0))

# ajuste de tipo
clinic_GBM <- clinic_GBM |>
  mutate_if(is.character, as.factor) |>
  mutate(cases.submitter_id = as.character(cases.submitter_id)) 

# ajuste de tipo
clinic_LGG <- clinic_LGG |>
  mutate_if(is.character, as.factor) |>
  mutate(cases.submitter_id = as.character(cases.submitter_id)) 

# alternativamente, identifique o arquivo com o nome do projeto (clinic_uvm.csv) 
write_csv(clinic_GBM, "clinic_GBM.csv")

sessionInfo()

# alternativamente, identifique o arquivo com o nome do projeto (clinic_uvm.csv) 
write_csv(clinic_LGG, "clinic_LGG.csv")

sessionInfo()
