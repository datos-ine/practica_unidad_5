## Curso de Epidemiología: Nivel Avanzado
### UNIDAD 5: Estudios de Cohorte
### Práctica Regresión de Poisson

# Carga paquetes ----------------------------------------------------------
pacman::p_load(
  glmmTMB,
  easystats,
  gtsummary,
  skimr,
  janitor,
  tidyverse
)


# Cargar datos -------------------------------------------------------------
datos <- read_delim("clean/base_pois_lepto.txt")


# Exploración de datos ----------------------------------------------------
glimpse(datos)

skim(datos)

## Tablas frecuencia
# Año
tabyl(datos, anio) |>
  adorn_pct_formatting()

# Estación
tabyl(datos, estacion) |>
  adorn_pct_formatting()

# Departamento
tabyl(datos, nom_depto) |>
  adorn_pct_formatting()

# Ecorregión
tabyl(datos, ecoregion) |>
  adorn_pct_formatting()

# Grupo etario
tabyl(datos, grupo_edad) |>
  adorn_pct_formatting()


# Limpiar datos ----------------------------------------------------------
datos <- datos |>

  # Variables caracter a factor
  mutate(across(.cols = where(is.character), .fns = ~ as.factor(.x))) |>

  # Año como factor
  mutate(anio_cat = factor(anio)) |>

  # Filtrar año 2016
  filter(between(anio, 2010, 2015)) |>

  # Filtrar datos Chaco Seco
  filter(ecoregion != "Chaco Seco") |>

  # Cambiar nivel de referencia ecorregión
  mutate(ecoregion = fct_relevel(ecoregion, "Pampa", after = 0)) |>

  # Descartar niveles vacíos
  droplevels()


# Modelo saturado sin offset ---------------------------------------------
## Distribución Poisson ----
mod1 <- glmmTMB(
  casos_lepto ~ anio_cat + mes + estacion + ecoregion + grupo_edad,
  family = "poisson",
  data = datos
)

# Salida del modelo
summary(mod1)

# Chequear sobredispersión
check_overdispersion(mod1)

# Chequear exceso de ceros
check_zeroinflation(mod1)

## Selección de variables
drop1(mod1)

# (-) Año
mod1_1 <- update(mod1, ~ . - anio_cat)

# (-) Mes
mod1_2 <- update(mod1, ~ . - mes)

# (-) Estación
mod1_3 <- update(mod1, ~ . - estacion)

# (-) Ecorregión
mod1_4 <- update(mod1, ~ . - ecoregion)

# (-) Grupo etario
mod1_5 <- update(mod1, ~ . - grupo_edad)

## Comparar modelos
compare_performance(
  mod1,
  mod1_1,
  mod1_2,
  mod1_3,
  mod1_4,
  mod1_5,
  metrics = "common",
  rank = TRUE
)

## Selección de variables a partir de mod1_5
drop1(mod1_5)

# (-) Año
mod1_6 <- update(mod1_5, ~ . - anio_cat)

# (-) Mes
mod1_7 <- update(mod1_5, ~ . - mes)

# (-) Estación
mod1_8 <- update(mod1_5, ~ . - estacion)

# (-) Ecorregión
mod1_9 <- update(mod1_5, ~ . - ecoregion)

## Comparar modelos
compare_performance(
  mod1_5,
  mod1_6,
  mod1_7,
  mod1_8,
  mod1_9,
  metrics = "common",
  rank = TRUE
)

## Selección de variables a partir de mod1_9
drop1(mod1_9)

# (-) Año
mod1_10 <- update(mod1_9, ~ . - anio_cat)

# (-) Mes
mod1_11 <- update(mod1_9, ~ . - mes)

# (-) Estación
mod1_12 <- update(mod1_9, ~ . - estacion)

## Comparar modelos
compare_performance(
  mod1_9,
  mod1_10,
  mod1_11,
  mod1_12,
  metrics = "common",
  rank = TRUE
)

## Selección de variables a partir de mod1_11
drop1(mod1_11)

# Tabla coeficientes mejor modelo
tbl_regression(mod1_11, exponentiate = TRUE)

# Chequeo de supuestos
check_model(mod1_11)


# Modelo saturado con año numérico ---------------------------------------
## Distribución Poisson ----
mod2 <- glmmTMB(
  casos_lepto ~ anio + mes + estacion + ecoregion + grupo_edad,
  offset = log(poblacion),
  family = "poisson",
  data = datos
)

# Salida del modelo
summary(mod2)

# Chequear sobredispersión
check_overdispersion(mod2)

# Chequear exceso de ceros
check_zeroinflation(mod2)


## Distribución binomial negativa ----
mod2_nb <- glmmTMB(
  casos_lepto ~ anio + mes + estacion + ecoregion + grupo_edad,
  offset = log(poblacion),
  family = "nbinom2",
  data = datos
)

# Salida del modelo
summary(mod2_nb)

# (-) Mes
mod2_nb_1 <- update(mod2_nb, ~ . - mes)

summary(mod2_nb_1)

# Comparar modelos
compare_performance(mod2, mod2_nb, mod2_nb_1, metrics = "AIC", rank = TRUE)

# Tabla coeficientes
tbl_regression(mod2_nb_1, exponentiate = TRUE)


# Modelo saturado con año categórico -------------------------------------
## Distribución Poisson ----
mod3 <- glmmTMB(
  casos_lepto ~ anio_cat + mes + estacion + ecoregion + grupo_edad,
  offset = log(poblacion),
  family = "poisson",
  data = datos
)

# Salida del modelo
summary(mod3)

# Chequear sobredispersión
check_overdispersion(mod3)

# Chequear exceso de ceros
check_zeroinflation(mod3)


## Distribución binomial negativa ----
mod3_nb <- glmmTMB(
  casos_lepto ~ anio_cat + mes + estacion + ecoregion + grupo_edad,
  offset = log(poblacion),
  family = "nbinom2",
  data = datos
)

# Salida del modelo
summary(mod3_nb)

# (-) Mes
mod3_nb_1 <- update(mod3_nb, ~ . - mes)

summary(mod3_nb_1)

# Comparar modelos
compare_performance(mod3, mod3_nb, mod3_nb_1, metrics = "AIC", rank = TRUE)

# Comparar con modelos año numérico
compare_performance(
  mod2_nb,
  mod2_nb_1,
  mod3_nb,
  mod3_nb_1,
  metrics = "AIC",
  rank = FALSE
)

# Tabla coeficientes
tbl_regression(mod3_nb_1, exponentiate = TRUE)

# Chequeo de supuestos
check_model(mod3_nb_1)


### El cambio en la significancia se da porque losv modelos saturados con offset están
### estimando razón de tasas (IRR) a partir de los riesgos relativos (casos/población),
### mientras que mod1 estima conteos absolutos de casos, asumiendo riesgos equivalentes.

### Por qué cambian sobredispersión y significancia:
### Con offset → El modelo es más parsimonioso y refleja verdaderamente diferencias
### de riesgo. Covariables que modifican tasas se ven más claramente.

### Sin offset → Las covariables pueden parecer significativas sólo porque se asocian al
### tamaño de la población (efecto confusor).

### Ya que las diferencias poblacionales se incluyen en el offset de los modelos mod1 y
### mod2, no es necesario incluir la variable "nom_depto" como efecto fijo, ya que posee
### muchos niveles y algunos de ellos con bajo número de observaciones.
### Una alternativa sería ajustar un modelo con "nom_depto" como efecto aleatorio
mod3_nb_random <- glmmTMB(
  casos_lepto ~ anio_cat + estacion + ecoregion + grupo_edad + (1 | nom_depto),
  offset = log(poblacion),
  family = "nbinom2",
  data = datos
)

summary(mod3_nb_random)

### El modelo da AIC cero porque existen departamentos con pocas observaciones
### lo cual afecta la convergencia del modelo y no permite estimar correctamente
### el efecto aleatorio.
