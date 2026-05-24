# CURSO: Bioestadística con R
# PROYECTO: Evaluación de marcadores moleculares para DNA barcoding
# y reconstrucción filogenética de especies forestales amenazadas en Costa Rica.

# AVANCE 2:
# Organización, limpieza, exploración y visualización de datos moleculares

# Estudiante: Beatriz García


# ------------------------------------------------------------
# 0. INSTALACIÓN DE PAQUETES
# ------------------------------------------------------------

cran_packages <- c(
  "tidyverse",
  "janitor",
  "skimr",
  "patchwork",
  "ggrepel",
  "scales",
  "seqinr",
  "ape",
  "viridis"
)

installed <- installed.packages()[, "Package"]

for(pkg in cran_packages){
  
  if(!(pkg %in% installed)){
    
    install.packages(pkg)
    
  }
}

# ------------------------------------------------------------
# PAQUETES BIOCONDUCTOR
# ------------------------------------------------------------

if(!requireNamespace("BiocManager", quietly = TRUE)){
  
  install.packages("BiocManager")
  
}

bioc_packages <- c(
  "Biostrings",
  "DECIPHER",
  "sangerseqR"
)

for(pkg in bioc_packages){
  
  if(!(pkg %in% installed.packages()[, "Package"])){
    
    BiocManager::install(
      pkg,
      ask = FALSE,
      update = FALSE
    )
  }
}

# ------------------------------------------------------------
# 1. LIBRERÍAS
# ------------------------------------------------------------

library(tidyverse)
library(janitor)
library(skimr)
library(seqinr)
library(sangerseqR)
library(Biostrings)
library(DECIPHER)
library(patchwork)
library(ggrepel)
library(scales)
library(ape)
library(viridis)

# ------------------------------------------------------------
# 2. CREACIÓN DE CARPETAS
# ------------------------------------------------------------

carpetas <- c(
  "data",
  "data/raw_ab1",
  "data/processed",
  "outputs",
  "outputs/figuras",
  "outputs/tablas"
)

for(carpeta in carpetas){
  
  dir.create(
    carpeta,
    recursive = TRUE,
    showWarnings = FALSE
  )
}

# ------------------------------------------------------------
# 3. IMPORTACIÓN DE ARCHIVOS .AB1
# ------------------------------------------------------------

ruta_ab1 <- "data/raw_ab1/"

archivos <- list.files(
  path = ruta_ab1,
  pattern = "\\.ab1$",
  full.names = TRUE,
  ignore.case = TRUE
)

cat(
  "\n========================================\n",
  "ARCHIVOS ENCONTRADOS\n",
  "========================================\n"
)

cat(
  "\nCantidad de archivos .ab1:",
  length(archivos),
  "\n"
)

if(length(archivos) == 0){
  
  stop(
    "No se encontraron archivos .ab1 en data/raw_ab1/"
  )
}

# ------------------------------------------------------------
# 4. FUNCIONES
# ------------------------------------------------------------

limpiar_secuencia <- function(seq){
  
  seq <- toupper(seq)
  
  seq <- gsub(" ", "", seq)
  
  seq <- gsub("[^ACTG]", "N", seq)
  
  return(seq)
}

contar_ambiguas <- function(seq){
  
  bases <- unlist(strsplit(seq, ""))
  
  ambiguas <- sum(
    !bases %in% c("A", "C", "T", "G")
  )
  
  return(ambiguas)
}

calcular_gc <- function(seq){
  
  bases <- unlist(strsplit(seq, ""))
  
  gc <- sum(
    bases %in% c("G", "C")
  )
  
  total <- sum(
    bases %in% c("A", "C", "T", "G")
  )
  
  if(total == 0){
    
    return(NA)
    
  }
  
  porcentaje_gc <- (gc / total) * 100
  
  return(porcentaje_gc)
}

calcular_n <- function(seq){
  
  bases <- unlist(strsplit(seq, ""))
  
  n_count <- sum(bases == "N")
  
  return(n_count)
}

# ------------------------------------------------------------
# 5. OBJETOS DE TRABAJO
# ------------------------------------------------------------

lista_secuencias <- list()

metricas <- tibble()

# ------------------------------------------------------------
# 6. PROCESAMIENTO DE SECUENCIAS
# ------------------------------------------------------------

for(i in seq_along(archivos)){
  
  cat(
    "\nProcesando:",
    basename(archivos[i]),
    "\n"
  )
  
  sanger <- readsangerseq(
    archivos[i]
  )
  
  seq_original <- primarySeq(sanger)
  
  seq_original <- as.character(
    seq_original
  )
  
  longitud_original <- nchar(
    seq_original
  )
  
  inicio <- 30
  
  final <- nchar(seq_original) - 30
  
  if(final <= inicio){
    
    next
    
  }
  
  seq_trim <- substr(
    seq_original,
    inicio,
    final
  )
  
  seq_limpia <- limpiar_secuencia(
    seq_trim
  )
  
  longitud_final <- nchar(
    seq_limpia
  )
  
  ambiguas <- contar_ambiguas(
    seq_trim
  )
  
  porcentaje_ambiguas <- (
    ambiguas / longitud_final
  ) * 100
  
  gc <- calcular_gc(
    seq_limpia
  )
  
  cantidad_n <- calcular_n(
    seq_limpia
  )
  
  secuencia_exitosa <- ifelse(
    longitud_final >= 300 &
      porcentaje_ambiguas <= 5,
    "Exitosa",
    "Fallida"
  )
  
  metricas <- bind_rows(
    
    metricas,
    
    tibble(
      muestra = basename(archivos[i]),
      longitud_original = longitud_original,
      longitud_final = longitud_final,
      ambiguas = ambiguas,
      porcentaje_ambiguas = porcentaje_ambiguas,
      cantidad_n = cantidad_n,
      porcentaje_gc = gc,
      secuencia_exitosa = secuencia_exitosa
    )
  )
  
  dna <- DNAStringSet(
    seq_limpia
  )
  
  names(dna) <- tools::file_path_sans_ext(
    basename(archivos[i])
  )
  
  lista_secuencias[[i]] <- dna
}

# ------------------------------------------------------------
# 7. LIMPIEZA FINAL
# ------------------------------------------------------------

metricas <- metricas %>%
  
  clean_names() %>%
  
  mutate(
    
    secuencia_exitosa = factor(
      secuencia_exitosa,
      levels = c("Exitosa", "Fallida")
    )
  ) %>%
  
  drop_na()

# ------------------------------------------------------------
# 8. EXPLORACIÓN GENERAL
# ------------------------------------------------------------

cat(
  "\n========================================\n",
  "ESTRUCTURA DEL DATASET\n",
  "========================================\n"
)

str(metricas)

glimpse(metricas)

names(metricas)

dim(metricas)

# ------------------------------------------------------------
# 9. RESUMEN ESTADÍSTICO
# ------------------------------------------------------------

summary(metricas)

skim(metricas)

# ------------------------------------------------------------
# 10. TABLA DESCRIPTIVA
# ------------------------------------------------------------

resumen_numerico <- metricas %>%
  
  summarise(
    
    muestras = n(),
    
    longitud_min = min(longitud_final, na.rm = TRUE),
    longitud_max = max(longitud_final, na.rm = TRUE),
    longitud_media = mean(longitud_final, na.rm = TRUE),
    longitud_mediana = median(longitud_final, na.rm = TRUE),
    longitud_sd = sd(longitud_final, na.rm = TRUE),
    
    gc_min = min(porcentaje_gc, na.rm = TRUE),
    gc_max = max(porcentaje_gc, na.rm = TRUE),
    gc_media = mean(porcentaje_gc, na.rm = TRUE),
    gc_sd = sd(porcentaje_gc, na.rm = TRUE),
    
    ambiguas_media = mean(
      porcentaje_ambiguas,
      na.rm = TRUE
    ),
    
    ambiguas_sd = sd(
      porcentaje_ambiguas,
      na.rm = TRUE
    )
  )

print(resumen_numerico)

write.csv(
  resumen_numerico,
  "outputs/tablas/resumen_numerico.csv",
  row.names = FALSE
)

# ------------------------------------------------------------
# 11. RESUMEN POR CALIDAD
# ------------------------------------------------------------

resumen_calidad <- metricas %>%
  
  group_by(secuencia_exitosa) %>%
  
  summarise(
    
    cantidad = n(),
    
    longitud_media = mean(
      longitud_final,
      na.rm = TRUE
    ),
    
    gc_medio = mean(
      porcentaje_gc,
      na.rm = TRUE
    ),
    
    ambiguas_media = mean(
      porcentaje_ambiguas,
      na.rm = TRUE
    ),
    
    .groups = "drop"
  )

print(resumen_calidad)

write.csv(
  resumen_calidad,
  "outputs/tablas/resumen_calidad.csv",
  row.names = FALSE
)

# ------------------------------------------------------------
# 12. MATRIZ DE CORRELACIÓN
# ------------------------------------------------------------

correlaciones <- metricas %>%
  
  select(
    longitud_final,
    porcentaje_gc,
    porcentaje_ambiguas,
    cantidad_n
  )

matriz_cor <- cor(
  correlaciones,
  use = "complete.obs"
)

print(matriz_cor)

write.csv(
  matriz_cor,
  "outputs/tablas/matriz_correlacion.csv"
)

# ------------------------------------------------------------
# 13. DETECCIÓN DE OUTLIERS
# ------------------------------------------------------------

outliers_longitud <- boxplot.stats(
  metricas$longitud_final
)$out

outliers_gc <- boxplot.stats(
  metricas$porcentaje_gc
)$out

outliers_ambiguas <- boxplot.stats(
  metricas$porcentaje_ambiguas
)$out

cat(
  "\nOutliers longitud:",
  length(outliers_longitud)
)

cat(
  "\nOutliers GC:",
  length(outliers_gc)
)

cat(
  "\nOutliers ambiguas:",
  length(outliers_ambiguas),
  "\n"
)

# ------------------------------------------------------------
# 14. VISUALIZACIÓN RÁPIDA
# ------------------------------------------------------------

pairs(
  
  metricas %>%
    
    select(
      longitud_final,
      porcentaje_gc,
      porcentaje_ambiguas,
      cantidad_n
    ),
  
  main = "Relaciones entre variables"
)

# ------------------------------------------------------------
# 15. TEMA GENERAL DE GRÁFICOS
# ------------------------------------------------------------

tema_proyecto <- theme_minimal(
  base_size = 12
) +
  
  theme(
    
    plot.title = element_text(
      face = "bold",
      size = 13
    ),
    
    plot.subtitle = element_text(
      size = 10
    ),
    
    axis.title = element_text(
      face = "bold"
    ),
    
    legend.position = "bottom",
    
    panel.grid.minor = element_blank()
  )

paleta_resultado <- c(
  "Exitosa" = "#1B9E77",
  "Fallida" = "#D95F02"
)

# ------------------------------------------------------------
# 16. GRÁFICOS
# ------------------------------------------------------------


# GRÁFICO 1
# LONGITUD DE SECUENCIAS

p1 <- ggplot(
  
  metricas,
  
  aes(
    x = longitud_final
  )
) +
  
  geom_histogram(
    bins = 20,
    fill = "steelblue",
    color = "white"
  ) +
  
  geom_vline(
    xintercept = 300,
    color = "red",
    linetype = "dashed",
    linewidth = 1
  ) +
  
  tema_proyecto +
  
  labs(
    title = "Distribución de longitud de secuencias",
    subtitle = "Línea roja = umbral mínimo de calidad",
    x = "Longitud final (pb)",
    y = "Frecuencia"
  )


# GRÁFICO 2
# BASES AMBIGUAS

p2 <- ggplot(
  
  metricas,
  
  aes(
    x = secuencia_exitosa,
    y = porcentaje_ambiguas,
    fill = secuencia_exitosa
  )
) +
  
  geom_boxplot(
    alpha = 0.70,
    outlier.shape = NA
  ) +
  
  geom_jitter(
    width = 0.15,
    alpha = 0.55,
    size = 2
  ) +
  
  scale_fill_manual(
    values = paleta_resultado
  ) +
  
  tema_proyecto +
  
  guides(fill = "none") +
  
  labs(
    title = "Porcentaje de bases ambiguas",
    subtitle = "Comparación entre secuencias",
    x = "Resultado",
    y = "Porcentaje de ambigüedad"
  )

# GRÁFICO 3
# CONTENIDO GC

p3 <- ggplot(
  
  metricas,
  
  aes(
    x = porcentaje_gc
  )
) +
  
  geom_histogram(
    bins = 18,
    fill = "darkgreen",
    color = "white"
  ) +
  
  tema_proyecto +
  
  labs(
    title = "Distribución del contenido GC",
    x = "Porcentaje GC",
    y = "Frecuencia"
  )

# GRÁFICO 4
# LONGITUD VS AMBIGÜEDAD

p4 <- ggplot(
  
  metricas,
  
  aes(
    x = longitud_final,
    y = porcentaje_ambiguas,
    color = secuencia_exitosa
  )
) +
  
  geom_point(
    size = 3,
    alpha = 0.75
  ) +
  
  geom_smooth(
    method = "lm",
    se = TRUE,
    linewidth = 0.8
  ) +
  
  scale_color_manual(
    values = paleta_resultado
  ) +
  
  tema_proyecto +
  
  labs(
    title = "Relación entre longitud y ambigüedad",
    x = "Longitud final (pb)",
    y = "Porcentaje de ambigüedad",
    color = "Resultado"
  )

# GRÁFICO 5
# ÉXITO DE SECUENCIACIÓN

resumen_exito <- metricas %>%
  
  group_by(secuencia_exitosa) %>%
  
  summarise(
    cantidad = n(),
    .groups = "drop"
  )

p5 <- ggplot(
  
  resumen_exito,
  
  aes(
    x = secuencia_exitosa,
    y = cantidad,
    fill = secuencia_exitosa
  )
) +
  
  geom_col(
    width = 0.60,
    alpha = 0.85
  ) +
  
  geom_text(
    aes(label = cantidad),
    vjust = -0.25,
    size = 5
  ) +
  
  scale_fill_manual(
    values = paleta_resultado
  ) +
  
  tema_proyecto +
  
  guides(fill = "none") +
  
  labs(
    title = "Resultado del procesamiento",
    x = "Clasificación",
    y = "Número de secuencias"
  )

# GRÁFICO 6
# DENSIDAD DEL CONTENIDO GC

p6 <- ggplot(
  
  metricas,
  
  aes(
    x = porcentaje_gc,
    fill = secuencia_exitosa
  )
) +
  
  geom_density(
    alpha = 0.50
  ) +
  
  scale_fill_manual(
    values = paleta_resultado
  ) +
  
  tema_proyecto +
  
  labs(
    title = "Densidad del contenido GC",
    x = "Porcentaje GC",
    y = "Densidad",
    fill = "Resultado"
  )

# ------------------------------------------------------------
# 17. FIGURA MULTIPANEL
# ------------------------------------------------------------

figura_final <- (p1 + p2) /
  (p3 + p4) /
  (p5 + p6) +
  
  plot_annotation(
    title = "Exploración y control de calidad de secuencias",
    subtitle = "Resumen gráfico del procesamiento molecular",
    tag_levels = "A"
  )

figura_final

# ------------------------------------------------------------
# 18. EXPORTACIÓN DE FIGURAS
# ------------------------------------------------------------

ggsave(
  "outputs/figuras/figura_multipanel.png",
  figura_final,
  width = 12,
  height = 12,
  dpi = 300
)

# ------------------------------------------------------------
# 19. COMBINAR SECUENCIAS
# ------------------------------------------------------------

secuencias_finales <- do.call(
  c,
  lista_secuencias
)

# ------------------------------------------------------------
# 20. EXPORTAR FASTA
# ------------------------------------------------------------

writeXStringSet(
  secuencias_finales,
  filepath = "data/processed/secuencias_limpias.fasta"
)

# ------------------------------------------------------------
# 21. ALINEAMIENTO MÚLTIPLE
# ------------------------------------------------------------

alineamiento <- AlignSeqs(
  secuencias_finales,
  processors = NULL
)

# ------------------------------------------------------------
# 22. EXPORTAR ALINEAMIENTO
# ------------------------------------------------------------

writeXStringSet(
  alineamiento,
  filepath = "data/processed/secuencias_alineadas.fasta"
)

# ------------------------------------------------------------
# 23. MATRIZ DE DISTANCIAS
# ------------------------------------------------------------

distancias <- DistanceMatrix(
  alineamiento
)

distancias_df <- as.data.frame(
  as.matrix(distancias)
)

write.csv(
  distancias_df,
  "data/processed/matriz_distancias.csv"
)

# ------------------------------------------------------------
# 24. HEATMAP
# ------------------------------------------------------------

distancias_largo <- distancias_df %>%
  
  tibble::rownames_to_column(
    "Muestra1"
  ) %>%
  
  pivot_longer(
    -Muestra1,
    names_to = "Muestra2",
    values_to = "Distancia"
  )

p7 <- ggplot(
  
  distancias_largo,
  
  aes(
    x = Muestra1,
    y = Muestra2,
    fill = Distancia
  )
) +
  
  geom_tile() +
  
  scale_fill_viridis(
    option = "C"
  ) +
  
  tema_proyecto +
  
  theme(
    axis.text.x = element_text(
      angle = 90,
      hjust = 1,
      size = 7
    ),
    axis.text.y = element_text(
      size = 7
    )
  ) +
  
  labs(
    title = "Heatmap de distancias genéticas",
    x = "",
    y = "",
    fill = "Distancia"
  )

ggsave(
  "outputs/figuras/heatmap_distancias.png",
  p7,
  width = 10,
  height = 8,
  dpi = 300
)

# ------------------------------------------------------------
# 25. ÁRBOL FILOGENÉTICO
# ------------------------------------------------------------

matriz_dist <- as.dist(
  distancias
)

arbol_nj <- nj(
  matriz_dist
)

png(
  filename = "outputs/figuras/arbol_filogenetico.png",
  width = 1800,
  height = 1400,
  res = 220
)

plot(
  arbol_nj,
  main = "Árbol filogenético Neighbor-Joining",
  cex = 0.7
)

dev.off()

# ------------------------------------------------------------
# 26. EXPORTAR ÁRBOL
# ------------------------------------------------------------

write.tree(
  arbol_nj,
  file = "data/processed/arbol_filogenetico.nwk"
)

# ------------------------------------------------------------
# 27. RESUMEN FINAL
# ------------------------------------------------------------

cat(
  "\n========================================\n",
  "PROCESAMIENTO COMPLETADO\n",
  "========================================\n"
)

cat(
  "\nCantidad de archivos procesados:",
  length(archivos),
  "\n"
)

cat(
  "\nSecuencias exitosas:",
  sum(metricas$secuencia_exitosa == "Exitosa"),
  "\n"
)

cat(
  "\nSecuencias fallidas:",
  sum(metricas$secuencia_exitosa == "Fallida"),
  "\n"
)

cat(
  "\nLongitud promedio:",
  round(
    mean(metricas$longitud_final, na.rm = TRUE),
    2
  ),
  "pb\n"
)

cat(
  "\nPorcentaje promedio GC:",
  round(
    mean(metricas$porcentaje_gc, na.rm = TRUE),
    2
  ),
  "%\n"
)

cat(
  "\nPorcentaje promedio de ambigüedad:",
  round(
    mean(metricas$porcentaje_ambiguas, na.rm = TRUE),
    2
  ),
  "%\n"
)

cat(
  "\n========================================\n"
)

# ------------------------------------------------------------
# --------------------------FIN-------------------------------
# ------------------------------------------------------------