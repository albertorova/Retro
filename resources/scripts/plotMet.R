library(ggplot2)
library(dplyr)
library(tidyr)

args <- commandArgs(trailingOnly = TRUE)

input_file <- args[1]
prefix <- args[2]
output_file_m <- paste0(prefix, ".methylation.m.png")
output_file_h <- paste0(prefix, ".methylation.h.png")

# Cargar datos
df <- read.delim(input_file, header = TRUE, sep = "\t", stringsAsFactors = FALSE)

recuentos <- df %>%
  count(seg_name, name = "n_elementos") %>%
  arrange(desc(n_elementos))

# Filtrar por buena cobertura
df_filtrado <- df %>%
  filter(
    df$output_ph1_m_readcount >= 10,
    df$output_ph2_m_readcount >= 10
  )

recuentos_filtrados <- df_filtrado %>%
  count(seg_name, name = "n_elementos") %>%
  arrange(desc(n_elementos))

# Pasar a formato largo para ggplot
df_largo <- df_filtrado %>%
  select(seg_name, output_ph1_m_methfrac, output_ph2_m_methfrac) %>%
  pivot_longer(
    cols = starts_with("output_ph"),
    names_to = "fase",
    values_to = "methfrac"
  )


# Unir recuentos al dataset largo antes de graficar
df_largo <- df_largo %>%
  left_join(recuentos_filtrados, by = "seg_name") %>%
  mutate(seg_name_n = paste0(seg_name, " (", n_elementos, ")"))


# Opcional: limpiar nombre de fase
df_largo$fase <- gsub("_methfrac", "", df_largo$fase)

# Crear boxplot
ggplot(df_largo, aes(x = seg_name_n, y = methfrac, fill = fase)) +
  geom_boxplot(outlier.size = 0.8, alpha = 0.8) +
  theme_minimal(base_size = 14) +
  labs(
    title = "Metilación por subfamilia TE - M",
    x = "Subfamilia TE",
    y = "Metilación",
    fill = "Fase"
  ) +
  ylim(0, 1) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggsave(output_file_m, width = 10, height = 6, dpi = 300)


###################################################

# Cargar datos
df <- read.delim(input_file, header = TRUE, sep = "\t", stringsAsFactors = FALSE)

recuentos <- df %>%
  count(seg_name, name = "n_elementos") %>%
  arrange(desc(n_elementos))

# Filtrar por buena cobertura
df_filtrado <- df %>%
  filter(
    df$output_ph1_h_readcount >= 10,
    df$output_ph2_h_readcount >= 10
  )

recuentos_filtrados <- df_filtrado %>%
  count(seg_name, name = "n_elementos") %>%
  arrange(desc(n_elementos))

# Pasar a formato largo para ggplot
df_largo <- df_filtrado %>%
  select(seg_name, output_ph1_h_methfrac, output_ph2_h_methfrac) %>%
  pivot_longer(
    cols = starts_with("output_ph"),
    names_to = "fase",
    values_to = "methfrac"
  )


# Unir recuentos al dataset largo antes de graficar
df_largo <- df_largo %>%
  left_join(recuentos_filtrados, by = "seg_name") %>%
  mutate(seg_name_n = paste0(seg_name, " (", n_elementos, ")"))


# Opcional: limpiar nombre de fase
df_largo$fase <- gsub("_methfrac", "", df_largo$fase)

# Crear boxplot
ggplot(df_largo, aes(x = seg_name_n, y = methfrac, fill = fase)) +
  geom_boxplot(outlier.size = 0.8, alpha = 0.8) +
  theme_minimal(base_size = 14) +
  labs(
    title = "Metilación por subfamilia TE - H",
    x = "Subfamilia TE",
    y = "Metilación",
    fill = "Fase"
  ) +
  ylim(0, 1) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggsave(output_file_h, width = 10, height = 6, dpi = 300)

