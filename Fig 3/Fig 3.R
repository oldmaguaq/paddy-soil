####### Fig.3A #######
setwd('./Fig 3')
library(tidyverse)
library('ggplot2')

table_modify <- function(file) {
  df <- read.table(file, header = TRUE, sep = "\t", check.names = FALSE)
  nums <- df[, -1]
  nums[nums <= 1]                    <- 0
  nums[nums > 1   & nums <= 5]       <- 5
  nums[nums > 5   & nums <= 50]      <- 20
  nums[nums > 50  & nums <= 500]     <- 50
  nums[nums > 500]                   <- 100
  df[, -1] <- nums
  return(df)
}

metaT <- table_modify("A_SRB_MAGs_abundance_gtdb_metaT_rmgtdb.txt")
metaG <- table_modify("A_SRB_MAGs_abundance_gtdb_metaG_rmgtdb.txt")

mt <- metaT %>%
    pivot_longer(-date, names_to = "Gene", values_to = "Abundance") %>%
    mutate(Type = "metaT")

mg <- metaG %>%
    pivot_longer(-date, names_to = "Gene", values_to = "Abundance") %>%
    mutate(Type = "metaG")

df <- bind_rows(mt, mg) %>%
    mutate(
        Gene = stringr::str_squish(Gene),                   
        day_num = readr::parse_number(as.character(date))   
    )

date_levels <- df %>%
    distinct(date, day_num) %>%
    arrange(day_num) %>%
    pull(date)

df <- df %>%
    mutate(date = factor(date, levels = date_levels))

offset <- 0.18
df <- df %>%
    mutate(
        x_idx = as.numeric(date),
        x_pos = x_idx + if_else(Type == "metaG", -offset, offset)
    )

df$Gene <- factor(df$Gene, levels = c('bin1148', 'bin176', 'bin601', 'bin1176', 'bin1739', 'bin586', 'bin185', 'bin1716', 'bin1184', 'bin1106', 'bin581', 'bin1530', 'bin1647', 'bin519', 'bin1552', 'bin686', 'bin9', 'bin364', 'bin906', 'bin1251', 'bin122', 'bin687', 'bin674', 'bin1290', 'bin126', 'bin97', 'bin331', 'bin427', 'bin676', 'bin318', 'bin147', 'bin332', 'bin788', 'bin246', 'bin267', 'bin114'))

ggplot(df, aes(x = x_pos, y = Gene, size = Abundance, color = Type)) +
    geom_point(alpha = 0.75) +
    scale_x_continuous(
        breaks = seq_along(levels(df$date)),
        labels = levels(df$date),
        expand = expansion(add = 0.4)
    ) +
	
    scale_size_area(max_size = 10, guide = guide_legend(order = 1)) +
    scale_color_manual(values = c("metaG" = "#0454b4", "metaT" = "#cc3c24")) +
    labs(x = "Time", y = "Gene", size = "TPM", color = "Type") +
    theme_bw() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
    theme(
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank()
    )


####### Fig.3B #######
setwd('./Fig 3')
library(dplyr)
library(scatterpie)
library(ggplot2)

df <- read.table("B_SRB_type_gene_abundance.txt", sep='\t', header = TRUE,check.names = FALSE)

p <- ggplot() +  
    geom_scatterpie(
        data = df,
        aes(y = genes_num, x = date_num, r = log10(sum+1)/10),
        cols = c('DSR','DSR+SOX','rDSR+SOX')
    ) +
    scale_fill_manual(values = c('#33a02c','#1f78b4','#e31a1c')) +
    scale_x_continuous(
        breaks = c(1,2,3,4,5,6),
        labels = c('day3','day15','day30','day40','day43','day70')
    ) +
    scale_y_reverse(
        breaks = 1:29,
        labels = c('sat', 'aprAB', 'dsrAB', 'PAPSS', 'cysND', 'cysC', 'cysH',
                       'asrAB', 'cysJI', 'sir', 'ttrABC', 'phsABC', 'sreAB', 'CoADR',
                       'hydADGB', 'soxABCXYZD', 'TST', 'glpE', 'soeABC', 'SUOX',
                       'sorAB', 'tsdA', 'doxA', 'fccBA', 'sqr', 'CBB', 'WL', 'RGP','rTCA')
    ) +
    labs(x = "Tax", y = "Sample") +
    coord_fixed()

p + geom_scatterpie_legend(
    log10(df$sum+1)/10,
    x = 6.8, 
    y = 41     
)+ theme_bw() +
    theme(
        panel.grid.major = element_line(size = 0.35),
        panel.grid.minor = element_blank()
    )