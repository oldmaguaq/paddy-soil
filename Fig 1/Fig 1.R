####### Fig.1A #######
setwd('./Fig 1')
library(ggplot2)
library(dplyr)

df <- read.table("A_envs_Eh_SO4.txt", header = TRUE, sep = "\t")
df$Envs<-factor(df$Envs, levels = c('Eh', 'SO4'))
p=ggplot(df, aes(x = Day, y = Value, color = Envs, group = Envs)) +
    geom_line(size = 1) +
    geom_point(size = 3) +
    geom_errorbar(aes(ymin = Value - Er, ymax = Value + Er), width = 2) +
    geom_vline(xintercept = 40, linetype = "dashed", color = "black") +
    facet_wrap(~Envs, scales = "free_y", ncol = 1) +
    theme_bw() +
    theme(
        panel.grid = element_blank(),
        strip.text = element_text(size = 12, face = "bold"),
        axis.title = element_text(size = 12),
        axis.text = element_text(size = 10)
    ) +
    labs(x = "Day", y = "Value", color = "Envs")
ggsave("Fig 1A.pdf", plot = p, width = 6, height = 8, dpi = 300)


####### Fig.1B #######
setwd('./Fig 1')
library(tidyverse)
library(patchwork)

raw <- read.table(
    "B_peak-area-normalized XES spectra.txt", 
    header = FALSE, sep = "\t",
    fill = TRUE, stringsAsFactors = FALSE
)

col_names <- as.character(raw[1, ])
col_names[col_names == ""] <- paste0("empty_", which(col_names == ""))
colnames(raw) <- col_names
raw <- raw[-1, ]                         

sample_names <- c("ZnS", "S", "Na2SO3", "CuSO4",
                  "day 0", "day3", "day15",
                  "day-30", "day-40", "day-43", "day 70")

extract_sample <- function(df, col_idx, name) {
    e <- suppressWarnings(as.numeric(df[[col_idx]]))
    i <- suppressWarnings(as.numeric(df[[col_idx + 1]]))
    tibble(sample = name, energy = e, intensity = i) |>
        filter(!is.na(energy) & !is.na(intensity))
}

all_data <- map2_dfr(
    seq(1, 2 * length(sample_names), by = 2),
    sample_names,
    ~ extract_sample(raw, .x, .y)
)

standards    <- c("CuSO4", "Na2SO3", "S", "ZnS")
day_samples  <- c("day 0", "day3", "day15",
                  "day-30", "day-40", "day-43", "day 70")

std_colors <- c(
    "ZnS"    = "#E41A1C",
    "S"      = "#377EB8",
    "Na2SO3" = "#FF7F00",
    "CuSO4"  = "#4DAF4A"
)

day_colors <- c(
    "day 0"  = "#7B2D8B",
    "day3"   = "#999999",
    "day15"  = "#F4A582",
    "day-30" = "#92C5DE",
    "day-40" = "#D6604D",
    "day-43" = "#00B0B9",
    "day 70" = "#8DA0CB"
)

x_range <- c(2304, 2314)

base_theme <- theme_classic(base_size = 9) +
    theme(
        legend.position  = "right",
        legend.key.size  = unit(0.4, "cm"),
        legend.text      = element_text(size = 7),
        axis.title       = element_text(size = 8),
        axis.text        = element_text(size = 7),
        plot.margin      = margin(3, 5, 3, 5)
    )

make_panel <- function(samples, colors, show_x_title = FALSE) {
    df <- all_data |> filter(sample %in% samples)
    df$sample <- factor(df$sample, levels = samples)
    
    p <- ggplot(df, aes(energy, intensity, color = sample)) +
        geom_line(linewidth = 0.7) +
        scale_color_manual(values = colors, name = NULL) +
        scale_x_continuous(limits = x_range, expand = c(0, 0)) +
        scale_y_continuous(
            limits = c(0, 0.5),   
            expand = c(0, 0))+
        labs(
            x = if (show_x_title) "Energy (eV)" else NULL,
            y = "Normalized Intensity (a.u.)"
        ) +
        base_theme
    
    if (!show_x_title) {
        p <- p + theme(axis.title.x = element_blank(),
                       axis.text.x  = element_blank(),
                       axis.ticks.x = element_blank())
    }
    p
}

panels <- list()

panels[[1]] <- make_panel(standards, std_colors, show_x_title = FALSE)

for (k in seq_along(day_samples)) {
    is_last <- (k == length(day_samples))
    col_k   <- day_colors[day_samples[k]]
    panels[[k + 1]] <- make_panel(
        day_samples[k],
        setNames(col_k, day_samples[k]),
        show_x_title = is_last
    )
}

combined <- wrap_plots(panels, ncol = 1) +
    plot_layout(heights = rep(1, length(panels)))

ggsave(
    "peak-area-normalized XES spectra.pdf",
    combined,
    width = 6, height = 6, units = "in"
)

ggsave(
    "peak-area-normalized XES spectra.png",
    combined,
    width = 6, height = 6, units = "in", dpi = 300
)

message("Done! total ", length(panels), " plots saved.")


####### Fig.1C #######
setwd('./Fig 1')
library(tidyverse)
library('ggplot2')

metaT <- read.table("C_all_tpm_sum_metaT.txt", header = TRUE, sep = "\t", check.names = FALSE)
metaG <- read.table("C_all_tpm_sum_metaG.txt", header = TRUE, sep = "\t", check.names = FALSE)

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
）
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

df$Gene <- factor(df$Gene, levels = rev(colnames(metaG)))
p<-ggplot(df, aes(x = x_pos, y = Gene, size = Abundance, color = Type)) +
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
ggsave("sulfur_metaG_metaT_tpm.pdf", plot = p,
       width = 12, height = 7, units = "in")


####### Fig.1D #######
setwd('./Fig 1')
library(ggplot2)
library(dplyr)
library(readr)

nodes <- read.csv("D_node.txt",sep="\t")
edges <- read.csv("D_edge.txt",sep="\t") #D_edge.txt is generated by the D_plot_files.py script.

plot_data <- edges %>%
    left_join(nodes, by = c("from" = "name")) %>%
    rename(x_from = x, y_from = y) %>%
    left_join(nodes, by = c("to" = "name")) %>%
    rename(x_to = x, y_to = y)

p <- ggplot()

for (i in 1:nrow(plot_data)) {
    p <- p + geom_curve(
        data = plot_data[i,],
        aes(x = x_from, y = y_from,
            xend = x_to, yend = y_to,
            size = width),
        curvature = plot_data$curvature[i], 
        lineend = "round"
    )
}

p + theme_void()  +
    scale_size(range = c(0, 3))  +facet_wrap(~day, ncol = 3)