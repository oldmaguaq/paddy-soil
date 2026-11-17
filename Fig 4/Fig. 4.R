####### Fig.4B #######
setwd('./Fig 4')
library(ggplot2)
library(maps)
setwd('D:\\LiLab\\博后\\项目合集\\大尺度稻田多组学\\数据分析\\all_dsrAB\\genome_tree')
# 读数据
df <- read.table("B_GCA_latlon_habitat_raw_sel_reductive_dsr_sox_group.txt",sep='\t',header = TRUE,)

# 世界底图
world <- map_data("world")

df$group <- factor(
    df$group,
    levels = c("acid mine drainage sediment","Marine sediment","Freshwater sediments","groundwater","Soil","bioreactor","Host-associated")
)
ggplot() +
    geom_polygon(
        data = world,
        aes(x = long, y = lat, group = group),
        fill = "grey90",
        color = "grey60",
        linewidth = 0.2
    ) +
    geom_point(
        data = df,
        aes(x = lon, y = lat, color = group),
        size = 3
    ) +
    scale_color_manual(values = c(
        "#A11D1D",  # 铁锈红
        "#1F78B4",  # 深海蓝
        "#4DAF4A",  # 淡绿
        "#6A3D9A",  # 暗紫
        "#8C6D31",  # 土壤棕
        "#E69F00",  # 工程橙
        "#F781BF"   # 柔粉
    ))+
coord_fixed(1.3) +
    theme_minimal() +
    labs(
        x = "Longitude",
        y = "Latitude",
        color = "Group"
    )