# Functional Analysis -----------------------------------------------------

rm(list = ls())

# Setup -------------------------------------------------------------------

library(tidyverse)
library(ggh4x)
library(patchwork)
library(cowplot)
library(ggprism)
library(xlsx)
library(DESeq2)
library(pheatmap) 
library(FactoMineR)
library(factoextra)

addSmallLegend <- function(myPlot, pointSize = 2, textSize = 8, spaceLegend = 0.6) {
  myPlot +
    guides(shape = guide_legend(override.aes = list(size = pointSize)),
           color = guide_legend(override.aes = list(size = pointSize))) +
    theme(legend.title = element_text(size = textSize+2),
          legend.text  = element_text(size = textSize),
          legend.key.size = unit(spaceLegend, "lines"))
}

set.seed("123")

# -------------------------------------------------------------------------

getwd()
setwd("/data/work_lamoroso/proj_cenipalma/V4/")
getwd()

path <- paste0(getwd(), "/results/")
path

list.files(path)

# Subsetando amostras

tb.metad <- read.delim(file = paste0(path, "tables/TB02_metadata.txt"), header = T, sep = "\t", stringsAsFactors = F, check.names = F) %>% 
  dplyr::rename("ID" = "#NAME") %>% 
  mutate(species_sample = paste(species, sample, sep = " : "),
         species_location = paste(species, location, sep = " : "),
         sample_location = paste(sample, location, sep = " : "),
         species_sample_location = paste(species, sample, location, sep = " : ")) %>% 
  mutate(across(.cols = everything(), .fns = ~factor(., unique(.))))

tb.fun.ko <- 
  read.delim(file = paste0(path, "tables/KO_pred.tsv"), header = T, sep = "\t", stringsAsFactors = F, check.names = F) %>% 
  column_to_rownames("function") %>% 
  select(tb.metad$ID)

tb.ann.ko <- 
  read.delim(file = paste0(path, "tables/KO_info.tsv")) %>% 
  select(-(L1:L3)) %>% 
  dplyr::rename("ID" = "L4")

# Barplots (all) ----------------------------------------------------------

tb.pic.ko <- base::merge(tb.ann.ko, tb.fun.ko,by.x = "ID", by.y = 0, all.y = T)
tb.pic.ko.met <- tb.pic.ko %>% filter(D1 == "Metabolism") %>% select(`KEGG Metabolism` = D2, tb.metad$ID)

tb.bp.ko.met <- 
  tb.pic.ko.met %>% 
  group_by(`KEGG Metabolism`) %>% 
  summarise(across(.cols = everything(), ~ sum(.x, na.rm = TRUE))) %>% 
  data.frame(check.names = F) %>% 
  mutate(across(.cols = tb.metad$ID, ~./sum(.))) %>% 
  pivot_longer(cols = tb.metad$ID, names_to = "ID", values_to = "Freq_p")

tb.bp.ko.met <- 
  merge(tb.metad, tb.bp.ko.met, by = "ID", sort = F )

tmp.colors <- colorRampPalette(c(paletteer::paletteer_d("ggthemes::Miller_Stone")))(length(unique(tb.bp.ko.met$`KEGG Metabolism`)))
names(tmp.colors) <- sort(unique(tb.bp.ko.met$`KEGG Metabolism`))

ggFunc <- 
  ggplot(tb.bp.ko.met, aes(fill = `KEGG Metabolism`, x = GROUP, y = Freq_p)) + 
  geom_bar(position = position_stack(reverse = F), stat = 'summary', fun = 'mean', width = .95) +
  theme_bw(base_family = "Liberation Sans") + 
  facet_grid(. ~ sample, scales = "free_x") +
  scale_y_continuous(expand = c(0.001, 0.005, 0.001, 0.005), labels = scales::percent_format(accuracy = 1)) +
  scale_x_discrete(expand = c(0.01, 0.5, 0.01, 0.5)) +
  scale_fill_manual(values = tmp.colors) +  
  xlab("") + ylab("Relative abundance (%)\n") +
  guides(fill=guide_legend(ncol = ifelse(length(unique(tb.bp.ko.met$`KEGG Metabolism`)) > 10, 1, 1))) +
  theme(legend.position = "right", 
        legend.text = element_text(size = 9, colour = 'black'),
        legend.title = element_text(size = 10, colour = 'black', face = "bold"),
        strip.text = element_text(size = 9, colour = 'black', face = "bold"),
        axis.line.x = element_line(colour = 'black', linewidth = 0),
        axis.line.y = element_line(colour = 'black', linewidth = 0),
        axis.title.x = element_text(size = 10, face = 'bold', colour = 'black'),
        axis.title.y = element_text(size = 10, face = 'bold', colour = 'black'),
        axis.text.x = element_text(size = 8, colour = 'black', angle = 90, vjust = .5, hjust = 1),
        axis.text.y = element_text(size = 8, colour = 'black'))

ggFunc <-
  ggFunc + theme(legend.position = "none") +
  plot_grid(get_legend(ggFunc+theme(legend.justification = c(0, 0.5), legend.box.margin = margin(0, 0, 0, 0))), ncol = 1, align = "hv") +
  plot_layout(widths = c(1.25, 3), ncol = 2)

ggFunc

ggsave(filename = paste0(path, "figures/png/FuncProfile/FuncBarPlot.png"), plot = ggFunc, width = 3500*4.5, height = 2750*2, units = 'px', dpi = 1200)

# Heatmap (all) -----------------------------------------------------------

samp.colors <- c("#ADBE7CFF", "#4F5F28FF", "#FDAE61FF", "#A50026FF")
names(samp.colors) <- unique(tb.metad$sample)

spec.colors <- c("#6FC0BAFF", "#244E57FF")
names(spec.colors) <- unique(tb.metad$species)

loca.colors <- c("#B2877DFF", "#7E3146FF")
names(loca.colors) <- unique(tb.metad$location)

tb.pic.ko.met <- tb.pic.ko %>% filter(D1 == "Metabolism") %>% select(`KO Met.` = D2, Pathway = D3, tb.metad$ID)

tmp.colors <- colorRampPalette(c(paletteer::paletteer_d("ggthemes::Miller_Stone")))(length(unique(tb.pic.ko.met$`KO Met.`)))
names(tmp.colors) <- sort(unique(tb.pic.ko.met$`KO Met.`))

hp.factors.col <- tb.metad %>% 
  column_to_rownames("ID") %>% 
  select(Environment = sample, Species = species, Location = location) %>% 
  mutate(across(.cols = everything(), ~factor(., unique(.))))

hp.tmp <- tb.pic.ko.met %>%
  group_by(`KO Met.`, Pathway) %>% 
  summarise(across(.cols = everything(), ~ sum(.x, na.rm = TRUE))) %>% 
  data.frame(check.names = F) %>% 
  mutate(across(.cols = c(`KO Met.`, Pathway), ~factor(., unique(.))))

hp.factors.row <- 
  hp.tmp %>% 
  column_to_rownames("Pathway") %>% 
  select(`KO Met.`)

hp.factors.colors <-
  list(
    "Environment" = samp.colors,
    "Species" = spec.colors,
    "Location" = loca.colors,
    "KO Met." = tmp.colors
  )

tb.count <- 
  hp.tmp %>% 
  column_to_rownames("Pathway") %>% 
  select(tb.metad$ID)

min <- 
  round(tb.count) %>% t() %>% 
  scale() %>% min()

max <- 
  round(tb.count) %>% t() %>% 
  scale() %>% max()

my.break <- max(abs(min), max)

hp.values <- round(tb.count) %>% t() %>% scale() %>% t()

ggHeatmap <- 
  pheatmap(hp.values, 
           scale = "none",
           breaks = c(seq(-ceiling(my.break), ceiling(max), 0.5)),
           cluster_row = T, 
           fontsize_col = 6, angle_col = 90, 
           fontsize_row = 6, 
           show_rownames = T,
           border_color = NA,
           #color = viridis::inferno(33),
           color = colorRampPalette(rev(c("#A50026FF", "#D73027FF", "#F46D43FF", "#FDAE61FF", "#FEE090FF", "#FFFFFFFF", "#E0F3F8FF", "#ABD9E9FF", "#74ADD1FF", "#4575B4FF", "#313695FF")))(length(seq(-ceiling(my.break), ceiling(my.break), 0.5))-1),
           clustering_method = "ward.D2",
           annotation_col = hp.factors.col,
           annotation_row = hp.factors.row,
           annotation_colors = hp.factors.colors)

png(filename = paste0(path, "figures/png/FuncProfile/FuncHeatMap.png"), width = 4000 * 3.75, height = 4000 * 4, units = "px", res = 1200, type = "cairo")

ggHeatmap

dev.off()

# PCA (all) ---------------------------------------------------------------

pca.factors.col <- tb.metad %>% 
  column_to_rownames("ID") %>% 
  select(Environment = sample, Species = species, Location = location) %>% 
  mutate(across(.cols = everything(), ~factor(., unique(.))))

tb.pic.ko.met <- tb.pic.ko %>% filter(D1 == "Metabolism") %>% select(ID, tb.metad$ID) %>% distinct()

pca.values <- 
  tb.pic.ko.met %>% 
  column_to_rownames("ID") %>% 
  select(tb.metad$ID) %>% t()

# PCA using FactoMineR
res.pca <- PCA(pca.values, graph = F, scale.unit = T)

ggFuncPCA.1 <-
  fviz_pca_ind(res.pca, geom = c("point"), alpha = 0) + 
  geom_point(aes(fill = pca.factors.col$Environment), size = 4, shape = 21, color = "black") +
  theme_bw(base_family = "Liberation Sans") + 
  geom_vline(xintercept = 0, size = 0.25, linetype = 2) +
  geom_hline(yintercept = 0, size = 0.25, linetype = 2) +
  scale_fill_manual(values = samp.colors) +
  labs(title = "") +
  xlab(paste0("\nPC1 (",round(res.pca$eig[1,3], 2), "%)")) +
  ylab(paste0("PC2 (",round(res.pca$eig[2,3]-res.pca$eig[1,3], 2),"%)\n")) +
  scale_x_continuous(limits = ~ c(-1, 1) * max(abs(.x)), labels = scales::label_number(scale = .01, accuracy = 0.01)) +
  scale_y_continuous(limits = ~ c(-1, 1) * max(abs(.x)), labels = scales::label_number(scale = .01, accuracy = 0.01)) +
  guides(fill = guide_legend(override.aes = list(shape = 22, fill = samp.colors, colour = "black", size = 4), title = "")) +
  theme(legend.position = "bottom", 
        legend.text = element_text(size = 9, face = 'bold', colour = 'black', margin = margin(r = 5, unit = "pt")),
        legend.title = element_text(size = 12, face = 'bold', colour = 'black'),
        legend.spacing.x = unit(0.1, 'cm'),
        strip.text = element_text(size = 9, colour = 'black'),
        strip.background = element_rect(colour = NA, fill = NA),
        axis.line.x = element_line(colour = 'black', linewidth = 0),
        axis.line.y = element_line(colour = 'black', linewidth = 0),
        axis.title.x = element_text(size = 12, face = 'bold', colour = 'black'),
        axis.title.y = element_text(size = 12, face = 'bold', colour = 'black'),
        axis.text.x = element_text(size = 8, colour = 'black'),
        axis.text.y = element_text(size = 8, colour = 'black'),
        plot.title = element_text(size = 12, face = 'bold', colour = 'black'),
        plot.subtitle = element_text(size = 9, colour = 'black'),
        aspect.ratio = 1)

ggFuncPCA.2 <-
  fviz_pca_ind(res.pca, geom = c("point"), alpha = 0) + 
  geom_point(aes(fill = pca.factors.col$Species), size = 4, shape = 21, color = "black") +
  theme_bw(base_family = "Liberation Sans") + 
  geom_vline(xintercept = 0, size = 0.25, linetype = 2) +
  geom_hline(yintercept = 0, size = 0.25, linetype = 2) +
  scale_fill_manual(values = spec.colors) +
  labs(title = "") +
  xlab(paste0("\nPC1 (",round(res.pca$eig[1,3], 2), "%)")) +
  ylab(paste0("PC2 (",round(res.pca$eig[2,3]-res.pca$eig[1,3], 2),"%)\n")) +
  scale_x_continuous(limits = ~ c(-1, 1) * max(abs(.x)), labels = scales::label_number(scale = .01, accuracy = 0.01)) +
  scale_y_continuous(limits = ~ c(-1, 1) * max(abs(.x)), labels = scales::label_number(scale = .01, accuracy = 0.01)) +
  guides(fill = guide_legend(override.aes = list(shape = 22, fill = spec.colors, colour = "black", size = 4), title = "")) +
  theme(legend.position = "bottom", 
        legend.text = element_text(size = 9, face = 'bold', colour = 'black', margin = margin(r = 5, unit = "pt")),
        legend.title = element_text(size = 12, face = 'bold', colour = 'black'),
        legend.spacing.x = unit(0.1, 'cm'),
        strip.text = element_text(size = 9, colour = 'black'),
        strip.background = element_rect(colour = NA, fill = NA),
        axis.line.x = element_line(colour = 'black', linewidth = 0),
        axis.line.y = element_line(colour = 'black', linewidth = 0),
        axis.title.x = element_text(size = 12, face = 'bold', colour = 'black'),
        axis.title.y = element_text(size = 12, face = 'bold', colour = 'black'),
        axis.text.x = element_text(size = 8, colour = 'black'),
        axis.text.y = element_text(size = 8, colour = 'black'),
        plot.title = element_text(size = 12, face = 'bold', colour = 'black'),
        plot.subtitle = element_text(size = 9, colour = 'black'),
        aspect.ratio = 1)

ggFuncPCA.3 <-
  fviz_pca_ind(res.pca, geom = c("point"), alpha = 0) + 
  geom_point(aes(fill = pca.factors.col$Location), size = 4, shape = 21, color = "black") +
  theme_bw(base_family = "Liberation Sans") + 
  geom_vline(xintercept = 0, size = 0.25, linetype = 2) +
  geom_hline(yintercept = 0, size = 0.25, linetype = 2) +
  scale_fill_manual(values = loca.colors) +
  labs(title = "") +
  xlab(paste0("\nPC1 (",round(res.pca$eig[1,3], 2), "%)")) +
  ylab(paste0("PC2 (",round(res.pca$eig[2,3]-res.pca$eig[1,3], 2),"%)\n")) +
  scale_x_continuous(limits = ~ c(-1, 1) * max(abs(.x)), labels = scales::label_number(scale = .01, accuracy = 0.01)) +
  scale_y_continuous(limits = ~ c(-1, 1) * max(abs(.x)), labels = scales::label_number(scale = .01, accuracy = 0.01)) +
  guides(fill = guide_legend(override.aes = list(shape = 22, fill = loca.colors, colour = "black", size = 4), title = "")) +
  theme(legend.position = "bottom", 
        legend.text = element_text(size = 9, face = 'bold', colour = 'black', margin = margin(r = 5, unit = "pt")),
        legend.title = element_text(size = 12, face = 'bold', colour = 'black'),
        legend.spacing.x = unit(0.1, 'cm'),
        strip.text = element_text(size = 9, colour = 'black'),
        strip.background = element_rect(colour = NA, fill = NA),
        axis.line.x = element_line(colour = 'black', linewidth = 0),
        axis.line.y = element_line(colour = 'black', linewidth = 0),
        axis.title.x = element_text(size = 12, face = 'bold', colour = 'black'),
        axis.title.y = element_text(size = 12, face = 'bold', colour = 'black'),
        axis.text.x = element_text(size = 8, colour = 'black'),
        axis.text.y = element_text(size = 8, colour = 'black'),
        plot.title = element_text(size = 12, face = 'bold', colour = 'black'),
        plot.subtitle = element_text(size = 9, colour = 'black'),
        aspect.ratio = 1)

ggFuncPCA <-
  ggFuncPCA.1 +
  ggFuncPCA.2 +
  ggFuncPCA.3

ggsave(filename = paste0(path, "figures/svg/FuncProfile/FuncPCA.svg"), 
       plot = ggFuncPCA, 
       dpi = 1200,
       width = 4000 * 3.75,
       height = 4000 * 1.5,
       units = "px")

ggsave(filename = paste0(path, "figures/png/FuncProfile/FuncPCA.png"), 
       plot = ggFuncPCA, 
       dpi = 1200,
       width = 4000 * 3.75,
       height = 4000 * 1.5,
       units = "px")

# DAA ---------------------------------------------------------------------

tb.pic.ko.met <- tb.pic.ko %>% filter(D1 == "Metabolism") %>% select(ID, tb.metad$ID) %>% distinct() %>% column_to_rownames("ID")

daa.fun <- function(tb.count, tb.metad) {
  
  tb.count2 <- round(tb.count) %>% filter(rowSums(.) > 0) %>% rownames_to_column("funID")
  tb.metad2 <- tb.metad %>% filter(ID %in% names(tb.count2))
  
  DESeq2tmp <- DESeqDataSetFromMatrix(countData = tb.count2, colData = tb.metad2, design = ~ species, tidy = TRUE)
  DESeq2tmp <- DESeq(DESeq2tmp, test = 'Wald', fitType = 'mean')
  DESeq2tmp.res <- results(DESeq2tmp, cooksCutoff = FALSE, pAdjustMethod = "none")
  
  g1 <- unique(tb.metad2$species)[1]; g2 <- unique(tb.metad2$species)[2] 
  
  DESeq2tmp.res2.1 <- 
    DESeq2tmp.res %>%
    data.frame(check.names = F) %>% 
    dplyr::mutate("sig" = case_when(pvalue < .05 & log2FoldChange > log2(2) ~ g2, pvalue < .05 & log2FoldChange < -log2(2) ~ g1, .default = "Not Sig.")) %>% 
    rownames_to_column("funID") %>% 
    mutate(comp = "Species")
  
  DESeq2tmp <- DESeqDataSetFromMatrix(countData = tb.count2, colData = tb.metad2, design = ~ location, tidy = TRUE)
  DESeq2tmp <- DESeq(DESeq2tmp, test = 'Wald', fitType = 'mean')
  DESeq2tmp.res <- results(DESeq2tmp, cooksCutoff = FALSE, pAdjustMethod = "none")
  
  g1 <- unique(tb.metad2$location)[1]; g2 <- unique(tb.metad2$location)[2] 
  
  DESeq2tmp.res2.2 <- 
    DESeq2tmp.res %>%
    data.frame(check.names = F) %>% 
    dplyr::mutate("sig" = case_when(pvalue < .05 & log2FoldChange > log2(2) ~ g2, pvalue < .05 & log2FoldChange < -log2(2) ~ g1, .default = "Not Sig.")) %>% 
    rownames_to_column("funID") %>% 
    mutate(comp = "Location")
  
  return(bind_rows(DESeq2tmp.res2.1, DESeq2tmp.res2.2) %>% mutate(sample = unique(tb.metad2$sample)[1]))
  
} 

SE <- function(x) sd(x) / sqrt(length(x))

da.fun.lv <- daa.fun(tb.pic.ko.met %>% select(tb.metad %>% filter(sample == "Leaves") %>% pull(ID)), tb.metad)
da.fun.rt <- daa.fun(tb.pic.ko.met %>% select(tb.metad %>% filter(sample == "Roots") %>% pull(ID)), tb.metad)
da.fun.rz <- daa.fun(tb.pic.ko.met %>% select(tb.metad %>% filter(sample == "Rhizosphere") %>% pull(ID)), tb.metad)
da.fun.bs <- daa.fun(tb.pic.ko.met %>% select(tb.metad %>% filter(sample == "Bulk Soil") %>% pull(ID)), tb.metad)

da.fun <- bind_rows(da.fun.lv, da.fun.rt, da.fun.rz, da.fun.bs)

tb.pic.ko.met.2 <- tb.pic.ko %>% filter(D1 == "Metabolism") %>% select(ID, Name = D4, tb.metad$ID) %>% distinct()

tb.metad.count <- tb.pic.ko.met.2 %>% 
  pivot_longer(., cols = !c(ID, Name), names_to = "sampleID", values_to = "count") %>% 
  data.frame(check.names = F) %>% 
  merge(., tb.metad, by.x = "sampleID", by.y = "ID")

da.fun.cont.smp.sp <- 
  tb.metad.count %>% 
  group_by(ID, Name, species_sample) %>% 
  summarise(mean = mean(count), 
            SE = SE(count)) %>% 
  pivot_wider(., names_from = "species_sample", values_from = c("mean", "SE")) %>% 
  select(ID, Name, 
         ends_with("E. guineensis : Leaves"), ends_with("OxG Hybrid : Leaves"),
         ends_with("E. guineensis : Roots"), ends_with("OxG Hybrid : Roots"),
         ends_with("E. guineensis : Rhizosphere"), ends_with("OxG Hybrid : Rhizosphere"),
         ends_with("E. guineensis : Bulk Soil"), ends_with("OxG Hybrid : Bulk Soil")) %>% 
  ungroup() %>% dplyr::rename("funID" = "ID") %>% 
  data.frame(check.names = F)

da.fun.tss.cont.smp.sp <- 
  merge(da.fun %>% filter(comp == "Species"), da.fun.cont.smp.sp) %>% 
  mutate(sample = factor(sample, levels = c("Leaves", "Roots", "Rhizosphere", "Bulk Soil"))) %>% 
  mutate(sig2 = ifelse(sig != "Not Sig.", "*", NA_character_)) %>% 
  arrange(sig2, sample, log2FoldChange) %>% 
  select(names(da.fun), sig, names(da.fun.cont.smp.sp)) %>% select(funID, everything())

da.fun.cont.smp.lc <- 
  tb.metad.count %>% 
  group_by(ID, Name, sample_location) %>% 
  summarise(mean = mean(count), 
            SE = SE(count)) %>% 
  pivot_wider(., names_from = "sample_location", values_from = c("mean", "SE")) %>% 
  select(ID, Name, 
         ends_with("Leaves : Santa Marta"), ends_with("Leaves : El Diamante"),
         ends_with("Roots : Santa Marta"), ends_with("Roots : El Diamante"),
         ends_with("Rhizosphere : Santa Marta"), ends_with("Rhizosphere : El Diamante"),
         ends_with("Bulk Soil : Santa Marta"), ends_with("Bulk Soil : El Diamante")) %>% 
  ungroup() %>% dplyr::rename("funID" = "ID") %>% 
  data.frame(check.names = F)

da.fun.tss.cont.smp.lc <- 
  merge(da.fun %>% filter(comp == "Location"), da.fun.cont.smp.lc) %>% 
  mutate(sample = factor(sample, levels = c("Leaves", "Roots", "Rhizosphere", "Bulk Soil"))) %>% 
  mutate(sig2 = ifelse(sig != "Not Sig.", "*", NA_character_)) %>% 
  arrange(sig2, sample, log2FoldChange) %>% 
  select(names(da.fun), sig, names(da.fun.cont.smp.lc)) %>% select(funID, everything())

da.fun.tss.cont.smp.sp
da.fun.tss.cont.smp.lc

ls.ann <- 
  list(
    "Sample × Species" = da.fun.tss.cont.smp.sp,
    "Sample × Location" = da.fun.tss.cont.smp.lc
  )

openxlsx::write.xlsx(x = ls.ann, file = paste0(path, "tables/DiffAbundFunc.xlsx"), rowNames = T)

table(da.fun.tss.cont.smp.sp$sig)
table(da.fun.tss.cont.smp.lc$sig)

# Volcano

# Cont 1 : Species

tb.dei <- 
  da.fun.tss.cont.smp.sp %>% 
  mutate(sig = factor(sig, levels = c("Not Sig.", "E. guineensis", "OxG Hybrid")),
         neglog10padj = -log10(padj),
         neglog10padj = as.numeric(ifelse(is.infinite(neglog10padj), NA_character_, neglog10padj)))

cols <- c("Not Sig." = "gray", "E. guineensis" = "#6FC0BAFF", "OxG Hybrid" = "#244E57FF") 
sizes <- c("Not Sig." = 1.5, "E. guineensis" = 2, "OxG Hybrid" = 2) 
alphas <- c("Not Sig." = 0.5, "E. guineensis" = 1, "OxG Hybrid" = 1)

gg.vp.ko.1 <- 
  ggplot(data = tb.dei, aes(x = log2FoldChange, y = neglog10padj, fill = sig, size = sig, alpha = sig)) + 
  facet_wrap(sample ~ ., scales = "fixed") +
  geom_point(shape = 21, colour = "black") + 
  geom_hline(yintercept = -log10(0.05), linetype = "dashed") + 
  geom_vline(xintercept = c(-1, 1), linetype = "dashed") +
  scale_fill_manual(values = cols) + 
  scale_size_manual(values = sizes) + 
  scale_alpha_manual(values = alphas) + 
  scale_x_continuous(limits = ~ c(-1, 1) * max(abs(.x))) +
  theme_bw() + 
  # annotate("label", x = max(tb.dei$log2FoldChange, na.rm = T)*.8, y = max(tb.dei$neglog10padj, na.rm = T)*.95, label = table(tb.dei$sig)[[3]], color = "#2166AC") +
  # annotate("label", x = min(tb.dei$log2FoldChange, na.rm = T)*.8, y = max(tb.dei$neglog10padj, na.rm = T)*.95, label = table(tb.dei$sig)[[2]], color = "#92C5DE") +
  ylab("-Log₁₀ (p-value)\n") +
  xlab("\nLog₂ (Fold-Change)") +
  guides(fill = guide_legend(override.aes = list(size = 4), title = ""), 
         alpha = "none", size = "none") +
  theme(legend.position = "top", 
        legend.text = element_text(size = 9, face = 'bold', colour = 'black', margin = margin(r = 5, unit = "pt")),
        legend.title = element_text(size = 12, face = 'bold', colour = 'black'),
        legend.spacing.x = unit(0.1, 'cm'),
        strip.text = element_text(size = 9, colour = 'black', face = "bold"),
        axis.line.x = element_line(colour = 'black', linewidth = 0),
        axis.line.y = element_line(colour = 'black', linewidth = 0),
        axis.title.x = element_text(size = 12, face = 'bold', colour = 'black'),
        axis.title.y = element_text(size = 12, face = 'bold', colour = 'black'),
        axis.text.x = element_text(size = 8, colour = 'black'),
        axis.text.y = element_text(size = 8, colour = 'black'),
        plot.title = element_text(size = 14, face = 'bold', colour = 'black', hjust = .5),
        plot.subtitle = element_text(size = 9, colour = 'black'),
        aspect.ratio = 1)
gg.vp.ko.1

# Cont 2 : Location

tb.dei <- 
  da.fun.tss.cont.smp.lc %>% 
  mutate(sig = factor(sig, levels = c("Not Sig.", "Santa Marta", "El Diamante")),
         neglog10padj = -log10(padj),
         neglog10padj = as.numeric(ifelse(is.infinite(neglog10padj), NA_character_, neglog10padj)))

cols <- c("Not Sig." = "gray", "Santa Marta" = "#B2877DFF", "El Diamante" = "#7E3146FF") 
sizes <- c("Not Sig." = 1.5, "Santa Marta" = 2, "El Diamante" = 2) 
alphas <- c("Not Sig." = 0.5, "Santa Marta" = 1, "El Diamante" = 1)

gg.vp.ko.2 <- 
  ggplot(data = tb.dei, aes(x = log2FoldChange, y = neglog10padj, fill = sig, size = sig, alpha = sig)) + 
  facet_wrap(sample ~ ., scales = "fixed") +
  geom_point(shape = 21, colour = "black") + 
  geom_hline(yintercept = -log10(0.05), linetype = "dashed") + 
  geom_vline(xintercept = c(-1, 1), linetype = "dashed") +
  scale_fill_manual(values = cols) + 
  scale_size_manual(values = sizes) + 
  scale_alpha_manual(values = alphas) + 
  scale_x_continuous(limits = ~ c(-1, 1) * max(abs(.x))) +
  theme_bw() + 
  # annotate("label", x = max(tb.dei$log2FoldChange, na.rm = T)*.8, y = max(tb.dei$neglog10padj, na.rm = T)*.95, label = table(tb.dei$sig)[[3]], color = "#2166AC") +
  # annotate("label", x = min(tb.dei$log2FoldChange, na.rm = T)*.8, y = max(tb.dei$neglog10padj, na.rm = T)*.95, label = table(tb.dei$sig)[[2]], color = "#92C5DE") +
  ylab("-Log₁₀ (p-value)\n") +
  xlab("\nLog₂ (Fold-Change)") +
  guides(fill = guide_legend(override.aes = list(size = 4), title = ""), 
         alpha = "none", size = "none") +
  theme(legend.position = "top", 
        legend.text = element_text(size = 9, face = 'bold', colour = 'black', margin = margin(r = 5, unit = "pt")),
        legend.title = element_text(size = 12, face = 'bold', colour = 'black'),
        legend.spacing.x = unit(0.1, 'cm'),
        strip.text = element_text(size = 9, colour = 'black', face = "bold"),
        axis.line.x = element_line(colour = 'black', linewidth = 0),
        axis.line.y = element_line(colour = 'black', linewidth = 0),
        axis.title.x = element_text(size = 12, face = 'bold', colour = 'black'),
        axis.title.y = element_text(size = 12, face = 'bold', colour = 'black'),
        axis.text.x = element_text(size = 8, colour = 'black'),
        axis.text.y = element_text(size = 8, colour = 'black'),
        plot.title = element_text(size = 14, face = 'bold', colour = 'black', hjust = .5),
        plot.subtitle = element_text(size = 9, colour = 'black'),
        aspect.ratio = 1)
gg.vp.ko.2

gg.vp.ko <- gg.vp.ko.1 + gg.vp.ko.2
gg.vp.ko

ggsave(filename = paste0(path, "figures/svg/FuncProfile/FuncVolcanoPlot.svg"), 
       plot = gg.vp.ko, 
       dpi = 1200,
       width = 4000 * 2,
       height = 4000 * 1,
       units = "px")

ggsave(filename = paste0(path, "figures/png/FuncProfile/FuncVolcanoPlot.png"), 
       plot = gg.vp.ko, 
       dpi = 1200,
       width = 4000 * 3,
       height = 4000 * 2,
       units = "px")








