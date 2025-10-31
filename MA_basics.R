# Microbiome analysis -----------------------------------------------------

rm(list = ls())

# Setup -------------------------------------------------------------------

library(tidyverse)
library(phyloseq)
library(metagMisc)
library(microbiome)
library(ampvis2)
library(artyfarty)
library(scales)
library(svglite)
library(ggpubr)
library(ggdendro)
library(reshape2)
library(vegan)
library(ape)
library(jcolors)
library(xlsx)
library(ggplot2) 
library(grid)
library(gridExtra)
library(DESeq2)
library(patchwork)
library(cowplot)
library(agricolae)
library(pairwiseAdonis)
library(ggforestplot)
library(ggvenn)
library(ggtext)
library(extrafont) 

#font_import()
loadfonts(device = "all")

addSmallLegend <- function(myPlot, pointSize = 2, textSize = 8, spaceLegend = 0.6) {
  myPlot +
    guides(shape = guide_legend(override.aes = list(size = pointSize)),
           color = guide_legend(override.aes = list(size = pointSize))) +
    theme(legend.title = element_text(size = textSize+2),
          legend.text  = element_text(size = textSize),
          legend.key.size = unit(spaceLegend, "lines"))
}

set.seed("123")

# Data Wrangling ----------------------------------------------------------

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

tb.count <- read.delim(file = paste0(path, "tables/TB01_counts.txt"), header = T, sep = "\t", stringsAsFactors = F, check.names = F) %>% 
  dplyr::rename("ID" = "#NAME")

tb.taxon <- read.delim(file = paste0(path, "tables/TB03_taxonomy.txt"), header = T, sep = "\t", stringsAsFactors = F, check.names = F) %>% 
  dplyr::rename("ID" = "#TAXONOMY")

row.names(tb.count) <- tb.count$ID
row.names(tb.taxon) <- tb.taxon$ID
row.names(tb.metad) <- tb.metad$ID

tb.count <- tb.count %>% select(-ID)
tb.taxon <- tb.taxon %>% select(-ID)

tb.count <- as.matrix(tb.count)
tb.taxon <- as.matrix(tb.taxon)

# Criando tabelas 'phyloseq'

ps.count <- otu_table(tb.count, taxa_are_rows = TRUE)
ps.taxon <- tax_table(tb.taxon)
ps.metad <- sample_data(tb.metad)

ps.table <- phyloseq(ps.count, ps.taxon, ps.metad)
ps.table.bac <- subset_taxa(ps.table, Kingdom != "k: Fungi")
ps.table.fun <- subset_taxa(ps.table, Kingdom == "k: Fungi")

# Normalização

ps.table.tss <- phyloseq_standardize_otu_abundance(physeq = ps.table, method = 'total')
ps.table.bac.tss <- phyloseq_standardize_otu_abundance(physeq = ps.table.bac, method = 'total')
ps.table.fun.tss <- phyloseq_standardize_otu_abundance(physeq = ps.table.fun, method = 'total')

# Setup graphs ------------------------------------------------------------

tb.metad$sample

samp.colors <- c("#ADBE7CFF", "#4F5F28FF", "#FDAE61FF", "#A50026FF")
names(samp.colors) <- unique(tb.metad$sample)

spec.colors <- c("#6FC0BAFF", "#244E57FF")
names(spec.colors) <- unique(tb.metad$species)

loca.colors <- c("#B2877DFF", "#7E3146FF")
names(loca.colors) <- unique(tb.metad$location)

samp.shapes <- c(21, 23, 24, 25)
names(samp.shapes) <- unique(tb.metad$sample)

spec.shapes <- c(21, 23)
names(spec.shapes) <- unique(tb.metad$species)

loca.shapes <- c(21, 23)
names(loca.shapes) <- unique(tb.metad$location)

# Curvas de Rarefação -----------------------------------------------------

amp.count <- data.frame(check.names = F, 'OTU' = row.names(otu_table(ps.table)), otu_table(ps.table))
amp.taxon <- data.frame(check.names = F, 'OTU' = row.names(tax_table(ps.table)), tax_table(ps.table))
amp.metad <- data.frame(check.names = F, sample_data(ps.table))

amp.count.taxon <- merge(amp.count, amp.taxon, by = 'OTU')
amp.table <- amp_load(otutable = amp.count.taxon, metadata = amp.metad)

# Gráfico
gg.rarecurve <- 
  amp_rarecurve(amp.table, stepsize = 1000, color_by = "sample") + 
  theme_bw(base_family = "Liberation Sans") + 
  facet_grid(. ~ sample, scales = "fixed") +
  scale_colour_manual(name="", values = samp.colors) +
  scale_x_continuous(expand = c(0.01, 0.05, 0.01, 0.05), labels = scales::number_format(accuracy = 1, scale = 1/1000, suffix = "k", big.mark = ",")) +
  scale_y_continuous(expand = c(0.01, 0.05, 0.1, 0.5), breaks = scales::extended_breaks(n = 6)) +
  ylab('Number of observed ASVs\n') +
  xlab('\nSequencing depth') +
  theme(legend.position = "none", 
        strip.text = element_text(face = "bold"),
        axis.title.x = element_text(size = 10, face = 'bold', colour = 'black'),
        axis.title.y = element_text(size = 10, face = 'bold', colour = 'black'),
        axis.text.x = element_text(size = 8, colour = 'black'),
        axis.text.y = element_text(size = 8, colour = 'black'),
        aspect.ratio = 1)
gg.rarecurve 

gg.rarecurve + 
  get_legend(
    ggplot(data = tb.metad, aes(x = 1, y = sample, color = sample)) +
      geom_point() +   
      theme_bw(base_family = "Liberation Sans") + 
      scale_color_manual(values = samp.colors) + 
      guides(color = guide_legend(title = "", order = 1, override.aes = list(shape = 22, fill = samp.colors, color = "black", size = 5))) +
      theme(legend.justification = c(0, 0.5),
            legend.position = "right", 
            legend.text = element_text(face = "bold"))
  ) + 
  plot_layout(ncol = 2, nrow = 1, widths = c(1,.33)) -> gg.rarecurve.leg
gg.rarecurve.leg

ggsave(filename = paste0(path, "figures/svg/RareCurve.svg"), 
       plot = gg.rarecurve.leg, 
       dpi = 1200,
       width = 4000 * 3.5,
       height = 4000 * 1,
       units = "px")

ggsave(filename = paste0(path, "figures/png/RareCurve.png"), 
       plot = gg.rarecurve.leg, 
       dpi = 1200,
       width = 4000 * 3.5,
       height = 4000 * 1,
       units = "px")

# Perfil taxonomico -------------------------------------------------------

fun.tb.glom.ind <- function(my.ps.table, my.ps.table.tss, group) {
  
  # ABS
  tb.glom.k.abs <- tax_glom(my.ps.table, taxrank="Kingdom"); tb.glom.k.abs <- merge(tax_table(tb.glom.k.abs), otu_table(tb.glom.k.abs), by = "row.names", all = T)[-1] %>% mutate(RowSum = rowSums(select(., where(is.numeric)))) %>% arrange(-RowSum) %>% select(-RowSum)
  tb.glom.p.abs <- tax_glom(my.ps.table, taxrank="Phylum"); tb.glom.p.abs <- merge(tax_table(tb.glom.p.abs), otu_table(tb.glom.p.abs), by = "row.names", all = T)[-1] %>% mutate(RowSum = rowSums(select(., where(is.numeric)))) %>% arrange(-RowSum) %>% select(-RowSum)
  tb.glom.c.abs <- tax_glom(my.ps.table, taxrank="Class"); tb.glom.c.abs <- merge(tax_table(tb.glom.c.abs), otu_table(tb.glom.c.abs), by = "row.names", all = T)[-1] %>% mutate(RowSum = rowSums(select(., where(is.numeric)))) %>% arrange(-RowSum) %>% select(-RowSum)
  tb.glom.o.abs <- tax_glom(my.ps.table, taxrank="Order"); tb.glom.o.abs <- merge(tax_table(tb.glom.o.abs), otu_table(tb.glom.o.abs), by = "row.names", all = T)[-1] %>% mutate(RowSum = rowSums(select(., where(is.numeric)))) %>% arrange(-RowSum) %>% select(-RowSum)
  tb.glom.f.abs <- tax_glom(my.ps.table, taxrank="Family"); tb.glom.f.abs <- merge(tax_table(tb.glom.f.abs), otu_table(tb.glom.f.abs), by = "row.names", all = T)[-1] %>% mutate(RowSum = rowSums(select(., where(is.numeric)))) %>% arrange(-RowSum) %>% select(-RowSum)
  tb.glom.g.abs <- tax_glom(my.ps.table, taxrank="Genus"); tb.glom.g.abs <- merge(tax_table(tb.glom.g.abs), otu_table(tb.glom.g.abs), by = "row.names", all = T)[-1] %>% mutate(RowSum = rowSums(select(., where(is.numeric)))) %>% arrange(-RowSum) %>% select(-RowSum)
  tb.glom.s.abs <- tax_glom(my.ps.table, taxrank="Species"); tb.glom.s.abs <- merge(tax_table(tb.glom.s.abs), otu_table(tb.glom.s.abs), by = "row.names", all = T)[-1] %>% mutate(RowSum = rowSums(select(., where(is.numeric)))) %>% arrange(-RowSum) %>% select(-RowSum)
  
  # REL
  tb.glom.k <- tax_glom(my.ps.table.tss, taxrank="Kingdom"); tb.glom.k <- merge(tax_table(tb.glom.k), otu_table(tb.glom.k), by = "row.names", all = T)[-1] %>% mutate(RowSum = rowSums(select(., where(is.numeric)))) %>% arrange(-RowSum) %>% select(-RowSum)
  tb.glom.p <- tax_glom(my.ps.table.tss, taxrank="Phylum"); tb.glom.p <- merge(tax_table(tb.glom.p), otu_table(tb.glom.p), by = "row.names", all = T)[-1] %>% mutate(RowSum = rowSums(select(., where(is.numeric)))) %>% arrange(-RowSum) %>% select(-RowSum)
  tb.glom.c <- tax_glom(my.ps.table.tss, taxrank="Class"); tb.glom.c <- merge(tax_table(tb.glom.c), otu_table(tb.glom.c), by = "row.names", all = T)[-1] %>% mutate(RowSum = rowSums(select(., where(is.numeric)))) %>% arrange(-RowSum) %>% select(-RowSum)
  tb.glom.o <- tax_glom(my.ps.table.tss, taxrank="Order"); tb.glom.o <- merge(tax_table(tb.glom.o), otu_table(tb.glom.o), by = "row.names", all = T)[-1] %>% mutate(RowSum = rowSums(select(., where(is.numeric)))) %>% arrange(-RowSum) %>% select(-RowSum)
  tb.glom.f <- tax_glom(my.ps.table.tss, taxrank="Family"); tb.glom.f <- merge(tax_table(tb.glom.f), otu_table(tb.glom.f), by = "row.names", all = T)[-1] %>% mutate(RowSum = rowSums(select(., where(is.numeric)))) %>% arrange(-RowSum) %>% select(-RowSum)
  tb.glom.g <- tax_glom(my.ps.table.tss, taxrank="Genus"); tb.glom.g <- merge(tax_table(tb.glom.g), otu_table(tb.glom.g), by = "row.names", all = T)[-1] %>% mutate(RowSum = rowSums(select(., where(is.numeric)))) %>% arrange(-RowSum) %>% select(-RowSum)
  tb.glom.s <- tax_glom(my.ps.table.tss, taxrank="Species"); tb.glom.s <- merge(tax_table(tb.glom.s), otu_table(tb.glom.s), by = "row.names", all = T)[-1] %>% mutate(RowSum = rowSums(select(., where(is.numeric)))) %>% arrange(-RowSum) %>% select(-RowSum)
  
  ls.ann <- 
    list(
      "Kingdom" = tb.glom.k.abs[, c(1:1,8:dim(tb.glom.k.abs)[2]) ],
      "Phylum" = tb.glom.p.abs[, c(1:2,8:dim(tb.glom.p.abs)[2]) ],
      "Class" = tb.glom.c.abs[, c(1:3,8:dim(tb.glom.c.abs)[2]) ],
      "Order" = tb.glom.o.abs[, c(1:4,8:dim(tb.glom.o.abs)[2]) ],
      "Family" = tb.glom.f.abs[, c(1:5,8:dim(tb.glom.f.abs)[2]) ],
      "Genus" = tb.glom.g.abs[, c(1:6,8:dim(tb.glom.g.abs)[2]) ],
      "Species" = tb.glom.s.abs[, c(1:7,8:dim(tb.glom.s.abs)[2]) ],
      "%Kingdom" = tb.glom.k[, c(1:1,8:dim(tb.glom.k)[2]) ],
      "%Phylum" = tb.glom.p[, c(1:2,8:dim(tb.glom.p)[2]) ],
      "%Class" = tb.glom.c[, c(1:3,8:dim(tb.glom.c)[2]) ],
      "%Order" = tb.glom.o[, c(1:4,8:dim(tb.glom.o)[2]) ],
      "%Family" = tb.glom.f[, c(1:5,8:dim(tb.glom.f)[2]) ],
      "%Genus" = tb.glom.g[, c(1:6,8:dim(tb.glom.g)[2]) ],
      "%Species" = tb.glom.s[, c(1:7,8:dim(tb.glom.s)[2]) ]
    )
  
  openxlsx::write.xlsx(x = ls.ann, file = paste0(path, "tables/TaxCountSample_", group, ".xlsx"), rowNames = F)
  
}

fun.tb.glom.ind(ps.table.bac, ps.table.bac.tss, "16S")
fun.tb.glom.ind(ps.table.fun, ps.table.fun.tss, "ITS")

fun.tb.glom.gp <- function(my.ps.table, my.ps.table.tss, amp, group) {
  
  # ABS (Group)
  tb.glom.k.abs.gp <- merge(data.frame(check.names = F, tax_table(tax_glom(merge_samples(my.ps.table, group, fun=sum), taxrank="Kingdom")))[1:1],
                            data.frame(check.names = F, t(otu_table(tax_glom(merge_samples(my.ps.table, group, fun=sum), taxrank="Kingdom")))), by = 0)[-1] %>% mutate(RowSum = rowSums(select(., where(is.numeric)))) %>% arrange(-RowSum) %>% select(-RowSum)
  tb.glom.p.abs.gp <- merge(data.frame(check.names = F, tax_table(tax_glom(merge_samples(my.ps.table, group, fun=sum), taxrank="Phylum")))[1:2],
                            data.frame(check.names = F, t(otu_table(tax_glom(merge_samples(my.ps.table, group, fun=sum), taxrank="Phylum")))), by = 0)[-1] %>% mutate(RowSum = rowSums(select(., where(is.numeric)))) %>% arrange(-RowSum) %>% select(-RowSum)
  tb.glom.c.abs.gp <- merge(data.frame(check.names = F, tax_table(tax_glom(merge_samples(my.ps.table, group, fun=sum), taxrank="Class")))[1:3],
                            data.frame(check.names = F, t(otu_table(tax_glom(merge_samples(my.ps.table, group, fun=sum), taxrank="Class")))), by = 0)[-1] %>% mutate(RowSum = rowSums(select(., where(is.numeric)))) %>% arrange(-RowSum) %>% select(-RowSum)
  tb.glom.o.abs.gp <- merge(data.frame(check.names = F, tax_table(tax_glom(merge_samples(my.ps.table, group, fun=sum), taxrank="Order")))[1:4],
                            data.frame(check.names = F, t(otu_table(tax_glom(merge_samples(my.ps.table, group, fun=sum), taxrank="Order")))), by = 0)[-1] %>% mutate(RowSum = rowSums(select(., where(is.numeric)))) %>% arrange(-RowSum) %>% select(-RowSum)
  tb.glom.f.abs.gp <- merge(data.frame(check.names = F, tax_table(tax_glom(merge_samples(my.ps.table, group, fun=sum), taxrank="Family")))[1:5],
                            data.frame(check.names = F, t(otu_table(tax_glom(merge_samples(my.ps.table, group, fun=sum), taxrank="Family")))), by = 0)[-1] %>% mutate(RowSum = rowSums(select(., where(is.numeric)))) %>% arrange(-RowSum) %>% select(-RowSum)
  tb.glom.g.abs.gp <- merge(data.frame(check.names = F, tax_table(tax_glom(merge_samples(my.ps.table, group, fun=sum), taxrank="Genus")))[1:6],
                            data.frame(check.names = F, t(otu_table(tax_glom(merge_samples(my.ps.table, group, fun=sum), taxrank="Genus")))), by = 0)[-1] %>% mutate(RowSum = rowSums(select(., where(is.numeric)))) %>% arrange(-RowSum) %>% select(-RowSum)
  tb.glom.s.abs.gp <- merge(data.frame(check.names = F, tax_table(tax_glom(merge_samples(my.ps.table, group, fun=sum), taxrank="Species")))[1:7],
                            data.frame(check.names = F, t(otu_table(tax_glom(merge_samples(my.ps.table, group, fun=sum), taxrank="Species")))), by = 0)[-1] %>% mutate(RowSum = rowSums(select(., where(is.numeric)))) %>% arrange(-RowSum) %>% select(-RowSum)
  
  # REL (Group)
  tb.glom.k.gp <- merge(data.frame(check.names = F, tax_table(phyloseq_standardize_otu_abundance(tax_glom(merge_samples(my.ps.table.tss, group, fun=sum), taxrank="Kingdom"))))[1:1],
                        data.frame(check.names = F, t(otu_table(phyloseq_standardize_otu_abundance(tax_glom(merge_samples(my.ps.table.tss, group, fun=sum), taxrank="Kingdom"))))), by = 0)[-1] %>% mutate(RowSum = rowSums(select(., where(is.numeric)))) %>% arrange(-RowSum) %>% select(-RowSum)
  tb.glom.p.gp <- merge(data.frame(check.names = F, tax_table(phyloseq_standardize_otu_abundance(tax_glom(merge_samples(my.ps.table.tss, group, fun=sum), taxrank="Phylum"))))[1:2],
                        data.frame(check.names = F, t(otu_table(phyloseq_standardize_otu_abundance(tax_glom(merge_samples(my.ps.table.tss, group, fun=sum), taxrank="Phylum"))))), by = 0)[-1] %>% mutate(RowSum = rowSums(select(., where(is.numeric)))) %>% arrange(-RowSum) %>% select(-RowSum)
  tb.glom.c.gp <- merge(data.frame(check.names = F, tax_table(phyloseq_standardize_otu_abundance(tax_glom(merge_samples(my.ps.table.tss, group, fun=sum), taxrank="Class"))))[1:3],
                        data.frame(check.names = F, t(otu_table(phyloseq_standardize_otu_abundance(tax_glom(merge_samples(my.ps.table.tss, group, fun=sum), taxrank="Class"))))), by = 0)[-1] %>% mutate(RowSum = rowSums(select(., where(is.numeric)))) %>% arrange(-RowSum) %>% select(-RowSum)
  tb.glom.o.gp <- merge(data.frame(check.names = F, tax_table(phyloseq_standardize_otu_abundance(tax_glom(merge_samples(my.ps.table.tss, group, fun=sum), taxrank="Order"))))[1:4],
                        data.frame(check.names = F, t(otu_table(phyloseq_standardize_otu_abundance(tax_glom(merge_samples(my.ps.table.tss, group, fun=sum), taxrank="Order"))))), by = 0)[-1] %>% mutate(RowSum = rowSums(select(., where(is.numeric)))) %>% arrange(-RowSum) %>% select(-RowSum)
  tb.glom.f.gp <- merge(data.frame(check.names = F, tax_table(phyloseq_standardize_otu_abundance(tax_glom(merge_samples(my.ps.table.tss, group, fun=sum), taxrank="Family"))))[1:5],
                        data.frame(check.names = F, t(otu_table(phyloseq_standardize_otu_abundance(tax_glom(merge_samples(my.ps.table.tss, group, fun=sum), taxrank="Family"))))), by = 0)[-1] %>% mutate(RowSum = rowSums(select(., where(is.numeric)))) %>% arrange(-RowSum) %>% select(-RowSum)
  tb.glom.g.gp <- merge(data.frame(check.names = F, tax_table(phyloseq_standardize_otu_abundance(tax_glom(merge_samples(my.ps.table.tss, group, fun=sum), taxrank="Genus"))))[1:6],
                        data.frame(check.names = F, t(otu_table(phyloseq_standardize_otu_abundance(tax_glom(merge_samples(my.ps.table.tss, group, fun=sum), taxrank="Genus"))))), by = 0)[-1] %>% mutate(RowSum = rowSums(select(., where(is.numeric)))) %>% arrange(-RowSum) %>% select(-RowSum)
  tb.glom.s.gp <- merge(data.frame(check.names = F, tax_table(phyloseq_standardize_otu_abundance(tax_glom(merge_samples(my.ps.table.tss, group, fun=sum), taxrank="Species"))))[1:7],
                        data.frame(check.names = F, t(otu_table(phyloseq_standardize_otu_abundance(tax_glom(merge_samples(my.ps.table.tss, group, fun=sum), taxrank="Species"))))), by = 0)[-1] %>% mutate(RowSum = rowSums(select(., where(is.numeric)))) %>% arrange(-RowSum) %>% select(-RowSum)
  
  ls.ann <- 
    list(
      "Kingdom" = tb.glom.k.abs.gp,
      "Phylum" = tb.glom.p.abs.gp,
      "Class" = tb.glom.c.abs.gp,
      "Order" = tb.glom.o.abs.gp,
      "Family" = tb.glom.f.abs.gp,
      "Genus" = tb.glom.g.abs.gp,
      "Species" = tb.glom.s.abs.gp,
      "%Kingdom" = tb.glom.k.gp,
      "%Phylum" = tb.glom.p.gp,
      "%Class" = tb.glom.c.gp,
      "%Order" = tb.glom.o.gp,
      "%Family" = tb.glom.f.gp,
      "%Genus" = tb.glom.g.gp,
      "%Species" = tb.glom.s.gp
    )
  
  openxlsx::write.xlsx(x = ls.ann, file = paste0(path, "tables/TaxCountGroup-", str_to_title(group), "_", amp, ".xlsx"), rowNames = F)
  
}

fun.tb.glom.gp(ps.table.bac, ps.table.bac.tss, "16S", "species")
fun.tb.glom.gp(ps.table.fun, ps.table.fun.tss, "ITS", "species")

fun.tb.glom.gp(ps.table.bac, ps.table.bac.tss, "16S", "sample")
fun.tb.glom.gp(ps.table.fun, ps.table.fun.tss, "ITS", "sample")

fun.tb.glom.gp(ps.table.bac, ps.table.bac.tss, "16S", "location")
fun.tb.glom.gp(ps.table.fun, ps.table.fun.tss, "ITS", "location")

# Taxa counts -------------------------------------------------------------

fun.tb.taxclass.gp <- function(my.ps.table, amp, group) {
  
  tb.taxclass.sum <- cbind(
    
    merge(data.frame(check.names = F, tax_table(tax_glom(merge_samples(my.ps.table, group, fun=sum), taxrank="Kingdom")))["Kingdom"],
          data.frame(check.names = F, t(otu_table(tax_glom(merge_samples(my.ps.table, group, fun=sum), taxrank="Kingdom")))),
          by = 0)[-1] %>% filter(!str_detect(Kingdom, "Unclassified$")) %>% select(-1) %>% colSums() %>% as.data.frame(check.names = F),
    
    merge(data.frame(check.names = F, tax_table(tax_glom(merge_samples(my.ps.table, group, fun=sum), taxrank="Phylum")))["Phylum"],
          data.frame(check.names = F, t(otu_table(tax_glom(merge_samples(my.ps.table, group, fun=sum), taxrank="Phylum")))),
          by = 0)[-1] %>% filter(!str_detect(Phylum, "Unclassified$")) %>% select(-1) %>% colSums() %>% as.data.frame(check.names = F),
    
    merge(data.frame(check.names = F, tax_table(tax_glom(merge_samples(my.ps.table, group, fun=sum), taxrank="Class")))["Class"],
          data.frame(check.names = F, t(otu_table(tax_glom(merge_samples(my.ps.table, group, fun=sum), taxrank="Class")))),
          by = 0)[-1] %>% filter(!str_detect(Class, "Unclassified$")) %>% select(-1) %>% colSums() %>% as.data.frame(check.names = F),
    
    merge(data.frame(check.names = F, tax_table(tax_glom(merge_samples(my.ps.table, group, fun=sum), taxrank="Order")))["Order"],
          data.frame(check.names = F, t(otu_table(tax_glom(merge_samples(my.ps.table, group, fun=sum), taxrank="Order")))),
          by = 0)[-1] %>% filter(!str_detect(Order, "Unclassified$")) %>% select(-1) %>% colSums() %>% as.data.frame(check.names = F),
    
    merge(data.frame(check.names = F, tax_table(tax_glom(merge_samples(my.ps.table, group, fun=sum), taxrank="Family")))["Family"],
          data.frame(check.names = F, t(otu_table(tax_glom(merge_samples(my.ps.table, group, fun=sum), taxrank="Family")))),
          by = 0)[-1] %>% filter(!str_detect(Family, "Unclassified$")) %>% select(-1) %>% colSums() %>% as.data.frame(check.names = F),
    
    merge(data.frame(check.names = F, tax_table(tax_glom(merge_samples(my.ps.table, group, fun=sum), taxrank="Genus")))["Genus"],
          data.frame(check.names = F, t(otu_table(tax_glom(merge_samples(my.ps.table, group, fun=sum), taxrank="Genus")))),
          by = 0)[-1] %>% filter(!str_detect(Genus, "Unclassified$")) %>% select(-1) %>% colSums() %>% as.data.frame(check.names = F),
    
    merge(data.frame(check.names = F, tax_table(tax_glom(merge_samples(my.ps.table, group, fun=sum), taxrank="Species")))["Species"],
          data.frame(check.names = F, t(otu_table(tax_glom(merge_samples(my.ps.table, group, fun=sum), taxrank="Species")))),
          by = 0)[-1] %>% filter(!str_detect(Species, "Unclassified$")) %>% select(-1) %>% colSums() %>% as.data.frame(check.names = F)
    
  )
  
  tb.taxclass.unq <- cbind(
    
    merge(data.frame(check.names = F, tax_table(tax_glom(merge_samples(my.ps.table, group, fun=sum), taxrank="Kingdom")))["Kingdom"],
          data.frame(check.names = F, t(otu_table(tax_glom(merge_samples(my.ps.table, group, fun=sum), taxrank="Kingdom")))),
          by = 0)[-1] %>% filter(!str_detect(Kingdom, "Unclassified$")) %>% select(-1) %>% mutate_all(~ ifelse(. > 0, 1, .)) %>% colSums() %>% as.data.frame(check.names = F),
    
    merge(data.frame(check.names = F, tax_table(tax_glom(merge_samples(my.ps.table, group, fun=sum), taxrank="Phylum")))["Phylum"],
          data.frame(check.names = F, t(otu_table(tax_glom(merge_samples(my.ps.table, group, fun=sum), taxrank="Phylum")))),
          by = 0)[-1] %>% filter(!str_detect(Phylum, "Unclassified$")) %>% select(-1) %>% mutate_all(~ ifelse(. > 0, 1, .)) %>% colSums() %>% as.data.frame(check.names = F),
    
    merge(data.frame(check.names = F, tax_table(tax_glom(merge_samples(my.ps.table, group, fun=sum), taxrank="Class")))["Class"],
          data.frame(check.names = F, t(otu_table(tax_glom(merge_samples(my.ps.table, group, fun=sum), taxrank="Class")))),
          by = 0)[-1] %>% filter(!str_detect(Class, "Unclassified$")) %>% select(-1) %>% mutate_all(~ ifelse(. > 0, 1, .)) %>% colSums() %>% as.data.frame(check.names = F),
    
    merge(data.frame(check.names = F, tax_table(tax_glom(merge_samples(my.ps.table, group, fun=sum), taxrank="Order")))["Order"],
          data.frame(check.names = F, t(otu_table(tax_glom(merge_samples(my.ps.table, group, fun=sum), taxrank="Order")))),
          by = 0)[-1] %>% filter(!str_detect(Order, "Unclassified$")) %>% select(-1) %>% mutate_all(~ ifelse(. > 0, 1, .)) %>% colSums() %>% as.data.frame(check.names = F),
    
    merge(data.frame(check.names = F, tax_table(tax_glom(merge_samples(my.ps.table, group, fun=sum), taxrank="Family")))["Family"],
          data.frame(check.names = F, t(otu_table(tax_glom(merge_samples(my.ps.table, group, fun=sum), taxrank="Family")))),
          by = 0)[-1] %>% filter(!str_detect(Family, "Unclassified$")) %>% select(-1) %>% mutate_all(~ ifelse(. > 0, 1, .)) %>% colSums() %>% as.data.frame(check.names = F),
    
    merge(data.frame(check.names = F, tax_table(tax_glom(merge_samples(my.ps.table, group, fun=sum), taxrank="Genus")))["Genus"],
          data.frame(check.names = F, t(otu_table(tax_glom(merge_samples(my.ps.table, group, fun=sum), taxrank="Genus")))),
          by = 0)[-1] %>% filter(!str_detect(Genus, "Unclassified$")) %>% select(-1) %>% mutate_all(~ ifelse(. > 0, 1, .)) %>% colSums() %>% as.data.frame(check.names = F),
    
    merge(data.frame(check.names = F, tax_table(tax_glom(merge_samples(my.ps.table, group, fun=sum), taxrank="Species")))["Species"],
          data.frame(check.names = F, t(otu_table(tax_glom(merge_samples(my.ps.table, group, fun=sum), taxrank="Species")))),
          by = 0)[-1] %>% filter(!str_detect(Species, "Unclassified$")) %>% select(-1) %>% mutate_all(~ ifelse(. > 0, 1, .)) %>% colSums() %>% as.data.frame(check.names = F)
    
  )
  
  names(tb.taxclass.sum) <- c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species")
  names(tb.taxclass.unq) <- c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species")
  
  ls.ann <- 
    list(
      "Total" = tb.taxclass.sum,
      "Uniques" = tb.taxclass.unq
    )
  
  openxlsx::write.xlsx(x = ls.ann, file = paste0(path, "tables/TaxCountSummary-", str_to_title(group), "_", amp, ".xlsx"), rowNames = T)
  
}

fun.tb.taxclass.gp(ps.table.bac, "16S", "species")
fun.tb.taxclass.gp(ps.table.fun, "ITS", "species")

fun.tb.taxclass.gp(ps.table.bac, "16S", "sample")
fun.tb.taxclass.gp(ps.table.fun, "ITS", "sample")

fun.tb.taxclass.gp(ps.table.bac, "16S", "location")
fun.tb.taxclass.gp(ps.table.fun, "ITS", "location")

# Venn Diagram ------------------------------------------------------------

## Factor: Samples --------------------------------------------------------

fun.venn.smp <- function(my.ps.table, amp) {
  
  # ASVs
  
  ps.venn <- merge_samples(my.ps.table, "sample", fun=sum)
  tb.venn <- data.frame(check.names = F, t(ps.venn@otu_table)) %>% rownames_to_column(var = "ID")
  names(tb.venn)
  
  ls.venn <- list(
    Leaves = tb.venn %>% filter(`Leaves` != 0) %>% pull(ID), 
    Roots = tb.venn %>% filter(`Roots` != 0) %>% pull(ID), 
    Rhizosphere = tb.venn %>% filter(`Rhizosphere` != 0) %>% pull(ID), 
    `Bulk Soil` = tb.venn %>% filter(`Bulk Soil` != 0) %>% pull(ID)
  )
  
  ggsave(filename = paste0(path, "figures/png/VennDiagram/VennDiagramSample-", amp, "-ASVs.png"), 
         plot = ggvenn(ls.venn, fill_color = unname(samp.colors), stroke_size = 0.5, set_name_size = 4, digits = 2, text_size = 2.5), 
         bg = "white",
         dpi = 1200,
         width = 1500*4,
         height = 1500*4,
         units = "px")
  
  ggsave(filename = paste0(path, "figures/svg/VennDiagram/VennDiagramSample-", amp, "-ASVs.svg"), 
         plot = ggvenn(ls.venn, fill_color = unname(samp.colors), stroke_size = 0.5, set_name_size = 4, digits = 2, text_size = 2.5), 
         bg = "white",
         dpi = 1200,
         width = 1500*4,
         height = 1500*4,
         device = "svg",
         units = "px")
  
  # Family
  
  ps.venn <- merge_samples(tax_glom(my.ps.table, taxrank="Family"), "sample", fun=sum)
  tb.venn <- data.frame(check.names = F, t(ps.venn@otu_table)) %>% rownames_to_column(var = "ID")
  names(tb.venn)
  
  ls.venn <- list(
    Leaves = tb.venn %>% filter(`Leaves` != 0) %>% pull(ID), 
    Roots = tb.venn %>% filter(`Roots` != 0) %>% pull(ID), 
    Rhizosphere = tb.venn %>% filter(`Rhizosphere` != 0) %>% pull(ID), 
    `Bulk Soil` = tb.venn %>% filter(`Bulk Soil` != 0) %>% pull(ID)
  )
  
  ggsave(filename = paste0(path, "figures/png/VennDiagram/VennDiagramSample-", amp, "-Family.png"), 
         plot = ggvenn(ls.venn, fill_color = unname(samp.colors), stroke_size = 0.5, set_name_size = 4, digits = 2, text_size = 2.5), 
         bg = "white",
         dpi = 1200,
         width = 1500*4,
         height = 1500*4,
         units = "px")
  
  ggsave(filename = paste0(path, "figures/svg/VennDiagram/VennDiagramSample-", amp, "-Family.svg"), 
         plot = ggvenn(ls.venn, fill_color = unname(samp.colors), stroke_size = 0.5, set_name_size = 4, digits = 2, text_size = 2.5), 
         bg = "white",
         dpi = 1200,
         width = 1500*4,
         height = 1500*4,
         device = "svg",
         units = "px")
  
  # Phylum
  
  ps.venn <- merge_samples(tax_glom(my.ps.table, taxrank="Phylum"), "sample", fun=sum)
  tb.venn <- data.frame(check.names = F, t(ps.venn@otu_table)) %>% rownames_to_column(var = "ID")
  names(tb.venn)
  
  ls.venn <- list(
    Leaves = tb.venn %>% filter(`Leaves` != 0) %>% pull(ID), 
    Roots = tb.venn %>% filter(`Roots` != 0) %>% pull(ID), 
    Rhizosphere = tb.venn %>% filter(`Rhizosphere` != 0) %>% pull(ID), 
    `Bulk Soil` = tb.venn %>% filter(`Bulk Soil` != 0) %>% pull(ID)
  )
  
  ggsave(filename = paste0(path, "figures/png/VennDiagram/VennDiagramSample-", amp, "-Phylum.png"), 
         plot = ggvenn(ls.venn, fill_color = unname(samp.colors), stroke_size = 0.5, set_name_size = 4, digits = 2, text_size = 2.5), 
         bg = "white",
         dpi = 1200,
         width = 1500*4,
         height = 1500*4,
         units = "px")
  
  ggsave(filename = paste0(path, "figures/svg/VennDiagram/VennDiagramSample-", amp, "-Phylum.svg"), 
         plot = ggvenn(ls.venn, fill_color = unname(samp.colors), stroke_size = 0.5, set_name_size = 4, digits = 2, text_size = 2.5), 
         bg = "white",
         dpi = 1200,
         width = 1500*4,
         height = 1500*4,
         device = "svg",
         units = "px")
  
}

fun.venn.smp(ps.table.bac, "16S")
fun.venn.smp(ps.table.fun, "ITS")

fun.venn.by.smp <- function(my.ps.table, amp, sample) {
  
  # ASVs
  
  ps.venn <- merge_samples(my.ps.table, "species", fun=sum)
  tb.venn <- data.frame(check.names = F, t(ps.venn@otu_table)) %>% rownames_to_column(var = "ID")
  names(tb.venn)
  
  ls.venn <- list(
    `E. guineensis` = tb.venn %>% filter(`E. guineensis` != 0) %>% pull(ID),
    `OxG Hybrid` = tb.venn %>% filter(`OxG Hybrid` != 0) %>% pull(ID)
  )
  
  ggsave(filename = paste0(path, "figures/png/VennDiagram/VennDiagramSpecies-", sample,"-", amp, "-ASVs.png"), 
         plot = ggvenn(ls.venn, fill_color = unname(spec.colors), stroke_size = 0.5, set_name_size = 4), 
         bg = "white",
         dpi = 1200,
         width = 1500*4,
         height = 1500*4,
         units = "px")
  
  ggsave(filename = paste0(path, "figures/svg/VennDiagram/VennDiagramSpecies-", sample,"-", amp, "-ASVs.svg"), 
         plot = ggvenn(ls.venn, fill_color = unname(spec.colors), stroke_size = 0.5, set_name_size = 4), 
         bg = "white",
         dpi = 1200,
         width = 1500*4,
         height = 1500*4,
         device = "svg",
         units = "px")
  
  ps.venn <- merge_samples(my.ps.table, "location", fun=sum)
  tb.venn <- data.frame(check.names = F, t(ps.venn@otu_table)) %>% rownames_to_column(var = "ID")
  names(tb.venn)
  
  ls.venn <- list(
    `Santa Marta` = tb.venn %>% filter(`Santa Marta` != 0) %>% pull(ID), 
    `El Diamante` = tb.venn %>% filter(`El Diamante` != 0) %>% pull(ID)
  )
  
  ggsave(filename = paste0(path, "figures/png/VennDiagram/VennDiagramLocation-", sample,"-", amp, "-ASVs.png"), 
         plot = ggvenn(ls.venn, fill_color = unname(loca.colors), stroke_size = 0.5, set_name_size = 4), 
         bg = "white",
         dpi = 1200,
         width = 1500*4,
         height = 1500*4,
         units = "px")
  
  ggsave(filename = paste0(path, "figures/svg/VennDiagram/VennDiagramLocation-", sample,"-", amp, "-ASVs.svg"), 
         plot = ggvenn(ls.venn, fill_color = unname(loca.colors), stroke_size = 0.5, set_name_size = 4), 
         bg = "white",
         dpi = 1200,
         width = 1500*4,
         height = 1500*4, 
         device = "svg",
         units = "px")
  
  # Family
  
  ps.venn <- merge_samples(tax_glom(my.ps.table, taxrank="Family"), "species", fun=sum)
  tb.venn <- data.frame(check.names = F, t(ps.venn@otu_table)) %>% rownames_to_column(var = "ID")
  names(tb.venn)
  
  ls.venn <- list(
    `E. guineensis` = tb.venn %>% filter(`E. guineensis` != 0) %>% pull(ID),
    `OxG Hybrid` = tb.venn %>% filter(`OxG Hybrid` != 0) %>% pull(ID)
  )
  
  ggsave(filename = paste0(path, "figures/png/VennDiagram/VennDiagramSpecies-", sample,"-", amp, "-Family.png"), 
         plot = ggvenn(ls.venn, fill_color = unname(spec.colors), stroke_size = 0.5, set_name_size = 4), 
         bg = "white",
         dpi = 1200,
         width = 1500*4,
         height = 1500*4,
         units = "px")
  
  ggsave(filename = paste0(path, "figures/svg/VennDiagram/VennDiagramSpecies-", sample,"-", amp, "-Family.svg"), 
         plot = ggvenn(ls.venn, fill_color = unname(spec.colors), stroke_size = 0.5, set_name_size = 4), 
         bg = "white",
         dpi = 1200,
         width = 1500*4,
         height = 1500*4, 
         device = "svg",
         units = "px")
  
  ps.venn <- merge_samples(tax_glom(my.ps.table, taxrank="Family"), "location", fun=sum)
  tb.venn <- data.frame(check.names = F, t(ps.venn@otu_table)) %>% rownames_to_column(var = "ID")
  names(tb.venn)
  
  ls.venn <- list(
    `Santa Marta` = tb.venn %>% filter(`Santa Marta` != 0) %>% pull(ID), 
    `El Diamante` = tb.venn %>% filter(`El Diamante` != 0) %>% pull(ID)
  )
  
  ggsave(filename = paste0(path, "figures/png/VennDiagram/VennDiagramLocation-", sample,"-", amp, "-Family.png"), 
         plot = ggvenn(ls.venn, fill_color = unname(loca.colors), stroke_size = 0.5, set_name_size = 4), 
         bg = "white",
         dpi = 1200,
         width = 1500*4,
         height = 1500*4,
         units = "px")
  
  ggsave(filename = paste0(path, "figures/svg/VennDiagram/VennDiagramLocation-", sample,"-", amp, "-Family.svg"), 
         plot = ggvenn(ls.venn, fill_color = unname(loca.colors), stroke_size = 0.5, set_name_size = 4), 
         bg = "white",
         dpi = 1200,
         width = 1500*4,
         height = 1500*4, 
         device = "svg",
         units = "px")
  
  # Phylum
  
  ps.venn <- merge_samples(tax_glom(my.ps.table, taxrank="Phylum"), "species", fun=sum)
  tb.venn <- data.frame(check.names = F, t(ps.venn@otu_table)) %>% rownames_to_column(var = "ID")
  names(tb.venn)
  
  ls.venn <- list(
    `E. guineensis` = tb.venn %>% filter(`E. guineensis` != 0) %>% pull(ID),
    `OxG Hybrid` = tb.venn %>% filter(`OxG Hybrid` != 0) %>% pull(ID)
  )
  
  ggsave(filename = paste0(path, "figures/png/VennDiagram/VennDiagramSpecies-", sample,"-", amp, "-Phylum.png"), 
         plot = ggvenn(ls.venn, fill_color = unname(spec.colors), stroke_size = 0.5, set_name_size = 4), 
         bg = "white",
         dpi = 1200,
         width = 1500*4,
         height = 1500*4,
         units = "px")
  
  ggsave(filename = paste0(path, "figures/svg/VennDiagram/VennDiagramSpecies-", sample,"-", amp, "-Phylum.svg"), 
         plot = ggvenn(ls.venn, fill_color = unname(spec.colors), stroke_size = 0.5, set_name_size = 4), 
         bg = "white",
         dpi = 1200,
         width = 1500*4,
         height = 1500*4,
         device = "svg",
         units = "px")
  
  ps.venn <- merge_samples(tax_glom(my.ps.table, taxrank="Phylum"), "location", fun=sum)
  tb.venn <- data.frame(check.names = F, t(ps.venn@otu_table)) %>% rownames_to_column(var = "ID")
  names(tb.venn)
  
  ls.venn <- list(
    `Santa Marta` = tb.venn %>% filter(`Santa Marta` != 0) %>% pull(ID), 
    `El Diamante` = tb.venn %>% filter(`El Diamante` != 0) %>% pull(ID)
  )
  
  ggsave(filename = paste0(path, "figures/png/VennDiagram/VennDiagramLocation-", sample,"-", amp, "-Phylum.png"), 
         plot = ggvenn(ls.venn, fill_color = unname(loca.colors), stroke_size = 0.5, set_name_size = 4), 
         bg = "white",
         dpi = 1200,
         width = 1500*4,
         height = 1500*4,
         units = "px")
  
  ggsave(filename = paste0(path, "figures/svg/VennDiagram/VennDiagramLocation-", sample,"-", amp, "-Phylum.svg"), 
         plot = ggvenn(ls.venn, fill_color = unname(loca.colors), stroke_size = 0.5, set_name_size = 4), 
         bg = "white",
         dpi = 1200,
         width = 1500*4,
         height = 1500*4,
         device = "svg",
         units = "px")
  
}

fun.venn.by.smp(subset_samples(ps.table.bac, sample == "Leaves"), "16S", "LV")
fun.venn.by.smp(subset_samples(ps.table.bac, sample == "Roots"), "16S", "RT")
fun.venn.by.smp(subset_samples(ps.table.bac, sample == "Rhizosphere"), "16S", "RZ")
fun.venn.by.smp(subset_samples(ps.table.bac, sample == "Bulk Soil"), "16S", "BS")

fun.venn.by.smp(subset_samples(ps.table.fun, sample == "Leaves"), "ITS", "LV")
fun.venn.by.smp(subset_samples(ps.table.fun, sample == "Roots"), "ITS", "RT")
fun.venn.by.smp(subset_samples(ps.table.fun, sample == "Rhizosphere"), "ITS", "RZ")
fun.venn.by.smp(subset_samples(ps.table.fun, sample == "Bulk Soil"), "ITS", "BS")

# Taxabar (Samples) -------------------------------------------------------

tb.glom.p.abs <- tax_glom(ps.table, taxrank="Phylum"); tb.glom.p.abs <- merge(tax_table(tb.glom.p.abs), otu_table(tb.glom.p.abs), by = "row.names", all = T)[-1]
tb.glom.c.abs <- tax_glom(ps.table, taxrank="Class"); tb.glom.c.abs <- merge(tax_table(tb.glom.c.abs), otu_table(tb.glom.c.abs), by = "row.names", all = T)[-1]
tb.glom.o.abs <- tax_glom(ps.table, taxrank="Order"); tb.glom.o.abs <- merge(tax_table(tb.glom.o.abs), otu_table(tb.glom.o.abs), by = "row.names", all = T)[-1]
tb.glom.f.abs <- tax_glom(ps.table, taxrank="Family"); tb.glom.f.abs <- merge(tax_table(tb.glom.f.abs), otu_table(tb.glom.f.abs), by = "row.names", all = T)[-1]
tb.glom.g.abs <- tax_glom(ps.table, taxrank="Genus"); tb.glom.g.abs <- merge(tax_table(tb.glom.g.abs), otu_table(tb.glom.g.abs), by = "row.names", all = T)[-1]

# Bacteria

ranks <- c("Phylum", "Class", "Order", "Family", "Genus")

tb.taxabar <- list(
  tb.glom.p.abs[tb.glom.p.abs$Kingdom != "k: Fungi", c(2, 8:ncol(tb.glom.p.abs))] %>% mutate_if(is.numeric, ~ ./sum(.)),
  tb.glom.c.abs[tb.glom.c.abs$Kingdom != "k: Fungi", c(2:3, 8:ncol(tb.glom.c.abs))] %>% mutate_if(is.numeric, ~ ./sum(.)),
  tb.glom.o.abs[tb.glom.o.abs$Kingdom != "k: Fungi", c(2:4, 8:ncol(tb.glom.o.abs))] %>% mutate_if(is.numeric, ~ ./sum(.)),
  tb.glom.f.abs[tb.glom.f.abs$Kingdom != "k: Fungi", c(2:5, 8:ncol(tb.glom.f.abs))] %>% mutate_if(is.numeric, ~ ./sum(.)),
  tb.glom.g.abs[tb.glom.g.abs$Kingdom != "k: Fungi", c(2:6, 8:ncol(tb.glom.g.abs))] %>% mutate_if(is.numeric, ~ ./sum(.))
)

ggTaxbar.plots.bac <- list()

for (i in seq_along(ranks)) {
  
  tmp.rank <- ranks[[i]]
  tmp.tb.glom <- tb.taxabar[[i]]
  
  tmp.tb.glom <- tmp.tb.glom %>% 
    unite("taxa", 1:i, sep = "; ") %>% 
    mutate("countSum" = rowSums(.[2:ncol(.)]),
           "taxa" = make.unique(taxa),
           "taxa" = str_replace_all(taxa, pattern = "__", replacement = ": "),
           "taxa" = str_replace_all(taxa, pattern = "_", replacement = " ")) %>% 
    arrange(., desc(countSum))
  
  top_in <- 30 ; top_out = top_in + 1
  
  tmp.tb.glom.top <- rbind(tmp.tb.glom[1:top_in, c(-ncol(tmp.tb.glom))], 
                           c("Others", colSums(tmp.tb.glom[top_out:nrow(tmp.tb.glom), 2:c(ncol(tmp.tb.glom)-1)]))) %>% 
    filter(complete.cases(.)) %>% 
    mutate("taxa" = factor(taxa, levels = taxa)) %>% 
    mutate_at(2:ncol(.), as.numeric) %>% 
    merge(x = melt(.), y = as.data.frame(check.names = F, ps.metad), by.x = "variable", by.y = "row.names")
  
  tmp.colors <- colorRampPalette(c(paletteer::paletteer_d("futurevisions::pegasi"),
                                   rev(paletteer::paletteer_d("MetBrewer::Signac"))))(length(unique(tmp.tb.glom.top$taxa)))
  names(tmp.colors) <- unique(tmp.tb.glom.top$taxa)
  tmp.colors["Others"] <- "black"
    
  ggTaxbar <- 
    ggplot(tmp.tb.glom.top, aes(fill = taxa, x = ID, y = value)) + 
    geom_bar(position = position_stack(reverse = F), stat = 'summary', fun = 'mean', width = .95) +
    theme_bw(base_family = "Liberation Sans") + 
    facet_grid(. ~ sample, scales = "free_x") +
    scale_y_continuous(expand = c(0.001, 0.005, 0.001, 0.005), labels = scales::percent_format(accuracy = 1)) +
    scale_x_discrete(expand = c(0.01, 0.5, 0.01, 0.5)) +
    scale_fill_manual(values = tmp.colors) +  
    labs(fill = tmp.rank) + xlab("") + ylab("Relative abundance (%)\n") +
    guides(fill=guide_legend(ncol = ifelse(length(unique(tmp.tb.glom.top$taxa)) > 10, 1, 1))) +
    theme(legend.position = "right", 
          legend.text = element_text(size = 9, colour = 'black', face = "italic"),
          legend.title = element_text(size = 10, colour = 'black', face = "bold"),
          strip.text = element_text(size = 9, colour = 'black', face = "bold"),
          axis.line.x = element_line(colour = 'black', linewidth = 0),
          axis.line.y = element_line(colour = 'black', linewidth = 0),
          axis.title.x = element_text(size = 10, face = 'bold', colour = 'black'),
          axis.title.y = element_text(size = 10, face = 'bold', colour = 'black'),
          axis.text.x = element_text(size = 8, colour = 'black', angle = 90, vjust = .5, hjust = 1),
          axis.text.y = element_text(size = 8, colour = 'black'))
  
  ggTaxbar <-
    ggTaxbar + theme(legend.position = "none") +
    plot_grid(get_legend(addSmallLegend(ggTaxbar)+theme(legend.justification = c(0, 0.5), legend.box.margin = margin(0, 0, 0, 0))), ncol = 1, align = "hv") +
    plot_layout(widths = c(2.5, 3), ncol = 2)
  
  print(ggTaxbar)
  
  ggTaxbar.plots.bac[[i]] <- ggTaxbar
  
}

# Fungi

ranks <- c("Phylum", "Class", "Order", "Family", "Genus")

tb.taxabar <- list(
  tb.glom.p.abs[tb.glom.p.abs$Kingdom == "k: Fungi", c(2, 8:ncol(tb.glom.p.abs))] %>% mutate_if(is.numeric, ~ ./sum(.)),
  tb.glom.c.abs[tb.glom.c.abs$Kingdom == "k: Fungi", c(2:3, 8:ncol(tb.glom.c.abs))] %>% mutate_if(is.numeric, ~ ./sum(.)),
  tb.glom.o.abs[tb.glom.o.abs$Kingdom == "k: Fungi", c(2:4, 8:ncol(tb.glom.o.abs))] %>% mutate_if(is.numeric, ~ ./sum(.)),
  tb.glom.f.abs[tb.glom.f.abs$Kingdom == "k: Fungi", c(2:5, 8:ncol(tb.glom.f.abs))] %>% mutate_if(is.numeric, ~ ./sum(.)),
  tb.glom.g.abs[tb.glom.g.abs$Kingdom == "k: Fungi", c(2:6, 8:ncol(tb.glom.g.abs))] %>% mutate_if(is.numeric, ~ ./sum(.))
)

ggTaxbar.plots.fun <- list()

for (i in seq_along(ranks)) {
  
  tmp.rank <- ranks[[i]]
  tmp.tb.glom <- tb.taxabar[[i]]
  
  tmp.tb.glom <- tmp.tb.glom %>% 
    unite("taxa", 1:i, sep = "; ") %>% 
    mutate("countSum" = rowSums(.[2:ncol(.)]),
           "taxa" = make.unique(taxa),
           "taxa" = str_replace_all(taxa, pattern = "__", replacement = ": "),
           "taxa" = str_replace_all(taxa, pattern = "_", replacement = " ")) %>% 
    arrange(., desc(countSum))
  
  top_in <- 30 ; top_out = top_in + 1
  
  tmp.tb.glom.top <- rbind(tmp.tb.glom[1:top_in, c(-ncol(tmp.tb.glom))], 
                           c("Others", colSums(tmp.tb.glom[top_out:nrow(tmp.tb.glom), 2:c(ncol(tmp.tb.glom)-1)]))) %>% 
    filter(complete.cases(.)) %>% 
    mutate("taxa" = factor(taxa, levels = taxa)) %>% 
    mutate_at(2:ncol(.), as.numeric) %>% 
    merge(x = melt(.), y = as.data.frame(check.names = F, ps.metad), by.x = "variable", by.y = "row.names")
  
  tmp.colors <- colorRampPalette(c(rev(paletteer::paletteer_d("futurevisions::hd")),
                                   paletteer::paletteer_d("futurevisions::cancri"),
                                   rev(paletteer::paletteer_d("futurevisions::earth"))))(length(unique(tmp.tb.glom.top$taxa)))
  names(tmp.colors) <- unique(tmp.tb.glom.top$taxa)
  tmp.colors["Others"] <- "black"
    
  ggTaxbar <- 
    ggplot(tmp.tb.glom.top, aes(fill = taxa, x = ID, y = value)) + 
    geom_bar(position = position_stack(reverse = F), stat = 'summary', fun = 'mean', width = .95) +
    theme_bw(base_family = "Liberation Sans") + 
    facet_grid(. ~ sample, scales = "free_x") +
    scale_y_continuous(expand = c(0.001, 0.005, 0.001, 0.005), labels = scales::percent_format(accuracy = 1)) +
    scale_x_discrete(expand = c(0.01, 0.5, 0.01, 0.5)) +
    scale_fill_manual(values = tmp.colors) +  
    labs(fill = tmp.rank) + xlab("") + ylab("Relative abundance (%)\n") +
    guides(fill=guide_legend(ncol = ifelse(length(unique(tmp.tb.glom.top$taxa)) > 10, 1, 1))) +
    theme(legend.position = "right", 
          legend.text = element_text(size = 9, colour = 'black', face = "italic"),
          legend.title = element_text(size = 10, colour = 'black', face = "bold"),
          strip.text = element_text(size = 9, colour = 'black', face = "bold"),
          axis.line.x = element_line(colour = 'black', linewidth = 0),
          axis.line.y = element_line(colour = 'black', linewidth = 0),
          axis.title.x = element_text(size = 10, face = 'bold', colour = 'black'),
          axis.title.y = element_text(size = 10, face = 'bold', colour = 'black'),
          axis.text.x = element_text(size = 8, colour = 'black', angle = 90, vjust = .5, hjust = 1),
          axis.text.y = element_text(size = 8, colour = 'black'))
  
  ggTaxbar <-
    ggTaxbar + theme(legend.position = "none") +
    plot_grid(get_legend(addSmallLegend(ggTaxbar)+theme(legend.justification = c(0, 0.5), legend.box.margin = margin(0, 0, 0, 0))), ncol = 1, align = "hv") +
    plot_layout(widths = c(2.5, 3), ncol = 2)
  
  print(ggTaxbar)
  
  ggTaxbar.plots.fun[[i]] <- ggTaxbar
  
}

(gg.bp.p <- ggTaxbar.plots.bac[[1]] / ggTaxbar.plots.fun[[1]])
(gg.bp.c <- ggTaxbar.plots.bac[[2]] / ggTaxbar.plots.fun[[2]])
(gg.bp.o <- ggTaxbar.plots.bac[[3]] / ggTaxbar.plots.fun[[3]])
(gg.bp.f <- ggTaxbar.plots.bac[[4]] / ggTaxbar.plots.fun[[4]])
(gg.bp.g <- ggTaxbar.plots.bac[[5]] / ggTaxbar.plots.fun[[5]])

ggsave(filename = paste0(path, "figures/png/TaxProfile/TaxProfileSample_1-Phylum.png"), plot = gg.bp.p, width = 4000*4.5, height = 2750*4, units = 'px', dpi = 1200)
ggsave(filename = paste0(path, "figures/png/TaxProfile/TaxProfileSample_2-Class.png"), plot = gg.bp.c, width = 4000*4.5, height = 2750*4, units = 'px', dpi = 1200)
ggsave(filename = paste0(path, "figures/png/TaxProfile/TaxProfileSample_3-Order.png"), plot = gg.bp.o, width = 4000*4.5, height = 2750*4, units = 'px', dpi = 1200)
ggsave(filename = paste0(path, "figures/png/TaxProfile/TaxProfileSample_4-Family.png"), plot = gg.bp.f, width = 4000*4.5, height = 2750*4, units = 'px', dpi = 1200)
ggsave(filename = paste0(path, "figures/png/TaxProfile/TaxProfileSample_5-Genus.png"), plot = gg.bp.g, width = 4000*4.5, height = 2750*4, units = 'px', dpi = 1200)

# Taxabar (Groups) -------------------------------------------------------

tb.glom.p.abs <- tax_glom(merge_samples(ps.table, "GROUP", fun=sum), taxrank="Phylum"); tb.glom.p.abs <- merge(tax_table(tb.glom.p.abs), t(otu_table(tb.glom.p.abs)), by = "row.names", all = T)[-1]
tb.glom.c.abs <- tax_glom(merge_samples(ps.table, "GROUP", fun=sum), taxrank="Class"); tb.glom.c.abs <- merge(tax_table(tb.glom.c.abs), t(otu_table(tb.glom.c.abs)), by = "row.names", all = T)[-1]
tb.glom.o.abs <- tax_glom(merge_samples(ps.table, "GROUP", fun=sum), taxrank="Order"); tb.glom.o.abs <- merge(tax_table(tb.glom.o.abs), t(otu_table(tb.glom.o.abs)), by = "row.names", all = T)[-1]
tb.glom.f.abs <- tax_glom(merge_samples(ps.table, "GROUP", fun=sum), taxrank="Family"); tb.glom.f.abs <- merge(tax_table(tb.glom.f.abs), t(otu_table(tb.glom.f.abs)), by = "row.names", all = T)[-1]
tb.glom.g.abs <- tax_glom(merge_samples(ps.table, "GROUP", fun=sum), taxrank="Genus"); tb.glom.g.abs <- merge(tax_table(tb.glom.g.abs), t(otu_table(tb.glom.g.abs)), by = "row.names", all = T)[-1]

# Bacteria

ranks <- c("Phylum", "Class", "Order", "Family", "Genus")

tb.taxabar <- list(
  tb.glom.p.abs[tb.glom.p.abs$Kingdom != "k: Fungi", c(2, 8:ncol(tb.glom.p.abs))] %>% mutate_if(is.numeric, ~ ./sum(.)),
  tb.glom.c.abs[tb.glom.c.abs$Kingdom != "k: Fungi", c(2:3, 8:ncol(tb.glom.c.abs))] %>% mutate_if(is.numeric, ~ ./sum(.)),
  tb.glom.o.abs[tb.glom.o.abs$Kingdom != "k: Fungi", c(2:4, 8:ncol(tb.glom.o.abs))] %>% mutate_if(is.numeric, ~ ./sum(.)),
  tb.glom.f.abs[tb.glom.f.abs$Kingdom != "k: Fungi", c(2:5, 8:ncol(tb.glom.f.abs))] %>% mutate_if(is.numeric, ~ ./sum(.)),
  tb.glom.g.abs[tb.glom.g.abs$Kingdom != "k: Fungi", c(2:6, 8:ncol(tb.glom.g.abs))] %>% mutate_if(is.numeric, ~ ./sum(.))
)

ggTaxbar.plots.bac <- list()

for (i in seq_along(ranks)) {
  
  tmp.rank <- ranks[[i]]
  tmp.tb.glom <- tb.taxabar[[i]]
  
  tmp.tb.glom <- tmp.tb.glom %>% 
    unite("taxa", 1:i, sep = "; ") %>% 
    mutate("countSum" = rowSums(.[2:ncol(.)]),
           "taxa" = make.unique(taxa),
           "taxa" = str_replace_all(taxa, pattern = "__", replacement = ": "),
           "taxa" = str_replace_all(taxa, pattern = "_", replacement = " ")) %>% 
    arrange(., desc(countSum))
  
  top_in <- 30 ; top_out = top_in + 1
  
  tmp.tb.glom.top <- rbind(tmp.tb.glom[1:top_in, c(-ncol(tmp.tb.glom))], 
                           c("Others", colSums(tmp.tb.glom[top_out:nrow(tmp.tb.glom), 2:c(ncol(tmp.tb.glom)-1)]))) %>% 
    filter(complete.cases(.)) %>% 
    mutate("taxa" = factor(taxa, levels = taxa)) %>% 
    mutate_at(2:ncol(.), as.numeric) %>% 
    merge(x = melt(.), y = tb.metad %>% select(-ID) %>% distinct(), by.x = "variable", by.y = "GROUP")
  
  tmp.colors <- colorRampPalette(c(paletteer::paletteer_d("futurevisions::pegasi"),
                                   rev(paletteer::paletteer_d("MetBrewer::Signac"))))(length(unique(tmp.tb.glom.top$taxa)))
  names(tmp.colors) <- unique(tmp.tb.glom.top$taxa)
  tmp.colors["Others"] <- "black"
    
  ggTaxbar <- 
    ggplot(tmp.tb.glom.top, aes(fill = taxa, x = variable, y = value)) + 
    geom_bar(position = position_stack(reverse = F), stat = 'summary', fun = 'mean', width = .95) +
    theme_bw(base_family = "Liberation Sans") + 
    facet_grid(. ~ sample, scales = "free_x") +
    scale_y_continuous(expand = c(0.001, 0.005, 0.001, 0.005), labels = scales::percent_format(accuracy = 1)) +
    scale_x_discrete(expand = c(0.01, 0.5, 0.01, 0.5)) +
    scale_fill_manual(values = tmp.colors) +  
    labs(fill = tmp.rank) + xlab("") + ylab("Relative abundance (%)\n") +
    guides(fill=guide_legend(ncol = ifelse(length(unique(tmp.tb.glom.top$taxa)) > 10, 1, 1))) +
    theme(legend.position = "right", 
          legend.text = element_text(size = 9, colour = 'black', face = "italic"),
          legend.title = element_text(size = 10, colour = 'black', face = "bold"),
          strip.text = element_text(size = 9, colour = 'black', face = "bold"),
          axis.line.x = element_line(colour = 'black', linewidth = 0),
          axis.line.y = element_line(colour = 'black', linewidth = 0),
          axis.title.x = element_text(size = 10, face = 'bold', colour = 'black'),
          axis.title.y = element_text(size = 10, face = 'bold', colour = 'black'),
          axis.text.x = element_text(size = 8, colour = 'black', angle = 90, vjust = .5, hjust = 1),
          axis.text.y = element_text(size = 8, colour = 'black'))
  
  ggTaxbar <-
    ggTaxbar + theme(legend.position = "none") +
    plot_grid(get_legend(addSmallLegend(ggTaxbar)+theme(legend.justification = c(0, 0.5), legend.box.margin = margin(0, 0, 0, 0))), ncol = 1, align = "hv") +
    plot_layout(widths = c(1.25, 3), ncol = 2)
  
  print(ggTaxbar)
  
  ggTaxbar.plots.bac[[i]] <- ggTaxbar
  
}

# Fungi

ranks <- c("Phylum", "Class", "Order", "Family", "Genus")

tb.taxabar <- list(
  tb.glom.p.abs[tb.glom.p.abs$Kingdom == "k: Fungi", c(2, 8:ncol(tb.glom.p.abs))] %>% mutate_if(is.numeric, ~ ./sum(.)),
  tb.glom.c.abs[tb.glom.c.abs$Kingdom == "k: Fungi", c(2:3, 8:ncol(tb.glom.c.abs))] %>% mutate_if(is.numeric, ~ ./sum(.)),
  tb.glom.o.abs[tb.glom.o.abs$Kingdom == "k: Fungi", c(2:4, 8:ncol(tb.glom.o.abs))] %>% mutate_if(is.numeric, ~ ./sum(.)),
  tb.glom.f.abs[tb.glom.f.abs$Kingdom == "k: Fungi", c(2:5, 8:ncol(tb.glom.f.abs))] %>% mutate_if(is.numeric, ~ ./sum(.)),
  tb.glom.g.abs[tb.glom.g.abs$Kingdom == "k: Fungi", c(2:6, 8:ncol(tb.glom.g.abs))] %>% mutate_if(is.numeric, ~ ./sum(.))
)

ggTaxbar.plots.fun <- list()

for (i in seq_along(ranks)) {
  
  tmp.rank <- ranks[[i]]
  tmp.tb.glom <- tb.taxabar[[i]]
  
  tmp.tb.glom <- tmp.tb.glom %>% 
    unite("taxa", 1:i, sep = "; ") %>% 
    mutate("countSum" = rowSums(.[2:ncol(.)]),
           "taxa" = make.unique(taxa),
           "taxa" = str_replace_all(taxa, pattern = "__", replacement = ": "),
           "taxa" = str_replace_all(taxa, pattern = "_", replacement = " ")) %>% 
    arrange(., desc(countSum))
  
  top_in <- 30 ; top_out = top_in + 1
  
  tmp.tb.glom.top <- rbind(tmp.tb.glom[1:top_in, c(-ncol(tmp.tb.glom))], 
                           c("Others", colSums(tmp.tb.glom[top_out:nrow(tmp.tb.glom), 2:c(ncol(tmp.tb.glom)-1)]))) %>% 
    filter(complete.cases(.)) %>% 
    mutate("taxa" = factor(taxa, levels = taxa)) %>% 
    mutate_at(2:ncol(.), as.numeric) %>% 
    merge(x = melt(.), y = tb.metad %>% select(-ID) %>% distinct(), by.x = "variable", by.y = "GROUP")
  
  tmp.colors <- colorRampPalette(c(rev(paletteer::paletteer_d("futurevisions::hd")),
                                   paletteer::paletteer_d("futurevisions::cancri"),
                                   rev(paletteer::paletteer_d("futurevisions::earth"))))(length(unique(tmp.tb.glom.top$taxa)))
  
  names(tmp.colors) <- unique(tmp.tb.glom.top$taxa)
  tmp.colors["Others"] <- "black"
    
  ggTaxbar <- 
    ggplot(tmp.tb.glom.top, aes(fill = taxa, x = variable, y = value)) + 
    geom_bar(position = position_stack(reverse = F), stat = 'summary', fun = 'mean', width = .95) +
    theme_bw(base_family = "Liberation Sans") + 
    facet_grid(. ~ sample, scales = "free_x") +
    scale_y_continuous(expand = c(0.001, 0.005, 0.001, 0.005), labels = scales::percent_format(accuracy = 1)) +
    scale_x_discrete(expand = c(0.01, 0.5, 0.01, 0.5)) +
    scale_fill_manual(values = tmp.colors) +  
    labs(fill = tmp.rank) + xlab("") + ylab("Relative abundance (%)\n") +
    guides(fill=guide_legend(ncol = ifelse(length(unique(tmp.tb.glom.top$taxa)) > 10, 1, 1))) +
    theme(legend.position = "right", 
          legend.text = element_text(size = 9, colour = 'black', face = "italic"),
          legend.title = element_text(size = 10, colour = 'black', face = "bold"),
          strip.text = element_text(size = 9, colour = 'black', face = "bold"),
          axis.line.x = element_line(colour = 'black', linewidth = 0),
          axis.line.y = element_line(colour = 'black', linewidth = 0),
          axis.title.x = element_text(size = 10, face = 'bold', colour = 'black'),
          axis.title.y = element_text(size = 10, face = 'bold', colour = 'black'),
          axis.text.x = element_text(size = 8, colour = 'black', angle = 90, vjust = .5, hjust = 1),
          axis.text.y = element_text(size = 8, colour = 'black'))
  
  ggTaxbar <-
    ggTaxbar + theme(legend.position = "none") +
    plot_grid(get_legend(addSmallLegend(ggTaxbar)+theme(legend.justification = c(0, 0.5), legend.box.margin = margin(0, 0, 0, 0))), ncol = 1, align = "hv") +
    plot_layout(widths = c(1.25, 3), ncol = 2)
  
  print(ggTaxbar)
  
  ggTaxbar.plots.fun[[i]] <- ggTaxbar
  
}

(gg.bp.p <- ggTaxbar.plots.bac[[1]] / ggTaxbar.plots.fun[[1]])
(gg.bp.c <- ggTaxbar.plots.bac[[2]] / ggTaxbar.plots.fun[[2]])
(gg.bp.o <- ggTaxbar.plots.bac[[3]] / ggTaxbar.plots.fun[[3]])
(gg.bp.f <- ggTaxbar.plots.bac[[4]] / ggTaxbar.plots.fun[[4]])
(gg.bp.g <- ggTaxbar.plots.bac[[5]] / ggTaxbar.plots.fun[[5]])

ggsave(filename = paste0(path, "figures/png/TaxProfile/TaxProfileGroup_1-Phylum.png"), plot = gg.bp.p, width = 3500*4.5, height = 2750*4, units = 'px', dpi = 1200)
ggsave(filename = paste0(path, "figures/png/TaxProfile/TaxProfileGroup_2-Class.png"), plot = gg.bp.c, width = 3500*4.5, height = 2750*4, units = 'px', dpi = 1200)
ggsave(filename = paste0(path, "figures/png/TaxProfile/TaxProfileGroup_3-Order.png"), plot = gg.bp.o, width = 3500*4.5, height = 2750*4, units = 'px', dpi = 1200)
ggsave(filename = paste0(path, "figures/png/TaxProfile/TaxProfileGroup_4-Family.png"), plot = gg.bp.f, width = 3500*4.5, height = 2750*4, units = 'px', dpi = 1200)
ggsave(filename = paste0(path, "figures/png/TaxProfile/TaxProfileGroup_5-Genus.png"), plot = gg.bp.g, width = 3500*4.5, height = 2750*4, units = 'px', dpi = 1200)

# Alpha diversity ---------------------------------------------------------

# Calculando indices
adiv.all <- microbiome::alpha(ps.table, index = c("observed","shannon", "diversity_gini_simpson"))
names(adiv.all) <- c("Richness", "Shannon", "Gini-Simpson")

# Fundindo tabelas
adiv.table <- merge(sample_data(ps.table), adiv.all, by = "row.names", sort = F)[-1]

# Melt
adiv.melt <- melt(adiv.table) %>% mutate(variable = factor(variable, levels = unique(variable)))

# Three-Way ANOVA
for (i in unique(adiv.melt$variable)) {
  
  tmp.tb <- filter(adiv.melt, variable == i)
  
  mod.aov <- aov(value ~ species * sample * location, data = tmp.tb)
  sum.aov <- summary(mod.aov)[[1]] %>% 
    as.data.frame() %>% 
    rownames_to_column() %>% 
    dplyr::rename("Source" = 1, "DF" = 2, "SS" = 3, "MS" = 4, "F" = 5, "P" = 6) %>% 
    mutate(sig = case_when(P <= 0.001 ~ "***", P <= 0.01 ~ "**", P <= 0.05 ~ "*", P <= 0.1 ~ " ", .default = " "))
  
  xlsx::write.xlsx(x = sum.aov, file = paste0(path, "tables/AlphaDiv_3W_", i, ".xlsx"), sheetName = "3WANOVA", append = F, row.names = F, showNA = F)
  
  k = 1
  
  for (c in c("species", "sample", "location", "species*sample", "species*location", "sample*location", "species*sample*location")) {
    
    mod_means_contr <- emmeans::emmeans(object = mod.aov, as.formula(paste("~", c)))
    mod_means <- multcomp::cld(object = mod_means_contr, Letters = letters, decreasing = TRUE, adjust = "sidak") %>% data.frame()
    
    tmp.sk <-
      merge(
        tmp.tb %>%
          group_by_at(vars(one_of(mod_means %>% select(!emmean:.group) %>% names()))) %>% 
          summarise(Mean = round(mean(value, na.rm = T), 2), SD = round(sd(value, na.rm = T), 2)) %>% 
          ungroup() %>% 
          data.frame(),
        mod_means %>% 
          mutate(Group = str_trim(.group)) %>% 
          select(-emmean,-.group)
      ) %>% arrange(-Mean)
    
    if (sum.aov[k,"sig"] == " ") {
      
      tmp.sk %>% 
        mutate(Group = "ns",
               Full = paste0(Mean, " (± ", SD, ") ", Group)) -> tmp.sk
      
    } else {
      
      tmp.sk %>% 
        mutate(Full = paste0(Mean, " (± ", SD, ") ", Group)) -> tmp.sk
      
    }
    
    k = k + 1
    
    xlsx::write.xlsx(x = tmp.sk, file = paste0(path, "tables/AlphaDiv_3W_", i, ".xlsx"), sheetName = str_replace_all(c, pattern = "\\*", "\\ × "), append = T, row.names = F, showNA = F)
    
  }
  
}

# Two-Way ANOVA
for (i in unique(adiv.melt$variable)) {
  
  for (s in unique(adiv.melt$sample)) {
    
    tmp.tb <- filter(adiv.melt, variable == i & sample == s)
    
    mod.aov <- aov(value ~ species * location, data = tmp.tb)
    sum.aov <- summary(mod.aov)[[1]] %>% 
      as.data.frame() %>% 
      rownames_to_column() %>% 
      dplyr::rename("Source" = 1, "DF" = 2, "SS" = 3, "MS" = 4, "F" = 5, "P" = 6) %>% 
      mutate(sig = case_when(P <= 0.001 ~ "***", P <= 0.01 ~ "**", P <= 0.05 ~ "*", P <= 0.1 ~ " ", .default = " "))
    
    if (s == "Leaves") {
      
      xlsx::write.xlsx(x = sum.aov, file = paste0(path, "tables/AlphaDiv_2W_", i, ".xlsx"), sheetName = paste0("2WANOVA (", s, ")"), append = F, row.names = F, showNA = F)
      
    } else {
      
      xlsx::write.xlsx(x = sum.aov, file = paste0(path, "tables/AlphaDiv_2W_", i, ".xlsx"), sheetName = paste0("2WANOVA (", s, ")"), append = T, row.names = F, showNA = F)
      
    }
    
    k = 1
    
    for (c in c("species", "location", "species*location")) {
      
      mod_means_contr <- emmeans::emmeans(object = mod.aov, as.formula(paste("~", c)))
      mod_means <- multcomp::cld(object = mod_means_contr, Letters = letters, decreasing = TRUE, adjust = "sidak") %>% data.frame()
      
      tmp.sk <-
        merge(
          tmp.tb %>%
            group_by_at(vars(one_of(mod_means %>% select(!emmean:.group) %>% names()))) %>% 
            summarise(Mean = round(mean(value, na.rm = T), 2), SD = round(sd(value, na.rm = T), 2)) %>% 
            ungroup() %>% 
            data.frame(),
          mod_means %>% 
            mutate(Group = str_trim(.group)) %>% 
            select(-emmean,-.group)
        ) %>% arrange(-Mean)
      
      if (sum.aov[k,"sig"] == " ") {
        
        tmp.sk %>% 
          mutate(Group = "ns",
                 Full = paste0(Mean, " (± ", SD, ") ", Group)) -> tmp.sk
        
      } else {
        
        tmp.sk %>% 
          mutate(Full = paste0(Mean, " (± ", SD, ") ", Group)) -> tmp.sk
        
      }
      
      k = k + 1
      
      xlsx::write.xlsx(x = tmp.sk, file = paste0(path, "tables/AlphaDiv_2W_", i, ".xlsx"), sheetName = paste0(str_replace_all(c, pattern = "\\*", "\\ × "), " (", s, ")"), append = T, row.names = F, showNA = F)
      
    }
    
  }
  
}

# 3W
adiv.res.list <- list.files(path = paste0(path, "tables/") , pattern = "AlphaDiv_3W_")
adiv.sheets.list <- readxl::excel_sheets(paste0(path, "tables/", adiv.res.list[1]))

# Loading

adiv.tb.aov <- data.frame()[-1]

for (i in adiv.res.list) {
  
  tmp <- openxlsx::read.xlsx(paste0(path, "tables/", i), sheet = "3WANOVA", colNames = T, rowNames = F, check.names = F) %>% 
    mutate(var = str_remove(i, "AlphaDiv_3W_"), var = str_remove(var, ".xlsx"), 
           Source = str_trim(Source)) %>% 
    select(var, everything())
  
  adiv.tb.aov <- bind_rows(adiv.tb.aov, tmp)
  
}

# Species

adiv.tb.aov.redux <-
  adiv.tb.aov %>% filter(Source == "species")

adiv.tb.compm <- data.frame()[-1]

for (i in adiv.res.list) {
  
  tmp <- openxlsx::read.xlsx(paste0(path, "tables/", i), sheet = "species", colNames = T, rowNames = F, check.names = F) %>% 
    mutate(var = str_remove(i, "AlphaDiv_3W_"), var = str_remove(var, ".xlsx")) %>% 
    select(var, everything())
  
  adiv.tb.compm <- bind_rows(adiv.tb.compm, tmp)
  
}

adiv.tb.compm.redux <-
  adiv.tb.compm %>%
  mutate(Group = str_remove(Group, "ns"),
         var = factor(var, levels = c("Richness", "Shannon", "Gini-Simpson")),
         species = factor(species, levels = levels(tb.metad$species))) %>%
  arrange(var, species)


adiv.tb.aov.compm.redux <- 
  merge(adiv.tb.compm.redux, adiv.tb.aov.redux) %>% 
  mutate(var2 = ifelse(P < 0.001, paste0(var, "<br><br>(*P*: <0.001)"), paste0(var, "<br><br>(*P*: ", sprintf("%1.3f", round(P, 3)), ")"))) %>% 
  arrange(var, species) %>% 
  mutate(var2 = factor(var2, unique(var2)))

ggplot(adiv.tb.aov.compm.redux, aes(x = species, y = Mean, fill = species)) +
  facet_wrap(. ~ var2, scales = "free_y") +
  geom_errorbar(width=.15, 
                stat="identity", 
                position = position_dodge(width = .9),
                inherit.aes = T,
                aes(ymin = if_else(Mean - SD < 0, 0, Mean - SD), ymax = Mean + SD)) +
  geom_bar(stat = "identity", 
           position = position_dodge(), 
           color = "black", 
           width = 0.75,
           show.legend = T) +  
  geom_text(aes(label = sig, x = 1.5), y = Inf, hjust = 0.5, vjust = 2, size = 5, color = "black") +
  scale_fill_manual(values = spec.colors) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.2)), breaks = scales::extended_breaks(n = 7)) +
  ylab('') +
  xlab('') +
  theme_bw(base_family = "Liberation Sans") + 
  guides(fill = guide_legend(title = "", order = 1, override.aes = list(shape = 22, color = "black"), byrow = T)) +
  theme(legend.position = "top", 
        legend.text = element_text(face = "bold"),
        legend.key.width = unit(0.5, "cm"),
        legend.key.height = unit(0.5, "cm"),
        legend.spacing.x = unit(0.25, 'cm'),
        legend.spacing.y = unit(0.1, 'cm'),
        strip.text = element_markdown(face = "bold"),
        axis.title.x = element_text(size = 10, face = 'bold', colour = 'black'),
        axis.title.y = element_text(size = 10, face = 'bold', colour = 'black'),
        axis.text.y = element_text(size = 8, colour = 'black'),
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank()) -> gg.adiv.3w.spec
gg.adiv.3w.spec

# Location

adiv.tb.aov.redux <-
  adiv.tb.aov %>% filter(Source == "location")

adiv.tb.compm <- data.frame()[-1]

for (i in adiv.res.list) {
  
  tmp <- openxlsx::read.xlsx(paste0(path, "tables/", i), sheet = "location", colNames = T, rowNames = F, check.names = F) %>% 
    mutate(var = str_remove(i, "AlphaDiv_3W_"), var = str_remove(var, ".xlsx")) %>% 
    select(var, everything())
  
  adiv.tb.compm <- bind_rows(adiv.tb.compm, tmp)
  
}

adiv.tb.compm.redux <-
  adiv.tb.compm %>%
  mutate(Group = str_remove(Group, "ns"),
         var = factor(var, levels = c("Richness", "Shannon", "Gini-Simpson")),
         location = factor(location, levels = levels(tb.metad$location))) %>%
  arrange(var, location)

adiv.tb.aov.compm.redux <- 
  merge(adiv.tb.compm.redux, adiv.tb.aov.redux) %>% 
  mutate(var2 = ifelse(P < 0.001, paste0(var, "<br><br>(*P*: <0.001)"), paste0(var, "<br><br>(*P*: ", sprintf("%1.3f", round(P, 3)), ")"))) %>% 
  arrange(var, location) %>% 
  mutate(var2 = factor(var2, unique(var2)))

ggplot(adiv.tb.aov.compm.redux, aes(x = location, y = Mean, fill = location)) +
  facet_wrap(. ~ var2, scales = "free_y") +
  geom_errorbar(width=.15, 
                stat="identity", 
                position = position_dodge(width = .9),
                inherit.aes = T,
                aes(ymin = if_else(Mean - SD < 0, 0, Mean - SD), ymax = Mean + SD)) +
  geom_bar(stat = "identity", 
           position = position_dodge(), 
           color = "black", 
           width = 0.75,
           show.legend = T) +  
  geom_text(aes(label = sig, x = 1.5), y = Inf, hjust = 0.5, vjust = 2, size = 5, color = "black") +
  scale_fill_manual(values = loca.colors) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.2)), breaks = scales::extended_breaks(n = 7)) +
  ylab('') +
  xlab('') +
  theme_bw(base_family = "Liberation Sans") + 
  guides(fill = guide_legend(title = "", order = 1, override.aes = list(shape = 22, color = "black"), byrow = T)) +
  theme(legend.position = "top", 
        legend.text = element_text(face = "bold"),
        legend.key.width = unit(0.5, "cm"),
        legend.key.height = unit(0.5, "cm"),
        legend.spacing.x = unit(0.25, 'cm'),
        legend.spacing.y = unit(0.1, 'cm'),
        strip.text = element_markdown(face = "bold"),
        axis.title.x = element_text(size = 10, face = 'bold', colour = 'black'),
        axis.title.y = element_text(size = 10, face = 'bold', colour = 'black'),
        axis.text.y = element_text(size = 8, colour = 'black'),
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank()) -> gg.adiv.3w.loca
gg.adiv.3w.loca

# Sample

adiv.tb.aov.redux <-
  adiv.tb.aov %>% filter(Source == "sample")

adiv.tb.compm <- data.frame()[-1]

for (i in adiv.res.list) {
  
  tmp <- openxlsx::read.xlsx(paste0(path, "tables/", i), sheet = "sample", colNames = T, rowNames = F, check.names = F) %>% 
    mutate(var = str_remove(i, "AlphaDiv_3W_"), var = str_remove(var, ".xlsx")) %>% 
    select(var, everything())
  
  adiv.tb.compm <- bind_rows(adiv.tb.compm, tmp)
  
}

adiv.tb.compm.redux <-
  adiv.tb.compm %>%
  mutate(Group = str_remove(Group, "ns"),
         var = factor(var, levels = c("Richness", "Shannon", "Gini-Simpson")),
         sample = factor(sample, levels = levels(tb.metad$sample))) %>%
  arrange(var, sample)

adiv.tb.aov.compm.redux <- 
  merge(adiv.tb.compm.redux, adiv.tb.aov.redux) %>% 
  mutate(var2 = ifelse(P < 0.001, paste0(var, "<br><br>(*P*: <0.001)"), paste0(var, "<br><br>(*P*: ", sprintf("%1.3f", round(P, 3)), ")"))) %>% 
  arrange(var, sample) %>% 
  mutate(var2 = factor(var2, unique(var2)))



ggplot(adiv.tb.aov.compm.redux, aes(x = sample, y = Mean, fill = sample)) +
  facet_wrap(. ~ var2, scales = "free_y") +
  geom_errorbar(width=.15, 
                stat="identity", 
                position = position_dodge(width = .9),
                inherit.aes = T,
                aes(ymin = if_else(Mean - SD < 0, 0, Mean - SD), ymax = Mean + SD)) +
  geom_bar(stat = "identity", 
           position = position_dodge(), 
           color = "black", 
           width = 0.75,
           show.legend = T) +  
  geom_text(aes(label = Group, x = sample, y = Mean + SD), 
            position = position_dodge(width = 0.9), size = 3, vjust = -0.5, color = "black") +
  scale_fill_manual(values = samp.colors) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.2)), breaks = scales::extended_breaks(n = 7)) +
  ylab('') +
  xlab('') +
  theme_bw(base_family = "Liberation Sans") + 
  guides(fill = guide_legend(title = "", order = 1, override.aes = list(shape = 22, color = "black"), byrow = T)) +
  theme(legend.position = "top", 
        legend.text = element_text(face = "bold"),
        legend.key.width = unit(0.5, "cm"),
        legend.key.height = unit(0.5, "cm"),
        legend.spacing.x = unit(0.25, 'cm'),
        legend.spacing.y = unit(0.1, 'cm'),
        strip.text = element_markdown(face = "bold"),
        axis.title.x = element_text(size = 10, face = 'bold', colour = 'black'),
        axis.title.y = element_text(size = 10, face = 'bold', colour = 'black'),
        axis.text.y = element_text(size = 8, colour = 'black'),
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank()) -> gg.adiv.3w.samp
gg.adiv.3w.samp

gg.adiv.3w <- gg.adiv.3w.spec + gg.adiv.3w.loca + gg.adiv.3w.samp + plot_layout(widths = c(2, 2, 3))

ggsave(filename = paste0(path, "figures/svg/AlphaDiv/AlphaDiv-3w.svg"), 
       plot = gg.adiv.3w, 
       dpi = 1200,
       width = 4000 * 4,
       height = 4000 * 1,
       units = "px")

ggsave(filename = paste0(path, "figures/png/AlphaDiv/AlphaDiv-3w.png"), 
       plot = gg.adiv.3w, 
       dpi = 1200,
       width = 4000 * 4,
       height = 4000 * 1,
       units = "px")

# 2W
adiv.res.list <- list.files(path = paste0(path, "tables/") , pattern = "AlphaDiv_2W_")
adiv.sheets.list <- readxl::excel_sheets(paste0(path, "tables/", adiv.res.list[1]))

# Loading

adiv.tb.aov <- data.frame()[-1]

for (i in adiv.res.list) {
  
  for (s in unique(tb.metad$sample)) {
    
    tmp <- openxlsx::read.xlsx(paste0(path, "tables/", i), sheet = paste0("2WANOVA (", s, ")"), colNames = T, rowNames = F, check.names = F) %>% 
      mutate(var = str_remove(i, "AlphaDiv_2W_"), var = str_remove(var, ".xlsx"), 
             Source = str_trim(Source), sample = s) %>% 
      select(var, sample, everything())
    
    adiv.tb.aov <- bind_rows(adiv.tb.aov, tmp)
    
  }
  
}

# species

adiv.tb.aov.redux <-
  adiv.tb.aov %>% filter(Source == "species")

adiv.tb.compm <- data.frame()[-1]

for (i in adiv.res.list) {
  
  for (s in unique(tb.metad$sample)) {
    
    tmp <- openxlsx::read.xlsx(paste0(path, "tables/", i), sheet = paste0("species (", s, ")"), colNames = T, rowNames = F, check.names = F) %>% 
      mutate(var = str_remove(i, "AlphaDiv_2W_"), var = str_remove(var, ".xlsx"),
             sample = s) %>% 
      select(var, sample, everything())
    
    adiv.tb.compm <- bind_rows(adiv.tb.compm, tmp)
    
  }
  
}

adiv.tb.compm.redux <-
  adiv.tb.compm %>%
  mutate(Group = str_remove(Group, "ns"),
         var = factor(var, levels = c("Richness", "Shannon", "Gini-Simpson")),
         sample = factor(sample, levels = levels(tb.metad$sample)),
         species = factor(species, levels = levels(tb.metad$species)),
         ID = paste0(sample, " : ", species)) %>%
  arrange(var, sample, species) %>% 
  mutate(across(.cols = c("ID"), .fns = ~factor(., unique(.))))

adiv.tb.aov.compm.redux <- 
  merge(adiv.tb.compm.redux, adiv.tb.aov.redux) %>% 
  mutate(var2 = ifelse(P < 0.001, paste0(var, "<br><br>(*P*: <0.001)"), paste0(var, "<br><br>(*P*: ", sprintf("%1.3f", round(P, 3)), ")"))) %>% 
  arrange(var, sample) %>% 
  mutate(var2 = factor(var2, unique(var2)))


ggplot(adiv.tb.aov.compm.redux, aes(x = ID, y = Mean, fill = species)) +
  facet_grid(var ~ sample, scales = "free") +
  geom_errorbar(width=.15, 
                stat="identity", 
                position = position_dodge(width = .9),
                inherit.aes = T,
                aes(ymin = if_else(Mean - SD < 0, 0, Mean - SD), ymax = Mean + SD)) +
  geom_bar(stat = "identity", 
           position = position_dodge(), 
           color = "black", 
           width = 0.75,
           show.legend = T) +  
  geom_text(aes(label = sig, x = 1.5), y = Inf, hjust = 0.5, vjust = 2, size = 5, color = "black") +
  scale_fill_manual(values = spec.colors) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.2)), breaks = scales::extended_breaks(n = 6)) +
  ylab('') +
  xlab('') +
  theme_bw(base_family = "Liberation Sans") + 
  guides(fill = guide_legend(title = "", order = 1, override.aes = list(shape = 22, color = "black"), byrow = T)) +
  theme(legend.position = "top", 
        legend.text = element_text(face = "bold"),
        legend.key.width = unit(0.5, "cm"),
        legend.key.height = unit(0.5, "cm"),
        legend.spacing.x = unit(0.25, 'cm'),
        legend.spacing.y = unit(0.1, 'cm'),
        strip.text = element_text(face = "bold"),
        axis.title.x = element_text(size = 10, face = 'bold', colour = 'black'),
        axis.title.y = element_text(size = 10, face = 'bold', colour = 'black'),
        axis.text.y = element_text(size = 8, colour = 'black'),
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank()) -> gg.adiv.2w.spec
gg.adiv.2w.spec

# location

adiv.tb.aov.redux <-
  adiv.tb.aov %>% filter(Source == "location")

adiv.tb.compm <- data.frame()[-1]

for (i in adiv.res.list) {
  
  for (s in unique(tb.metad$sample)) {
    
    tmp <- openxlsx::read.xlsx(paste0(path, "tables/", i), sheet = paste0("location (", s, ")"), colNames = T, rowNames = F, check.names = F) %>% 
      mutate(var = str_remove(i, "AlphaDiv_2W_"), var = str_remove(var, ".xlsx"),
             sample = s) %>% 
      select(var, sample, everything())
    
    adiv.tb.compm <- bind_rows(adiv.tb.compm, tmp)
    
  }
  
}

adiv.tb.compm.redux <-
  adiv.tb.compm %>%
  mutate(Group = str_remove(Group, "ns"),
         var = factor(var, levels = c("Richness", "Shannon", "Gini-Simpson")),
         sample = factor(sample, levels = levels(tb.metad$sample)),
         location = factor(location, levels = levels(tb.metad$location)),
         ID = paste0(sample, " : ", location)) %>%
  arrange(var, sample, location) %>% 
  mutate(across(.cols = c("ID"), .fns = ~factor(., unique(.))))

adiv.tb.aov.compm.redux <- 
  merge(adiv.tb.compm.redux, adiv.tb.aov.redux) %>% 
  mutate(var2 = ifelse(P < 0.001, paste0(var, "<br><br>(*P*: <0.001)"), paste0(var, "<br><br>(*P*: ", sprintf("%1.3f", round(P, 3)), ")"))) %>% 
  arrange(var, sample) %>% 
  mutate(var2 = factor(var2, unique(var2)))

ggplot(adiv.tb.aov.compm.redux, aes(x = ID, y = Mean, fill = location)) +
  facet_grid(var ~ sample, scales = "free") +
  geom_errorbar(width=.15, 
                stat="identity", 
                position = position_dodge(width = .9),
                inherit.aes = T,
                aes(ymin = if_else(Mean - SD < 0, 0, Mean - SD), ymax = Mean + SD)) +
  geom_bar(stat = "identity", 
           position = position_dodge(), 
           color = "black", 
           width = 0.75,
           show.legend = T) +  
  geom_text(aes(label = sig, x = 1.5), y = Inf, hjust = 0.5, vjust = 2, size = 5, color = "black") +
  scale_fill_manual(values = loca.colors) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.2)), breaks = scales::extended_breaks(n = 6)) +
  ylab('') +
  xlab('') +
  theme_bw(base_family = "Liberation Sans") + 
  guides(fill = guide_legend(title = "", order = 1, override.aes = list(shape = 22, color = "black"), byrow = T)) +
  theme(legend.position = "top", 
        legend.text = element_text(face = "bold"),
        legend.key.width = unit(0.5, "cm"),
        legend.key.height = unit(0.5, "cm"),
        legend.spacing.x = unit(0.25, 'cm'),
        legend.spacing.y = unit(0.1, 'cm'),
        strip.text = element_text(face = "bold"),
        axis.title.x = element_text(size = 10, face = 'bold', colour = 'black'),
        axis.title.y = element_text(size = 10, face = 'bold', colour = 'black'),
        axis.text.y = element_text(size = 8, colour = 'black'),
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank()) -> gg.adiv.2w.loca
gg.adiv.2w.loca

gg.adiv.2w <- gg.adiv.2w.spec + gg.adiv.2w.loca

ggsave(filename = paste0(path, "figures/svg/AlphaDiv/AlphaDiv-2w.svg"), 
       plot = gg.adiv.2w, 
       dpi = 1200,
       width = 4000 * 3,
       height = 4000 * 2,
       units = "px")

ggsave(filename = paste0(path, "figures/png/AlphaDiv/AlphaDiv-2w.png"), 
       plot = gg.adiv.2w, 
       dpi = 1200,
       width = 4000 * 3,
       height = 4000 * 2,
       units = "px")

# Beta diversity ----------------------------------------------------------

# 3W

fun.tb.betadiv.3w <- function(my.ps.table.tss, amp) {
  
  bdiv.indexes <- c("bray", "jaccard")
  names(bdiv.indexes) <- c("Bray-Curtis", "Jaccard")
  
  bdiv.plots <- list()
  
  for (i in seq_along(bdiv.indexes)) {
    
    print(names(bdiv.indexes)[i])
    
    # Calculo das distancias
    bdiv.dist <- phyloseq::distance(my.ps.table.tss, bdiv.indexes[[i]])
    
    # Análise PERMANOVA do indice de Bray-Curtis 
    
    bdiv.pval <- adonis2(bdiv.dist ~ species * sample * location, data = sample_data(my.ps.table.tss) %>% data.frame(), method = bdiv.indexes[[i]], permutations = 9999)
    
    # Há diferença entre os grupos?
    bdiv.perma.tb <- 
      bdiv.pval %>% 
      as.data.frame() %>% 
      rownames_to_column() %>% 
      dplyr::rename("Source" = 1, "DF" = 2, "SS" = 3, "F" = 5, "P" = 6) %>% 
      mutate(Source = str_replace_all(Source, "\\:", " × "),
             Source = str_to_title(Source),
             sig = case_when(P <= 0.001 ~ "***", P <= 0.01 ~ "**", P <= 0.05 ~ "*", P <= 0.1 ~ ".", .default = " "))
    
    write.xlsx(bdiv.perma.tb, file=paste0(path, "tables/BetaDiv_3W_", bdiv.indexes[[i]], "_", amp, ".xlsx"), sheetName = "PERMANOVA", append = F, row.names = F, showNA = F)
    
    bdiv.posthoc.c1 <- pairwiseAdonis::pairwise.adonis(bdiv.dist, sample_data(my.ps.table.tss)$species, p.adjust.m = "holm", perm = 9999) %>% 
      dplyr::rename("Pairs" = 1, "DF" = 2, "SS" = 3, "F" = 4, "P" = 6, "P(adj)" = 7) %>%  select(1, 2, 3, 5, 4, 6, 7, 8) %>% 
      mutate(sig = case_when(`P(adj)` <= 0.001 ~ "***", `P(adj)` <= 0.01 ~ "**", `P(adj)` <= 0.05 ~ "*", `P(adj)` <= 0.1 ~ ".", .default = " "), Pairs = str_replace_all(Pairs, " vs ", " × "))
    
    bdiv.posthoc.c2 <- pairwiseAdonis::pairwise.adonis(bdiv.dist, sample_data(my.ps.table.tss)$sample, p.adjust.m = "holm", perm = 9999) %>% 
      dplyr::rename("Pairs" = 1, "DF" = 2, "SS" = 3, "F" = 4, "P" = 6, "P(adj)" = 7) %>%  select(1, 2, 3, 5, 4, 6, 7, 8) %>% 
      mutate(sig = case_when(`P(adj)` <= 0.001 ~ "***", `P(adj)` <= 0.01 ~ "**", `P(adj)` <= 0.05 ~ "*", `P(adj)` <= 0.1 ~ ".", .default = " "), Pairs = str_replace_all(Pairs, " vs ", " × "))
    
    bdiv.posthoc.c3 <- pairwiseAdonis::pairwise.adonis(bdiv.dist, sample_data(my.ps.table.tss)$location, p.adjust.m = "holm", perm = 9999) %>% 
      dplyr::rename("Pairs" = 1, "DF" = 2, "SS" = 3, "F" = 4, "P" = 6, "P(adj)" = 7) %>%  select(1, 2, 3, 5, 4, 6, 7, 8) %>% 
      mutate(sig = case_when(`P(adj)` <= 0.001 ~ "***", `P(adj)` <= 0.01 ~ "**", `P(adj)` <= 0.05 ~ "*", `P(adj)` <= 0.1 ~ ".", .default = " "), Pairs = str_replace_all(Pairs, " vs ", " × "))
    
    bdiv.posthoc.c4 <- pairwiseAdonis::pairwise.adonis(bdiv.dist, sample_data(my.ps.table.tss)$species_sample, p.adjust.m = "holm", perm = 9999) %>% 
      dplyr::rename("Pairs" = 1, "DF" = 2, "SS" = 3, "F" = 4, "P" = 6, "P(adj)" = 7) %>%  select(1, 2, 3, 5, 4, 6, 7, 8) %>% 
      mutate(sig = case_when(`P(adj)` <= 0.001 ~ "***", `P(adj)` <= 0.01 ~ "**", `P(adj)` <= 0.05 ~ "*", `P(adj)` <= 0.1 ~ ".", .default = " "), Pairs = str_replace_all(Pairs, " vs ", " × "))
    
    bdiv.posthoc.c5 <- pairwiseAdonis::pairwise.adonis(bdiv.dist, sample_data(my.ps.table.tss)$species_location, p.adjust.m = "holm", perm = 9999) %>% 
      dplyr::rename("Pairs" = 1, "DF" = 2, "SS" = 3, "F" = 4, "P" = 6, "P(adj)" = 7) %>%  select(1, 2, 3, 5, 4, 6, 7, 8) %>% 
      mutate(sig = case_when(`P(adj)` <= 0.001 ~ "***", `P(adj)` <= 0.01 ~ "**", `P(adj)` <= 0.05 ~ "*", `P(adj)` <= 0.1 ~ ".", .default = " "), Pairs = str_replace_all(Pairs, " vs ", " × "))
    
    bdiv.posthoc.c6 <- pairwiseAdonis::pairwise.adonis(bdiv.dist, sample_data(my.ps.table.tss)$sample_location, p.adjust.m = "holm", perm = 9999) %>% 
      dplyr::rename("Pairs" = 1, "DF" = 2, "SS" = 3, "F" = 4, "P" = 6, "P(adj)" = 7) %>%  select(1, 2, 3, 5, 4, 6, 7, 8) %>% 
      mutate(sig = case_when(`P(adj)` <= 0.001 ~ "***", `P(adj)` <= 0.01 ~ "**", `P(adj)` <= 0.05 ~ "*", `P(adj)` <= 0.1 ~ ".", .default = " "), Pairs = str_replace_all(Pairs, " vs ", " × "))
    
    bdiv.posthoc.c7 <- pairwiseAdonis::pairwise.adonis(bdiv.dist, sample_data(my.ps.table.tss)$species_sample_location, p.adjust.m = "holm", perm = 9999) %>% 
      dplyr::rename("Pairs" = 1, "DF" = 2, "SS" = 3, "F" = 4, "P" = 6, "P(adj)" = 7) %>%  select(1, 2, 3, 5, 4, 6, 7, 8) %>% 
      mutate(sig = case_when(`P(adj)` <= 0.001 ~ "***", `P(adj)` <= 0.01 ~ "**", `P(adj)` <= 0.05 ~ "*", `P(adj)` <= 0.1 ~ ".", .default = " "), Pairs = str_replace_all(Pairs, " vs ", " × "))
    
    write.xlsx(bdiv.posthoc.c1, file=paste0(path, "tables/BetaDiv_3W_", bdiv.indexes[[i]], "_", amp, ".xlsx"), sheetName = "Species", append = T, row.names = F, showNA = F)
    write.xlsx(bdiv.posthoc.c2, file=paste0(path, "tables/BetaDiv_3W_", bdiv.indexes[[i]], "_", amp, ".xlsx"), sheetName = "Sample", append = T, row.names = F, showNA = F)
    write.xlsx(bdiv.posthoc.c3, file=paste0(path, "tables/BetaDiv_3W_", bdiv.indexes[[i]], "_", amp, ".xlsx"), sheetName = "Location", append = T, row.names = F, showNA = F)
    write.xlsx(bdiv.posthoc.c4, file=paste0(path, "tables/BetaDiv_3W_", bdiv.indexes[[i]], "_", amp, ".xlsx"), sheetName = "Species × Sample", append = T, row.names = F, showNA = F)
    write.xlsx(bdiv.posthoc.c5, file=paste0(path, "tables/BetaDiv_3W_", bdiv.indexes[[i]], "_", amp, ".xlsx"), sheetName = "Species × Location", append = T, row.names = F, showNA = F)
    write.xlsx(bdiv.posthoc.c6, file=paste0(path, "tables/BetaDiv_3W_", bdiv.indexes[[i]], "_", amp, ".xlsx"), sheetName = "Sample × Location", append = T, row.names = F, showNA = F)
    write.xlsx(bdiv.posthoc.c7, file=paste0(path, "tables/BetaDiv_3W_", bdiv.indexes[[i]], "_", amp, ".xlsx"), sheetName = "Species × Sample × Location", append = T, row.names = F, showNA = F)
    
    # Ordenação 
    bdiv.ord <- ordinate(my.ps.table.tss, "PCoA", distance = bdiv.dist)
    
    # Gráfico
    
    gg.bdiv.pcoa.1 <- 
      plot_ordination(my.ps.table.tss, bdiv.ord, axes = c(1, 2)) +
      theme_bw(base_family = "Liberation Sans") + 
      geom_vline(xintercept = 0, size = 0.25, linetype = 2) +
      geom_hline(yintercept = 0, size = 0.25, linetype = 2) +
      geom_point(aes(fill = sample_data(my.ps.table.tss)$sample), size = 3, shape = 21, inherit.aes = T) +
      scale_fill_manual(values = samp.colors) +
      xlab(paste0("\nPCoA 1 (",round(bdiv.ord[["values"]][["Relative_eig"]][1]*100, 2),"%)")) +
      ylab(paste0("PCoA 2 (",round(bdiv.ord[["values"]][["Relative_eig"]][2]*100, 2),"%)\n")) +
      labs(title = names(bdiv.indexes)[i],
           subtitle = paste0("PERM (", bdiv.perma.tb[2, "Source"], ") F: ", sprintf("%1.3f", bdiv.perma.tb[2, "F"]),"; R2: ", sprintf("%1.3f", bdiv.perma.tb[2, "R2"]),"; p-value: ", ifelse(bdiv.perma.tb[2, "P"] < 0.001, "<0.001", sprintf("%1.3f", round(bdiv.perma.tb[2, "P"], 3))))) +
      scale_x_continuous(limits = ~ c(-1, 1) * max(abs(.x)), labels = scales::label_number(scale = 1, accuracy = 0.01)) +
      scale_y_continuous(limits = ~ c(-1, 1) * max(abs(.x)), labels = scales::label_number(scale = 1, accuracy = 0.01)) +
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
    gg.bdiv.pcoa.1
    
    gg.bdiv.pcoa.2 <- 
      plot_ordination(my.ps.table.tss, bdiv.ord, axes = c(1, 2)) +
      theme_bw(base_family = "Liberation Sans") + 
      geom_vline(xintercept = 0, size = 0.25, linetype = 2) +
      geom_hline(yintercept = 0, size = 0.25, linetype = 2) +
      geom_point(aes(fill = sample_data(my.ps.table.tss)$species), size = 3, shape = 21, inherit.aes = T) +
      scale_fill_manual(values = spec.colors) +
      xlab(paste0("\nPCoA 1 (",round(bdiv.ord[["values"]][["Relative_eig"]][1]*100, 2),"%)")) +
      ylab(paste0("PCoA 2 (",round(bdiv.ord[["values"]][["Relative_eig"]][2]*100, 2),"%)\n")) +
      labs(title = "",
           subtitle = paste0("PERM (", bdiv.perma.tb[1, "Source"], ") F: ", sprintf("%1.3f", bdiv.perma.tb[1, "F"]),"; R2: ", sprintf("%1.3f", bdiv.perma.tb[1, "R2"]),"; p-value: ", ifelse(bdiv.perma.tb[1, "P"] < 0.001, "<0.001", sprintf("%1.3f", round(bdiv.perma.tb[1, "P"], 3))))) +
      scale_x_continuous(limits = ~ c(-1, 1) * max(abs(.x)), labels = scales::label_number(scale = 1, accuracy = 0.01)) +
      scale_y_continuous(limits = ~ c(-1, 1) * max(abs(.x)), labels = scales::label_number(scale = 1, accuracy = 0.01)) +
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
    gg.bdiv.pcoa.2
    
    gg.bdiv.pcoa.3 <- 
      plot_ordination(my.ps.table.tss, bdiv.ord, axes = c(1, 2)) +
      theme_bw(base_family = "Liberation Sans") + 
      geom_vline(xintercept = 0, size = 0.25, linetype = 2) +
      geom_hline(yintercept = 0, size = 0.25, linetype = 2) +
      geom_point(aes(fill = sample_data(my.ps.table.tss)$location), size = 3, shape = 21, inherit.aes = T) +
      scale_fill_manual(values = loca.colors) +
      xlab(paste0("\nPCoA 1 (",round(bdiv.ord[["values"]][["Relative_eig"]][1]*100, 2),"%)")) +
      ylab(paste0("PCoA 2 (",round(bdiv.ord[["values"]][["Relative_eig"]][2]*100, 2),"%)\n")) +
      labs(title = "",
           subtitle = paste0("PERM (", bdiv.perma.tb[3, "Source"], ") F: ", sprintf("%1.3f", bdiv.perma.tb[3, "F"]),"; R2: ", sprintf("%1.3f", bdiv.perma.tb[3, "R2"]),"; p-value: ", ifelse(bdiv.perma.tb[3, "P"] < 0.001, "<0.001", sprintf("%1.3f", round(bdiv.perma.tb[3, "P"], 3))))) +
      scale_x_continuous(limits = ~ c(-1, 1) * max(abs(.x)), labels = scales::label_number(scale = 1, accuracy = 0.01)) +
      scale_y_continuous(limits = ~ c(-1, 1) * max(abs(.x)), labels = scales::label_number(scale = 1, accuracy = 0.01)) +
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
    gg.bdiv.pcoa.3
    
    gg.bdiv.pcoa <-
      gg.bdiv.pcoa.1 +
      gg.bdiv.pcoa.2 +
      gg.bdiv.pcoa.3
    
    print(gg.bdiv.pcoa)
    
    bdiv.plots[[i]] <- gg.bdiv.pcoa
    
  }
  
  bdiv.grip <- 
    cowplot::plot_grid(
      bdiv.plots[[1]],
      bdiv.plots[[2]], ncol = 1)
  
  ggsave(filename = paste0(path, "figures/svg/BetaDiv/BetaDiv-3w-", amp, ".svg"), 
         plot = bdiv.grip, 
         dpi = 1200,
         width = 4000 * 3.75,
         height = 4000 * 3,
         units = "px")
  
  ggsave(filename = paste0(path, "figures/png/BetaDiv/BetaDiv-3w-", amp, ".png"), 
         plot = bdiv.grip, 
         dpi = 1200,
         width = 4000 * 3.75,
         height = 4000 * 3,
         units = "px")
  
}

fun.tb.betadiv.3w(ps.table.tss, "ALL")
fun.tb.betadiv.3w(ps.table.bac.tss, "16S")
fun.tb.betadiv.3w(ps.table.fun.tss, "ITS")

# 2W

my.ps.table.tss <- ps.table.tss
amp <- "ALL"

{
  bdiv.indexes <- c("bray", "jaccard")
  names(bdiv.indexes) <- c("Bray-Curtis", "Jaccard")
  
  bdiv.plots.1 <- list()
  
  for (i in seq_along(bdiv.indexes)) {
    
    bdiv.plots.2 <- list()
    
    for (j in seq_along(unique(tb.metad$sample))) {
      
      s = as.character(unique(tb.metad$sample)[j])
      
      my.ps.table.tss.2 <- subset_samples(my.ps.table.tss, sample == s)
      
      # Calculo das distancias
      bdiv.dist <- phyloseq::distance(my.ps.table.tss.2, bdiv.indexes[[i]])
      
      # Análise PERMANOVA do indice de Bray-Curtis 
      
      bdiv.pval <- adonis2(bdiv.dist ~ species * location, data = sample_data(my.ps.table.tss.2) %>% data.frame(), method = bdiv.indexes[[i]], permutations = 9999)
      
      # Há diferença entre os grupos?
      bdiv.perma.tb <- 
        bdiv.pval %>% 
        as.data.frame() %>% 
        rownames_to_column() %>% 
        dplyr::rename("Source" = 1, "DF" = 2, "SS" = 3, "F" = 5, "P" = 6) %>% 
        mutate(Source = str_replace_all(Source, "\\:", " × "),
               Source = str_to_title(Source),
               sig = case_when(P <= 0.001 ~ "***", P <= 0.01 ~ "**", P <= 0.05 ~ "*", P <= 0.1 ~ ".", .default = " "))
      
      if (s == "Leaves") {
        
        write.xlsx(bdiv.perma.tb, file=paste0(path, "tables/BetaDiv_2W_", bdiv.indexes[[i]], "_", amp, ".xlsx"), sheetName = paste0("PERMANOVA (", s, ")"), append = F, row.names = F, showNA = F)
        
      } else {
        
        write.xlsx(bdiv.perma.tb, file=paste0(path, "tables/BetaDiv_2W_", bdiv.indexes[[i]], "_", amp, ".xlsx"), sheetName = paste0("PERMANOVA (", s, ")"), append = T, row.names = F, showNA = F)
        
      }
      
      bdiv.posthoc.c1 <- pairwiseAdonis::pairwise.adonis(bdiv.dist, sample_data(my.ps.table.tss.2)$species, p.adjust.m = "holm", perm = 9999) %>% 
        dplyr::rename("Pairs" = 1, "DF" = 2, "SS" = 3, "F" = 4, "P" = 6, "P(adj)" = 7) %>%  select(1, 2, 3, 5, 4, 6, 7, 8) %>% 
        mutate(sig = case_when(`P(adj)` <= 0.001 ~ "***", `P(adj)` <= 0.01 ~ "**", `P(adj)` <= 0.05 ~ "*", `P(adj)` <= 0.1 ~ ".", .default = " "), Pairs = str_replace_all(Pairs, " vs ", " × "))
      
      bdiv.posthoc.c2 <- pairwiseAdonis::pairwise.adonis(bdiv.dist, sample_data(my.ps.table.tss.2)$location, p.adjust.m = "holm", perm = 9999) %>% 
        dplyr::rename("Pairs" = 1, "DF" = 2, "SS" = 3, "F" = 4, "P" = 6, "P(adj)" = 7) %>%  select(1, 2, 3, 5, 4, 6, 7, 8) %>% 
        mutate(sig = case_when(`P(adj)` <= 0.001 ~ "***", `P(adj)` <= 0.01 ~ "**", `P(adj)` <= 0.05 ~ "*", `P(adj)` <= 0.1 ~ ".", .default = " "), Pairs = str_replace_all(Pairs, " vs ", " × "))
      
      bdiv.posthoc.c3 <- pairwiseAdonis::pairwise.adonis(bdiv.dist, sample_data(my.ps.table.tss.2)$species_location, p.adjust.m = "holm", perm = 9999) %>% 
        dplyr::rename("Pairs" = 1, "DF" = 2, "SS" = 3, "F" = 4, "P" = 6, "P(adj)" = 7) %>%  select(1, 2, 3, 5, 4, 6, 7, 8) %>% 
        mutate(sig = case_when(`P(adj)` <= 0.001 ~ "***", `P(adj)` <= 0.01 ~ "**", `P(adj)` <= 0.05 ~ "*", `P(adj)` <= 0.1 ~ ".", .default = " "), Pairs = str_replace_all(Pairs, " vs ", " × "))
      
      write.xlsx(bdiv.posthoc.c1, file=paste0(path, "tables/BetaDiv_2W_", bdiv.indexes[[i]], "_", amp, ".xlsx"), sheetName = paste0("Species (", s, ")"), append = T, row.names = F, showNA = F)
      write.xlsx(bdiv.posthoc.c2, file=paste0(path, "tables/BetaDiv_2W_", bdiv.indexes[[i]], "_", amp, ".xlsx"), sheetName = paste0("Location (", s, ")"), append = T, row.names = F, showNA = F)
      write.xlsx(bdiv.posthoc.c3, file=paste0(path, "tables/BetaDiv_2W_", bdiv.indexes[[i]], "_", amp, ".xlsx"), sheetName = paste0("Species × Location (", s, ")"), append = T, row.names = F, showNA = F)
      
      # Ordenação 
      bdiv.ord <- ordinate(my.ps.table.tss.2, "PCoA", distance = bdiv.dist)
      
      # Gráfico
      
      gg.bdiv.pcoa <- 
        plot_ordination(my.ps.table.tss.2, bdiv.ord, axes = c(1, 2)) +
        theme_bw(base_family = "Liberation Sans") + 
        geom_vline(xintercept = 0, size = 0.25, linetype = 2) +
        geom_hline(yintercept = 0, size = 0.25, linetype = 2) +
        geom_point(aes(fill = sample_data(my.ps.table.tss.2)$species, shape = sample_data(my.ps.table.tss.2)$location), size = 3, inherit.aes = T) +
        scale_fill_manual(values = spec.colors) +
        scale_shape_manual(values = loca.shapes) +
        xlab(paste0("\nPCoA 1 (",round(bdiv.ord[["values"]][["Relative_eig"]][1]*100, 2),"%)")) +
        ylab(paste0("PCoA 2 (",round(bdiv.ord[["values"]][["Relative_eig"]][2]*100, 2),"%)\n")) +
        labs(title = s,
             subtitle = paste0("PERM (", bdiv.perma.tb[1, "Source"], ") F: ", sprintf("%1.3f", bdiv.perma.tb[1, "F"]),"; R2: ", sprintf("%1.3f", bdiv.perma.tb[1, "R2"]),"; p-value: ", ifelse(bdiv.perma.tb[1, "P"] < 0.001, "<0.001", sprintf("%1.3f", round(bdiv.perma.tb[1, "P"], 3))),
                               "\nPERM (", bdiv.perma.tb[2, "Source"], ") F: ", sprintf("%1.3f", bdiv.perma.tb[2, "F"]),"; R2: ", sprintf("%1.3f", bdiv.perma.tb[2, "R2"]),"; p-value: ", ifelse(bdiv.perma.tb[2, "P"] < 0.001, "<0.001", sprintf("%1.3f", round(bdiv.perma.tb[2, "P"], 3))),
                               "\nPERM (", bdiv.perma.tb[3, "Source"], ") F: ", sprintf("%1.3f", bdiv.perma.tb[3, "F"]),"; R2: ", sprintf("%1.3f", bdiv.perma.tb[3, "R2"]),"; p-value: ", ifelse(bdiv.perma.tb[3, "P"] < 0.001, "<0.001", sprintf("%1.3f", round(bdiv.perma.tb[3, "P"], 3))))) +
        scale_x_continuous(limits = ~ c(-1, 1) * max(abs(.x)), labels = scales::label_number(scale = 1, accuracy = 0.01)) +
        scale_y_continuous(limits = ~ c(-1, 1) * max(abs(.x)), labels = scales::label_number(scale = 1, accuracy = 0.01)) +
        guides(fill = guide_legend(override.aes = list(shape = 22, fill = spec.colors, colour = "black", size = 4), title = "")) + 
        guides(shape = guide_legend(override.aes = list(colour = "black", size = 3), title = "")) +
        theme(legend.position = "none", 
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
              plot.subtitle = element_text(size = 7, colour = 'black'),
              aspect.ratio = 1)
      gg.bdiv.pcoa
      
      bdiv.plots.2[[j]] <- gg.bdiv.pcoa
      
    }
    
    gg.bdiv.pcoa <- bdiv.plots.2[[1]] + bdiv.plots.2[[2]] + bdiv.plots.2[[3]] + (bdiv.plots.2[[4]] + theme(legend.position = "right")) + plot_layout(nrow = 1)
    
    print(gg.bdiv.pcoa)
    
    bdiv.plots.1[[i]] <- gg.bdiv.pcoa
    
  }
  
  bdiv.grip <- 
    cowplot::plot_grid(
      bdiv.plots.1[[1]],
      bdiv.plots.1[[2]], ncol = 1)
  
  ggsave(filename = paste0(path, "figures/svg/BetaDiv/BetaDiv-2w-", amp, ".svg"), 
         plot = bdiv.grip, 
         dpi = 1200,
         width = 4000 * 6,
         height = 4000 * 3,
         units = "px")
  
  ggsave(filename = paste0(path, "figures/png/BetaDiv/BetaDiv-2w-", amp, ".png"), 
         plot = bdiv.grip, 
         dpi = 1200,
         width = 4000 * 6,
         height = 4000 * 3,
         units = "px")
}

my.ps.table.tss <- ps.table.bac.tss
amp <- "16S"

{
  bdiv.indexes <- c("bray", "jaccard")
  names(bdiv.indexes) <- c("Bray-Curtis", "Jaccard")
  
  bdiv.plots.1 <- list()
  
  for (i in seq_along(bdiv.indexes)) {
    
    bdiv.plots.2 <- list()
    
    for (j in seq_along(unique(tb.metad$sample))) {
      
      s = as.character(unique(tb.metad$sample)[j])
      
      my.ps.table.tss.2 <- subset_samples(my.ps.table.tss, sample == s)
      
      # Calculo das distancias
      bdiv.dist <- phyloseq::distance(my.ps.table.tss.2, bdiv.indexes[[i]])
      
      # Análise PERMANOVA do indice de Bray-Curtis 
      
      bdiv.pval <- adonis2(bdiv.dist ~ species * location, data = sample_data(my.ps.table.tss.2) %>% data.frame(), method = bdiv.indexes[[i]], permutations = 9999)
      
      # Há diferença entre os grupos?
      bdiv.perma.tb <- 
        bdiv.pval %>% 
        as.data.frame() %>% 
        rownames_to_column() %>% 
        dplyr::rename("Source" = 1, "DF" = 2, "SS" = 3, "F" = 5, "P" = 6) %>% 
        mutate(Source = str_replace_all(Source, "\\:", " × "),
               Source = str_to_title(Source),
               sig = case_when(P <= 0.001 ~ "***", P <= 0.01 ~ "**", P <= 0.05 ~ "*", P <= 0.1 ~ ".", .default = " "))
      
      if (s == "Leaves") {
        
        write.xlsx(bdiv.perma.tb, file=paste0(path, "tables/BetaDiv_2W_", bdiv.indexes[[i]], "_", amp, ".xlsx"), sheetName = paste0("PERMANOVA (", s, ")"), append = F, row.names = F, showNA = F)
        
      } else {
        
        write.xlsx(bdiv.perma.tb, file=paste0(path, "tables/BetaDiv_2W_", bdiv.indexes[[i]], "_", amp, ".xlsx"), sheetName = paste0("PERMANOVA (", s, ")"), append = T, row.names = F, showNA = F)
        
      }
      
      bdiv.posthoc.c1 <- pairwiseAdonis::pairwise.adonis(bdiv.dist, sample_data(my.ps.table.tss.2)$species, p.adjust.m = "holm", perm = 9999) %>% 
        dplyr::rename("Pairs" = 1, "DF" = 2, "SS" = 3, "F" = 4, "P" = 6, "P(adj)" = 7) %>%  select(1, 2, 3, 5, 4, 6, 7, 8) %>% 
        mutate(sig = case_when(`P(adj)` <= 0.001 ~ "***", `P(adj)` <= 0.01 ~ "**", `P(adj)` <= 0.05 ~ "*", `P(adj)` <= 0.1 ~ ".", .default = " "), Pairs = str_replace_all(Pairs, " vs ", " × "))
      
      bdiv.posthoc.c2 <- pairwiseAdonis::pairwise.adonis(bdiv.dist, sample_data(my.ps.table.tss.2)$location, p.adjust.m = "holm", perm = 9999) %>% 
        dplyr::rename("Pairs" = 1, "DF" = 2, "SS" = 3, "F" = 4, "P" = 6, "P(adj)" = 7) %>%  select(1, 2, 3, 5, 4, 6, 7, 8) %>% 
        mutate(sig = case_when(`P(adj)` <= 0.001 ~ "***", `P(adj)` <= 0.01 ~ "**", `P(adj)` <= 0.05 ~ "*", `P(adj)` <= 0.1 ~ ".", .default = " "), Pairs = str_replace_all(Pairs, " vs ", " × "))
      
      bdiv.posthoc.c3 <- pairwiseAdonis::pairwise.adonis(bdiv.dist, sample_data(my.ps.table.tss.2)$species_location, p.adjust.m = "holm", perm = 9999) %>% 
        dplyr::rename("Pairs" = 1, "DF" = 2, "SS" = 3, "F" = 4, "P" = 6, "P(adj)" = 7) %>%  select(1, 2, 3, 5, 4, 6, 7, 8) %>% 
        mutate(sig = case_when(`P(adj)` <= 0.001 ~ "***", `P(adj)` <= 0.01 ~ "**", `P(adj)` <= 0.05 ~ "*", `P(adj)` <= 0.1 ~ ".", .default = " "), Pairs = str_replace_all(Pairs, " vs ", " × "))
      
      write.xlsx(bdiv.posthoc.c1, file=paste0(path, "tables/BetaDiv_2W_", bdiv.indexes[[i]], "_", amp, ".xlsx"), sheetName = paste0("Species (", s, ")"), append = T, row.names = F, showNA = F)
      write.xlsx(bdiv.posthoc.c2, file=paste0(path, "tables/BetaDiv_2W_", bdiv.indexes[[i]], "_", amp, ".xlsx"), sheetName = paste0("Location (", s, ")"), append = T, row.names = F, showNA = F)
      write.xlsx(bdiv.posthoc.c3, file=paste0(path, "tables/BetaDiv_2W_", bdiv.indexes[[i]], "_", amp, ".xlsx"), sheetName = paste0("Species × Location (", s, ")"), append = T, row.names = F, showNA = F)
      
      # Ordenação 
      bdiv.ord <- ordinate(my.ps.table.tss.2, "PCoA", distance = bdiv.dist)
      
      # Gráfico
      
      gg.bdiv.pcoa <- 
        plot_ordination(my.ps.table.tss.2, bdiv.ord, axes = c(1, 2)) +
        theme_bw(base_family = "Liberation Sans") + 
        geom_vline(xintercept = 0, size = 0.25, linetype = 2) +
        geom_hline(yintercept = 0, size = 0.25, linetype = 2) +
        geom_point(aes(fill = sample_data(my.ps.table.tss.2)$species, shape = sample_data(my.ps.table.tss.2)$location), size = 3, inherit.aes = T) +
        scale_fill_manual(values = spec.colors) +
        scale_shape_manual(values = loca.shapes) +
        xlab(paste0("\nPCoA 1 (",round(bdiv.ord[["values"]][["Relative_eig"]][1]*100, 2),"%)")) +
        ylab(paste0("PCoA 2 (",round(bdiv.ord[["values"]][["Relative_eig"]][2]*100, 2),"%)\n")) +
        labs(title = s,
             subtitle = paste0("PERM (", bdiv.perma.tb[1, "Source"], ") F: ", sprintf("%1.3f", bdiv.perma.tb[1, "F"]),"; R2: ", sprintf("%1.3f", bdiv.perma.tb[1, "R2"]),"; p-value: ", ifelse(bdiv.perma.tb[1, "P"] < 0.001, "<0.001", sprintf("%1.3f", round(bdiv.perma.tb[1, "P"], 3))),
                               "\nPERM (", bdiv.perma.tb[2, "Source"], ") F: ", sprintf("%1.3f", bdiv.perma.tb[2, "F"]),"; R2: ", sprintf("%1.3f", bdiv.perma.tb[2, "R2"]),"; p-value: ", ifelse(bdiv.perma.tb[2, "P"] < 0.001, "<0.001", sprintf("%1.3f", round(bdiv.perma.tb[2, "P"], 3))),
                               "\nPERM (", bdiv.perma.tb[3, "Source"], ") F: ", sprintf("%1.3f", bdiv.perma.tb[3, "F"]),"; R2: ", sprintf("%1.3f", bdiv.perma.tb[3, "R2"]),"; p-value: ", ifelse(bdiv.perma.tb[3, "P"] < 0.001, "<0.001", sprintf("%1.3f", round(bdiv.perma.tb[3, "P"], 3))))) +
        scale_x_continuous(limits = ~ c(-1, 1) * max(abs(.x)), labels = scales::label_number(scale = 1, accuracy = 0.01)) +
        scale_y_continuous(limits = ~ c(-1, 1) * max(abs(.x)), labels = scales::label_number(scale = 1, accuracy = 0.01)) +
        guides(fill = guide_legend(override.aes = list(shape = 22, fill = spec.colors, colour = "black", size = 4), title = "")) + 
        guides(shape = guide_legend(override.aes = list(colour = "black", size = 3), title = "")) +
        theme(legend.position = "none", 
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
              plot.subtitle = element_text(size = 7, colour = 'black'),
              aspect.ratio = 1)
      gg.bdiv.pcoa
      
      bdiv.plots.2[[j]] <- gg.bdiv.pcoa
      
    }
    
    gg.bdiv.pcoa <- bdiv.plots.2[[1]] + bdiv.plots.2[[2]] + bdiv.plots.2[[3]] + (bdiv.plots.2[[4]] + theme(legend.position = "right")) + plot_layout(nrow = 1)
    
    print(gg.bdiv.pcoa)
    
    bdiv.plots.1[[i]] <- gg.bdiv.pcoa
    
  }
  
  bdiv.grip <- 
    cowplot::plot_grid(
      bdiv.plots.1[[1]],
      bdiv.plots.1[[2]], ncol = 1)
  
  ggsave(filename = paste0(path, "figures/svg/BetaDiv/BetaDiv-2w-", amp, ".svg"), 
         plot = bdiv.grip, 
         dpi = 1200,
         width = 4000 * 6,
         height = 4000 * 3,
         units = "px")
  
  ggsave(filename = paste0(path, "figures/png/BetaDiv/BetaDiv-2w-", amp, ".png"), 
         plot = bdiv.grip, 
         dpi = 1200,
         width = 4000 * 6,
         height = 4000 * 3,
         units = "px")
}

my.ps.table.tss <- ps.table.fun.tss
amp <- "ITS"

{
  bdiv.indexes <- c("bray", "jaccard")
  names(bdiv.indexes) <- c("Bray-Curtis", "Jaccard")
  
  bdiv.plots.1 <- list()
  
  for (i in seq_along(bdiv.indexes)) {
    
    bdiv.plots.2 <- list()
    
    for (j in seq_along(unique(tb.metad$sample))) {
      
      s = as.character(unique(tb.metad$sample)[j])
      
      my.ps.table.tss.2 <- subset_samples(my.ps.table.tss, sample == s)
      
      # Calculo das distancias
      bdiv.dist <- phyloseq::distance(my.ps.table.tss.2, bdiv.indexes[[i]])
      
      # Análise PERMANOVA do indice de Bray-Curtis 
      
      bdiv.pval <- adonis2(bdiv.dist ~ species * location, data = sample_data(my.ps.table.tss.2) %>% data.frame(), method = bdiv.indexes[[i]], permutations = 9999)
      
      # Há diferença entre os grupos?
      bdiv.perma.tb <- 
        bdiv.pval %>% 
        as.data.frame() %>% 
        rownames_to_column() %>% 
        dplyr::rename("Source" = 1, "DF" = 2, "SS" = 3, "F" = 5, "P" = 6) %>% 
        mutate(Source = str_replace_all(Source, "\\:", " × "),
               Source = str_to_title(Source),
               sig = case_when(P <= 0.001 ~ "***", P <= 0.01 ~ "**", P <= 0.05 ~ "*", P <= 0.1 ~ ".", .default = " "))
      
      if (s == "Leaves") {
        
        write.xlsx(bdiv.perma.tb, file=paste0(path, "tables/BetaDiv_2W_", bdiv.indexes[[i]], "_", amp, ".xlsx"), sheetName = paste0("PERMANOVA (", s, ")"), append = F, row.names = F, showNA = F)
        
      } else {
        
        write.xlsx(bdiv.perma.tb, file=paste0(path, "tables/BetaDiv_2W_", bdiv.indexes[[i]], "_", amp, ".xlsx"), sheetName = paste0("PERMANOVA (", s, ")"), append = T, row.names = F, showNA = F)
        
      }
      
      bdiv.posthoc.c1 <- pairwiseAdonis::pairwise.adonis(bdiv.dist, sample_data(my.ps.table.tss.2)$species, p.adjust.m = "holm", perm = 9999) %>% 
        dplyr::rename("Pairs" = 1, "DF" = 2, "SS" = 3, "F" = 4, "P" = 6, "P(adj)" = 7) %>%  select(1, 2, 3, 5, 4, 6, 7, 8) %>% 
        mutate(sig = case_when(`P(adj)` <= 0.001 ~ "***", `P(adj)` <= 0.01 ~ "**", `P(adj)` <= 0.05 ~ "*", `P(adj)` <= 0.1 ~ ".", .default = " "), Pairs = str_replace_all(Pairs, " vs ", " × "))
      
      bdiv.posthoc.c2 <- pairwiseAdonis::pairwise.adonis(bdiv.dist, sample_data(my.ps.table.tss.2)$location, p.adjust.m = "holm", perm = 9999) %>% 
        dplyr::rename("Pairs" = 1, "DF" = 2, "SS" = 3, "F" = 4, "P" = 6, "P(adj)" = 7) %>%  select(1, 2, 3, 5, 4, 6, 7, 8) %>% 
        mutate(sig = case_when(`P(adj)` <= 0.001 ~ "***", `P(adj)` <= 0.01 ~ "**", `P(adj)` <= 0.05 ~ "*", `P(adj)` <= 0.1 ~ ".", .default = " "), Pairs = str_replace_all(Pairs, " vs ", " × "))
      
      bdiv.posthoc.c3 <- pairwiseAdonis::pairwise.adonis(bdiv.dist, sample_data(my.ps.table.tss.2)$species_location, p.adjust.m = "holm", perm = 9999) %>% 
        dplyr::rename("Pairs" = 1, "DF" = 2, "SS" = 3, "F" = 4, "P" = 6, "P(adj)" = 7) %>%  select(1, 2, 3, 5, 4, 6, 7, 8) %>% 
        mutate(sig = case_when(`P(adj)` <= 0.001 ~ "***", `P(adj)` <= 0.01 ~ "**", `P(adj)` <= 0.05 ~ "*", `P(adj)` <= 0.1 ~ ".", .default = " "), Pairs = str_replace_all(Pairs, " vs ", " × "))
      
      write.xlsx(bdiv.posthoc.c1, file=paste0(path, "tables/BetaDiv_2W_", bdiv.indexes[[i]], "_", amp, ".xlsx"), sheetName = paste0("Species (", s, ")"), append = T, row.names = F, showNA = F)
      write.xlsx(bdiv.posthoc.c2, file=paste0(path, "tables/BetaDiv_2W_", bdiv.indexes[[i]], "_", amp, ".xlsx"), sheetName = paste0("Location (", s, ")"), append = T, row.names = F, showNA = F)
      write.xlsx(bdiv.posthoc.c3, file=paste0(path, "tables/BetaDiv_2W_", bdiv.indexes[[i]], "_", amp, ".xlsx"), sheetName = paste0("Species × Location (", s, ")"), append = T, row.names = F, showNA = F)
      
      # Ordenação 
      bdiv.ord <- ordinate(my.ps.table.tss.2, "PCoA", distance = bdiv.dist)
      
      # Gráfico
      
      gg.bdiv.pcoa <- 
        plot_ordination(my.ps.table.tss.2, bdiv.ord, axes = c(1, 2)) +
        theme_bw(base_family = "Liberation Sans") + 
        geom_vline(xintercept = 0, size = 0.25, linetype = 2) +
        geom_hline(yintercept = 0, size = 0.25, linetype = 2) +
        geom_point(aes(fill = sample_data(my.ps.table.tss.2)$species, shape = sample_data(my.ps.table.tss.2)$location), size = 3, inherit.aes = T) +
        scale_fill_manual(values = spec.colors) +
        scale_shape_manual(values = loca.shapes) +
        xlab(paste0("\nPCoA 1 (",round(bdiv.ord[["values"]][["Relative_eig"]][1]*100, 2),"%)")) +
        ylab(paste0("PCoA 2 (",round(bdiv.ord[["values"]][["Relative_eig"]][2]*100, 2),"%)\n")) +
        labs(title = s,
             subtitle = paste0("PERM (", bdiv.perma.tb[1, "Source"], ") F: ", sprintf("%1.3f", bdiv.perma.tb[1, "F"]),"; R2: ", sprintf("%1.3f", bdiv.perma.tb[1, "R2"]),"; p-value: ", ifelse(bdiv.perma.tb[1, "P"] < 0.001, "<0.001", sprintf("%1.3f", round(bdiv.perma.tb[1, "P"], 3))),
                               "\nPERM (", bdiv.perma.tb[2, "Source"], ") F: ", sprintf("%1.3f", bdiv.perma.tb[2, "F"]),"; R2: ", sprintf("%1.3f", bdiv.perma.tb[2, "R2"]),"; p-value: ", ifelse(bdiv.perma.tb[2, "P"] < 0.001, "<0.001", sprintf("%1.3f", round(bdiv.perma.tb[2, "P"], 3))),
                               "\nPERM (", bdiv.perma.tb[3, "Source"], ") F: ", sprintf("%1.3f", bdiv.perma.tb[3, "F"]),"; R2: ", sprintf("%1.3f", bdiv.perma.tb[3, "R2"]),"; p-value: ", ifelse(bdiv.perma.tb[3, "P"] < 0.001, "<0.001", sprintf("%1.3f", round(bdiv.perma.tb[3, "P"], 3))))) +
        scale_x_continuous(limits = ~ c(-1, 1) * max(abs(.x)), labels = scales::label_number(scale = 1, accuracy = 0.01)) +
        scale_y_continuous(limits = ~ c(-1, 1) * max(abs(.x)), labels = scales::label_number(scale = 1, accuracy = 0.01)) +
        guides(fill = guide_legend(override.aes = list(shape = 22, fill = spec.colors, colour = "black", size = 4), title = "")) + 
        guides(shape = guide_legend(override.aes = list(colour = "black", size = 3), title = "")) +
        theme(legend.position = "none", 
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
              plot.subtitle = element_text(size = 7, colour = 'black'),
              aspect.ratio = 1)
      gg.bdiv.pcoa
      
      bdiv.plots.2[[j]] <- gg.bdiv.pcoa
      
    }
    
    gg.bdiv.pcoa <- bdiv.plots.2[[1]] + bdiv.plots.2[[2]] + bdiv.plots.2[[3]] + (bdiv.plots.2[[4]] + theme(legend.position = "right")) + plot_layout(nrow = 1)
    
    print(gg.bdiv.pcoa)
    
    bdiv.plots.1[[i]] <- gg.bdiv.pcoa
    
  }
  
  bdiv.grip <- 
    cowplot::plot_grid(
      bdiv.plots.1[[1]],
      bdiv.plots.1[[2]], ncol = 1)
  
  ggsave(filename = paste0(path, "figures/svg/BetaDiv/BetaDiv-2w-", amp, ".svg"), 
         plot = bdiv.grip, 
         dpi = 1200,
         width = 4000 * 6,
         height = 4000 * 3,
         units = "px")
  
  ggsave(filename = paste0(path, "figures/png/BetaDiv/BetaDiv-2w-", amp, ".png"), 
         plot = bdiv.grip, 
         dpi = 1200,
         width = 4000 * 6,
         height = 4000 * 3,
         units = "px")
}

# DAA Tax -----------------------------------------------------------------

get.DA <- function(ps.table.subset) {
  
  rm(list = ls(pattern = "da.glom"))
  
  da.glom.k = tax_glom(ps.table.subset, taxrank="Kingdom")
  da.glom.p = tax_glom(ps.table.subset, taxrank="Phylum")
  da.glom.c = tax_glom(ps.table.subset, taxrank="Class")
  da.glom.o = tax_glom(ps.table.subset, taxrank="Order")
  da.glom.f = tax_glom(ps.table.subset, taxrank="Family")
  da.glom.g = tax_glom(ps.table.subset, taxrank="Genus")
  da.glom.s = tax_glom(ps.table.subset, taxrank="Species")
  
  gloms = ls(pattern = "da.glom.")
  
  lvl = sapply(strsplit(ls(pattern = "da.glom."), split = "glom."), `[`, 2)
  lvl = str_replace(lvl, "^k$", "Kingdom")
  lvl = str_replace(lvl, "^p$", "Phylum")
  lvl = str_replace(lvl, "^c$", "Class")
  lvl = str_replace(lvl, "^o$", "Order")
  lvl = str_replace(lvl, "^f$", "Family")
  lvl = str_replace(lvl, "^g$", "Genus")
  lvl = str_replace(lvl, "^s$", "Species")
  
  tbDESeq2final = data.frame(check.names = F)
  
  for (i in seq_along(lvl)) {
    
    # if (gloms[i] %in% c("da.glom.k")) { 
    #   
    #   next 
    #   
    # }
    
    tbDESeq2tmp = get(gloms[i])
    
    g1 = sort(unique(sample_data(tbDESeq2tmp)$Group))[1]
    g2 = sort(unique(sample_data(tbDESeq2tmp)$Group))[2] 
    
    DESeq2tmp = phyloseq_to_deseq2(tbDESeq2tmp, ~ Group)
    DESeq2tmp = DESeq(DESeq2tmp, test = 'Wald', fitType = 'mean')
    
    DESeq2tmp.res = results(DESeq2tmp, cooksCutoff = FALSE)
    #DESeq2tmp.sig = DESeq2tmp.res[which(DESeq2tmp.res$pvalue < 0.05), ]
    DESeq2tmp.sig = DESeq2tmp.res
    
    if (DESeq2tmp.sig@nrows == 0) { 
      
      next 
      
    } else {
      
      DESeq2tmp.sig2 = DESeq2tmp.sig %>% 
        as.data.frame(check.names = F) %>% 
        dplyr::mutate("Group" = if_else(log2FoldChange > 0, g2, g1)) %>% 
        dplyr::mutate("ID" = rownames(.))
      
      tbDESeq2tmp = as.data.frame(check.names = F, tax_table(tbDESeq2tmp)) %>% dplyr::mutate(ID = row.names(.))
      
      DESeq2tmp.sig2 = merge(DESeq2tmp.sig2, tbDESeq2tmp, by = "ID", all.x = T)
      
      DESeq2tmp.sig2 = DESeq2tmp.sig2 %>% 
        dplyr::mutate("rank" = lvl[i]) %>% 
        dplyr::rename(., "taxa" = lvl[i]) %>% 
        dplyr::mutate("comp" = paste0(g1, " vs ", g2))
      
      rownames(DESeq2tmp.sig2) = NULL
      
      tbDESeq2final = rbind(tbDESeq2final, DESeq2tmp.sig2 %>% 
                              filter(!str_detect(taxa, "Unclassified")) %>% 
                              select(taxa, rank, Group, comp, log2FoldChange:padj)) %>% 
        arrange(-log2FoldChange)
      
    }
    
  }
  
  return(tbDESeq2final)
  
}

# Contrastes: Sample, Species, Location

# Cont1 (Sample)
ps.cont.smp.lv <- merge_phyloseq(subset_samples(ps.table, sample == "Leaves"), subset_samples(ps.table, sample != "Leaves"))
ps.cont.smp.rt <- merge_phyloseq(subset_samples(ps.table, sample == "Roots"), subset_samples(ps.table, sample != "Roots"))
ps.cont.smp.rz <- merge_phyloseq(subset_samples(ps.table, sample == "Rhizosphere"), subset_samples(ps.table, sample != "Rhizosphere"))
ps.cont.smp.bs <- merge_phyloseq(subset_samples(ps.table, sample == "Bulk Soil"), subset_samples(ps.table, sample != "Bulk Soil"))

sample_data(ps.cont.smp.lv) <- data.frame(check.names = F, sample_data(ps.cont.smp.lv)) %>% mutate(Group = ifelse(sample == "Leaves", 2, 1)) %>% arrange(Group)
sample_data(ps.cont.smp.rt) <- data.frame(check.names = F, sample_data(ps.cont.smp.rt)) %>% mutate(Group = ifelse(sample == "Roots", 2, 1)) %>% arrange(Group)
sample_data(ps.cont.smp.rz) <- data.frame(check.names = F, sample_data(ps.cont.smp.rz)) %>% mutate(Group = ifelse(sample == "Rhizosphere", 2, 1)) %>% arrange(Group)
sample_data(ps.cont.smp.bs) <- data.frame(check.names = F, sample_data(ps.cont.smp.bs)) %>% mutate(Group = ifelse(sample == "Bulk Soil", 2, 1)) %>% arrange(Group)

da.cont.smp.lv <- get.DA(ps.cont.smp.lv) %>% mutate(Group = ifelse(Group == 2, "Enriched", "Depleted"), comp = "sample:Leaves") %>% select(taxa, rank, Group, comp, everything())
da.cont.smp.rt <- get.DA(ps.cont.smp.rt) %>% mutate(Group = ifelse(Group == 2, "Enriched", "Depleted"), comp = "sample:Roots") %>% select(taxa, rank, Group, comp, everything())
da.cont.smp.rz <- get.DA(ps.cont.smp.rz) %>% mutate(Group = ifelse(Group == 2, "Enriched", "Depleted"), comp = "sample:Rhizosphere") %>% select(taxa, rank, Group, comp, everything())
da.cont.smp.bs <- get.DA(ps.cont.smp.bs) %>% mutate(Group = ifelse(Group == 2, "Enriched", "Depleted"), comp = "sample:Bulk Soil") %>% select(taxa, rank, Group, comp, everything())

da.cont.smp <- rbind(da.cont.smp.lv, da.cont.smp.rt, da.cont.smp.rz, da.cont.smp.bs)

# Cont2 (Species)
ps.cont.sp <- merge_phyloseq(subset_samples(ps.table, species == "E. guineensis"), subset_samples(ps.table, species == "OxG Hybrid"))
sample_data(ps.cont.sp) <- data.frame(check.names = F, sample_data(ps.cont.sp)) %>% mutate(Group = ifelse(species == "E. guineensis", 2, 1)) %>% arrange(Group)
da.cont.sp <- get.DA(ps.cont.sp) %>% mutate(Group = ifelse(Group == 2, "E. guineensis", "OxG Hybrid"), comp = "species") %>% select(taxa, rank, Group, comp, everything())

# Cont3 (Location)
ps.cont.lc <- merge_phyloseq(subset_samples(ps.table, location == "Santa Marta"), subset_samples(ps.table, location == "El Diamante"))
sample_data(ps.cont.lc) <- data.frame(check.names = F, sample_data(ps.cont.lc)) %>% mutate(Group = ifelse(location == "Santa Marta", 2, 1)) %>% arrange(Group)
da.cont.lc <- get.DA(ps.cont.lc) %>% mutate(Group = ifelse(Group == 2, "Santa Marta", "El Diamante"), comp = "location") %>% select(taxa, rank, Group, comp, everything())

# Contrastes: By Sample -> Species, Location

# Leaves
ps.da.lv <- subset_samples(ps.table, sample == "Leaves") %>% prune_taxa(taxa_sums(.) > 0, .)

ps.cont.lv.sp <- merge_phyloseq(subset_samples(ps.da.lv, species == "E. guineensis"), subset_samples(ps.da.lv, species == "OxG Hybrid"))
sample_data(ps.cont.lv.sp) <- data.frame(check.names = F, sample_data(ps.cont.lv.sp)) %>% mutate(Group = ifelse(species == "E. guineensis", 2, 1)) %>% arrange(Group)
da.cont.lv.sp <- get.DA(ps.cont.lv.sp) %>% mutate(Group = ifelse(Group == 2, "E. guineensis", "OxG Hybrid"), comp = "species:Leaves") %>% select(taxa, rank, Group, comp, everything())

ps.cont.lv.lc <- merge_phyloseq(subset_samples(ps.da.lv, location == "Santa Marta"), subset_samples(ps.da.lv, location == "El Diamante"))
sample_data(ps.cont.lv.lc) <- data.frame(check.names = F, sample_data(ps.cont.lv.lc)) %>% mutate(Group = ifelse(location == "Santa Marta", 2, 1)) %>% arrange(Group)
da.cont.lv.lc <- get.DA(ps.cont.lv.lc) %>% mutate(Group = ifelse(Group == 2, "Santa Marta", "El Diamante"), comp = "location:Leaves") %>% select(taxa, rank, Group, comp, everything())

# Root
ps.da.rt <- subset_samples(ps.table, sample == "Roots") %>% prune_taxa(taxa_sums(.) > 0, .)

ps.cont.rt.sp <- merge_phyloseq(subset_samples(ps.da.rt, species == "E. guineensis"), subset_samples(ps.da.rt, species == "OxG Hybrid"))
sample_data(ps.cont.rt.sp) <- data.frame(check.names = F, sample_data(ps.cont.rt.sp)) %>% mutate(Group = ifelse(species == "E. guineensis", 2, 1)) %>% arrange(Group)
da.cont.rt.sp <- get.DA(ps.cont.rt.sp) %>% mutate(Group = ifelse(Group == 2, "E. guineensis", "OxG Hybrid"), comp = "species:Roots") %>% select(taxa, rank, Group, comp, everything())

ps.cont.rt.lc <- merge_phyloseq(subset_samples(ps.da.rt, location == "Santa Marta"), subset_samples(ps.da.rt, location == "El Diamante"))
sample_data(ps.cont.rt.lc) <- data.frame(check.names = F, sample_data(ps.cont.rt.lc)) %>% mutate(Group = ifelse(location == "Santa Marta", 2, 1)) %>% arrange(Group)
da.cont.rt.lc <- get.DA(ps.cont.rt.lc) %>% mutate(Group = ifelse(Group == 2, "Santa Marta", "El Diamante"), comp = "location:Roots") %>% select(taxa, rank, Group, comp, everything())

# Rhizosphere
ps.da.rz <- subset_samples(ps.table, sample == "Rhizosphere") %>% prune_taxa(taxa_sums(.) > 0, .)

ps.cont.rz.sp <- merge_phyloseq(subset_samples(ps.da.rz, species == "E. guineensis"), subset_samples(ps.da.rz, species == "OxG Hybrid"))
sample_data(ps.cont.rz.sp) <- data.frame(check.names = F, sample_data(ps.cont.rz.sp)) %>% mutate(Group = ifelse(species == "E. guineensis", 2, 1)) %>% arrange(Group)
da.cont.rz.sp <- get.DA(ps.cont.rz.sp) %>% mutate(Group = ifelse(Group == 2, "E. guineensis", "OxG Hybrid"), comp = "species:Rhizosphere") %>% select(taxa, rank, Group, comp, everything())

ps.cont.rz.lc <- merge_phyloseq(subset_samples(ps.da.rz, location == "Santa Marta"), subset_samples(ps.da.rz, location == "El Diamante"))
sample_data(ps.cont.rz.lc) <- data.frame(check.names = F, sample_data(ps.cont.rz.lc)) %>% mutate(Group = ifelse(location == "Santa Marta", 2, 1)) %>% arrange(Group)
da.cont.rz.lc <- get.DA(ps.cont.rz.lc) %>% mutate(Group = ifelse(Group == 2, "Santa Marta", "El Diamante"), comp = "location:Rhizosphere") %>% select(taxa, rank, Group, comp, everything())

# Bulk Soil
ps.da.bs <- subset_samples(ps.table, sample == "Bulk Soil") %>% prune_taxa(taxa_sums(.) > 0, .)

ps.cont.bs.sp <- merge_phyloseq(subset_samples(ps.da.bs, species == "E. guineensis"), subset_samples(ps.da.bs, species == "OxG Hybrid"))
sample_data(ps.cont.bs.sp) <- data.frame(check.names = F, sample_data(ps.cont.bs.sp)) %>% mutate(Group = ifelse(species == "E. guineensis", 2, 1)) %>% arrange(Group)
da.cont.bs.sp <- get.DA(ps.cont.bs.sp) %>% mutate(Group = ifelse(Group == 2, "E. guineensis", "OxG Hybrid"), comp = "species:Bulk Soil") %>% select(taxa, rank, Group, comp, everything())

ps.cont.bs.lc <- merge_phyloseq(subset_samples(ps.da.bs, location == "Santa Marta"), subset_samples(ps.da.bs, location == "El Diamante"))
sample_data(ps.cont.bs.lc) <- data.frame(check.names = F, sample_data(ps.cont.bs.lc)) %>% mutate(Group = ifelse(location == "Santa Marta", 2, 1)) %>% arrange(Group)
da.cont.bs.lc <- get.DA(ps.cont.bs.lc) %>% mutate(Group = ifelse(Group == 2, "Santa Marta", "El Diamante"), comp = "location:Bulk Soil") %>% select(taxa, rank, Group, comp, everything())

da.cont.smp.sp <- rbind(da.cont.lv.sp, da.cont.rt.sp, da.cont.rz.sp, da.cont.bs.sp)
da.cont.smp.lc <- rbind(da.cont.lv.lc, da.cont.rt.lc, da.cont.rz.lc, da.cont.bs.lc)

# 

da.glom.tss <- rbind(
  
  merge(data.frame(check.names = F, tax_table(phyloseq_standardize_otu_abundance(tax_glom(ps.table, taxrank="Kingdom"))))["Kingdom"],
        data.frame(check.names = F, otu_table(phyloseq_standardize_otu_abundance(tax_glom(ps.table, taxrank="Kingdom")))),
        by = 0)[-1] %>% dplyr::mutate(taxa = Kingdom, kingdom = Kingdom) %>% select(kingdom, taxa, paste(tb.metad$ID)) %>% 
    pivot_longer(., cols = -c(kingdom, taxa), names_to = "ID", values_to = "rel_abund") %>% 
    merge(., tb.metad, by = "ID", sort = F) %>% select(ID, species, sample, location, species_sample, sample_location, kingdom, taxa, rel_abund),
  
  merge(data.frame(check.names = F, tax_table(phyloseq_standardize_otu_abundance(tax_glom(ps.table, taxrank="Phylum"))))[c("Kingdom", "Phylum")],
        data.frame(check.names = F, otu_table(phyloseq_standardize_otu_abundance(tax_glom(ps.table, taxrank="Phylum")))),
        by = 0)[-1] %>% dplyr::mutate(taxa = Phylum, kingdom = Kingdom) %>% select(kingdom, taxa, paste(tb.metad$ID)) %>% 
    pivot_longer(., cols = -c(kingdom, taxa), names_to = "ID", values_to = "rel_abund") %>% 
    merge(., tb.metad, by = "ID", sort = F) %>% select(ID, species, sample, location, species_sample, sample_location, kingdom, taxa, rel_abund),
  
  merge(data.frame(check.names = F, tax_table(phyloseq_standardize_otu_abundance(tax_glom(ps.table, taxrank="Class"))))[c("Kingdom", "Class")],
        data.frame(check.names = F, otu_table(phyloseq_standardize_otu_abundance(tax_glom(ps.table, taxrank="Class")))),
        by = 0)[-1] %>% dplyr::mutate(taxa = Class, kingdom = Kingdom) %>% select(kingdom, taxa, paste(tb.metad$ID)) %>% 
    pivot_longer(., cols = -c(kingdom, taxa), names_to = "ID", values_to = "rel_abund") %>% 
    merge(., tb.metad, by = "ID", sort = F) %>% select(ID, species, sample, location, species_sample, sample_location, kingdom, taxa, rel_abund),
  
  merge(data.frame(check.names = F, tax_table(phyloseq_standardize_otu_abundance(tax_glom(ps.table, taxrank="Order"))))[c("Kingdom", "Order")],
        data.frame(check.names = F, otu_table(phyloseq_standardize_otu_abundance(tax_glom(ps.table, taxrank="Order")))),
        by = 0)[-1] %>% dplyr::mutate(taxa = Order, kingdom = Kingdom) %>% select(kingdom, taxa, paste(tb.metad$ID)) %>% 
    pivot_longer(., cols = -c(kingdom, taxa), names_to = "ID", values_to = "rel_abund") %>% 
    merge(., tb.metad, by = "ID", sort = F) %>% select(ID, species, sample, location, species_sample, sample_location, kingdom, taxa, rel_abund),
  
  merge(data.frame(check.names = F, tax_table(phyloseq_standardize_otu_abundance(tax_glom(ps.table, taxrank="Family"))))[c("Kingdom", "Family")],
        data.frame(check.names = F, otu_table(phyloseq_standardize_otu_abundance(tax_glom(ps.table, taxrank="Family")))),
        by = 0)[-1] %>% dplyr::mutate(taxa = Family, kingdom = Kingdom) %>% select(kingdom, taxa, paste(tb.metad$ID)) %>% 
    pivot_longer(., cols = -c(kingdom, taxa), names_to = "ID", values_to = "rel_abund") %>% 
    merge(., tb.metad, by = "ID", sort = F) %>% select(ID, species, sample, location, species_sample, sample_location, kingdom, taxa, rel_abund),
  
  merge(data.frame(check.names = F, tax_table(phyloseq_standardize_otu_abundance(tax_glom(ps.table, taxrank="Genus"))))[c("Kingdom", "Genus")],
        data.frame(check.names = F, otu_table(phyloseq_standardize_otu_abundance(tax_glom(ps.table, taxrank="Genus")))),
        by = 0)[-1] %>% dplyr::mutate(taxa = Genus, kingdom = Kingdom) %>% select(kingdom, taxa, paste(tb.metad$ID)) %>% 
    pivot_longer(., cols = -c(kingdom, taxa), names_to = "ID", values_to = "rel_abund") %>% 
    merge(., tb.metad, by = "ID", sort = F) %>% select(ID, species, sample, location, species_sample, sample_location, kingdom, taxa, rel_abund),
  
  merge(data.frame(check.names = F, tax_table(phyloseq_standardize_otu_abundance(tax_glom(ps.table, taxrank="Species"))))[c("Kingdom", "Species")],
        data.frame(check.names = F, otu_table(phyloseq_standardize_otu_abundance(tax_glom(ps.table, taxrank="Species")))),
        by = 0)[-1] %>% dplyr::mutate(taxa = Species, kingdom = Kingdom) %>% select(kingdom, taxa, paste(tb.metad$ID)) %>% 
    pivot_longer(., cols = -c(kingdom, taxa), names_to = "ID", values_to = "rel_abund") %>% 
    merge(., tb.metad, by = "ID", sort = F) %>% select(ID, species, sample, location, species_sample, sample_location, kingdom, taxa, rel_abund)
  
)

SE <- function(x) sd(x) / sqrt(length(x))

da.cont.smp
da.cont.sp
da.cont.lc
da.cont.smp.sp
da.cont.smp.lc

da.glom.tss.cont.smp <- 
  da.glom.tss %>% 
  group_by(kingdom, taxa, sample) %>% 
  summarise(mean = mean(rel_abund), 
            SE = SE(rel_abund)) %>% 
  pivot_wider(., names_from = "sample", values_from = c("mean", "SE")) %>% 
  select(kingdom, taxa, ends_with("Leaves"), ends_with("Roots"), ends_with("Rhizosphere"),  ends_with("Bulk Soil")) %>% 
  ungroup() %>% 
  data.frame(check.names = F)

da.glom.tss.cont.sp <- 
  da.glom.tss %>% 
  group_by(kingdom, taxa, species) %>% 
  summarise(mean = mean(rel_abund), 
            SE = SE(rel_abund)) %>% 
  pivot_wider(., names_from = "species", values_from = c("mean", "SE")) %>% 
  select(kingdom, taxa, ends_with("E. guineensis"), ends_with("OxG Hybrid")) %>% 
  ungroup() %>% 
  data.frame(check.names = F)

da.glom.tss.cont.lc <- 
  da.glom.tss %>% 
  group_by(kingdom, taxa, location) %>% 
  summarise(mean = mean(rel_abund), 
            SE = SE(rel_abund)) %>% 
  pivot_wider(., names_from = "location", values_from = c("mean", "SE")) %>% 
  select(kingdom, taxa, ends_with("Santa Marta"), ends_with("El Diamante")) %>% 
  ungroup() %>% 
  data.frame(check.names = F)

da.glom.tss.cont.smp.sp <- 
  da.glom.tss %>% 
  group_by(kingdom, taxa, species_sample) %>% 
  summarise(mean = mean(rel_abund), 
            SE = SE(rel_abund)) %>% 
  pivot_wider(., names_from = "species_sample", values_from = c("mean", "SE")) %>% 
  select(kingdom, taxa, 
         ends_with("E. guineensis : Leaves"), ends_with("OxG Hybrid : Leaves"),
         ends_with("E. guineensis : Roots"), ends_with("OxG Hybrid : Roots"),
         ends_with("E. guineensis : Rhizosphere"), ends_with("OxG Hybrid : Rhizosphere"),
         ends_with("E. guineensis : Bulk Soil"), ends_with("OxG Hybrid : Bulk Soil")) %>% 
  ungroup() %>% 
  data.frame(check.names = F)

da.glom.tss.cont.smp.lc <- 
  da.glom.tss %>% 
  group_by(kingdom, taxa, sample_location) %>% 
  summarise(mean = mean(rel_abund), 
            SE = SE(rel_abund)) %>% 
  pivot_wider(., names_from = "sample_location", values_from = c("mean", "SE")) %>% 
  select(kingdom, taxa, 
         ends_with("Leaves : Santa Marta"), ends_with("Leaves : El Diamante"),
         ends_with("Roots : Santa Marta"), ends_with("Roots : El Diamante"),
         ends_with("Rhizosphere : Santa Marta"), ends_with("Rhizosphere : El Diamante"),
         ends_with("Bulk Soil : Santa Marta"), ends_with("Bulk Soil : El Diamante")) %>% 
  ungroup() %>% 
  data.frame(check.names = F)

#

da.taxa.tss.cont.smp <- 
  merge(da.cont.smp, da.glom.tss.cont.smp) %>% 
  mutate(rank = factor(rank, levels = c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species"))) %>% 
  mutate(sig = ifelse(padj < .05 & abs(log2FoldChange) > log2(2), "*", NA_character_)) %>% 
  arrange(sig, comp, rank, log2FoldChange) %>% 
  select(names(da.cont.smp), sig, names(da.glom.tss.cont.smp)) %>% select(kingdom, everything())

da.taxa.tss.cont.sp <- 
  merge(da.cont.sp, da.glom.tss.cont.sp) %>% 
  mutate(rank = factor(rank, levels = c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species"))) %>% 
  mutate(sig = ifelse(padj < .05 & abs(log2FoldChange) > log2(2), "*", NA_character_)) %>% 
  arrange(sig, comp, rank, log2FoldChange) %>% 
  select(names(da.cont.sp), sig, names(da.glom.tss.cont.sp)) %>% select(kingdom, everything())

da.taxa.tss.cont.lc <- 
  merge(da.cont.lc, da.glom.tss.cont.lc) %>% 
  mutate(rank = factor(rank, levels = c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species"))) %>% 
  mutate(sig = ifelse(padj < .05 & abs(log2FoldChange) > log2(2), "*", NA_character_)) %>% 
  arrange(sig, comp, rank, log2FoldChange) %>% 
  select(names(da.cont.lc), sig, names(da.glom.tss.cont.lc)) %>% select(kingdom, everything())

da.taxa.tss.cont.smp.sp <- 
  merge(da.cont.smp.sp, da.glom.tss.cont.smp.sp) %>% 
  mutate(rank = factor(rank, levels = c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species"))) %>% 
  mutate(sig = ifelse(padj < .05 & abs(log2FoldChange) > log2(2), "*", NA_character_)) %>% 
  arrange(sig, comp, rank, log2FoldChange) %>% 
  select(names(da.cont.smp.sp), sig, names(da.glom.tss.cont.smp.sp)) %>% select(kingdom, everything())

da.taxa.tss.cont.smp.lc <- 
  merge(da.cont.smp.lc, da.glom.tss.cont.smp.lc) %>% 
  mutate(rank = factor(rank, levels = c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species"))) %>% 
  mutate(sig = ifelse(padj < .05 & abs(log2FoldChange) > log2(2), "*", NA_character_)) %>% 
  arrange(sig, comp, rank, log2FoldChange) %>% 
  select(names(da.cont.smp.lc), sig, names(da.glom.tss.cont.smp.lc)) %>% select(kingdom, everything())

#

ls.ann <- 
  list(
    "Sample" = da.taxa.tss.cont.smp,
    "Species" = da.taxa.tss.cont.sp,
    "Location" = da.taxa.tss.cont.lc,
    "Sample × Species" = da.taxa.tss.cont.smp.sp,
    "Sample × Location" = da.taxa.tss.cont.smp.lc
  )

openxlsx::write.xlsx(x = ls.ann, file = paste0(path, "tables/DiffAbundTaxa", ".xlsx"), rowNames = T)

#
table(da.taxa.tss.cont.smp$sig)
table(da.taxa.tss.cont.sp$sig)
table(da.taxa.tss.cont.lc$sig)
table(da.taxa.tss.cont.smp.sp$sig)
table(da.taxa.tss.cont.smp.lc$sig)

# Gráficos

# 1 Spec

da.gg.cont.1 <-
  da.taxa.tss.cont.smp.sp %>% 
  filter(rank %in% c("Phylum", "Family")) %>% 
  filter(sig == "*") %>% 
  mutate(taxa = paste0(kingdom, "; ", taxa),
         taxa = make.unique(taxa, sep = "||"), 
         taxa = fct_reorder(taxa, log2FoldChange)) %>% 
  arrange(rank)

tmp.ranks <- unique(da.gg.cont.1$rank)

gg.da.plot.dot.1 <- list()

for (i in seq_along(tmp.ranks)) {
  
  da.gg.cont.1 %>% 
    filter(rank == tmp.ranks[i]) %>% 
    mutate(comp = str_remove(comp, ".*:")) %>% 
    ggplot(., aes(x = log2FoldChange, y = taxa, fill = Group)) + 
    facet_grid(comp ~ ., scales = "free", space = "free") +
    geom_stripes(odd = "#33333333", even = "#00000000") +
    geom_errorbar(width=.15, position=position_dodge(.9), stat='identity', aes(xmin = log2FoldChange - lfcSE, xmax = log2FoldChange + lfcSE)) +
    geom_point(shape = 21, size = 3) +
    geom_vline(xintercept = 0, size = 0.25, linetype = 2) +
    theme_bw() +
    scale_x_continuous(limits = ~ c(-1, 1) * max(abs(.x))) +
    scale_y_discrete(labels = function(x) gsub("\\|\\|.+$", "", x)) +
    scale_fill_manual(values = spec.colors) +
    labs(y = tmp.ranks[i], x = "Log2 Fold-Change", fill = "") +
    theme(legend.position = "none", 
          legend.text = element_text(size = 9, colour = 'black'),
          legend.title = element_text(size = 10, colour = 'black', face = "bold"),
          strip.text.y = element_markdown(size = 8, colour = 'black', face = "bold", angle = 0),
          axis.line.x = element_line(colour = 'black', linewidth = 0),
          axis.line.y = element_line(colour = 'black', linewidth = 0),
          axis.title.x = element_text(size = 8, face = 'bold', colour = 'black'),
          axis.title.y = element_blank(),
          axis.text.x = element_text(size = 6, colour = 'black'),
          axis.text.y = element_blank(),
          axis.ticks.y = element_blank(),
          plot.subtitle = element_text(size = 6, colour = 'black')) -> gg.da.bp.dot
  
  gg.da.plot.dot.1[[i]] <- gg.da.bp.dot
  
}

gg.da.plot.bar.1 <- list()

for (i in seq_along(tmp.ranks)) {
  
  da.gg.cont.1 %>% 
    select(-(log2FoldChange:sig)) %>% 
    pivot_longer(cols = -c(taxa:comp), names_to = c(".value", "group"), names_pattern = "(mean|SE)_(.*)") %>%
    filter(str_remove(comp, ".*\\:") == str_remove(group, ".*\\: ")) %>%
    mutate(Group = str_remove(group, " :.*")) %>% 
    mutate(comp = str_remove(comp, ".*:")) %>% 
    mutate_at(.vars = vars(mean, SE), .funs = ~ na_if(., 0)) %>% 
    filter(rank == tmp.ranks[i]) -> tmp.da.table
  
  ggplot(tmp.da.table, aes(x = mean, y = taxa, fill = Group)) + 
    facet_grid(comp ~ ., scales = "free", space = "free") +
    geom_stripes(odd = "#33333333", even = "#00000000") +
    geom_errorbar(width=.35, position=position_dodge(.9), stat='identity', aes(xmin = mean - SE, xmax = mean + SE)) +
    geom_bar(stat="identity", position=position_dodge()) +
    geom_vline(xintercept = 0, size = 0.25, linetype = 2) +
    theme_bw() +
    scale_x_continuous(labels = scales::percent_format(accuracy = 0.01, suffix = "")) +
    scale_y_discrete(labels = function(x) gsub("\\|\\|.+$", "", x)) +
    scale_fill_manual(values = spec.colors) +
    labs(y = tmp.ranks[i], x = "Rel. abundance (%)", fill = "") +
    theme(legend.position = "none", 
          legend.text = element_text(size = 9, colour = 'black'),
          legend.title = element_text(size = 10, colour = 'black', face = "bold"),
          strip.text.y = element_blank(),
          strip.background.y = element_blank(),
          axis.line.x = element_line(colour = 'black', linewidth = 0),
          axis.line.y = element_line(colour = 'black', linewidth = 0),
          axis.title.x = element_text(size = 8, face = 'bold', colour = 'black'),
          axis.title.y = element_text(size = 8, face = 'bold', colour = 'black', angle = 0, vjust = 0.5, hjust = 0),
          axis.text.x = element_text(size = 6, colour = 'black'),
          axis.text.y.right = element_blank(),
          axis.ticks.y.right = element_blank(),
          axis.text.y = element_text(size = 8, colour = 'black'),
          plot.subtitle = element_text(size = 6, colour = 'black')) -> gg.da.bp.bar
  
  gg.da.plot.bar.1[[i]] <- gg.da.bp.bar + scale_x_continuous(trans = "sqrt", labels = scales::percent_format(accuracy = 1, suffix = ""))
  
  
}

hei <- function(x, y) { (100 * nrow(x)) + (50 * length(unique(x[[y]]))) }

gg.da.plot.hei.1 <- list()

for (i in seq_along(tmp.ranks)) {
  
  tmp.da.table <- da.gg.cont.1 %>% filter(rank == tmp.ranks[i])
  
  gg.da.bp.hei <- hei(tmp.da.table, "comp")
  
  gg.da.plot.hei.1[[i]] <- gg.da.bp.hei
  
}

((gg.da.plot.bar.1[[1]] + gg.da.plot.dot.1[[1]]) / (gg.da.plot.bar.1[[2]] + gg.da.plot.dot.1[[2]])) + 
  plot_layout(heights = c(gg.da.plot.hei.1[[1]], gg.da.plot.hei.1[[2]]))

# 2 Loca

da.gg.cont.2 <-
  da.taxa.tss.cont.smp.lc %>% 
  filter(rank %in% c("Phylum", "Family")) %>% 
  filter(sig == "*") %>% 
  mutate(taxa = paste0(kingdom, "; ", taxa),
         taxa = make.unique(taxa, sep = "||"), 
         taxa = fct_reorder(taxa, log2FoldChange)) %>% 
  arrange(rank)

tmp.ranks <- unique(da.gg.cont.2$rank)

gg.da.plot.dot.2 <- list()

for (i in seq_along(tmp.ranks)) {
  
  da.gg.cont.2 %>% 
    filter(rank == tmp.ranks[i]) %>% 
    mutate(comp = str_remove(comp, ".*:")) %>% 
    ggplot(., aes(x = log2FoldChange, y = taxa, fill = Group)) + 
    facet_grid(comp ~ ., scales = "free", space = "free") +
    geom_stripes(odd = "#33333333", even = "#00000000") +
    geom_errorbar(width=.15, position=position_dodge(.9), stat='identity', aes(xmin = log2FoldChange - lfcSE, xmax = log2FoldChange + lfcSE)) +
    geom_point(shape = 21, size = 3) +
    geom_vline(xintercept = 0, size = 0.25, linetype = 2) +
    theme_bw() +
    scale_x_continuous(limits = ~ c(-1, 1) * max(abs(.x))) +
    scale_y_discrete(labels = function(x) gsub("\\|\\|.+$", "", x)) +
    scale_fill_manual(values = loca.colors) +
    labs(y = tmp.ranks[i], x = "Log2 Fold-Change", fill = "") +
    theme(legend.position = "none", 
          legend.text = element_text(size = 9, colour = 'black'),
          legend.title = element_text(size = 10, colour = 'black', face = "bold"),
          strip.text.y = element_markdown(size = 8, colour = 'black', face = "bold", angle = 0),
          axis.line.x = element_line(colour = 'black', linewidth = 0),
          axis.line.y = element_line(colour = 'black', linewidth = 0),
          axis.title.x = element_text(size = 8, face = 'bold', colour = 'black'),
          axis.title.y = element_blank(),
          axis.text.x = element_text(size = 6, colour = 'black'),
          axis.text.y = element_blank(),
          axis.ticks.y = element_blank(),
          plot.subtitle = element_text(size = 6, colour = 'black')) -> gg.da.bp.dot
  
  gg.da.plot.dot.2[[i]] <- gg.da.bp.dot
  
}

gg.da.plot.bar.2 <- list()

for (i in seq_along(tmp.ranks)) {
  
  da.gg.cont.2 %>% 
    select(-(log2FoldChange:sig)) %>% 
    pivot_longer(cols = -c(taxa:comp), names_to = c(".value", "group"), names_pattern = "(mean|SE)_(.*)") %>%
    filter(str_remove(comp, ".*\\:") == str_remove(group, " \\:.*")) %>%
    mutate(Group = str_remove(group, ".*: ")) %>% 
    mutate(comp = str_remove(comp, ".*:")) %>% 
    mutate_at(.vars = vars(mean, SE), .funs = ~ na_if(., 0)) %>% 
    filter(rank == tmp.ranks[i]) -> tmp.da.table
  
  ggplot(tmp.da.table, aes(x = mean, y = taxa, fill = Group)) + 
    facet_grid(comp ~ ., scales = "free", space = "free") +
    geom_stripes(odd = "#33333333", even = "#00000000") +
    geom_errorbar(width=.35, position=position_dodge(.9), stat='identity', aes(xmin = mean - SE, xmax = mean + SE)) +
    geom_bar(stat="identity", position=position_dodge()) +
    geom_vline(xintercept = 0, size = 0.25, linetype = 2) +
    theme_bw() +
    scale_x_continuous(labels = scales::percent_format(accuracy = 0.01, suffix = "")) +
    scale_y_discrete(labels = function(x) gsub("\\|\\|.+$", "", x)) +
    scale_fill_manual(values = loca.colors) +
    labs(y = tmp.ranks[i], x = "Rel. abundance (%)", fill = "") +
    theme(legend.position = "none", 
          legend.text = element_text(size = 9, colour = 'black'),
          legend.title = element_text(size = 10, colour = 'black', face = "bold"),
          strip.text.y = element_blank(),
          strip.background.y = element_blank(),
          axis.line.x = element_line(colour = 'black', linewidth = 0),
          axis.line.y = element_line(colour = 'black', linewidth = 0),
          axis.title.x = element_text(size = 8, face = 'bold', colour = 'black'),
          axis.title.y = element_text(size = 8, face = 'bold', colour = 'black', angle = 0, vjust = 0.5, hjust = 0),
          axis.text.x = element_text(size = 6, colour = 'black'),
          axis.text.y.right = element_blank(),
          axis.ticks.y.right = element_blank(),
          axis.text.y = element_text(size = 8, colour = 'black'),
          plot.subtitle = element_text(size = 6, colour = 'black')) -> gg.da.bp.bar
  
  gg.da.plot.bar.2[[i]] <- gg.da.bp.bar + scale_x_continuous(trans = "sqrt", labels = scales::percent_format(accuracy = 1, suffix = ""))
  
  
}

hei <- function(x, y) { (100 * nrow(x)) + (50 * length(unique(x[[y]]))) }

gg.da.plot.hei.2 <- list()

for (i in seq_along(tmp.ranks)) {
  
  tmp.da.table <- da.gg.cont.2 %>% filter(rank == tmp.ranks[i])
  
  gg.da.bp.hei <- hei(tmp.da.table, "comp")
  
  gg.da.plot.hei.2[[i]] <- gg.da.bp.hei
  
}

((gg.da.plot.bar.2[[1]] + gg.da.plot.dot.2[[1]]) / (gg.da.plot.bar.2[[2]] + gg.da.plot.dot.2[[2]])) + 
  plot_layout(heights = c(gg.da.plot.hei.2[[1]], gg.da.plot.hei.2[[2]]))


(
  (gg.da.plot.bar.1[[1]] + gg.da.plot.dot.1[[1]]) / 
    (gg.da.plot.bar.1[[2]] + gg.da.plot.dot.1[[2]]) /
    (gg.da.plot.bar.2[[1]] + gg.da.plot.dot.2[[1]]) / 
    (gg.da.plot.bar.2[[2]] + gg.da.plot.dot.2[[2]])   
) + plot_layout(heights = c(
  gg.da.plot.hei.1[[1]], 
  gg.da.plot.hei.1[[2]],
  gg.da.plot.hei.2[[1]],
  gg.da.plot.hei.2[[2]])
) -> gg.da.grid



ggplotify::as.ggplot(gg.da.grid) +
  ggplotify::as.ggplot( 
    ggplotify::as.ggplot(ggplot() + theme_void() + ggpubr::get_legend(
      ggplot(data = tb.metad, aes(x = 1, y = species, color = species)) +
        geom_point() +   
        theme_bw() + 
        scale_color_manual(values = spec.colors) + 
        guides(color = guide_legend(title = "", order = 1, override.aes = list(shape = 22, fill = spec.colors, color = "black", size = 5))) +
        theme(legend.justification = c(0, 0.5),
              legend.position = "right", 
              legend.title = element_text(size = 10, colour = 'black', face = "bold"),
              legend.text = element_markdown()))) /
      ggplotify::as.ggplot(ggplot() + theme_void() + ggpubr::get_legend(
        ggplot(data = tb.metad, aes(x = 1, y = location, color = location)) +
          geom_point() +   
          theme_bw() + 
          scale_color_manual(values = loca.colors) + 
          guides(color = guide_legend(title = "", order = 1, override.aes = list(shape = 22, fill = loca.colors, color = "black", size = 5))) +
          theme(legend.justification = c(0, 0.5),
                legend.position = "right", 
                legend.title = element_text(size = 10, colour = 'black', face = "bold"),
                legend.text = element_markdown())))
  ) + plot_layout(ncol = 2, widths = c(2,.5)) -> gg.da.grid.final

png(filename = paste0(path, "figures/png/DiffAbund.png"), width = 4000 * 3, height = 4000 * 6, units = "px", res = 1200, type = "cairo")

gg.da.grid.final

dev.off()

# Core Microbiome ---------------------------------------------------------

ps.glom.p.lv <- subset_taxa(tax_glom(subset_samples(ps.table.tss, sample == "Leaves"), taxrank="Phylum"), Phylum != "p: Unclassified")
ps.glom.p.rt <- subset_taxa(tax_glom(subset_samples(ps.table.tss, sample == "Roots"), taxrank="Phylum"), Phylum != "p: Unclassified")
ps.glom.p.rz <- subset_taxa(tax_glom(subset_samples(ps.table.tss, sample == "Rhizosphere"), taxrank="Phylum"), Phylum != "p: Unclassified")
ps.glom.p.bs <- subset_taxa(tax_glom(subset_samples(ps.table.tss, sample == "Bulk Soil"), taxrank="Phylum"), Phylum != "p: Unclassified")

ps.glom.p.lv <- phyloseq_filter_prevalence(phyloseq_filter_sample_wise_abund_trim(ps.glom.p.lv, minabund = 0.01), prev.trh = 0.75)
ps.glom.p.rt <- phyloseq_filter_prevalence(phyloseq_filter_sample_wise_abund_trim(ps.glom.p.rt, minabund = 0.01), prev.trh = 0.75)
ps.glom.p.rz <- phyloseq_filter_prevalence(phyloseq_filter_sample_wise_abund_trim(ps.glom.p.rz, minabund = 0.01), prev.trh = 0.75)
ps.glom.p.bs <- phyloseq_filter_prevalence(phyloseq_filter_sample_wise_abund_trim(ps.glom.p.bs, minabund = 0.01), prev.trh = 0.75)

taxa_names(ps.glom.p.lv) <- tax_table(ps.glom.p.lv) %>% data.frame() %>% mutate(taxa = paste0(Kingdom, "; ", Phylum)) %>% pull(taxa)
taxa_names(ps.glom.p.rt) <- tax_table(ps.glom.p.rt) %>% data.frame() %>% mutate(taxa = paste0(Kingdom, "; ", Phylum)) %>% pull(taxa)
taxa_names(ps.glom.p.rz) <- tax_table(ps.glom.p.rz) %>% data.frame() %>% mutate(taxa = paste0(Kingdom, "; ", Phylum)) %>% pull(taxa)
taxa_names(ps.glom.p.bs) <- tax_table(ps.glom.p.bs) %>% data.frame() %>% mutate(taxa = paste0(Kingdom, "; ", Phylum)) %>% pull(taxa)

tmp.colors <- colorRampPalette(rev(c(paletteer::paletteer_d("trekcolors::andorian"), "white")))(12)

prev <- seq(.1, 1, .1)
det <- round(10^seq(log10(1e-2), log10(.75), length = 12), 3)

gg.core.p.lv <- 
  plot_core(ps.glom.p.lv, plot.type = "heatmap", colours = tmp.colors, prevalences = prev, detections = det) +
  scale_x_discrete(expand = c(0.001, 0.001, 0.001, 0.001), labels = function(x) paste0(as.numeric(x) * 100)) +
  scale_y_discrete(expand = c(0.001, 0.001, 0.001, 0.001)) + 
  theme_bw() +
  xlab("Detection Threshold (%)") +
  ylab("Leaves") +
  scale_fill_gradientn(colours = tmp.colors, breaks = seq(0, 1, .1), labels = function(x) paste0(as.numeric(x) * 100, "%"),
                       guide = guide_legend(direction = "vertical", title.position = "top", reverse = T)) +
  theme(legend.position = "none", 
        legend.text = element_text(size = 8, colour = 'black'),
        legend.title = element_text(size = 10, colour = 'black', face = "bold"), 
        legend.key.height = unit(10, 'pt'), 
        legend.key.width = unit(15, 'pt'), 
        strip.text.y = element_blank(),
        strip.background.y = element_blank(),
        axis.line.x = element_line(colour = 'black', linewidth = 0),
        axis.line.y = element_line(colour = 'black', linewidth = 0),
        axis.title.x = element_text(size = 8, face = 'bold', colour = 'black'),
        axis.title.y = element_text(size = 8, face = 'bold', colour = 'black', angle = 90, vjust = .5, hjust = .5),
        axis.text.x = element_text(size = 6, colour = 'black'),
        axis.text.y.right = element_blank(),
        axis.ticks.y.right = element_blank(),
        axis.text.y = element_text(size = 8, colour = 'black'),
        plot.subtitle = element_text(size = 6, colour = 'black'))

gg.core.p.rt <- 
  plot_core(ps.glom.p.rt, plot.type = "heatmap", colours = tmp.colors, prevalences = prev, detections = det) +
  scale_x_discrete(expand = c(0.001, 0.001, 0.001, 0.001), labels = function(x) paste0(as.numeric(x) * 100)) +
  scale_y_discrete(expand = c(0.001, 0.001, 0.001, 0.001)) + 
  theme_bw() +
  xlab("Detection Threshold (%)") +
  ylab("Roots") +
  scale_fill_gradientn(colours = tmp.colors, breaks = seq(0, 1, .1), labels = function(x) paste0(as.numeric(x) * 100, "%"),
                       guide = guide_legend(direction = "vertical", title.position = "top", reverse = T)) +
  theme(legend.position = "none", 
        legend.text = element_text(size = 8, colour = 'black'),
        legend.title = element_text(size = 10, colour = 'black', face = "bold"), 
        legend.key.height = unit(10, 'pt'), 
        legend.key.width = unit(15, 'pt'), 
        strip.text.y = element_blank(),
        strip.background.y = element_blank(),
        axis.line.x = element_line(colour = 'black', linewidth = 0),
        axis.line.y = element_line(colour = 'black', linewidth = 0),
        axis.title.x = element_text(size = 8, face = 'bold', colour = 'black'),
        axis.title.y = element_text(size = 8, face = 'bold', colour = 'black', angle = 90, vjust = .5, hjust = .5),
        axis.text.x = element_text(size = 6, colour = 'black'),
        axis.text.y.right = element_blank(),
        axis.ticks.y.right = element_blank(),
        axis.text.y = element_text(size = 8, colour = 'black'),
        plot.subtitle = element_text(size = 6, colour = 'black'))

gg.core.p.rz <- 
  plot_core(ps.glom.p.rz, plot.type = "heatmap", colours = tmp.colors, prevalences = prev, detections = det) +
  scale_x_discrete(expand = c(0.001, 0.001, 0.001, 0.001), labels = function(x) paste0(as.numeric(x) * 100)) +
  scale_y_discrete(expand = c(0.001, 0.001, 0.001, 0.001)) + 
  theme_bw() +
  xlab("Detection Threshold (%)") +
  ylab("Rhizosphere") +
  scale_fill_gradientn(colours = tmp.colors, breaks = seq(0, 1, .1), labels = function(x) paste0(as.numeric(x) * 100, "%"),
                       guide = guide_legend(direction = "vertical", title.position = "top", reverse = T)) +
  theme(legend.position = "none", 
        legend.text = element_text(size = 8, colour = 'black'),
        legend.title = element_text(size = 10, colour = 'black', face = "bold"), 
        legend.key.height = unit(10, 'pt'), 
        legend.key.width = unit(15, 'pt'), 
        strip.text.y = element_blank(),
        strip.background.y = element_blank(),
        axis.line.x = element_line(colour = 'black', linewidth = 0),
        axis.line.y = element_line(colour = 'black', linewidth = 0),
        axis.title.x = element_text(size = 8, face = 'bold', colour = 'black'),
        axis.title.y = element_text(size = 8, face = 'bold', colour = 'black', angle = 90, vjust = .5, hjust = .5),
        axis.text.x = element_text(size = 6, colour = 'black'),
        axis.text.y.right = element_blank(),
        axis.ticks.y.right = element_blank(),
        axis.text.y = element_text(size = 8, colour = 'black'),
        plot.subtitle = element_text(size = 6, colour = 'black'))

gg.core.p.bs <- 
  plot_core(ps.glom.p.bs, plot.type = "heatmap", colours = tmp.colors, prevalences = prev, detections = det) +
  scale_x_discrete(expand = c(0.001, 0.001, 0.001, 0.001), labels = function(x) paste0(as.numeric(x) * 100)) +
  scale_y_discrete(expand = c(0.001, 0.001, 0.001, 0.001)) + 
  theme_bw() +
  xlab("Detection Threshold (%)") +
  ylab("Bulk Soil") +
  scale_fill_gradientn(colours = tmp.colors, breaks = seq(0, 1, .1), labels = function(x) paste0(as.numeric(x) * 100, "%"),
                       guide = guide_legend(direction = "vertical", title.position = "top", reverse = T)) +
  theme(legend.position = "none", 
        legend.text = element_text(size = 8, colour = 'black'),
        legend.title = element_text(size = 10, colour = 'black', face = "bold"), 
        legend.key.height = unit(10, 'pt'), 
        legend.key.width = unit(15, 'pt'), 
        strip.text.y = element_blank(),
        strip.background.y = element_blank(),
        axis.line.x = element_line(colour = 'black', linewidth = 0),
        axis.line.y = element_line(colour = 'black', linewidth = 0),
        axis.title.x = element_text(size = 8, face = 'bold', colour = 'black'),
        axis.title.y = element_text(size = 8, face = 'bold', colour = 'black', angle = 90, vjust = .5, hjust = .5),
        axis.text.x = element_text(size = 6, colour = 'black'),
        axis.text.y.right = element_blank(),
        axis.ticks.y.right = element_blank(),
        axis.text.y = element_text(size = 8, colour = 'black'),
        plot.subtitle = element_text(size = 6, colour = 'black'))

ps.glom.f.lv <- subset_taxa(tax_glom(subset_samples(ps.table.tss, sample == "Leaves"), taxrank="Family"), Family != "f: Unclassified")
ps.glom.f.rt <- subset_taxa(tax_glom(subset_samples(ps.table.tss, sample == "Roots"), taxrank="Family"), Family != "f: Unclassified")
ps.glom.f.rz <- subset_taxa(tax_glom(subset_samples(ps.table.tss, sample == "Rhizosphere"), taxrank="Family"), Family != "f: Unclassified")
ps.glom.f.bs <- subset_taxa(tax_glom(subset_samples(ps.table.tss, sample == "Bulk Soil"), taxrank="Family"), Family != "f: Unclassified")

ps.glom.f.lv <- phyloseq_filter_prevalence(phyloseq_filter_sample_wise_abund_trim(ps.glom.f.lv, minabund = 0.005), prev.trh = 0.75)
ps.glom.f.rt <- phyloseq_filter_prevalence(phyloseq_filter_sample_wise_abund_trim(ps.glom.f.rt, minabund = 0.005), prev.trh = 0.75)
ps.glom.f.rz <- phyloseq_filter_prevalence(phyloseq_filter_sample_wise_abund_trim(ps.glom.f.rz, minabund = 0.005), prev.trh = 0.75)
ps.glom.f.bs <- phyloseq_filter_prevalence(phyloseq_filter_sample_wise_abund_trim(ps.glom.f.bs, minabund = 0.005), prev.trh = 0.75)

taxa_names(ps.glom.f.lv) <- tax_table(ps.glom.f.lv) %>% data.frame() %>% mutate(taxa = paste0(Kingdom, "; ", Family)) %>% pull(taxa)
taxa_names(ps.glom.f.rt) <- tax_table(ps.glom.f.rt) %>% data.frame() %>% mutate(taxa = paste0(Kingdom, "; ", Family)) %>% pull(taxa)
taxa_names(ps.glom.f.rz) <- tax_table(ps.glom.f.rz) %>% data.frame() %>% mutate(taxa = paste0(Kingdom, "; ", Family)) %>% pull(taxa)
taxa_names(ps.glom.f.bs) <- tax_table(ps.glom.f.bs) %>% data.frame() %>% mutate(taxa = paste0(Kingdom, "; ", Family)) %>% pull(taxa)

tmp.colors <- colorRampPalette(rev(c(paletteer::paletteer_d("trekcolors::andorian"), "white")))(12)

prev <- seq(.1, 1, .1)
det <- round(10^seq(log10(.5e-2), log10(.33), length = 12), 3)

gg.core.f.lv <- 
  plot_core(ps.glom.f.lv, plot.type = "heatmap", colours = tmp.colors, prevalences = prev, detections = det) +
  scale_x_discrete(expand = c(0.001, 0.001, 0.001, 0.001), labels = function(x) paste0(as.numeric(x) * 100)) +
  scale_y_discrete(expand = c(0.001, 0.001, 0.001, 0.001)) + 
  theme_bw() +
  xlab("Detection Threshold (%)") +
  ylab("Leaves") +
  scale_fill_gradientn(colours = tmp.colors, breaks = seq(0, 1, .1), labels = function(x) paste0(as.numeric(x) * 100, "%"),
                       guide = guide_legend(direction = "vertical", title.position = "top", reverse = T)) +
  theme(legend.position = "none", 
        legend.text = element_text(size = 8, colour = 'black'),
        legend.title = element_text(size = 10, colour = 'black', face = "bold"), 
        legend.key.height = unit(10, 'pt'), 
        legend.key.width = unit(15, 'pt'), 
        strip.text.y = element_blank(),
        strip.background.y = element_blank(),
        axis.line.x = element_line(colour = 'black', linewidth = 0),
        axis.line.y = element_line(colour = 'black', linewidth = 0),
        axis.title.x = element_text(size = 8, face = 'bold', colour = 'black'),
        axis.title.y = element_text(size = 8, face = 'bold', colour = 'black', angle = 90, vjust = .5, hjust = .5),
        axis.text.x = element_text(size = 6, colour = 'black'),
        axis.text.y.right = element_blank(),
        axis.ticks.y.right = element_blank(),
        axis.text.y = element_text(size = 8, colour = 'black'),
        plot.subtitle = element_text(size = 6, colour = 'black'))

gg.core.f.rt <- 
  plot_core(ps.glom.f.rt, plot.type = "heatmap", colours = tmp.colors, prevalences = prev, detections = det) +
  scale_x_discrete(expand = c(0.001, 0.001, 0.001, 0.001), labels = function(x) paste0(as.numeric(x) * 100)) +
  scale_y_discrete(expand = c(0.001, 0.001, 0.001, 0.001)) + 
  theme_bw() +
  xlab("Detection Threshold (%)") +
  ylab("Roots") +
  scale_fill_gradientn(colours = tmp.colors, breaks = seq(0, 1, .1), labels = function(x) paste0(as.numeric(x) * 100, "%"),
                       guide = guide_legend(direction = "vertical", title.position = "top", reverse = T)) +
  theme(legend.position = "none", 
        legend.text = element_text(size = 8, colour = 'black'),
        legend.title = element_text(size = 10, colour = 'black', face = "bold"), 
        legend.key.height = unit(10, 'pt'), 
        legend.key.width = unit(15, 'pt'), 
        strip.text.y = element_blank(),
        strip.background.y = element_blank(),
        axis.line.x = element_line(colour = 'black', linewidth = 0),
        axis.line.y = element_line(colour = 'black', linewidth = 0),
        axis.title.x = element_text(size = 8, face = 'bold', colour = 'black'),
        axis.title.y = element_text(size = 8, face = 'bold', colour = 'black', angle = 90, vjust = .5, hjust = .5),
        axis.text.x = element_text(size = 6, colour = 'black'),
        axis.text.y.right = element_blank(),
        axis.ticks.y.right = element_blank(),
        axis.text.y = element_text(size = 8, colour = 'black'),
        plot.subtitle = element_text(size = 6, colour = 'black'))

gg.core.f.rz <- 
  plot_core(ps.glom.f.rz, plot.type = "heatmap", colours = tmp.colors, prevalences = prev, detections = det) +
  scale_x_discrete(expand = c(0.001, 0.001, 0.001, 0.001), labels = function(x) paste0(as.numeric(x) * 100)) +
  scale_y_discrete(expand = c(0.001, 0.001, 0.001, 0.001)) + 
  theme_bw() +
  xlab("Detection Threshold (%)") +
  ylab("Rhizosphere") +
  scale_fill_gradientn(colours = tmp.colors, breaks = seq(0, 1, .1), labels = function(x) paste0(as.numeric(x) * 100, "%"),
                       guide = guide_legend(direction = "vertical", title.position = "top", reverse = T)) +
  theme(legend.position = "none", 
        legend.text = element_text(size = 8, colour = 'black'),
        legend.title = element_text(size = 10, colour = 'black', face = "bold"), 
        legend.key.height = unit(10, 'pt'), 
        legend.key.width = unit(15, 'pt'), 
        strip.text.y = element_blank(),
        strip.background.y = element_blank(),
        axis.line.x = element_line(colour = 'black', linewidth = 0),
        axis.line.y = element_line(colour = 'black', linewidth = 0),
        axis.title.x = element_text(size = 8, face = 'bold', colour = 'black'),
        axis.title.y = element_text(size = 8, face = 'bold', colour = 'black', angle = 90, vjust = .5, hjust = .5),
        axis.text.x = element_text(size = 6, colour = 'black'),
        axis.text.y.right = element_blank(),
        axis.ticks.y.right = element_blank(),
        axis.text.y = element_text(size = 8, colour = 'black'),
        plot.subtitle = element_text(size = 6, colour = 'black'))

gg.core.f.bs <- 
  plot_core(ps.glom.f.bs, plot.type = "heatmap", colours = tmp.colors, prevalences = prev, detections = det) +
  scale_x_discrete(expand = c(0.001, 0.001, 0.001, 0.001), labels = function(x) paste0(as.numeric(x) * 100)) +
  scale_y_discrete(expand = c(0.001, 0.001, 0.001, 0.001)) + 
  theme_bw() +
  xlab("Detection Threshold (%)") +
  ylab("Bulk Soil") +
  scale_fill_gradientn(colours = tmp.colors, breaks = seq(0, 1, .1), labels = function(x) paste0(as.numeric(x) * 100, "%"),
                       guide = guide_legend(direction = "vertical", title.position = "top", reverse = T)) +
  theme(legend.position = "none", 
        legend.text = element_text(size = 8, colour = 'black'),
        legend.title = element_text(size = 10, colour = 'black', face = "bold"), 
        legend.key.height = unit(10, 'pt'), 
        legend.key.width = unit(15, 'pt'), 
        strip.text.y = element_blank(),
        strip.background.y = element_blank(),
        axis.line.x = element_line(colour = 'black', linewidth = 0),
        axis.line.y = element_line(colour = 'black', linewidth = 0),
        axis.title.x = element_text(size = 8, face = 'bold', colour = 'black'),
        axis.title.y = element_text(size = 8, face = 'bold', colour = 'black', angle = 90, vjust = .5, hjust = .5),
        axis.text.x = element_text(size = 6, colour = 'black'),
        axis.text.y.right = element_blank(),
        axis.ticks.y.right = element_blank(),
        axis.text.y = element_text(size = 8, colour = 'black'),
        plot.subtitle = element_text(size = 6, colour = 'black'))

ggplotify::as.ggplot((gg.core.p.lv / 
                      gg.core.p.rt / 
                      gg.core.p.rz /
                      gg.core.p.bs /
                      gg.core.f.lv / 
                      gg.core.f.rt / 
                      gg.core.f.rz /
                      gg.core.f.bs) + 
                       plot_layout(heights = c(nrow(tax_table(ps.glom.p.lv)),
                                               nrow(tax_table(ps.glom.p.rt)),
                                               nrow(tax_table(ps.glom.p.rz)),
                                               nrow(tax_table(ps.glom.p.bs)),
                                               nrow(tax_table(ps.glom.f.lv)),
                                               nrow(tax_table(ps.glom.f.rt)), 
                                               nrow(tax_table(ps.glom.f.rz)), 
                                               nrow(tax_table(ps.glom.f.bs))))) + 
  
  ggplotify::as.ggplot(ggplot() + 
                         theme_void() + 
                         ggpubr::get_legend(gg.core.f.lv + 
                                              theme(legend.position = "right", 
                                                    legend.justification = c(0.5, 0.5),
                                                    plot.margin = unit(c(0, 0, 0, 0), "mm")))) + 
  plot_layout(widths = c(5,1)) -> gg.core.grid.final

gg.core.grid.final

png(filename = paste0(path, "figures/png/CoreAbund.png"), width = 4000 * 1.75, height = 4000 * 4, units = "px", res = 1200, type = "cairo")

gg.core.grid.final

dev.off()

# Fim! ---------------------------------------------------------------------

save.image(paste0(path, "microbiome-analysis.RData"))
