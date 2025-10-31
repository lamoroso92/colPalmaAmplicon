# Microbiome Analysis - Network -------------------------------------------

# Setup -------------------------------------------------------------------

rm(list = ls())

# install.packages("psych", dependencies = TRUE)
# install.packages("igraph", dependencies = TRUE)
# install.packages("qgraph", dependencies = TRUE)
# install.packages("vegan", dependencies = TRUE)
# install.packages("MCL", dependencies = TRUE)
# install.packages("devtools", dependencies = TRUE); library("devtools")
# devtools::install_github("zdk123/SpiecEasi", dependencies = T)

# flattenCorrMatrix
# cormat : matrix of the correlation coefficients
# pmat : matrix of the correlation p-values

flattenCorrMatrix <- function(cormat, pmat) {
  ut <- upper.tri(cormat)
  data.frame(
    from = rownames(cormat)[row(cormat)[ut]],
    to = rownames(cormat)[col(cormat)[ut]],
    r  = cormat[ut],
    p = pmat[ut]
  )
}

# Load libraries
library("psych")
library("tidyverse")
library("reshape2")
library("igraph")
library("qgraph")
library("vegan")
library("MCL")
library("SpiecEasi")
library("phyloseq")
library("metagMisc")
library("xlsx")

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

# ps.table.bac.tss <- phyloseq_standardize_otu_abundance(physeq = ps.table.bac, method = 'total')
# ps.table.fun.tss <- phyloseq_standardize_otu_abundance(physeq = ps.table.fun, method = 'total')

# Network -----------------------------------------------------------------

tb.net.f.abs <- tax_glom(ps.table.tss, taxrank="Family")

tb.net.f.abs <- merge(tax_table(tb.net.f.abs), otu_table(tb.net.f.abs), by = "row.names", all = T) %>% 
  mutate(RowFamily = Family) %>% 
  select(RowFamily, everything()) %>% 
  select(-c(Row.names, Species))

tb.net.f.tss <- merge_samples(ps.table.tss, "species_location", fun=sum)
tb.net.f.tss <- tax_glom(tb.net.f.tss, taxrank="Family")
tb.net.f.tss <- phyloseq_standardize_otu_abundance(physeq = tb.net.f.tss, method = 'total')

tb.net.f.tss <- merge(tax_table(tb.net.f.tss), t(otu_table(tb.net.f.tss)), by = "row.names", all = T) %>% 
  mutate(RowFamily = Family) %>% 
  select(RowFamily, everything()) %>% 
  select(-c(Row.names, Genus, Species))

names(tb.net.f.tss) <- paste0(names(tb.net.f.tss), ".rel")

tb.net.f <- cbind(tb.net.f.abs, tb.net.f.tss) %>% 
  select(RowFamily:Family, 
         tb.metad %>% filter(species_location == "E. guineensis : Santa Marta") %>% pull(ID), contains("E. guineensis : Santa Marta"),
         tb.metad %>% filter(species_location == "E. guineensis : El Diamante") %>% pull(ID), contains("E. guineensis : El Diamante"),
         tb.metad %>% filter(species_location == "OxG Hybrid : Santa Marta") %>% pull(ID), contains("OxG Hybrid : Santa Marta"),
         tb.metad %>% filter(species_location == "OxG Hybrid : El Diamante") %>% pull(ID), contains("OxG Hybrid : El Diamante")) %>% 
  filter(!RowFamily %in% c("f: Unclassified", "f: Incertae Sedis")) %>% 
  filter(if_any(matches(".rel"), ~ . > 0.005)) %>% 
  column_to_rownames(., "RowFamily") %>% 
  mutate(Phylum = paste0(Kingdom, "; ", Phylum))

# Subset by treat
tb.count.1 <- tb.net.f %>% select(tb.metad %>% filter(species_location == "E. guineensis : Santa Marta") %>% pull(ID)) %>% t()
tb.count.2 <- tb.net.f %>% select(tb.metad %>% filter(species_location == "E. guineensis : El Diamante") %>% pull(ID)) %>% t()
tb.count.3 <- tb.net.f %>% select(tb.metad %>% filter(species_location == "OxG Hybrid : Santa Marta") %>% pull(ID)) %>% t()
tb.count.4 <- tb.net.f %>% select(tb.metad %>% filter(species_location == "OxG Hybrid : El Diamante") %>% pull(ID)) %>% t()

# Correlation tables
otu.corr.1 <- corr.test(tb.count.1, method = "pearson", use = "pairwise", adjust = "none", alpha = 0.05)
otu.corr.2 <- corr.test(tb.count.2, method = "pearson", use = "pairwise", adjust = "none", alpha = 0.05)
otu.corr.3 <- corr.test(tb.count.3, method = "pearson", use = "pairwise", adjust = "none", alpha = 0.05)
otu.corr.4 <- corr.test(tb.count.4, method = "pearson", use = "pairwise", adjust = "none", alpha = 0.05)

# Nets ----------------------------------------------------------------------------------------

# Net 1
otu.corr.edges.1 <- 
  flattenCorrMatrix(otu.corr.1$r, otu.corr.1$p) %>% 
  filter(abs(r) >= 0.75 & p <= 0.05) %>%
  dplyr::rename(pearson = r, p.value = p) %>% 
  mutate(type = if_else(pearson > 0, "positive", "negative"))

otu.corr.nodes.1 <- 
  merge(x = sort(unique(c(otu.corr.edges.1$from, otu.corr.edges.1$to))), y = tb.net.f, by.x=1, by.y=0, all.x=T) %>% 
  select(Phylum, Family, tb.metad %>% filter(species_location == "E. guineensis : Santa Marta") %>% pull(ID), contains("E. guineensis : Santa Marta"))

# Net 2
otu.corr.edges.2 <- 
  flattenCorrMatrix(otu.corr.2$r, otu.corr.2$p) %>% 
  filter(abs(r) >= 0.75 & p <= 0.05) %>%
  dplyr::rename(pearson = r, p.value = p) %>% 
  mutate(type = if_else(pearson > 0, "positive", "negative"))

otu.corr.nodes.2 <- 
  merge(x = sort(unique(c(otu.corr.edges.2$from, otu.corr.edges.2$to))), y = tb.net.f, by.x=1, by.y=0, all.x=T) %>% 
  select(Phylum, Family, tb.metad %>% filter(species_location == "E. guineensis : El Diamante") %>% pull(ID), contains("E. guineensis : El Diamante"))

# Net 3
otu.corr.edges.3 <- 
  flattenCorrMatrix(otu.corr.3$r, otu.corr.3$p) %>% 
  filter(abs(r) >= 0.75 & p <= 0.05) %>%
  dplyr::rename(pearson = r, p.value = p) %>% 
  mutate(type = if_else(pearson > 0, "positive", "negative"))

otu.corr.nodes.3 <- 
  merge(x = sort(unique(c(otu.corr.edges.3$from, otu.corr.edges.3$to))), y = tb.net.f, by.x=1, by.y=0, all.x=T) %>% 
  select(Phylum, Family, tb.metad %>% filter(species_location == "OxG Hybrid : Santa Marta") %>% pull(ID), contains("OxG Hybrid : Santa Marta"))

# Net 4
otu.corr.edges.4 <- 
  flattenCorrMatrix(otu.corr.4$r, otu.corr.4$p) %>% 
  filter(abs(r) >= 0.75 & p <= 0.05) %>%
  dplyr::rename(pearson = r, p.value = p) %>% 
  mutate(type = if_else(pearson > 0, "positive", "negative"))

otu.corr.nodes.4 <- 
  merge(x = sort(unique(c(otu.corr.edges.4$from, otu.corr.edges.4$to))), y = tb.net.f, by.x=1, by.y=0, all.x=T) %>% 
  select(Phylum, Family, tb.metad %>% filter(species_location == "OxG Hybrid : El Diamante") %>% pull(ID), contains("OxG Hybrid : El Diamante"))

# Getting IDs

all.ids <- 
  reduce(list(otu.corr.nodes.1, otu.corr.nodes.2, otu.corr.nodes.3, otu.corr.nodes.4), full_join, by = c("Phylum", "Family")) %>% 
  mutate(Sum = rowSums(select(., matches(".rel")), na.rm = TRUE)) %>%
  arrange(desc(Sum)) %>% 
  mutate(IDF = seq_len(nrow(.))) %>%
  mutate(IDP = as.numeric(factor(x = Phylum, levels = unique(Phylum)))) %>% 
  mutate(ID = Family) %>% 
  select(ID, IDP, Phylum, IDF, Family)

otu.corr.nodes.1 <- merge(all.ids, otu.corr.nodes.1, sort = F) %>% select(ID, IDP, Phylum, IDF, Family, everything())
otu.corr.nodes.2 <- merge(all.ids, otu.corr.nodes.2, sort = F) %>% select(ID, IDP, Phylum, IDF, Family, everything())
otu.corr.nodes.3 <- merge(all.ids, otu.corr.nodes.3, sort = F) %>% select(ID, IDP, Phylum, IDF, Family, everything())
otu.corr.nodes.4 <- merge(all.ids, otu.corr.nodes.4, sort = F) %>% select(ID, IDP, Phylum, IDF, Family, everything())

# Net 1
net.1 <- graph_from_data_frame(d=otu.corr.edges.1, vertices=otu.corr.nodes.1, directed = F)

V(net.1)$name <- seq(1, length(V(net.1)$name)) # Customized layout to avoid nodes overlapping. Convert node label from names to numerical IDs
e.1 <- get.edgelist(net.1) ; class(e.1) <- "numeric"
l.1 <- qgraph.layout.fruchtermanreingold(e.1, vcount=vcount(net.1), area=8*(vcount(net.1)^2.2), repulse.rad=(vcount(net.1)^3))
marks.1 <- lapply(1:length(articulation.points(net.1)), function(x) which(V(net.1)$name == articulation.points(net.1)[[x]]))

# Net 2
net.2 <- graph_from_data_frame(d=otu.corr.edges.2, vertices=otu.corr.nodes.2, directed = F)

V(net.2)$name <- seq(1, length(V(net.2)$name))
e.2 <- get.edgelist(net.2) ; class(e.2) <- "numeric"
l.2 <- qgraph.layout.fruchtermanreingold(e.2, vcount=vcount(net.2), area=8*(vcount(net.2)^2.2), repulse.rad=(vcount(net.2)^3))
marks.2 <- lapply(1:length(articulation.points(net.2)), function(x) which(V(net.2)$name == articulation.points(net.2)[[x]]))

# Net 3
net.3 <- graph_from_data_frame(d=otu.corr.edges.3, vertices=otu.corr.nodes.3, directed = F)

V(net.3)$name <- seq(1, length(V(net.3)$name))
e.3 <- get.edgelist(net.3) ; class(e.3) <- "numeric"
l.3 <- qgraph.layout.fruchtermanreingold(e.3, vcount=vcount(net.3), area=8*(vcount(net.3)^2.2), repulse.rad=(vcount(net.3)^3))
marks.3 <- lapply(1:length(articulation.points(net.3)), function(x) which(V(net.3)$name == articulation.points(net.3)[[x]]))

# Net 4
net.4 <- graph_from_data_frame(d=otu.corr.edges.4, vertices=otu.corr.nodes.4, directed = F)

V(net.4)$name <- seq(1, length(V(net.4)$name))
e.4 <- get.edgelist(net.4) ; class(e.4) <- "numeric"
l.4 <- qgraph.layout.fruchtermanreingold(e.4, vcount=vcount(net.4), area=8*(vcount(net.4)^2.2), repulse.rad=(vcount(net.4)^3))
marks.4 <- lapply(1:length(articulation.points(net.4)), function(x) which(V(net.4)$name == articulation.points(net.4)[[x]]))

# Main plot function

# SVG graphics device
svg(paste0(path, "figures/svg/Network1.svg"),
    width=30,
    height=30,
    pointsize=50)

par(mfrow = c(2, 2), 
    mai = c(1, 0, 1, 0))

colrs <- adjustcolor(colorRampPalette(c("#819A7AFF", "#4D6D93FF", "#E75B64FF", "#D8AF39FF", "#E8C4A2FF", "#AE93BEFF","#B4DAE5FF", "#F0D77BFF", "#44A57CFF"))(max(unique(all.ids$IDP))))

# Net 1
plot(net.1, 
     vertex.size = 10 + 8 * percent_rank(abs(scale(V(net.1)$`E. guineensis : Santa Marta.rel`))),
     vertex.label = V(net.1)$IDF,
     vertex.label.cex = .7 + .5 * percent_rank(abs(scale(V(net.1)$`E. guineensis : Santa Marta.rel`))),
     vertex.label.color = "black",
     vertex.frame.color = colrs[V(net.1)$IDP],
     vertex.color = colrs[V(net.1)$IDP],
     edge.color = c("#EDCACD", "#CAE5ED")[(E(net.1)$type=="positive")+1],
     edge.width = 5,
     edge.arrow.mode = "-", 
     edge.arrow.size=0,
     edge.curved=0.2,
     layout = l.1, 
     rescale = T,
     mark.groups = marks.1,
     mark.border=NA,
     mark.col = "#333533",
     mark.expand = 20,
     mark.shape = 1,
     main = "E. guineensis (Santa Marta)")

# Net 2
plot(net.2, 
     vertex.size = 10 + 8 * percent_rank(abs(scale(V(net.2)$`E. guineensis : El Diamante.rel`))),
     vertex.label = V(net.2)$IDF,
     vertex.label.cex = .7 + .5 * percent_rank(abs(scale(V(net.2)$`E. guineensis : El Diamante.rel`))),
     vertex.label.color = "black",
     vertex.frame.color = colrs[V(net.2)$IDP],
     vertex.color = colrs[V(net.2)$IDP],
     edge.color = c("#EDCACD", "#CAE5ED")[(E(net.2)$type=="positive")+1],
     edge.width = 5,
     edge.arrow.mode = "-", 
     edge.arrow.size=0,
     edge.curved=0.2,
     layout = l.2, 
     rescale = T,
     mark.groups = marks.2,
     mark.border=NA,
     mark.col = "#333533",
     mark.expand = 20,
     mark.shape = 1,
     main = "E. guineensis (El Diamante)")

# Net 3
plot(net.3, 
     vertex.size = 10 + 8 * percent_rank(abs(scale(V(net.3)$`OxG Hybrid : Santa Marta.rel`))),
     vertex.label = V(net.3)$IDF,
     vertex.label.cex = .7 + .5 * percent_rank(abs(scale(V(net.3)$`OxG Hybrid : Santa Marta.rel`))),
     vertex.label.color = "black",
     vertex.frame.color = colrs[V(net.3)$IDP],
     vertex.color = colrs[V(net.3)$IDP],
     edge.color = c("#EDCACD", "#CAE5ED")[(E(net.3)$type=="positive")+1],
     edge.width = 5,
     edge.arrow.mode = "-", 
     edge.arrow.size=0,
     edge.curved=0.2,
     layout = l.3, 
     rescale = T,
     mark.groups = marks.3,
     mark.border=NA,
     mark.col = "#333533",
     mark.expand = 20,
     mark.shape = 1,
     main = "OxG Hybrid (Santa Marta)")

# Net 4
plot(net.4, 
     vertex.size = 10 + 8 * percent_rank(abs(scale(V(net.4)$`OxG Hybrid : El Diamante.rel`))),
     vertex.label = V(net.4)$IDF,
     vertex.label.cex = .7 + .5 * percent_rank(abs(scale(V(net.4)$`OxG Hybrid : El Diamante.rel`))),
     vertex.label.color = "black",
     vertex.frame.color = colrs[V(net.4)$IDP],
     vertex.color = colrs[V(net.4)$IDP],
     edge.color = c("#EDCACD", "#CAE5ED")[(E(net.4)$type=="positive")+1],
     edge.width = 5,
     edge.arrow.mode = "-", 
     edge.arrow.size=0,
     edge.curved=0.2,
     layout = l.4, 
     rescale = T,
     mark.groups = marks.4,
     mark.border=NA,
     mark.col = "#333533",
     mark.expand = 20,
     mark.shape = 1,
     main = "OxG Hybrid (El Diamante)")

# Close the graphics device
dev.off() 

# Legendas ------------------------------------------------------------------------------------

# Phylum

# SVG graphics device
svg(paste0(path, "figures/svg/Network2.svg"),
    width=20,
    height=20,
    pointsize=120)

par(mfrow = c(1, 1), mar = c(0, 0, 0, 0))

plot(NULL ,xaxt='n',yaxt='n',bty='n',ylab='',xlab='', xlim=0:1, ylim=0:1)

legend("center", 
       inset = c(0,0), 
       title = "Phylum",
       legend = unique(all.ids$Phylum), 
       fill = colrs[unique(all.ids$IDP)],
       horiz = F, 
       cex = .2,
       pt.cex = 5,
       ncol = 1,
       bty = "n")

# Close the graphics device
dev.off() 

# Family

# SVG graphics device
svg(paste0(path, "figures/svg/Network3.svg"),
    width=50,
    height=30,
    pointsize=100)

par(mfrow = c(1, 1), mar = c(0, 0, 0, 0))

plot(NULL ,xaxt='n',yaxt='n',bty='n',ylab='',xlab='', xlim=0:1, ylim=0:1, asp=1)
legend("center", 
       inset = c(0,0), 
       title = "Family",
       legend = all.ids %>% mutate(legend=paste0("(", IDF, ") ", Family)) %>% pull(legend),
       horiz=F, 
       cex=.2,
       pt.cex = 5,
       ncol = 3,
       bty = "n",
       xpd = T)

# Close the graphics device
dev.off() 

# Network parameters --------------------------------------------------------------------------

nets <- c("net.1", "net.2", "net.3", "net.4")

net.attr.table <- data.frame("Attributes" = c("n. of nodes", 
                                              "n. of edges", 
                                              "positive edges",
                                              "negative edges",
                                              "n. of clusters",
                                              "size of clusters",
                                              "edge density",
                                              "avg. degree",
                                              "max. degree",
                                              "avg. closeness",
                                              "avg. betweenness",
                                              "max. betweenness",
                                              "max. hubbiness score",
                                              "modularity coef.",
                                              "articulation points",
                                              "clustering coefficient"))



for (i in seq_along(nets)) {
  
  n <- nets[i]
  
  net <- get(n)
  
  # Getting IDG back to name
  V(net)$name <- paste0(V(net)$IDF, ") ", V(net)$Family)
  
  # n. of vertices
  attr01 <- vcount(net)
  
  # n. of edges
  attr02 <- ecount(net)
  
  # n. of positive edges
  attr03 <- unname(table(E(net)$type)["positive"])
  
  # n. of negative edges
  attr04 <- unname(table(E(net)$type)["negative"])
  
  # n. of clusters
  # clusters(net)$membership                                  # Membership of vertices
  attr05 <- clusters(net)$no                                   # Number of clusters
  attr06 <- paste(clusters(net)$csize, collapse = ", ")        # Sizes of clusters
  
  # Hub detection
  attr07 <- round(edge_density(net, loops=F), 3) # The proportion of present edges from all possible edges in the network
  
  attr08 <- round(mean(degree(net, mode="all")), 3) # Average degrees of nodes
  
  attr09 <- paste0(max(degree(net, mode="all")), ": [", 
                   paste(names(degree(net, mode="all")[ which(degree(net, mode="all") == max(degree(net, mode="all"))) ]), collapse = ", "), 
                   "]") # Node/s with the most degrees
  
  attr10 <- round(mean(closeness(net, mode = "all", weights = NA)), 3) # Average closeness of nodes
  
  attr11 <- round(mean(betweenness(net, directed=T, weights=NA)), 3) # Average betweenness of nodes
  
  attr12 <- paste0(round(max(betweenness(net, directed=T, weights=NA)), 3), ": [", 
                   paste(names(betweenness(net, directed=T, weights=NA)[ which(betweenness(net, directed=T, weights=NA) == max(betweenness(net, directed=T, weights=NA))) ]), collapse = ", "), 
                   "]") # Node/s with the most degrees
  
  # Sort the species based on hubbiness score
  attr13 <- paste(names(hub_score(net)$vector[ which(hub_score(net)$vector == max(hub_score(net)$vector)) ]), collapse = ", ")
  
  # Modularity
  attr14 <- round(modularity(net, membership(clusters(net))), 3)
  
  # Articulation.points
  attr15 <- paste0(length(articulation.points(net)), ": [",
                   paste(names(articulation.points(net)), collapse = ", "), "]")
  
  # Clustering Coeficient
  attr16 <- round(transitivity(net, type="global"), 3)
  
  attr.col <- t(rbind(lapply(ls(pattern = "^attr[0-9]"), get)))
  
  net.attr.table <- cbind(net.attr.table, attr.col)
  names(net.attr.table)[i+1] <- n 
  
  
}

write.xlsx(net.attr.table, file=paste0(path, "tables/NetAttributes.xlsx"), row.names=FALSE)

# Fim! --------------------------------------------------------------------

save.image(paste0(path, "network-analysis.RData"))
