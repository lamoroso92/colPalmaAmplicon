
rm(list = ls())

library("tidyverse")

getwd()
setwd("~/work_lamoroso/proj_cenipalma/V4/")

# PICRUSt2 Prep -----------------------------------------------------------

tb.master <- 
  read.delim(file = "raw/16S_master.tsv", header = T, check.names = F)

tb.meta <- 
  read.delim(file = "info/metadata.tsv", header = T, check.names = F) %>% 
  select(ID = sample_id2, species = palm_tree_sp, sample, location) %>% 
  mutate(species = str_replace(species, "Elaeis oleifera x Elaeis guineensis", "OxG Hybrid"),
         species = str_replace(species, "Elaeis guineensis", "E. guineensis"))

write.table(tb.meta, "info/metadata2.tsv", quote = F,row.names = F,col.names = T,sep = "\t")

tb.master <- tb.master %>% 
  select(seq, tb.meta$ID) %>% 
  mutate(ID = sprintf("%s%05d", "16S", 1:n())) %>% 
  select(ID, everything())

featureTable <- 
  tb.master %>% 
  select(ID, tb.meta$ID) %>% 
  dplyr::rename("#OTU ID" = "ID")

seqTable <- 
  tb.master %>% 
  select(ID, seq) %>% 
  mutate(ID = str_replace(ID, "^", ">")) %>% 
  t() %>% 
  as.vector()

write.table(featureTable, "raw/feature-table.tsv", quote = F,row.names = F,col.names = T,sep = "\t")
write.table(seqTable, "raw/dna-sequences.fasta", quote = F,row.names = F,col.names = F,sep = "\t")

rm(list = ls())

# New MA tables -----------------------------------------------------------

# Função: Parseamento das taxonomias
fix_tax <- function(tax) {
  
  tmp <- as.data.frame(check.names = F, tax) %>% dplyr::mutate(across(Kingdom:Species, ~ str_replace_na(., "Unclassified")))
  
  tmp[2] <- str_remove_all(tmp[[2]],"k__")
  tmp[3] <- str_remove_all(tmp[[3]],"p__")
  tmp[4] <- str_remove_all(tmp[[4]],"c__")
  tmp[5] <- str_remove_all(tmp[[5]],"o__")
  tmp[6] <- str_remove_all(tmp[[6]],"f__")
  tmp[7] <- str_remove_all(tmp[[7]],"g__")
  tmp[8] <- str_remove_all(tmp[[8]],"s__")
  
  tmp[2] <- paste0("k: ",tmp[[2]])
  tmp[3] <- paste0("p: ",tmp[[3]])
  tmp[4] <- paste0("c: ",tmp[[4]])
  tmp[5] <- paste0("o: ",tmp[[5]])
  tmp[6] <- paste0("f: ",tmp[[6]])
  tmp[7] <- paste0("g: ",tmp[[7]])
  tmp[8] <- paste0("s: ",tmp[[8]]) 
  
  names(tmp) <- c("ID", "Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species")
  
  tmp[grep(" Unclassified$", tmp$Species), 8] <- "s: Unclassified"
  
  tmp$Species <- sub("s: \\(.*", NA, tmp[,8])
  tmp$Species <- gsub("\\(.*", "", tmp[,8])
  
  return(tmp)
  
}

tb.master.16S <- 
  read.delim(file = "raw/16S_master.tsv", header = T, check.names = F)

tb.master.ITS <- 
  read.delim(file = "raw/ITS_master.tsv", header = T, check.names = F)

tb.meta <- 
  read.delim(file = "info/metadata2.tsv", header = T, check.names = F) %>% 
  rename(`#NAME` = ID)

tb.master.16S <- tb.master.16S %>% 
  select(seq, Kingdom:Species, tb.meta$`#NAME`) %>% 
  mutate(ID = sprintf("%s%05d", "16S", 1:n())) %>% 
  select(ID, everything())

tb.master.ITS <- tb.master.ITS %>% 
  select(seq, Kingdom:Species, tb.meta$`#NAME`) %>% 
  mutate(ID = sprintf("%s%05d", "ITS", 1:n())) %>% 
  select(ID, everything())

tb.master <- rbind(tb.master.16S, tb.master.ITS) %>% 
  mutate(across(.cols = c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species"), 
                .fns = 
                  ~str_replace_all(., c("_" = " ", 
                                        "Incertae sedis" = "inc. sed.", 
                                        "Incertae Sedis" = "inc. sed.", 
                                        ".*[Uu]nknown.*" = NA_character_,
                                        "^$" = NA_character_))))

# Salvando tabelas para o MicrobiomeAnalyst:

tb.meta <- 
  tb.meta %>%
  mutate(GROUP = str_remove_all(`#NAME`, "[:digit:]")) %>% 
  select(`#NAME`, GROUP, everything())

tb.cont <- tb.master %>%
  select(ID, tb.meta$`#NAME`) %>%
  dplyr::rename("#NAME" = "ID")

tb.cont.bac <- tb.master %>%
  filter(str_detect(ID, "^16S")) %>% 
  select(ID, tb.meta$`#NAME`) %>%
  dplyr::rename("#NAME" = "ID")

tb.cont.fun <- tb.master %>%
  filter(str_detect(ID, "^ITS")) %>% 
  select(ID, tb.meta$`#NAME`) %>%
  dplyr::rename("#NAME" = "ID")

tb.taxa <- tb.master %>%
  select(ID, Kingdom:Species) %>%
  fix_tax() %>%
  dplyr::rename("#TAXONOMY" = "ID")

tb.taxa.bac <- tb.master %>%
  filter(str_detect(ID, "^16S")) %>% 
  select(ID, Kingdom:Species) %>%
  fix_tax() %>%
  dplyr::rename("#TAXONOMY" = "ID")

tb.taxa.fun <- tb.master %>%
  filter(str_detect(ID, "^ITS")) %>% 
  select(ID, Kingdom:Species) %>%
  fix_tax() %>%
  dplyr::rename("#TAXONOMY" = "ID")

write.table(tb.meta, file = "results/tables/TB02_metadata.txt", quote = F, sep = "\t", col.names = T, row.names = F)
write.table(tb.cont, file = "results/tables/TB01_counts.txt", quote = F, sep = "\t", col.names = T, row.names = F)
write.table(tb.taxa, file = "results/tables/TB03_taxonomy.txt", quote = F, sep = "\t", col.names = T, row.names = F)

write.table(tb.cont.bac, file = "results/tables/TB01_counts-bac.txt", quote = F, sep = "\t", col.names = T, row.names = F)
write.table(tb.cont.fun, file = "results/tables/TB01_counts-fun.txt", quote = F, sep = "\t", col.names = T, row.names = F)

write.table(tb.taxa.bac, file = "results/tables/TB03_taxonomy-bac.txt", quote = F, sep = "\t", col.names = T, row.names = F)
write.table(tb.taxa.fun, file = "results/tables/TB03_taxonomy-fun.txt", quote = F, sep = "\t", col.names = T, row.names = F)

# Read Counts Table -------------------------------------------------------

rm(list = ls())

library("tidyverse")

getwd()
setwd("/data/work_lamoroso/proj_cenipalma/V4/")
getwd()

path <- paste0(getwd(), "/results/")
path

list.files(path)

tb.metad <- read.delim(file = paste0(path, "tables/TB02_metadata.txt"), header = T, sep = "\t", stringsAsFactors = F, check.names = F) %>% 
  dplyr::rename("ID" = "#NAME") %>% 
  mutate(species_sample = paste(species, sample, sep = " : "),
         species_location = paste(species, location, sep = " : "),
         sample_location = paste(sample, location, sep = " : "),
         species_sample_location = paste(species, sample, location, sep = " : ")) %>% 
  mutate(across(.cols = everything(), .fns = ~factor(., unique(.))))

tb.rcount.bac <- read.delim(file = paste0(path, "tables/ReadCounts_16S.tsv"), header = T, sep = "\t", stringsAsFactors = F, check.names = F) %>% 
  dplyr::rename("ID" = "sample_id") %>% 
  mutate(ID = str_remove(ID, ".*_"))

tb.rcount.fun <- read.delim(file = paste0(path, "tables/ReadCounts_ITS.tsv"), header = T, sep = "\t", stringsAsFactors = F, check.names = F) %>% 
  dplyr::rename("ID" = "sample_id") %>% 
  mutate(ID = str_remove(ID, ".*_"))

tb.rcount.bac2 <- base::merge(tb.metad, tb.rcount.bac, sort = F)
tb.rcount.fun2 <- base::merge(tb.metad, tb.rcount.fun, sort = F)

tb.rcount.bac3 <- tb.rcount.bac2 %>% 
group_by(GROUP, species_sample_location) %>%
  summarise(across(where(is.numeric), sum, na.rm = TRUE)) %>% 
  ungroup() %>% data.frame(check.names = F)

tb.rcount.fun3 <- tb.rcount.fun2 %>% 
  group_by(GROUP, species_sample_location) %>%
  summarise(across(where(is.numeric), sum, na.rm = TRUE)) %>% 
  ungroup() %>% data.frame(check.names = F)

ls.ann <- 
  list(
    "Reads 16S (sample)" = tb.rcount.bac2,
    "Reads 16S (group)" = tb.rcount.bac3,
    "Reads ITS (sample)" = tb.rcount.fun2,
    "Reads ITS (group)" = tb.rcount.fun3
  )

openxlsx::write.xlsx(x = ls.ann, file = paste0(path, "tables/ReadCounts.xlsx"), rowNames = T)
