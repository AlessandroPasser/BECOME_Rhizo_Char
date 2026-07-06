#############################################################
#
# Effect of biochar obtained from tomato cannery industry residues on plant growth and prevention of Rhizoctonia solani symptoms
# 
# Alessandro Passera
# alessandro.passera@unimi.it
# 
# Revision July 2026
# 
# script to reproduce calculations and figures presented in the main manuscript
# 
# Disclaimer: this is a temporary file, the script might be subjected to changes derived from the revision process
#
#############################################################


#############################################################
# Clean-up the memory and start a new session
#############################################################

rm(list=ls())
dev.off()

#############################################################
# Libraries required
#############################################################

#1st time installation
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
BiocManager::install("phyloseq")


#required packages 
library("ggplot2")
library("vegan")
library("phyloseq")
library ("ape")


#retrieve R and package versions and compare to the uploaded file in gitHub for the reproducibility of the code
sessionInfo()

#set the working directory (according to file location in your computer)
setwd("")

#############################################################
#import the count matrix and the design file
#############################################################


#OTU table generated using QIIME 1.9.0. 
dat_info <- read.delim("16S_OTU_table_Species.txt", skip=1, sep = "\t", header=T, row.names=1, blank.lines.skip = FALSE)

#inspect the file 
dim(dat_info)
colnames(dat_info)

#design file
#This file is designated Worksheet_ws1 in Supplementary Information
#select only one option

design <- read.delim("Mapping_File_Rhizoctonia.txt", sep = "\t", header=TRUE, row.names=1)
design

#create a file with count data for selected samples only
dat_count <-dat_info[, rownames(design)] 

#inspect the file 
dim(dat_count)
colnames(dat_count)

#extract the total number of reads clustered at OTU 97% identiy (the number underneath the Hv identifier represents the total number of reads clustered for that sample) 
OTU_97_reads <- sort(colSums(dat_count))
OTU_97_reads

#############################################################
#Genererate the phyloseq object
#############################################################

#The OTU Table counts
BECOME_CHAR_OTU <- otu_table(dat_count, taxa_are_rows=TRUE)

#The taxonomy information
#it is a tab-delimited file with 8 columns, the column headers are: OTU id; "Kingdom", "Phylum",  "Class",   "Order",   "Family",  "Genus",   "Species",
BECOME_taxa_ordered <- read.delim ("16S_Tax_Info.txt", sep = "\t", row.names=1, header=T, blank.lines.skip = FALSE)
BECOME_taxa <- tax_table(as.matrix(BECOME_taxa_ordered))
dim(BECOME_taxa)

#The mapping file 
BECOME_map <- sample_data(design)

#merge the files and create the phyloseq object
BECOME_phyloseq <- merge_phyloseq(BECOME_CHAR_OTU, BECOME_taxa, BECOME_map)
BECOME_phyloseq
sort(sample_sums(BECOME_phyloseq))

#remove sample with less than 10000 reads
BECOME_phyloseq_prun <- prune_samples(sample_sums(BECOME_phyloseq) > 10000, BECOME_phyloseq)
BECOME_phyloseq_prun
sort(sample_sums(BECOME_phyloseq_prun))

#remove OTUs not present in current dataset
BECOME_phyloseq_2 <- prune_taxa(taxa_sums(BECOME_phyloseq_prun) > 0, BECOME_phyloseq_prun)
sum(colSums(otu_table(BECOME_phyloseq_2)))
sum(colSums(otu_table(BECOME_phyloseq_prun)))

#Transform the count in relative abundance cpm
BECOME_phyloseq_prop <- transform_sample_counts(BECOME_phyloseq_2,  function(x) 1e+03 * x/sum(x))

##################################
#Beta diversity
#################################

#PCoA bray distance
BECOME_prop_bray <- ordinate(BECOME_phyloseq_prop, "PCoA", "bray")
p=plot_ordination(BECOME_phyloseq_prop, BECOME_prop_bray , shape ="Pathogen", color ="BxT")
p = p + geom_point(size = 6, alpha = 0.75)
p = p + scale_colour_manual(values = c("#0055FF", "#1D91C0","#000000", "#00FF00", "#458845", "#FF0011","#FA00AA", "#446677", "#003C30", "#F16913", "#8C6BB1", "#C7E9B4", "#762A83", "#FC9272", "#AE017E", "#DF65B0", "#EF3B2C", "#74C476"))
p + ggtitle("PCoA 16S data, Bray distance")

#BC distance adonis
BC <- phyloseq::distance(BECOME_phyloseq_prop, "bray")
adonis(BC ~ Treatment*Pathogen*Tomatine, data= design[colnames(otu_table(BECOME_phyloseq_prop)), ], permutations = 5000)

#############################
#Histograms
#############################

#Phylum level
BECOME_Phylum <- tax_glom(BECOME_phyloseq_2, taxrank = "Phylum")
BECOME_Phylum_2 <- merge_samples(BECOME_Phylum, "BxCxTxP")
design_glom_BC <- read.delim("Mapping_GLOM_BECOME_Rhizo.txt", sep = "\t", header=TRUE, row.names=1)
BECOME_Phylum_3 <- merge_phyloseq(otu_table(BECOME_Phylum_2), sample_data(design_glom_BC), tax_table(BECOME_Phylum_2))
BECOME_Phylum_4 <- transform_sample_counts(BECOME_Phylum_3,  function(x) 1e+02 * x/sum(x))
Top_N_Phylum <- names(sort(taxa_sums(BECOME_Phylum_4), TRUE)[1:15])
BECOME_Phylum_Top <- prune_taxa(Top_N_Phylum, BECOME_Phylum_4)
BECOME_Phylum_5 <- filter_taxa(BECOME_Phylum_Top, function(x) mean(x) >0.1, TRUE)
Phylum_color <- c("darkgreen", "gold1", "darkviolet", "red3", "turquoise3", "chocolate2", "burlywood4", "salmon", "green", "dodgerblue3", "goldenrod2", "chartreuse3", "#67001F", "#003C30", "#F16913", "#8C6BB1")
p <- plot_bar(BECOME_Phylum_5, fill = "Phylum", x = "BxT", facet_grid = "Pathogen")
p = p + scale_fill_manual(values = Phylum_color)
p

#Family level
BECOME_Family <- tax_glom(BECOME_phyloseq_2, taxrank = "Family")
BECOME_Family_2 <- merge_samples(BECOME_Family, "BxCxTxP")
design_glom_BC <- read.delim("Mapping_GLOM_BECOME_Rhizo.txt", sep = "\t", header=TRUE, row.names=1)
BECOME_Family_3 <- merge_phyloseq(otu_table(BECOME_Family_2), sample_data(design_glom_BC), tax_table(BECOME_Family_2))
BECOME_Family_4 <- transform_sample_counts(BECOME_Family_3,  function(x) 1e+02 * x/sum(x))
Top_N_Fams <- names(sort(taxa_sums(BECOME_Family_4), TRUE)[1:20])
BECOME_Family_Top <- prune_taxa(Top_N_Fams, BECOME_Family_4)
BECOME_Family_5 <- filter_taxa(BECOME_Family_Top, function(x) mean(x) >0.1, TRUE)
Family_color <- c("#1D91C0", "#67001F", "#F7FCFD", "#CB181D", "#78C679", "#F46D43", "#A6CEE3", "#A6D854", "#6A51A3", "#7F0000", "#000000", "#F0F0F0", "#003C30", "#F16913", "#8C6BB1", "#C7E9B4", "#762A83", "#FC9272", "#AE017E", "#F7F7F7", "#DF65B0", "#EF3B2C", "#74C476")
p <- plot_bar(BECOME_Family_5, fill = "Family", x = "BxT", facet_grid = "Pathogen")
p = p + scale_fill_manual(values = Family_color)
p