Welcome to the github page for the "Large-scale genomic investigation of the gut microbiome on Parkinson’s disease etiology" study! Here, you can find our step-by-step code for our analyses. We are sharing sample files that you can use to test out our code, descriptions of our methods, rationales, how-to's, etc.

## Rationale

Over the past decade, findings emphasizing the importance and impact of the gut microbiota on our health has added a branch new of ways of studying a wide range of diseases, from obesity to neurological disorders. Large population studies have proved to be capable to give us a catalog of microbes that may have an effect on these complex diseases. We sought to leverage the opportunities from recent literature that suggest a gut microbiota link with Parkinson's disease. In this project, we approach this phenomenon from a genetics point of view, but in a large-scale, up-to-date manner.

## Methods

### Step 1: Selection of summary statistics representative of bacterial genera

Download the MiBioGen_QmbQTL_summary_genus.zip (35.0 GB) zip file from the website https://mibiogen.gcc.rug.nl. You can reference Kurilshikov, et al. 2021 (https://doi.org/10.1038/s41588-020-00763-1) for more information on data acquisition of this publicly available GWAS summary statistics for mbQTLs.

### Step 2: Survey of genes associated with bacterial genera

Using the "biomaRt" package (https://bioconductor.org/packages/release/bioc/html/biomaRt.html), one is able to acquire the ensemble gene IDs (ENSG) from reference SNP cluster IDs (rsIDs). This was looped for all the SNPs found under txt file (https://molgenis26.gcc.rug.nl/downloads/MiBioGen/MBG.allHits.p1e4.txt) that include all the variants under a p-value under 1E-4 for all bacterial categorical taxonomies. We then use a table from which we are able to convert ENSGs to gene names.

The final output is a table of all identified gene names for the microbiome with the gene name's corresponding frequency among gut microbiome variant top hits. If we only want to look the the most specified level of taxonomy provided by this dataset, genus, then we can isolate the gene names and frequencies for solely this hierarchy of taxonomy. From these operations, we take on gene burden analysis and look for any overlapping genes we find to be associated to PD or QTL's of PD later on.

```
library("biomaRt")
library("data.table")
library("dplyr")

gm_all_hits_p1e4 <- fread("/Volumes/T7Touch/NIHSummer2021/Code/HostGenesRelatingToGM/MBG.allHits.p1e4.txt",header=T,sep="\t")
ensg_to_name_table <- fread("/Volumes/T7Touch/NIHSummer2021/Code/HostGenesRelatingToGM/genIdsFromHugo.txt",header=T,sep="\t" )

mart.snp <- useMart(biomart = "ENSEMBL_MART_ENSEMBL", dataset = "hsapiens_gene_ensembl", host = "grch37.ensembl.org")

getENSG <- function(rs, mart) {
  print(rs)
  #results <- getBM(attributes = c("chromosome_name", "start_position","end_position","ensembl_gene_id"),filters = 'chromosome_name',values = rs, mart = mart)
  results <- getBM(attributes = c("chomosome_name", "start_position","end_position","ensembl_gene_id"), filters = "", values = "", mart, curl = NULL,
                   checkFilters = TRUE, verbose = FALSE, uniqueRows = TRUE, bmHeader = FALSE,
                   quote = "\"", useCache = TRUE)
  return(results)
}
#using just the original ~60k ensgs that come from one rsID as the same ensgs are generated for each anyway? <- YES THIS IS TRUE,tested it, i get the same #of ensgs per snp with this method and original method of getting the ini_results for every snp
ini_results <- getENSG("rs182549", mart.snp) #get table of all ENSGs that come from thiis rsID

count <- 0
indicies_toremove <- c()
for (k in 1:nrow(gm_all_hits_p1e4)) {
  rsID <- gm_all_hits_p1e4$rsID[k]
  bp <- gm_all_hits_p1e4$bp[k]
  chrom <- gm_all_hits_p1e4$chr[k]
  
  #ini_results <- getENSG(rsID, mart.snp) #get table of all ENSGs that come from thiis rsID
  sub_results <- ini_results[ini_results$chromosome_name == chrom, ]
  
  nrow_sub_results <- nrow(sub_results)
  matches <- 0
  firstmatch <- NULL
  list_inCaseMoreThanOneENSGMatch <- c()
  
  for (i in 1:nrow(sub_results)){
    if (between(bp, sub_results$start_position[i], sub_results$end_position[i]) == FALSE){
    } else if ((between(bp, sub_results$start_position[i], sub_results$end_position[i]) == TRUE) && !(matches > 1) ){
      #print(sub_results$ensembl_gene_id[i])
      firstmatch <- sub_results$ensembl_gene_id[i]
      list_inCaseMoreThanOneENSGMatch <- c(list_inCaseMoreThanOneENSGMatch, firstmatch) #include it in the list just in case
      matches <- matches + 1
    } else if ((between(bp, sub_results$start_position[i], sub_results$end_position[i]) == TRUE) && matches > 1) { #if more than 1 match, make a list
      list_inCaseMoreThanOneENSGMatch <- c(list_inCaseMoreThanOneENSGMatch, sub_results$ensembl_gene_id[i])
      matches <- matches + 1
    }
  }
  
  if (is.null(firstmatch)) {
    #gm_all_hits_p1e4 <- gm_all_hits_p1e4[-c(k),]
    indicies_toremove <- c(indicies_toremove, k)
  } else {

    #by this time we either have 1 match ensg or a list of ensg, append to gm_all_hits_p1e4 either way
    if (matches > 1){
      gm_all_hits_p1e4$ENSG[k] <- toString(list_inCaseMoreThanOneENSGMatch)
    } else {
      gm_all_hits_p1e4$ENSG[k] <- firstmatch
    }
    
    print(paste(matches, "out of", nrow_sub_results, "ENSG start and end positions included",paste(chrom, ":", bp,sep="")))
    
    #now ensgs have been added to their corresponding rows, now delete this row if firstmatch is NULL
    
  #if ENSG not null, proceed to add column their gene names as well
    genename <- ensg_to_name_table[which(ensg_to_name_table$`Ensembl Gene ID` == firstmatch), ]$`Approved Symbol`
    
    if (is.null(genename) || length(genename) == 0) { #if no gene name found, just delete the SNP
      #gm_all_hits_p1e4 <- gm_all_hits_p1e4[-c(k),]
      indicies_toremove <- c(indicies_toremove, k)
    } else { #else add the genename
      ENSGs <- list_inCaseMoreThanOneENSGMatch
      geneList <- c()
      if (matches > 1){ #if several ensg matches, loop it, more genenames in addition to one coming from first match
        for (j in ENSGs){
          name2 <- ensg_to_name_table[which(ensg_to_name_table$`Ensembl Gene ID` == j), ]$`Approved Symbol`
          if (is.null(name2)) {
            name2 <- "NA"
          }
          geneList <- c(geneList, name2)
        }
        gm_all_hits_p1e4$gene_name[k] <- toString(geneList)
        
      } else if (matches == 1) {#if one, the genename is just form the firstmatch
        gm_all_hits_p1e4$gene_name[k] <- genename
      }
    }
  }
  
  
  count <- count + 1
  print(count)
  
  #but now as you delete table, you have fewer indices, and once it tries to get past it, it will be NA, so keep a table a list of which rows you delete instead and print that
}
#this function will ignore rsID as it only uses bp and chrom to find ENSG
write.table(gm_all_hits_p1e4[-indicies_toremove, ], file = "/Volumes/T7Touch/NIHSummer2021/Code/HostGenesRelatingToGM/allKnownGenesRelatedToGM_final2.txt", quote = F, row.names = F, sep = "\t")


#####POST MADE TABLE ANALYSIS###############################################################################################################################################################################

all_genes_assoc_to_GM <- fread("/Volumes/T7Touch/NIHSummer2021/Code/HostGenesRelatingToGM/allKnownGenesRelatedToGM_final.txt",header=T,sep=" ",fill=T)
#Some extra add-ons
all_genes_assoc_to_GM$pDerived <- 2*pnorm(-abs(all_genes_assoc_to_GM$beta/all_genes_assoc_to_GM$SE))
write.table(all_genes_assoc_to_GM, file = "/Volumes/T7Touch/NIHSummer2021/Code/HostGenesRelatingToGM/allKnownGenesRelatedToGM_final2.txt", quote = F, row.names = F, sep = " ")
#filter out bad rsIDs
for (i in 1:nrow(all_genes_assoc_to_GM)){
  if (all_genes_assoc_to_GM$rsID[i] == "."){
    all_genes_assoc_to_GM <- all_genes_assoc_to_GM[-i, ]
  }
}
print(nrow(all_genes_assoc_to_GM))
write.table(all_genes_assoc_to_GM, file = "/Volumes/T7Touch/NIHSummer2021/Code/HostGenesRelatingToGM/allKnownGenesRelatedToGM_final3.txt", quote = F, row.names = F, sep = " ")

#IF ONLY WANT TO LOOK AT BACTERIAL GENERA
all_genes_assoc_to_GM <- fread("/Volumes/T7Touch/NIHSummer2021/Code/HostGenesRelatingToGM/allKnownGenesRelatedToGM_final3.txt",header=T,sep=" ",fill=T)
all_genes_assoc_to_genus_inGM <- all_genes_assoc_to_GM
toremove <- c()
for (i in 1:nrow(all_genes_assoc_to_genus_inGM)){
  print(i)
  if (!(grepl("genus", all_genes_assoc_to_genus_inGM$bac[i], fixed = TRUE))) {#if doesn't contain "genus" in bac name, then delete eventually
    toremove <- c(toremove, i)
  }
}
all_genes_assoc_to_genus_inGM <- all_genes_assoc_to_genus_inGM[-toremove, ]
print(nrow(all_genes_assoc_to_genus_inGM)) #== 45970
write.table(all_genes_assoc_to_genus_inGM, file = "/Volumes/T7Touch/NIHSummer2021/Code/HostGenesRelatingToGM/allKnownGenesRelatedToGenusGM.txt", quote = F, row.names = F, sep = " ")

#number of unique bacs for genus (should be 132?)

bac_uniq <- unique(all_genes_assoc_to_genus_inGM$bac)
print(length(bac_uniq))
#Remove unknown genera
toremove <- c()
for (i in 1:nrow(all_genes_assoc_to_genus_inGM)){
  print(i)
  if (grepl("unknown", all_genes_assoc_to_genus_inGM$bac[i], fixed = TRUE)) {#for bacs called unknown, delete them
    toremove <- c(toremove, i)
  }
}
all_genes_assoc_to_genus_inGM <- all_genes_assoc_to_genus_inGM[-toremove, ]
print(nrow(all_genes_assoc_to_genus_inGM)) #== 38601
write.table(all_genes_assoc_to_genus_inGM, file = "/Volumes/T7Touch/NIHSummer2021/Code/HostGenesRelatingToGM/allKnownGenesRelatedToGenusGM_noUnknowns.txt", quote = F, row.names = F, sep = " ")

#Check unique bacs again
bac_uniq <- unique(all_genes_assoc_to_genus_inGM$bac)
print(length(bac_uniq)) # == 119

#Drop duplicates in both genus Gene file and overall all genes found file

genusGMgenes <- all_genes_assoc_to_genus_inGM[!duplicated(all_genes_assoc_to_genus_inGM$rsID),]
print(nrow(genusGMgenes))
write.table(genusGMgenes, file = "/Volumes/T7Touch/NIHSummer2021/Code/HostGenesRelatingToGM/allKnownGenesRelatedToGenusGM_noUnknowns_nodups.txt", quote = F, row.names = F, sep = " ")


all_genes_assoc_to_GM <- fread("/Volumes/T7Touch/NIHSummer2021/Code/HostGenesRelatingToGM/allKnownGenesRelatedToGM_final3.txt",header=T,sep=" ",fill=T)
allGMgenes <- all_genes_assoc_to_GM[!duplicated(all_genes_assoc_to_GM$rsID), ]
print(nrow(allGMgenes))
write.table(allGMgenes, file = "/Volumes/T7Touch/NIHSummer2021/Code/HostGenesRelatingToGM/allKnownGenesRelatedToGM_final3_nodups.txt", quote = F, row.names = F, sep = " ")

#Python take it from here in creating the tables

```

### Step 3: Quality control procedures

Briefly, call rates of < 95% and non-matching X chromosome heterogeneity-determined sex were excluded from this dataset. Population outliers, deviating 6 standard deviations from the population mean, and age at sampling less than 18 years were excluded. Cryptic relatedness was addressed to the extent of first cousins (sharing proportionally more than 12.5% of alleles). Regarding variant QC, variants exhibiting Hardy-Weinberg Equilibrium (HWE) p-value <110-5and missingness rates > 5 % as well as palindromic SNPs were excluded from further analyses. Data was imputed using the Haplotype Reference Consortium r1.1 2016 (http://www.haplotype-reference-consortium.org), under default settings with phasing using the EAGLE option (27270109; 27571263). 

Regarding the AMP-PD dataset, detailed demographics and QC methodology can be found at https://amp-pd.org/whole-genome-data.

### Step 4: Large-scale polygenic risk score analysis

Polygenic risk score (PRS) analyses were applied to summarize the cumulative effect of GM bacterial genera host genetics influencing the susceptibility and age at onset of PD. Allelic weights were calculated using summary statistics from the 119 bacterial genera-specific GWAS meta-analyses from MiBioGen and were then applied to individual-level data from the IPDGC, UKB, AMP-PD and LARGE-PD datasets. Linkage disequilibrium (LD) clumping (window size = 250kb, R2 > 0.1) was performed to nominate independent signals (30165396) and only variants with a p-value threshold of 0.05 were included in the PRS analysis. Profiles were then calculated using the “--score” function on PLINK 1.9 (17701901). Risk allele dosages were counted (giving a dose of two if homozygous for the risk allele, one if heterozygous, and zero if homozygous for the reference allele). All SNPs were weighted by the log odds ratios obtained from the reference MiBioGen summary statistics, with a greater weight given to alleles with higher risk estimates. Polygenic risk scores were converted to Z-scores for easier interpretation. A logistic regression (risk) or linear regression (age at onset) framework adjusted for sex, age and 20 principal components (to account for population substructure) was then used to evaluate the association between potentially GM-modifying host genetic factors  and the risk or age at onset of PD. 

### Step 5: Bayesian colocalization analysis

Bayesian colocalization analysis was used to further dissect putative shared genetic etiologies identified in the PRS analyses. Genetic variants pertaining to the GM bacterial genera were intersected with variants significantly associated to PD risk under PRS (p < 510-4) to identify candidate causal genes in those genomic intervals. Colocalization analysis was then performed using the ‘coloc’ package (24830394) following default recommendations (24830394) on regions +/- 1 Mb of the identified base pair location of the SNP associated p < 1E-4 to the two significantly associated bacterial genera with PD risk, Candidatus Soleaferrea and Alloprevotella.  This analysis assesses the probability that each SNP is responsible for a change in PD risk through variation in GM bacterial abundance. 

This method proposes five hypotheses in which SNP regions could be responsible for a change in both of these phenotypes ranging from H0 to H4. H0 states the SNPs are not associated to either trait, H1 and H2 state the SNPs are unidirectionally associated to only one of the traits, H3 states the SNPs are associated to both trait but are independent, and H4 remarks that the associated traits share causal etiologies. Posterior probabilities (PPH0-4) were acquired for each region considering the association to bacterial genera and PD, and any PP > 0.95 was considered significant to support its hypothesis. Since this method of colocalization assumes that samples are drawn from the same ethnic population, but only around 72.3% of the MiBioGen participants arewere of European ancestry, it is possible that there are moderate differences in LD patterns and allele frequencies across these two datasets which could pose a limit to the results. (24830394).

### Step 6: Mendelian randomization quantitative trait loci analysis

### Step 7: Linkage disequilibrium score regression

LD score regression (LDSR) was used to identify potential confounding associations for SNPs associated with the abundance of bacterial genera (p < X). LD SCore (LDSC) v1.0.1 (https://github.com/bulik/ldsc) was used to compute narrow-sense heritability estimates and genetic correlation with PD risk for each bacterial genus of interest. (25642630). Summary statistics from the MiBioGen International Consortium were filtered for SNPs present in the HapMap 3 dataset using the munge_sumstats.py script provided by LDSC v1.0.1 (20811451). LDSR analysis was then performed using summary statistics from  119 bacterial genera and pairwise correlation matrices calculated from the 1000 Genomes phase 3 European datasetsummary statistics using the ldsc.py script. As inputs to the “--ref-ld-chr” and “--w-ld-chr” functions, we used LD scores computed using the 1000 Genomes Project Consortium found in the the file “eur_w_ld_chr” from https://data.broadinstitute.org/alkesgroup/LDSCORE (264322450). Bacterial genera with atrgP < 0.05 were considered to have a significant correlation with PD cases.