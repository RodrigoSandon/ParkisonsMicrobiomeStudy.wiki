Welcome to the github page for the "Large-scale genomic investigation of the gut microbiome on Parkinson’s disease etiology" study! Here, you can find our step-by-step code for our analyses. We are sharing sample files that you can use to test out our code, descriptions of our methods, rationales, how-to's, etc.

### Rationale

Over the past decade, findings emphasizing the importance and impact of the gut microbiota on our health has added a branch new of ways of studying a wide range of diseases, from obesity to neurological disorders. Large population studies have proved to be capable to give us a catalog of microbes that may have an effect on these complex diseases. We sought to leverage the opportunities from recent literature that suggest a gut microbiota link with Parkinson's disease. In this project, we approach this phenomenon from a genetics point of view, but in a large-scale, up-to-date manner.

### Overview of Methods

1. Selection of summary statistics representative of bacterial genera

2. Survey of genes associated with bacterial genera

3. Quality control procedures

4. Large-scale polygenic risk score analysis

5. Bayesian colocalization analysis

6. Mendelian randomization quantitative trait loci analysis

7. Linkage disequilibrium score regression

### Step 1: Selection of summary statistics representative of bacterial genera

Download the MiBioGen_QmbQTL_summary_genus.zip (35.0 GB) zip file from the website https://mibiogen.gcc.rug.nl. You can reference Kurilshikov, et al. 2021 (https://doi.org/10.1038/s41588-020-00763-1) for more information on data acquisition of this publicly available GWAS summary statistics for mbQTLs.

### Step 2: Survey of genes associated with bacterial genera

`
library("biomaRt")
library("data.table")
library("dplyr")

gm_all_hits_p1e4 <- fread("/Volumes/T7Touch/NIHSummer2021/Code/HostGenesRelatingToGM/MBG.allHits.p1e4.txt",header=T,sep="\t")
ensg_to_name_table <- fread("/Volumes/T7Touch/NIHSummer2021/Code/HostGenesRelatingToGM/genIdsFromHugo.txt",header=T,sep="\t" )

mart.snp <- useMart(biomart = "ENSEMBL_MART_ENSEMBL", dataset = "hsapiens_gene_ensembl", host = "grch37.ensembl.org")

getENSG <- function(rs, mart) {
  print(rs)
  #results <- getBM(attributes = c("chromosome_name", "start_position","end_position","ensembl_gene_id"),filters = 'chromosome_name',values = rs, mart = mart)
  results <- getBM(attributes = c("chromosome_name", "start_position","end_position","ensembl_gene_id"), filters = "", values = "", mart, curl = NULL,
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
write.table(gm_all_hits_p1e4[-indicies_toremove, ], file = "/Volumes/T7Touch/NIHSummer2021/Code/HostGenesRelatingToGM/allKnownGenesRelatedToGM_final2.txt", quote = F, row.names = F, sep = "\t")`

### Step 3: Quality control procedures

### Step 4: Large-scale polygenic risk score analysis

### Step 5: Bayesian colocalization analysis

### Step 6: Mendelian randomization quantitative trait loci analysis

### Step 7: Linkage disequilibrium score regression