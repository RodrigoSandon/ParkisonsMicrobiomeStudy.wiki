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

```
import pandas as pd
import time
import os

class ldLinkUtilities:
    
    def __init__(self, file_path):
        self.file_path = self
        
    def appendTo2DArrayOrMakeNewArrayIn2DArray (TwoDarray, valueToAppend):
        added = False
        for i in range(len(TwoDarray)):
            if len(TwoDarray[i]) < 1000:
                TwoDarray[i].append(valueToAppend)
                added = True
        if added == False: #meaning array or all arrays were full, make new array and add onto there
            TwoDarray.append([]) #should append to last of list?
            TwoDarray[-1].append(valueToAppend)
            added = True
            
    def hasKey (d, key):
        if key in d:
            return True
        else:
            return False
        
    def numberOfElementsInDict (d):
        count = 0
        for key in d:
            for lst in d[key]: #d[key] is the entire list, within this list is x amount of lists
                count += len(lst)
        #print(count)
                
    def listOfListsToListOfStrings (listToChangeElementsOf):
        
        for i in range(len(listToChangeElementsOf)):
            tempString = ""
            tempString += "\""
            for j in range(len(listToChangeElementsOf[i])): #now at a specific list within the list
                if isinstance(listToChangeElementsOf[i][j], float) == False:
                    if j < len(listToChangeElementsOf[i]) - 1: # if not at the end
                        #print(listToChangeElementsOf[i][j])
                        tempString += "".join((listToChangeElementsOf[i][j],"\\n")) #separator is "\n"
                    else: #if at the end
                        tempString += listToChangeElementsOf[i][j]
            tempString += "\""
            listToChangeElementsOf[i] = tempString #actually replacing the elements for a string
        return listToChangeElementsOf
    
    ###DEPRICATED#####
    def dictToString (d, sep):
        
        result = ""
        for key in d:
            for string in d[key]:
                if string != d[key][-1]: #if not last element
                    result += string + sep #sep should be " " for a unix command
                else:
                    result += string
        return result
    
    def TwoDimArrToString (lst, sep):
        
        result = ""
        for string in lst:
            if string != lst[-1]: #if not last element
                result += string + sep #sep should be " " for a unix command
            else:
                result += string
        return result
    
    ######VERY SLOW########
    def replaceChridForRsid (newD, dfasReference):
        for key in newD:
            start = time.time()
            for lstIdx in range(len(newD[key])): #now at indv chrIDs
                for chrIdIdx in range(len(newD[key][lstIdx])):
                    chrId = newD[key][lstIdx][chrIdIdx]
                    #print(chrId)
                    rsId = dfasReference.loc[dfasReference["chrID"] == chrId]["rsID"] ####CRUCIAL PART-->finds rsID equivalent of chrID
                    #print(rsId.item())
                    newD[key][lstIdx][chrIdIdx] = rsId.item() #the count1 and count2 serve as indices
                    #print(newD[key][lstIdx][chrIdIdx]) 
            end = time.time()
            time_taken = end - start
            print(f'Done replacing variants in {key}, time taken : {time_taken}.')
        return newD
    
    ####NEW ONE FOR ^#######
    def replaceChridIn2DList (lst, dfasReference):
        for row in range(len(lst)): #now at indv chrIDs
            start = time.time()
            for col in range(len(lst[row])):
                chrId = lst[row][col]
                rsId = dfasReference.loc[dfasReference["chrID"] == chrId]["rsID"] ####CRUCIAL PART-->finds rsID equivalent of chrID
                lst[row][col] = rsId.item()
            end = time.time()
            time_taken = end - start
            print(f'Done replacing variants in row {row}, time taken : {time_taken}.')
        return lst
    
    def dictToList (d):
        masterlist = []
        for key,value in d.items():
            for lsts in value:
                masterlist.append(lsts)
        return masterlist
    
    def CSVtoDataFrame (csv):
        df = pd.read_csv(csv)
        return df
    
    def makeChrIDColumn (df):
        df.insert(3,"chrID", "chr" + df["chr"].apply(str) + ":" + df["bp"].apply(str), allow_duplicates=True) 
        
    def chrIDColumnToDictionary (lst,dOfChrIds): #Data structure of dict: {key : [[],[],...[]], key: [[],[],...[]], ... key: [[],[],...[]]}
        for i in range(len(lst)):
            keyName = lst[i].split(":")[0]
            
            if ldLinkUtilities.hasKey(dOfChrIds, keyName) == True: #most likely it will already exist
                ldLinkUtilities.appendTo2DArrayOrMakeNewArrayIn2DArray (dOfChrIds[keyName], lst[i])
            else: #will only happen the first time for each chr, should never be over 1000 bc just started
                dOfChrIds[keyName] = [[]]
                dOfChrIds[keyName][0].append(lst[i])
    
    def makeAndGetFolderNameForBac (ogCSVPathOfBacVariants, parent_dir):
        nameOfBacteria = ""
        splitt = ogCSVPathOfBacVariants.split(".")
        try:
            nameOfBacteria = splitt[1]
            if nameOfBacteria == '':
                nameOfBacteria = splitt[2]
        except IndexError:
            pass
        
        print(nameOfBacteria)
        folderPath = os.path.join(parent_dir, nameOfBacteria)
        try:
            os.mkdir(folderPath)
        except OSError:
            pass
        return nameOfBacteria
        
    def runLDLinkCommandForAListOfInputs(listOfStringUnixInputs, root_dir, folderNameToPutResultsIn):
        count = 1
        
        ##NEW FEATURE: Identify where it left off (at what element in the list of string inputs)
        listOfCurrentOutputFilesInBacteriaFile = []
        #print(os.path.join(root_dir, folderNameToPutResultsIn))
        for root, dirs, files in os.walk(os.path.join(root_dir, folderNameToPutResultsIn)):
            for name in files:
                listOfCurrentOutputFilesInBacteriaFile.append(name)
        
        for i in listOfStringUnixInputs: # the list is the string calls
            try:
                chrom = i.split("\"")[1].split("\\n")[0].split(":")[0] #both of these try and catach do same thing, just that one (first one) is for the exception when the list of stringinput includes only one  SNP
            except KeyError:
                selectEleToGetChrom = i.split("\\n")[1]
                chrom = selectEleToGetChrom.split(":")[0]
            #selectEleToGetChrom = i.split("\\n")[1]
            #chrom = selectEleToGetChrom.split(":")[0]
            filename = "%s_%s.csv"%(chrom,count)
            print(filename)
            if filename in listOfCurrentOutputFilesInBacteriaFile:
                count += 1
                continue
            else:
                #other parameters that can be changed: pop, r2, maf
                cmd = "curl -k -H \"Content-Type: application/json\" -X POST -d '{\"snps\": %s, \"pop\": \"EUR\", \"r2_threshold\": \"0.3\", \"maf_threshold\": \"0.01\"}' 'https://ldlink.nci.nih.gov/LDlinkRest/snpclip?token=4dd19de0dba7' >> %s/%s/%s"%(i, root_dir, folderNameToPutResultsIn, filename)
                count += 1
                
                os.system(cmd)
import ldLinkPipeline
import time
import os

parent_dir = "/Volumes/Passport/MiBioGen_filtered"

dir_for_results = "/Volumes/Passport/MiBioGen_LDPruning"

listOfCSVPathsToProcess = []

for root,dirs,files in os.walk(parent_dir):
    for name in files:
        listOfCSVPathsToProcess.append(os.path.join(root, name))

###THE PIPELINE
for i in reversed(listOfCSVPathsToProcess): #i is the og bac sum stats file

    print("Processing %s...."%(i))
    start = time.time()
    
    df = ldLinkPipeline.ldLinkUtilities.CSVtoDataFrame(i)
    
    ldLinkPipeline.ldLinkUtilities.makeChrIDColumn(df)
    
    #specified column to a list
    listOfChrIds = list(df["chrID"])
    #prepare the dictionary
    dOfChrIds = {}
    
    ldLinkPipeline.ldLinkUtilities.chrIDColumnToDictionary(listOfChrIds,dOfChrIds)
    
    listOfStringUnixInputs = ldLinkPipeline.ldLinkUtilities.listOfListsToListOfStrings(ldLinkPipeline.ldLinkUtilities.dictToList(dOfChrIds))
    
    dir_toPlaceLDLinkOutput = "/Volumes/Passport/MiBioGen_LDPruning"
    
    folderNameToPutResultsIn = ldLinkPipeline.ldLinkUtilities.makeAndGetFolderNameForBac(i, dir_toPlaceLDLinkOutput)
    
    ldLinkPipeline.ldLinkUtilities.runLDLinkCommandForAListOfInputs(listOfStringUnixInputs, dir_for_results, folderNameToPutResultsIn)
    
    end = time.time()
    print("Time taken to complete bacteria file was  %s seconds"%(end - start))


```

Polygenic risk score (PRS) analyses were applied to summarize the cumulative effect of GM bacterial genera host genetics influencing the susceptibility and age at onset of PD. Allelic weights were calculated using summary statistics from the 119 bacterial genera-specific GWAS meta-analyses from MiBioGen and were then applied to individual-level data from the IPDGC, UKB, AMP-PD and LARGE-PD datasets. Linkage disequilibrium (LD) clumping (window size = 250kb, R2 > 0.1) was performed to nominate independent signals (30165396) and only variants with a p-value threshold of 0.05 were included in the PRS analysis. Profiles were then calculated using the “--score” function on PLINK 1.9 (17701901). Risk allele dosages were counted (giving a dose of two if homozygous for the risk allele, one if heterozygous, and zero if homozygous for the reference allele). All SNPs were weighted by the log odds ratios obtained from the reference MiBioGen summary statistics, with a greater weight given to alleles with higher risk estimates. Polygenic risk scores were converted to Z-scores for easier interpretation. A logistic regression (risk) or linear regression (age at onset) framework adjusted for sex, age and 20 principal components (to account for population substructure) was then used to evaluate the association between potentially GM-modifying host genetic factors  and the risk or age at onset of PD. 

### Step 5: Bayesian colocalization analysis
```
library("data.table")
install.packages("coloc") 
source("https://bioconductor.org/biocLite.R")
biocLite("snpStats")
install.packages("robustbase")
library("robustbase")
library("coloc")
library("tidyverse")

#The file that contains SNPs with significance of 5E-N for both disease and phenotype
TOCOLOC <- read.table("/Volumes/T7Touch/NIHSummer2021/Code/Colocolization/hitsBelow5E-5ForPD/hitsBelow5E-4forCandida/Below5E-4.varsOf_PD_and_CandidatusSol_sumstats.csv", header = T, sep=",")

#Using the score file of phenotype ->one filtered for PRS
relatedSNPs_candida <- read.table("/Volumes/T7Touch/NIHSummer2021/Code/Colocolization/CandidatusSoleaferrea.id.11350.toscore.txt", header = F, sep = " ") 
#setting new col names for phenotype file
colnames(relatedSNPs_candida) <- c("chr:pos", "A1", "beta")

#sum stats of the phenotype that will contain more info for the score file
Candida_sumstats <- read.table("/Volumes/Passport/119Bacs_addedP/addedPgenus.CandidatusSoleaferrea.id.11350.summary.txt.csv", header = T, sep = ",") 
#do some formatting changes so that merge is possible
Candida_sumstats$`chr:pos` <- paste(Candida_sumstats$chr,":",Candida_sumstats$bp, sep = "")

#the merge to more info on file that contains SNPs with significance of 5E-N for both disease and phenotype 
Candida_instruments <- merge(Candida_sumstats,relatedSNPs_candida, by="chr:pos") 
write.table(Candida_instruments,"/Volumes/T7Touch/NIHSummer2021/Code/Colocolization/regions/candida_instruments.tab",quote = F, sep = "\t", row.names = F)

#Just need a subset of file that contains SNPs with significance of 5E-N for both disease and phenotype
SNPlist2 <- subset(TOCOLOC, select=c(ID, BP, CHR)) 

#For each SNP, search through phenotype summary stats to get 1MB of variants b4 and after SNP, this is called  region
for(i in 1:length(SNPlist2$ID))
{
  thisSNP <- SNPlist2$ID[i]
  thisChr <- SNPlist2$CHR[i]
  thisBP <- SNPlist2$BP[i]
  thisBpLow <- thisBP - 1000000
  thisBpHigh <- thisBP + 1000000
  getRegions <- subset(Candida_sumstats, chr == thisChr & bp > thisBpLow & bp < thisBpHigh)
  
  print(paste("Count is:", i))
  print(paste("Size of region for ",thisSNP," in ",thisChr,"_",thisBP, " : ", nrow(getRegions), sep=""))
  write.table(getRegions, paste("/Volumes/T7Touch/NIHSummer2021/Code/Colocolization/regionsV2/",thisSNP,"_region.tab",sep = ""), quote = F, sep = "\t", row.names = F)
}

#(PD vs Candida)
##Bayesian colocalisation analysis

############Excluding some columns and changing name of columns of region files############
library("dplyr")
masterDir <- "/Volumes/T7Touch/NIHSummer2021/Code/Colocolization/regionsV2"
files <- list.files(path=masterDir, pattern="*.tab", full.names = TRUE, recursive = FALSE)

for (i in files) {
  #/Volumes/T7Touch/NIHSummer2021/Code/Colocolization/regions/rs489567_region.tab
  data <- fread(file=i,header=T,sep="\t")
  df <- select(data, `chr:pos`, rsID, eff.allele, ref.allele, `beta.x`, SE, N, Ncohorts, pDerived)
  names(df) <- c("SNP","rsID", "A1", "A2", "beta", "SE", "N", "Ncohorts","P-value")
  write.table(df, i, quote = F, sep = "\t", row.names = F)
}
##############################################################################################################

############reading one type of Dx sum stats and renaming col so that merging is possible############

dataPD <- fread(file="/Volumes/T7Touch/NIHSummer2021/Code/Colocolization/META5_all_with_rsid.txt",header=T,sep="\t")
names(dataPD)[17] <- "rsID"
write.table(dataPD, "/Volumes/T7Touch/NIHSummer2021/Code/Colocolization/META5_all_with_rsid.tab", quote = F, sep = "\t", row.names = F)

##############################################################################################################

############reading one type of Dx sum stats but no change of col bc rsID column name already exists for merging############
nalls_PD <-fread("/Volumes/T7Touch/NIHSummer2021/Code/Colocolization/nallsEtAl2019_excluding23andMe_allVariants.tab",header=T,sep="\t")
##############################################################################################################

nalls_PD$SNP <- gsub("chr","",nalls_PD$SNP) #substituing a pattern of characters in a specific column in Dx sumstats

############Merging all info on candida data  with even more info from the Dx sum stats by rsID############

masterDir <- "/Volumes/T7Touch/NIHSummer2021/Code/Colocolization/regionsFullStats"
files <- list.files(path=masterDir, pattern="*.tab", full.names = TRUE, recursive = FALSE)

for (i in files) {
  print(paste("Working on...",i))
  data <- fread(file=i,header=T,sep="\t")
  print("here")
  df <- merge(data, dataPD, by="rsID")
  print("here")
  write.table(df, i, quote = F, sep = "\t", row.names = F)
}


##############################################################################################################

############Running the colocalization############

#We subset data frames and rename them and let the function coloc.abf do all the work
SNPlist <- fread(file = paste("/Volumes/T7Touch/NIHSummer2021/Code/Colocolization/hitsBelow5E-5ForPD/hitsBelow5E-4forCandida/Below5E-4.varsOf_PD_and_CandidatusSol_sumstats.tab"), header = T, sep = "\t")

regions <- c(SNPlist$ID)

for (i in regions) {
  #/Volumes/T7Touch/NIHSummer2021/Code/Colocolization/regions
  thisRegion <- i
  print(i)
  data <- fread(file = paste("/Volumes/T7Touch/NIHSummer2021/Code/Colocolization/regionsFullStats/",thisRegion, "_region.tab", sep = ""), header = T, sep = "\t")
  #print(names(data))
  df2_Candida_coloc <- data[,c("SNP","beta","P-value.x")]
  df1_PD_coloc <- data[,c("SNP","b","p","Freq1")]
  df2_Candida_coloc$var <- var(df2_Candida_coloc$beta)
  df1_PD_coloc$var <- var(df1_PD_coloc$b)
  names(df1_PD_coloc) <- c("snp","beta", "pvalues","MAF","varbeta")
  names(df2_Candida_coloc) <- c("snp","beta", "pvalues","varbeta")
  
  #Remove duplicates in dataset 1
  df1_PD_coloc <- df1_PD_coloc[!duplicated(df1_PD_coloc$snp), ]
  df2_Candida_coloc <- df2_Candida_coloc[!duplicated(df2_Candida_coloc$snp), ]
  
  df1_PD_coloc$type <- "cc"
  df2_Candida_coloc$type <- "quant" 
  df1_PD_coloc$s <- 0.0590704464
  df2_Candida_coloc$sdY <- 1
  results <- coloc.abf(df1_PD_coloc, df2_Candida_coloc, MAF = NULL, p1 = 1e-02, p2 = 1e-02, p12 = 1e-02)
  #results <- coloc.abf(df1_PD_coloc, df2_Candida_coloc, MAF = NULL, p1 = 1e-04, p2 = 1e-04, p12 = 1e-05) 
  sink(file = paste("/Volumes/T7Touch/NIHSummer2021/Code/Colocolization/PD_coloc/",thisRegion,"_resultsSummary.txt",sep = ""))
  print(results$summary)
  sink()
  write.table(results$results, file = paste("/Volumes/T7Touch/NIHSummer2021/Code/Colocolization/PD_coloc/",thisRegion,"_resultsSnps.txt",sep = ""), quote = F, sep = ",", row.names = F)
}
##########################################################################################################################
#####POST COLOCALIZATION: FINDING COLOCALIZED REGIONS THAT EXPLAIN PHENOTYPE AND DX ETIOLOGIES VIA SIMILAR MECHANISMS#####
##########################################################################################################################

masterDir <- "/Volumes/T7Touch/NIHSummer2021/Code/Colocolization/PD_coloc"
files <- list.files(path=masterDir, pattern="*Summary.txt", full.names = TRUE, recursive = FALSE)

for (i in files) {
  #print(paste("Working on...",i))
  data <- fread(file=i,header=T,sep=" ")
  #print(paste("The PP.H4.abf for this region is:",data$`PP.H4.abf`))
  print(as.double(data$PP.H4.abf))
  if (as.double(data$PP.H0.abf) > 0.95) {
    print("PP.H0.abf HIT")
  }
  if (as.double(data$PP.H1.abf) > 0.95) {
    print("PP.H1.abf HIT")
  }
  if (as.double(data$PP.H2.abf) > 0.95) {
    print("PP.H2.abf HIT")
  }
  if (as.double(data$PP.H3.abf) > 0.95) {
    print("PP.H3.abf HIT")
  }
  if (as.double(data$PP.H4.abf) > 0.95) {
    print("PP.H4.abf HIT")
  }
}

```

Bayesian colocalization analysis was used to further dissect putative shared genetic etiologies identified in the PRS analyses. Genetic variants pertaining to the GM bacterial genera were intersected with variants significantly associated to PD risk under PRS (p < 510-4) to identify candidate causal genes in those genomic intervals. Colocalization analysis was then performed using the ‘coloc’ package (24830394) following default recommendations (24830394) on regions +/- 1 Mb of the identified base pair location of the SNP associated p < 1E-4 to the two significantly associated bacterial genera with PD risk, Candidatus Soleaferrea and Alloprevotella.  This analysis assesses the probability that each SNP is responsible for a change in PD risk through variation in GM bacterial abundance. 

This method proposes five hypotheses in which SNP regions could be responsible for a change in both of these phenotypes ranging from H0 to H4. H0 states the SNPs are not associated to either trait, H1 and H2 state the SNPs are unidirectionally associated to only one of the traits, H3 states the SNPs are associated to both trait but are independent, and H4 remarks that the associated traits share causal etiologies. Posterior probabilities (PPH0-4) were acquired for each region considering the association to bacterial genera and PD, and any PP > 0.95 was considered significant to support its hypothesis. Since this method of colocalization assumes that samples are drawn from the same ethnic population, but only around 72.3% of the MiBioGen participants arewere of European ancestry, it is possible that there are moderate differences in LD patterns and allele frequencies across these two datasets which could pose a limit to the results. (24830394).

### Step 6: Mendelian randomization quantitative trait loci analysis

```
library("dplyr")
library("data.table")
library("stringr")
#install.packages("jjb")
library("jjb")
##############################################################################################################################

bac_mrqtlfolder_paths <- c()
bac_mrqtlfolder_paths <-c(bac_mrqtlfolder_paths,"/Volumes/T7Touch/NIHSummer2021/Data/MR-QTL_bacteria/SMR_results_allo")
bac_mrqtlfolder_paths <-c(bac_mrqtlfolder_paths,"/Volumes/T7Touch/NIHSummer2021/Data/MR-QTL_bacteria/SMR_results_CS") #list of dir for msmr for each bac

pd_mrqtl_path_root_path <- "/Volumes/T7Touch/NIHSummer2021/Data/MR-QTL_bacteria/MR_QTL/"

results_rootpath <- "/Volumes/T7Touch/NIHSummer2021/Data/MR-QTL_bacteria/results3/"

dir.create(results_rootpath)

bacsMRQTLs_pdMRQTLs_mergeFDR <- function(bac_mrqtlfolder_paths,pd_mrqtl_root_path,results_rootpath) {
  for (i in bac_mrqtlfolder_paths){
    bac_mrqtls <- list.files(path=bac_mrqtlfolder_paths, pattern="*.msmr", full.names = TRUE, recursive = FALSE)
    nameBac <- str_split(str_split(i, "/", n = Inf, simplify = TRUE)[[7]], "_", n = Inf, simplify = TRUE)[[3]]
    #print(paste("Working on",nameBac))
    
    dir.create(paste(results_rootpath,nameBac,"_PDmerged",sep=""))
    for (k in bac_mrqtls) { #going through each .msmr file
      #example name: /Volumes/T7Touch/NIHSummer2021/Data/MR-QTL_bacteria/SMR_results_CS/CS_chromatin_blood_Bryois_SMR_allChrs.msmr
      subMRQTL_name <- str_replace(str_split(k, "/", n = Inf, simplify = TRUE)[[8]], paste(nameBac,"_",sep=""),"")
      
      pdMRQTL_filepath <- paste(pd_mrqtl_path_root_path,"PD_",subMRQTL_name,sep="") #so i dont need to loop through file system as I can make the name of the mrQTL file for pd
      #print(paste("MRQTL focused on:",pdMRQTL_filepath))
      
      #possibleError <- tryCatch(fread(pdMRQTL_filepath, header=T, sep="\t"), error=function(e) {next}) 
      if (file.exists(pdMRQTL_filepath) == T) {
        #REAL WORK
        bac_mrqtl <- fread(k, header=T, sep="\t")
        pd_mrqtl <- fread(pdMRQTL_filepath, header=T, sep="\t") #now have both csvs opened
        
        #/Volumes/T7Touch/NIHSummer2021/Data/MR-QTL_bacteria/MR_QTL/PD_chromatin_blood_Bryois_SMR_allChrs.msmr
        nameofMRQTL <- str_replace(paste(nameBac,"_",subMRQTL_name,sep=""),".msmr","")
        
        newdf <- merge(bac_mrqtl,pd_mrqtl,by="topSNP") #merging w/ mrqtl
        #new dir for just this mrqtl cuz will have p filtered and p unfiltered results
        
        dir.create(paste(results_rootpath,nameBac,"_PDmerged","/",nameofMRQTL,sep=""))
        
        write.table(newdf,paste(results_rootpath,nameBac,"_PDmerged/",nameofMRQTL,"/","FDR_",nameofMRQTL,".csv",sep=""),quote=F,row.names=F,sep=",")
        
        #do some p_SMR filtering
        #newdf$P_fdr_bac <- p.adjust(newdf$`p_SMR_multi.x`, method = "fdr")
        #newdf$P_fdr_pd <- p.adjust(newdf$`p_SMR_multti.y`, method = "fdr")
        #hits1 <- newdf[newdf$P_fdr_bac < 0.05, ]
        #hits2 <- hits1[hits1$P_fdr_pd < 0.05, ]
        #alpha <- 0.05
        #hits1 <- newdf[newdf$`p_SMR_multi.x` < alpha, ]
        #hits2 <- hits1[hits1$`p_SMR_multi.y` < alpha, ]
        
        print(paste(nameofMRQTL,"N Rows for MRQTL after p filtering:",nrow(hits2)))
        if (nrow(hits2) > 0) {
          print("##########HIT###########")
        }
        
        write.table(hits2,paste(results_rootpath,nameBac,"_PDmerged/",nameofMRQTL,"/",toString(alpha),"_filtered_",nameofMRQTL,".csv",sep=""),quote=F,row.names=F,sep=",")
        
      }
    }
  }
}

bacsMRQTLs_pdMRQTLs_mergeFDR(bac_mrqtlfolder_paths,pd_mrqtl_root_path,results_rootpath)

```

### Step 7: Linkage disequilibrium score regression

LD score regression (LDSR) was used to identify potential confounding associations for SNPs associated with the abundance of bacterial genera (p < X). LD SCore (LDSC) v1.0.1 (https://github.com/bulik/ldsc) was used to compute narrow-sense heritability estimates and genetic correlation with PD risk for each bacterial genus of interest. (25642630). Summary statistics from the MiBioGen International Consortium were filtered for SNPs present in the HapMap 3 dataset using the munge_sumstats.py script provided by LDSC v1.0.1 (20811451). LDSR analysis was then performed using summary statistics from  119 bacterial genera and pairwise correlation matrices calculated from the 1000 Genomes phase 3 European datasetsummary statistics using the ldsc.py script. As inputs to the “--ref-ld-chr” and “--w-ld-chr” functions, we used LD scores computed using the 1000 Genomes Project Consortium found in the the file “eur_w_ld_chr” from https://data.broadinstitute.org/alkesgroup/LDSCORE (264322450). Bacterial genera with atrgP < 0.05 were considered to have a significant correlation with PD cases.

```
library("data.table")
library("dplyr")
library("tidyr")
library("plyr")
#install.packages("rjson")
library("rjson")

#CSV to text PD sum stats
PD_sumstats = "/Volumes/T7Touch/NIHSummer2021/Data/EuropeanParkinsons/nalls_dataset_formatted.csv"
PD <- fread(PD_sumstats, header = T)

write.table(PD, file = "/Volumes/T7Touch/NIHSummer2021/Data/EuropeanParkinsons/nalls_dataset_formatted.txt", sep = "\t",
            row.names = FALSE, quote = FALSE)

#CSV to text BAC sum stats

MB_sumstats = "/Volumes/T7Touch/NIHSummer2021/Data/EuropeanParkinsons/bacEx_datasetFormatted.csv"
MB <- fread(MB_sumstats, header = T)

write.table(MB, file = "/Volumes/T7Touch/NIHSummer2021/Data/EuropeanParkinsons/bacEx_datasetFormatted.txt", sep = "\t",
            row.names = FALSE, quote = FALSE)

#Need to use unpruned ones, I forgot

MB_sumstats = "/Volumes/T7Touch/NIHSummer2021/Data/EuropeanParkinsons/bacExample_dataset_formatted.csv"
MB <- fread(MB_sumstats, header = T)

write.table(MB, file = "/Volumes/T7Touch/NIHSummer2021/Data/EuropeanParkinsons/bacExample_dataset_formatted.txt", sep = "\t",
            row.names = FALSE, quote = FALSE)

#Formatting the PD sums stats file -META5 this time

meta5 <- fread("/Volumes/T7Touch/NIHSummer2021/Code/Colocolization/META5_all_with_rsid.tab",header=T,sep="\t")
#Format for munge
meta5_sub <- meta5[,c("rsID","Allele1","Allele2","Effect","P-value")]
meta5_sub$Allele1 <- toupper(meta5_sub$Allele1)
meta5_sub$Allele2 <- toupper(meta5_sub$Allele2)
meta5_sub$N <- 28568

colnames(meta5_sub) <- c("SNP","A1","A2","beta","P-value","N")
meta5_sub$ignoreForNow <- qnorm(meta5_sub$`P-value`/2)

write.table(meta5_sub, file = "/Volumes/T7Touch/NIHSummer2021/Code/LDSC_analysis2/reformatted2_META5_all_with_rsid.txt", sep = " ",
            row.names = FALSE, quote = FALSE)

#MUNGE

#./munge_sumstats.py \
#--sumstats /Volumes/T7Touch/NIHSummer2021/Code/LDSC_analysis2/reformatted2_META5_all_with_rsid.txt \
#--out /Volumes/T7Touch/NIHSummer2021/Code/LDSC_analysis2/munged_META5_all_with_rsid \
#--merge-alleles /Volumes/T7Touch/NIHSummer2021/Data/LDSR_analysis/ldsc/w_hm3.snplist

#RUN LDSC:
  
#gzip -k filename


#Formatting the PD sums stats file -nalls this time

old_ldscPD

```