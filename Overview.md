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

Using the "biomaRt" package (https://bioconductor.org/packages/release/bioc/html/biomaRt.html), one is able to acquire the ensemble gene IDs (ENSG) from reference SNP cluster IDs (rsIDs). This was looped for all the SNPs found under txt file (https://molgenis26.gcc.rug.nl/downloads/MiBioGen/MBG.allHits.p1e4.txt) that include all the variants under a p-value under 1E-4 for all bacterial categorical taxonomies. We then use a table from which we are able to convert ENSGs to gene names.

The final output is a table of all identified gene names for the microbiome with the gene name's corresponding frequency among gut microbiome variant top hits.

If we only want to look the the most specified level of taxonomy provided by this dataset, genus, then we can isolate the gene names and frequencies for solely this hierarchy of taxonomy.

From these operations, we take on gene burden analysis and look for any overlapping genes we find to be associated to PD or QTL's of PD later on.

### Step 3: Quality control procedures

### Step 4: Large-scale polygenic risk score analysis

### Step 5: Bayesian colocalization analysis

### Step 6: Mendelian randomization quantitative trait loci analysis

### Step 7: Linkage disequilibrium score regression