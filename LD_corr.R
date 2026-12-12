############################################################
## Construction of realistic LD matrices
############################################################

## Required data:
##
## 1. Original 1000 Genomes Phase 3 genotype data (GRCh37)
##    containing 2,504 individuals.
##
##    Source:
##    https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/
##
##    The VCF files for chromosomes 1 through 22 are assumed
##    to have been downloaded, converted to PLINK binary
##    format (with family IDs set to 0), and merged.
##
##    The resulting files are assumed to be:
##    1KG/1000G_phase3.bed
##    1KG/1000G_phase3.bim
##    1KG/1000G_phase3.fam
##
## 2. HapMap3 SNP list:
##
##    Source: https://zenodo.org/records/7773502
##
##    Assumed file: 1KG/w_hm3.snplist.gz
##
## 3. Population annotation file for 1000 Genomes Phase 3:
##
##    Source:
##    https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/integrated_call_samples_v3.20130502.ALL.panel
##
##    Assumed file:
##    1KG/integrated_call_samples_v3.20130502.ALL.panel
##
## 4. PLINK 1.9 software:
##
##    https://www.cog-genomics.org/plink/1.9/
##
## All required data are assumed to have been downloaded.
## All paths are relative to the current working directory.
## PLINK is assumed to be available on the system PATH.


############################################################
## Create output directories
############################################################

dirs <- c(
  "1KG/auxi_files",
  "1KG/hapmap_snps_geno_data",
  "1KG/LD_estimates",
  "1KG/LD_matrix",
  "1KG/LD_matrices_revised"
)

for (d in dirs) {
  dir.create(d, recursive = T, showWarnings = F)
}


############################################################
## Part 1: get_hapmap_1kg_data.R
############################################################

## Here, we extract the genotype data in 1000G
## only for the HapMap SNPs.

inp1 <- "1KG"
inf1 <- paste0(inp1, "/w_hm3.snplist.gz")
tb1 <- read.table(inf1, header = T, stringsAsFactors = F)

## Get the 1KG data

inp2 <- "1KG"
inf2 <- paste0(inp2, "/1000G_phase3.bim")
tb2 <- read.table(inf2, header = F, stringsAsFactors = F)

common_rs_IDs <- intersect(tb1$SNP, tb2$V2)

op <- "1KG/auxi_files"
of1 <- paste0(op, "/hapmap_SNPs_common.txt")

write.table(as.matrix(common_rs_IDs),
            file = of1, quote = F,
            col.names = F, row.names = F)

snp_list_file <- of1

## Next extract the genotype data for these SNPs only

op1 <- "1KG/hapmap_snps_geno_data"
plink <- "plink"
mydata <- "1KG/1000G_phase3"

plink_file <- paste0(op1, "/geno_hapmap_snps")

plink_command <- paste(
  plink, "--bfile", mydata,
  "--extract", snp_list_file,
  "--make-bed --out", plink_file,
  "--allow-no-sex"
)

system(plink_command)


############################################################
## Part 2: get_1KG_EUR_hapmap_snps_data.R
############################################################

## Here, we extract the European sample data only from
## the 1KG data extracted for the HapMap SNPs only.

main_path <- "1KG"

pop_info_file <- paste0(
  main_path,
  "/integrated_call_samples_v3.20130502.ALL.panel"
)

tb1 <- read.table(pop_info_file,
                  header = T, stringsAsFactors = F)

tb2 <- tb1[tb1$super_pop == "EUR", ]

n <- nrow(tb2)

indiv_file <- paste0(
  main_path, "/auxi_files/EUR_people_IDs.txt"
)

people <- cbind(rep("0", n), tb2$sample)

write.table(people, file = indiv_file,
            quote = F, col.names = F,
            row.names = F, sep = "\t")

## Next extract the genotype data for Europeans only

op1 <- "1KG/hapmap_snps_geno_data"
plink <- "plink"

mydata <- paste0(op1, "/geno_hapmap_snps")
plink_file <- paste0(op1, "/geno_hapmap_snps_EUR")

plink_command <- paste(
  plink, "--bfile", mydata,
  "--keep", indiv_file,
  "--make-bed --out", plink_file,
  "--allow-no-sex"
)

system(plink_command)


############################################################
## Part 3: extract_data_selected_regions.R
############################################################

## In this code, we select regions on each chromosome
## at random, so that the total number of SNPs is 10,000.

set.seed(10)

L <- 10000

plink <- "plink"

main_path <- "1KG"

plink_inf <- paste0(
  main_path,
  "/hapmap_snps_geno_data/geno_hapmap_snps_EUR"
)

bimf <- paste0(plink_inf, ".bim")

tb_bim <- read.table(bimf,
                     header = F, stringsAsFactors = F)

colnames(tb_bim) <- c("CHR", "SNP", "NR", "BP", "A1", "A2")

## First, get the number of SNPs on the respective chromosomes

M <- numeric(22)

for (chr in 1:22) {
  tb1 <- tb_bim[tb_bim$CHR == chr, ]
  M[chr] <- nrow(tb1)
}

total_M <- sum(M)

prop <- L / total_M

M_chr_wise <- floor(prop * M)

## Adjustment from the original script

M_chr_wise[21] <- M_chr_wise[21] + 10

## We have got the number of SNPs to be sampled from
## each chromosome.
## Next, we sample the corresponding number of SNPs
## from each chromosome accordingly.

select_regions <- list()

for (chr in 1:22) {
  
  tb1 <- tb_bim[tb_bim$CHR == chr, ]
  
  m <- M[chr]
  m <- m - 1000
  
  index <- sample(1:m, size = 1)
  
  start <- index + 1
  stop <- index + M_chr_wise[chr]
  
  tb2 <- tb1[start:stop, ]
  
  select_regions[[chr]] <- tb2
}

## Next, run PLINK to estimate the LD pattern of the
## selected genetic regions.

op1 <- paste0(main_path, "/auxi_files")
op2 <- paste0(main_path, "/LD_estimates")

for (chr in 1:22) {
  
  tb2 <- select_regions[[chr]]
  
  SNPs <- tb2$SNP
  
  snp_list_f <- paste0(
    op1, "/SNPs_genet_region_chr", chr, ".txt"
  )
  
  write.table(as.matrix(SNPs),
              file = snp_list_f,
              quote = F, row.names = F,
              col.names = F)
  
  my_ld_results <- paste0(
    op2, "/ld_structure_chr", chr
  )
  
  plink_command <- paste(
    plink, "--bfile", plink_inf,
    "--r --ld-snp-list", snp_list_f,
    "--ld-window-kb 500",
    "--ld-window-r2 0",
    "--out", my_ld_results
  )
  
  system(plink_command)
}


############################################################
## Part 4: create_LD_matrix_chr_wise.R
############################################################

## In this code, we are creating an LD matrix for the SNPs
## in the segment selected on the chromosome.

main_path <- "1KG"

inp <- paste0(main_path, "/auxi_files")

## First, get the set of SNPs in the selected region

for (chr in 1:22) {
  
  inf <- paste0(
    inp, "/SNPs_genet_region_chr", chr, ".txt"
  )
  
  tb <- read.table(inf,
                   header = F, stringsAsFactors = F)
  
  SNPs <- tb$V1
  
  m <- length(SNPs)
  
  LD <- diag(m)
  
  ## Next, get the LD file
  
  inp1 <- paste0(main_path, "/LD_estimates")
  
  inf1 <- paste0(
    inp1, "/ld_structure_chr", chr, ".ld"
  )
  
  tb1 <- read.table(inf1,
                    header = T, stringsAsFactors = F)
  
  snps_in_ld <- unique(tb1$SNP_B)
  
  common_SNPs <- intersect(snps_in_ld, SNPs)
  
  ## Restricting only to the current SNP set
  
  tb1 <- tb1[match(common_SNPs, tb1$SNP_B), ]
  
  ## Start collecting the LD estimates for different
  ## pairs of SNPs, starting with the first SNP.
  
  cnt <- 0
  
  for (SNP in SNPs) {
    
    cnt <- cnt + 1
    
    posi1 <- which(tb1$SNP_A == SNP)
    
    if (length(posi1) > 0) {
      
      tb2 <- tb1[posi1, ]
      
      posi2 <- match(tb2$SNP_B, SNPs)
      
      LD[cnt, posi2] <- tb2$R
      LD[posi2, cnt] <- tb2$R
    }
  }
  
  row.names(LD) <- SNPs
  colnames(LD) <- SNPs
  
  op <- paste0(main_path, "/LD_matrix")
  
  of1 <- paste0(
    op, "/ld_matrix_chr", chr, ".txt"
  )
  
  write.table(LD, file = of1,
              quote = F, sep = "\t")
}


############################################################
## Part 5: revise_LD_matrices.R
############################################################

main_path <- "1KG"

inp1 <- paste0(main_path, "/LD_matrix")

op1 <- paste0(main_path, "/LD_matrices_revised")

epsilon <- 0.01

for (chr in 1:22) {
  
  inf1 <- paste0(
    inp1, "/ld_matrix_chr", chr, ".txt"
  )
  
  tb1 <- read.table(inf1,
                    head = T, stringsAsFactors = F)
  
  tb1 <- as.matrix(tb1)
  
  m <- nrow(tb1)
  
  count <- 0
  
  while (min(eigen(tb1)$values) <= 0) {
    
    count <- count + 1
    
    tb2 <- tb1
    
    diag(tb2) <- diag(tb2) + rep(epsilon, m)
    
    tb1 <- tb2
    
    print(count)
  }
  
  tb <- cov2cor(tb1)
  
  of1 <- paste0(
    op1, "/revised_LD_chr", chr, ".txt"
  )
  
  write.table(tb, file = of1,
              sep = "\t", quote = F)
}

############################################################
## End of script
############################################################