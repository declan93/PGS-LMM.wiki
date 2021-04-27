### LDpred2 
We can replace the P+T step with LDpred2 https://privefl.github.io/bigsnpr/articles/LDpred2.html

As we are generating a number of association results from the same SNP set and in the ease of computational restraints we will create LOCO objects. 


```
#generate LOCO Genotype objects 
library("bigsnpr")

args = commandArgs(trailingOnly=TRUE)
# args 1 Genotype file handle
# args 2 LOCO summary stats
# args 3 The left out chromosome number 

fileIN <- paste(args[1],".bed",sep="")
fileRDS <- paste(args[1],".rds",sep="")
#snp_readBed(fileIN)

obj.bigSNP <- snp_attach(fileRDS)

G   <- obj.bigSNP$genotypes
MAP  <- obj.bigSNP$map
FAM  <- obj.bigSNP$fam
CHR <- obj.bigSNP$map$chromosome
POS <- obj.bigSNP$map$physical.pos

# On a slurm system 
NCORES <- as.numeric(system2("echo", "$SLURM_JOB_CPUS_PER_NODE",stdout=TRUE))
#NCORES <- nb_cores()

# Read in the LOCO summary stats
sumstats <- bigreadr::fread2(args[2]) 
names(sumstats) <- c("chr", "rsid", "pos", "a0", "a1","n_eff", "af", "beta", "beta_se", "p")

map <- obj.bigSNP$map[-(2:3)]
names(map) <- c("chr", "pos", "a0", "a1")
info_snp <- snp_match(sumstats, map)

MAP2 <- MAP[match(info_snp$rsid, obj.bigSNP$map$marker.ID),]

# Create a LOCO subset of the Genotypes. 
G2 <- big_copy(G,ind.col=match(info_snp$rsid, obj.bigSNP$map$marker.ID), backingfile = paste("data/LOCO_",args[3], sep=""))

snp.list <- structure(list(genotypes = G2, fam = FAM, map = MAP2), class = "bigSNP")
saveRDS(snp.list,paste("data/LOCO_",args[3],".rds", sep=""))
```

Generate LOCO LD correlation matrices 
```
# First write chromosome level genotypes to a format bigsnpR can read quickly 
for (chr in 1:22) {
    # preprocess the bed file (only need to do once for each data set)
    # Assuming the file naming is HAPMAP_LDpred2_#.bed
    #
    print(paste("Reading Chr", chr,sep=""))
    snp_readBed(paste0("HAPMAP_LDPred2_",chr,".bed"))
    print(paste("Done Chr", chr, sep=""))
}

```

Calculate LD correlations for each chromosome
```
library(magrittr)
library("bigsnpr")
library("data.table")
args = commandArgs(trailingOnly=TRUE)
# args 1 Summary statistics- full
# args 2 chromosome
# Get maximum amount of cores
NCORES <- as.numeric(system2("echo", "$SLURM_JOB_CPUS_PER_NODE",stdout=TRUE))

# Open a temporary file
tmp <- tempfile(tmpdir = "tmp-data")
on.exit(file.remove(paste0(tmp, ".sbk")), add = TRUE)

sumstats <- bigreadr::fread2(args[1])
chr=args[2]
names(sumstats) <- c("chr", "rsid", "pos", "a0", "a1","n_eff", "af", "beta", "beta_se", "p")

# Initialize variables for storing the LD score and LD matrix
corr <- NULL
ld <- NULL

# We want to know the ordering of samples in the bed file 
info_snp <- NULL
fam.order <- NULL


# now attach the genotype object that we created above
obj.bigSNP <- snp_attach(paste0("HAPMAP_LDPred2_",chr,".rds"))
# extract the SNP information from the genotype
map <- obj.bigSNP$map[-3]
names(map) <- c("chr", "rsid", "pos", "a1", "a0")
# perform SNP matching
tmp_snp <- snp_match(sumstats[sumstats$chr==chr,], map)
info_snp <- rbind(info_snp, tmp_snp)
# Assign the genotype to a variable for easier downstream analysis
genotype <- obj.bigSNP$genotypes
# Rename the data structures
CHR <- map$chr
POS <- map$pos
# get the CM information from 1000 Genome
# will download the 1000G file to the current directory (".")
POS2 <- snp_asGeneticPos(CHR, POS, dir = ".")
# calculate LD
# Extract SNPs that are included in the chromosome
ind.chr <- which(tmp_snp$chr == chr)
ind.chr2 <- tmp_snp$`_NUM_ID_`[ind.chr]
# Calculate the LD
corr0 <- snp_cor(
         genotype,
        ind.col = ind.chr2,
         ncores = NCORES,
         infos.pos = POS2[ind.chr2],
         size = 3 / 1000)
saveRDS(corr0, file = paste("data/corr/corr_",chr,".rds",sep=""))
saveRDS(ld, file = paste("data/corr/ld_",chr,".rds",sep=""))
```


```