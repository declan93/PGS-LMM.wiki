### LDpred2 
We can replace the P+T step with LDpred2 https://privefl.github.io/bigsnpr/articles/LDpred2.html

As we are generating a number of association results from the same SNP set and in the ease of computational restraints we will create LOCO objects. 

```library("bigsnpr")

args = commandArgs(trailingOnly=TRUE)

fileIN <- paste(args[1],".bed",sep="")
fileRDS <- paste(args[1],".rds",sep="")
#snp_readBed(fileIN)

obj.bigSNP <- snp_attach(fileRDS)

print(str(obj.bigSNP, max.level = 2, strict.width = "cut"))

G   <- obj.bigSNP$genotypes
MAP  <- obj.bigSNP$map
FAM  <- obj.bigSNP$fam
CHR <- obj.bigSNP$map$chromosome
POS <- obj.bigSNP$map$physical.pos

NCORES <- nb_cores()

sumstats <- bigreadr::fread2(args[2])
names(sumstats) <- c("chr", "rsid", "pos", "a0", "a1","n_eff", "af", "beta", "beta_se", "p")

map <- obj.bigSNP$map[-(2:3)]
names(map) <- c("chr", "pos", "a0", "a1")
info_snp <- snp_match(sumstats, map)

MAP2 <- MAP[match(info_snp$rsid, obj.bigSNP$map$marker.ID),]

G2 <- big_copy(G,ind.col=match(info_snp$rsid, obj.bigSNP$map$marker.ID), backingfile = paste("data/LOCO_",args[3], sep=""))

snp.list <- structure(list(genotypes = G2, fam = FAM, map = MAP2), class = "bigSNP")

saveRDS(snp.list,paste("data/LOCO_",args[3],".rds", sep=""))
```