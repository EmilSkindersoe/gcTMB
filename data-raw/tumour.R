# Volumes of LM2-4LUC+ breast tumours in mice, from the file LM2-4LUC.txt of the Zenodo record
# https://doi.org/10.5281/zenodo.3574531 (Mastri, Tracz and Ebos, 2019, licence CC-BY 4.0), as used by
# Vaghi et al. (2020). The file has the columns ID (animal), Time (day after implantation) and
# Observation (volume in mm^3). Run from the package root: source("data-raw/tumour.R")
tum <- read.delim("data-raw/LM2-4LUC.txt")
TumourGrowth <- data.frame(ID=factor(tum$ID, levels=sort(unique(tum$ID))),
                           Day=tum$Time,
                           Volume=tum$Observation)
TumourGrowth <- TumourGrowth[order(TumourGrowth$ID, TumourGrowth$Day), ]
rownames(TumourGrowth) <- NULL
save(TumourGrowth, file="data/TumourGrowth.rda", compress="xz")
