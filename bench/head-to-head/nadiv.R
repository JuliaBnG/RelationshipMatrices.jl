# nadiv: F and A-inverse by makeAinv (columns ID, Dam, Sire).
#   Rscript nadiv.R PEDFILE   (writes nadiv_F.txt)
suppressMessages({library(nadiv); library(data.table)})
m <- as.matrix(fread(commandArgs(TRUE)[1], header = FALSE))
np <- data.frame(id = m[,1], dam = ifelse(m[,3] == 0, NA, m[,3]), sire = ifelse(m[,2] == 0, NA, m[,2]))
cat("nadiv", format(packageVersion("nadiv")), "\n")
t <- system.time(na <- makeAinv(np)); cat(sprintf("makeAinv %.2f s\n", t[["elapsed"]]))
fwrite(data.table(id = np$id, F = na$f), "nadiv_F.txt", sep = " ")
