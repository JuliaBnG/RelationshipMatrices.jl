# visPedigree: F, A-inverse, and A22 of the youngest n2 animals by A x X with
# indicator columns in blocks of `bs` (keeps only the rows of the n2 animals;
# one call with all columns needs 2 x 8 x N x n2 bytes).
#   Rscript vispedigree.R PEDFILE N2 BS   (writes vis_F.txt, vis_A22.bin)
suppressMessages({library(visPedigree); library(data.table)})
a <- commandArgs(TRUE); n2 <- as.integer(a[2]); bs <- as.integer(a[3])
m <- as.matrix(fread(a[1], header = FALSE)); N <- nrow(m)
ped <- data.frame(ind = m[,1], sire = ifelse(m[,2] == 0, NA, m[,2]), dam = ifelse(m[,3] == 0, NA, m[,3]))
tm <- function(lab, expr) { invisible(gc()); t <- system.time(v <- expr)
  cat(sprintf("%-32s %8.2f s\n", lab, t[["elapsed"]])); flush.console(); invisible(v) }
cat("visPedigree", format(packageVersion("visPedigree")), "\n")
tp <- tm("tidyped", tidyped(ped))
f <- tm("pedmat f", pedmat(tp, method = "f"))
fwrite(data.table(id = tp$Ind, F = as.numeric(f)), "vis_F.txt", sep = " ")
ai <- tm("pedmat Ainv", pedmat(tp, method = "Ainv"))
rm(ai); invisible(gc())
ids <- (N - n2 + 1):N; pos <- match(as.character(ids), as.character(tp$Ind))
A22 <- matrix(0, n2, n2)
invisible(tm(sprintf("pedprod A22 %d, blocks of %d", n2, bs), for (b in seq(1, n2, by = bs)) {
  cols <- b:min(b + bs - 1, n2)
  X <- matrix(0, nrow(tp), length(cols)); X[cbind(pos[cols], seq_along(cols))] <- 1
  A22[, cols] <- pedprod(tp, X, "A")[pos, ]
  rm(X); invisible(gc(FALSE))
}))
writeBin(as.vector(A22), "vis_A22.bin", size = 8)
