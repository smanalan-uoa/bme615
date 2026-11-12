# ============================================================
# Off-target benchmark: MIT, CFD, CCTop
# ------------------------------------------------------------
# What  : Scores validated vs non-validated off-target sites and
#         compares the three methods by ROC AUC, stratified by
#         mismatch number, position, and identity.
# Input : data/raw/original_crispor_guide_mapping.csv
# Output: data/derived/AUC_comparison.csv, mismatch_number.csv,
#         mismatch_position.csv, mismatch_identity.csv,
#         paired_scores.csv, AUC_comparison.pdf
# ------------------------------------------------------------
# rm(list = ls())


if (!requireNamespace("BiocManager", quietly=TRUE)) install.packages("BiocManager")
if (!requireNamespace("crisprScore", quietly=TRUE)) BiocManager::install("crisprScore", ask=FALSE, update=FALSE)
library(crisprScore)
# CRISPR OFF-TARGET BENCHMARK: MIT, CFD, AND CCTop
# References: Hsu (2013), Doench (2016), Stemmer (2015), Haeussler (2016).

# 1. LOAD EXPERIMENTAL DATA
d <- read.csv("data/raw/original_crispor_guide_mapping.csv") # Guide RNA sequences, off-target DNA sequences, and experimental validation results (1 = cutting detected, 0 = not confirmed).
x <- unique(d[d$guides_for_target == 1, c("otSeq", "guideSeq", "wasValidated")])# Keep only sites with one documented guide and remove duplicates.

# 2. DEFINE AND CALCULATE OFF-TARGET SCORES 
# A. DEFINE SCORING METHODS
bases <- function(s) strsplit(substr(toupper(s), 1, 20), "")[[1]] # Splits DNA sequences into individual nucleotides so R can compare all 20 positions.
mismatch <- function(g,t) which(bases(g) != bases(t)) # Defines how to find mismatch positions between one guide and one off-target DNA sequence.
p <- mapply(mismatch, x$guideSeq, x$otSeq, SIMPLIFY=FALSE) # Applies the mismatch function to all guide-off-target pairs and stores their mismatch positions in p.

w <- c(0,0,.014,0,0,.395,.317,0,.389,.079,.445,.508,.613,.851,.732,.828,.615,.804,.685,.583) # MIT mismatch penalty weights from Hsu et al. (2013), derived from experimental; penalties generally increase toward the PAM.
MIT <- function(p) { # MIT scoring formula from Hsu et al. (2013), based on mismatch position, number, and spacing.
  n <- length(p) # Counts the number of mismatches in the guide-off-target pair.
  if(n == 0) return(100) # Assigns a score of 100 if there are no mismatches.
  spacing <- if(n == 1) 1 else # Assigns spacing =1 (no spacing penalty) if there is only one mismatch.
    1/(4*(19-mean(diff(p)))/19+1) # Calculates the spacing penalty based on the average distance between mismatches.
  100*prod(1-w[p])*spacing/n^2 # Calculates the final MIT score using position penalties, spacing, and mismatch count.
}

CCTop <- function(p) {
  score <- -sum(1.2^p)
  return(score)
} # CCTop scoring formula from Stemmer et al. (2015), using position-based mismatch penalties (no spacing penalty / nucleotide)

g <- substr(toupper(x$guideSeq), 1, 20) # Takes each guide sequence from the dataset, converts it to uppercase, and extracts its first 20 nucleotides.
t <- substr(toupper(x$otSeq), 1, 20) # Takes each off-target DNA sequence from the dataset, converts it to uppercase, and extracts its first 20 nucleotides.
stopifnot(all(nchar(x$otSeq) == 23)) # Checks that every off-target sequence contains exactly 23 nucleotides (20-nt target + 3-nt PAM); stops the code if any sequence does not.
pam <- substr(toupper(x$otSeq), 21, 23) # Extracts nucleotides 21-23 from each off-target sequence, representing its PAM.
CFD <- function(g, t, pam) { # Creates a function named CFD that accepts three inputs: g, t, PAM
  score <- crisprScore::getCFDScores( # Calls the getCFDScores function from the crisprScore R package to calculate CFD scores using experimentally derived mismatch and PAM weights.
    spacers = g, protospacers = t, pams = pam 
  )$score[1] # Extracts the calculated CFD score for the current guide–off-target pair.
  return(as.numeric(score)) # Converts the extracted score to a numeric value and returns it as the final CFD score.
}

# B. CALCULATE SCORES
x$MIT <- vapply(p, MIT, numeric(1)) # Applies the MIT function to each pair, and stores all scores in the MIT column

x$CCTop <- vapply(p, CCTop, numeric(1)) # Applies the CCTop function to each pair,and stores all scores in the CCTop column

x$CFD <- mapply(CFD, g, t, pam) # Applies CFD to each guide, off-target, and PAM combination, storing one score per pair in x$CFD.

# 3. BENCHMARK SCORING METHODS USING ROC AUC
AUC <- function(score, active) { # Defines a function to evaluate how well predicted scores distinguish validated (1) from label-0 sites.
  pos <- active == 1 # Identifies sites labeled 1 in the experimental dataset.
  n1 <- sum(pos) # Counts the number of validated positive sites.
  n0 <- sum(!pos) # Counts the number of label-0 sites.
  if(n1 == 0 || n0 == 0) return(NA_real_) # Returns NA if either class is absent
  (sum(rank(score)[pos]) - n1*(n1+1)/2)/(n1*n0) # Calculates ROC AUC using the Mann–Whitney rank formula. AUC: how well each method distinguishes the two groups.
}

models <- c("MIT", "CFD", "CCTop") # Lists the three scoring methods being compared.
comparison <- data.frame( # Creates a summary table comparing the three methods.
  Model = models, # Adds a column containing the scoring method names.
  Sites = nrow(x), # Adds the total number of guide–off-target pairs evaluated.
  AUC = sapply(models, function(m) AUC(x[[m]], x$wasValidated)) # Loops through MIT, CFD, and CCTop, calculates each method's ROC AUC using its scores and experimental labels, and adds the results to the AUC column.
)
print(comparison) # Displays the completed benchmarking table in the R console.

# 4. MISMATCH NUMBER --------------------------------------------
x$count <- lengths(p) # Counts the number of mismatches for each guide–off-target pair.

r <- lapply(models, function(m) rank(x[[m]])/nrow(x)) # Ranks each method's scores and divides by the total number of sites to normalize ranks between 0 and 1.

x$MIT_CFD <- abs(r[[1]]-r[[2]]) # Calculates the absolute difference between MIT and CFD normalized ranks for each site.
x$MIT_CCTop <- abs(r[[1]]-r[[3]]) # Calculates the absolute difference between MIT and CCTop normalized ranks for each site.
x$CFD_CCTop <- abs(r[[2]]-r[[3]]) # Calculates the absolute difference between CFD and CCTop normalized ranks for each site.

summarize_sites <- function(ids) { # Defines a function to summarize a selected group of sites.
  z <- x[ids,] # Selects the rows corresponding to the sites in the group.
  enough <- sum(z$wasValidated) >= 5 && sum(z$wasValidated == 0) >= 5 # Checks that the group contains at least 5 validated (1) and 5 label-0 sites.
  
  data.frame( # Creates a summary table for the selected group.
    Sites=nrow(z), # Counts the total number of sites in the group.
    Validated=sum(z$wasValidated), # Counts the experimentally validated sites (1).
    MIT_AUC=if(enough) AUC(z$MIT,z$wasValidated) else NA_real_, # Calculates MIT AUC if both groups have at least 5 sites; otherwise returns NA.
    CFD_AUC=if(enough) AUC(z$CFD,z$wasValidated) else NA_real_, # Calculates CFD AUC if both groups have at least 5 sites; otherwise returns NA.
    CCTop_AUC=if(enough) AUC(z$CCTop,z$wasValidated) else NA_real_, # Calculates CCTop AUC if both groups have at least 5 sites; otherwise returns NA.
    MIT_CFD=median(z$MIT_CFD), # Calculates the median normalized rank difference between MIT and CFD.
    MIT_CCTop=median(z$MIT_CCTop), # Calculates the median normalized rank difference between MIT and CCTop.
    CFD_CCTop=median(z$CFD_CCTop) # Calculates the median normalized rank difference between CFD and CCTop.
  )
}

groups <- split(seq_len(nrow(x)), x$count) # Groups site row numbers according to their number of mismatches.

by_count <- data.frame( # Creates a table comparing scoring methods across mismatch-count groups.
  Mismatches=as.integer(names(groups)), # Adds the mismatch count identifying each group.
  do.call(rbind, lapply(groups, summarize_sites)) # Summarizes each group and combines the results into rows.
)

print(by_count) # Displays the summary table grouped by mismatch count.

# 5. MISMATCH POSITION AND NUCLEOTIDE IDENTITY ------------------

analyze_feature <- function(feature) {
  groups <- split(feature$Site,
                  interaction(feature$Count, feature$Feature, drop=TRUE))
  
  out <- lapply(groups, function(ids) {
    z <- feature[match(ids[1], feature$Site),]
    data.frame(Mismatches=z$Count, Feature=z$Feature,
               summarize_sites(unique(ids)))
  })
  
  do.call(rbind, out)
}

position <- do.call(rbind, lapply(seq_len(nrow(x)), function(i) {
  if(length(p[[i]]) == 0) return(NULL)
  data.frame(Site=i, Count=x$count[i],
             Feature=as.character(p[[i]]))
}))

by_position <- analyze_feature(position)

print(by_position)

identity <- do.call(rbind, lapply(seq_len(nrow(x)), function(i) {
  if(length(p[[i]]) == 0) return(NULL)
  changes <- unique(paste0(
    bases(x$guideSeq[i])[p[[i]]], ">",
    bases(x$otSeq[i])[p[[i]]]
  ))
  data.frame(Site=i, Count=x$count[i], Feature=changes)
}))

by_identity <- analyze_feature(identity)

print(by_identity)

# 6. SAVE RESULTS -----------------------------------------------

dir.create("data/derived", recursive=TRUE, showWarnings=FALSE)

write.csv(comparison, "data/derived/AUC_comparison.csv", row.names=FALSE)
write.csv(by_count, "data/derived/mismatch_number.csv", row.names=FALSE)
write.csv(by_position, "data/derived/mismatch_position.csv", row.names=FALSE)
write.csv(by_identity, "data/derived/mismatch_identity.csv", row.names=FALSE)
write.csv(x, "data/derived/paired_scores.csv", row.names=FALSE)

pdf("data/derived/AUC_comparison.pdf", width=6, height=5)

b <- barplot(comparison$AUC, names.arg=models, ylim=c(0,1),
             ylab="ROC AUC", main="Off-target discrimination")

text(b, comparison$AUC+0.04, round(comparison$AUC,3))
abline(h=0.5, lty=2)

dev.off()

if (.Platform$OS.type == "windows") shell.exec(normalizePath("data/derived"))
# ============================================================
