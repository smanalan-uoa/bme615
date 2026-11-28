# Off-target benchmark: MIT, CFD, CCTop
# ------------------------------------------------------------
# What  : Scores validated vs non-validated off-target sites and
#         compares the three methods by ROC AUC, stratified by
#         mismatch number, position, and identity
# Input : data/raw/original_crispor_guide_mapping.csv
# Output: data/derived/AUC_comparison.csv, mismatch_number.csv,
#         mismatch_position.csv, mismatch_identity.csv,
#         paired_scores.csv, AUC_comparison.pdf
# ============================================================
# rm(list = ls())

if (!requireNamespace("BiocManager", quietly=TRUE)) install.packages("BiocManager")
if (!requireNamespace("crisprScore", quietly=TRUE)) BiocManager::install("crisprScore", ask=FALSE, update=FALSE)
library(crisprScore)
# CRISPR OFF-TARGET BENCHMARK: MIT, CFD, AND CCTop
# References: Haeussler (2016), Hsu (2013), Doench (2016), Stemmer (2015)

# ------------------------------------------------------------
# STEP 1. LOAD EXPERIMENTAL DATA
# ------------------------------------------------------------

# Guide RNA sequences, off-target DNA sequences, and experimental validation results (1 = cutting detected, 0 = not confirmed)
d <- read.csv("data/raw/original_crispor_guide_mapping.csv")
# Keep only sites with one documented guide and remove duplicates
x <- unique(d[d$guides_for_target == 1, c("otSeq", "guideSeq", "wasValidated")])

# ------------------------------------------------------------
# STEP 2. DEFINE AND CALCULATE OFF-TARGET SCORES
# ------------------------------------------------------------

# A. DEFINE SCORING METHODS

# Splits DNA sequences into individual nucleotides so R can compare all 20 positions
bases <- function(s) strsplit(substr(toupper(s), 1, 20), "")[[1]]
# Defines how to find mismatch positions between one guide and one off-target DNA sequence
mismatch <- function(g,t) which(bases(g) != bases(t))
# Applies the mismatch function to all guide-off-target pairs and stores their mismatch positions in p
p <- mapply(mismatch, x$guideSeq, x$otSeq, SIMPLIFY=FALSE)

# MIT mismatch penalty weights from Hsu et al. (2013), derived from experimental; penalties generally increase toward the PAM
w <- c(0,0,.014,0,0,.395,.317,0,.389,.079,.445,.508,.613,.851,.732,.828,.615,.804,.685,.583)
# MIT scoring formula from Hsu et al. (2013), based on mismatch position, number, and spacing
MIT <- function(p) {
  # Counts the number of mismatches in the guide-off-target pair
  n <- length(p)
  # Assigns a score of 100 if there are no mismatches
  if(n == 0) return(100)
  # Assigns spacing =1 (no spacing penalty) if there is only one mismatch
  spacing <- if(n == 1) 1 else
    # Calculates the spacing penalty based on the average distance between mismatches
    1/(4*(19-mean(diff(p)))/19+1)
  # Calculates the final MIT score using position penalties, spacing, and mismatch count
  100*prod(1-w[p])*spacing/n^2
}

# CCTop scoring formula from Stemmer et al. (2015), using position-based mismatch penalties (no spacing penalty / nucleotide)
CCTop <- function(p) {
  score <- -sum(1.2^p)
  return(score)
}

# Takes each guide sequence from the dataset, converts it to uppercase, and extracts its first 20 nucleotides
g <- substr(toupper(x$guideSeq), 1, 20)
# Takes each off-target DNA sequence from the dataset, converts it to uppercase, and extracts its first 20 nucleotides
t <- substr(toupper(x$otSeq), 1, 20)
# Checks that every off-target sequence contains exactly 23 nucleotides (20-nt target + 3-nt PAM); stops the code if any sequence does not
stopifnot(all(nchar(x$otSeq) == 23))
# Extracts nucleotides 21-23 from each off-target sequence, representing its PAM
pam <- substr(toupper(x$otSeq), 21, 23)
# Creates a function named CFD that accepts three inputs: g, t, PAM
CFD <- function(g, t, pam) {
  # Calls the getCFDScores function from the crisprScore R package to calculate CFD scores using experimentally derived mismatch and PAM weights
  # Extracts the calculated CFD score for the current guide–off-target pair
  score <- crisprScore::getCFDScores(
    spacers = g, protospacers = t, pams = pam
  )$score[1]
  # Converts the extracted score to a numeric value and returns it as the final CFD score
  return(as.numeric(score))
}

# B. CALCULATE SCORES

# Applies the MIT function to each pair, and stores all scores in the MIT column
x$MIT <- vapply(p, MIT, numeric(1))
# Applies the CCTop function to each pair,and stores all scores in the CCTop column
x$CCTop <- vapply(p, CCTop, numeric(1))
# Applies CFD to each guide, off-target, and PAM combination, storing one score per pair in x$CFD
x$CFD <- mapply(CFD, g, t, pam)

# ------------------------------------------------------------
# STEP 3. BENCHMARK SCORING METHODS USING ROC AUC
# ------------------------------------------------------------

# Defines a function to evaluate how well predicted scores distinguish validated (1) from label-0 sites
AUC <- function(score, active) {
  # Identifies sites labeled 1 in the experimental dataset
  pos <- active == 1
  # Counts the number of validated positive sites
  n1 <- sum(pos)
  # Counts the number of label-0 sites
  n0 <- sum(!pos)
  # Returns NA if either class is absent
  if(n1 == 0 || n0 == 0) return(NA_real_)
  # Calculates ROC AUC using the Mann–Whitney rank formula. AUC: how well each method distinguishes the two groups
  (sum(rank(score)[pos]) - n1*(n1+1)/2)/(n1*n0)
}

# Lists the three scoring methods being compared
models <- c("MIT", "CFD", "CCTop")
# Creates a summary table comparing the three methods
comparison <- data.frame(
  # Adds a column containing the scoring method names
  Model = models,
  # Adds the total number of guide–off-target pairs evaluated
  Sites = nrow(x),
  # Loops through MIT, CFD, and CCTop, calculates each method's ROC AUC using its scores and experimental labels, and adds the results to the AUC column
  AUC = sapply(models, function(m) AUC(x[[m]], x$wasValidated))
)
# Displays the completed benchmarking table in the R console
print(comparison)

# ------------------------------------------------------------
# STEP 4. MISMATCH NUMBER
# ------------------------------------------------------------

# Counts the number of mismatches for each guide–off-target pair
x$count <- lengths(p)

# Ranks each method's scores and divides by the total number of sites to normalize ranks between 0 and 1
r <- lapply(models, function(m) rank(x[[m]])/nrow(x))

# Calculates the absolute difference between MIT and CFD normalized ranks for each site
x$MIT_CFD <- abs(r[[1]]-r[[2]])
# Calculates the absolute difference between MIT and CCTop normalized ranks for each site
x$MIT_CCTop <- abs(r[[1]]-r[[3]])
# Calculates the absolute difference between CFD and CCTop normalized ranks for each site
x$CFD_CCTop <- abs(r[[2]]-r[[3]])

# Defines a function to summarize a selected group of sites
summarize_sites <- function(ids) {
  # Selects the rows corresponding to the sites in the group
  z <- x[ids,]
  # Checks that the group contains at least 5 validated (1) and 5 label-0 sites
  enough <- sum(z$wasValidated) >= 5 && sum(z$wasValidated == 0) >= 5
 
  # Creates a summary table for the selected group
  data.frame(
    # Counts the total number of sites in the group
    Sites=nrow(z),
    # Counts the experimentally validated sites (1)
    Validated=sum(z$wasValidated),
    # Calculates MIT AUC if both groups have at least 5 sites; otherwise returns NA
    MIT_AUC=if(enough) AUC(z$MIT,z$wasValidated) else NA_real_,
    # Calculates CFD AUC if both groups have at least 5 sites; otherwise returns NA
    CFD_AUC=if(enough) AUC(z$CFD,z$wasValidated) else NA_real_,
    # Calculates CCTop AUC if both groups have at least 5 sites; otherwise returns NA
    CCTop_AUC=if(enough) AUC(z$CCTop,z$wasValidated) else NA_real_,
    # Calculates the median normalized rank difference between MIT and CFD
    MIT_CFD=median(z$MIT_CFD),
    # Calculates the median normalized rank difference between MIT and CCTop
    MIT_CCTop=median(z$MIT_CCTop),
    # Calculates the median normalized rank difference between CFD and CCTop
    CFD_CCTop=median(z$CFD_CCTop)
  )
}

# Groups site row numbers according to their number of mismatches
groups <- split(seq_len(nrow(x)), x$count)

# Creates a table comparing scoring methods across mismatch-count groups
by_count <- data.frame(
  # Adds the mismatch count identifying each group
  Mismatches=as.integer(names(groups)),
  # Summarizes each group and combines the results into rows
  do.call(rbind, lapply(groups, summarize_sites))
)

# Displays the summary table grouped by mismatch count
print(by_count)

# ------------------------------------------------------------
# STEP 5. MISMATCH POSITION AND NUCLEOTIDE IDENTITY
# ------------------------------------------------------------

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

# ------------------------------------------------------------
# STEP 6. SAVE RESULTS
# ------------------------------------------------------------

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

# ------------------------------------------------------------
# STEP 7. GENERATE FIGURES
# ------------------------------------------------------------

model_colors <- c(MIT="#597E9F", CFD="#29947F", CCTop="#BD906A")
rank_cols <- c("MIT_CFD", "MIT_CCTop", "CFD_CCTop")
rank_labels <- c("MIT vs CFD", "MIT vs CCTop", "CFD vs CCTop")
rank_colors <- c("#000000", "#597E9F", "#F28E2B")

# Open a PDF with consistent dimensions and margins.
open_figure <- function(filename) {
  pdf(file.path("data/derived", filename), width=8, height=4.5)
  par(mar=c(4.5, 5, 2, 2), las=1, bty="l")
}

# FIGURE 1. Benchmark composition by mismatch count
z <- by_count[by_count$Mismatches %in% 1:4, ]
open_figure("Figure_1_benchmark_composition.pdf")
par(mar=c(4.5, 5, 2, 5))
b <- barplot(z$Sites, names.arg=z$Mismatches, log="y",
             col=model_colors["MIT"], border=NA,
             xlab="Mismatch count", ylab="Benchmark pairs (log scale)")
bar_xlim <- par("usr")[1:2]
par(new=TRUE)
plot(as.numeric(b), z$Validated, type="o", pch=16, col="#F28E2B",
     axes=FALSE, xlab="", ylab="", xlim=bar_xlim,
     xaxs="i", ylim=c(0, max(z$Validated)*1.1))
axis(4)
mtext("Validated pairs", side=4, line=3)
legend("topleft", c("Total guide-off-target pairs", "Pairs with detected cutting"),
       col=c(model_colors["MIT"], "#F28E2B"), pch=c(15,16),
       lty=c(0,1), bty="n", cex=.8)
dev.off()

# Use mismatch-count groups 2, 3 and 4, as in Figures 3 and 4.
z <- by_count[by_count$Mismatches %in% 2:4, ]

# FIGURE 3. ROC AUC across mismatch-count groups
open_figure("Figure_3_AUC_by_count.pdf")
barplot(t(as.matrix(z[paste0(models,"_AUC")])), beside=TRUE,
        names.arg=z$Mismatches, col=model_colors[models], border=NA,
        ylim=c(0,1), xlab="Mismatch count", ylab="ROC AUC")
legend("topleft", models, fill=model_colors[models], border=NA,
       horiz=TRUE, bty="n", cex=.8)
dev.off()

# FIGURE 4. Median absolute normalized-rank differences by count
open_figure("Figure_4_rank_difference_by_count.pdf")
count_colors <- c("#4E95D0", "#F28E2B", "#59A14F")
matplot(z$Mismatches, as.matrix(z[rank_cols]), type="o", pch=16,
        lty=1, col=count_colors, xaxt="n", xlab="Mismatch count",
        ylab="Median absolute normalized-rank difference",
        ylim=c(0.05, max(z[rank_cols])*1.06))
axis(1, at=z$Mismatches)
legend("bottom", rank_labels, col=count_colors, lty=1, pch=16,
       horiz=TRUE, bty="n", cex=.75)
dev.off()

# Pool sites across mismatch counts for each position or substitution.
# Each site contributes once per feature; medians use site-level ranks.
pool_feature <- function(feature) {
  groups <- split(feature$Site, feature$Feature)
  data.frame(Feature=names(groups),
             do.call(rbind, lapply(groups, function(ids) {
               summarize_sites(unique(ids))
             })), row.names=NULL)
}

# FIGURE 5. Median absolute normalized-rank differences by position
position_summary <- pool_feature(position)
position_summary$Feature <- as.integer(position_summary$Feature)
position_summary <- position_summary[order(position_summary$Feature), ]
open_figure("Figure_5_rank_difference_by_position.pdf")
matplot(position_summary$Feature, as.matrix(position_summary[rank_cols]),
        type="o", pch=c(16,17,15), lty=c(4,2,2), col=rank_colors,
        xaxt="n", xlab="Mismatch position (20 = PAM proximal)",
        ylab="Median absolute normalized-rank difference")
axis(1, at=1:20, cex.axis=.8)
legend("top", rank_labels, col=rank_colors, lty=c(4,2,2),
       pch=c(16,17,15), horiz=TRUE, bty="n", cex=.75, xpd=NA,
       inset=c(0,-.09))
dev.off()

# FIGURE 6. Median absolute normalized-rank differences by identity
identity_summary <- pool_feature(identity)
identity_summary <- identity_summary[order(identity_summary$Feature), ]
open_figure("Figure_6_rank_difference_by_identity.pdf")
par(mar=c(5.5,5,2,2))
barplot(t(as.matrix(identity_summary[rank_cols])), beside=TRUE,
        names.arg=identity_summary$Feature, col=rank_colors, border=NA,
        las=2, cex.names=.8, ylim=c(0, max(identity_summary[rank_cols])*1.25),
        ylab="Median absolute normalized-rank difference")
legend("top", rank_labels, fill=rank_colors, border=NA,
       horiz=TRUE, bty="n", cex=.75)
dev.off()
