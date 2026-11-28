# Allele-specific guide generation
# ------------------------------------------------------------
# What  : Generates candidate SpCas9 guides from variant DNA for
#         four variants, scores each against the variant and the
#         wild-type allele, and ranks by the difference
# Input : 200-bp wild-type windows, hg19 (inline; see coordinates)
# Output: data/derived/guide_comparison.csv

# # ALLELE-SPECIFIC CRISPR GUIDE ANALYSIS
# Four variants | UCSC hg19 | SpCas9 NGG

# ------------------------------------------------------------
# STEP 1. STORE WILD-TYPE DNA SEQUENCES
# ------------------------------------------------------------

# Stores the wild-type DNA sequences surrounding each of the four variants
wt <- list(
  rs2857935 = paste0(
    "GGCTCTGGCCACGGGCCAGTGTGGCGGGAGGGCAAACCCCAAGGCCACCT",
    "CGGCTCAGAGTCCACGGCCGGCTGTCGCCCCGCTCCAGGCGTCGGCGGGG",
    "GATCCTTTCCGCATGGGCCTGCGCCCGCGCTCGGCGCCCCCTCCACGGCC",
    "CCGCCCCGTCCATGGCCCCGTCCTTCATGGGCGAGCCCCTCCATGGCCCTG"),
  rs16843804 = paste0(
    "GAATGTGATCTGGTTTTGATTTTCAAGCTTGCTGACCCAATAGGTTAACC",
    "CACAAGTTTTACGAAGACCATCTCAGTCCACTTACATCAACTGCCCATGC",
    "CACGGTTAAAGAGATCATCGACTGATGTTTGGCACAGCTTCCTCCCTCTT",
    "GGGTGGGCAAGCATTTGGAAGAGAAGGCTCCTATGGGTGAGAGTGGGGCAC"),
  rs16843836 = paste0(
    "ATAAGTCTTTTCCTCTTGAGTCAGCTAGTATCCCTGGAAGGAAATTACTC",
    "ATTTTCCTGCTTGGAGGCTATAAGCTTGGCTATGTTTATCCTGCAACCGG",
    "GGACTGGAAGGGAGGGGACTGACAGTGTTGCTGGTCAGGGTGCCCTCTTA",
    "CTTTTTGTTTTCTGTGTGCATCTCACGTCTGTCCTCAGCCTATGTAAACAC"),
  APP_Swedish = paste0(
    "TTTGGCAAGACAAACAGTAGTGGAAAGAGGTAAATTATTTTACGTACCAA",
    "TTTTTGATGATGAACTTCATATCCTGAGTCATGTCGGAATTCTGCATCCA",
    "TCTTCACTTCAGAGATCTCCTCCGTCTTGATATTTGTCAACCCAGAACCT",
    "GTATTACATCATAATTAAAGTATGCAGGACAACCAATTAGTTTTACTCATAA")
)

# ------------------------------------------------------------
# STEP 2. SPECIFY REFERENCE-TO-VARIANT DNA CHANGES
# ------------------------------------------------------------

# Lists the wild-type bases followed by the variant bases for each variant
changes <- list(
  rs2857935   = c("G","C"),
  rs16843804  = c("C","T"),
  rs16843836  = c("G","A"),
  APP_Swedish = c("TC","GA")
)

# ------------------------------------------------------------
# STEP 3. PREPARE DNA SEQUENCE AND PAM CHECKING FUNCTIONS
# ------------------------------------------------------------
# These functions are defined here and used during guide generation

# Defines a function to obtain the reverse complement of a DNA sequence
rc <- function(s)
  # Complements A-T and C-G, reverses the bases, and joins them into one DNA sequence
  paste(rev(chartr("ACGT","TGCA",
                   strsplit(s,"")[[1]])),collapse="")

# Checks whether a three-base PAM is AGG, CGG, GGG, or TGG, as required for SpCas9
ngg <- function(s) grepl("^[ACGT]GG$",s)

# Defines a function to separate the first 20 nucleotides of a DNA sequence
bases <- function(s)
  # Converts the sequence to uppercase and returns its first 20 bases individually
  strsplit(substr(toupper(s),1,20),"")[[1]]

# Defines a function to compare a guide with a DNA target
mismatch <- function(g,t)
  # Returns the nucleotide positions where the guide and target have different bases
  which(bases(g)!=bases(t))

# ------------------------------------------------------------
# STEP 4. PREPARE THE THREE SCORING METHODS FUNCTIONS
# ------------------------------------------------------------

# A. MIT SCORE: Hsu et al. (2013)

# Stores the MIT mismatch penalty weights for nucleotide positions 1 through 20
w <- c(0,0,.014,0,0,.395,.317,0,.389,.079,
       .445,.508,.613,.851,.732,.828,.615,.804,.685,.583)

# Defines the MIT calculation based on mismatch positions, spacing, and number
MIT <- function(p) {
  # Counts the number of mismatches between the guide and target
  n <- length(p)
  # Returns 100 when the guide perfectly matches the target
  if(n==0) return(100)
  # Uses a spacing factor of 1 when there is only one mismatch
  spacing <- if(n==1) 1 else
    # Calculates the spacing factor using distances between consecutive mismatches
    1/(4*(19-mean(diff(p)))/19+1)
  # Calculates the MIT score using positional penalties, spacing, and mismatch count
  100*prod(1-w[p])*spacing/n^2
}

# B. CCTop SCORE: Stemmer et al. (2015)

# Defines the simplified CCTop score using mismatch positions
CCTop <- function(p) {
  # Adds position-weighted mismatch penalties and makes the result negative
  score <- -sum(1.2^p)
  # Returns the calculated CCTop score
  return(score)
  # This simplified formula does not include nucleotide-identity or spacing penalties
}

# C. CFD SCORE: Doench et al. (2016)

# Defines the CFD calculation using guide sequence, target sequence, and PAM
CFD <- function(g,t,pam)
  # Uses the crisprScore package and extracts the first CFD score as a numeric value
  as.numeric(crisprScore::getCFDScores(
    spacers=g,protospacers=t,pams=pam
  )$score[1])

# D. COMBINE THE THREE SCORING METHODS

# Defines one function that will calculate MIT, CFD, and CCTop for a guide-target comparison
score <- function(g,t,pam) {
  # Checks whether the target DNA lacks a valid NGG PAM
  if(!ngg(pam))
    # Returns missing scores when the target PAM is invalid
    return(c(MIT=NA_real_,CFD=NA_real_,CCTop=NA_real_))
 
  # Identifies the positions where the guide differs from the DNA target
  p <- mismatch(g,t)
  # Calculates and returns all three scores for the guide-target pair
  c(MIT=MIT(p),CFD=CFD(g,t,pam),CCTop=CCTop(p))
}

# ------------------------------------------------------------
# STEP 5. GENERATE GUIDES AND CALCULATE THEIR SCORES
# ------------------------------------------------------------
# For each variant, the code performs these actions in order:
# A. Construct variant DNA from wild-type DNA
# B. Examine both DNA strands
# C. Extract possible 20-base targets and three-base PAMs
# D. Keep windows where the variant has NGG
# E. Generate a guide matching the variant target
# F. Score the guide against wild-type and variant DNA
# G. Store the guide and its comparison results

# Creates an empty list to store every accepted guide and its results
out <- list()

# Begins processing each of the four genetic variants
for(v in names(wt)) {
 
  # A. CONSTRUCT THE VARIANT DNA
 
  # Retrieves the wild-type DNA sequence for the current variant
  wt_seq <- wt[[v]]
  # Retrieves the wild-type and variant nucleotide substitutions
  change <- changes[[v]]
  # Identifies the mutation position: 101 for SNPs or 101-102 for APP Swedish
  pos <- 101:(100+nchar(change[1]))
 
  # Confirms that the wild-type sequence has the expected length and original nucleotide(s)
  stopifnot(nchar(wt_seq)==200+length(pos),
            substr(wt_seq,min(pos),max(pos))==change[1])
 
  # Copies the wild-type DNA sequence to create the variant DNA
  var_seq <- wt_seq
  # Introduces the mutation by replacing the wild-type nucleotide(s)
  substr(var_seq,min(pos),max(pos)) <- change[2]
 
  # B. EXAMINE BOTH DNA STRANDS
 
  # Searches the forward and reverse DNA strands
  for(strand in c("+","-")) {
   
    # Selects wild-type DNA in the appropriate strand orientation
    wt_dna <- if(strand=="+") wt_seq else rc(wt_seq)
    # Selects variant DNA in the same strand orientation
    var_dna <- if(strand=="+") var_seq else rc(var_seq)
    # Adjusts mutation positions when examining the reverse strand
    p <- if(strand=="+") pos else nchar(wt_dna)-rev(pos)+1
   
    # C. IDENTIFY POSSIBLE TARGETS AND PAMs
   
    # Examines consecutive 23-base windows consisting of a 20-base target and three-base PAM
    for(i in seq_len(nchar(var_dna)-22)) {
     
      # Skips windows that do not overlap the mutation
      if(!any(p>=i & p<=i+22)) next
     
      # Extracts the 20-base wild-type DNA target
      wt_target <- substr(wt_dna,i,i+19)
      # Extracts the corresponding 20-base variant DNA target
      var_target <- substr(var_dna,i,i+19)
      # Extracts the three-base wild-type PAM
      wt_pam <- substr(wt_dna,i+20,i+22)
      # Extracts the corresponding three-base variant PAM
      var_pam <- substr(var_dna,i+20,i+22)
     
      # D. REQUIRE AN NGG PAM IN THE VARIANT
     
      # Rejects windows without a variant NGG PAM; the wild-type PAM may or may not be NGG
      if(!ngg(var_pam)) next
     
      # E. GENERATE THE GUIDE
     
      # Creates the guide sequence from the variant's 20-base target so the guide perfectly matches the variant
      g <- var_target
     
      # F. CALCULATE SCORES AGAINST BOTH ALLELES
     
      # Calculates MIT, CFD, and CCTop scores for the guide against wild-type DNA
      score_wt <- score(g,wt_target,wt_pam)
      # Calculates the same three scores for the guide against variant DNA
      score_var <- score(g,var_target,var_pam)
      # Identifies nucleotide mismatches between the variant-matching guide and wild-type DNA
      mp <- mismatch(g,wt_target)
     
      # G. STORE GUIDE INFORMATION AND RESULTS
     
      # Creates one results-table row for the current accepted guide
      out[[length(out)+1]] <- data.frame(
        # Records the variant identifier, DNA strand, and target-window starting position
        Variant=v, Strand=strand, Start=i,
        # Stores the DNA guide and its corresponding RNA sequence with U replacing T
        Guide=g, Guide_RNA=chartr("T","U",g),
        # Stores the wild-type and variant 20-base DNA targets
        WT_Target=wt_target, Var_Target=var_target,
        # Stores the wild-type and variant PAM sequences
        WT_PAM=wt_pam, Var_PAM=var_pam,
        # Marks TRUE if the variant has NGG but the wild-type allele lacks NGG
        PAM_Selective=!ngg(wt_pam),
        # Counts the mismatches between the guide and wild-type target
        Mismatch_Count=length(mp),
        # Records the mismatch positions separated by commas
        Mismatch_Positions=paste(mp,collapse=","),
        # Records the nucleotide changes at each mismatched position
        Mismatch_Identity=paste(
          paste0(bases(wt_target)[mp],">",bases(var_target)[mp]),
          collapse=","),
        # Stores the MIT scores against wild-type and variant DNA
        MIT_WT=score_wt["MIT"], MIT_Var=score_var["MIT"],
        # Stores the CFD scores against wild-type and variant DNA
        CFD_WT=score_wt["CFD"], CFD_Var=score_var["CFD"],
        # Stores the CCTop scores against wild-type and variant DNA
        CCTop_WT=score_wt["CCTop"], CCTop_Var=score_var["CCTop"]
      )
    }
  }
}

# ------------------------------------------------------------
# STEP 6. COMBINE ALL GENERATED GUIDES INTO ONE TABLE
# ------------------------------------------------------------

# Combines the individual candidate-guide result rows into one data frame
guides <- do.call(rbind,out)
# Resets the row numbering of the combined results table
rownames(guides) <- NULL

# ------------------------------------------------------------
# STEP 7. CALCULATE ALLELE-SPECIFIC SCORE DIFFERENCES
# AND RANK GUIDES INDEPENDENTLY USING EACH METHOD
# ------------------------------------------------------------

# Lists the three scoring methods used for independent rankings
methods <- c("MIT","CFD","CCTop")

# Repeats score-difference calculations and ranking for each method
for(m in methods) {
 
  # Creates the name of the current method's score-difference column
  d <- paste0(m,"_Difference")
  # Creates the name of the current method's ranking column
  rk <- paste0(m,"_Rank")
 
  guides[[d]] <- guides[[paste0(m,"_Var")]] -
    # Calculates variant score minus wild-type score; larger differences indicate greater predicted variant preference
    guides[[paste0(m,"_WT")]]
 
  # Creates an initially empty integer ranking column
  guides[[rk]] <- NA_integer_
 
  # Ranks guides separately within each genetic variant
  for(v in unique(guides$Variant)) {
   
    # Selects guides belonging to the current variant that have valid score differences
    ix <- which(guides$Variant==v &
                  !is.na(guides[[d]]))
   
    # Assigns rank 1 to the largest score difference, with tied guides receiving the same minimum rank
    guides[[rk]][ix] <- rank(
      -guides[[d]][ix],ties.method="min"
    )
  }
}

# ------------------------------------------------------------
# STEP 8. COMPARE HOW THE THREE METHODS RANK GUIDES
# ------------------------------------------------------------

# A. CALCULATE RANK DISAGREEMENT FOR EACH GUIDE

# Identifies the three ranking columns used in method comparisons
rank_cols <- paste0(methods,"_Rank")

# Subtracts each guide's lowest rank from its highest rank to measure disagreement among the methods
guides$Rank_Disagreement <- apply(
  guides[rank_cols],1,
  function(x) if(all(is.na(x))) NA_real_ else
    max(x,na.rm=TRUE)-min(x,na.rm=TRUE)
)

# B. CALCULATE SPEARMAN CORRELATIONS BETWEEN METHODS

agreement <- do.call(rbind,lapply(
  # Separates guides by genetic variant so rankings are compared within each variant
  split(guides,guides$Variant),
  function(x) {
   
    # Creates MIT-CFD, MIT-CCTop, and CFD-CCTop method pairs
    pairs <- combn(methods,2,simplify=FALSE)
   
    sapply(pairs,function(p) {
     
      # Retrieves guide rankings from the first method in the pair
      a <- x[[paste0(p[1],"_Rank")]]
      # Retrieves guide rankings from the second method in the pair
      b <- x[[paste0(p[2],"_Rank")]]
      # Keeps only guides with available rankings from both methods
      ok <- complete.cases(a,b)
     
      # Returns NA when too few valid or distinct rankings exist for correlation
      if(sum(ok)<3 || length(unique(a[ok]))<2 ||
         length(unique(b[ok]))<2) return(NA_real_)
     
      # Calculates Spearman correlation to measure agreement between the two ranking methods
      cor(a[ok],b[ok],method="spearman")
    })
  }
))

# Labels the three pairwise method-correlation columns
colnames(agreement) <- c("MIT_CFD","MIT_CCTop","CFD_CCTop")

# ------------------------------------------------------------
# STEP 9. SORT AND DISPLAY THE ANALYSIS RESULTS
# ------------------------------------------------------------

# Sorts the guides by variant and CFD rank, placing missing ranks last
guides <- guides[order(guides$Variant,
                       guides$CFD_Rank,na.last=TRUE),]
# Resets row numbering after sorting
rownames(guides) <- NULL

# A. NUMBER OF GUIDES GENERATED FOR EACH VARIANT

# Prints the heading for candidate-guide counts
cat("\nCANDIDATES PER VARIANT:\n")
# Displays the number of accepted guides for each genetic variant
print(table(guides$Variant))

# B. AGREEMENT BETWEEN SCORING METHODS

# Prints the heading for Spearman ranking correlations
cat("\nRANKING AGREEMENT (SPEARMAN):\n")
# Displays the correlations rounded to three decimal places
print(round(agreement,3))

# C. TOP-RANKED GUIDES UNDER EACH METHOD

# Prints the heading for top-ranked candidate guides
cat("\nTOP GUIDES UNDER EACH METHOD:\n")

# Displays the highest-ranked guides for each scoring method
for(m in methods) {
  # Prints the current scoring method's name
  cat("\n",m,"\n")
 
  ix <- !is.na(guides[[paste0(m,"_Rank")]]) &
    # Identifies all guides ranked first under the current method
    guides[[paste0(m,"_Rank")]]==1
 
  # Displays the top guides and their variant-minus-wild-type score differences
  print(guides[ix,c("Variant","Guide",
                    paste0(m,"_Difference"))],
        row.names=FALSE)
}

# D. GUIDES WITH THE GREATEST RANKING DISAGREEMENT

# Prints the heading for guides ranked differently by the three methods
cat("\nLARGEST RANKING DISAGREEMENTS:\n")

# Orders guides from greatest to smallest ranking disagreement
ix <- order(-guides$Rank_Disagreement,na.last=TRUE)

# Displays up to ten guides with the largest differences among their MIT, CFD, and CCTop ranks
print(head(guides[ix,c(
  "Variant","Guide","Mismatch_Positions",
  "Mismatch_Identity",rank_cols,"Rank_Disagreement"
)],10),row.names=FALSE)

# E. GUIDES WITH VARIANT-SPECIFIC NGG PAMs

# Prints the heading for guides with an NGG PAM in variant DNA but not wild-type DNA
cat("\nPAM-SELECTIVE VARIANT GUIDES:\n")

# Displays any PAM-selective guides and their wild-type and variant PAM sequences
print(guides[guides$PAM_Selective,
             c("Variant","Guide","WT_PAM","Var_PAM")],
      row.names=FALSE)

# ------------------------------------------------------------
# STEP 10. EXPORT THE COMPLETE RESULTS TO ONE CSV
# ------------------------------------------------------------

# Output folder inside the repository; run this script from the repo root
folder <- "data/derived"

# Creates the output folder if it does not already exist
dir.create(folder,recursive=TRUE,showWarnings=FALSE)

# Saves all guide sequences, PAMs, mismatch details, scores, score differences, and rankings in one CSV
write.csv(guides,
          file.path(folder,"guide_comparison.csv"),
          row.names=FALSE)

# Prints the complete path to the saved CSV file
cat("\nSaved:",file.path(folder,"guide_comparison.csv"),"\n")
# Opens the output folder in Windows File Explorer
if(.Platform$OS.type=="windows") shell.exec(normalizePath(folder))
# ------------------------------------------------------------
# STEP 11. GENERATE FIGURES
# ------------------------------------------------------------

if (!requireNamespace("ggplot2", quietly=TRUE)) install.packages("ggplot2")
library(ggplot2)

# ------------------------------------------------------------
# FIGURE 8. CANDIDATE GUIDE RANKINGS BY SCORING METHOD
# ------------------------------------------------------------

# Specifies the order of the four variants
v <- c("rs2857935", "rs16843804",
       "rs16843836", "APP_Swedish")

# Organizes guides by variant and CFD rank
d <- guides[order(match(guides$Variant, v),
                  guides$CFD_Rank), ]

d$Variant <- factor(d$Variant, levels=v)

# Creates labels containing mismatch positions, nucleotide changes,
# and ranking disagreement
d$Label <- paste0(
  "p", d$Mismatch_Positions, " ",
  gsub(">", "\u2192", d$Mismatch_Identity, fixed=TRUE),
  " | D=", d$Rank_Disagreement
)

# Assigns a unique row number to each candidate guide
d$Row <- seq_len(nrow(d))

# Prepares plotting data for the three scoring methods
x <- data.frame(
  Variant=rep(d$Variant, 3),
  Row=rep(d$Row, 3),
  Method=rep(c("MIT","CFD","CCTop"), each=nrow(d)),
  Rank=c(d$MIT_Rank, d$CFD_Rank, d$CCTop_Rank)
)

# Specifies the order of scoring methods and guide rows
x$Method <- factor(x$Method, levels=c("MIT","CFD","CCTop"))
x$Row <- factor(x$Row, levels=rev(d$Row))

# Creates the candidate guide ranking heatmap
p <- ggplot(x, aes(Method, Row, fill=Rank)) +
 
  geom_tile(colour="white", linewidth=0.6) +
 
  geom_text(aes(label=Rank, colour=Rank<=3),
            fontface="bold", size=4, show.legend=FALSE) +
 
  scale_colour_manual(values=c("black","white")) +
 
  scale_fill_gradientn(
    colours=c("#10265E","#3367A3","#79BBD0","#FFF5C2"),
    limits=c(1,8), breaks=1:8, name="Rank"
  ) +
 
  scale_y_discrete(
    labels=setNames(d$Label,d$Row),
    drop=TRUE
  ) +
 
  facet_wrap(~Variant, ncol=1, scales="free_y",
             strip.position="top") +
 
  labs(
    title="Candidate guide rankings by scoring method",
    x=NULL, y=NULL,
    caption="Rank 1 = greatest predicted allele discrimination"
  ) +
 
  theme_minimal(base_size=12) +
 
  theme(
    panel.grid=element_blank(),
    panel.spacing.y=grid::unit(0.5,"cm"),
    strip.background=element_blank(),
    strip.text=element_text(face="bold", size=12, colour="black"),
    axis.text.y=element_text(size=9, colour="black"),
    axis.text.x=element_text(size=11, face="bold", colour="black"),
    axis.ticks=element_blank(),
    plot.title=element_text(hjust=0.5, face="bold"),
    plot.caption=element_text(hjust=0.5),
    plot.background=element_rect(fill="white", colour=NA),
    legend.position="right"
  )

# Saves Figure 8 in PNG and PDF formats
ggsave(file.path(folder, "Guide_Rankings_4_Blocks_Final.png"),
       p, width=10, height=11, dpi=300, bg="white")

ggsave(file.path(folder, "Guide_Rankings_4_Blocks_Final.pdf"),
       p, width=10, height=11, bg="white")

cat("Saved in:", folder, "\n")


# ------------------------------------------------------------
# FIGURE 9. SPEARMAN RANK CORRELATION HEATMAP
# ------------------------------------------------------------

# Checks that the Spearman correlation matrix exists
stopifnot(exists("agreement"))

# Specifies the order of the four variants
variants <- c("rs2857935", "rs16843836",
              "rs16843804", "APP_Swedish")

# Extracts the Spearman correlations calculated in Step 8
a <- agreement[variants,
               c("CFD_CCTop", "MIT_CCTop", "MIT_CFD")]

# Converts the correlation matrix into plotting data
d <- as.data.frame(as.table(a))

names(d) <- c("Variant", "Comparison", "Rho")

# Specifies the order of variants and pairwise method comparisons
d$Variant <- factor(d$Variant, levels=rev(variants))

d$Comparison <- factor(
  d$Comparison,
  levels=c("CFD_CCTop", "MIT_CCTop", "MIT_CFD"),
  labels=c("CFD / CCTop", "MIT / CCTop", "MIT / CFD")
)

# Creates the Spearman rank correlation heatmap
p <- ggplot(d, aes(Comparison, Variant, fill=Rho)) +
 
  geom_tile(color="white", linewidth=0.7) +
 
  geom_text(
    aes(label=ifelse(is.na(Rho), "NA",
                     sprintf("%.3f", Rho))),
    size=4, colour="black"
  ) +
 
  scale_fill_gradient2(
    low="#4169C8",
    mid="white",
    high="#C91432",
    midpoint=0,
    limits=c(-1,1),
    breaks=c(-1,-0.5,0,0.5,1),
    na.value="white",
    name="Spearman rho"
  ) +
 
  labs(
    title="Spearman rank correlation between scoring methods",
    x=NULL, y=NULL
  ) +
 
  coord_fixed(ratio=0.8) +
 
  theme_minimal(base_size=12) +
 
  theme(
    panel.grid=element_blank(),
    axis.text.x=element_text(size=10, colour="black"),
    axis.text.y=element_text(size=10, colour="black"),
    axis.ticks=element_blank(),
    plot.title=element_text(hjust=0.5, face="bold"),
    plot.background=element_rect(fill="white", colour=NA),
    panel.background=element_rect(fill="white", colour=NA),
    legend.position="right"
  )

# Saves Figure 9 in PNG and PDF formats
ggsave(file.path(folder, "Spearman_Heatmap_Final.png"),
       p, width=8, height=5, dpi=300, bg="white")

ggsave(file.path(folder, "Spearman_Heatmap_Final.pdf"),
       p, width=8, height=5, bg="white")

cat("Spearman heatmap saved in:", folder, "\n")
