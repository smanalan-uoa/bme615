# ============================================================
# Allele-specific guide generation
# ------------------------------------------------------------
# What  : Generates candidate SpCas9 guides from variant DNA for
#         four variants, scores each against the variant and the
#         reference allele, and ranks by the difference.
# Input : 200-bp reference windows, hg19 (inline; see coordinates)
# Output: results/guide_comparison.csv
# ------------------------------------------------------------
# # ALLELE-SPECIFIC CRISPR GUIDE ANALYSIS
# Four variants | UCSC hg19 | SpCas9 NGG

ref <- list( # Stores the reference DNA sequences surrounding each of the four variants.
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

# STEP 2. SPECIFY REFERENCE-TO-VARIANT DNA CHANGES

changes <- list( # Lists the original reference bases followed by the alternative bases for each variant.
  rs2857935   = c("G","C"),
  rs16843804  = c("C","T"),
  rs16843836  = c("G","A"),
  APP_Swedish = c("TC","GA")
)

# STEP 3. PREPARE DNA SEQUENCE AND PAM CHECKING FUNCTIONS
# These functions are defined here and used during guide generation.

rc <- function(s) # Defines a function to obtain the reverse complement of a DNA sequence.
  paste(rev(chartr("ACGT","TGCA",
                   strsplit(s,"")[[1]])),collapse="") # Complements A-T and C-G, reverses the bases, and joins them into one DNA sequence.

ngg <- function(s) grepl("^[ACGT]GG$",s) # Checks whether a three-base PAM is AGG, CGG, GGG, or TGG, as required for SpCas9.

bases <- function(s) # Defines a function to separate the first 20 nucleotides of a DNA sequence.
  strsplit(substr(toupper(s),1,20),"")[[1]] # Converts the sequence to uppercase and returns its first 20 bases individually.

mismatch <- function(g,t) # Defines a function to compare a guide with a DNA target.
  which(bases(g)!=bases(t)) # Returns the nucleotide positions where the guide and target have different bases.

# STEP 4. PREPARE THE THREE SCORING METHODS FUNCTIONS

# A. MIT SCORE: Hsu et al. (2013)

w <- c(0,0,.014,0,0,.395,.317,0,.389,.079,
       .445,.508,.613,.851,.732,.828,.615,.804,.685,.583) # Stores the MIT mismatch penalty weights for nucleotide positions 1 through 20.

MIT <- function(p) { # Defines the MIT calculation based on mismatch positions, spacing, and number.
  n <- length(p) # Counts the number of mismatches between the guide and target.
  if(n==0) return(100) # Returns 100 when the guide perfectly matches the target.
  spacing <- if(n==1) 1 else # Uses a spacing factor of 1 when there is only one mismatch.
    1/(4*(19-mean(diff(p)))/19+1) # Calculates the spacing factor using distances between consecutive mismatches.
  100*prod(1-w[p])*spacing/n^2 # Calculates the MIT score using positional penalties, spacing, and mismatch count.
}

# B. CCTop SCORE: Stemmer et al. (2015)

CCTop <- function(p) { # Defines the simplified CCTop score using mismatch positions.
  score <- -sum(1.2^p) # Adds position-weighted mismatch penalties and makes the result negative.
  return(score) # Returns the calculated CCTop score.
} # This simplified formula does not include nucleotide-identity or spacing penalties.

# C. CFD SCORE: Doench et al. (2016)

CFD <- function(g,t,pam) # Defines the CFD calculation using guide sequence, target sequence, and PAM.
  as.numeric(crisprScore::getCFDScores(
    spacers=g,protospacers=t,pams=pam
  )$score[1]) # Uses the crisprScore package and extracts the first CFD score as a numeric value.

# D. COMBINE THE THREE SCORING METHODS

score <- function(g,t,pam) { # Defines one function that will calculate MIT, CFD, and CCTop for a guide-target comparison.
  if(!ngg(pam)) # Checks whether the target DNA lacks a valid NGG PAM.
    return(c(MIT=NA_real_,CFD=NA_real_,CCTop=NA_real_)) # Returns missing scores when the target PAM is invalid.
  
  p <- mismatch(g,t) # Identifies the positions where the guide differs from the DNA target.
  c(MIT=MIT(p),CFD=CFD(g,t,pam),CCTop=CCTop(p)) # Calculates and returns all three scores for the guide-target pair.
}

# STEP 5. GENERATE GUIDES AND CALCULATE THEIR SCORES
#
# For each variant, the code performs these actions in order:
# A. Construct variant DNA from reference DNA.
# B. Examine both DNA strands.
# C. Extract possible 20-base targets and three-base PAMs.
# D. Keep windows where the variant has NGG.
# E. Generate a guide matching the variant target.
# F. Score the guide against reference and variant DNA.
# G. Store the guide and its comparison results.

out <- list() # Creates an empty list to store every accepted guide and its results.

for(v in names(ref)) { # Begins processing each of the four genetic variants.
  
  # A. CONSTRUCT THE VARIANT DNA
  
  r0 <- ref[[v]] # Retrieves the reference DNA sequence for the current variant.
  change <- changes[[v]] # Retrieves the reference and variant nucleotide substitutions.
  pos <- 101:(100+nchar(change[1])) # Identifies the mutation position: 101 for SNPs or 101-102 for APP Swedish.
  
  stopifnot(nchar(r0)==200+length(pos),
            substr(r0,min(pos),max(pos))==change[1]) # Confirms that the reference sequence has the expected length and original nucleotide(s).
  
  a0 <- r0 # Copies the reference DNA sequence to create the variant DNA.
  substr(a0,min(pos),max(pos)) <- change[2] # Introduces the mutation by replacing the reference nucleotide(s).
  
  # B. EXAMINE BOTH DNA STRANDS
  
  for(strand in c("+","-")) { # Searches the forward and reverse DNA strands.
    
    r <- if(strand=="+") r0 else rc(r0) # Selects reference DNA in the appropriate strand orientation.
    a <- if(strand=="+") a0 else rc(a0) # Selects variant DNA in the same strand orientation.
    p <- if(strand=="+") pos else nchar(r)-rev(pos)+1 # Adjusts mutation positions when examining the reverse strand.
    
    # C. IDENTIFY POSSIBLE TARGETS AND PAMs
    
    for(i in seq_len(nchar(a)-22)) { # Examines consecutive 23-base windows consisting of a 20-base target and three-base PAM.
      
      if(!any(p>=i & p<=i+22)) next # Skips windows that do not overlap the mutation.
      
      rt <- substr(r,i,i+19) # Extracts the 20-base healthy/reference DNA target.
      at <- substr(a,i,i+19) # Extracts the corresponding 20-base variant DNA target.
      rp <- substr(r,i+20,i+22) # Extracts the three-base healthy/reference PAM.
      ap <- substr(a,i+20,i+22) # Extracts the corresponding three-base variant PAM.
      
      # D. REQUIRE AN NGG PAM IN THE VARIANT
      
      if(!ngg(ap)) next # Rejects windows without a variant NGG PAM; the reference PAM may or may not be NGG.
      
      # E. GENERATE THE GUIDE
      
      g <- at # Creates the guide sequence from the variant's 20-base target so the guide perfectly matches the variant.
      
      # F. CALCULATE SCORES AGAINST BOTH ALLELES
      
      sr <- score(g,rt,rp) # Calculates MIT, CFD, and CCTop scores for the guide against healthy/reference DNA.
      sa <- score(g,at,ap) # Calculates the same three scores for the guide against variant DNA.
      mp <- mismatch(g,rt) # Identifies nucleotide mismatches between the variant-matching guide and healthy/reference DNA.
      
      # G. STORE GUIDE INFORMATION AND RESULTS
      
      out[[length(out)+1]] <- data.frame( # Creates one results-table row for the current accepted guide.
        Variant=v, Strand=strand, Start=i, # Records the variant identifier, DNA strand, and target-window starting position.
        Guide=g, Guide_RNA=chartr("T","U",g), # Stores the DNA guide and its corresponding RNA sequence with U replacing T.
        Ref_Target=rt, Alt_Target=at, # Stores the healthy/reference and variant 20-base DNA targets.
        Ref_PAM=rp, Alt_PAM=ap, # Stores the healthy/reference and variant PAM sequences.
        PAM_Selective=!ngg(rp), # Marks TRUE if the variant has NGG but the healthy/reference allele lacks NGG.
        Mismatch_Count=length(mp), # Counts the mismatches between the guide and healthy/reference target.
        Mismatch_Positions=paste(mp,collapse=","), # Records the mismatch positions separated by commas.
        Mismatch_Identity=paste(
          paste0(bases(rt)[mp],">",bases(at)[mp]),
          collapse=","), # Records the nucleotide changes at each mismatched position.
        MIT_Ref=sr["MIT"], MIT_Alt=sa["MIT"], # Stores the MIT scores against healthy/reference and variant DNA.
        CFD_Ref=sr["CFD"], CFD_Alt=sa["CFD"], # Stores the CFD scores against healthy/reference and variant DNA.
        CCTop_Ref=sr["CCTop"], CCTop_Alt=sa["CCTop"] # Stores the CCTop scores against healthy/reference and variant DNA.
      )
    }
  }
}

# STEP 6. COMBINE ALL GENERATED GUIDES INTO ONE TABLE
guides <- do.call(rbind,out) # Combines the individual candidate-guide result rows into one data frame.
rownames(guides) <- NULL # Resets the row numbering of the combined results table.

# STEP 7. CALCULATE ALLELE-SPECIFIC SCORE DIFFERENCES
# AND RANK GUIDES INDEPENDENTLY USING EACH METHOD

methods <- c("MIT","CFD","CCTop") # Lists the three scoring methods used for independent rankings.

for(m in methods) { # Repeats score-difference calculations and ranking for each method.
  
  d <- paste0(m,"_Difference") # Creates the name of the current method's score-difference column.
  rk <- paste0(m,"_Rank") # Creates the name of the current method's ranking column.
  
  guides[[d]] <- guides[[paste0(m,"_Alt")]] -
    guides[[paste0(m,"_Ref")]] # Calculates variant score minus reference score; larger differences indicate greater predicted variant preference.
  
  guides[[rk]] <- NA_integer_ # Creates an initially empty integer ranking column.
  
  for(v in unique(guides$Variant)) { # Ranks guides separately within each genetic variant.
    
    ix <- which(guides$Variant==v &
                  !is.na(guides[[d]])) # Selects guides belonging to the current variant that have valid score differences.
    
    guides[[rk]][ix] <- rank(
      -guides[[d]][ix],ties.method="min"
    ) # Assigns rank 1 to the largest score difference, with tied guides receiving the same minimum rank.
  }
}

# STEP 8. COMPARE HOW THE THREE METHODS RANK GUIDES

# A. CALCULATE RANK DISAGREEMENT FOR EACH GUIDE

rank_cols <- paste0(methods,"_Rank") # Identifies the three ranking columns used in method comparisons.

guides$Rank_Disagreement <- apply(
  guides[rank_cols],1,
  function(x) if(all(is.na(x))) NA_real_ else
    max(x,na.rm=TRUE)-min(x,na.rm=TRUE)
) # Subtracts each guide's lowest rank from its highest rank to measure disagreement among the methods.

# B. CALCULATE SPEARMAN CORRELATIONS BETWEEN METHODS

agreement <- do.call(rbind,lapply(
  split(guides,guides$Variant), # Separates guides by genetic variant so rankings are compared within each variant.
  function(x) {
    
    pairs <- combn(methods,2,simplify=FALSE) # Creates MIT-CFD, MIT-CCTop, and CFD-CCTop method pairs.
    
    sapply(pairs,function(p) {
      
      a <- x[[paste0(p[1],"_Rank")]] # Retrieves guide rankings from the first method in the pair.
      b <- x[[paste0(p[2],"_Rank")]] # Retrieves guide rankings from the second method in the pair.
      ok <- complete.cases(a,b) # Keeps only guides with available rankings from both methods.
      
      if(sum(ok)<3 || length(unique(a[ok]))<2 ||
         length(unique(b[ok]))<2) return(NA_real_) # Returns NA when too few valid or distinct rankings exist for correlation.
      
      cor(a[ok],b[ok],method="spearman") # Calculates Spearman correlation to measure agreement between the two ranking methods.
    })
  }
))

colnames(agreement) <- c("MIT_CFD","MIT_CCTop","CFD_CCTop") # Labels the three pairwise method-correlation columns.

# STEP 9. SORT AND DISPLAY THE ANALYSIS RESULTS

guides <- guides[order(guides$Variant,
                       guides$CFD_Rank,na.last=TRUE),] # Sorts the guides by variant and CFD rank, placing missing ranks last.
rownames(guides) <- NULL # Resets row numbering after sorting.

# A. NUMBER OF GUIDES GENERATED FOR EACH VARIANT

cat("\nCANDIDATES PER VARIANT:\n") # Prints the heading for candidate-guide counts.
print(table(guides$Variant)) # Displays the number of accepted guides for each genetic variant.

# B. AGREEMENT BETWEEN SCORING METHODS

cat("\nRANKING AGREEMENT (SPEARMAN):\n") # Prints the heading for Spearman ranking correlations.
print(round(agreement,3)) # Displays the correlations rounded to three decimal places.

# C. TOP-RANKED GUIDES UNDER EACH METHOD

cat("\nTOP GUIDES UNDER EACH METHOD:\n") # Prints the heading for top-ranked candidate guides.

for(m in methods) { # Displays the highest-ranked guides for each scoring method.
  cat("\n",m,"\n") # Prints the current scoring method's name.
  
  ix <- !is.na(guides[[paste0(m,"_Rank")]]) &
    guides[[paste0(m,"_Rank")]]==1 # Identifies all guides ranked first under the current method.
  
  print(guides[ix,c("Variant","Guide",
                    paste0(m,"_Difference"))],
        row.names=FALSE) # Displays the top guides and their variant-minus-reference score differences.
}

# D. GUIDES WITH THE GREATEST RANKING DISAGREEMENT

cat("\nLARGEST RANKING DISAGREEMENTS:\n") # Prints the heading for guides ranked differently by the three methods.

ix <- order(-guides$Rank_Disagreement,na.last=TRUE) # Orders guides from greatest to smallest ranking disagreement.

print(head(guides[ix,c(
  "Variant","Guide","Mismatch_Positions",
  "Mismatch_Identity",rank_cols,"Rank_Disagreement"
)],10),row.names=FALSE) # Displays up to ten guides with the largest differences among their MIT, CFD, and CCTop ranks.

# E. GUIDES WITH VARIANT-SPECIFIC NGG PAMs

cat("\nPAM-SELECTIVE VARIANT GUIDES:\n") # Prints the heading for guides with an NGG PAM in variant DNA but not reference DNA.

print(guides[guides$PAM_Selective,
             c("Variant","Guide","Ref_PAM","Alt_PAM")],
      row.names=FALSE) # Displays any PAM-selective guides and their reference and variant PAM sequences.

# STEP 10. EXPORT THE COMPLETE RESULTS TO ONE CSV

folder <- file.path(path.expand("~"),
                    "Downloads","CRISPR_4variants") # Defines the output folder inside the user's Downloads directory.

dir.create(folder,recursive=TRUE,showWarnings=FALSE) # Creates the output folder if it does not already exist.

write.csv(guides,
          file.path(folder,"guide_comparison.csv"),
          row.names=FALSE) # Saves all guide sequences, PAMs, mismatch details, scores, score differences, and rankings in one CSV.

cat("\nSaved:",file.path(folder,"guide_comparison.csv"),"\n") # Prints the complete path to the saved CSV file.
if(.Platform$OS.type=="windows") shell.exec(folder) # Opens the output folder in Windows File Explorer.

# ============================================================
