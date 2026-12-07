#' @importFrom magrittr %>%
magrittr::`%>%`


#' Calculate Segment Mean Adjusted by Scale Factor
#'
#' @param Segcov Numeric. The observed segment coverage.
#' @param max_L_mu Numeric. The scale factor (mu).
#' @param gender Character. "male" or "female".
#' @param Chromosome Character. Chromosome name (e.g., "1", "X", "Y").
#'
#' @return Numeric. The adjusted segment mean (log2 ratio).
#'
#' @examples
#' CalSM(Segcov = 150, max_L_mu = 1, gender = "female", Chromosome = "1")
#' @noRd
CalSM <- function(Segcov, max_L_mu, gender, Chromosome) {
  diploid_cov <- 100 * max_L_mu
  uniploid_cov <- 50 * max_L_mu
  if (!is.na(Segcov)) {
    if (gender == "male" & Chromosome %in% c("X", "Y")) {
      Segment_Mean <- log2(Segcov / uniploid_cov)
    } else {
      Segment_Mean <- log2(Segcov / diploid_cov)
    }
  } else {
    Segment_Mean <- NA
  }
  return(Segment_Mean)
}


#' Correct CNF and MAF According to Purity
#'
#' @param chromosome Character. Chromosome name.
#' @param cov_segmentmean Numeric. Segment mean (log2 ratio).
#' @param MAF_observe Numeric. Observed minor allele frequency.
#' @param gender Character. "male" or "female".
#' @param purity Numeric. Tumor purity (fraction between 0 and 1).
#'
#' @return A list with \code{CNF_correct} and \code{MAF_correct}.
#'
#' @noRd
CorrectPurity <- function(chromosome, cov_segmentmean, MAF_observe, gender, purity) {
  if (gender == "male" & chromosome %in% c("X", "Y")) {
    CNF_observe = 2^cov_segmentmean
    CNF_tumor = (CNF_observe - 1 + purity) / purity
    MAF_tumor = MAF_observe / purity
    MAF_tumor = ifelse(MAF_tumor > 0.5, 0.5, MAF_tumor)
    MAF_tumor = ifelse(MAF_tumor < 0, 0, MAF_tumor)
  } else {
    CNF_observe = 2 * 2^cov_segmentmean
    CNF_tumor = (CNF_observe - 2 + 2 * purity) / purity
    MAF_tumor = (MAF_observe - 0.5 + 0.5 * purity) / purity
    MAF_tumor = ifelse(MAF_tumor > 0.5, 0.5, MAF_tumor)
    MAF_tumor = ifelse(MAF_tumor < 0, 0, MAF_tumor)
  }
  if (CNF_tumor < 0) { CNF_tumor <- 0 }
  correct = list(
    CNF_correct = CNF_tumor,
    MAF_correct = MAF_tumor
  )
  return(correct)
}

#' Assign Copy Number Call Without Model
#'
#' Assigns a copy number call ("GAIN", "LOSS", "REF", "GAINLOH", or "CNLOH") to a segment based on corrected copy number fraction (CNF), minor allele frequency (MAF), and probe characteristics, using user-defined thresholds.
#'
#' @param chromosome Character. Chromosome name (e.g., "1", "X", "Y").
#' @param CNF_correct Numeric. Corrected copy number fraction (CNF).
#' @param MAF_correct Numeric. Corrected minor allele frequency (MAF).
#' @param MAF_gmm_G Integer. Number of GMM clusters (not directly used in logic, but included for compatibility).
#' @param MAF_Probes Integer. Number of probes used for MAF estimation.
#' @param MAF_gmm_weight Numeric. GMM weight (not directly used in logic, but included for compatibility).
#' @param gender Character. Sample gender ("male" or "female").
#' @param callcovcutoff Numeric. Threshold for CNF to call gain or loss (default: 0.3).
#' @param callaicutoff Numeric. Threshold for MAF to call gain with loss of heterozygosity (GAINLOH) (default: 0.3).
#' @param minsnpcallaicutoff Integer. Minimum number of SNP probes to call CNLOH (default: 10).
#' @param gender Character. Gender information "male" or "female".
#' @param gainlohminprobes Integer. Minimum number of MAF probes required to call GAINLOH (default: 10).
#' @param cnlohmafcutoff Numeric. Corrected MAF at or below which a copy-neutral segment is called CNLOH (default: 0.3).
#'
#' @return Character. Copy number call: one of "GAIN", "LOSS", "REF", "GAINLOH", or "CNLOH".
#'
#' @details
#' Calls are made according to CNF and MAF thresholds:
#' - For sex chromosomes in males, thresholds are adjusted for haploid status.
#' - "GAINLOH" is called if CNF is high and MAF is below a dynamic cutoff.
#' - "CNLOH" is called if MAF is low and probe count meets the minimum threshold.
#'
#' @examples
#' CallwoModel("1", CNF_correct = 2.8, MAF_correct = 0.1, MAF_gmm_G = 2, MAF_Probes = 15, MAF_gmm_weight = 0.5, gender = "female")
#'
#' @noRd
CallwoModel <- function(chromosome, CNF_correct, MAF_correct, MAF_gmm_G, MAF_Probes, MAF_gmm_weight, callcovcutoff = 0.3, callaicutoff = 0.3, minsnpcallaicutoff = 10, gender,
                        gainlohminprobes = 10, cnlohmafcutoff = 0.3 ) {
  if ( gender == "male" && chromosome %in% c("X", "Y")) {
    if (CNF_correct >= (1 + callcovcutoff)) {
      Call <- "GAIN"
    } else if (CNF_correct < (1 - callcovcutoff)) {
      Call <- "LOSS"
    } else {
      Call <- "REF"
    }
  } else {
    if (CNF_correct >= (2 + callcovcutoff)) {
      MAF_expected <- 1 / ceiling(CNF_correct)
      gainlohcutoff <- MAF_expected - callaicutoff
      gainlohcutoff <- ifelse(gainlohcutoff < 0.1, 0.1, gainlohcutoff)
      if (MAF_correct <= gainlohcutoff && MAF_Probes >= gainlohminprobes) {
        Call <- "GAINLOH"
      } else {
        Call <- "GAIN"
      }
    } else if (CNF_correct < (2 - callcovcutoff)) {
      Call <- "LOSS"
    } else {
      if (MAF_correct <= cnlohmafcutoff && MAF_Probes >= minsnpcallaicutoff) {
        Call <- "CNLOH"
      } else {
        Call <- "REF"
      }
    }
  }
  return(Call)
}

#' Round Copy Number to Integer Based on Call and Gender
#'
#' @param gender Character. "male" or "female".
#' @param Chrom Character. Chromosome name.
#' @param Call Character. CNV call.
#' @param CNF Numeric. Corrected CNF.
#' @param roundtol Numeric. If CNF is within this distance of an integer it is rounded to it; otherwise the call decides floor/ceiling (default: 0.3).
#'
#' @return Integer. Rounded copy number.
#'
#' @noRd
RoundCN <- function(gender, Chrom, Call, CNF, roundtol = 0.3) {
  diff_cn <- abs(round(CNF) - CNF)
  if (diff_cn < roundtol) {
    CN <- round(CNF)
  } else {
    if (Call == "LOSS") {
      CN <- floor(CNF)
    } else if (Call %in% c("GAIN", "GAINLOH")) {
      CN <- ceiling(CNF)
    } else {
      if (gender == "male" && Chrom %in% c("X", "Y")) {
        CN <- 1
      } else {
        CN <- 2
      }
    }
  }
  return(CN)
}



#' Assign Copy Number Call With Model (Major/Minor)
#'
#' @param minor Integer. Minor allele copy number.
#' @param major Integer. Major allele copy number.
#' @param CNF_correct Numeric. Corrected CNF.
#' @param Chromosome Character. Chromosome name.
#' @param gender Character. "male" or "female".
#' @param malexgain,malexloss Numeric. Haploid (male X/Y) CNF cutoffs: GAIN if CNF >= malexgain, LOSS if CNF < malexloss (defaults 1.4 / 0.6).
#' @param femalexgain,femalexloss Numeric. Female X CNF cutoffs: GAIN if CNF >= femalexgain, LOSS if CNF <= femalexloss (defaults 2.4 / 1.6).
#' @param nomodelgain,nomodelloss Numeric. CNF cutoffs used when major/minor are unavailable: GAIN if CNF >= nomodelgain, LOSS if CNF < nomodelloss (defaults 2.3 / 1.7).
#'
#' @return Character. Copy number call: "GAIN", "LOSS", "REF", "GAINLOH", or "CNLOH".
#'
#' @export
CallWTModel <- function(minor, major, CNF_correct, Chromosome, gender,
                        malexgain = 1.4, malexloss = 0.6,
                        femalexgain = 2.4, femalexloss = 1.6,
                        nomodelgain = 2.3, nomodelloss = 1.7) {
  if (gender == "male" & Chromosome %in% c("X", "Y")) {
    if (CNF_correct >= malexgain) {
      Call <- "GAIN"
    } else if (CNF_correct < malexloss) {
      Call <- "LOSS"
    } else {
      Call <- "REF"
    }
  } else if (gender == "female" & Chromosome == "X") {
    if (CNF_correct >= femalexgain) {
      Call <- "GAIN"
    } else if (CNF_correct <= femalexloss) {
      Call <- "LOSS"
    } else {
      Call <- "REF"
    }
  } else {
    if (!is.na(minor) & !is.na(major)) {
      if (minor + major == 2) {
        if (major == minor) {
          Call <- "REF"
        } else if (major > minor) {
          Call <- "CNLOH"
        }
      } else if (minor + major > 2) {
        if (major - minor >= 2) {
          Call <- "GAINLOH"
        } else {
          Call <- "GAIN"
        }
      } else if (minor + major < 2) {
        Call <- "LOSS"
      }
    } else {
      if (CNF_correct >= nomodelgain) {
        Call <- "GAIN"
      } else if (CNF_correct < nomodelloss) {
        Call <- "LOSS"
      } else {
        Call <- "REF"
      }
    }
  }
  return(Call)
}


#' Thresholds Used When Refining Model-Based Calls
#'
#' Collects the heuristic cutoffs used by the call refinement steps
#' (\code{RefineCalls}, \code{RefineCallsSecond}, \code{CallWTModel}, \code{RoundCN}).
#' All defaults reproduce the behaviour of XploR 0.1.0. Pass the result (or a list with
#' the same names) as \code{callthresholds} to \code{\link{RunModelLikelihood}} or \code{\link{RerunCNV}}.
#'
#' @param malexgain,malexloss Haploid (male X/Y) CNF cutoffs for GAIN (>=) and LOSS (<). Defaults 1.4, 0.6.
#' @param femalexgain,femalexloss Female X CNF cutoffs for GAIN (>=) and LOSS (<=). Defaults 2.4, 1.6.
#' @param nomodelgain,nomodelloss CNF cutoffs for GAIN (>=) and LOSS (<) when allele-specific copy number is unavailable. Defaults 2.3, 1.7.
#' @param roundtol Distance to an integer within which CNF is rounded to that integer. Default 0.3.
#' @param badcovdiff Minimum |CNF - CN| for a call with ccf <= \code{badccf} (or ccf == 1) to be re-evaluated against coverage. Default 0.6.
#' @param badccf CCF upper bound used together with \code{badcovdiff}. Default 0.8.
#' @param subclonalmaf Maximum MAF for a diploid REF call to be considered a possible missed subclonal event. Default 0.44.
#' @param subclonalcovdiff Minimum |CNF - CN| for that possible missed subclonal event. Default 0.3.
#' @param roughmaf Re-evaluation is skipped when the rounded CNF is 2 and MAF <= this value. Default 0.46.
#' @param cnlohmaf Maximum MAF for a diploid REF call to be converted to CNLOH. Default 0.42.
#' @param cnlohcnfmin,cnlohcnfmax CNF window within which a diploid REF call can be converted to CNLOH. Defaults 1.7, 2.3.
#' @param cnmixdiff Minimum |ccf_COV - ccf_MAF| for an odd CN segment to be flagged "CN_Mix". Default 0.3.
#'
#' @return A named list of thresholds.
#' @export
CallThresholds <- function(malexgain = 1.4, malexloss = 0.6,
                           femalexgain = 2.4, femalexloss = 1.6,
                           nomodelgain = 2.3, nomodelloss = 1.7,
                           roundtol = 0.3,
                           badcovdiff = 0.6, badccf = 0.8,
                           subclonalmaf = 0.44, subclonalcovdiff = 0.3,
                           roughmaf = 0.46,
                           cnlohmaf = 0.42, cnlohcnfmin = 1.7, cnlohcnfmax = 2.3,
                           cnmixdiff = 0.3) {
  list(malexgain = malexgain, malexloss = malexloss,
       femalexgain = femalexgain, femalexloss = femalexloss,
       nomodelgain = nomodelgain, nomodelloss = nomodelloss,
       roundtol = roundtol,
       badcovdiff = badcovdiff, badccf = badccf,
       subclonalmaf = subclonalmaf, subclonalcovdiff = subclonalcovdiff,
       roughmaf = roughmaf,
       cnlohmaf = cnlohmaf, cnlohcnfmin = cnlohcnfmin, cnlohcnfmax = cnlohcnfmax,
       cnmixdiff = cnmixdiff)
}

# Fill missing fields of a user-supplied threshold list with defaults (internal)
FillThresholds <- function(callthresholds) {
  d <- CallThresholds()
  if (is.null(callthresholds)) return(d)
  d[names(callthresholds)] <- callthresholds
  d
}
