# XploR / R/Coverage.R
# Sex-chromosome QC (chrX only; WES has too little chrY) uses raw GATK CollectReadCounts intervals.
# Runcheckgender writes a QC table; it does not assign or return sex.
# GATK PoN gender is the provided gender, or male when input is unknown.

#' Normalize chromosome names to 1..22, X, Y (strip 'chr', upper case)
#' @noRd
NormChr <- function(x) {
  x <- toupper(sub('^CHR', '', trimws(as.character(x)), ignore.case = TRUE))
  x
}

#' Read a GATK CollectReadCounts TSV (not HDF5).
#' @noRd
ReadGatkCounts <- function(cov) {
  if (is.data.frame(cov)) return(as.data.frame(cov))
  if (!is.character(cov) || length(cov) != 1L || !file.exists(cov)) {
    stop('cov must be a GATK read-count data frame or an existing TSV path.')
  }
  if (grepl('\\.(hdf5|h5)$', cov, ignore.case = TRUE)) {
    stop('HDF5 input is not supported here: export CollectReadCounts as TSV.')
  }
  con <- if (grepl('\\.gz$', cov, ignore.case = TRUE)) gzfile(cov, 'rt') else file(cov, 'rt')
  on.exit(close(con), add = TRUE)
  lines <- readLines(con, warn = FALSE)
  lines <- lines[!grepl('^\\s*@', lines) & nzchar(trimws(lines))]
  if (!length(lines)) stop('No tabular count data in file: ', cov)
  data.table::fread(text = paste(lines, collapse = '\n'), data.table = FALSE)
}

#' Relative X coverage from raw GATK read counts.
#'
#' Computes median(count / interval length) for autosomes and chrX, and returns
#' X_to_auto. chrY is not used (too few WES bins). Does not assign gender.
#' By default (par_bed = NULL) X intervals inside or near the
#' pseudoautosomal regions of GRCh37/GRCh38 are removed. A
#' par_bed (CONTIG, START, END) can be supplied for exact, build-specific PARs.
#' Heuristic interpretation of ratios should be calibrated for each WES assay.
#' @noRd
CountGenderQC <- function(cov, par_bed = NULL,
                          min_autosome_bins = 100L, min_x_bins = 10L
                          ) {
  counts <- ReadGatkCounts(cov)
  need <- c('CONTIG', 'START', 'END', 'COUNT')
  if (!all(need %in% names(counts))) {
    stop('GATK count file needs: ', paste(need, collapse = ', '))
  }
  counts$chrom <- NormChr(counts$CONTIG)
  counts$START <- suppressWarnings(as.numeric(counts$START))
  counts$END   <- suppressWarnings(as.numeric(counts$END))
  counts$COUNT <- suppressWarnings(as.numeric(counts$COUNT))
  counts <- counts[
    counts$chrom %in% c(as.character(1:22), 'X') &
      is.finite(counts$START) & is.finite(counts$END) &
      is.finite(counts$COUNT) & counts$COUNT >= 0 &
      counts$END >= counts$START, , drop = FALSE
  ]

  if (is.null(par_bed)) {
    # Default: keep only X windows outside the PARs for BOTH GRCh37 and
    # GRCh38 (slightly conservative: some true non-PAR bins are also dropped).
    keep <- counts$chrom %in% as.character(1:22) |
      (counts$chrom == 'X' & counts$START >= 2781480 & counts$END <= 154931043)
    counts <- counts[keep, , drop = FALSE]
  } else {
    if (!all(c('CONTIG', 'START', 'END') %in% names(par_bed))) {
      stop('par_bed must contain CONTIG, START and END.')
    }
    par_bed$chrom <- NormChr(par_bed$CONTIG)
    # Remove any count interval overlapping the PAR, without assuming a build.
    for (i in seq_len(nrow(par_bed))) {
      if (par_bed$chrom[i] != 'X') next
      counts <- counts[!(counts$chrom == par_bed$chrom[i] &
                           counts$START <= par_bed$END[i] &
                           counts$END >= par_bed$START[i]), , drop = FALSE]
    }
  }

  counts$rate <- counts$COUNT / (counts$END - counts$START + 1)
  ac <- counts$chrom %in% as.character(1:22)
  xc <- counts$chrom == 'X'
  med <- function(mask, minimum) {
    x <- counts$rate[mask & is.finite(counts$rate)]
    if (length(x) < minimum) return(NA_real_)
    stats::median(x)
  }
  auto <- med(ac, min_autosome_bins)
  xcov <- med(xc, min_x_bins)
  if (!is.finite(auto) || auto <= 0) {
    stop('Insufficient positive autosomal read-count coverage for X QC.')
  }
  data.frame(
    X_to_auto = if (is.finite(xcov)) xcov / auto else NA_real_,
    stringsAsFactors = FALSE
  )
}

#' Validate the original gender and derive the GATK PoN gender.
#' @noRd
NormalizeOriginalGender <- function(gender) {
  gender <- tolower(trimws(as.character(gender)))
  if (length(gender) != 1L || is.na(gender) ||
      !gender %in% c('male', 'female', 'unknown')) {
    stop("gender must be 'male', 'female', or 'unknown'.")
  }
  gender
}

#' Return the gender used to select the GATK PoN (not an inferred sex).
#' @noRd
GatkGender <- function(original_gender) {
  if (original_gender == 'unknown') 'male' else original_gender
}

#' Write a descriptive assessment, not an automatic gender assignment.
#'
#' The X/autosome ratio is a rough copy-dosage indicator (about 0.5 for one X,
#' about 1 for two X) and can be distorted by X CNVs or loss (e.g. 45,X or
#' tumor X loss), ploidy, PAR, or WES capture bias. chrY is not used.
#' @noRd
GenderQCMessage <- function(original_gender, xr,
                            x_male_max = 0.70, x_female_min = 0.80
                            ) {
  review <- 'Check the ratios and gender information.'
  if (!is.finite(xr)) {
    return(paste('Insufficient chrX coverage for interpretation.', review))
  }
  x_low <- xr <= x_male_max
  x_high <- xr >= x_female_min

  if (x_low ) {
    pattern <- 'X-low (male-like)'
  } else if (x_high ) {
    pattern <- 'X-normal (female-like)'
  } else {
    return(paste('Ambiguous chrX coverage ratio.', review))
  }

  if (original_gender == 'unknown') {
    return(paste('Original gender is unknown; ratios show',
                 paste0(pattern, ' coverage.'), review))
  }
  expected <- if (original_gender == 'male') 'X-low (male-like)' else 'X-normal (female-like)'
  if (identical(pattern, expected)) {
    paste('Ratios are consistent with the provided', original_gender, 'gender.')
  } else {
    paste('Ratios show', pattern, 'coverage but provided gender is',
          paste0(original_gender, '.'), review)
  }
}

#' Four-field, sample-level gender QC record from the count file.
#' @noRd
BuildGenderQC <- function(cov, gender, par_bed = NULL,
                          x_male_max = 0.70, x_female_min = 0.80,
                         ...) {
  original <- NormalizeOriginalGender(gender)
  ratios <- CountGenderQC(cov, par_bed = par_bed, ...)
  data.frame(
    original_gender = original,
    gatk_gender = GatkGender(original),
    X_to_auto = ratios$X_to_auto,
    gender_qc = GenderQCMessage(original, ratios$X_to_auto,
                                x_male_max, x_female_min),
    stringsAsFactors = FALSE
  )
}

#' Calculate median raw read counts in a segment.
#' cov$CONTIG must already be normalized with NormChr() (done once by the
#' caller, not per segment, to avoid repeated string processing).
#' @noRd
CalMedian <- function(chrom, start, end, cov) {
  idx <- cov$CONTIG == NormChr(chrom) &
    cov$START >= start & cov$END <= end & is.finite(cov$COUNT)
  x <- cov$COUNT[idx]
  if (!length(x)) return(NA_real_)
  stats::median(x)
}

#' Calculate segment coverage variability from denoised CR.
#' cr$CONTIG must already be normalized with NormChr() (see CovQC).
#' @noRd
CalMAD <- function(chrom, start, end, cr,
                   covminvalleydrop, covminproportion, covminpeakdiff) {
  idx <- cr$CONTIG == NormChr(chrom) &
    cr$START >= start & cr$END <= end & is.finite(cr$LOG2_COPY_RATIO)
  x <- as.numeric(cr$LOG2_COPY_RATIO[idx])
  if (!length(x)) return(list(cov_mad = NA_real_, cov_peak_count = 0L))
  v <- stats::mad(x, center = stats::median(x), constant = 1)
  if (length(x) < 2L) return(list(cov_mad = v, cov_peak_count = 1L))
  peaks <- tryCatch(find_peaks(x, min_valley_drop = covminvalleydrop),
                    error = function(e) NULL)
  if (is.null(peaks) || !nrow(peaks)) {
    return(list(cov_mad = v, cov_peak_count = 0L))
  }
  peaks <- peaks[is.finite(peaks$proportion) &
                   peaks$proportion >= covminproportion, , drop = FALSE]
  if (nrow(peaks)) peaks <- peaks[order(-peaks$proportion), , drop = FALSE]
  n <- nrow(peaks)
  if (n > 1L && abs(peaks$peak_mean[1] - peaks$peak_mean[2]) <= covminpeakdiff) {
    n <- n - 1L
  }
  list(cov_mad = v, cov_peak_count = as.integer(n))
}

#' Calculate per-segment estimated baseline count (retained for XploR downstream).
#' IMPORTANT: never use this PoN-dependent quantity to infer sex.
#' @noRd
CalbaselineCov <- function(chrom, cr, count) {
  count / (2^cr)
}

#' Segment QC only: preserve original GATK Segment_Mean.
#' Returns original 8 segment fields plus cov_mad and cov_peak_count.
#' @noRd
CovQC <- function(seg, cr, covminvalleydrop = 0.1,
                  covminproportion = 0.2, covminpeakdiff = 0.5) {
  if (!'size' %in% names(seg)) seg$size <- seg$End - seg$Start
  cols <- c('Sample', 'Chromosome', 'Start', 'End', 'Num_Probes',
            'Call', 'Segment_Mean', 'size')
  if (!all(cols %in% names(seg))) stop('Segment data missing required columns.')
  seg <- as.data.frame(seg)         # seg may be a data.table
  out <- seg[, cols, drop = FALSE]
  cr <- as.data.frame(cr)           # copy: never modify the caller's table
  cr$CONTIG <- NormChr(cr$CONTIG)
  qc <- lapply(seq_len(nrow(out)), function(i) {
    CalMAD(out$Chromosome[i], out$Start[i], out$End[i], cr,
           covminvalleydrop, covminproportion, covminpeakdiff)
  })
  out$cov_mad <- vapply(qc, `[[`, numeric(1), 'cov_mad')
  out$cov_peak_count <- vapply(qc, `[[`, integer(1), 'cov_peak_count')
  out
}

#' Add per-segment counts and gender fields used by XploR.
#'
#' No sex inference happens here (that is only Runcheckgender's QC table).
#' gatk_gender is the PoN gender (male when the input is unknown) and drives
#' @noRd
CheckGender <- function(cov, seg, gender) {
  original <- NormalizeOriginalGender(gender)
  selected <- GatkGender(original)
  counts <- ReadGatkCounts(cov)
  counts$CONTIG <- NormChr(counts$CONTIG)

  n <- nrow(seg)
  count <- vapply(seq_len(n), function(i) {
    CalMedian(seg$Chromosome[i], seg$Start[i], seg$End[i], counts)
  }, numeric(1))
  fields <- data.frame(
    Count = count,
    Baseline_cov = CalbaselineCov(seg$Chromosome, seg$Segment_Mean, count),
    gatk_gender = rep(selected, n),
    pipeline_gender = rep(original, n),
    stringsAsFactors = FALSE
  )
  fields
}

#' Write count-based sex chromosome QC after CollectReadCounts.
#'
#' The output contains only: original_gender, gatk_gender, X_to_auto and a
#' descriptive gender_qc message. If original_gender is unknown, gatk_gender
#' is always male, regardless of the X ratio. chrY is not used.
#' The function creates no gender assignment file and returns NULL invisibly.
#'
#' @param cov Path to the GATK CollectReadCounts TSV (or a count data frame).
#' @param gender Character, "male", "female" or "unknown".
#' @param out_dir Output directory.
#' @param prefix Output file prefix; writes \code{<prefix>_gender.txt}.
#' @param par_bed Optional data frame with CONTIG, START, END of the PARs.
#'   If NULL, conservative non-PAR windows valid for GRCh37 and GRCh38 are used.
#' @param ... Passed to the X coverage calculation (\code{min_autosome_bins},
#'   \code{min_x_bins}); also \code{x_male_max} / \code{x_female_min} cutoffs.
#' @return NULL, invisibly.
#' @export
Runcheckgender <- function(cov, gender = 'unknown',
                           out_dir = '.', prefix = 'sample',
                           par_bed = NULL, ...) {
  qc <- BuildGenderQC(cov, gender, par_bed = par_bed, ...)
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  outfile <- file.path(out_dir, paste0(prefix, '_gender.txt'))
  data.table::fwrite(qc, outfile, sep = '\t')
  message('Gender QC written to: ', outfile)
  invisible(NULL)
}

#' Check whether adjacent CNV segments have comparable Segment_Mean.
#' @noRd
MergeSegCheck <- function(cur_row, next_row, mergecov) {
  isTRUE(abs(as.numeric(cur_row$Segment_Mean) -
               as.numeric(next_row$Segment_Mean)) <= mergecov &&
           as.character(cur_row$Call) == as.character(next_row$Call))
}

#' Merge adjacent segments; no Segment_Mean_raw column is created.
#' @noRd
MergeSegRow <- function(df, mergecov) {
  if (nrow(df) <= 1L) return(df)
  i <- 1L
  while (i < nrow(df)) {
    a <- df[i, , drop = FALSE]
    b <- df[i + 1L, , drop = FALSE]
    if (!MergeSegCheck(a, b, mergecov)) {
      i <- i + 1L
      next
    }
    use_a <- isTRUE(a$Num_Probes > b$Num_Probes)   # ties go to the next segment
    new <- if (use_a) a else b
    new$Start <- a$Start
    new$End <- b$End
    new$size <- new$End - new$Start
    new$Num_Probes <- a$Num_Probes + b$Num_Probes
    # Values inherited from the more strongly supported segment
    df <- rbind(df[-c(i, i + 1L), , drop = FALSE], new)
    df <- df[order(match(NormChr(df$Chromosome), c(as.character(1:22), 'X', 'Y')),
                   df$Start), , drop = FALSE]
    rownames(df) <- NULL
    i <- 1L
  }
  df
}
