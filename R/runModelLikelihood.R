#' Run Model Likelihood and Copy Number Calling Workflow
#'
#' This function runs the complete workflow for likelihood calculation and model selection.
#'
#' @param seg Path to the combined segment file.
#' @param out_dir Output directory.
#' @param prefix Output file prefix.
#' @param gender Sample gender ("male" or "female").
#' @param lambda Numeric. Decay rate of the exponential parsimony prior over allele combinations (default: 1).
#' @param gamma Numeric. Weight of the log prior in the combined likelihood (default: 1).
#' @param epsilon Numeric. Small constant added to the beta-distribution parameters for numerical stability (default: 0.01).
#' @param modelminprobes Integer. Minimum number of MAF probes for a segment to be used in model selection (default: 20).
#' @param modelminAIsize Numeric. Minimum segment size (bp) for a segment to be used in model selection (default: 5e6).
#' @param minsf Numeric. Minimum diploid coverage scale factor (mu) retained among Tier 1 models (default: 0.4).
#' @param callcov Numeric. Subclonal/coverage-discordance calling cutoff on copy-number fraction (default: 0.3).
#' @param thread Integer. Number of parallel workers (default: 4).
#' @param XploR_path Path of XploR package, if don't want to install.
#' @param sfmin,sfmax,sflength Numeric/integer. Grid of diploid coverage scale factors (mu): \code{round(seq(sfmin, sfmax, length.out = sflength), 3)} (defaults 0.3, 3, 55).
#' @param puritymin,puritymax,puritylength Numeric/integer. Grid of tumor purities (rho): \code{round(seq(puritymin, puritymax, length.out = puritylength), 3)} (defaults 0.1, 1, 30).
#' @param ccfmin,ccfmax Numeric. Cancer-cell-fraction bounds used to derive the candidate tumor copy-number range for each segment (defaults 0.2, 1).
#' @param maxcn Integer. Maximum tumor total copy number considered (default: 10).
#' @param diploidccfcut Numeric. Copy-neutral alternatives with computed ccf below this value get ccf = 1 (default: 0.1).
#' @param maxccf Numeric. Allele combinations with ccf above this value are discarded (default: 1.3).
#' @param subclonalccfmin,subclonalccfmax Numeric. ccf window in which a second-ranked combination can replace a diploid first call as a subclonal event (defaults 0.3, 1).
#' @param maxccfmaf Numeric. If the top call's MAF-derived ccf is >= this value the second-ranked call is used (default: 1.3).
#' @param bio_diff Optional data frame (columns major, minor, Bio_diff) overriding the built-in biological-difficulty table used for the prior (default: NULL).
#' @param modelsourcesize Numeric. Minimum segment size (bp) used to decide the model source (default: 1e7).
#' @param modelsourcemaf Numeric. If the minimum MAF of eligible segments exceeds this value, MAF is not used for modeling (default: 0.43).
#' @param modelsourcecov Numeric. With balanced MAF, |segment mean| >= this value gives "Coverage" mode, otherwise "Diploid" (default: 0.2).
#' @param covpuritystep Numeric. Purity step of the "Coverage" model-source scan, grid \code{seq(0.02, 1, by = covpuritystep)} (default: 0.02).
#' @param covminsm Numeric. Minimum |segment mean| of segments scored in the "Coverage" scan (default: 0.1).
#' @param covminsize Numeric. Minimum segment size (bp) scored in the "Coverage" scan (default: 1e7).
#' @param covpuritytol Numeric. Tolerance when mapping the best coverage-scan purity back to the fine grid (default: 0.015).
#' @param callcovcutoff,callaicutoff,minsnpcallaicutoff Numeric. Thresholds of the model-free caller used in "Coverage" mode (defaults 0.3, 0.3, 10).
#' @param tier1foldmin,tier1foldmax Numeric. Range of elbow fold-factors tried when defining Tier 1 models (defaults 3, 15).
#' @param tier1size Integer. Minimum number of top-likelihood models kept as Tier 1 (default: 50).
#' @param minmodels Integer. Fallback number of highest-purity models when the minimum-purity filter leaves <= this many (default: 3).
#' @param minpuritymaf,minpuritymargin Numeric. Minimum-purity inference from the lowest MAF: applied when MAF < \code{minpuritymaf}; margin subtracted (defaults 0.4, 0.05).
#' @param minclustermodels Integer. Best distance cluster with <= this many models is merged into the next (default: 3).
#' @param likelihoodclustermax Integer. Likelihood-cluster index below which models can be promoted to cluster 1 (default: 5).
#' @param callthresholds List from \code{\link{CallThresholds}} with refinement cutoffs (default \code{CallThresholds()}).
#' @return Invisibly returns the output file paths.
#' @importFrom data.table fread
#' @importFrom dplyr filter mutate arrange rowwise ungroup select group_by summarise desc left_join
#' @importFrom tidyr replace_na
#' @importFrom foreach foreach %dopar%
#' @importFrom doParallel registerDoParallel
#' @importFrom parallel makeCluster stopCluster clusterEvalQ clusterExport
#' @export
RunModelLikelihood <- function(
    seg, out_dir, prefix, gender,
    lambda = 1, gamma = 1, epsilon = 0.01, modelminprobes = 20,
    modelminAIsize = 5000000, minsf = 0.4, callcov = 0.3, thread = 4, XploR_path = NULL,
    sfmin = 0.3, sfmax = 3, sflength = 55,
    puritymin = 0.1, puritymax = 1, puritylength = 30,
    ccfmin = 0.2, ccfmax = 1, maxcn = 10, diploidccfcut = 0.1, maxccf = 1.3,
    subclonalccfmin = 0.3, subclonalccfmax = 1, maxccfmaf = 1.3,
    bio_diff = NULL,
    modelsourcesize = 10000000, modelsourcemaf = 0.43, modelsourcecov = 0.2,
    covpuritystep = 0.02, covminsm = 0.1, covminsize = 10000000, covpuritytol = 0.015,
    callcovcutoff = 0.3, callaicutoff = 0.3, minsnpcallaicutoff = 10,
    tier1foldmin = 3, tier1foldmax = 15, tier1size = 50, minmodels = 3,
    minpuritymaf = 0.4, minpuritymargin = 0.05,
    minclustermodels = 3, likelihoodclustermax = 5,
    callthresholds = CallThresholds(),
    ...
) {

  print("Run likelihood Parameters are:")
  print(paste0("Segment file is: ", seg))
  print(paste0("Output dir is: ", out_dir))
  print(paste0("Prefix is: ", prefix))
  print(paste0("Gender is: ", gender))
  print(paste0("modelminprobes is: ", modelminprobes))
  print(paste0("modelminAIsize is: ", modelminAIsize))
  print(paste0("callcov is: ", callcov ))
  print(paste0("thread is: ", thread ))


  # 1. Read and preprocess input files
  print(paste0("Reading segment file: ", seg))
  seg <- data.table::fread(seg)
  diploid_cov <- 100
  chr_levels <- c(as.character(1:22), "X", "Y")
  print(paste0("Processing segment file: nrow=", nrow(seg)))
  seg <- seg %>%
    dplyr::rowwise() %>%
    dplyr::mutate(Segcov = SegmentMeanToOriCov(gender = gender,
                                               chromosome = Chromosome,
                                               diploid_cov = diploid_cov,
                                               SM = Segment_Mean)) %>%
    dplyr::ungroup() %>%
    dplyr::mutate(Chromosome = factor(Chromosome, levels = chr_levels)) %>%
    dplyr::arrange(Chromosome, Start) %>%
    dplyr::mutate(index = as.character(dplyr::row_number()))

  # 2. Filter and prepare data
  autosome <- seg %>%
    dplyr::filter(!Chromosome %in% c("X", "Y")) %>%
    dplyr::mutate(Purity_estimate = ifelse(
      size >= modelminAIsize & FILTER != "FAILED" & MAF_Probes >= modelminprobes,
      "Include", "Exclude"
    ))
  observeddata <- data.frame(
    index = autosome$index,
    Segcov = autosome$Segcov,
    MAF = autosome$MAF,
    Tag = autosome$Purity_estimate,
    k = autosome$K
  )

  # 3. Model source

  model_source <- ModelSource(seg_df = seg, modelminprobes = modelminprobes,
                              minsize = modelsourcesize, mafcutoff = modelsourcemaf, covcutoff = modelsourcecov )
  print(paste0("Estimated model source is: ", model_source))
  # 4. Estimate variance of diploid region
  var_sf <- EstimateVariance(x = observeddata[which(abs(observeddata$MAF - 0.5) <= 0.05 ), "Segcov"])

  # 5. Generate combinations
  sf_range <- round(seq(sfmin, sfmax, length.out = sflength), 3)
  purity_range <- round(seq(puritymin, puritymax, length.out = puritylength), 3)
  purity_sf <- expand.grid(mu = sf_range, rho = purity_range)
  print(paste0("Calculating likelihood for possible models: n=", nrow(purity_sf)))
  # 6. Calculate likelihoods in parallel
  num_cores <- thread
  cl <- parallel::makeCluster(num_cores)
  on.exit(parallel::stopCluster(cl), add = TRUE)




  chunks <- split(purity_sf, rep(1:num_cores, each = ceiling(nrow(purity_sf) / num_cores)))
 # parallel::clusterExport(cl, c(
#    "observeddata", "var_sf", "purity_sf", "chunks","lambda",
#    "gamma", "epsilon", "modelminprobes", "modelminAIsize",
#    "minsf", "callcov", "thread"
#  ))

  exports <- c(
    "observeddata", "var_sf", "purity_sf", "chunks",
    "modelminprobes", "modelminAIsize", "minsf", "callcov", "thread",
    "lambda", "gamma", "epsilon", "maxccf", "ccfmin", "ccfmax", "maxcn",
    "diploidccfcut", "bio_diff"
  )
    if( !is.null(XploR_path)){
      print("XploR is not installed.")
      print(paste0("Using the functions under:", XploR_path))
      parallel::clusterExport(cl, varlist = c("XploR_path"), envir = environment())
      parallel::clusterEvalQ(cl, { devtools::load_all(XploR_path)
        NULL
      })

    }else{
      parallel::clusterEvalQ(cl, { library(XploR) })
    }

  doParallel::registerDoParallel(cl)
    results <- foreach(
      chunk_df = chunks,
      .combine = function(...) {
        res_list <- list(...)
        valid_res <- Filter(function(x) !is.null(x) && nrow(x) > 0, res_list)
        if (length(valid_res) > 0) do.call(rbind, valid_res) else NULL
      },
      .maxcombine = length(chunks),
      .multicombine = TRUE,
      .errorhandling = "pass",
      #.packages = c("XploR"),
      .export = exports
    ) %dopar% {
      tryCatch({
        result <- RunCallikelihood(
          purity_sf = chunk_df,
          data = observeddata,
          sigma_C = var_sf,
          lambda = lambda, gamma = gamma, epsilon = epsilon,
          maxccf = maxccf, ccfmin = ccfmin, ccfmax = ccfmax, maxcn = maxcn,
          diploidccfcut = diploidccfcut, bio_diff = bio_diff
        )
        message("Worker finished on PID: ", Sys.getpid())
        return(result)
      }, error = function(e) {
        list(
          error = TRUE,
          pid = Sys.getpid(),
          error_message = conditionMessage(e),
          error_class = class(e),
          error_call = deparse(conditionCall(e))
        )
      })
    }

    if (is.list(results) && any(sapply(results, function(x) is.list(x) && !is.null(x$error) && x$error))) {
      print("Some workers failed:")
      print(Filter(function(x) is.list(x) && !is.null(x$error) && x$error, results))
    }
    if( ! is.null(results) ){
      print("Likelihood calculation DONE.")
    }else{
      stop("Likelihood calculation failed: 'results' is NULL. Check previous error messages for details.")

    }


  # 7. Rank and select calls
  results <- results %>%
    dplyr::mutate(ccf_MAF = CcfLOH(MAF = MAF, rho = rho, minor = minor, major = major))
  write.table(results, file = file.path(out_dir, paste0(prefix, "_likelihood_raw.tsv")), row.names = FALSE, quote = FALSE, sep = "\t")
  print(paste0("Raw likelihood calculation results is saved at: ", paste0(out_dir,"/", paste0(prefix, "_likelihood_raw.tsv")) ))
  top_likelihood_rows <- SelectCallpersegment(results = results, maxccf = maxccf,
                                              subclonalccfmin = subclonalccfmin, subclonalccfmax = subclonalccfmax,
                                              maxccfmaf = maxccfmaf)
  write.table(top_likelihood_rows, file = file.path(out_dir, paste0(prefix, "_top_likelihood_calls.tsv")), row.names = FALSE, quote = FALSE, sep = "\t")
  print(paste0("Top likelihood allelic combinations of each segment are saved at: ", paste0(out_dir,"/", paste0(prefix, "_top_likelihood_calls.tsv")) ))

   # 8. Summarize and plot
  print("Selecting final models.")
  if (model_source == "Coverage + MAF") {
    return_models <- SelectFinalModel(
      results = results,
      callcov = callcov,
      modelminprobes= modelminprobes,
      modelminAIsize = modelminAIsize,
      minsf = minsf,
      top_likelihood_rows = top_likelihood_rows,
      groupinfo = observeddata,
      model_source = model_source,
      prefix = prefix,
      gender = gender,
      out_dir = out_dir,
      seg = seg,
      tier1foldmin = tier1foldmin, tier1foldmax = tier1foldmax, tier1size = tier1size,
      minmodels = minmodels, minpuritymaf = minpuritymaf, minpuritymargin = minpuritymargin,
      minclustermodels = minclustermodels, likelihoodclustermax = likelihoodclustermax,
      callthresholds = callthresholds
    )

    PlotModel(data = return_models$models,
              out_dir = out_dir,
              prefix = prefix,
              max_L_mu = return_models$Final_model$Final_mu,
              max_L_rho = return_models$Final_model$Final_rho)

  } else if (model_source == "Coverage") {
    return_models <- EstimatePurityCov(seg = seg, gender = gender,
                                       puritygrid = seq(0.02, 1, by = covpuritystep),
                                       covminsm = covminsm, covminsize = covminsize,
                                       purityrange = c(puritymin, puritymax), puritylength = puritylength,
                                       puritytol = covpuritytol,
                                       callcovcutoff = callcovcutoff, callaicutoff = callaicutoff,
                                       minsnpcallaicutoff = minsnpcallaicutoff,
                                       roundtol = FillThresholds(callthresholds)$roundtol)
    PlotCovDisCN(dis = return_models$dis_df,
                 prefix = prefix,
                 out_dir = out_dir,
                 purity = return_models$Final_model$Final_rho,
                 min_dis = return_models$min_dis)
  } else {
    return_models <- list(Final_model = list(Final_mu = 1, Final_rho = 1))
  }
  print("Extracting calls under final model...........")
  raw_call <- ExtractCall(
    df = top_likelihood_rows,
    max_L_mu = return_models$Final_model$Final_mu,
    max_L_rho = return_models$Final_model$Final_rho,
    seg = seg
  )
  print("Refining calls...............")
  refined_call <- RefineCalls(
    df = raw_call,
    max_L_mu = return_models$Final_model$Final_mu,
    max_L_rho = return_models$Final_model$Final_rho,
    gender = gender,
    callthresholds = callthresholds
  )
  final_call <- RefineCallsSecond(
    df = refined_call,
    results = results,
    final_mu = return_models$Final_model$Final_mu,
    final_rho = return_models$Final_model$Final_rho,
    callcov = callcov,
    gender = gender,
    callthresholds = callthresholds
  )
  if( model_source == "Coverage + MAF"){
    PlotModelcluster(
      models = return_models$models,
      refined_calls = return_models$refined_call,
      out_dir = out_dir,
      prefix = prefix
    )
  }
  print(paste0("Reporting final calls at: ", paste0(out_dir,"/",paste0(prefix, "_final_calls.tsv"))))
  final_call$Model_source <- model_source
  if( model_source == "Diploid"){
    final_call$rho <- NA
  }else{
    final_call$rho <- return_models$Final_model$Final_rho
  }

  final_call$mu <- return_models$Final_model$Final_mu
  write.table(final_call, file = file.path(out_dir, paste0(prefix, "_final_calls.tsv")), row.names = FALSE, quote = FALSE, sep = "\t")
  if (!is.null(return_models$dis_df)) {
    print("Writing Models_dis.tsv")
    write.table(return_models$dis_df, file = file.path(out_dir, paste0(prefix, "_Models_dis.tsv")), row.names = FALSE, quote = FALSE, sep = "\t")
  }
  invisible(list(
    likelihood_raw = file.path(out_dir, paste0(prefix, "_likelihood_raw.tsv")),
    top_likelihood_calls = file.path(out_dir, paste0(prefix, "_top_likelihood_calls.tsv")),
    final_calls = file.path(out_dir, paste0(prefix, "_final_calls.tsv"))
  ))
}




