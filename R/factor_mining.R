merge_dim_tables <- function(dim_data_simp){
  # I suspect I will have to tweak this function to fix the plot
  quali_data <- data.frame()
  quanti_data <- data.frame()
  cat_data <- data.frame()
  factor <- names(dim_data_simp$call$X)[length(dim_data_simp$call$X)]
  dim_data_simp$call <- NULL
  if(is.null(dim_data_simp))
    return(NULL)

  for(dimension in names(dim_data_simp)){
    
    dim_data <- dim_data_simp[[dimension]]
    if(!is.null(dim_data$quali)) {
      if(is.null(rownames(dim_data$quali))) {
        quali_data_dim <- as.data.frame(t(dim_data$quali))
        rownames(quali_data_dim) <- factor
      } else {
        quali_data_dim <- as.data.frame(dim_data$quali) # Obsolete as of R 4.6
      }
      quali_data_dim$dimension <- dimension
      quali_data_dim$factor <- rownames(quali_data_dim)
      quali_data <- rbind(quali_data, quali_data_dim) 
    }
    if(!is.null(dim_data$quanti)) {
      quanti_data_dim <-  as.data.frame(dim_data$quanti)
      quanti_data_dim$dimension <- dimension
      quanti_data_dim$factor <- rownames(quanti_data_dim)
      quanti_data <- rbind(quanti_data, quanti_data_dim)  
    }
    if(!is.null(dim_data$category)) {
      cat_data_dim <-  as.data.frame(dim_data$category)
      cat_data_dim$dimension <- dimension
      cat_data_dim$factor <- rownames(cat_data_dim)
      cat_data <- rbind(cat_data, cat_data_dim) 
    }

  }
  return(list(quantitative = quanti_data,
    qualitative = quali_data,
    qual_category = cat_data))
}

#' @importFrom FactoInvestigate dimRestrict eigenRef
get_PCA_dimensions <- function(pca_obj, min_dimensions = 2, time = "10000L",
                               parallel = FALSE) {
  # to avoid use parallel computation that greedy takes all cpu cores
  ref <- FactoInvestigate::eigenRef(pca_obj, time = time, parallel = parallel)
  if(ref$datasets <= 50) warning("Fewer than 50 datasets processed in ", time)
  rand <- c(ref$inertia[1], diff(ref$inertia)) * 100
  keep_dimensions <- FactoInvestigate::dimRestrict(pca_obj, rand = rand)
  if(keep_dimensions < min_dimensions){
    keep_dimensions <- min_dimensions
    message("Fewer than two significant axes detected. Selecting the first ",
            "two to continue the analysis")
  }
  return(keep_dimensions)
}

#' @importFrom FactoMineR PCA FactoMineR MCA dimdesc HCPC
compute_dim_reduction <- function(expression_data, 
            target = NULL, 
            string_factors = NULL, 
            numeric_factors = NULL, 
            transpose = TRUE,
            add_samples = NULL,
            min_dimensions = 2,
            scale.unit = TRUE,
            hcpc_consol = TRUE, force_ndims = 0,
            n_clusters = -1, min_clusters = 3, 
            time = "10000L", parallel = FALSE,
            dim_method = "PCA") {

  if(transpose) 
    expression_data <- as.data.frame(t(expression_data))
   
  if(!is.null(target)) {
    rownames(target) <- as.character(target$sample)

    if(!is.null(numeric_factors)){
      expression_data <- merge_factors(expression_data, target, numeric_factors)
    }

    if(!is.null(string_factors)) {
      expression_data <- merge_factors(expression_data, target, string_factors)
    }
    raw_expression_data <- expression_data[!rownames(expression_data) %in% add_samples,
                           !colnames(expression_data) %in% c(numeric_factors,
                            string_factors), drop = FALSE]
  } else {
    raw_expression_data <- expression_data
  }
  if(toupper(dim_method) == "PCA") {
    norm_expression_data <- data.frame(apply(raw_expression_data, 2, function(row) { 
                        return(row / max(row, na.rm = TRUE))
                        })) # Normalise data for HCPC heatmap only
    facto_std <- FactoMineR::PCA(raw_expression_data, scale.unit=TRUE, 
                  graph = FALSE) # This needs an overhaul. 1: this is only used for dim estimation, it should be triggered in that case only.
  } else if(toupper(dim_method) == "MCA") { # 2: names are a mess. At no point are we "normalising" in the strict sense of the word, this
    facto_std <- FactoMineR::MCA(raw_expression_data, graph = FALSE) # is just scaling. 3: what do you mean "expression data", this is PCA data.
  }

  if(isTRUE(force_ndims > 0)) {
    dim_to_keep <- force_ndims
  } else {
    message("Calculating significant dimensions for ", dim_method, " data")
    dim_to_keep <- get_PCA_dimensions(facto_std, min_dimensions = min_dimensions,
                                    time = time, parallel = parallel)
  }
  
  if(!is.null(add_samples)) {
    add_samples_idx <- match(add_samples, rownames(expression_data))
  } else {
    add_samples_idx <- NULL
  }

  if(toupper(dim_method) == "PCA") {
    facto_multi_res <- FactoMineR::PCA(expression_data, ncp = dim_to_keep, 
                    scale.unit=scale.unit, 
                    graph = FALSE,
                    quanti.sup = numeric_factors, 
                    quali.sup = string_factors,
                    ind.sup = add_samples_idx)
    extra_data <- list(norm_expression_data = norm_expression_data)
  } else if(toupper(dim_method) == "MCA") {
    facto_multi_res <- FactoMineR::MCA(expression_data, ncp = dim_to_keep, 
                    graph = FALSE,
                    quanti.sup = numeric_factors, 
                    quali.sup = string_factors,
                    ind.sup = add_samples_idx)
    extra_data <- list(raw_mca_data = raw_expression_data)
  }

  dim_data <- FactoMineR::dimdesc(facto_multi_res, axes = seq(1, dim_to_keep), proba = 1)
  dim_data_merged <- merge_dim_tables(dim_data)
  facto_hcpc <- FactoMineR::HCPC(facto_multi_res, graph = FALSE, consol = hcpc_consol, nb.clust = n_clusters, min = min_clusters) 

  return(c(list(facto_multi_res = facto_multi_res,
                dim_to_keep = dim_to_keep,
                dim_data = dim_data,
                dim_data_merged = dim_data_merged,
                facto_hcpc = facto_hcpc
                ), extra_data))
}


#' get_cluster_string_assoc
#'
#' `get_cluster_string_assoc` calculates the association between a cluster
#' and string factors.
#'
#' @param facto_hcpc hcpc results object.
#' @param string_factors string factors.
#' @returns A data frame containing the association between each string factor
#' and every cluster.
#' @examples
#'  \dontrun{
#'    get_cluster_string_assoc(facto_hcpc, string_factors)
#'  }
#' @export
get_cluster_string_assoc <- function(facto_hcpc, string_factors){
  all_factor_clusters <- data.frame()
  for(add_factor in string_factors) {
    clusters_ct <- ct_from_qual(facto_hcpc$data.clust[,c("clust", add_factor)])
    clusters_ct$sub <- paste(add_factor,clusters_ct$sub, sep = ":")
    colnames(clusters_ct)[match(c("ref","sub"),colnames(clusters_ct))] <- c("Cluster","Category")
    clusters_ct$fisher.test.pval <- v.fisher.test(clusters_ct)
    clusters_ct$FDR <- stats::p.adjust(clusters_ct$fisher.test.pval, method = "BH")
    all_factor_clusters <- rbind(all_factor_clusters, clusters_ct)
  }
  return(all_factor_clusters)
}

parse_eigenvectors <- function(eigenvectors, eig_abs_cutoff = NULL) {

  parsed_eigvec <- list()
  for(Dim in names(eigenvectors)) {
    pDim <- gsub("Dim","PC",Dim)
    eigen_vec <- eigenvectors[[Dim]]
    
    if(!is.null(eig_abs_cutoff))
      eigen_vec <- eigen_vec[abs(eigen_vec) > eig_abs_cutoff]
      # eigen_vec[abs(eigen_vec) < eig_abs_cutoff] <- 0

    parsed_eigvec[[paste("positive", pDim, sep = ".")]] <- eigen_vec
    parsed_eigvec[[paste("negative", pDim, sep = ".")]] <- eigen_vec * -1
  }
  return(parsed_eigvec)
}

get_and_parse_pca_eigenvectors <-   function(list_multi_res, cor_pval_cutoff = 0.05, eig_abs_cutoff = NULL){
  dimnames(list_multi_res$facto_multi_res$svd$V) <- dimnames(list_multi_res$facto_multi_res$var$cor)
  eigenvectors <- name_all_columns(as.data.frame(list_multi_res$facto_multi_res$svd$V))
  correlations <- list_multi_res$facto_multi_res$var$cor
  n <- nrow(list_multi_res$facto_multi_res$ind$cos2)
  cor_sig <- cor_pval(correlations, n)
  eigenvectors <- filter_eigenvectors(eigenvectors, cor_sig, pval_cutoff = cor_pval_cutoff)
  eigenvectors <- parse_eigenvectors(eigenvectors, eig_abs_cutoff = eig_abs_cutoff)
  return(eigenvectors)

}

get_and_parse_clusters <- function(list_multi_res){
  clust <- NULL
  clusters <- list_multi_res$facto_hcpc$call$X
  dims <- colnames(clusters)[grepl("Dim.", colnames(clusters))]
  weights <- clusters |> dplyr::group_by(clust) |> dplyr::summarise_at(dims, mean)
  dimnames(list_multi_res$facto_multi_res$svd$V) <- dimnames(list_multi_res$facto_multi_res$var$cor)
  clust_names <- paste("Cluster",weights$clust )
  weights <- as.data.frame(dplyr::select(weights, -clust))
  rownames(weights) <- clust_names
  weighted_eigen <- apply(weights,1, get_clust_contributions, 
                                     eigenvectors = list_multi_res$facto_multi_res$svd$V)
  colnames(weighted_eigen) <- rownames(weights)
  weighted_eigen <- as.data.frame(weighted_eigen)
  weighted_eigen <- lapply(weighted_eigen, function(col) setNames(col, rownames(weighted_eigen)))
  return(weighted_eigen)
}

get_clust_contributions <- function(weigths, eigenvectors)  {
  weighted_eig <- weigths * eigenvectors
  rowSums(weighted_eig)
}


filter_eigenvectors <- function(eigenvectors, cor_sig, pval_cutoff) {
  eigenvec_fil <- lapply(names(eigenvectors), function(dimension) {
    eigenvec <- eigenvectors[[dimension]]
    significance <- cor_sig[,dimension]
    eigenvec[significance <= pval_cutoff] 
  })
  names(eigenvec_fil) <- names(eigenvectors)
  return(eigenvec_fil)
}

merge_all_df <- function(data_list) {
  merged_df <- data_list[[1]]
  if(length(data_list) == 1)
      return(merged_df)
  for(i in seq(2,length(data_list))) {
     merged_df <-  merge(merged_df, data_list[[i]], by = "row.names", all = TRUE)
     rownames(merged_df) <- merged_df$Row.names
     merged_df$Row.names <- NULL
  }
  return(merged_df)
}

parse_multivar_input <- function(tagged_str) {
  tagged_files <- unlist(strsplit(tagged_str, ","))
  tagged_files <- data.frame(strsplit(tagged_files, ":"))
  rownames(tagged_files) <- c("name", "type")
  colnames(tagged_files) <- tagged_files["name", ]
  tagged_files["name",] <- gsub("\\..*", "", tagged_files["name",])
  return(tagged_files)
}

process_supp_files_ind <- function(all_files, supp_desc) {
  supp_desc <- as.data.frame(t(supp_desc))
  supp_num_files <- supp_desc[supp_desc$type == "c","name"]
  supp_num_files <- all_files[supp_num_files]
  supp_str_files <- supp_desc[supp_desc$type == "n","name"]
  supp_str_files <- all_files[supp_str_files]

  return(list(supp_str_files = supp_str_files,
              supp_num_files = supp_num_files))
}

#' @importFrom FactoMineR MFA dimdesc HCPC
compute_mfa <- function(act_des, 
                        supp_desc = NULL, 
                        all_files,
                        min_dimensions = 2,
                        hcpc_consol = TRUE, force_ndims = 0,
                        n_clusters = -1, time = "10000L", parallel = FALSE){
  groups <- unlist(c(act_des[1, , drop = FALSE],
                     supp_desc[1, , drop = FALSE]))
  data_types <- unlist(c(act_des[2, , drop = FALSE],
                     supp_desc[2, , drop = FALSE]))
  group_lengths <- sapply(all_files[groups], ncol)
  merged_df <- merge_all_df(all_files[groups])
  n_act <- length(act_des[1,])
  
  supp_groups_i <-NULL 
  if(!is.null(supp_desc)) supp_groups_i <- seq(n_act + 1, length(groups))
  facto_std <- FactoMineR::MFA(merged_df,
                             group = group_lengths, 
                             type = data_types, 
                             name.group = groups, 
                             graph = FALSE, 
                             num.group.sup = supp_groups_i)
  if(isTRUE(force_ndims > 0)) {
    dim_to_keep <- force_ndims
  } else {
    dim_to_keep <- get_PCA_dimensions(facto_std$global.pca, 
                                    min_dimensions = min_dimensions,
                                    time = time, parallel = parallel)
  }

  facto_mfa <- FactoMineR::MFA(merged_df, 
                             ncp = dim_to_keep,
                             group = group_lengths, 
                             type = data_types, 
                             name.group = groups, 
                             graph = FALSE, 
                             num.group.sup = supp_groups_i)

  facto_hcpc <- FactoMineR::HCPC(facto_mfa, graph = FALSE, consol = hcpc_consol, nb.clust = n_clusters)
  dim_data <- FactoMineR::dimdesc(facto_mfa, c(1,2))

  dim_data_merged <- merge_dim_tables(dim_data)
  return(list(facto_multi_res =  facto_mfa, 
              facto_hcpc = facto_hcpc,
              dim_data_merged = dim_data_merged,
              dim_data = dim_data,
              dim_to_keep = dim_to_keep))
}

perform_individual_analysis <- function(
  table_data, 
  all_files, 
  numeric_factors = NULL, 
  string_factors = NULL, 
  target = NULL, 
  add_samples = NULL, 
  min_dimensions = 2,
  hcpc_consol = TRUE, force_ndims = 0,
  n_clusters = -1, time = "10000L", parallel = FALSE
  ){
 
  input_file <- all_files[[table_data[1]]]
  analysis_type <- ifelse(table_data[2] %in% c("s","c"),"pca", "mca")
  
  if(analysis_type == "pca") {
      list_multi_res <- compute_dim_reduction(expression_data = input_file,
                             transpose = FALSE,
                             string_factors = string_factors, 
                             numeric_factors = numeric_factors,
                             add_samples = add_samples,
                             target = target, force_ndims = force_ndims,
                             scale.unit = table_data[2] == "s",
                             hcpc_consol = hcpc_consol,
                             n_clusters = n_clusters, time = time,
                             parallel = parallel, dim_method = "PCA")

  } else if(analysis_type == "mca") {

      list_multi_res <- compute_dim_reduction(expression_data = input_file,
                             transpose = FALSE,
                             string_factors = string_factors, 
                             numeric_factors = numeric_factors,
                             add_samples = add_samples,
                             target = target, force_ndims = force_ndims,
                             hcpc_consol = hcpc_consol,
                             n_clusters = n_clusters, time = time,
                             parallel = parallel, dim_method = "MCA")
  }

    return(list_multi_res)
}

#' Build a heatmap out of FactoMineR results
#'
#' `prepare_multivar_heatmap` handles all the details that need to be
#' considered to build a CanvasXpress heatmap from FactoMineR output
#'
#' @param hash_vars Hash vars from htmlreportR instance
#' @param id id of main heatmap data from hash_vars
#' @param supp_factors Data frame describing supplementary factors
#' @param MFA A boolean. Determines how certain elements are retrieved from
#' hash_vars
#'   * `TRUE` : Consult type to retrieve either MCA or MFA data
#'   * `FALSE` (the default): Retrieve specified ID from "an_name" item in
#'                            hash_vars
#' @param type Whether to retrieve PCA or MCA data from MFA results. Only used
#' when `MFA` is set to `TRUE`
#' @returns All the data needed for CanvasXpress to build the heatmap

prepare_multivar_heatmap <- function(hash_vars, id, supp_factors, MFA = FALSE, type = NULL) {
  if(isFALSE(MFA)) {
    data <- hash_vars[[hash_vars$an_name]][[id]]
    raw_tree <- hash_vars[[hash_vars$an_name]]$facto_hcpc$call$t$tree
  } else {
    if(type == "pca") {
      element <- "norm_expression_data"
    } else {
      element <- "raw_mca_data"
    }
    data <- hash_vars[[id]][[element]]
    raw_tree <- hash_vars$mfa$facto_hcpc$call$t$tree
  }
  if(is.null(raw_tree))
  supp_dims <- paste0("dims_", supp_factors)
  clust_data <- hash_vars[[hash_vars$an_name]]$facto_hcpc$data.clust[, "clust", drop = FALSE]
  if(any(is.factor(data))) { # So that actual values are used in the heatmap 
    row_names <- rownames(data) # instead of level codes
    data <- data.frame(lapply(data, function(factor) {
      return(as.numeric(levels(factor))[factor])
      }
    ))
    rownames(data) <- row_names
  }
  hcpc_tree <- ape::write.tree(ape::as.phylo(raw_tree))
  if(length(supp_factors) > 0) {
    supp_dims <- paste0("dims_", supp_factors)
    dim_overlays <- vector(mode = "list", length = length(supp_dims))
    names(supp_factors) <- names(supp_dims) <- names(dim_overlays) <- supp_factors
    for(dim in names(supp_dims)) {
      dim_data <- hash_vars[[supp_dims[dim]]]
      dim_data <- dim_data[, c("names", supp_factors[dim])]
      dim_order <- match(dim_data$names, rownames(data))
      dim_data <- dim_data[dim_order, , drop = FALSE]
      dim_overlays[[dim]] <- dim_data[[supp_factors[dim]]]
    }
  } else {
    dim_overlays <- NULL
  }
  clust_order <- match(rownames(clust_data), rownames(data))
  clust_data <- clust_data[clust_order, ]
  dim_overlays <- c(dim_overlays, list(clust = clust_data))
  res <- list(data = data, hcpc_tree = hcpc_tree, dim_overlays = dim_overlays)
  return(res)
}
