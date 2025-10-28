#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(optparse)
  library(data.table)
  library(Biobase)
  library(SCDC)
  library(methods)
})

# ---- helpers ----
is_dir <- function(p) { !is.na(p) && nzchar(p) && dir.exists(p) }
split_paths <- function(x) {
  if (is.null(x) || is.na(x) || !nzchar(x)) character(0)
  else trimws(strsplit(x, ",")[[1]])
}
list_files_in_dir <- function(d) {
  fs <- list.files(d, pattern = "\\.(tsv|txt)$", full.names = TRUE, ignore.case = TRUE)
  if (length(fs) == 0) stop(sprintf("No data files found in directory: %s", d))
  fs
}
basename_noext <- function(p) sub("\\.[^.]+$", "", basename(p))

read_tsv_mat <- function(path) {
  dt <- fread(path)
  if (ncol(dt) < 2) stop(sprintf("%s needs first column as gene + >=1 data columns", path))
  genes <- dt[[1]]
  mat <- as.matrix(dt[, -1, with = FALSE])
  rownames(mat) <- genes
  mat
}

# one-column vector (header optional). Order = as in file.
read_onecol_vec <- function(path){
  dt <- fread(path, header=TRUE)
  if (ncol(dt) == 1) return(dt[[1]])
  dt <- fread(path, header=FALSE, sep='\n', fill=TRUE)
  if (ncol(dt) != 1) stop(sprintf("%s must have exactly one column", path))
  dt[[1]]
}

# read SC as list (dir) or single (file)
read_sc <- function(path){
  if (is_dir(path)) {
    files <- list_files_in_dir(path)
    mats  <- lapply(files, read_tsv_mat)
    names(mats) <- basename_noext(files)
    mats
  } else {
    if (!file.exists(path)) stop(sprintf("File not found: %s", path))
    list(`sc` = read_tsv_mat(path))
  }
}

# read vectors as list (dir) or single (file)
read_vecs <- function(path){
  if (is_dir(path)) {
    files <- list_files_in_dir(path)
    vecs  <- lapply(files, read_onecol_vec)
    names(vecs) <- basename_noext(files)
    vecs
  } else {
    if (!file.exists(path)) stop(sprintf("File not found: %s", path))
    list(`sc` = read_onecol_vec(path))
  }
}

get_single_cell_expression_set <- function(single_cell_matrix, batch_ids, genes, cell_types) {
  # individual.ids and cell.types should be in the same order as in sampleNames
  sc_pheno <- data.frame(
    check.names = FALSE, check.rows = FALSE,
    stringsAsFactors = FALSE,
    row.names = colnames(single_cell_matrix),
    batchId = batch_ids,
    cellType = cell_types
  )
  sc_meta <- data.frame(
    labelDescription = c(
      "batchId",
      "cellType"
    ),
    row.names = c(
      "batchId",
      "cellType"
    )
  )
  sc_pdata <- methods::new("AnnotatedDataFrame",
    data = sc_pheno,
    varMetadata = sc_meta
  )
  colnames(single_cell_matrix) <- row.names(sc_pdata)
  rownames(single_cell_matrix) <- genes
  return(Biobase::ExpressionSet(
    assayData = single_cell_matrix,
    phenoData = sc_pdata
  ))
}

args <- commandArgs(trailingOnly = TRUE)
usage <- function(){
  cat("Usage: scdc-run <command> [options]")
  cat("Commands:")
  cat(" run_deconvolution Run SCDC deconvolution (one-step)")
}


if (length(args) == 0) { usage(); quit(status = 1) }


command <- args[1]
sub_args <- if (length(args) > 1) args[-1] else character(0)

# -------------------------
# run_deconvolution
# -------------------------

option_list <- list(
  make_option(c("--bulk"), type = "character", help = "TSV genes×samples; first column gene"),
  make_option(c("--single_cell_object"), type = "character", help = "Path(s) to single-cell counts TSV genes×cells; comma-separated for multiple"),
  make_option(c("--cell_type_annotations"), type = "character", help = "Path(s) to the cell type annotations TSV; comma-separated, one per single cell dataset. Must contain columns for cell type and batch/sample"),
  make_option(c("--batch_ids"), type = "character", help = "Path(s) to batch IDs TSV; comma-separated, one per single cell dataset. Must contain columns for cell type and batch/sample"),
  make_option(c("--output"), type = "character", help = "Output TSV path: samples×cell types"),

  # column names in the annotation files (match SCDC defaults)
  make_option(c("--ct_varname"), type = "character", default = "cellType", help = "Annotation column with cell types [default: %default]"),
  make_option(c("--sample"), type = "character", default = "batchId", help = "Annotation column with batch/sample IDs [default: %default]"),

  # optional list/labels
  make_option(c("--names_sc_objects"), type = "character", default = NA, help = "Comma-separated names for SC sets (optional)"),

  # SCDC/algorithm parameters
  make_option(c("--ct_sub"), type = "character", default = NA, help = "Comma-separated subset of cell types to use (optional)"),
  make_option(c("--iter_max"), type = "integer", default = NA, help = "Max iterations; if NA uses SCDC defaults (1000 for _prop, 2000 for _ENSEMBLE)"),
  make_option(c("--nu"), type = "double", default = 1e-4, help = "nu [default: %default]"),
  make_option(c("--epsilon"), type = "double", default = NA, help = "epsilon; if NA uses SCDC defaults (0.01 for _prop, 0.001 for _ENSEMBLE)"),
  make_option(c("--truep_file"), type = "character", default = NA, help = "Optional TSV with true proportions; first row is header, columns = cell types"),
  make_option(c("--weight_basis"), action = "store_true", default = TRUE, help = "Use weight basis [default: %default]"),
  make_option(c("--no-weight_basis"), action = "store_false", dest = "weight_basis", help = "Disable weight basis"),
  make_option(c("--ct_cell_size_file"), type = "character", default = NA, help = "Optional TSV with cell sizes per type"),
  make_option(c("--transform_bisque"), action = "store_true", default = FALSE, help = "Apply BISQUE transform [default: %default]"),
  make_option(c("--grid_search"), action = "store_true", default = FALSE, help = "Use grid search in ENSEMBLE mode [default: %default]"),
  make_option(c("--search_length"), type = "double", default = 0.05, help = "Grid search length [default: %default]"),
  make_option(c("--qcthreshold"), type = "double", default = 0.7, help = "Quality control threshold [default: %default]"),
  make_option(c("--quality_control"), action = "store_true", default = FALSE, help = "Enable SCDC QC [default: %default]"),
  make_option(c("--verbose"), action = "store_true", default = FALSE, help = "Verbose output [default: %default]")
)

parser <- OptionParser(option_list = option_list)
opt <- parse_args(parser,
                  args=sub_args)


if (length(opt$args) > 0) {
  stop(sprintf("Unrecognized positional arguments: %s", paste(opt$args, collapse = " ")))
}


req <- c("bulk","single_cell_object","cell_type_annotations","batch_ids","output")
missing <- req[vapply(req, function(nm) { v <- opt[[nm]]; is.null(v) || !nzchar(as.character(v)) }, TRUE)]
if (length(missing)) {
  print_help(parser)
  stop(sprintf("Missing required options: %s", paste(paste0("--", missing), collapse = ", ")))
}



# ---------- load inputs ----------
bulk <- read_tsv_mat(opt$bulk)

sc_list   <- read_sc(opt$single_cell_object)
anno_list <- read_vecs(opt$cell_type_annotations)
bid_list  <- read_vecs(opt$batch_ids)

# If directories were used, pair by sorted filenames; warn if names differ
if (!identical(names(sc_list), names(anno_list)) || !identical(names(sc_list), names(bid_list))) {
  warning("Filenames across SC/annotations/batch_ids do not match; pairing by sorted order.")
}

# Align each set: check lengths (cells) match by column order
align_one <- function(sc_mat, anno_vec, bid_vec, tag) {
  if (length(anno_vec) != ncol(sc_mat))
    stop(sprintf("[%s] annotations length (%d) != number of cells (%d)", tag, length(anno_vec), ncol(sc_mat)))
  if (length(bid_vec) != ncol(sc_mat))
    stop(sprintf("[%s] batch_ids length (%d) != number of cells (%d)", tag, length(bid_vec), ncol(sc_mat)))
  list(sc = sc_mat, anno = anno_vec, bid = bid_vec)
}

aligned <- Map(align_one, sc_list, anno_list, bid_list, names(sc_list))

sc_list_aligned <- lapply(aligned, `[[`, "sc")
ct_anno_list    <- lapply(aligned, `[[`, "anno")
batch_ids_list  <- lapply(aligned, `[[`, "bid")

# Align genes across bulk and all SC
common <- rownames(bulk)
for (m in sc_list_aligned) common <- intersect(common, rownames(m))
if (length(common) < 3) stop(sprintf("Too few overlapping genes across bulk and SC sets: %d", length(common)))
bulk <- bulk[common, , drop=FALSE]
sc_list_aligned <- lapply(sc_list_aligned, function(m) m[common, , drop=FALSE])


if (!is.na(opt$ct_sub)) {
  opt$ct_sub <- strsplit(opt$ct_sub, ",")[[1]]
} else if(length(ct_anno_list) == 1) {
  opt$ct_sub <- unique(unlist(ct_anno_list))
} else {
  opt$ct_sub <- Reduce(intersect, ct_anno_list)
}

# CT cell size needs to be NULL, not NA
if (is.na(opt$ct_cell_size_file)) {
  ct_cell_size = NULL
} else {
  # To be filled
}

# truep cell size needs to be NULL, not NA
if (is.na(opt$truep_file)) {
  truep = NULL
} else {
  # To be filled
}

sc_eset <- mapply(function(sc_obj, cell_anno, batch_ids_curr) {
    if (!"ExpressionSet" %in% class(sc_obj)) {
      if (length(batch_ids_curr) == length(unique(batch_ids_curr))) {
        message(
          "Each batch_id of at least one list item only contained one cell. If an error regarding ",
          "the number of valid cell types occurs, try with \"weight_basis=FALSE\" or ",
          "with \"quality_control=FALSE\""
        )
      }
      sc_obj <- get_single_cell_expression_set(
        sc_obj, batch_ids_curr, rownames(sc_obj),
        cell_anno
      )
    }
    if (opt$quality_control) {
      # SCDC always supplies two types of each method, one normal one and one if all the single
      # cells are from the same individual (_ONE)
      if (length(unique(sc_obj@phenoData@data[, opt$sample])) > 1) {
        sc_obj <- SCDC::SCDC_qc(sc_obj, opt$ct_varname, opt$sample, opt$ct_sub,
          iter_max = opt$iter_max, nu = opt$nu,
          epsilon = opt$epsilon, qcthreshold = opt$qcthreshold, generate.figure = FALSE,
          ct.cell.size = ct_cell_size
        )$sc.eset.qc
      } else {
        sc_obj <- SCDC::SCDC_qc_ONE(sc_obj, opt$ct_varname, opt$sample, opt$ct_sub, iter_max = opt$iter_max,
          nu = opt$nu, epsilon = opt$epsilon, weight.basis = opt$weight_basis,
          qcthreshold = opt$qcthreshold, generate.figure = FALSE,
          ct.cell.size = ct_cell_size
        )$sc.eset.qc
      }
    }
    return(sc_obj)}, sc_list_aligned, ct_anno_list, batch_ids_list)



bulk_eset <- Biobase::ExpressionSet(assayData = bulk)

# If multiple sc sets are supplied, the _ENSEMBLE method is used, otherwise the _prop one
if (length(sc_eset) == 1) {
    # The SCDC_prop method and the SCDC_ENSEMBLE method have different default values for iter_max
    # and epsilon. That is my solution to indicate the different default values in the method
    # header while still supplying them to the final method
    if (is.na(opt$iter_max)) {
      opt$iter_max <- 1000
    }
    if (is.na(opt$epsilon)) {
      opt$epsilon <- 0.01
    }
    sc_eset <- sc_eset[[1]]

    # SCDC always supplies two types of each method, one normal one and one if all the single
    # cells are from the same individual (_ONE)
    if (length(unique(sc_eset@phenoData@data[, opt$sample])) > 1) {
      result <- SCDC::SCDC_prop(bulk_eset, sc_eset,
        ct.varname = opt$ct_varname, sample = opt$sample,
        ct.sub = opt$ct_sub, iter.max = opt$iter_max, nu = opt$nu, epsilon = opt$epsilon,
        truep = truep, weight.basis = opt$weight_basis, ct.cell.size = ct_cell_size,
        Transform_bisque = opt$transform_bisque
      )

    } else {
      result <- SCDC::SCDC_prop_ONE(bulk_eset, sc_eset,
        ct.varname = opt$ct_varname, sample = opt$sample,
        ct.sub = opt$ct_sub, iter.max = opt$iter_max, nu = opt$nu, epsilon = opt$epsilon,
        truep = truep, weight.basis = opt$weight_basis, ct.cell.size = ct_cell_size,
        Transform_bisque = opt$transform_bisque
      )
    }

    result_write <- result$prop.est.mvw

} else {
    # Using the normal defaults of the method
    # The SCDC_prop method and the SCDC_ENSEMBLE method have different default values for iter_max
    # and epsilon. That is my solution to indicate the different default values in the method
    # header while still supplying them to the final method
    if (is.na(opt$iter_max)) {
      opt$iter_max <- 2000
    }
    if (is.na(opt$epsilon)) {
      opt$epsilon <- 0.001
    }

    if (!is.na(opt$names_sc_objects)) {
      opt$names_sc_objects <- strsplit(opt$names_sc_objects, ",")[[1]]
      if (length(sc_eset) != length(opt$names_sc_objects)) {
        stop(
          "The ", length(opt$names_sc_objects), "names supplied are not the same number of",
          "names as the number of single cell objects (", length(sc_eset), ")"
        )
      }
      names(sc_eset) <- opt$names_sc_objects
    } else {
      names(sc_eset) <- seq_len(length(opt$sc_eset))
    }
    result <- SCDC::SCDC_ENSEMBLE(bulk_eset, sc_eset,
      ct.varname = opt$ct_varname, sample = opt$sample,
      ct.sub = opt$ct_sub, iter.max = opt$iter_max, nu = opt$nu, epsilon = opt$epsilon,
      truep = truep, weight.basis = opt$weight_basis,
      ct.cell.size = ct_cell_size, Transform_bisque = opt$transform_bisque,
      grid.search = opt$grid_search, search.length = opt$search_length
    )

    result_write <- SCDC::wt_prop(result$w_table, result$prop.only)
}

fwrite(as.data.table(result_write, keep.rownames = "sample"), file = opt$output, sep = "\t", quote = FALSE)
quit(status = 0)

usage(); stop(sprintf("Unknown command: %s", command))
