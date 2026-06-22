validate_sample_names <- function(samples, data_name) {
  if (!length(samples)) {
    return(invisible(NULL))
  }
  if (anyNA(samples) || any(samples == "")) {
    stop(data_name, " contains missing or empty sample names.", call. = FALSE)
  }
  if (anyDuplicated(samples)) {
    stop(data_name, " contains duplicated sample names.", call. = FALSE)
  }
  invisible(NULL)
}

has_default_rownames <- function(x) {
  identical(rownames(x), as.character(seq_len(nrow(x))))
}

validate_expression <- function(x, data_name) {
  if (is.null(x)) {
    return(invisible(NULL))
  }
  if (!(is.matrix(x) || is.data.frame(x))) {
    stop(data_name, " must be a matrix or data frame.", call. = FALSE)
  }
  if (is.null(colnames(x))) {
    stop(data_name, " must have sample names in colnames.", call. = FALSE)
  }
  validate_sample_names(colnames(x), data_name)
  invisible(NULL)
}

validate_metadata <- function(x, data_name) {
  if (is.null(x)) {
    return(invisible(NULL))
  }
  if (!(is.matrix(x) || is.data.frame(x))) {
    stop(data_name, " must be a matrix or data frame.", call. = FALSE)
  }
  if (is.null(rownames(x)) || has_default_rownames(x)) {
    stop(data_name, " must have sample names in rownames.", call. = FALSE)
  }
  validate_sample_names(rownames(x), data_name)
  invisible(NULL)
}

prepare_group <- function(group) {
  if (is.null(group)) {
    return(list(data = NULL, samples = NULL, format = NULL))
  }

  if (is.data.frame(group) || is.matrix(group)) {
    if (ncol(group) != 1L) {
      stop("group must contain exactly one column.", call. = FALSE)
    }
    if (is.null(rownames(group)) || has_default_rownames(group)) {
      stop(
        "A group table must have sample names in rownames.",
        call. = FALSE
      )
    }
    validate_sample_names(rownames(group), "group")
    return(list(
      data = group,
      samples = rownames(group),
      format = if (is.data.frame(group)) "data.frame" else "matrix"
    ))
  }

  if (!is.atomic(group) || !is.null(dim(group)) || is.null(names(group))) {
    stop(
      "group must be a named vector or a one-column table.",
      call. = FALSE
    )
  }
  validate_sample_names(names(group), "group")
  list(data = group, samples = names(group), format = "vector")
}

named_presence <- function(all_samples, observed_samples) {
  result <- all_samples %in% observed_samples
  names(result) <- all_samples
  result
}

align_expression <- function(x, all_samples) {
  if (is.null(x)) {
    return(NULL)
  }

  missing_samples <- setdiff(all_samples, colnames(x))
  if (length(missing_samples)) {
    if (is.data.frame(x)) {
      x[missing_samples] <- lapply(
        missing_samples,
        function(sample) rep(NA, nrow(x))
      )
    } else {
      missing_data <- matrix(
        NA,
        nrow = nrow(x),
        ncol = length(missing_samples),
        dimnames = list(rownames(x), missing_samples)
      )
      x <- cbind(x, missing_data)
    }
  }
  x[, all_samples, drop = FALSE]
}

align_group <- function(group_info, all_samples) {
  x <- group_info$data
  if (is.null(x)) {
    return(NULL)
  }

  if (group_info$format == "vector") {
    result <- x[match(all_samples, names(x))]
    names(result) <- all_samples
    return(result)
  }

  result <- align_metadata(x, all_samples)
  result
}

align_metadata <- function(x, all_samples) {
  if (is.null(x)) {
    return(NULL)
  }

  missing_samples <- setdiff(all_samples, rownames(x))
  if (length(missing_samples)) {
    missing_data <- x[rep(NA_integer_, length(missing_samples)), , drop = FALSE]
    rownames(missing_data) <- missing_samples
    x <- rbind(x, missing_data)
  }
  x[all_samples, , drop = FALSE]
}

subset_bulk_component <- function(x, data_name, samples) {
  if (data_name %in% c("fpkm", "count")) {
    return(x[, samples, drop = FALSE])
  }
  if (is.data.frame(x) || is.matrix(x)) {
    return(x[samples, , drop = FALSE])
  }
  x[samples]
}

choose_subset_assay <- function(object, assay) {
  if (!is.null(assay)) {
    if (length(assay) != 1L || !assay %in% c("fpkm", "count")) {
      stop(".assay must be fpkm or count.", call. = FALSE)
    }
    if (is.null(object[[assay]])) {
      stop(assay, " data are not available.", call. = FALSE)
    }
    return(assay)
  }

  if (!is.null(object$fpkm)) {
    return("fpkm")
  }
  if (!is.null(object$count)) {
    return("count")
  }
  NULL
}

find_subset_variable <- function(object, variable, assay) {
  candidates <- list()

  if (!is.null(object$group)) {
    if (is.data.frame(object$group) || is.matrix(object$group)) {
      group_name <- colnames(object$group)[1L]
      if (variable %in% c("group", group_name)) {
        candidates$group <- object$group[, 1L]
      }
    } else if (identical(variable, "group")) {
      candidates$group <- object$group
    }
  }

  for (data_name in c("phenotype", "survival")) {
    x <- object[[data_name]]
    if (!is.null(x) && variable %in% colnames(x)) {
      candidates[[data_name]] <- x[, variable]
    }
  }

  if (length(candidates) > 1L) {
    stop(
      "Variable '", variable, "' occurs in multiple sample tables: ",
      paste(names(candidates), collapse = ", "),
      call. = FALSE
    )
  }
  if (length(candidates) == 1L) {
    result <- candidates[[1L]]
    names(result) <- object$samples
    return(result)
  }

  if (!is.null(assay) &&
      !is.null(rownames(object[[assay]])) &&
      variable %in% rownames(object[[assay]])) {
    result <- object[[assay]][variable, ]
    names(result) <- object$samples
    return(result)
  }

  stop("Variable or gene not found: ", variable, call. = FALSE)
}

subset_bulk_object <- function(object, samples) {
  for (data_name in c(
    "fpkm", "count", "group", "survival", "phenotype"
  )) {
    if (!is.null(object[[data_name]])) {
      object[[data_name]] <- subset_bulk_component(
        object[[data_name]],
        data_name,
        samples
      )
    }
  }

  object$samples <- samples
  object$present <- lapply(object$present, function(x) x[samples])
  object
}
