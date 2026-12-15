
#' @title calculate_overlap_undirected
#' @description Calculate the overlap scores between patterns in hotspots
#' @param hotspots A data frame with columns x, y, barcode and pattern names
#' @param patternList A character vector of pattern names to calculate overlap
#' scores for
#' @param method The method to calculate overlap scores. Options are
#' "Szymkiewicz-Simpson", "Jaccard", "Sorensen-Dice", "Ochiai" and "absolute"
#' @details The function calculates the overlap scores between patterns hotspots
#' using the specified method. The default method is "Szymkiewicz-Simpson"
#' overlap coefficient.
#' @return A data frame with columns pattern1, pattern2 and overlapScore
#' @examples
#' hotspots <- data.frame(x = c(1,2,3,4,5),
#'                         y = c(1,2,3,4,5),
#'                         barcode = c("A","B","C","D","E"),
#'                         pattern1 = c("pattern1",NA,"pattern1",NA,"pattern1"),
#'                         pattern2 = c("pattern2","pattern2",NA,NA,"pattern2"))
#' calculate_overlap_undirected(hotspots)
#' calculate_overlap_undirected(hotspots, c("pattern1","pattern2"))
#' @importFrom ggplot2 ggplot geom_tile geom_text theme_minimal
#' @importFrom reshape2 melt
#' @importFrom stats complete.cases
#' @rdname calculate_overlap_undirected
setMethod("calculate_overlap_undirected", "data.frame",
    function(hotspots, patternList = NULL,
             method = c("Szymkiewicz-Simpson", "Jaccard", "Sorensen-Dice",
                        "Ochiai", "absolute")) {
        # SpaceMarkersExperiment inputs are routed by the SME-dispatched
        # method; this data.frame method only sees a hotspots data.frame.

        #stop if more than one method is supplied, do not warn by default
        if (length(method) > 1) {
            method <- method[1]
            message("Only one method can be used at a time. Using ", method)
        }

        if (is.null(patternList)) {
            patternList <- setdiff(colnames(hotspots), c("x", "y", "barcode"))
        } else if (!all(patternList %in% colnames(hotspots))) {
            stop("Pattern names not found in hotspots")
        }

        binarized <- (!is.na(hotspots[, patternList])) * 1
        intersects <- t(binarized) %*% binarized
        nHotspots <- colSums(binarized)
        nHotsP1 <- t(t(nHotspots)) %*% array(1, length(patternList))
        nHotsP2 <- t(nHotsP1)
        overlapScore <- switch(method,
            "Szymkiewicz-Simpson" = intersects / pmin(nHotsP1, nHotsP2),
            "Jaccard" = intersects / (nHotsP1 + nHotsP2 - intersects),
            "Sorensen-Dice" = 2 * intersects / (nHotsP1 + nHotsP2),
            "Ochiai" = intersects / sqrt(nHotsP1 * nHotsP2),
            "absolute" = intersects,
            stop("Method not supported")
        )

        overlapScore[upper.tri(overlapScore, diag = TRUE)] <- NA

        # Melt normalized Jaccard for output
        dfOverlap <- reshape2::melt(overlapScore)
        dfOverlap <- dfOverlap[stats::complete.cases(dfOverlap), ]
        # Due to melting in lower triangular orientation, the column names are flipped
        colnames(dfOverlap) <- c("pattern2", "pattern1", "overlapScore")
        dfOverlap <- dfOverlap[, c(2, 1, 3)]
        return(dfOverlap)
    }
)

#' @title plot_overlap_scores
#' @description Plot the overlap scores between patterns in hotspots
#' @param df A data frame with columns pattern1, pattern2 and overlapScore
#' @param title The title of the plot
#' @param fontsize The font size of the plot
#' @param out The output path for the plot
#' @return A ggplot object
#' @export
#' @examples
#' df <- data.frame(pattern1 = c("pattern1","pattern1","pattern2","pattern2"), 
#'                  pattern2 = c("pattern1","pattern2","pattern1","pattern2"),
#'                  overlapScore = c(0.5,0.7,0.3,0.9))
#' plot_overlap_scores(df)
#' plot_overlap_scores(df, "Overlap Scores", "overlapScores.png", 15)
#' @import ggplot2
#'
plot_overlap_scores <- function(df, title = "Spatial Overlap Scores", out = NULL, fontsize = 15) {
    # SME dispatch: use stored overlap_scores directly (no recomputation).
    if (is(df, "SpaceMarkersExperiment")) {
        ov <- overlap_scores(df)
        if (is.null(ov)) {
            stop("No overlap_scores stored. Run calculate_overlap_undirected(x) or calculate_overlap_directed(x) first.")
        }
        df <- ov
    }

    # Detect shape:
    #   undirected: columns pattern1, pattern2, overlapScore  (symmetric heatmap)
    #   directed:   columns target, source, relAbundance   (source's influence -> "near.<target>")
    cn <- colnames(df)
    if (all(c("pattern1", "pattern2", "overlapScore") %in% cn)) {
        xcol <- "pattern1"; ycol <- "pattern2"; fill <- "overlapScore"
    } else if (all(c("target", "source", "relAbundance") %in% cn)) {
        xcol <- "target"; ycol <- "source"; fill <- "relAbundance"
    } else {
        stop("Unknown overlap_scores shape; expected undirected (pattern1/pattern2/overlapScore) or directed (target/source/relAbundance) columns.")
    }

    p <- ggplot2::ggplot(data = df,
            ggplot2::aes(x = .data[[xcol]], y = .data[[ycol]],
                         fill = .data[[fill]])) +
        ggplot2::geom_tile(color = "black", size = 0.8) +
        ggplot2::geom_text(ggplot2::aes(label = round(.data[[fill]], 2)), size = 6) +
        ggplot2::scale_fill_gradient2(low = "#FFF7EC", mid = "#FDBB84",
                                      high = "#D7301F", midpoint = 0.5) +
        ggplot2::scale_y_discrete(limits = rev,
                                  guide = ggplot2::guide_axis(angle = 45)) +
        ggplot2::theme_minimal() +
        ggplot2::theme(
            axis.text.x = ggplot2::element_text(angle = 45, vjust = 1,
                                                size = fontsize, hjust = 1),
            axis.text.y = ggplot2::element_text(size = fontsize)
        ) +
        ggplot2::coord_fixed() +
        ggplot2::labs(x = NULL, y = NULL, fill = fill, title = title) +
        ggplot2::theme(
            panel.background = ggplot2::element_blank(),
            panel.grid.major = ggplot2::element_blank(),
            panel.border = ggplot2::element_blank()
        )
    if (!is.null(out)) {
        ggplot2::ggsave(filename = out, plot = p)
    }
    p
}

#' @title get_im_scores
#' @description Get the interaction scores for SpaceMarkers
#' @param SpaceMarkers A list returned by
#'   \code{\link{get_pairwise_interacting_genes}} (or a
#'   \code{SpaceMarkersExperiment} with interactions populated).
#' @return A data frame with columns Gene and SpaceMarkersMetric
#' @examples
#' # Minimal mock of the list shape get_pairwise_interacting_genes returns:
#' sm_result <- list(
#'     list(patterns = c("A","B"),
#'          interacting_genes = list(data.frame(
#'              Gene = paste0("G", 1:5),
#'              SpaceMarkersMetric = sort(runif(5), decreasing = TRUE)))),
#'     list(patterns = c("A","C"),
#'          interacting_genes = list(data.frame(
#'              Gene = paste0("G", 1:5),
#'              SpaceMarkersMetric = sort(runif(5), decreasing = TRUE)))))
#' get_im_scores(sm_result)
#' @importFrom stats setNames
#' @rdname get_im_scores
setMethod("get_im_scores", "list", function(SpaceMarkers) {
    # SpaceMarkersExperiment inputs are routed by the SME-dispatched method;
    # this list method only sees a list returned by
    # get_pairwise_interacting_genes().
    smi <- SpaceMarkers[which(sapply(SpaceMarkers, function(x) length(x[['interacting_genes']]))>0)]
    fields <- c('Gene', 'SpaceMarkersMetric')

    imscores <- lapply(seq_along(smi), function(x) {
        df <- smi[[x]][['interacting_genes']][[1]][,fields]
        #rename to metric to its parent item name
        stats::setNames(df, c('Gene', names(smi)[x]))
    })

    imscores <- Reduce(function(x, y) {
                merge(x, y, by="Gene", all=TRUE)
            }, x=imscores, right=FALSE)

    if(is.null(imscores)) {
        imscores <- data.frame(Gene=character(0))
    }
    return(imscores)
})


#' @title plot_im_scores
#' @description Plot the top SpaceMarkers IMScores
#' @param df A data frame with columns Gene and SpaceMarkersMetric
#' @param interaction The interaction to plot
#' @param cutOff The cut off value for the plot
#' @param nGenes The number of genes to plot
#' @param geneText The font size for the gene text
#' @param metricText The font size for the metric text
#' @param increments The increments for the y-axis
#' @param out The output path for the plot
#' @return A \code{ggplot} object showing the top genes ranked by
#'   SpaceMarkersMetric for \code{interaction}.
#' @export
#' @examples
#' df <- data.frame(Gene = paste0("G", 1:20),
#'                  Pattern_1_Pattern_2 = sort(runif(20), decreasing = TRUE))
#' plot_im_scores(df, interaction = "Pattern_1_Pattern_2",
#'                nGenes = 10)
#' @import ggplot2
#' @importFrom stats reorder
#' @importFrom utils head
plot_im_scores <- function(df, interaction, cutOff = 0, nGenes = 20,
    geneText = 12, metricText = 12, increments = 1, out = NULL) {
    # SME dispatch: extract undirected scores from object
    if (is(df, "SpaceMarkersExperiment")) {
        df <- undirected_scores(df)
        if (is.null(df)) stop("No undirected scores found in SpaceMarkersExperiment.")
    }
    df$genes <- df$Gene
    df <- df[order(df[[interaction]], decreasing = TRUE),]
    df <- utils::head(df,nGenes)
    df[[interaction]] <- round(df[[interaction]],2)
    
    p1 <- ggplot2::ggplot(df, ggplot2::aes(x = stats::reorder(Gene,!!sym(interaction)), y = !!sym(interaction))) +
                geom_bar(stat = "identity",
                show.legend = FALSE,
                fill = "blue",      # Background color
                color = "blue") + 
        theme(axis.text.x = element_text(size = metricText, angle=0), axis.text.y = element_text(angle = 0, size = geneText)) +
        xlab("Genes") +
        ylab("SpaceMarkers Metric") +
        ggtitle(interaction) + 
        scale_y_continuous(breaks= seq(0, max(df[[interaction]]),
            by = increments),
            limits = c(0, max(df[[interaction]]) + 0.2)) +
        coord_flip()
    if (!is.null(out)){
        ggplot2::ggsave(filename = out,plot = p1)
    }
    return(p1)
}

# Weighted geometric mean of abs(x), made negative if any x is negative.
# NA if any x is NA.
.signed_geometric_mean <- function(x, w) {
    magnitude <- exp(weighted.mean(log(abs(x)), w))
    if (any(x < 0, na.rm = TRUE)) -magnitude else magnitude
}

#' @title calculate_gene_set_score
#' @description Calculate the mean interaction score for a set of genes
#' @param IMscores A matrix of interaction scores
#' @param gene_sets A list of gene sets, where each set is a vector of gene names
#' @param weighted Logical; if TRUE, gene scores are weighted by their occurrence in multiple gene sets
#' @param method Character; specifies the aggregation method for gene set scores. Options are "geometric_mean" or "arithmetic_mean"
#' @details This function computes mean interaction scores for given gene sets across cell interactions.
#' It supports both geometric and arithmetic means, and can weight gene contributions based on their presence in multiple gene sets.
#'
#' With \code{"geometric_mean"}, a gene set scores negative if any of its genes has
#' a negative score, because a ligand complex needs all of its subunits. The size of
#' the score is the geometric mean of the absolute gene scores. It is not a reliable
#' way to rank negative sets, since stronger positive genes also make it larger.
#' @return A matrix of mean interaction scores for genes in each gene set, with
#' attributes for log p-value sums and number of genes for later fisher combination
#' @examples
#' set.seed(1)
#' IMscores <- data.frame(
#'     gene = rep(paste0("G", 1:6), 2),
#'     effect_size = runif(12),
#'     p.value = runif(12),
#'     cell_interaction = rep(c("A_near_B", "B_near_A"), each = 6))
#' gene_sets <- list(set1 = c("G1","G2","G3"), set2 = c("G4","G5","G6"))
#' calculate_gene_set_score(IMscores, gene_sets = gene_sets,
#'                          method = "arithmetic_mean")
#' @rdname calculate_gene_set_score
setMethod("calculate_gene_set_score", "ANY",
    function(IMscores, gene_sets = NULL, weighted = TRUE,
             method = c("geometric_mean", "arithmetic_mean")) {
    method <- match.arg(method[1], choices = c("geometric_mean", "arithmetic_mean"))

    if (is.null(gene_sets)) {
        stop("'gene_sets' must be provided for non-SpaceMarkersExperiment ",
             "inputs. The NULL default is reserved for the SME method, ",
             "which can derive gene sets from params(x).")
    }

    IMS <- split(IMscores, IMscores$cell_interaction)

    # Pre-calculate gene overlap counts
    # How many complexes does each gene appear in?
    all_genes <- unique(unlist(gene_sets))
    gene_complex_count <- sapply(all_genes, function(g) {
        sum(sapply(gene_sets, function(gs) g %in% gs))
    })

    scores <- matrix(NA, nrow=length(gene_sets), ncol=length(IMS))
    rownames(scores) <- names(gene_sets)
    colnames(scores) <- names(IMS)

    for (i in seq_along(IMS)) {
        temp <- lapply(gene_sets, function(geneSet) {
            if (length(geneSet) == 0) return(NA)
            ims <- IMS[[i]]
            geneSet <- intersect(geneSet, ims$gene)
            if (length(geneSet) == 0) return(NA)

            subset_data <- ims[ims$gene %in% geneSet,]

                        # Calculate uniqueness weight for each gene
            # Weight = 1 / (number of complexes containing this gene)
            if (!weighted) {
                gene_weights <- rep(1, nrow(subset_data))
            } else {
                gene_weights <- 1 / gene_complex_count[subset_data$gene]
                # Normalize weights to sum to number of genes
                # (preserves interpretation of the score)
                gene_weights <- gene_weights * length(gene_weights) / sum(gene_weights)
            }

            # Calculate weighted effect size
            weighted_effect <- switch(method,
                "geometric_mean" = .signed_geometric_mean(subset_data$effect_size, gene_weights),
                "arithmetic_mean" = weighted.mean(subset_data$effect_size, gene_weights),
                stop("Unknown method for gene set score calculation")
                )

            weighted_effect

        })
        scores[,i] <- unlist(temp)
    }

    scores <- .call(scores, 2, as.numeric)
    colnames(scores) <- names(IMS)
    rownames(scores) <- names(gene_sets)
        # Add gene overlap information as an attribute
    attr(scores, "gene_complex_count") <- gene_complex_count

    return(scores)
    }
)


#' @title .pick_image
#' @description The function picks the appropriate histology image file from the
#' spatial directory based on the specified resolution.
#' @param sp_dir path to the spatial directory
#' @param res a character string specifying the resolution of the image
#' @return a character string of the image file name
.pick_image <- function(sp_dir, res) {
  files <- list.files(sp_dir, full.names = TRUE)
  low   <- grep("^tissue_.*lowres.*\\.(png|jpg|jpeg|tif|tiff)$",
                basename(files), ignore.case = TRUE, value = TRUE)
  high  <- grep("^tissue_.*hires.*\\.(png|jpg|jpeg|tif|tiff)$",
                basename(files), ignore.case = TRUE, value = TRUE)
  anyi  <- grep("\\.(png|jpg|jpeg|tif|tiff)$",
                basename(files), ignore.case = TRUE, value = TRUE)
  want <- switch(res,lowres = low,hires  = high,fullres = high)
  if (!length(want)) want <- if (res == "lowres") high else low
  if (!length(want)) want <- anyi
  if (!length(want)) stop("No histology image found in ", sp_dir)
  return(file.path(sp_dir, want[[1]]))
}

#' @title plotSpatialDataOverImage
#' @description This function plots spatial data over the complementary 
#' histology image of varing resolutions
#' @param visiumDir directory with a spatial folder containing 
#' scalefactors_json.json, images (lowres,or hires), and 
#' coordinates (tissue_positons_(list).csv or probe.csv)
#' @param df a dataframe with the features of interest. For example,
#' can behotspots (character), and/or influence (numeric))
#' @param feature_col feature to plot over spots, Default: NULL
#' @param barcode_col barcode column name to match with coordinates,
#' Default: 'barcode'
#' @param resolution Image resoultion to scale coordinates too, 
#' Default: c("lowres", "hires", "fullres")
#' @param version Visium version. Automatically infers from load10XCoords if 
#' NULL,Default: NULL
#' @param colors colors to be displayed over spots. If set to NULL, it
#' automatically colors the spots red for character values and uses viridis for 
#' numeric values. Default: NULL
#' @param point_size size of spots displayed on the plot, Default: 2.5
#' @param stroke thickness of spot outline, Default: 0.05
#' @param alpha Transparency of the spots, Default: 0.5
#' @param title Title displayed on the plot, Default: 'Spatial Heatmap'
#' @param bg_color background color of ggplot box, Default: NULL
#' @param crop crop spatial plot to a zoomed in window, Default: TRUE
#' @param text_size size of text on the plot, Default: 15
#' @return a ggplot object
#' @examples
#' \donttest{
#' # Requires a 10x Visium directory on disk and a per-spot data.frame
#' # with at least `barcode` plus the column referenced by `feature_col`.
#' # Sketch:
#' # df <- data.frame(barcode = c("s1","s2"), Pattern_1 = c(0.2, 0.8))
#' # plot_spatial_data_over_image(visiumDir = "path/to/visium",
#' #                              df = df, feature_col = "Pattern_1")
#' }
#' @export
#' @importFrom rlang sym
#' @importFrom SpaceMarkers load10XCoords
#' @importFrom readbitmap read.bitmap
#' @importFrom viridis scale_fill_viridis
#' @importFrom stats na.omit setNames
#' @importFrom RColorBrewer brewer.pal
#' @importFrom ggplot2 scale_fill_gradientn ggplot annotation_raster 
#' geom_point aes coord_fixed labs theme_bw theme element_rect element_blank
#' @importFrom dplyr mutate rename

plot_spatial_data_over_image <- function(
    visiumDir, df, feature_col, barcode_col="barcode",
    resolution=c("lowres","hires","fullres"), version=NULL, colors=NULL,
    point_size=2.5, stroke=0.05, alpha=0.5, title="Spatial Heatmap",
    bg_color=NULL, crop=TRUE, text_size = 15) {
  resolution <- match.arg(resolution)
  if (is.null(barcode_col)) {
    if (!is.null(rownames(df))) df$barcode <- rownames(df) else
      stop("barcode_col is NULL and df has no rownames.")
  } else if (barcode_col != "barcode") 
    df <- dplyr::rename(
    df, barcode = !!rlang::sym(barcode_col))
  pos <- SpaceMarkers::load10XCoords(visiumDir, resolution, version)
  names(pos) <- c("barcode","y","x"); df <- merge(
    df[, c("barcode", feature_col)], pos, by="barcode")
  img <- readbitmap::read.bitmap(.pick_image(
    file.path(visiumDir, "spatial"), resolution))
  if (crop) {xr <- range(df$x, na.rm=TRUE); yr <- range(df$y, na.rm=TRUE)
  xmin <- max(1L, floor(xr[1])); xmax <- min(ncol(img), ceiling(xr[2]))
  ymin <- max(1L, floor(yr[1])); ymax <- min(nrow(img), ceiling(yr[2]))
  img <- img[ymin:ymax, xmin:xmax,, drop=FALSE]
  df <- dplyr::mutate(df, x_c=x-xmin+1L, y_c=y-ymin+1L)
  xl <- c(0, xmax-xmin+1L); yl <- c(0, ymax-ymin+1L)
  } else {
    df <- dplyr::mutate(df, x_c=x, y_c=y);xl<-c(0, ncol(img));yl<-c(0, nrow(img))}
    p <- ggplot2::ggplot() +
      ggplot2::annotation_raster(as.raster(img), 0, diff(xl), 0, diff(yl)) +
      ggplot2::geom_point(
        data = df,
        ggplot2::aes(x_c, yl[2] - y_c, fill = .data[[feature_col]]),
        shape = 21, color = "black", size = point_size,
        stroke = stroke, alpha = alpha
      ) +
      ggplot2::coord_fixed(xlim = xl, ylim = yl, expand = FALSE) +
      ggplot2::labs(fill = feature_col, x = NULL, y = NULL, title = title) +
      ggplot2::theme_bw(text_size) +
      ggplot2::theme(
        plot.background = if (!is.null(bg_color))
          ggplot2::element_rect(fill = bg_color, color = NA)
        else ggplot2::element_blank()
      )
  if (is.numeric(df[[feature_col]])) {
    p <- p + (if (!is.null(colors)) ggplot2::scale_fill_gradientn(colours=colors)
              else viridis::scale_fill_viridis())
  } else {
    vals <- unique(stats::na.omit(df[[feature_col]]))
    p <- p + if (!is.null(colors)) ggplot2::scale_fill_manual(values=colors) else
      if (length(vals) > 1) ggplot2::scale_fill_manual(values = stats::setNames(
        RColorBrewer::brewer.pal(max(3, min(length(vals), 9)), "Set1")
        [seq_along(vals)], vals)) else ggplot2::scale_fill_manual(values="red")
  }
  return(p)
}

#' @title plot_spatial
#' @description SME-native spatial plot. Extracts coordinates from the
#'   \code{SpaceMarkersExperiment}, looks up \code{feature_col} in colData,
#'   rownames (gene expression), or hotspot metadata, and overlays on the
#'   tissue image if available. If no image is found, plots on a blank
#'   background.
#' @param sme A \code{SpaceMarkersExperiment} object.
#' @param feature_col Character. Name of the feature to plot. Optional when
#'   \code{source = "interaction"} (derived from \code{interaction_patterns}).
#'   Otherwise searched according to \code{source}: \code{colData(sme)},
#'   \code{rownames(sme)} (gene expression), hotspots metadata for the
#'   specified \code{hotspot_type}, or the stored influence map.
#' @param hotspot_type One of \code{"undirected"}, \code{"pattern"},
#'   \code{"influence"}. Selects which hotspot slot \code{plot_spatial()}
#'   reads when \code{source = "hotspots"} (or when \code{source = "auto"}
#'   falls through to hotspots).
#' @param source One of \code{"auto"}, \code{"colData"}, \code{"assay"},
#'   \code{"hotspots"}, \code{"influence_map"}, or \code{"interaction"}.
#'   Selects where \code{feature_col} is resolved.
#'   \itemize{
#'     \item \code{"auto"} (default): \code{colData} → \code{assay} →
#'       \code{hotspots} fall-through.
#'     \item \code{"colData"} / \code{"assay"} / \code{"hotspots"} /
#'       \code{"influence_map"}: force the lookup to a single source.
#'     \item \code{"interaction"}: synthesize a categorical overlay via
#'       \code{\link{overlap_map}} — feature_col is ignored; supply
#'       \code{interaction_patterns} instead.
#'   }
#' @param interaction_patterns Length-2 character vector
#'   \code{c(pat1, pat2)}, required when \code{source = "interaction"}.
#'   Passed to \code{\link{overlap_map}}.
#' @param interaction_label Optional override for the middle label of the
#'   undirected interaction overlay (default \code{"interacting"}); ignored
#'   when directed mode is auto-picked.
#' @param direction For \code{source = "interaction"} in directed mode,
#'   one of \code{"forward"} (default; source = pat1, target = pat2) or
#'   \code{"reverse"} (source = pat2, target = pat1). Ignored in undirected
#'   mode.
#' @param image Optional: a raster or matrix image to overlay. If NULL,
#'   tries \code{imgRaster(sme)}, then the stored \code{visiumDir} from
#'   \code{load10X()}, then falls back to no image.
#' @param resolution Image resolution used when loading from
#'   \code{visiumDir}. Default "lowres".
#' @param point_size,stroke,alpha,title,bg_color,text_size,colors ggplot
#'   aesthetics (see \code{plot_spatial_data_over_image}).
#' @param crop Logical; crop the view to the spot bounding box. Default TRUE.
#' @return A ggplot object.
#' @examples
#' set.seed(1)
#' nb <- 40
#' coord_mat <- matrix(runif(2 * nb), nb, 2,
#'     dimnames = list(paste0("s", seq_len(nb)), c("y", "x")))
#' sme <- SpaceMarkersExperiment(
#'     assays        = list(logcounts = matrix(rpois(5 * nb, 3), nrow = 5,
#'         dimnames = list(paste0("G", 1:5), rownames(coord_mat)))),
#'     colData       = data.frame(Pattern_1 = runif(nb),
#'                                row.names = rownames(coord_mat)),
#'     spatialCoords = coord_mat)
#' plot_spatial(sme, feature_col = "Pattern_1", source = "colData")
#' @export
#' @importFrom SummarizedExperiment assay
#' @importFrom SpatialExperiment spatialCoords imgRaster
plot_spatial <- function(sme, feature_col = NULL,
                         hotspot_type = c("undirected", "pattern", "influence"),
                         source = c("auto", "colData", "assay", "hotspots",
                                    "influence_map", "interaction"),
                         interaction_patterns = NULL,
                         interaction_label = NULL,
                         direction = c("forward", "reverse"),
                         image = NULL,
                         resolution = c("lowres", "hires", "fullres"),
                         colors = NULL, point_size = 2.5, stroke = 0.05,
                         alpha = 0.5, title = feature_col, bg_color = NULL,
                         crop = TRUE, text_size = 15) {
    if (!is(sme, "SpaceMarkersExperiment")) {
        stop("sme must be a SpaceMarkersExperiment.")
    }
    hotspot_type <- match.arg(hotspot_type)
    source <- match.arg(source)
    direction <- match.arg(direction)
    resolution <- match.arg(resolution)

    # When plotting a three-level interaction overlay, feature_col is synthetic
    if (source == "interaction") {
        if (is.null(interaction_patterns) || length(interaction_patterns) != 2L) {
            stop("source='interaction' requires interaction_patterns = c('<pattern1>','<pattern2>').")
        }
        if (is.null(feature_col)) {
            feature_col <- paste(interaction_patterns, collapse = "_vs_")
        }
        if (identical(title, NULL) || identical(title, feature_col)) {
            title <- sprintf("%s interaction", paste(interaction_patterns, collapse = " x "))
        }
    } else if (is.null(feature_col)) {
        stop("feature_col is required for source='", source, "'.")
    }

    # --- Extract feature values keyed by barcode ----------------------------
    # When `source` is "auto" we fall through colData -> assay -> hotspots.
    # Otherwise we look in exactly one place so the caller can force, e.g.,
    # hotspot labels for a feature name that also exists as a colData column.
    barcodes <- colnames(sme)
    feature_vals <- NULL
    lookup_colData <- function() {
        cd <- SummarizedExperiment::colData(sme)
        if (feature_col %in% colnames(cd)) {
            v <- cd[[feature_col]]; names(v) <- barcodes; v
        }
    }
    lookup_assay <- function() {
        if (feature_col %in% rownames(sme)) {
            v <- as.numeric(SummarizedExperiment::assay(sme, "logcounts")[feature_col, ])
            names(v) <- barcodes; v
        }
    }
    lookup_hotspots <- function() {
        hs <- S4Vectors::metadata(sme)$hotspots[[hotspot_type]]
        if (!is.null(hs) && feature_col %in% colnames(hs)) {
            v <- hs[[feature_col]]; names(v) <- hs$barcode; v
        }
    }
    lookup_influence <- function() {
        im <- S4Vectors::metadata(sme)$influence
        if (!is.null(im) && feature_col %in% colnames(im)) {
            v <- im[[feature_col]]; names(v) <- im$barcode; v
        }
    }
    lookup_interaction <- function() {
        # Delegate to the public overlap_map() helper so the plot renders
        # the exact same classification a user would get by calling
        # overlap_map() directly. overlap_map auto-picks directed mode when
        # both pattern and influence hotspots are populated; the direction
        # arg selects which t-test perspective (pat1 near pat2 vs pat1, or
        # pat2 near pat1 vs pat2) to visualize.
        overlap_map(sme,
                    interaction_patterns = interaction_patterns,
                    direction = direction,
                    interaction_label = interaction_label)
    }

    feature_vals <- switch(source,
        auto          = lookup_colData() %||% lookup_assay() %||% lookup_hotspots(),
        colData       = lookup_colData(),
        assay         = lookup_assay(),
        hotspots      = lookup_hotspots(),
        influence_map = lookup_influence(),
        interaction   = lookup_interaction()
    )
    if (is.null(feature_vals)) {
        stop(sprintf(
            "feature_col '%s' not found in source='%s'%s.",
            feature_col, source,
            if (source == "hotspots") sprintf(" (hotspot_type='%s')", hotspot_type) else ""
        ))
    }

    # --- Coordinates --------------------------------------------------------
    # If we have a visiumDir, load coords at the plot-time resolution so that
    # coord scaling matches the image. Otherwise use spatialCoords(sme) as-is.
    vdir <- sme@spacemarkers$params$visiumDir
    if (!is.null(vdir) && dir.exists(file.path(vdir, "spatial"))) {
        coords <- load10XCoords(vdir, resolution)
        names(coords) <- c("barcode", "y", "x")
    } else {
        coords <- as.data.frame(SpatialExperiment::spatialCoords(sme))
        if (ncol(coords) < 2) stop("spatialCoords has fewer than 2 columns.")
        names(coords)[seq_len(2)] <- c("y", "x")
        coords$barcode <- rownames(coords)
        if (is.null(coords$barcode)) coords$barcode <- barcodes
    }

    df <- data.frame(barcode = names(feature_vals),
                     feature = unname(feature_vals),
                     stringsAsFactors = FALSE)
    names(df)[2] <- feature_col
    df <- merge(df, coords, by = "barcode")

    # --- Resolve image ------------------------------------------------------
    img <- NULL
    if (!is.null(image)) {
        img <- image
    } else {
        # Try imgRaster from SpatialExperiment
        img <- tryCatch(SpatialExperiment::imgRaster(sme),
                        error = function(e) NULL)
        if (is.null(img) || length(img) == 0) {
            vdir <- sme@spacemarkers$params$visiumDir
            if (!is.null(vdir) && dir.exists(file.path(vdir, "spatial"))) {
                img <- tryCatch(
                    readbitmap::read.bitmap(.pick_image(
                        file.path(vdir, "spatial"), resolution)),
                    error = function(e) NULL)
            }
        }
    }

    # --- Crop and build plot ------------------------------------------------
    if (!is.null(img)) {
        img_mat <- if (is.matrix(img) || length(dim(img)) == 3) img else as.matrix(img)
        nc <- if (length(dim(img_mat)) >= 2) ncol(img_mat) else length(img_mat)
        nr <- if (length(dim(img_mat)) >= 2) nrow(img_mat) else 1L
        if (crop) {
            xr <- range(df$x, na.rm = TRUE); yr <- range(df$y, na.rm = TRUE)
            xmin <- max(1L, floor(xr[1])); xmax <- min(nc, ceiling(xr[2]))
            ymin <- max(1L, floor(yr[1])); ymax <- min(nr, ceiling(yr[2]))
            img_mat <- if (length(dim(img_mat)) == 2L) {
                img_mat[ymin:ymax, xmin:xmax, drop = FALSE]
            } else {
                img_mat[ymin:ymax, xmin:xmax, , drop = FALSE]
            }
            df <- dplyr::mutate(df, x_c = x - xmin + 1L, y_c = y - ymin + 1L)
            xl <- c(0, xmax - xmin + 1L); yl <- c(0, ymax - ymin + 1L)
        } else {
            df <- dplyr::mutate(df, x_c = x, y_c = y)
            xl <- c(0, nc); yl <- c(0, nr)
        }
        p <- ggplot2::ggplot() +
            ggplot2::annotation_raster(as.raster(img_mat), 0, diff(xl), 0, diff(yl))
    } else {
        # No image: use data extents. Shift x/y to start at 0 so the
        # `yl[2] - y_c` flip used in the geom_point aes() lands inside
        # ylim instead of being clipped (Copilot review, R/utils.R:623).
        df <- dplyr::mutate(df,
                            x_c = x - min(x, na.rm = TRUE),
                            y_c = y - min(y, na.rm = TRUE))
        xl <- c(0, max(df$x_c, na.rm = TRUE))
        yl <- c(0, max(df$y_c, na.rm = TRUE))
        p <- ggplot2::ggplot()
    }

    p <- p +
        ggplot2::geom_point(
            data = df,
            ggplot2::aes(x_c, yl[2] - y_c, fill = .data[[feature_col]]),
            shape = 21, color = "black", size = point_size,
            stroke = stroke, alpha = alpha) +
        ggplot2::coord_fixed(xlim = xl, ylim = yl, expand = FALSE) +
        ggplot2::labs(fill = feature_col, x = NULL, y = NULL, title = title) +
        ggplot2::theme_bw(text_size) +
        ggplot2::theme(
            plot.background = if (!is.null(bg_color))
                ggplot2::element_rect(fill = bg_color, color = NA)
            else ggplot2::element_blank()
        )

    if (is.numeric(df[[feature_col]])) {
        p <- p + (if (!is.null(colors))
                    ggplot2::scale_fill_gradientn(colours = colors)
                  else viridis::scale_fill_viridis())
    } else {
        vals <- unique(stats::na.omit(df[[feature_col]]))
        p <- p + if (!is.null(colors))
                    ggplot2::scale_fill_manual(values = colors)
                 else if (length(vals) > 1)
                    ggplot2::scale_fill_manual(values = stats::setNames(
                        RColorBrewer::brewer.pal(max(3, min(length(vals), 9)),
                                                 "Set1")[seq_along(vals)], vals))
                 else ggplot2::scale_fill_manual(values = "red")
    }
    return(p)
}



# TRUE where a gene symbol is NA, empty or only whitespace
.is_blank <- function(x) is.na(x) | !nzchar(trimws(x))

#' @title calculate_lr_scores
#' @description Calculate L-R pair scores using Fisher's method
#' @param ligand_scores Output from getGeneSetScore for ligands
#' @param receptor_scores Output from getGeneSetScore for receptors
#' @param lr_pairs Data frame with columns 'ligand' and 'receptor'
#' @param ligand_test Character; how the geometric mean treats negative ligand
#' scores, i.e. ligands that are lower near the target. "greater" (default) sets
#' the L-R score to 0; "two.sided" gives the L-R score a negative sign. Ignored by
#' "arithmetic_mean".
#' @param method Character; specifies the aggregation method for L-R scores. Options are "
#' geometric_mean" or "arithmetic_mean"
#' @param weighted Logical; if TRUE, L-R scores are weighted by their occurrence in
#' multiple L-R pairs
#' @details This function computes L-R pair scores by combining ligand and receptor
#' overexpression scores using either geometric or arithmetic mean. It can also
#' weight L-R pairs based on their presence in multiple pairs to reduce bias from
#' promiscuous ligands or receptors. When \code{weighted = TRUE}, pairs with a
#' blank or \code{NA} \code{ligand.symbol} or \code{receptor.symbol} are left out
#' of the weighting and score \code{NA}, with a warning.
#'
#' An L-R score of 0 means no evidence that the ligand is raised near the target
#' cell type, not that the cell types do not interact. \code{NA} means the score
#' could not be calculated.
#' @return Data frame with L-R scores and p-values
#' @examples
#' set.seed(1)
#' lr_pairs <- data.frame(
#'     ligand          = c("L1", "L2"),
#'     receptor        = c("R1", "R2"),
#'     ligand.symbol   = c("L1", "L2"),
#'     receptor.symbol = c("R1", "R2"),
#'     row.names       = c("L1_R1", "L2_R2"))
#' ls <- matrix(runif(4), 2, 2,
#'              dimnames = list(rownames(lr_pairs),
#'                              c("A_near_B", "B_near_A")))
#' rs <- matrix(runif(4), 2, 2,
#'              dimnames = list(rownames(lr_pairs), c("A", "B")))
#' calculate_lr_scores(ls, rs, lr_pairs = lr_pairs,
#'                     method = "arithmetic_mean", weighted = FALSE)
#' @rdname calculate_lr_scores
setMethod("calculate_lr_scores", "ANY",
    function(ligand_scores, receptor_scores = NULL, lr_pairs = NULL,
             ligand_test = NULL, method = "geometric_mean",
             weighted = TRUE) {

    method <- match.arg(method[1], choices = c("geometric_mean", "arithmetic_mean"))
       # parameter checks
    ligand_test <- match.arg(ligand_test[1], choices = c("greater", "two.sided"))
    
    ## Scoring ligand overexpression near target cell type and receptor overexpression in target cell type
    if (!all(grepl("near",colnames(receptor_scores)))) {
        target_cells <- gsub("^.*_","",colnames(ligand_scores))
        if (!any(target_cells %in% colnames(receptor_scores))) {
            stop("Receptor scores do not have expected cell type names in column names.")
        }
        ligand_cols <- colnames(ligand_scores)[grepl(paste0("near_(", paste(target_cells, collapse="|"), ")"), colnames(ligand_scores))]
        names(ligand_cols) <- ligand_cols
        # Map ligand columns to receptor columns
        mapped_receptor_cols <- sapply(ligand_cols, function(lc) gsub("^.*_","",lc))
        names(mapped_receptor_cols) <- ligand_cols
        lr_scores <- matrix(0, nrow=nrow(lr_pairs), ncol=length(ligand_cols))
        if (weighted) {
            # Pairs missing a symbol get NA weights (and so NA scores). Keep them
            # out of the counts and sums, or they turn every other weight NA.
            complete <- !(.is_blank(lr_pairs$ligand.symbol) | .is_blank(lr_pairs$receptor.symbol))
            if (!all(complete)) {
                warning(sum(!complete), " of ", length(complete), " LR pairs have a missing ",
                        "ligand.symbol or receptor.symbol; their LR scores will be NA.")
            }
            pair_weights <- function(symbols) {
                symbols <- as.character(symbols)
                w <- rep(NA_real_, length(symbols))
                w[complete] <- 1 / as.numeric(table(symbols[complete])[symbols[complete]])
                matrix(w * sum(complete) / sum(w[complete]), ncol=1)
            }
            ligand_weights <- pair_weights(lr_pairs$ligand.symbol)
            receptor_weights <- pair_weights(lr_pairs$receptor.symbol)
            rownames(ligand_weights) <- rownames(receptor_weights) <- rownames(lr_pairs)
            weights <- cbind(ligand_weights, receptor_weights)
            colnames(weights) <- c("ligand_weights", "receptor_weights")
            rownames(weights) <- rownames(lr_pairs)
        } else {
            weights <- matrix(1, nrow=nrow(lr_pairs), ncol=2)
            colnames(weights) <- c("ligand_weights", "receptor_weights")
            rownames(weights) <- rownames(lr_pairs)
        }

        lr_scores <- matrix(NA, nrow=nrow(lr_pairs), ncol=length(ligand_cols))
        rownames(lr_scores) <- rownames(lr_pairs)
        mapped_lr_cols <- gsub("near_","to_",ligand_cols)
        names(mapped_lr_cols) <- ligand_cols
        colnames(lr_scores) <- mapped_lr_cols
            
        for (i in seq_along(ligand_cols)) {
            lc <- ligand_cols[i]
            rc <- mapped_receptor_cols[i]
            scores <- cbind(ligand_scores[,lc], receptor_scores[,rc])
            colnames(scores) <- c("ligand_score", "receptor_score")
            rownames(scores) <- rownames(lr_pairs)
            # log() needs non-negative scores, so the geometric mean is taken on
            # the ligand magnitude and the sign is handled separately.
            ligand_sign <- 1
            if (method == "geometric_mean") {
                if (ligand_test == "greater") {
                    scores[,"ligand_score"] <- pmax(scores[,"ligand_score"], 0)
                } else {
                    ligand_sign <- sign(scores[,"ligand_score"])
                    scores[,"ligand_score"] <- abs(scores[,"ligand_score"])
                }
            }
            lr_scores[,i] <- switch(method,
                "geometric_mean" = ligand_sign * exp(sapply(rownames(scores), function(r) {weighted.mean(log(scores[r, ]), w=weights[r,])})),
                "arithmetic_mean" = sapply(rownames(scores), function(r) {weighted.mean(scores[r, ], w=weights[r,])}),
                stop("Unknown method for L-R score calculation")
            )
        }
        colnames(lr_scores) <- mapped_lr_cols
        rownames(lr_scores) <- rownames(lr_pairs)
        return(lr_scores)
    } else {
        stop("Receptor scores have been calculated using calculate_gene_set_score (overexpression) of receptors near source cell; use calculate_gene_set_specificity for receptors instead.")
    }

    }
)

#' Calculate Gene Set Specificity Scores
#' @title calculate_gene_set_specificity
#' @description
#' This function computes specificity scores for given gene sets across cell types or spatial patterns.
#' It uses fold-change scores and p-values to weight gene contributions, and supports both geometric and arithmetic means.
#'
#' @param data A numeric matrix or data frame of gene expression values (genes x samples).
#' @param spPatterns A data frame or matrix containing spatial pattern information, with columns for cell types and optionally "x", "y", "barcode".
#' @param gene_sets A named list of character vectors, where each vector contains gene names for a gene set.
#' @param weighted Logical; if TRUE, gene scores are weighted by their occurrence in multiple gene sets.
#' @param method Character; specifies the aggregation method for gene set scores. Options are "geometric_mean" or "arithmetic_mean".
#'
#' @return A numeric matrix of gene set specificity scores (gene sets x cell types).
#'
#' @details
#' - Genes not present in the data are excluded.
#' - Genes with all zero expression are removed.
#' - Fold-change scores and p-values are calculated using `.calculate_all_fc_scores`.
#' - Scores are normalized and weighted by p-value significance.
#' - For each gene set, scores are aggregated using the specified method and gene weights.
#'
#' @examples
#' set.seed(1)
#' nb <- 30
#' counts <- matrix(rpois(6 * nb, 3), nrow = 6,
#'     dimnames = list(paste0("G", 1:6), paste0("s", seq_len(nb))))
#' spPatterns <- data.frame(
#'     barcode = paste0("s", seq_len(nb)),
#'     x = runif(nb), y = runif(nb),
#'     A = runif(nb), B = runif(nb))
#' gene_sets <- list(set1 = c("G1","G2"), set2 = c("G4","G5"))
#' calculate_gene_set_specificity(counts, spPatterns, gene_sets,
#'                                method = "arithmetic_mean")
#' @rdname calculate_gene_set_specificity
setMethod("calculate_gene_set_specificity", "ANY",
    function(data, spPatterns = NULL, gene_sets = NULL, weighted = TRUE,
             method = c("geometric_mean", "arithmetic_mean")) {
    method <- match.arg(method[1], choices = c("geometric_mean", "arithmetic_mean"))
    if (is.null(gene_sets)) {
        stop("'gene_sets' must be provided for non-SpaceMarkersExperiment ",
             "inputs. The NULL default is reserved for the SME method, ",
             "which can derive gene sets from params(x).")
    }
    if (is.null(spPatterns)) {
        stop("'spPatterns' must be provided for non-SpaceMarkersExperiment ",
             "inputs (cell-type fractions per spot are required to bin ",
             "high vs low expressors).")
    }
    genes <- unique(unlist(gene_sets))
    genes <- intersect(genes, rownames(data))
    if (length(genes) == 0) {
        stop("No genes from gene sets found in data")
    }
    expr <- data[genes, , drop = FALSE]
    expr[is.na(expr)] <- 0

    expr <- expr[apply(expr, 1, function(x) any(x > 0)), , drop = FALSE]
    
    genes <- rownames(expr)

    gene_complex_count <- sapply(genes, function(g) {
        sum(sapply(gene_sets, function(gs) g %in% gs))
    })
    if (weighted) {
        gene_weights <- 1 / gene_complex_count[genes]
            # (preserves interpretation of the score)
        gene_weights <- gene_weights * length(gene_weights) / sum(gene_weights)
    } else {
        gene_weights <- rep(1, length(genes))
    }
    names(gene_weights) <- genes
            # (preserves interpretation of the score)

    if (nrow(expr) == 0) {
        return(matrix(0, nrow=length(gene_sets), ncol=ncol(spPatterns)))
    }

    # Group by cell type
    patnames <- setdiff(colnames(spPatterns),c("x","y","barcode"))
    cell_types <- unique(patnames)

    # Initialize result matrix
    gene_set_scores <- matrix(0, nrow = length(gene_sets), ncol = length(cell_types))
    rownames(gene_set_scores) <- names(gene_sets)
    colnames(gene_set_scores) <- cell_types

    gene_scores <- .calculate_all_fc_scores(expr, spPatterns, low_thr = 0.2, high_thr = 0.8)


    for (gene_set in names(gene_sets)) {
        genes <- gene_sets[[gene_set]]
        valid_genes <- intersect(genes, rownames(gene_scores))
        if (length(valid_genes) > 1) {
            
            # Calculate weighted scores
            gene_set_scores[gene_set, ] <- switch(method,
                "geometric_mean" = exp(apply(log(gene_scores[valid_genes, ]), 2, weighted.mean, w = gene_weights[valid_genes])),
                "arithmetic_mean" = apply(gene_scores[valid_genes, ], 2, weighted.mean, w = gene_weights[valid_genes]),
                stop("Unknown method for gene set score calculation")
            )
        } else if (length(valid_genes) == 1) {
        gene_set_scores[gene_set, ] <- gene_scores[valid_genes, ]
        } else {
        gene_set_scores[gene_set, ] <- 0
        }
    }

    return(gene_set_scores)
    }
)

.calculate_fc_score <- function(expr, spPatterns, gene, ct,
                              low_thr = 0.2, high_thr = 0.8) {

  # Get thresholds
  vals     <- spPatterns[, ct]
  low_val  <- quantile(vals, probs = low_thr,  na.rm = TRUE)
  high_val <- quantile(vals, probs = high_thr, na.rm = TRUE)

  # Get high and low bins
  # Strict '<' / '>' preserves prior behaviour for well-spread cell types.
  # Relax to inclusive bounds ONLY when the quantile lands on the min/max
  # (zero-inflation), so the boundary mass forms a non-empty group.
  low_bins  <- if (low_val  <= min(vals, na.rm = TRUE)) which(vals <= low_val)  else which(vals < low_val)
  high_bins <- if (high_val >= max(vals, na.rm = TRUE)) which(vals >= high_val) else which(vals > high_val)

  # Calculate means
  mean_high <- mean(expr[gene, high_bins])
  mean_low <- mean(expr[gene, low_bins])
  
  # Log fold change
  lfc <- mean_high - mean_low
  
  # Get p-value
  if (!is.finite(low_val) || !is.finite(high_val) || high_val <= low_val) {
    score <- NA; attr(score, "p_value") <- 1; return(score)
  }
  w_test <- wilcox.test(as.matrix(expr[gene, high_bins]), as.matrix(expr[gene, low_bins]))

  score <- lfc
  attr(score, "p_value") <- w_test$p.value
  return(score)
}

# Wrapper for all genes and cell types
# importFrom BiocParallel bplapply
.calculate_all_fc_scores <- function(expr, spPatterns, 
                                    low_thr = 0.2, high_thr = 0.9, ..., workers = NULL) {

  genes <- rownames(expr)
  cell_types <- setdiff(colnames(spPatterns), c("x", "y", "barcode"))
  
  # Initialize results
  score_matrix <- matrix(NA, nrow = length(genes), ncol = length(cell_types))
  rownames(score_matrix) <- genes
  colnames(score_matrix) <- cell_types
  
  gene_scores <- lfc_matrix <- p_values <- score_matrix
  use_biocparallel <- requireNamespace("BiocParallel", quietly = TRUE)
  # Calculate for each combination
  if (!use_biocparallel) {
    for (i in seq_along(genes)) {
        for (ct in cell_types) {
            result <- .calculate_fc_score(expr, spPatterns, 
                                    genes[i], ct,
                                    low_thr, high_thr)
            lfc_matrix[i, ct] <- result
            p_values[i, ct] <- attr(result, "p_value")
        }
    }
  } else {
    if (is.null(workers) || workers < 1) {
        workers <- BiocParallel::bpworkers(BiocParallel::bpparam())
    }
    lfc <- BiocParallel::bplapply(cell_types, function(ct) {
        lfc_col <- p_val_col <- numeric(length(genes))
        names(lfc_col) <- names(p_val_col) <- genes
        for (i in seq_along(genes)) {
            result <- .calculate_fc_score(expr, spPatterns, 
                                genes[i], ct,
                                low_thr, high_thr)
            lfc_col[i] <- result
            p_val_col[i] <- attr(result, "p_value")
        }
        return(list(lfc = lfc_col, p_value = p_val_col))
    })
    for (i in seq_along(cell_types)) {
        ct <- cell_types[i]
        lfc_matrix[, ct] <- lfc[[i]]$lfc
        p_values[, ct] <- lfc[[i]]$p_value
    }
  }
    p_adj <- apply(p_values,2,p.adjust,method="BH")
    p_weights <- 1 / (1 + exp(2 * (log10(p_adj) - log10(0.05))))

    norm_scores <- 1/(1 + exp(-40 * (lfc_matrix-median(lfc_matrix[lfc_matrix>0], na.rm = TRUE))))
    gene_scores <- norm_scores * p_weights
    gene_scores[is.na(gene_scores)] <- 0
    attr(gene_scores,"p_values") <- p_values
    attr(gene_scores,"p_adj") <- p_adj
    attr(gene_scores,"p_weights") <- p_weights
    attr(gene_scores,"lfc") <- lfc_matrix
  return(gene_scores)
}

.call <- function(x, MARGIN = NULL, FUN, ...) {
    # Save attributes
    saved_attrs <- attributes(x)

    # Apply function
    if (is.null(MARGIN)) {
        result <- FUN(x, ...)
    } else {
        result <- apply(x, MARGIN, FUN, ...)
    }

    # Restore custom attributes
    for (attr_name in names(saved_attrs)) {
        attr(result, attr_name) <- saved_attrs[[attr_name]]
    }

    return(result)
}


#' @title Combine LR / ligand / receptor score matrices into a long table
#'
#' @description
#' Take the three matrices produced by \code{\link{calculate_lr_scores}} +
#' \code{\link{calculate_gene_set_score}} +
#' \code{\link{calculate_gene_set_specificity}} and reshape them into a
#' single long-format data frame keyed by interaction and source/target
#' cell-type pair. Ligand and receptor gene names are pulled from
#' \code{lrpairs}; multi-gene complexes are flattened with underscores.
#'
#' Column names in \code{ligand_scores} that start with \code{near_} are
#' converted to \code{to_} so they line up with the LR-score columns.
#'
#' Missing LR scores are kept as \code{NA} (not coerced to 0). Callers
#' choosing to plot zero-score interactions should filter or impute
#' explicitly.
#'
#' @note Cell-type names must not contain the substrings \code{"_to_"} or
#'   \code{"_and_"}; the function parses cell types out of column-name
#'   keys built from those separators.
#'
#' @param lrscores Numeric matrix of LR scores. Rows are interaction IDs
#'   (matching \code{rownames(lrpairs)}); columns are
#'   \code{source_to_target} cell-type pairs (e.g. \code{"B_to_Plasma"}).
#' @param ligand_scores Numeric matrix of ligand scores; same rows as
#'   \code{lrscores}; columns may be \code{near_} or \code{to_}-style and
#'   are normalised to \code{to_}.
#' @param receptor_scores Numeric matrix of receptor scores. Rows match
#'   \code{lrscores}; columns are single cell-type names (e.g.
#'   \code{"Plasma"}).
#' @param lrpairs Data frame with \code{ligand} and \code{receptor}
#'   columns and row names equal to interaction IDs.
#' @param complex_sep Separator used inside \code{lrpairs$ligand} and
#'   \code{lrpairs$receptor} for multi-gene complexes (e.g.
#'   \code{", "}). Replaced with \code{"_"} in the output.
#'
#' @return A data frame with one row per interaction × source/target
#'   pair, containing:
#'   \describe{
#'     \item{\code{source_cell_type}}{Source cell type.}
#'     \item{\code{ligand}}{Ligand gene(s), underscore-separated.}
#'     \item{\code{receptor}}{Receptor gene(s), underscore-separated.}
#'     \item{\code{target_cell_type}}{Target cell type.}
#'     \item{\code{ligand_score}}{From \code{ligand_scores}.}
#'     \item{\code{receptor_score}}{From \code{receptor_scores}.}
#'     \item{\code{score}}{LR score from \code{lrscores}.}
#'     \item{\code{interaction}}{Interaction ID (rowname of
#'       \code{lrpairs}).}
#'     \item{\code{source_to_target}}{Convenience
#'       \code{paste0(source_cell_type, "_to_", target_cell_type)}.}
#'   }
#'
#' @examples
#' lrpairs <- data.frame(
#'     ligand   = c("L1", "L2"),
#'     receptor = c("R1, R2", "R3"),
#'     row.names = c("L1_R1_R2", "L2_R3"))
#' lr <- matrix(c(0.4, 0.7, 0.1, NA),
#'              nrow = 2, dimnames = list(rownames(lrpairs),
#'                                        c("A_to_B", "B_to_A")))
#' lig <- matrix(c(0.5, 0.6, 0.2, 0.3),
#'               nrow = 2, dimnames = list(rownames(lrpairs),
#'                                         c("A_near_B", "B_near_A")))
#' rec <- matrix(c(0.7, 0.8, 0.9, 0.6),
#'               nrow = 2, dimnames = list(rownames(lrpairs),
#'                                         c("A", "B")))
#' create_lr_dataframe(lr, lig, rec, lrpairs)
#'
#' @importFrom reshape2 melt
#' @importFrom dplyr inner_join select
#' @export
create_lr_dataframe <- function(lrscores, ligand_scores, receptor_scores,
                                lrpairs, complex_sep = ", ") {
    # LR scores -> long
    lr_long <- reshape2::melt(as.matrix(lrscores),
                              varnames = c("interaction", "source_to_target"),
                              value.name = "score")
    lr_long$lr_cell <- paste0(lr_long$interaction, "_and_",
                              lr_long$source_to_target)

    # Ligand scores -> long; normalise "near_" -> "to_" so the join key
    # matches lr_long.
    ligand_long <- reshape2::melt(as.matrix(ligand_scores),
                                  varnames = c("interaction",
                                               "source_to_target"),
                                  value.name = "ligand_score")
    ligand_long$source_to_target <- gsub("near_", "to_",
                                         ligand_long$source_to_target)
    ligand_long$lr_cell <- paste0(ligand_long$interaction, "_and_",
                                  ligand_long$source_to_target)

    lr_ligand <- dplyr::inner_join(
        dplyr::select(lr_long, -"source_to_target", -"interaction"),
        dplyr::select(ligand_long, -"source_to_target", -"interaction"),
        by = "lr_cell")

    # Recover columns from the lr_cell key.
    lr_ligand$interaction <- sub("_and_.*$", "", lr_ligand$lr_cell)
    lr_ligand$source_cell_type <- sub("^.*_and_(.*)_to_.*$", "\\1",
                                      lr_ligand$lr_cell)
    lr_ligand$target_cell_type <- sub("^.*_to_", "", lr_ligand$lr_cell)

    # Receptor scores -> long; merge by (interaction, target_cell_type).
    receptor_long <- reshape2::melt(as.matrix(receptor_scores),
                                    varnames = c("interaction",
                                                 "target_cell_type"),
                                    value.name = "receptor_score")
    receptor_long$lr_target <- paste0(receptor_long$interaction, "_and_",
                                      receptor_long$target_cell_type)
    lr_ligand$lr_target <- paste0(lr_ligand$interaction, "_and_",
                                  lr_ligand$target_cell_type)

    lr_receptor <- dplyr::inner_join(
        lr_ligand,
        dplyr::select(receptor_long, -"target_cell_type", -"interaction"),
        by = "lr_target")

    # Attach ligand/receptor gene names from lrpairs.
    lrpairs$interaction <- rownames(lrpairs)
    final <- dplyr::inner_join(lr_receptor, lrpairs, by = "interaction")

    # Flatten complexes (e.g. "TGFBR1, TGFBR2" -> "TGFBR1_TGFBR2").
    final$ligand   <- gsub(complex_sep, "_", final$ligand,   fixed = TRUE)
    final$receptor <- gsub(complex_sep, "_", final$receptor, fixed = TRUE)

    final <- dplyr::select(final,
                           "source_cell_type", "ligand", "receptor",
                           "target_cell_type",
                           "ligand_score", "receptor_score",
                           "score", "interaction")
    final$source_to_target <- paste0(final$source_cell_type, "_to_",
                                     final$target_cell_type)
    final
}
