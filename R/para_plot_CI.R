#' Visualization of parasitological descriptor with confidence intervals
#'
#' This function generates graphical representations of parasitological estimates (abundance, intensity, or prevalence) including their associated confidence intervals. It supports multiple input formats and automatically detects the response variable and CI structure. The function allows flexible grouping, species filtering, and visualization either as faceted plots or separate panels.
#' The input must be the direct, unmodified output returned by one of the compatible CI functions (e.g., \code{\link[parasiteR]{para_abundance_CI}}, \code{\link[parasiteR]{para_intensity_CI}}, \code{\link[parasiteR]{para_prevalence_CI}}) to ensure proper automatic detection of CIs.
#' Manually renamed, summarized, reshaped, or otherwise restructured tables are not supported, as the function relies on the original descriptor and CI columns to automatically identify the estimates and plot the associated uncertainty.
#' It automatically detects:
#'
#' \itemize{
#'  \item The response variable to be plotted.
#'  \item The structure of CIs, including:
#'  \itemize{
#'    \item Separate columns (Lower_CI, Upper_CI)
#'    \item Method-specific intervals (e.g., exact or Blaker)
#'    \item Combined intervals stored as a single character column (e.g., "min - max")
#' }
#' }
#'
#' Aggregation outputs contain multiple descriptors (e.g., VMR, mean crowding, patchiness, Poulin's D, Hoover index, and k). If descriptor is not specified, para_plot_CI() automatically plots the variance-to-mean ratio (VMR). To visualize any other aggregation index, the corresponding descriptor must be explicitly provided (e.g., descriptor = "poulin_D").
#'
#' When multiple grouping variables are provided in x_var, they are combined into a single factor for visualization. CIs are displayed as vertical error bars, and point estimates are overlaid. When multiple parasite taxa are present, results are displayed using faceting or as separate plots.
#' Interpretation of graphical outputs remains the responsibility of the user.
#'
#' @usage
#' para_plot_CI(para_df, group_vars, sp_cols = NULL, descriptor = NULL,
#'  point_color = "blue", line_size = 1, point_size = 3, n_cols = 1,
#'  include_zeros = TRUE, separate_plots = FALSE, save_fig = "none",
#'  verbose = FALSE)
#'
#' @importFrom rlang := .data
#'
#' @param para_df Data frame returned directly and without modification of the following functions: \code{\link[parasiteR]{para_abundance_CI}}, \code{\link[parasiteR]{para_intensity_CI}}, \code{\link[parasiteR]{para_prevalence_CI}} or \code{\link[parasiteR]{para_aggregation_CI}}.
#' @param group_vars Character vector specifying the variable(s) to be used on the x-axis. Multiple variables will be combined.
#' @param sp_cols Optional vector of parasite taxa to include in the plot. Default is \code{NULL} (all taxa are included).
#' @param descriptor Name of the variable to be plotted on the y-axis. If \code{NULL}, the function automatically detects a suitable variable (e.g., \code{prevalence}, \code{MeanA}, \code{MedA}, \code{MeanI}, \code{MedI}).
#' @param point_color Color of the points. Default is \code{"blue"}.
#' @param line_size Line width of the CI bars. Default is \code{1}.
#' @param point_size Size of the points. Default is \code{3}.
#' @param n_cols Number of columns used in faceted plots. Default is \code{1}.
#' @param include_zeros Logical. If \code{FALSE}, zero values are excluded from the plot. Default is \code{TRUE}.
#' @param separate_plots Logical. If \code{TRUE}, returns a list of plots (one per species). If \code{FALSE}, produces a faceted plot. Default is \code{FALSE}.
#' @param save_fig  Character string indicating the file format used to export the plot in the current working directory. Valid options are \code{"none"} (the plot is not saved), \code{"pdf"}, \code{"jpeg"}, \code{"tiff"}, and \code{"svg"}.
#' @param verbose Logical. If \code{TRUE}, progress messages should be given. Default = \code{FALSE}.

#' @return A ggplot object or a list of ggplot objects representing the estimated values and their CIs.
#' @references
#' Bush, A.O., Lafferty, K.D., Lotz, J.M., Shostak, A.W. (1997). Parasitology meets ecology on its own terms:
#' Margolis revisited. \emph{Journal of Parasitology}, 83(4), 575–583.
#'
#' Reiczigel, J., Marozzi, M., Fabian, I., Rózsa, L. (2019). Biostatistics for parasitologists – a primer to
#' quantitative parasitology. \emph{Trends in Parasitology}, 35(4), 277–281.
#'
#' @author Juan Manuel Cabrera, Exequiel Furlan and Elisa Helman
#'
#' @export

para_plot_CI <- function(para_df, group_vars, sp_cols = NULL, descriptor = NULL,
                         point_color = "blue", line_size = 1, point_size = 3,
                        n_cols = 1, include_zeros = TRUE, separate_plots = FALSE,
                        save_fig= "none", verbose = FALSE){

    MeanA<-NA
    MeanI<-NA
    MedA<-NA
    MedI<-NA
    prevalence<-NA
    .data<-NA

    Lower_bca<-NA
    Lower_perc<-NA
    Upper_bca<-NA
    Upper_perc<-NA

    Lower_wilson<-NA
    Lower_exact<-NA
    Lower_blaker<-NA
    Upper_wilson<-NA
    Upper_exact<-NA
    Upper_blaker<-NA
    Lower_CI<-NA
    Upper_CI<-NA

    Sp<-NA
    CI<-NA
    CI_exact<-NA
    CI_blaker<-NA
    CI_wilson<-NA
    CI_bca<-NA
    CI_perc<-NA

    VMR <- NA
    mean_crowding <- NA
    patchiness <- NA
    poulin_D <- NA
    hoover <- NA
    k <- NA
    Lower_VMI <- NA
    Upper_VMR <- NA
    Lower_MC <- NA
    Upper_MC <- NA
    Lower_patch <- NA
    Upper_patch <- NA
    Lower_D <- NA
    Upper_D <- NA
    Lower_H <- NA
    Upper_H <- NA
    Lower_k <- NA
    Upper_k <- NA
    CI_VMR <- NA
    CI_MC <- NA
    CI_patch <- NA
    CI_D <- NA
    CI_H <- NA
    CI_k <- NA
    current_date<-NA
    file_name<-NA


    # ---------------------------
    # 1. Detectar variable Y
    # ---------------------------
    if (is.null(descriptor)) {
      if ("MeanA" %in% colnames(para_df)) descriptor <- "MeanA"
      else if ("MedA" %in% colnames(para_df)) descriptor <- "MedA"
      else if ("MeanI" %in% colnames(para_df)) descriptor <- "MeanI"
      else if ("MedI" %in% colnames(para_df)) descriptor <- "MedI"
      else if ("prevalence" %in% colnames(para_df)) descriptor <- "prevalence"
      else if ("VMR" %in% colnames(para_df)) {
        descriptor <- "VMR"
        warning("Aggregation data detected. 'VMR' was selected by default. To plot another aggregation index, specify the 'descriptor' argument (e.g., descriptor = 'poulin_D').")
      }
      ##else if ("mean_crowding" %in% colnames(para_df)) descriptor <- "mean_crowding"
      ##else if ("patchiness" %in% colnames(para_df)) descriptor <- "patchiness"
      ##else if ("poulin_D" %in% colnames(para_df)) descriptor <- "poulin_D"
      ##else if ("hoover" %in% colnames(para_df)) descriptor <- "hoover"
      ##else if ("k" %in% colnames(para_df)) descriptor <- "k"
      else stop("No valid response variable found.")
    }

    # ---------------------------
    # 2. Filtrar especies
    # ---------------------------
    if (!is.null(sp_cols)) {
      para_df <- para_df %>%
        dplyr::filter(Sp %in% sp_cols)
    }

    # ---------------------------
    # 3. Detectar CI automáticamente (ROBUSTO)
    # ---------------------------
    descriptor_CI=descriptor
    if(descriptor_CI == "mean_crowding"){descriptor_CI="^mc"}
    if(descriptor_CI == "patchiness"){descriptor_CI="^patch"}
    if(descriptor_CI == "poulin_D"){descriptor_CI="^d_"}
    if(descriptor_CI == "hoover"){descriptor_CI="^h_"}
    # Caso 1: CI ya separadas estándar
    if (any(grepl("(Lower|Upper)", colnames(para_df)))) {
      if (all(!(grepl(descriptor_CI, colnames(para_df), ignore.case = TRUE) & grepl("Lower", colnames(para_df)))))
      {
        lower_ci <- colnames(para_df)[grepl("Lower", colnames(para_df))]
      }
      else{lower_ci <- colnames(para_df)[grepl(descriptor_CI, colnames(para_df), ignore.case = TRUE) & grepl("Lower", colnames(para_df))]}

      if (all(!(grepl(descriptor_CI, colnames(para_df), ignore.case = TRUE) & grepl("Upper", colnames(para_df)))))
      {
        upper_ci <- colnames(para_df)[grepl("Upper", colnames(para_df))]
      }
      else{upper_ci <- colnames(para_df)[grepl(descriptor_CI, colnames(para_df), ignore.case = TRUE) & grepl("Upper", colnames(para_df))]}

    # Caso 2: CI combinada estándar
    } else if (any(grepl("CI", colnames(para_df)))) {

      if (descriptor == "VMR") s<-colnames(para_df)[grepl("vmr_CI_", colnames(para_df))]
      else if (descriptor == "mean_crowding") s<-colnames(para_df)[grepl("mc_CI_", colnames(para_df))]
      else if (descriptor == "patchiness") s<-colnames(para_df)[grepl("patch_CI_", colnames(para_df))]
      else if (descriptor == "poulin_D") s<-colnames(para_df)[grepl("d_CI_", colnames(para_df))]
      else if (descriptor == "hoover") s<-colnames(para_df)[grepl("h_CI_", colnames(para_df))]
      else if (descriptor == "k") s<-colnames(para_df)[grepl("k_CI_", colnames(para_df))]
      else {s<-colnames(para_df)[grepl("CI_", colnames(para_df))]}

        para_df <- para_df %>%
        tidyr::separate(s,
                        into = c(paste0("Lower_",sub("CI_", "", s)),
                                 paste0("Upper_",sub("CI_", "", s))),
                        sep = " - ",
                        convert = TRUE)

      lower_ci <- paste0("Lower_",sub("CI_", "", s))
      upper_ci <- paste0("Upper_",sub("CI_", "", s))
      }else{
      stop("No valid confidence interval columns found.")
    }

    # ---------------------------
    # 4. Convertir a numérico
    # ---------------------------
    para_df <- para_df %>%
      dplyr::mutate(
        !!descriptor := as.numeric(.data[[descriptor]]),
        Lower_CI = as.numeric(.data[[lower_ci]]),
        Upper_CI = as.numeric(.data[[upper_ci]])
      )

    # ---------------------------
    # 5. Filtrar NA
    # ---------------------------
    para_df <- para_df %>%
      dplyr::filter(!is.na(.data[[descriptor]]))

    # ---------------------------
    # 6. Filtrar ceros
    # ---------------------------
    if (!include_zeros) {
      para_df <- para_df %>%
        dplyr::filter(.data[[descriptor]] > 0)
    }

    # ---------------------------
    # 7. Chequeo
    # ---------------------------
    if (nrow(para_df) == 0) {
      stop("No data available to plot after filtering.")
    }

    # ---------------------------
    # 8. Crear variable X
    # ---------------------------
    if (length(group_vars) > 1) {
      para_df <- para_df %>%
        dplyr::mutate(
          X_combined = interaction(!!!dplyr::syms(group_vars), sep = " - ")
        )
      x_plot <- "X_combined"
      x_label <- paste(group_vars, collapse = " - ")
    } else {
      x_plot <- group_vars
      x_label <- group_vars
    }

    # ---------------------------
    # 9. Label Y prolijo
    # ---------------------------
    y_label <- dplyr::case_when(
      descriptor == "prevalence" ~ "Prevalence and CI",
      descriptor == "MeanA" ~ "Mean abundance and CI",
      descriptor == "MedA" ~ "Median abundance and CI",
      descriptor == "MeanI" ~ "Mean intensity and CI",
      descriptor == "MedI" ~ "Median intensity and CI",
      descriptor == "VMR" ~ "Variance-to-mean ratio and CI",
      descriptor == "mean_crowding" ~ "Mean crowding and CI",
      descriptor == "patchiness" ~ "Patchiness and CI",
      descriptor == "poulin_D" ~ "Poulin's D and CI",
      descriptor == "hoover" ~ "Hoover index and CI",
      descriptor == "k" ~ "Negative binomial k and CI",
      TRUE ~ descriptor
    )

    n_sp <- length(unique(para_df$Sp))

    # ---------------------------
    # 10. Función base
    # ---------------------------
    make_plot <- function(df) {
      ggplot2::ggplot(df,
                      ggplot2::aes(x = .data[[x_plot]], y = .data[[descriptor]])
      ) +
        ggplot2::geom_errorbar(
          ggplot2::aes(ymin = Lower_CI, ymax = Upper_CI),
          width = 0.2,
          linewidth = line_size,
          color = "black",
          na.rm = TRUE
        ) +
        ggplot2::geom_point(
          color = point_color,
          size = point_size
        ) +
        ggplot2::theme_minimal() +
        ggplot2::theme(
          axis.text.x = ggplot2::element_text(angle = 45, hjust = 1)
        ) +
        ggplot2::labs(
          title = unique(df$Sp),
          x = x_label,
          y = y_label
        )
    }

    # ---------------------------
    # 11. Una sola especie
    # ---------------------------
    if (n_sp == 1) {
      para_plot <- make_plot(para_df)
      if (verbose) message("Calculation completed")
      if (save_fig!="none"){
        if (save_fig %in% c("jpeg","pdf","tiff","svg")){
          current_date <- Sys.Date()
          file_name <- paste0("para_plot_CI_", current_date, ".", save_fig)
          ggplot2::ggsave(
            filename = file_name,
            plot = para_plot,
            width = 15,
            height = 10,
            units = "cm",
            dpi = 300
          )
          if (verbose) {message("Plot saved in current working directory")}
        }
        else{stop("Invalid image format selected. Please check save_fig parameter.")}
      }
      return(para_plot)
    }

    # ---------------------------
    # 12. Múltiples especies
    # ---------------------------
    if (separate_plots) {

      para_plot <- split(para_df, para_df$Sp) %>% lapply(make_plot)
      if (verbose) {message("Calculation completed")}
      for (item in seq_along(para_plot))
      {
        if (save_fig!="none"){
          message("PLOTEANDO")
          if (save_fig %in% c("jpeg","pdf","tiff","svg")){
            current_date <- Sys.Date()
            file_name <- paste0("para_plot_CI_", item, "_", current_date, ".", save_fig)
            ggplot2::ggsave(
              filename = file_name,
              plot = para_plot[item],
              width = 15,
              height = 10,
              units = "cm",
              dpi = 300
            )
            if (verbose) {
              m<-paste0("Plot ", item, " saved in current working directory")
              message(m)}
          }
          else{stop("Invalid image format selected. Please check save_fig parameter.")}
        }
      }
      return(para_plot)
    }

    # Facet
    para_plot <- ggplot2::ggplot(
      para_df,
      ggplot2::aes(x = .data[[x_plot]], y = .data[[descriptor]])
    ) +
      ggplot2::geom_errorbar(
        ggplot2::aes(ymin = Lower_CI, ymax = Upper_CI),
        width = 0.2,
        linewidth = line_size,
        color = "black",
        na.rm = TRUE
      ) +
      ggplot2::geom_point(
        color = point_color,
        size = point_size
      ) +
      ggplot2::facet_wrap(~ Sp, scales = "free_y", ncol = n_cols) +
      ggplot2::theme_minimal() +
      ggplot2::theme(
        axis.text.x = ggplot2::element_text(angle = 45, hjust = 1)
      ) +
      ggplot2::labs(
        x = x_label,
        y = y_label
      )

    if (verbose) {message("Calculation completed")}

    if (save_fig!="none"){
      if (save_fig %in% c("jpeg","pdf","tiff","svg")){
        current_date <- Sys.Date()
        file_name <- paste0("para_plot_CI_", current_date, ".", save_fig)
        ggplot2::ggsave(
          filename = file_name,
          plot = para_plot,
          width = 15,
          height = 10,
          units = "cm",
          dpi = 300
        )
        if (verbose) {message("Plot saved in current working directory")}
      }
      else{stop("Invalid image format selected. Please check save_fig parameter.")}
    }
    return(para_plot)
  }
