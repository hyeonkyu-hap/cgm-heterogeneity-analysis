# Shared manuscript presentation, loaded by the workbench R execution wrapper.
# Geometry unit conversion: ggplot2 linewidth/size in mm; JSON text/lines in pt.
# Tests, fitted models, data and numeric scale limits are not modified.
cgm_load_style <- function(path) {
  if (!requireNamespace("jsonlite", quietly=TRUE)) stop("Install R package jsonlite for shared plot style")
  CGM_STYLE <<- jsonlite::fromJSON(path, simplifyVector=TRUE)
  CGM_PHENOTYPE <<- unlist(CGM_STYLE$phenotype)
  CGM_VISITS <<- unlist(CGM_STYLE$visits)
  CGM_CLINICAL <<- unlist(CGM_STYLE$clinical_status)
  invisible(CGM_STYLE)
}

cgm_plot_family <- function(p) {
  geoms <- vapply(p$layers, function(x) class(x$geom)[1], character(1))
  if (any(grepl("Violin",geoms))) return("violin")
  if (any(grepl("Tile|Raster",geoms))) return("heatmap")
  if (any(grepl("Ribbon|Smooth",geoms))) return("trend")
  if (any(grepl("Col|Bar",geoms))) return("bar")
  if (any(grepl("Errorbar|Pointrange|Linerange",geoms))) return("forest")
  "landscape"
}

cgm_style_plot <- function(p) {
  if (!inherits(p,"ggplot")) return(p)
  s <- CGM_STYLE; f <- s$font; mm <- 72.27/25.4
  family <- cgm_plot_family(p)
  trend <- identical(family,"trend")
  grid <- ggplot2::element_line(colour=s$axes$grid_color, linewidth=s$axes$grid_linewidth/mm)
  theme <- ggplot2::theme_minimal(base_size=f$body, base_family=f$family) +
    ggplot2::theme(text=ggplot2::element_text(family=f$family,face="plain",colour="black"),
      plot.title=ggplot2::element_text(size=f$title,face="plain"),
      plot.subtitle=ggplot2::element_text(size=f$annotation,face="plain"),
      plot.caption=ggplot2::element_text(size=f$annotation,face="plain"),
      plot.tag=ggplot2::element_text(size=f$panel_label,face="bold"),
      axis.title=ggplot2::element_text(size=f$axis_label,face="plain"),
      axis.text=ggplot2::element_text(size=f$tick,face="plain",colour="black"),
      axis.line=ggplot2::element_line(colour=if(trend) s$trend$axes_color else s$axes$color,
                                    linewidth=s$axes$linewidth/mm),
      axis.ticks=ggplot2::element_blank(), panel.grid.minor=ggplot2::element_blank(),
      panel.grid.major=if(family %in% c("trend","heatmap")) ggplot2::element_blank() else grid,
      panel.grid.major.x=if(family %in% c("bar","violin")) ggplot2::element_blank() else grid,
      legend.title=ggplot2::element_text(size=f$legend,face="plain"),
      legend.text=ggplot2::element_text(size=f$legend,face="plain"),
      strip.text=ggplot2::element_text(size=f$title,face="plain"),
      strip.background=ggplot2::element_blank(),
      plot.background=ggplot2::element_rect(fill="white",colour=NA),
      panel.background=ggplot2::element_rect(fill="white",colour=NA))
  if (family %in% c("trend","heatmap")) theme <- theme +
    ggplot2::theme(panel.grid.major.x=ggplot2::element_blank(),panel.grid.major.y=ggplot2::element_blank())
  if (family == "violin") theme <- theme +
    ggplot2::theme(axis.text.x=ggplot2::element_text(angle=90,hjust=1,vjust=.5))
  # Patchwork's & operator recursively applies theme to all constituent panels.
  is_patchwork <- inherits(p,"patchwork")
  if (is_patchwork) p$patches$plots <- lapply(p$patches$plots,cgm_style_plot)
  p <- p + theme
  for (i in seq_along(p$layers)) {
    layer <- p$layers[[i]]; geom <- class(layer$geom)[1]
    # Preserve data-mapped sizes/widths; only normalize constant presentation.
    mapped <- unique(c(names(p$mapping), names(layer$mapping)))
    if (grepl("Point$",geom) && !("size" %in% mapped)) {
      area <- if(trend) s$trend$point_area else if(family=="forest") s$forest$point_size^2 else if(family=="violin") s$violin$point_area else s$landscape$point_area
      layer$aes_params$size <- sqrt(area)/mm
      if (trend) layer$aes_params$alpha <- s$trend$point_alpha
      if (family=="violin") layer$aes_params$alpha <- s$violin$point_alpha
      if (family=="landscape") {
        layer$aes_params$alpha <- s$landscape$point_alpha
        fixed_colour <- layer$aes_params$colour
        if (!is.null(fixed_colour) && grepl("grey|gray|#D3D3D3",fixed_colour,ignore.case=TRUE)) {
          layer$aes_params$size <- sqrt(s$landscape$background_area)/mm
          layer$aes_params$alpha <- s$landscape$background_alpha
        }
      }
    }
    if (grepl("Text|Label",geom)) {
      layer$aes_params$family <- f$family
      layer$aes_params$fontface <- "plain"
      if (!("size" %in% mapped)) layer$aes_params$size <- f$annotation/mm
    }
    if (grepl("Ribbon",geom)) layer$aes_params$alpha <- s$trend$ci_alpha
    if (grepl("Line$|Smooth$",geom) && !("linewidth" %in% mapped)) layer$aes_params$linewidth <- s$trend$line_width/mm
    if (grepl("Errorbar|Pointrange|Linerange",geom) && !("linewidth" %in% mapped)) layer$aes_params$linewidth <- s$forest$ci_width/mm
    if (grepl("Col$|Bar$",geom)) layer$aes_params$linewidth <- s$bar$edgewidth/mm
    p$layers[[i]] <- layer
  }
  if (is_patchwork) p <- p & theme
  p
}

cgm_ggsave <- function(filename, plot=ggplot2::last_plot(), ...) {
  args <- list(...); plot <- cgm_style_plot(plot)
  family_name <- cgm_plot_family(plot)
  physical <- cgm_physical_grob(plot, CGM_STYLE$geometry$panel_mm)
  plot <- physical$plot
  args$width <- physical$width; args$height <- physical$height
  args$units <- "mm"; args$scale <- 1; args$limitsize <- FALSE
  stem <- tools::file_path_sans_ext(filename)
  args$device <- NULL; args$compression <- NULL; args$bg <- "white"
  if (!capabilities("cairo")) stop("Cairo is required for shared PDF fonts")
  for (ext in c("pdf","tiff")) {
    opts <- args
    opts$dpi <- if(ext=="tiff") CGM_STYLE$export$tiff_dpi else CGM_STYLE$export$dpi
    opts$device <- if(ext=="pdf") grDevices::cairo_pdf else "tiff"
    if(ext=="tiff") opts$compression <- "lzw"
    target <- paste0(stem,".",ext)
    do.call(ggplot2::ggsave,c(list(filename=target,plot=plot),opts))
    jsonlite::write_json(list(style_version=CGM_STYLE$version,renderer="ggplot2",family=family_name,panel_mm=CGM_STYLE$geometry$panel_mm,panel_count=physical$panels),
                         paste0(target,".style.json"),auto_unbox=TRUE,pretty=TRUE)
  }
  invisible(paste0(stem,".pdf"))
}

cgm_base_plot <- function(...) {
  # Original base-R model diagnostics retain their numeric axes and palette.
  s <- CGM_STYLE; f <- s$font; args <- list(...)
  graphics::par(family=f$family,font=1,font.main=1,font.lab=1,font.axis=1,
                cex.main=f$title/12,cex.lab=f$axis_label/12,cex.axis=f$tick/12,
                lwd=s$axes$linewidth,col.axis="black",col.lab="black",col.main="black")
  args$font.main <- 1; args$font.lab <- 1; args$font.axis <- 1
  args$cex.main <- f$title/12; args$cex.lab <- f$axis_label/12; args$cex.axis <- f$tick/12
  if (is.null(args$cex) || length(args$cex)==1) args$cex <- sqrt(s$landscape$point_area)/7
  if (is.null(args$lwd) || length(args$lwd)==1) args$lwd <- s$axes$linewidth
  graphics::par(pty='s', pin=rep(CGM_STYLE$geometry$panel_mm/25.4,2))
  do.call(graphics::plot,args)
}


cgm_pdf <- function(file, ...) {
  if (!capabilities("cairo")) stop("Cairo is required for the shared PDF font")
  args <- list(...)
  args$family <- CGM_STYLE$font$family
  args$useDingbats <- NULL
  args$compress <- NULL
  do.call(grDevices::cairo_pdf,c(list(filename=file),args))
}
cgm_png <- function(filename, ...) {
  if (!capabilities("cairo")) stop("Cairo is required for the shared raster font")
  args <- list(...); args$type <- "cairo"; args$family <- CGM_STYLE$font$family
  do.call(grDevices::png,c(list(filename=filename),args))
}
cgm_tiff <- function(filename, ...) {
  if (!capabilities("cairo")) stop("Cairo is required for the shared raster font")
  args <- list(...); args$type <- "cairo"; args$family <- CGM_STYLE$font$family
  do.call(grDevices::tiff,c(list(filename=filename),args))
}

cgm_base_text <- function(...) {
  args <- list(...); label <- args$labels
  if (is.null(label) && length(args)>=3) label <- args[[3]]
  panel <- is.character(label) && length(label)==1 && grepl("^[A-Z]$",label)
  args$font <- if(panel) 2 else 1
  args$cex <- if(panel) CGM_STYLE$font$panel_label/12 else CGM_STYLE$font$annotation/12
  do.call(graphics::text,args)
}
cgm_base_mtext <- function(...) {
  args <- list(...); args$font <- 1; args$cex <- CGM_STYLE$font$annotation/12
  do.call(graphics::mtext,args)
}
cgm_base_title <- function(...) {
  args <- list(...); args$font.main <- 1; args$cex.main <- CGM_STYLE$font$title/12
  do.call(graphics::title,args)
}
cgm_base_legend <- function(...) {
  args <- list(...); args$text.font <- 1; args$cex <- CGM_STYLE$font$legend/12
  do.call(graphics::legend,args)
}
cgm_base_points <- function(...) {
  args <- list(...)
  if (is.null(args$cex) || length(args$cex)==1) args$cex <- sqrt(CGM_STYLE$landscape$point_area)/7
  do.call(graphics::points,args)
}

# CGM_PHYSICAL_PANEL_V1: physical panel size, independent of labels/legend.
cgm_physical_grob <- function(p, side_mm) {
  if (inherits(p, 'patchwork')) {
    g <- patchwork::patchworkGrob(p)
  } else if (inherits(p, 'ggplot')) {
    g <- ggplot2::ggplotGrob(p)
  } else if (inherits(p, 'gtable')) {
    g <- p
  } else stop('Unsupported plot container for physical panel sizing; supply a ggplot/gtable.')
  idx <- which(grepl('^panel($|[-.])',g$layout$name) & g$layout$name!='panel-area')
  if (!length(idx)) stop('No coordinate panels found for physical sizing')
  # Ordinary facets and patchwork panels occupy specific gtable cells.
  for (k in idx) {
    cc <- seq(g$layout$l[k],g$layout$r[k]); rr <- seq(g$layout$t[k],g$layout$b[k])
    g$widths[cc] <- grid::unit(rep(side_mm/length(cc),length(cc)), 'mm')
    g$heights[rr] <- grid::unit(rep(side_mm/length(rr),length(rr)), 'mm')
  }
  g$respect <- FALSE
  w <- grid::convertWidth(sum(g$widths), 'mm', valueOnly=TRUE)
  h <- grid::convertHeight(sum(g$heights), 'mm', valueOnly=TRUE)
  text_idx <- which(grepl('^(title|subtitle|caption)(-|$)',g$layout$name))
  text_widths <- vapply(text_idx, function(i) grid::convertWidth(grid::grobWidth(g$grobs[[i]]), 'mm', valueOnly=TRUE), numeric(1))
  needed <- if(length(text_widths)) max(c(w,text_widths+4)) else w
  if(is.finite(needed) && needed>w) {
    extra <- (needed-w)/2
    g$widths[1] <- g$widths[1]+grid::unit(extra,'mm')
    g$widths[length(g$widths)] <- g$widths[length(g$widths)]+grid::unit(extra,'mm')
    w <- needed
  }
  if (!is.finite(w)||!is.finite(h)||w<=0||h<=0) stop('Invalid physical gtable size')
  list(plot=g, width=w, height=h, panels=length(idx))
}
