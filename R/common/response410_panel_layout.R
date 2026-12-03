# R410_PANEL_LAYOUT_V2: presentation only; no model/data transformations.
# Used only by Response 4-10 and its main/supplement aliases.
if (!exists("cgm_ggsave") || !exists("cgm_physical_grob"))
  stop("Install the existing CGM physical-panel style patch first.")

cgm410_free_aspect <- function(p) {
  if (inherits(p, "patchwork"))
    p$patches$plots <- lapply(p$patches$plots, cgm410_free_aspect)
  if (inherits(p, "ggplot")) {
    # Keep scale limits, clipping, expansion and reverse settings intact.
    # coord_fixed derives its box shape from the x/y ranges; disable that
    # constraint, then set the physical box dimensions in the gtable below.
    if (inherits(p$coordinates, "CoordFixed"))
      p$coordinates <- ggplot2::ggproto(NULL, p$coordinates,
        aspect=function(self, ranges) NULL)
    p <- p + ggplot2::theme(aspect.ratio=NULL)
  }
  p
}

cgm410_size_table <- function(g, side_mm) {
  records <- list()
  # Nested patchwork rows contain whole gtables, not single data panels.
  for (k in seq_along(g$grobs)) {
    child <- g$grobs[[k]]
    if (inherits(child, "gtable")) {
      fixed <- cgm410_size_table(child, side_mm)
      if (nrow(fixed$panels)) {
        g$grobs[[k]] <- fixed$plot
        cc <- seq(g$layout$l[k], g$layout$r[k])
        rr <- seq(g$layout$t[k], g$layout$b[k])
        w <- grid::convertWidth(sum(fixed$plot$widths), "mm", TRUE)
        h <- grid::convertHeight(sum(fixed$plot$heights), "mm", TRUE)
        g$widths[cc] <- grid::unit(rep(w/length(cc),length(cc)),"mm")
        g$heights[rr] <- grid::unit(rep(h/length(rr),length(rr)),"mm")
        records[[length(records)+1L]] <- fixed$panels
      }
    }
  }
  idx <- which(grepl("^panel($|[-.])",g$layout$name) &
    !grepl("panel-area|nested-patchwork|spacer",g$layout$name))
  idx <- idx[!vapply(g$grobs[idx], inherits, logical(1), "gtable")]
  for (k in idx) {
    cc <- seq(g$layout$l[k],g$layout$r[k])
    rr <- seq(g$layout$t[k],g$layout$b[k])
    g$widths[cc] <- grid::unit(rep(side_mm/length(cc),length(cc)),"mm")
    g$heights[rr] <- grid::unit(rep(side_mm/length(rr),length(rr)),"mm")
  }
  g$respect <- FALSE
  for (k in idx) {
    cc <- seq(g$layout$l[k],g$layout$r[k])
    rr <- seq(g$layout$t[k],g$layout$b[k])
    records[[length(records)+1L]] <- data.frame(panel=g$layout$name[k],
      width_mm=grid::convertWidth(sum(g$widths[cc]),"mm",TRUE),
      height_mm=grid::convertHeight(sum(g$heights[rr]),"mm",TRUE))
  }
  empty <- data.frame(panel=character(),width_mm=numeric(),height_mm=numeric())
  list(plot=g,panels=if(length(records)) do.call(rbind,records) else empty)
}

cgm_physical_grob <- function(p, side_mm=60) {
  side_mm <- 60  # Physical coordinate area; labels/legends are additional.
  p <- cgm410_free_aspect(p)
  g <- if(inherits(p,"patchwork")) patchwork::patchworkGrob(p) else
    if(inherits(p,"ggplot")) ggplot2::ggplotGrob(p) else p
  if(!inherits(g,"gtable")) stop("Unsupported Response 4-10 plot container")
  sized <- cgm410_size_table(g,side_mm); g <- sized$plot
  audit <- sized$panels
  if(!nrow(audit) || any(abs(audit$width_mm-side_mm)>.02) ||
      any(abs(audit$height_mm-side_mm)>.02))
    stop("Response 4-10 coordinate panels failed the 60 x 60 mm check")
  w <- grid::convertWidth(sum(g$widths),"mm",TRUE)
  h <- grid::convertHeight(sum(g$heights),"mm",TRUE)
  ii <- which(grepl("^(title|subtitle|caption)(-|$)",g$layout$name))
  tw <- vapply(ii,function(i) grid::convertWidth(
    grid::grobWidth(g$grobs[[i]]),"mm",TRUE),numeric(1))
  needed <- max(c(w,tw+4))
  if(needed>w) {
    g$widths[1] <- g$widths[1]+grid::unit((needed-w)/2,"mm")
    n <- length(g$widths)
    g$widths[n] <- g$widths[n]+grid::unit((needed-w)/2,"mm")
    w <- needed
  }
  if(any(!is.finite(c(w,h))) || min(w,h)<=0) stop("Invalid figure dimensions")
  .CGM410_PANEL_AUDIT <<- audit
  list(plot=g,width=w,height=h,panels=nrow(audit))
}

# The original exporter still handles fonts, colours and PDF/TIFF saving.
.cgm410_original_save <- cgm_ggsave
cgm_ggsave <- function(filename, plot=ggplot2::last_plot(), ...) {
  ans <- .cgm410_original_save(filename,plot,...)
  utils::write.table(.CGM410_PANEL_AUDIT,
    paste0(tools::file_path_sans_ext(filename),".panels.tsv"),
    sep="\t",row.names=FALSE,quote=FALSE)
  invisible(ans)
}
