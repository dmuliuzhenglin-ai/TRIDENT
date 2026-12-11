# Rebuild TOCI with guaranteed non-overlapping text (alignment-based spacing)
# Portable project root: env LDAM_ROOT, else repo root from this file, else cwd.
.trident_root <- function() {
  r <- Sys.getenv("LDAM_ROOT", unset = "")
  if (nzchar(r) && dir.exists(r))
    return(normalizePath(r, mustWork = FALSE))
  fl <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE))
  if (length(fl) >= 1L) {
    cand <- normalizePath(file.path(dirname(fl[1]), ".."), mustWork = FALSE)
    if (dir.exists(cand)) return(cand)
  }
  normalizePath(getwd(), mustWork = FALSE)
}
ROOT <- .trident_root()
OUT <- file.path(ROOT, "figures/main_figures")
blue <- "#1f77b4"; red <- "#d62728"

make_toci <- function() {
  plot(0, 0, type = "n", xlim = c(-2, 2), ylim = c(-1.7, 1.7),
       asp = 1, xlab = "", ylab = "", xaxt = "n", yaxt = "n", bty = "n")
  drawcircle <- function(cx, cy, r, fill, border) {
    an <- seq(0, 2*pi, length.out = 200)
    polygon(cx + r*cos(an), cy + r*sin(an), col = fill, border = border, lwd = 1.5)
  }
  # smaller circles, shifted down
  drawcircle(-0.4, -0.15, 0.6, adjustcolor(blue, 0.45), blue)
  drawcircle( 0.4, -0.15, 0.6, adjustcolor(red, 0.45), red)

  # titles: right-aligned / left-aligned around a central gap -> no overlap
  text(-0.18, 0.95, "Ferroptosis", adj = 1, cex = 0.82, col = blue)
  text( 0.18, 0.95, "Cuproptosis", adj = 0, cex = 0.82, col = red)

  # trade-off sits in the lens overlap; labels moved below the circles
  text(0, -0.15, "trade-off", cex = 0.78, font = 2)
  text(-0.72, -0.82, "defence", cex = 0.66, col = blue)
  text( 0.72, -0.82, "risk", cex = 0.66, col = red)
  text(0, -1.35, "lipid-laden microglia", cex = 0.76, font = 3)
}

tiff(file.path(OUT, "TOCI.tif"), width = 7, height = 7, units = "cm", res = 300)
make_toci(); dev.off()
setEPS()
postscript(file.path(OUT, "TOCI.eps"), width = 2.756, height = 2.756,
           horizontal = FALSE, onefile = FALSE)
make_toci(); dev.off()
cat("rebuilt TOCI\n")
