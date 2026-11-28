#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) {
    stop("Usage: 91_compare_week27_png_reproducibility.R BEFORE AFTER OUTPUT")
}

before <- png::readPNG(args[[1L]])
after <- png::readPNG(args[[2L]])
if (!identical(dim(before), dim(after))) {
    stop("PNG dimensions differ between reproducibility runs.")
}

difference <- abs(before - after)
dims <- dim(difference)
if (length(dims) == 2L) {
    pixel_max <- difference
} else {
    pixel_max <- difference[, , 1L]
    if (dims[[3L]] > 1L) {
        for (channel in 2L:dims[[3L]]) {
            pixel_max <- pmax(pixel_max, difference[, , channel])
        }
    }
}

result <- data.frame(
    width_px = dims[[1L]],
    height_px = dims[[2L]],
    changed_pixels = sum(pixel_max > 0),
    total_pixels = length(pixel_max),
    changed_fraction = sum(pixel_max > 0) / length(pixel_max),
    max_abs_channel_diff = max(difference),
    stringsAsFactors = FALSE,
    check.names = FALSE
)

utils::write.csv(
    result,
    args[[3L]],
    row.names = FALSE,
    quote = TRUE,
    na = "",
    fileEncoding = "UTF-8"
)
