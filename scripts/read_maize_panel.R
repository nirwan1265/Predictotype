# Read a contiguous marker block without loading the entire panel into RAM.
read_maize_panel <- function(path, first = 1L, count = NULL) {
  stopifnot(file.exists(file.path(path, "summary.json")))
  samples <- read.csv(file.path(path, "samples.csv"), colClasses = "character")
  markers <- read.csv(file.path(path, "markers.csv"), stringsAsFactors = FALSE)
  if (is.null(count)) count <- nrow(markers) - first + 1
  stopifnot(first >= 1, count >= 1, first == floor(first), count == floor(count),
            first + count - 1 <= nrow(markers), !anyDuplicated(samples$sample),
            !anyDuplicated(markers$marker))
  bin <- file.path(path, "matrix.f32")
  n <- nrow(samples)
  stopifnot(file.size(bin) == 4 * n * nrow(markers))
  con <- file(bin, "rb")
  on.exit(close(con))
  seek(con, where = 4 * n * (first - 1), origin = "start")
  v <- readBin(con, "numeric", n = as.double(n) * count, size = 4, endian = "little")
  stopifnot(length(v) == as.double(n) * count)
  v[is.nan(v)] <- NA_real_
  markers <- markers[seq.int(first, length.out = count), , drop = FALSE]
  dim(v) <- c(n, count)
  dimnames(v) <- list(samples$sample, markers$marker)
  list(X = v, samples = samples, markers = markers)
}
