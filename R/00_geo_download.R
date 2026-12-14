# 00_geo_download.R — local-first GEO input handling for selected validation scripts.
options(timeout = 600)

geo_find_existing <- function(filenames, dest_dir = "data-raw/manual_downloads") {
  filenames <- unique(as.character(filenames))
  nonempty <- function(f) {
    file.exists(f) & !dir.exists(f) & !is.na(file.size(f)) & file.size(f) > 0
  }
  for (filename in filenames) {
    direct <- file.path(dest_dir, filename)
    if (nonempty(direct)) {
      message("Using local input: ", direct)
      return(direct)
    }
  }
  # Search the whole repository, not only its top-level directories.
  all_files <- list.files(".", recursive = TRUE, full.names = TRUE, all.files = FALSE)
  all_files <- all_files[nonempty(all_files)]
  for (filename in filenames) {
    hit <- all_files[basename(all_files) == filename]
    if (length(hit)) {
      message("Found existing input: ", hit[1])
      return(hit[1])
    }
  }
  NA_character_
}

geo_find_or_download <- function(filename, url, dest_dir = "data-raw/manual_downloads") {
  dir.create(dest_dir, recursive = TRUE, showWarnings = FALSE)
  dest <- file.path(dest_dir, filename)
  existing <- geo_find_existing(filename, dest_dir)
  if (!is.na(existing)) {
    if (normalizePath(existing, mustWork = FALSE) != normalizePath(dest, mustWork = FALSE)) {
      ok <- file.copy(existing, dest, overwrite = FALSE)
      if (!ok && !file.exists(dest)) stop("Could not copy ", existing, " to ", dest)
    }
    return(dest)
  }
  message("Downloading GEO input: ", url)
  status <- tryCatch(utils::download.file(url, dest, mode = "wb", quiet = FALSE),
                     error = function(e) {message(conditionMessage(e)); 1L})
  if (!identical(as.integer(status), 0L) || !file.exists(dest) || file.size(dest) == 0) {
    if (file.exists(dest)) unlink(dest)
    stop("Download failed: ", filename, "\nManual URL: ", url,
         "\nDownload it in a browser and place it under ", dest_dir, ", then rerun.")
  }
  dest
}

geo_read_lines <- function(f) {
  con <- if (grepl("\\.gz$", f, ignore.case = TRUE)) gzfile(f, open = "r") else file(f, open = "r")
  on.exit(close(con))
  readLines(con, warn = FALSE)
}

geo_read_annotation <- function(f) {
  lines <- geo_read_lines(f)
  tb <- grep("^!platform_table_begin", lines)
  if (length(tb)) {
    te <- grep("^!platform_table_end", lines)
    end <- if (length(te)) te[1] - 1L else length(lines)
    return(read.delim(textConnection(lines[(tb[1] + 1L):end]), sep = "\t", header = TRUE,
                      quote = "", comment.char = "", check.names = FALSE,
                      stringsAsFactors = FALSE))
  }
  # Legacy plain-text GPL annotation used by the original repository.
  read.delim(f, comment.char = "#", check.names = FALSE, stringsAsFactors = FALSE)
}
