#!/usr/bin/env Rscript
# mapstatFilters.R - high-confidence ARG detection from KMA mapstat files
#
# Based on mapstatFilters.R by Patrick Munk (ARGprofiler,
# https://github.com/genomicepidemiology/ARGprofiler), revised for
# read-based ARG profiling of shotgun metagenomes (no assembly step).
#
# Changes from the original:
#   * Depth > 6 (an assembly-seeding criterion) replaced by a minimum fragment
#     count plus an observed-vs-expected breadth test (Poisson: 1 - exp(-depth)).
#   * Tighter spurious-coverage threshold (pile-ups on conserved regions).
#   * Consensus identity only enforced where depth makes it reliable.
#   * Calls graded as high / medium / low confidence.
#   * All thresholds are command-line options.
#   * Fixes: --output option name, NA rows in filtered output, header detection,
#     na.omit dropping rows for any NA, function using a global, '#' in names,
#     empty input files, refdata/KMA index mismatch checks.
#
# Requires a mapstat file from KMA run with -ef (extended features).
#
# Example:
#   Rscript mapstatFilters.R -i sample.mapstat -o out/sample.mapstat.filtered \
#     -r panres_genes.refdata -a out/sample.mapstat.all -v

suppressPackageStartupMessages(library("optparse"))

option_list = list(
  make_option(c("-i", "--input"), type = "character", default = NULL,
              help = "Input KMA .mapstat file (KMA run with -ef) [required]"),
  make_option(c("-o", "--output"), type = "character", default = NULL,
              help = "Output filtered .mapstat file [required]"),
  make_option(c("-r", "--refdata"), type = "character", default = NULL,
              help = "Refdata file: column 1 = reference name, column 2 = length [required]"),
  make_option(c("-a", "--all_calls"), type = "character", default = NULL,
              help = "Optional: also write ALL hits with metrics and confidence (for threshold tuning)"),
  make_option("--min_frag", type = "integer", default = 5,
              help = "Minimum fragmentCount [default %default]"),
  make_option("--read_id", type = "double", default = 0.9,
              help = "Minimum read-to-reference identity [default %default]"),
  make_option("--cons_id", type = "double", default = 0.9,
              help = "Minimum consensus-to-reference identity [default %default]"),
  make_option("--cons_min_depth", type = "double", default = 3,
              help = "Only enforce --cons_id when mean depth >= this [default %default]"),
  make_option("--min_breadth", type = "double", default = 0.5,
              help = "Minimum proportion of reference covered [default %default]"),
  make_option("--high_breadth", type = "double", default = 0.9,
              help = "Proportion covered required for 'high' confidence [default %default]"),
  make_option("--breadth_ratio", type = "double", default = 0.8,
              help = "Minimum observed/expected breadth, expected = 1 - exp(-depth) [default %default]"),
  make_option("--spur_ratio", type = "double", default = 0.2,
              help = "Maximum nucHighDepthVariance / refCoveredPositions [default %default]"),
  make_option("--min_confidence", type = "character", default = "medium",
              help = "Lowest confidence tier written to --output: 'high' or 'medium' [default %default]"),
  make_option("--strict_mapstat", action = "store_true", default = FALSE,
              help = "Write only the original KMA mapstat columns to --output"),
  make_option(c("-v", "--verbose"), action = "store_true", default = FALSE,
              help = "Verbose output")
)

opt = parse_args(OptionParser(option_list = option_list))

msg = function(...) if (opt$verbose) message(...)

for (req in c("input", "output", "refdata")) {
  if (is.null(opt[[req]])) stop("Missing required option --", req, call. = FALSE)
}
for (f in c(opt$input, opt$refdata)) {
  if (!file.exists(f)) stop("File not found: ", f, call. = FALSE)
}
if (!opt$min_confidence %in% c("high", "medium")) {
  stop("--min_confidence must be 'high' or 'medium'", call. = FALSE)
}

required_cols = c("readCount", "fragmentCount", "mapScoreSum", "refCoveredPositions",
                  "refConsensusSum", "bpTotal", "depthVariance", "nucHighDepthVariance",
                  "snpSum", "insertSum", "deletionSum")

# Division that returns NA instead of Inf/NaN; NA never passes a filter
safe_div = function(a, b) ifelse(is.na(b) | b == 0, NA_real_, a / b)

# ------------------------------------------------------------------ read mapstat
read_mapstat = function(path) {
  lines = readLines(path, encoding = "UTF-8", warn = FALSE)
  header = lines[grepl("^##", lines)]
  col_line = lines[grepl("^#[^#]", lines)]
  if (length(col_line) == 0) stop("No column header line ('# refSequence ...') in ", path, call. = FALSE)
  colnames_ms = strsplit(col_line[1], "\t", fixed = TRUE)[[1]]
  data_lines = lines[!grepl("^#", lines) & nzchar(trimws(lines))]

  if (length(data_lines) == 0) {
    empty_cols = c(list(character(0)), replicate(length(colnames_ms) - 1, numeric(0), simplify = FALSE))
    data = as.data.frame(setNames(empty_cols, colnames_ms), check.names = FALSE,
                         stringsAsFactors = FALSE)
  } else {
    # comment.char = "" and quote = "" so names containing '#' or quotes survive
    data = read.delim(text = data_lines, header = FALSE, sep = "\t", quote = "",
                      comment.char = "", col.names = colnames_ms, check.names = FALSE,
                      colClasses = c("character", rep("numeric", length(colnames_ms) - 1)))
  }
  list(header = header, colnames = colnames_ms, data = data)
}

# ------------------------------------------------------------------ read refdata
read_refdata = function(path) {
  lines = readLines(path, encoding = "UTF-8", warn = FALSE)
  lines = lines[!grepl("^#", lines) & nzchar(trimws(lines))]
  if (length(lines) == 0) stop("Refdata file has no data lines: ", path, call. = FALSE)
  fields = strsplit(lines, "\t", fixed = TRUE)
  if (any(lengths(fields) < 2)) stop("Refdata needs at least 2 tab-separated columns: ", path, call. = FALSE)
  ref = data.frame(name = vapply(fields, `[`, "", 1),
                   length = suppressWarnings(as.numeric(vapply(fields, `[`, "", 2))),
                   stringsAsFactors = FALSE)
  if (any(is.na(ref$length))) {
    # Most likely an uncommented header row
    bad = is.na(ref$length)
    warning(sum(bad), " refdata line(s) with a non-numeric length were skipped (header row?)", call. = FALSE)
    ref = ref[!bad, ]
  }
  dup = duplicated(ref$name)
  if (any(dup)) {
    warning(sum(dup), " duplicated reference name(s) in refdata; first occurrence used", call. = FALSE)
    ref = ref[!dup, ]
  }
  ref
}

# ------------------------------------------------------------------ metrics
add_metrics = function(d, ref) {
  name_col = names(d)[1]
  d$length = ref$length[match(d[[name_col]], ref$name)]

  n_unmatched = sum(is.na(d$length))
  if (n_unmatched > 0) {
    warning(n_unmatched, " of ", nrow(d), " mapstat references not found in refdata; ",
            "these are dropped. Check that refdata matches the KMA index.", call. = FALSE)
    d = d[!is.na(d$length), , drop = FALSE]
  }

  d$meanDepth              = safe_div(d$bpTotal, d$length)
  d$propCovered            = safe_div(d$refCoveredPositions, d$length)
  d$expectedBreadth        = 1 - exp(-d$meanDepth)
  d$breadthRatio           = safe_div(d$propCovered, d$expectedBreadth)
  d$readRefIdentity        = safe_div(d$bpTotal - d$snpSum - d$insertSum - d$deletionSum, d$bpTotal)
  d$readConsensRefIdentity = safe_div(d$refConsensusSum, d$refCoveredPositions)
  d$spuriosCovRatio        = safe_div(d$nucHighDepthVariance, d$refCoveredPositions)
  d$depthSD                = sqrt(d$depthVariance)

  n_over = sum(d$propCovered > 1.001, na.rm = TRUE)
  if (n_over > 0) {
    warning(n_over, " reference(s) have covered positions > refdata length; ",
            "refdata probably does not match the KMA index.", call. = FALSE)
  }
  d
}

# ------------------------------------------------------------------ classify
classify_hits = function(d, o) {
  if (nrow(d) == 0) {
    d$confidence = character(0)
    return(d)
  }
  cons_ok = d$meanDepth < o$cons_min_depth | d$readConsensRefIdentity > o$cons_id
  pass = d$fragmentCount >= o$min_frag &
         d$readRefIdentity > o$read_id &
         d$propCovered > o$min_breadth &
         d$breadthRatio > o$breadth_ratio &
         d$spuriosCovRatio < o$spur_ratio &
         cons_ok
  pass[is.na(pass)] = FALSE   # any undefined metric fails
  high = pass & d$propCovered > o$high_breadth
  high[is.na(high)] = FALSE
  d$confidence = ifelse(high, "high", ifelse(pass, "medium", "low"))
  d
}

# ------------------------------------------------------------------ write
write_mapstat = function(header, d, path) {
  out_dir = dirname(path)
  if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
  con = file(path, "w")
  on.exit(close(con))
  if (length(header) > 0) writeLines(header, con)
  writeLines(paste(names(d), collapse = "\t"), con)
  if (nrow(d) > 0) {
    write.table(d, con, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
  }
}

# ================================================================== main
ms = read_mapstat(opt$input)
msg("Input: ", opt$input, " (", nrow(ms$data), " references)")

missing_cols = setdiff(required_cols, ms$colnames)
if (length(missing_cols) > 0) {
  stop("Mapstat lacks columns: ", paste(missing_cols, collapse = ", "),
       ". Run KMA with -ef.", call. = FALSE)
}

ref = read_refdata(opt$refdata)
msg("Refdata: ", opt$refdata, " (", nrow(ref), " references)")

all_hits = classify_hits(add_metrics(ms$data, ref), opt)

keep_tiers = if (opt$min_confidence == "high") "high" else c("high", "medium")
filtered = all_hits[all_hits$confidence %in% keep_tiers, , drop = FALSE]

if (opt$verbose) {
  tab = table(factor(all_hits$confidence, levels = c("high", "medium", "low")))
  msg("Confidence tiers: high = ", tab[["high"]], ", medium = ", tab[["medium"]],
      ", low = ", tab[["low"]])
  msg("Written to output: ", nrow(filtered), " references")
}

if (opt$strict_mapstat) filtered = filtered[, ms$colnames, drop = FALSE]

write_mapstat(ms$header, filtered, opt$output)
if (!is.null(opt$all_calls)) write_mapstat(ms$header, all_hits, opt$all_calls)

msg("Done: ", opt$output)