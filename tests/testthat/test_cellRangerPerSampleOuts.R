context("CellRanger >= 11 count: per_sample_outs flattened to the pre-11 layout")

## CellRanger 11 `count` writes the multi-style layout even for one sample: the
## sample's own web summary, metrics, BAM, Loupe file and matrices sit in
## outs/per_sample_outs/<id>/ under sample_* names. CellRangerApp's dataset
## columns, velocyto run10x and the BAM->CRAM step read the pre-11 names at the
## top of outs/. The layout below is the one CellRanger 11.0.0 wrote for its
## bundled tiny dataset (2026-12-04), plus the cell_types/ tree its pipeline
## definition declares for annotated runs.

makeV11Outs <- function(nSamples = 1L) {
  outs <- file.path(tempfile("cr11"), "outs")
  put <- function(rel, content = rel) {
    f <- file.path(outs, rel)
    dir.create(dirname(f), recursive = TRUE, showWarnings = FALSE)
    writeLines(content, f)
  }
  for (m in c("filtered_feature_bc_matrix", "raw_feature_bc_matrix")) {
    for (f in c("barcodes.tsv.gz", "features.tsv.gz", "matrix.mtx.gz")) {
      put(file.path(m, f), paste("library", m))
    }
    put(paste0(m, ".h5"), paste("library", m))
  }
  for (f in c("config.csv", "qc_library_metrics.csv", "qc_report.html",
              "qc_sample_metrics.csv", "raw_molecule_info.h5",
              "unassigned_alignments.bam", "unassigned_alignments.bam.bai")) {
    put(f)
  }
  put("cell_types/Azimuth/all_cell_types.csv", "library aggregate")
  for (i in seq_len(nSamples)) {
    s <- file.path("per_sample_outs", paste0("tiny", if (i > 1) i))
    for (f in c("metrics_summary.csv", "sample_alignments.bam",
                "sample_alignments.bam.bai", "sample_cloupe.cloupe",
                "sample_filtered_barcodes.csv", "sample_molecule_info.h5",
                "sample_filtered_feature_bc_matrix.h5",
                "sample_raw_feature_bc_matrix.h5", "web_summary.html",
                "analysis/clustering/graphclust/clusters.csv",
                "cell_types/Azimuth/cell_types.csv")) {
      put(file.path(s, f), paste("sample", f))
    }
    for (m in c("sample_filtered_feature_bc_matrix",
                "sample_raw_feature_bc_matrix")) {
      for (f in c("barcodes.tsv.gz", "features.tsv.gz", "matrix.mtx.gz")) {
        put(file.path(s, m, f), paste("sample", m))
      }
    }
  }
  outs
}

readOne <- function(outs, rel) readLines(file.path(outs, rel))

test_that("the sample's outputs land under the pre-11 count names", {
  outs <- makeV11Outs()
  expect_true(flattenCellRangerPerSampleOuts(outs))

  expect_equal(readOne(outs, "web_summary.html"), "sample web_summary.html")
  expect_equal(readOne(outs, "metrics_summary.csv"), "sample metrics_summary.csv")
  expect_equal(readOne(outs, "possorted_genome_bam.bam"), "sample sample_alignments.bam")
  expect_equal(readOne(outs, "possorted_genome_bam.bam.bai"), "sample sample_alignments.bam.bai")
  expect_equal(readOne(outs, "cloupe.cloupe"), "sample sample_cloupe.cloupe")
  expect_equal(readOne(outs, "molecule_info.h5"), "sample sample_molecule_info.h5")
  expect_true(file.exists(file.path(outs, "analysis/clustering/graphclust/clusters.csv")))
  expect_false(dir.exists(file.path(outs, "per_sample_outs")))
})

test_that("the sample's matrices replace the library-level ones, whole", {
  outs <- makeV11Outs()
  flattenCellRangerPerSampleOuts(outs)
  for (m in c("filtered_feature_bc_matrix", "raw_feature_bc_matrix")) {
    expect_equal(readOne(outs, file.path(m, "matrix.mtx.gz")), paste("sample sample", m, sep = "_"))
    expect_equal(sort(list.files(file.path(outs, m))),
                 c("barcodes.tsv.gz", "features.tsv.gz", "matrix.mtx.gz"))
    expect_equal(readOne(outs, paste0(m, ".h5")), paste0("sample sample_", m, ".h5"))
  }
})

test_that("per-sample cell_types merge with the library aggregate (Pan-Human Azimuth reader path)", {
  outs <- makeV11Outs()
  flattenCellRangerPerSampleOuts(outs)
  ## readCellRangerPanHuman() reads <dirname(CountMatrix)>/cell_types/Azimuth/cell_types.csv
  expect_equal(readOne(outs, "cell_types/Azimuth/cell_types.csv"),
               "sample cell_types/Azimuth/cell_types.csv")
  expect_equal(readOne(outs, "cell_types/Azimuth/all_cell_types.csv"), "library aggregate")
})

test_that("library-level files with no per-sample twin are kept", {
  outs <- makeV11Outs()
  flattenCellRangerPerSampleOuts(outs)
  for (f in c("config.csv", "qc_report.html", "qc_library_metrics.csv",
              "qc_sample_metrics.csv", "raw_molecule_info.h5",
              "unassigned_alignments.bam")) {
    expect_true(file.exists(file.path(outs, f)), info = f)
  }
})

test_that("a pre-11 count layout is left untouched", {
  outs <- file.path(tempfile("cr10"), "outs")
  dir.create(file.path(outs, "filtered_feature_bc_matrix"), recursive = TRUE)
  writeLines("v10", file.path(outs, "web_summary.html"))
  writeLines("v10", file.path(outs, "possorted_genome_bam.bam"))
  before <- sort(list.files(outs, recursive = TRUE, include.dirs = TRUE))
  expect_false(flattenCellRangerPerSampleOuts(outs))
  expect_equal(sort(list.files(outs, recursive = TRUE, include.dirs = TRUE)), before)
  expect_equal(readOne(outs, "web_summary.html"), "v10")
})

test_that("more than one sample stops instead of picking one", {
  outs <- makeV11Outs(nSamples = 2L)
  expect_error(flattenCellRangerPerSampleOuts(outs), "exactly one sample")
  ## nothing was moved
  expect_false(file.exists(file.path(outs, "web_summary.html")))
  expect_true(dir.exists(file.path(outs, "per_sample_outs", "tiny")))
})

## CellRanger 11 also splits the BAM: per_sample_outs/<id>/sample_alignments.bam
## holds only reads with a cell barcode (CB tag); reads without one go to
## outs/unassigned_alignments.bam. On 11.0.0's tiny dataset the two held
## 437,023 + 24,060 = 461,083 reads, exactly the reads of 10.1.0's
## possorted_genome_bam.bam on the same input, which is what CellRangerApp's
## CRAM has always contained.

makeBam <- function(path, reads) {
  sam <- c(
    "@HD\tVN:1.4\tSO:coordinate",
    "@SQ\tSN:chr1\tLN:1000",
    sprintf("%s\t0\tchr1\t%d\t255\t4M\t*\t0\t0\tACGT\tIIII%s",
            reads$name, reads$pos, reads$tag)
  )
  samFile <- tempfile(fileext = ".sam")
  writeLines(sam, samFile)
  ezSystem(paste("samtools view -b -o", path, samFile), echo = FALSE)
  ezSystem(paste("samtools index", path), echo = FALSE)
}
bamNames <- function(path) {
  system2("samtools", c("view", path), stdout = TRUE) |>
    strsplit("\t") |> vapply(`[`, "", 1)
}

test_that("unassigned reads are merged back into possorted_genome_bam.bam", {
  skip_if(Sys.which("samtools") == "", "samtools not on PATH")
  outs <- tempfile("cr11bam")
  dir.create(outs)
  makeBam(file.path(outs, "possorted_genome_bam.bam"),
          data.frame(name = c("cell1", "cell2"), pos = c(10, 300),
                     tag = "\tCB:Z:AAAC-1"))
  makeBam(file.path(outs, "unassigned_alignments.bam"),
          data.frame(name = "nocell", pos = 100, tag = ""))

  expect_true(mergeCellRangerUnassignedAlignments(outs, cores = 1))
  bam <- file.path(outs, "possorted_genome_bam.bam")
  ## all three reads, still in coordinate order
  expect_equal(bamNames(bam), c("cell1", "nocell", "cell2"))
  expect_true(file.exists(paste0(bam, ".bai")))
  expect_equal(sort(list.files(outs)),
               c("possorted_genome_bam.bam", "possorted_genome_bam.bam.bai"))
})

test_that("no unassigned BAM (CellRanger <= 10, or no BAM at all) changes nothing", {
  outs <- tempfile("cr10bam")
  dir.create(outs)
  writeLines("v10", file.path(outs, "possorted_genome_bam.bam"))
  expect_false(mergeCellRangerUnassignedAlignments(outs, cores = 1))
  expect_equal(readLines(file.path(outs, "possorted_genome_bam.bam")), "v10")
  outs2 <- tempfile("nobam")
  dir.create(outs2)
  writeLines("x", file.path(outs2, "unassigned_alignments.bam"))
  expect_false(mergeCellRangerUnassignedAlignments(outs2, cores = 1))
})
