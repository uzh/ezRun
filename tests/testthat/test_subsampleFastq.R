context("FASTQ subsampling with seqtk and the 10x FASTQ folders")

## Writes a gzipped read pair with 10x-like read lengths (R1 28 nt, R2 90 nt).
## The unequal lengths matter: the two files have different byte layouts, and
## the reads of a pair must still be chosen together.
writeFastqPair <- function(dir, prefix, n, firstId = 1) {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  ids <- sprintf("@r%07d", seq(firstId, length.out = n))
  files <- file.path(dir, paste0(prefix, c("_R1_001", "_R2_001"), ".fastq.gz"))
  for (i in 1:2) {
    len <- c(28, 90)[i]
    con <- gzfile(files[i], "w")
    writeLines(
      paste0(ids, " ", i, ":N:0:ACGT\n", strrep("A", len), "\n+\n", strrep("F", len)),
      con
    )
    close(con)
  }
  files
}

readIds <- function(fastqFile) {
  lines <- readLines(fastqFile)
  sub(" .*", "", lines[seq(1, length(lines), by = 4)])
}

skipWithoutSeqtk <- function() {
  skip_if_not(
    nzchar(Sys.which("seqtk")) && nzchar(Sys.which("pigz")),
    "seqtk / pigz not on the PATH"
  )
}

makeInput <- function(root, sampleName, columns) {
  meta <- data.frame(columns, check.names = FALSE, stringsAsFactors = FALSE)
  rownames(meta) <- sampleName
  EzDataset$new(meta = meta, dataRoot = root)
}

test_that("subsampleFastqFile keeps the read pairs of R1 and R2 together", {
  skipWithoutSeqtk()
  dir <- tempfile("subsample")
  fq <- writeFastqPair(dir, "s_S1_L001", 2000)
  out <- file.path(dir, c("sub_R1.fastq.gz", "sub_R2.fastq.gz"))
  subsampleFastqFile(fq[1], out[1], nReads = 500)
  subsampleFastqFile(fq[2], out[2], nReads = 500)

  ids1 <- readIds(out[1])
  expect_length(ids1, 500)
  expect_identical(ids1, readIds(out[2]))
  expect_false(is.unsorted(ids1)) # file order is kept
  expect_true(all(ids1 %in% readIds(fq[1])))
  ## the reads themselves are untouched
  expect_true(all(nchar(readLines(out[2])[seq(2, 2000, by = 4)]) == 90))

  ## same seed, same reads; another seed, other reads
  again <- file.path(dir, "again_R1.fastq.gz")
  subsampleFastqFile(fq[1], again, nReads = 500)
  expect_identical(readIds(again), ids1)
  other <- file.path(dir, "other_R1.fastq.gz")
  subsampleFastqFile(fq[1], other, nReads = 500, seed = 7L)
  expect_false(identical(readIds(other), ids1))
})

test_that("subsampleFastqFile handles the edges of nReads and plain output", {
  skipWithoutSeqtk()
  dir <- tempfile("subsample")
  fq <- writeFastqPair(dir, "s_S1_L001", 50)

  all <- file.path(dir, "all.fastq.gz")
  subsampleFastqFile(fq[1], all, nReads = 1e6) # more than the file has
  expect_identical(readIds(all), readIds(fq[1]))

  one <- file.path(dir, c("one_R1.fastq.gz", "one_R2.fastq.gz"))
  subsampleFastqFile(fq[1], one[1], nReads = 1)
  subsampleFastqFile(fq[2], one[2], nReads = 1)
  expect_length(readIds(one[1]), 1)
  expect_identical(readIds(one[1]), readIds(one[2]))

  plain <- file.path(dir, "plain.fastq")
  subsampleFastqFile(fq[1], plain, nReads = 10)
  expect_identical(readBin(plain, "raw", 1), charToRaw("@")) # not gzipped
  expect_length(readIds(plain), 10)

  expect_error(subsampleFastqFile(fq[1], all, nReads = 0))
  expect_error(
    subsampleFastqFile(file.path(dir, "missing.fastq.gz"), all, nReads = 5),
    "not found"
  )
})

test_that("subsampleFastqFile reports a missing seqtk instead of writing an empty file", {
  dir <- tempfile("subsample")
  fq <- writeFastqPair(dir, "s_S1_L001", 10)
  out <- file.path(dir, "out.fastq.gz")
  withr::local_envvar(PATH = dir)
  expect_error(subsampleFastqFile(fq[1], out, nReads = 5), "seqtk is not on the PATH")
  expect_false(file.exists(out))
})

test_that("tenxFastqId and tenxFastqNames give names Cell Ranger accepts", {
  expect_identical(tenxFastqId("sampleA"), "sampleA")
  expect_identical(tenxFastqId("sample A.1", "VdjT"), "sample_A_1_VdjT")

  ## sample number, lane and chunk are kept, the prefix is replaced
  nm <- tenxFastqNames(
    c("/r/old_S7_L001_R1_001.fastq.gz", "/r/old_S7_L002_R1_001.fastq.gz"),
    "new"
  )
  expect_identical(nm$Read1, c("new_S7_L001_R1_001.fastq.gz", "new_S7_L002_R1_001.fastq.gz"))
  expect_identical(nm$Read2, c("new_S7_L001_R2_001.fastq.gz", "new_S7_L002_R2_001.fastq.gz"))

  ## no lane splitting: the lane is added
  expect_identical(
    tenxFastqNames("/r/old_S3_R1_001.fastq.gz", "new")$Read1,
    "new_S3_L001_R1_001.fastq.gz"
  )
  ## names that are not bcl2fastq style, or that would collide, are numbered
  nm <- tenxFastqNames(c("/r/a_1.fq.gz", "/r/b_S1_L001_R1_001.fastq.gz"), "new")
  expect_identical(nm$Read1, c("new_S1_L001_R1_001.fastq.gz", "new_S1_L002_R1_001.fastq.gz"))
  nm <- tenxFastqNames(
    c("/r/a_S1_L001_R1_001.fastq.gz", "/r/b_S1_L001_R1_001.fastq.gz"),
    "new"
  )
  expect_identical(nm$Read2, c("new_S1_L001_R2_001.fastq.gz", "new_S1_L002_R2_001.fastq.gz"))
  ## a plain file keeps a plain extension
  expect_identical(
    tenxFastqNames("/r/old_S1_L001_R1_001.fastq", "new")$Read2,
    "new_S1_L001_R2_001.fastq"
  )
})

test_that("subsampledReadCounts thins every file by the same factor", {
  expect_equal(subsampledReadCounts(c(1000, 400, 1, 0), 4), c(250, 100, 1, 0))
  expect_equal(subsampledReadCounts(c(10, 7), 1), c(10, 7))
  expect_error(subsampledReadCounts(10, 0.5))
})

test_that("link10xFastqPaths links comma-separated files under the sample name", {
  root <- tempfile("gstore")
  run1 <- writeFastqPair(file.path(root, "p1/run1"), "old_S5_L001", 20)
  run1b <- writeFastqPair(file.path(root, "p1/run1"), "old_S5_L002", 20, firstId = 101)
  run2 <- writeFastqPair(file.path(root, "p1/run2"), "other_S2_L001", 20, firstId = 201)
  rel <- function(x) sub(paste0(root, "/"), "", x, fixed = TRUE)
  ## the Read2 list is in another order than the Read1 list
  input <- makeInput(root, "new.name", list(
    `Read1 [File]` = paste(rel(c(run1[1], run1b[1], run2[1])), collapse = ","),
    `Read2 [File]` = paste(rel(c(run2[2], run1b[2], run1[2])), collapse = ",")
  ))
  withr::local_dir(withr::local_tempdir())
  dirs <- link10xFastqPaths(input, list(dataRoot = root), "new.name")

  expect_identical(
    dirs,
    file.path(getwd(), "fastqs", c("run1", "run2"), "new_name")
  )
  expect_setequal(
    list.files(dirs[1]),
    c("new_name_S5_L001_R1_001.fastq.gz", "new_name_S5_L001_R2_001.fastq.gz",
      "new_name_S5_L002_R1_001.fastq.gz", "new_name_S5_L002_R2_001.fastq.gz")
  )
  expect_setequal(
    list.files(dirs[2]),
    c("new_name_S2_L001_R1_001.fastq.gz", "new_name_S2_L001_R2_001.fastq.gz")
  )
  expect_identical(
    Sys.readlink(file.path(dirs[1], "new_name_S5_L002_R2_001.fastq.gz")),
    run1b[2]
  )
  expect_identical(
    Sys.readlink(file.path(dirs[2], "new_name_S2_L001_R2_001.fastq.gz")),
    run2[2]
  )
})

test_that("link10xFastqPaths subsamples every file by subsampleReads", {
  skipWithoutSeqtk()
  root <- tempfile("gstore")
  lane1 <- writeFastqPair(file.path(root, "p1/run1"), "s_S1_L001", 400)
  lane2 <- writeFastqPair(file.path(root, "p1/run1"), "s_S1_L002", 100, firstId = 1001)
  run2 <- writeFastqPair(file.path(root, "p1/run2"), "s_S4_L001", 200, firstId = 2001)
  rel <- function(x) sub(paste0(root, "/"), "", x, fixed = TRUE)
  input <- makeInput(root, "s", list(
    `Read1 [File]` = paste(rel(c(lane1[1], lane2[1], run2[1])), collapse = ","),
    `Read2 [File]` = paste(rel(c(lane1[2], lane2[2], run2[2])), collapse = ",")
  ))
  withr::local_dir(withr::local_tempdir())
  dirs <- link10xFastqPaths(
    input,
    list(dataRoot = root, cores = 2),
    "s",
    subsampleReads = 4
  )

  r1 <- file.path(
    rep(dirs, c(2, 1)),
    c("s_S1_L001_R1_001.fastq.gz", "s_S1_L002_R1_001.fastq.gz", "s_S4_L001_R1_001.fastq.gz")
  )
  r2 <- sub("_R1_", "_R2_", r1)
  expect_true(all(file.exists(c(r1, r2))))
  expect_true(all(Sys.readlink(c(r1, r2)) == "")) # copies, not links
  ## each file keeps a quarter of its own reads, and the pairs stay together
  expect_identical(lengths(lapply(r1, readIds)), c(100L, 25L, 50L))
  for (i in seq_along(r1)) {
    expect_identical(readIds(r1[i]), readIds(r2[i]))
  }
  expect_true(all(readIds(r1[2]) %in% readIds(lane2[1])))
})

test_that("link10xFastqPaths keeps the libraries of a sample apart", {
  root <- tempfile("gstore")
  gex <- writeFastqPair(file.path(root, "p1/run1"), "s_S1_L001", 10)
  vdj <- writeFastqPair(file.path(root, "p1/run1"), "s_vdj_S2_L001", 10)
  rel <- function(x) sub(paste0(root, "/"), "", x, fixed = TRUE)
  input <- makeInput(root, "s", list(
    `Read1 [File]` = rel(gex[1]),
    `Read2 [File]` = rel(gex[2]),
    `VdjT Read1 [File]` = rel(vdj[1]),
    `VdjT Read2 [File]` = rel(vdj[2])
  ))
  withr::local_dir(withr::local_tempdir())
  gexDir <- link10xFastqPaths(input, list(dataRoot = root), "s")
  vdjDir <- link10xFastqPaths(input, list(dataRoot = root), "s", modality = "VdjT")

  expect_identical(basename(vdjDir), tenxFastqId("s", "VdjT"))
  expect_false(identical(gexDir, vdjDir))
  expect_setequal(
    list.files(vdjDir),
    c("s_VdjT_S2_L001_R1_001.fastq.gz", "s_VdjT_S2_L001_R2_001.fastq.gz")
  )
  expect_setequal(
    list.files(gexDir),
    c("s_S1_L001_R1_001.fastq.gz", "s_S1_L001_R2_001.fastq.gz")
  )
})

test_that("link10xFastqPaths rejects inconsistent file lists", {
  root <- tempfile("gstore")
  fq <- writeFastqPair(file.path(root, "p1/run1"), "s_S1_L001", 10)
  rel <- function(x) sub(paste0(root, "/"), "", x, fixed = TRUE)
  withr::local_dir(withr::local_tempdir())
  unequal <- makeInput(root, "s", list(
    `Read1 [File]` = paste(rel(fq[1]), rel(fq[1]), sep = ","),
    `Read2 [File]` = rel(fq[2])
  ))
  expect_error(link10xFastqPaths(unequal, list(dataRoot = root), "s"), "Unequal number")
  twice <- makeInput(root, "s", list(
    `Read1 [File]` = paste(rel(fq[1]), rel(fq[1]), sep = ","),
    `Read2 [File]` = paste(rel(fq[2]), rel(fq[2]), sep = ",")
  ))
  expect_error(link10xFastqPaths(twice, list(dataRoot = root), "s"), "more than once")
})
