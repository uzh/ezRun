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

test_that("subsampleFastqFile samples a fraction in one pass and keeps the pairs together", {
  skipWithoutSeqtk()
  dir <- tempfile("subsample")
  fq <- writeFastqPair(dir, "s_S1_L001", 2000)
  out <- file.path(dir, c("sub_R1.fastq.gz", "sub_R2.fastq.gz"))
  subsampleFastqFile(fq[1], out[1], fraction = 0.25)
  subsampleFastqFile(fq[2], out[2], fraction = 0.25, threads = 2)

  ## every read is kept with probability 0.25: about 500 of the 2000 reads
  ids1 <- readIds(out[1])
  expect_gt(length(ids1), 375)
  expect_lt(length(ids1), 625)
  expect_identical(ids1, readIds(out[2]))
  expect_false(is.unsorted(ids1)) # file order is kept
  expect_true(all(ids1 %in% readIds(fq[1])))
  expect_true(all(nchar(readLines(out[2])[seq(2, 4 * length(ids1), by = 4)]) == 90))

  ## same seed, same reads; another seed, other reads
  again <- file.path(dir, "again_R1.fastq.gz")
  subsampleFastqFile(fq[1], again, fraction = 0.25)
  expect_identical(readIds(again), ids1)
  other <- file.path(dir, "other_R1.fastq.gz")
  subsampleFastqFile(fq[1], other, fraction = 0.25, seed = 7L)
  expect_false(identical(readIds(other), ids1))

  ## a plain file is read and written as it is
  plainIn <- file.path(dir, "plain_R1.fastq")
  writeLines(readLines(fq[1]), plainIn)
  plainOut <- file.path(dir, "plainSub_R1.fastq")
  subsampleFastqFile(plainIn, plainOut, fraction = 0.25)
  expect_identical(readBin(plainOut, "raw", 1), charToRaw("@")) # not gzipped
  expect_identical(readIds(plainOut), ids1)
})

test_that("subsampleFastqFile takes either nReads or a fraction below 1", {
  dir <- tempfile("subsample")
  fq <- writeFastqPair(dir, "s_S1_L001", 10)
  out <- file.path(dir, "out.fastq.gz")
  expect_error(subsampleFastqFile(fq[1], out), "either nReads or fraction")
  expect_error(
    subsampleFastqFile(fq[1], out, nReads = 5, fraction = 0.5),
    "either nReads or fraction"
  )
  ## seqtk would read a fraction of 1 as one read; 1 - 1e-16 is below 1 but
  ## would be written into the command as 1
  for (fraction in c(1, 1.5, 0, -0.5, 1 - 1e-16)) {
    expect_error(
      subsampleFastqFile(fq[1], out, fraction = fraction),
      "fraction must be above 0 and below 1"
    )
  }
  expect_error(subsampleFastqFile(fq[1], out, fraction = NA))
  expect_false(file.exists(out))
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

test_that("ezMethodSubsampleFastq subsamples every sample and stops if one fails", {
  skipWithoutSeqtk()
  root <- tempfile("gstore")
  a <- writeFastqPair(file.path(root, "p1"), "a_S1_L001", 300)
  b <- writeFastqPair(file.path(root, "p1"), "b_S2_L001", 300)
  rel <- function(x) sub(paste0(root, "/"), "", x, fixed = TRUE)
  input <- makeInput(root, c("a", "b"), list(
    `Read1 [File]` = rel(c(a[1], b[1])),
    `Read2 [File]` = rel(c(a[2], b[2])),
    `Read Count` = c(300, 300)
  ))
  withr::local_dir(withr::local_tempdir())

  ## two samples on two cores: the samples run in forked processes
  output <- ezMethodSubsampleFastq(input, param = list(paired = TRUE, cores = 2), n = 100)
  expect_equal(unname(output$getColumn("Read Count")), c(100, 100))
  for (sm in c("a", "b")) {
    ids1 <- readIds(output$getColumn("Read1")[sm])
    expect_length(ids1, 100)
    expect_identical(ids1, readIds(output$getColumn("Read2")[sm]))
  }
  ## single-end: only Read1 is written, and the jobs still report back
  single <- ezMethodSubsampleFastq(input, param = list(paired = FALSE, cores = 2), n = 50)
  expect_false(single$hasColumn("Read2"))
  expect_length(readIds(single$getColumn("Read1")["b"]), 50)

  ## a sample that cannot be subsampled stops the run, also in a forked process
  file.remove(b[1])
  printed <- capture.output(
    failure <- tryCatch(
      suppressWarnings(
        ezMethodSubsampleFastq(input, param = list(paired = TRUE, cores = 2), n = 100)
      ),
      error = function(e) e
    )
  )
  expect_s3_class(failure, "error")
  expect_match(paste(printed, collapse = "\n"), "not readable")
})

test_that("ezMethodSubsampleFastq stops when seqtk is missing", {
  root <- tempfile("gstore")
  a <- writeFastqPair(file.path(root, "p1"), "a_S1_L001", 20)
  b <- writeFastqPair(file.path(root, "p1"), "b_S2_L001", 20)
  rel <- function(x) sub(paste0(root, "/"), "", x, fixed = TRUE)
  input <- makeInput(root, c("a", "b"), list(
    `Read1 [File]` = rel(c(a[1], b[1])),
    `Read2 [File]` = rel(c(a[2], b[2])),
    `Read Count` = c(20, 20)
  ))
  withr::local_dir(withr::local_tempdir())
  withr::local_envvar(PATH = root)
  printed <- capture.output(
    failure <- tryCatch(
      suppressWarnings(
        ezMethodSubsampleFastq(input, param = list(paired = TRUE, cores = 2), n = 10)
      ),
      error = function(e) e
    )
  )
  expect_s3_class(failure, "error")
  expect_match(paste(printed, collapse = "\n"), "seqtk is not on the PATH")
  expect_length(list.files(pattern = "subsample"), 0)
})

test_that("the Cell Ranger apps reject subsampling options that would be ignored", {
  expect_identical(tenx_subsample_factor(4L), 4)
  expect_identical(tenx_subsample_factor("4"), 4)
  expect_identical(tenx_subsample_factor(1L), 1)
  expect_identical(tenx_subsample_factor(NULL), 1) # not set
  ## 0 is what the integer parameter makes of a share like 0.5
  for (value in list(0L, 0.5, -2, NA, "abc", c(2, 4))) {
    expect_error(tenx_subsample_factor(value), "subsampleReads must be")
  }

  ## FASTQ files take the factor, tar archives take nReads
  expect_identical(
    check_10x_subsampling(list(subsampleReads = 4L, nReads = -1L), fastqInput = TRUE),
    4
  )
  expect_identical(
    check_10x_subsampling(list(subsampleReads = 1L, nReads = 1000000L), fastqInput = FALSE),
    1
  )
  expect_error(
    check_10x_subsampling(list(subsampleReads = 1L, nReads = 1000000L), fastqInput = TRUE),
    "nReads needs RawDataDir input"
  )
  expect_error(
    check_10x_subsampling(list(subsampleReads = 4L, nReads = -1L), fastqInput = FALSE),
    "subsampleReads needs Read1/Read2 input"
  )
  for (fastqInput in c(TRUE, FALSE)) {
    expect_error(
      check_10x_subsampling(list(subsampleReads = 0L, nReads = -1L), fastqInput = fastqInput),
      "subsampleReads must be"
    )
  }

  ## the apps check this before they touch any data
  fastqInput <- makeInput(tempdir(), "s", list(
    `Read1 [File]` = "s_R1.fastq.gz",
    `Read2 [File]` = "s_R2.fastq.gz"
  ))
  tarInput <- makeInput(tempdir(), "s", list(`RawDataDir [File]` = "s.tar"))
  expect_error(
    ezMethodCellRanger(fastqInput, NA, list(subsampleReads = 1L, nReads = 1000L)),
    "nReads needs RawDataDir input"
  )
  expect_error(
    ezMethodCellRanger(tarInput, NA, list(subsampleReads = 4L, nReads = -1L)),
    "subsampleReads needs Read1/Read2 input"
  )
  expect_error(
    prepareFastqData(tarInput, list(subsampleReads = 4L, nReads = -1L)),
    "subsampleReads needs Read1/Read2 input"
  )
})

test_that("prepareFastqData subsamples the FASTQ files of CellRangerMulti", {
  skipWithoutSeqtk()
  root <- tempfile("gstore")
  fq <- writeFastqPair(file.path(root, "p1/run1"), "old_S1_L001", 1200)
  rel <- function(x) sub(paste0(root, "/"), "", x, fixed = TRUE)
  input <- makeInput(root, "s", list(
    `Read1 [File]` = rel(fq[1]),
    `Read2 [File]` = rel(fq[2])
  ))
  param <- list(
    dataRoot = root,
    cores = 4,
    subsampleReads = 4L,
    nReads = -1L,
    TenXLibrary = "GEX",
    MultiplexingType = "none"
  )
  withr::local_dir(withr::local_tempdir())
  dirList <- prepareFastqData(input, param)

  expect_identical(dirList$sampleName, "s")
  r1 <- file.path(dirList$sampleDirs, "s_S1_L001_R1_001.fastq.gz")
  ids1 <- readIds(r1)
  expect_lt(abs(length(ids1) - 300), 75) # about a quarter of the 1200 reads
  expect_identical(ids1, readIds(sub("_R1_", "_R2_", r1)))

  ## nReads belongs to RawDataDir input, and a share is not a factor
  param$nReads <- 1000L
  expect_error(prepareFastqData(input, param), "nReads needs RawDataDir input")
  param$nReads <- -1L
  param$subsampleReads <- 0L
  expect_error(prepareFastqData(input, param), "subsampleReads must be")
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
  nReads <- c(2000, 1200, 1600)
  lane1 <- writeFastqPair(file.path(root, "p1/run1"), "s_S1_L001", nReads[1])
  lane2 <- writeFastqPair(file.path(root, "p1/run1"), "s_S1_L002", nReads[2], firstId = 10001)
  run2 <- writeFastqPair(file.path(root, "p1/run2"), "s_S4_L001", nReads[3], firstId = 20001)
  rel <- function(x) sub(paste0(root, "/"), "", x, fixed = TRUE)
  input <- makeInput(root, "s", list(
    `Read1 [File]` = paste(rel(c(lane1[1], lane2[1], run2[1])), collapse = ","),
    `Read2 [File]` = paste(rel(c(lane1[2], lane2[2], run2[2])), collapse = ",")
  ))
  withr::local_dir(withr::local_tempdir())
  ## four cores: two of the six files are subsampled at a time
  dirs <- link10xFastqPaths(
    input,
    list(dataRoot = root, cores = 4),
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
  ## each file keeps about a quarter of its own reads, and the pairs stay together
  nKept <- lengths(lapply(r1, readIds))
  expect_true(all(abs(nKept - nReads / 4) < nReads / 16))
  for (i in seq_along(r1)) {
    expect_identical(readIds(r1[i]), readIds(r2[i]))
  }
  expect_true(all(readIds(r1[2]) %in% readIds(lane2[1])))
})

test_that("link10xFastqPaths rejects a subsampleReads below 1", {
  root <- tempfile("gstore")
  fq <- writeFastqPair(file.path(root, "p1/run1"), "s_S1_L001", 10)
  rel <- function(x) sub(paste0(root, "/"), "", x, fixed = TRUE)
  input <- makeInput(root, "s", list(
    `Read1 [File]` = rel(fq[1]),
    `Read2 [File]` = rel(fq[2])
  ))
  withr::local_dir(withr::local_tempdir())
  expect_error(
    link10xFastqPaths(input, list(dataRoot = root), "s", subsampleReads = 0.5),
    "subsampleReads must be"
  )
  expect_false(dir.exists("fastqs")) # nothing was linked
})

test_that("link10xFastqPaths leaves out the files that the subsampling empties", {
  skipWithoutSeqtk()
  root <- tempfile("gstore")
  big <- writeFastqPair(file.path(root, "p1/run1"), "s_S1_L001", 4000)
  tiny <- writeFastqPair(file.path(root, "p1/run2"), "s_S1_L001", 3, firstId = 10001)
  rel <- function(x) sub(paste0(root, "/"), "", x, fixed = TRUE)
  input <- makeInput(root, "s", list(
    `Read1 [File]` = paste(rel(c(big[1], tiny[1])), collapse = ","),
    `Read2 [File]` = paste(rel(c(big[2], tiny[2])), collapse = ",")
  ))
  withr::local_dir(withr::local_tempdir())
  ## with the fixed seed, 1/200 keeps none of the three reads of run2
  dirs <- link10xFastqPaths(
    input,
    list(dataRoot = root, cores = 2),
    "s",
    subsampleReads = 200
  )
  expect_identical(dirs, file.path(getwd(), "fastqs", "run1", "s"))
  expect_setequal(
    list.files(dirs),
    c("s_S1_L001_R1_001.fastq.gz", "s_S1_L001_R2_001.fastq.gz")
  )
  expect_gt(length(readIds(file.path(dirs, "s_S1_L001_R1_001.fastq.gz"))), 0)
  expect_length(list.files(file.path(getwd(), "fastqs", "run2", "s")), 0)

  ## a sample without any reads left is an error
  onlyTiny <- makeInput(root, "s", list(
    `Read1 [File]` = rel(tiny[1]),
    `Read2 [File]` = rel(tiny[2])
  ))
  withr::local_dir(withr::local_tempdir())
  expect_error(
    link10xFastqPaths(onlyTiny, list(dataRoot = root), "s", subsampleReads = 200),
    "No reads are left"
  )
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
