## Two runs of the same two samples, as rbind()-ed and sorted by
## ezMethodMergeRunData before the rows are collapsed
make_merged_runs <- function(extraCols = list()) {
  dataset <- data.frame(
    Name = c("sampleA", "sampleA", "sampleB", "sampleB"),
    'Read1 [File]' = c("run1/A.fastq.gz", "run2/A.fastq.gz",
                       "run1/B.fastq.gz", "run2/B.fastq.gz"),
    'Read Count' = c(100, 50, 200, 20),
    'Order Id [B-Fabric]' = 1001,
    Species = "Homo sapiens (human)",
    check.names = FALSE
  )
  for (col in names(extraCols)) {
    dataset[[col]] <- extraCols[[col]]
  }
  dataset
}

expect_one_row_per_sample <- function(uniqueDataset) {
  expect_equal(nrow(uniqueDataset), 2)
  expect_equal(uniqueDataset$Name, c("sampleA", "sampleB"))
  expect_equal(as.vector(uniqueDataset[['Read Count']]), c(150, 220))
}

test_that("the old LibraryPrepKit column is dropped when it differs between runs", {
  dataset <- make_merged_runs(list(LibraryPrepKit = c("kitX", "kitY", "kitX", "kitY")))
  out <- ezRun:::merge_run_dataset_rows(dataset, "Name", paired = FALSE)
  expect_one_row_per_sample(out)
  expect_false("LibraryPrepKit" %in% colnames(out))
})

test_that("the new LibraryPrepKit [Characteristic] column is dropped when it differs between runs", {
  dataset <- make_merged_runs(
    list('LibraryPrepKit [Characteristic]' = c("kitX", "kitY", "kitX", "kitY"))
  )
  out <- ezRun:::merge_run_dataset_rows(dataset, "Name", paired = FALSE)
  expect_one_row_per_sample(out)
  expect_false("LibraryPrepKit [Characteristic]" %in% colnames(out))
})

test_that("old and new LibraryPrepKit columns are both dropped", {
  dataset <- make_merged_runs(list(
    LibraryPrepKit = c("kitX", "kitY", "kitX", "kitY"),
    'LibraryPrepKit [Characteristic]' = c("kitY", "kitX", "kitY", "kitX")
  ))
  out <- ezRun:::merge_run_dataset_rows(dataset, "Name", paired = FALSE)
  expect_one_row_per_sample(out)
  expect_false(any(c("LibraryPrepKit", "LibraryPrepKit [Characteristic]") %in% colnames(out)))
})

test_that("order-level columns are kept within one order", {
  dataset <- make_merged_runs(list(
    'SequencingApplication [Characteristic]' = "appX",
    'CustomProtocol [Characteristic]' = "protocolX"
  ))
  out <- ezRun:::merge_run_dataset_rows(dataset, "Name", paired = FALSE)
  expect_one_row_per_sample(out)
  expect_equal(out[['SequencingApplication [Characteristic]']], c("appX", "appX"))
  expect_equal(out[['CustomProtocol [Characteristic]']], c("protocolX", "protocolX"))
})

test_that("order-level columns are dropped when the runs span two orders", {
  dataset <- make_merged_runs(list(
    'SequencingApplication [Characteristic]' = c("appX", "appY", "appX", "appY"),
    'CustomProtocol [Characteristic]' = c("protocolX", "protocolY", "protocolX", "protocolY")
  ))
  dataset[['Order Id [B-Fabric]']] <- c(1001, 1002, 1001, 1002)
  out <- ezRun:::merge_run_dataset_rows(dataset, "Name", paired = FALSE)
  expect_one_row_per_sample(out)
  expect_false(any(c(
    "Order Id [B-Fabric]",
    "SequencingApplication [Characteristic]",
    "CustomProtocol [Characteristic]"
  ) %in% colnames(out)))
})

test_that("a column that differs between runs and is not dropped stops the merge", {
  dataset <- make_merged_runs(
    list('LibConc_qPCR [Characteristic]' = c(1, 2, 1, 2))
  )
  expect_error(
    ezRun:::merge_run_dataset_rows(dataset, "Name", paired = FALSE),
    "LibConc_qPCR \\[Characteristic\\]"
  )
})
