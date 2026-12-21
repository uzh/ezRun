test_that("CellRanger 11+ runs the multi config through count", {
  expect_equal(cellRangerMultiSubcommand("Aligner/CellRanger/11.0.0"), "cellranger count")
  expect_equal(cellRangerMultiSubcommand("Aligner/CellRanger/12.1.0"), "cellranger count")
  expect_equal(cellRangerMultiSubcommand("Aligner/CellRanger/10.1.0"), "cellranger multi")
  expect_equal(cellRangerMultiSubcommand("Aligner/CellRanger/9.0.0"), "cellranger multi")
  expect_equal(cellRangerMultiSubcommand(NULL), "cellranger multi")
  expect_equal(cellRangerMultiSubcommand(""), "cellranger multi")
})

test_that("CellRanger 11+ builds references with buildref", {
  expect_equal(cellRangerBuildRefCommand("Aligner/CellRanger/11.0.0", "gex"), "cellranger buildref gex")
  expect_equal(cellRangerBuildRefCommand("Aligner/CellRanger/11.0.0", "vdj"), "cellranger buildref vdj")
  expect_equal(cellRangerBuildRefCommand("Aligner/CellRanger/10.1.0", "gex"), "cellranger mkref")
  expect_equal(cellRangerBuildRefCommand("Aligner/CellRanger/10.1.0", "vdj"), "cellranger mkvdjref")
  # SpaceRanger apps share getCellRangerGEXReference() and set no CellRangerVersion
  expect_equal(cellRangerBuildRefCommand(NULL, "gex"), "cellranger mkref")
  expect_true(is.na(cellRangerMajorVersion(NULL)))
  expect_equal(cellRangerMajorVersion("Aligner/CellRanger/11.0.0"), 11)
})
