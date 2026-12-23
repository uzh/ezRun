## The annotation files separate the GO IDs of a gene with "; " (GENCODE and Ensembl references) or
## with ";" (Arabidopsis TAIR10). With only "; " supported, a TAIR10 gene with more than one ID gave a
## single string that is no GO ID; the gene was dropped from the enrichment without a message.
test_that("goStringsToList splits both separators", {
  expected <- list(a = c("GO:0006355", "GO:0009908"), b = "GO:0001666", c = character(0))
  expect_identical(goStringsToList(c("GO:0006355; GO:0009908", "GO:0001666", ""), letters[1:3]), expected)
  expect_identical(goStringsToList(c("GO:0006355;GO:0009908", "GO:0001666", ""), letters[1:3]), expected)
})

test_that("goStringsToList returns a repeated ID once", {
  expect_identical(
    goStringsToList("GO:0006355;GO:0006355;GO:0009908;GO:0006355"),
    list(c("GO:0006355", "GO:0009908"))
  )
})

test_that("aggregateGoAnnotation merges the transcripts of a gene with both separators", {
  genes <- c(t1 = "g1", t2 = "g1", t3 = "g2")
  for (sep in c("; ", ";")) {
    seqAnno <- data.frame(
      "GO BP" = c(paste("GO:0006355", "GO:0009908", sep = sep), "GO:0006355", "GO:0001666"),
      row.names = names(genes), check.names = FALSE
    )
    res <- aggregateGoAnnotation(seqAnno, genes, goColumns = "GO BP")
    expect_identical(goStringsToList(res[["GO BP"]], rownames(res)),
      list(g1 = c("GO:0006355", "GO:0009908"), g2 = "GO:0001666"), label = sep)
  }
})
