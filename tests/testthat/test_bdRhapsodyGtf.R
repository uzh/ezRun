context("BD Rhapsody reference GTF")

test_that("addMissingGeneRows adds a gene row for transcripts without one", {
  require(rtracklayer)
  gtfLines <- c(
    'chr1\tHAVANA\tgene\t100\t500\t.\t+\t.\tgene_id "G1"; gene_name "A"; gene_biotype "protein_coding";',
    'chr1\tHAVANA\ttranscript\t100\t500\t.\t+\t.\tgene_id "G1"; gene_name "A"; gene_biotype "protein_coding"; transcript_id "T1"; transcript_type "protein_coding";',
    'chr1\tHAVANA\texon\t100\t500\t.\t+\t.\tgene_id "G1"; gene_name "A"; gene_biotype "protein_coding"; transcript_id "T1"; transcript_type "protein_coding"; exon_number "1";',
    'chr1\tHAVANA\ttranscript\t1000\t1800\t.\t-\t.\tgene_id "G2"; gene_name "B"; gene_biotype "protein_coding"; transcript_id "T2"; transcript_type "nonsense_mediated_decay";',
    'chr1\tHAVANA\texon\t1000\t1800\t.\t-\t.\tgene_id "G2"; gene_name "B"; gene_biotype "protein_coding"; transcript_id "T2"; transcript_type "nonsense_mediated_decay"; exon_number "1";',
    'chr1\tHAVANA\ttranscript\t900\t1500\t.\t-\t.\tgene_id "G2"; gene_name "B"; gene_biotype "protein_coding"; transcript_id "T3"; transcript_type "protein_coding";',
    'chr1\tHAVANA\texon\t900\t1500\t.\t-\t.\tgene_id "G2"; gene_name "B"; gene_biotype "protein_coding"; transcript_id "T3"; transcript_type "protein_coding"; exon_number "1";'
  )
  gtfFn <- tempfile(fileext = ".gtf")
  writeLines(gtfLines, gtfFn)
  gtf <- import(gtfFn)

  fixed <- addMissingGeneRows(gtf)
  genes <- fixed[fixed$type == "gene"]
  expect_equal(length(fixed), length(gtf) + 1)
  expect_setequal(genes$gene_id, c("G1", "G2"))
  g2 <- genes[genes$gene_id == "G2"]
  expect_equal(c(start(g2), end(g2)), c(900L, 1800L))
  expect_equal(as.character(strand(g2)), "-")
  expect_equal(g2$gene_name, "B")
  expect_equal(g2$gene_biotype, "protein_coding")
  expect_true(is.na(g2$transcript_id))
  expect_true(is.na(g2$transcript_type))
  ## the added gene row comes before the rows of its gene
  expect_equal(which(fixed$gene_id == "G2")[1], which(fixed$type == "gene" & fixed$gene_id == "G2"))
  ## a GTF without orphans is returned unchanged
  expect_identical(addMissingGeneRows(gtf[gtf$gene_id == "G1"]), gtf[gtf$gene_id == "G1"])
  ## a gene row without transcripts is dropped (Rhapsody 4.0 validator rejects it)
  childless <- gtf[gtf$gene_id == "G1" & gtf$type == "gene"]
  childless$gene_id <- "G3"
  fixed3 <- addMissingGeneRows(c(gtf, childless))
  expect_false("G3" %in% fixed3$gene_id)
  expect_setequal(fixed3$gene_id[fixed3$type == "gene"], c("G1", "G2"))
  ## export round trip keeps the gene row
  outFn <- tempfile(fileext = ".gtf")
  export.gff2(fixed, con = outFn)
  expect_true(any(grepl('\tgene\t900\t1800\t.*gene_id "G2"', readLines(outFn))))
})

test_that("moveBdRefArchive keeps an archive already in the working dir", {
  ## controlSeqs: the reference is built in the job dir, so source == target
  wd <- tempfile("bdref_wd"); dir.create(wd)
  old <- setwd(wd); on.exit(setwd(old), add = TRUE)
  refArchive <- file.path(getwd(), "BD-WTA_customised_Ref_Rhap_reference.tar.gz")
  writeLines("x", basename(refArchive))
  expect_silent(res <- moveBdRefArchive(refArchive))
  expect_equal(res, refArchive)
  expect_true(file.exists(refArchive))

  ## shared reference: archive built in cwd, moved next to the annotation
  target <- tempfile("bdref_target"); dir.create(target)
  refArchive2 <- file.path(target, "genes_BD-WTA_SC__Index_Rhap_reference.tar.gz")
  writeLines("y", basename(refArchive2))
  moveBdRefArchive(refArchive2)
  expect_true(file.exists(refArchive2))
  expect_false(file.exists(basename(refArchive2)))
})
