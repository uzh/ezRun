###################################################################
# Functional Genomics Center Zurich
# This code is distributed under the terms of the GNU General
# Public License Version 3, June 2007.
# The terms are available here: http://www.gnu.org/licenses/gpl.html
# www.fgcz.ch

ezMethodCellRanger <- function(input = NA, output = NA, param = NA) {
  sampleName <- input$getNames()

  # Check which input method to use
  if (input$hasColumn("Read1")) {
    #1. Link fastq files to a temporary directory
    fileLevelDirs <- link10xFastqPaths(input, param, sampleName)
  } else if (input$hasColumn("RawDataDir")) {
    sampleDirs <- sort(getFastqDirs(input, "RawDataDir", sampleName))

    #1. extract tar files if they are in tar format
    if (all(grepl("\\.tar$", sampleDirs))) {
      runDirs <- tarExtract(sampleDirs, prependUnique = TRUE)
    } else {
      stop("Require inputs to be provided in .tar files.")
    }

    #1.1 check validity of inputs
    runDirs <- normalizePath(runDirs)

    fileLevelDirs <- normalizePath(list.files(
      path = runDirs,
      full.names = TRUE
    ))
    if (any(fs::is_file(fileLevelDirs))) {
      stop(sprintf(
        "Fastq files need to nested inside a folder sharing the samplename. Offending samples: %s",
        paste(fileLevelDirs[fs::is_file(fileLevelDirs)], collapse = ", ")
      ))
    }

    #2. Subsample if chosen
    if (ezIsSpecified(param$nReads) && param$nReads > 0) {
      fileLevelDirs <- sapply(fileLevelDirs, subsample, param)
      ezLogMethods(
        "Before Cell Ranger, each FASTQ file was randomly subsampled to ",
        param$nReads, " reads with seqtk."
      )
    }

    #2.1 Fix FileNames if sampleName in dataset was changed
    cwd <- getwd()
    if (any(basename(fileLevelDirs) != sampleName)) {
      for (fileLevelDir in fileLevelDirs) {
        setwd(fileLevelDir)
        cmd <- paste(
          'rename',
          paste0('s/', basename(fileLevelDir), '/', sampleName, '/g'),
          paste0(basename(fileLevelDir), '*.gz')
        )
        ezSystem(cmd)
      }
      setwd(cwd)
    }
  } else {
    stop("Neither Read1 nor RawDataDir is specified in the input!")
  }
  fileLevelDir <- paste(fileLevelDirs, collapse = ",")
  cellRangerFolder <- str_sub(sampleName, 1, 45) %>% str_c("-cellRanger")

  #3.Generate the cellranger command with the required arguments
  switch(
    param$TenXLibrary,
    GEX = {
      #3.1. Obtain GEX the reference
      refDir <- getCellRangerGEXReference(param)
      ## Pass CellRanger an alias of the reference so it will actually run its
      ## built-in cell-type annotation; refDir itself stays untouched (and is
      ## what the controlSeqs cleanup below unlinks).
      annotRefDir <- cellRangerAnnotatableRef(refDir, param)
      if (ezIsSpecified(param$includeIntrons) && isTRUE(as.logical(param$includeIntrons))) {
        ezLogMethods(
          "Cell Ranger count included intronic reads in the gene counts."
        )
      } else {
        ezLogMethods(
          "Cell Ranger count excluded intronic reads from the gene counts."
        )
      }
      #3.2. Command
      cmd <- paste(
        "cellranger count",
        paste0("--id=", cellRangerFolder),
        paste0("--transcriptome=", annotRefDir),
        paste0("--fastqs=", fileLevelDir),
        paste0("--sample=", sampleName),
        paste0("--localmem=", param$ram),
        paste0("--localcores=", param$cores),
        paste0("--chemistry=", param$chemistry),
        if (grepl('^([89]|[1-9][0-9])', basename(param$CellRangerVersion))) {
          paste0("--create-bam ", tolower(as.character(param$keepAlignment)))
        },
        if (ezIsSpecified(param$expectedCells)) {
          paste0("--expect-cells=", param$expectedCells)
        },
        ifelse(
          ezIsSpecified(param$includeIntrons) && param$includeIntrons,
          "--include-introns=true",
          "--include-introns=false"
        )
      )
    },
    VDJ = {
      #3.1. Obtain the VDJ reference
      refDir <- getCellRangerVDJReference(param)
      #3.2. Command
      cmd <- paste(
        "cellranger vdj",
        paste0("--id=", cellRangerFolder),
        paste0("--reference=", refDir),
        paste0("--fastqs=", fileLevelDir),
        paste0("--sample=", sampleName),
        paste0("--localmem=", param$ram),
        paste0("--localcores=", param$cores)
      )
    }
  )

  #4. Add additional cellranger options if specified
  if (ezIsSpecified(param$cmdOptions)) {
    cmd <- paste(cmd, param$cmdOptions)
  }

  #5. Execute the command
  ezSystem(cmd)
  ## CellRanger >= 11 writes the sample's outputs to outs/per_sample_outs/<id>/;
  ## move them back to the pre-11 names before velocyto and the BAM/CRAM steps.
  if (flattenCellRangerPerSampleOuts(file.path(cellRangerFolder, "outs"))) {
    ezLogMethods(
      "Cell Ranger 11 writes per-sample outputs to outs/per_sample_outs/; they were moved to the top of the output folder under the names earlier Cell Ranger count versions used (e.g. sample_alignments.bam as possorted_genome_bam.bam)."
    )
    if (mergeCellRangerUnassignedAlignments(
      file.path(cellRangerFolder, "outs"), cores = param$cores
    )) {
      ezLogMethods(
        "Reads without a cell barcode, which Cell Ranger 11 writes to a separate unassigned_alignments.bam, were merged back into possorted_genome_bam.bam with samtools merge, so the alignment file holds all reads as in earlier Cell Ranger versions."
      )
    }
  }

  #6. Optional run of VeloCyto
  if (param$runVeloCyto) {
    gtfFile <- param$ezRef["refFeatureFile"]
    library(Herper)
    out <- tryCatch(
      local_CondaEnv(
        "gi_velocyto",
        pathToMiniConda = "/usr/local/ngseq/miniforge3"
      ),
      error = function(e) NULL
    )
    cmd <- paste(
      'velocyto run10x',
      cellRangerFolder,
      gtfFile,
      '-@',
      param$cores
    )
    ezSystem(cmd)
    ezLogMethods(
      "Spliced and unspliced counts for RNA velocity were computed with velocyto run10x."
    )
    ezSystem(paste(
      'mv',
      file.path(cellRangerFolder, 'velocyto'),
      file.path(cellRangerFolder, 'outs')
    ))
  }

  #7. Delete temp files and rename the final cellranger output folder
  unlink(dirname(fileLevelDirs), recursive = TRUE)
  if (exists("featureDirs")) {
    unlink(basename(featureDirs))
  }
  file.rename(file.path(cellRangerFolder, "outs"), sampleName)
  unlink(cellRangerFolder, recursive = TRUE)
  if (ezIsSpecified(param$controlSeqs)) {
    unlink(refDir, recursive = TRUE)
  }

  #8. For GEX deal with alignments
  if (param$TenXLibrary == "GEX") {
    genomeBam <- file.path(sampleName, "possorted_genome_bam.bam")
    if (param$bamStats) {
      if (file.exists(genomeBam)) {
        alignStats <- computeBamStatsSC(genomeBam, ram = param$ram)
        if (!is.null(alignStats)) {
          ezWrite.table(
            alignStats,
            file = file.path(sampleName, "CellAlignStats.txt"),
            head = "Barcode"
          )
          ezLogMethods(
            "Per-cell alignment statistics (aligned reads, UMIs",
            if ("nTso" %in% colnames(alignStats)) ", template-switch oligo reads",
            if ("nPa" %in% colnames(alignStats)) ", poly(A) reads",
            ", and exonic, intronic and intergenic reads) were computed from the Cell Ranger alignments."
          )
        }
      }
    }
    if (param$keepAlignment) {
      refFasta <- param$ezRef["refFastaFile"]
      ## we need a persistent reference
      doCramConversion <- !ezIsSpecified(param$controlSeqs) &&
        !ezIsSpecified(param$secondRef) &&
        file.exists(refFasta)
      if (doCramConversion) {
        cramFile <- sub('.bam$', '.cram', genomeBam)
        ezSystem(paste(
          'samtools view',
          '-T',
          refFasta,
          '-@',
          param$cores,
          '-o',
          cramFile,
          '-C',
          genomeBam
        ))
        ezSystem(paste0("rm ", genomeBam))
      }
    } else {
        if(file.exists(genomeBam)) {   
        ezSystem(paste0("rm ", genomeBam))
        ezSystem(paste0("rm ", genomeBam, ".bai"))
        }
    }
  }
  return("Success")
}

getFastqDirs <- function(input, column, sampleName) {
  fastqDirs <- strsplit(input$getColumn(column), ",")[[sampleName]]
  fastqDirs <- file.path(input$dataRoot, fastqDirs)
  return(fastqDirs)
}

subsample <- function(targetDir, param) {
  subDir = paste0(targetDir, "-sub")
  dir.create(subDir)
  fqFiles = list.files(
    targetDir,
    pattern = ".fastq.gz",
    full.names = TRUE,
    recursive = TRUE
  )
  stopifnot(length(fqFiles) <= 4) ## subsample commands below do only work if reads are not split in per-lane files
  for (fq in fqFiles) {
    fqSub = file.path(subDir, basename(fq))
    cmd = paste(
      "seqtk sample -s 42 -2",
      fq,
      param$nReads,
      "| pigz --fast -p1 >",
      fqSub
    )
    ezSystem(cmd)
  }
  return(subDir)
}

createLibraryFile <- function(
  sampleDirs,
  featureDirs,
  sampleName,
  featureName
) {
  libraryFn <- tempfile(pattern = "library", tmpdir = ".", fileext = ".csv")
  libraryTb <- tibble(
    fastqs = c(sampleDirs, featureDirs),
    sample = c(
      rep(sampleName, length(sampleDirs)),
      featureName
    ),
    library_type = c(
      rep("Gene Expression", length(sampleDirs)),
      rep("Antibody Capture", length(featureDirs))
    )
  )
  write_csv(libraryTb, libraryFn)
  return(libraryFn)
}

computeBamStatsSC = function(bamFile, ram = NULL) {
  ## compute stats per cell from the bam file
  if (!is.null(ram)) {
    nAlign = sum(
      ezScanBam(
        bamFile,
        tag = "CB",
        what = character(0),
        isUnmappedQuery = FALSE,
        countOnly = TRUE
      )$records
    )
    if (nAlign / ram > 20e6) {
      ezLog("computeBamStatsSC: not executed - would take too much RAM")
      return(NULL)
    }
  }
  cb = ezScanBam(
    bamFile,
    tag = "CB",
    what = character(0),
    isUnmappedQuery = FALSE
  )$tag$CB
  nReads = table(cb)
  resultFrame = data.frame(nRead = as.vector(nReads), row.names = names(nReads))
  x = ezScanBam(
    bamFile,
    tag = "UB",
    what = character(0),
    isUnmappedQuery = FALSE
  )$tag$UB
  resultFrame$nUmi = as.vector(tapply(x, cb, n_distinct))
  x = ezScanBam(
    bamFile,
    tag = "ts",
    what = character(0),
    isUnmappedQuery = FALSE
  )$tag$ts
  if (length(x) == length(cb)) {
    ## the 5' protocol does not have the ts tag
    resultFrame$nTso = as.vector(tapply(x > 3, cb, sum, na.rm = TRUE)) ## at least 3 bases
  }
  x = ezScanBam(
    bamFile,
    tag = "pa",
    what = character(0),
    isUnmappedQuery = FALSE
  )$tag$pa
  if (length(x) == length(cb)) {
    ## the 5' protocol does not have the ts tag
    resultFrame$nPa = as.vector(tapply(x > 3, cb, sum, na.rm = TRUE))
  }
  x = ezScanBam(
    bamFile,
    tag = "RE",
    what = character(0),
    isUnmappedQuery = FALSE
  )$tag$RE
  resultFrame$nIntergenic = as.vector(tapply(x == "I", cb, sum))
  resultFrame$nExonic = as.vector(tapply(x == "E", cb, sum))
  resultFrame$nIntronic = as.vector(tapply(x == "N", cb, sum))
  return(resultFrame)
}


# CellRanger 11 folded `multi` into `count`, and `count` now writes the multi
# layout even for one non-multiplexed sample (checked on 11.0.0's bundled tiny
# dataset, 2026-12-04): the top of outs/ keeps library-level files (config.csv,
# qc_report.html, raw_molecule_info.h5, unassigned_alignments.bam, library
# matrices, aggregated cell_types/<method>/all_cell_types.csv), while the
# sample's own web_summary.html, metrics_summary.csv, BAM, Loupe file, matrices,
# analysis/ and cell_types/<method>/cell_types.csv sit in
# outs/per_sample_outs/<id>/, the sample_* files under new names.
#
# CellRangerApp's dataset columns (Report, CountMatrix, AlignmentFile),
# velocyto run10x, the BAM->CRAM step and readCellRangerPanHuman() all read the
# pre-11 names at the top of outs/, so move the sample's files there:
# - the sample_* files take their pre-11 names; the sample's matrices replace the
#   library-level ones (with one sample they hold the same cells);
# - cell_types/ is MERGED, keeping the library aggregate next to the per-sample
#   cell_types.csv;
# - library-level files with no per-sample twin stay where they are.
# Returns FALSE (and changes nothing) when there is no per_sample_outs/, i.e. for
# CellRanger <= 10. Stops, before moving anything, unless there is exactly one
# sample directory: CellRangerApp runs one sample, and choosing one of several
# would silently deliver the wrong sample.
flattenCellRangerPerSampleOuts <- function(outsDir) {
  perSampleRoot <- file.path(outsDir, "per_sample_outs")
  if (!dir.exists(perSampleRoot)) {
    return(FALSE)
  }
  sampleDirs <- list.dirs(perSampleRoot, recursive = FALSE)
  if (length(sampleDirs) != 1L) {
    stop(
      "CellRanger count: expected exactly one sample in ", perSampleRoot,
      ", found ", length(sampleDirs), ": ",
      paste(basename(sampleDirs), collapse = ", ")
    )
  }
  sampleDir <- sampleDirs[[1]]
  newNames <- c(
    sample_alignments.bam = "possorted_genome_bam.bam",
    sample_alignments.bam.bai = "possorted_genome_bam.bam.bai",
    sample_alignments.bam.csi = "possorted_genome_bam.bam.csi",
    sample_cloupe.cloupe = "cloupe.cloupe",
    sample_molecule_info.h5 = "molecule_info.h5",
    sample_filtered_feature_bc_matrix = "filtered_feature_bc_matrix",
    sample_filtered_feature_bc_matrix.h5 = "filtered_feature_bc_matrix.h5",
    sample_raw_feature_bc_matrix = "raw_feature_bc_matrix",
    sample_raw_feature_bc_matrix.h5 = "raw_feature_bc_matrix.h5"
  )
  moveReplacing <- function(src, dest) {
    if (file.exists(dest)) {
      unlink(dest, recursive = TRUE)
    }
    if (!file.rename(src, dest)) {
      stop("CellRanger count: could not move ", src, " to ", dest)
    }
  }
  moveMerging <- function(src, dest) {
    if (dir.exists(src) && dir.exists(dest)) {
      for (child in list.files(src, all.files = TRUE, no.. = TRUE)) {
        moveMerging(file.path(src, child), file.path(dest, child))
      }
    } else {
      moveReplacing(src, dest)
    }
  }
  for (entry in list.files(sampleDir, all.files = TRUE, no.. = TRUE)) {
    target <- if (entry %in% names(newNames)) newNames[[entry]] else entry
    if (entry == "cell_types") {
      moveMerging(file.path(sampleDir, entry), file.path(outsDir, target))
    } else {
      moveReplacing(file.path(sampleDir, entry), file.path(outsDir, target))
    }
  }
  leftover <- list.files(perSampleRoot, recursive = TRUE, all.files = TRUE)
  if (length(leftover) > 0) {
    stop(
      "CellRanger count: files left in ", perSampleRoot, " after moving: ",
      paste(leftover, collapse = ", ")
    )
  }
  unlink(perSampleRoot, recursive = TRUE)
  TRUE
}

# CellRanger 11 also splits the alignments: the sample's BAM keeps only reads
# with a cell barcode (CB tag), and reads without one go to
# outs/unassigned_alignments.bam. On 11.0.0's tiny dataset the two held
# 437,023 + 24,060 = 461,083 reads, exactly the reads of 10.1.0's
# possorted_genome_bam.bam on the same input. Merge them back so the delivered
# BAM/CRAM keeps its pre-11 content, and so no uncompressed second BAM is
# shipped. Both are coordinate-sorted, so samtools merge streams. Returns FALSE
# (and changes nothing) unless both BAMs exist, i.e. for CellRanger <= 10 or
# when no BAM was created (keepAlignment = FALSE).
mergeCellRangerUnassignedAlignments <- function(outsDir, cores = 1) {
  bam <- file.path(outsDir, "possorted_genome_bam.bam")
  unassigned <- file.path(outsDir, "unassigned_alignments.bam")
  if (!file.exists(bam) || !file.exists(unassigned)) {
    return(FALSE)
  }
  merged <- file.path(outsDir, "possorted_genome_bam.merged.bam")
  ## CellRanger writes a .csi instead of a .bai when a contig is too long for one
  csi <- file.exists(paste0(bam, ".csi")) && !file.exists(paste0(bam, ".bai"))
  ezSystem(paste("samtools merge -f -@", cores, "-o", merged, bam, unassigned))
  ezSystem(paste("samtools index", if (csi) "-c", "-@", cores, merged))
  idx <- if (csi) ".csi" else ".bai"
  unlink(c(bam, paste0(bam, c(".bai", ".csi")),
           unassigned, paste0(unassigned, c(".bai", ".csi"))))
  if (!file.rename(merged, bam) ||
      !file.rename(paste0(merged, idx), paste0(bam, idx))) {
    stop("CellRanger count: could not rename ", merged, " to ", bam)
  }
  TRUE
}

# CellRanger >= 10.1.0 runs the Pan-Human Azimuth cell-type model LOCALLY and by
# default (no 10x Cloud account, no --cell-annotation-model flag, ~18s for 20k
# cells). It only does so when the reference DECLARES a genome name it
# recognises: cellranger's GENOMES_WITH_SUPPORTED_LOCAL_MODELS is
# c("hg19","GRCh38","GRCh39"), matched as a SUBSTRING of reference.json$genomes.
#
# FGCZ references declare the index directory name instead, e.g.
# "genes_10XGEX_SC_Mt_rRNA-Mt_tRNA-protein_coding-rRNA-tRNA_Index". None of the
# supported names is a substring of that, so cellranger logs
#   Exiting because genome: [...] ... and is_human: False
# and skips annotation SILENTLY - count still succeeds, there is simply no
# outs/cell_types/ directory. Every FGCZ human run has been missing this.
#
# Renaming the shared production references would fix it but changes the genome
# string in every future output and is not ours to do. Instead hand cellranger a
# tiny alias directory: symlinks to the real fasta/genes/star (so the 31 GB index
# is not copied - the alias is ~16 KB) plus our own reference.json whose
# `genomes` field says GRCh38. Verified: cellranger takes the genome name from
# reference.json and ignores the directory basename, so this is sufficient.
#
# Human only, because the model is pan-HUMAN; on any other species this is a
# no-op. Never fails the job: on any problem it returns the original refDir and
# the run proceeds exactly as before, just without annotation.
#
# Older CellRangers have no local model at all, so the alias would buy nothing;
# they are left with the original reference. An unparseable version is treated
# as too old.
cellRangerAnnotatableRef <- function(refDir, param, aliasParent = getwd()) {
  supported <- c("hg19", "GRCh38", "GRCh39")
  tryCatch(
    {
      crVersion <- if (ezIsSpecified(param$CellRangerVersion)) {
        tryCatch(
          numeric_version(basename(param$CellRangerVersion)),
          error = function(e) NULL,
          warning = function(w) NULL
        )
      }
      if (is.null(crVersion) || crVersion < numeric_version("10.1.0")) {
        return(refDir)
      }
      if (!identical(getSpecies(param$refBuild), "Human")) {
        return(refDir)
      }
      jsonFile <- file.path(refDir, "reference.json")
      if (!file.exists(jsonFile)) {
        return(refDir)
      }
      ref <- jsonlite::fromJSON(jsonFile, simplifyVector = TRUE)
      genomes <- as.character(unlist(ref$genomes))
      ## Multi-genome references are unsupported by cell annotation anyway.
      if (length(genomes) != 1L) {
        return(refDir)
      }
      if (any(vapply(
        supported,
        function(s) grepl(s, genomes, fixed = TRUE),
        logical(1)
      ))) {
        return(refDir) ## already annotatable, e.g. a 10x-supplied reference
      }
      aliasDir <- file.path(aliasParent, "10X_annotatable_Ref")
      unlink(aliasDir, recursive = TRUE)
      dir.create(aliasDir, recursive = TRUE, showWarnings = FALSE)
      for (entry in list.files(refDir, all.files = FALSE)) {
        if (identical(entry, "reference.json")) next
        file.symlink(file.path(refDir, entry), file.path(aliasDir, entry))
      }
      ref$genomes <- "GRCh38"
      ## CellRanger needs these three as JSON arrays and version as a string;
      ## auto_unbox would scalarise them and `version: null` round-trips to {}.
      for (fld in c("genomes", "input_fasta_files", "input_gtf_files")) {
        if (!is.null(ref[[fld]])) {
          ref[[fld]] <- I(as.character(ref[[fld]]))
        }
      }
      ref$version <- if (
        is.character(ref$version) &&
          length(ref$version) == 1L &&
          nzchar(ref$version)
      ) {
        ref$version
      } else {
        genomes ## keep the original genome label rather than inventing one
      }
      writeLines(
        jsonlite::toJSON(ref, auto_unbox = TRUE, pretty = TRUE),
        file.path(aliasDir, "reference.json")
      )
      ## Fail closed: only use the alias if it actually looks like a reference.
      if (!all(file.exists(file.path(aliasDir, list.files(refDir))))) {
        return(refDir)
      }
      futile.logger::flog.info(
        "CellRanger cell annotation: reference declares genome '%s', which has no local model; using alias %s declaring GRCh38",
        genomes,
        aliasDir
      )
      return(aliasDir)
    },
    error = function(e) {
      futile.logger::flog.warn(
        "Could not build an annotatable reference alias (%s); continuing with %s, cell annotation will be skipped",
        conditionMessage(e),
        refDir
      )
      return(refDir)
    }
  )
}

getCellRangerGEXReference <- function(param) {
  require(rtracklayer)
  cwd <- getwd()
  on.exit(setwd(cwd), add = TRUE)

  if (
    ezIsSpecified(param$controlSeqs) |
      ezIsSpecified(param$secondRef) |
      ezIsSpecified(param$extendThreePrime)
  ) {
    refDir <- file.path(getwd(), "10X_customised_Ref")
  } else {
    if (ezIsSpecified(param$transcriptTypes)) {
      cellRangerBase <- paste(sort(param$transcriptTypes), collapse = "-")
      ## This is a combination of transcript types to use.
    } else {
      cellRangerBase <- ""
    }
    refDir <- sub(
      "\\.gtf$",
      paste0("_10XGEX_SC_", cellRangerBase, "_Index"),
      param$ezRef["refFeatureFile"]
    )
  }

  lockFile <- paste0(refDir, ".lock")
  i <- 0
  while (file.exists(lockFile) && i < INDEX_BUILD_TIMEOUT) {
    ### somebody else builds and we wait
    Sys.sleep(60)
    i <- i + 1
  }
  if (file.exists(lockFile)) {
    stop(paste(
      "reference building still in progress after",
      INDEX_BUILD_TIMEOUT,
      "min"
    ))
  }
  ## there is no lock file
  if (file.exists(refDir)) {
    ## we assume the index is built and complete
    if (basename(refDir) != "10X_customised_Ref") {
      ezLogMethods(
        "The 10x reference was built with cellranger mkref from the genome and gene annotation of the reference build",
        if (ezIsSpecified(param$transcriptTypes)) {
          paste0(
            ", restricted to genes of type ",
            paste(sort(param$transcriptTypes), collapse = ", ")
          )
        },
        "."
      )
    }
    return(refDir)
  }

  ## we have to build the reference
  setwd(dirname(refDir))
  ezWrite(Sys.info(), con = lockFile)
  on.exit(file.remove(lockFile), add = TRUE)

  job <- ezJobStart("10X CellRanger build")

  if (ezIsSpecified(param$controlSeqs)) {
    ## make reference genome
    genomeLocalFn <- tempfile(
      pattern = "genome",
      tmpdir = getwd(),
      fileext = ".fa"
    )
    file.copy(from = param$ezRef@refFastaFile, to = genomeLocalFn)
    writeXStringSet(
      getControlSeqs(param$controlSeqs),
      filepath = genomeLocalFn,
      append = TRUE
    )
    ezLogMethods(
      "The control sequences ",
      paste(param$controlSeqs, collapse = ", "),
      " (FGCZ control sequence collection) were added to the 10x reference."
    )
    on.exit(file.remove(genomeLocalFn), add = TRUE)
  } else if (ezIsSpecified(param$secondRef)) {
    ## make reference genome
    genomeLocalFn <- tempfile(
      pattern = "genome",
      tmpdir = getwd(),
      fileext = ".fa"
    )
    file.copy(from = param$ezRef@refFastaFile, to = genomeLocalFn)
    secondaryRef <- readDNAStringSet(param$secondRef)
    writeXStringSet(secondaryRef, filepath = genomeLocalFn, append = TRUE)
    ezLogMethods(
      "The ", length(secondaryRef),
      " secondary reference sequences were added to the 10x reference."
    )
    on.exit(file.remove(genomeLocalFn), add = TRUE)
  } else {
    genomeLocalFn <- param$ezRef@refFastaFile
  }

  ## make gtf
  gtfFile <- tempfile(
    pattern = "genes",
    tmpdir = getwd(),
    fileext = ".gtf"
  )
  if (ezIsSpecified(param$transcriptTypes)) {
    export.gff2(gtfByTxTypes(param, param$transcriptTypes), con = gtfFile)
    ezLogMethods(
      "The 10x reference annotation was restricted to genes of type ",
      paste(sort(param$transcriptTypes), collapse = ", "),
      "."
    )
  } else {
    file.copy(from = param$ezRef@refFeatureFile, to = gtfFile)
  }
  if (ezIsSpecified(param$controlSeqs) | ezIsSpecified(param$secondRef)) {
    extraGR <- makeExtraControlSeqGR(param)
    gtfExtraFn <- tempfile(
      pattern = "extraSeqs",
      tmpdir = getwd(),
      fileext = ".gtf"
    )
    on.exit(file.remove(gtfExtraFn), add = TRUE)
    export.gff2(extraGR, con = gtfExtraFn)
    ezSystem(paste("cat", gtfExtraFn, ">>", gtfFile))
    if (
      !ezIsSpecified(param$controlSeqs) &&
        file.exists(sub(".fa", ".gtf", param$secondRef))
    ) {
      ezLogMethods(
        "The added sequences were annotated from their accompanying GTF file."
      )
    } else {
      ezLogMethods(
        "Each added sequence was annotated as a single gene spanning the whole sequence."
      )
    }
  }

  if (ezIsSpecified(param$extendThreePrime)) {
    gtf <- rtracklayer::import(gtfFile)
    seqLengths <- readDNAStringSet(genomeLocalFn)
    seqLengths <- setNames(width(seqLengths), names(seqLengths))
    gtf <- extendGtfThreePrime(
      gtf,
      as.integer(param$extendThreePrime),
      seqLengths
    )
    rtracklayer::export.gff2(gtf, con = gtfFile)
    ezLogMethods(
      "In the 10x reference annotation, the 3' ends of protein-coding genes were extended by up to ",
      as.integer(param$extendThreePrime),
      " bases, without overlapping the next gene on the same strand."
    )
  }

  cmd <- paste(
    "cellranger mkref",
    "--memgb",
    param$ram,
    "--localmem",
    param$ram,
    "--disable-ui",
    paste0("--genome=", basename(refDir)),
    paste0("--fasta=", genomeLocalFn),
    paste0("--genes=", gtfFile),
    paste0("--nthreads=", param$cores)
  )
  ezSystem(cmd)
  ezLogMethods(
    "The 10x reference was built with cellranger mkref from the genome and gene annotation of the reference build",
    if (
      ezIsSpecified(param$controlSeqs) ||
        ezIsSpecified(param$secondRef) ||
        ezIsSpecified(param$extendThreePrime) ||
        ezIsSpecified(param$transcriptTypes)
    ) {
      ", modified as described above"
    },
    "."
  )
  file.remove(gtfFile)

  return(refDir)
}

getCellRangerVDJReference <- function(param) {
  require(rtracklayer)
  cwd <- getwd()
  on.exit(setwd(cwd), add = TRUE)

  refDir <- sub(
    "\\.gtf$",
    "_10XVDJ_Index",
    param$ezRef["refFeatureFile"]
  )

  lockFile <- paste0(refDir, ".lock")
  i <- 0
  while (file.exists(lockFile) && i < INDEX_BUILD_TIMEOUT) {
    ### somebody else builds and we wait
    Sys.sleep(60)
    i <- i + 1
  }
  if (file.exists(lockFile)) {
    stop(paste(
      "reference building still in progress after",
      INDEX_BUILD_TIMEOUT,
      "min"
    ))
  }
  ## there is no lock file
  if (file.exists(refDir)) {
    ## we assume the index is built and complete
    ezLogMethods(
      "The V(D)J reference was built with cellranger mkvdjref from the genome and gene annotation of the reference build."
    )
    return(refDir)
  }

  ## we have to build the reference
  setwd(dirname(refDir))
  ezWrite(Sys.info(), con = lockFile)
  on.exit(file.remove(lockFile), add = TRUE)

  job <- ezJobStart("10X CellRanger build")

  cmd <- paste(
    "cellranger mkvdjref",
    paste0("--genome=", basename(refDir)),
    paste0("--fasta=", param$ezRef@refFastaFile),
    paste0("--genes=", param$ezRef@refFeatureFile)
  )
  ezSystem(cmd)
  ezLogMethods(
    "The V(D)J reference was built with cellranger mkvdjref from the genome and gene annotation of the reference build."
  )

  return(refDir)
}

link10xFastqPaths <- function(input, param, sampleName, modality = "") {
  # Modalities like VdjT, VdjB, etc. will have be named according to pattern
  # VdjBRead1, VdjBRead2, etc.
  r1ColumnName <- ifelse(
    nchar(modality) > 0,
    paste0(modality, " Read1"),
    "Read1"
  )
  r2ColumnName <- ifelse(
    nchar(modality) > 0,
    paste0(modality, " Read2"),
    "Read2"
  )
  stopifnot(
    "Read1 AND Read2 must exist for 10X data!" = input$hasColumn(r2ColumnName)
  )

  # Handle comma-separated paths in Read1
  read1Files <- strsplit(input$getColumn(r1ColumnName), ",")[[1]]
  read1Files <- file.path(param$dataRoot, read1Files)
  read1Dirs <- dirname(read1Files)
  fastqDirsUnique <- unique(sort(read1Dirs))

  # handle comma-separated paths in Read2
  read2Files <- strsplit(input$getColumn(r2ColumnName), ",")[[1]]
  read2Files <- file.path(param$dataRoot, read2Files)
  read2Dirs <- dirname(read2Files)

  stopifnot(
    "Unequal number of Read1 and Read2 files!" = length(read1Files) ==
      length(read2Files)
  )
  stopifnot(
    "Read1 and Read2 files from the same run must be in the same directories!" = all(
      fastqDirsUnique == unique(sort(read2Dirs))
    )
  )

  fastqFiles <- c(read1Files, read2Files)

  # Create a directory for the sample's fastq files
  symLinkDirParent <- file.path(getwd(), "fastqs")

  # Create symlinks for all fastq files
  fastqDirs = sapply(1:length(fastqDirsUnique), function(fastqDir_i) {
    # Get all files that are in the current directory
    runFiles <- fastqFiles[dirname(fastqFiles) == fastqDirsUnique[fastqDir_i]]
    symLinkDir <- file.path(
      symLinkDirParent,
      paste0("run", fastqDir_i),
      sampleName
    )
    dir.create(symLinkDir, recursive = TRUE, showWarnings = FALSE)
    for (i in 1:length(runFiles)) {
      targetFile <- file.path(symLinkDir, basename(runFiles[i]))
      file.symlink(runFiles[i], targetFile)
    }
    return(symLinkDir)
  })

  # Set the directory for CellRanger to use
  return(fastqDirs)
}

##' @author Opitz, Lennart
##' @template app-template
##' @templateVar method ezMethodCellRanger(input=NA, output=NA, param=NA)
##' @description Use this reference class to run
EzAppCellRanger <-
  setRefClass(
    "EzAppCellRanger",
    contains = "EzApp",
    methods = list(
      ## cellranger count/vdj unconditional per TenXLibrary; velocyto only when runVeloCyto is true;
      ## samtools (CRAM) only for GEX + keepAlignment without controlSeqs/secondRef; seqtk only when
      ## nReads > 0; Rsamtools (computeBamStatsSC) only for GEX + bamStats with a BAM (keepAlignment,
      ## or Cell Ranger < 8); Biostrings only for GEX with a customised reference (controlSeqs, secondRef or
      ## extendThreePrime).
      citation = function(param = list()) {
        gex <- identical(param$TenXLibrary, "GEX")
        keep <- isTRUE(as.logical(param$keepAlignment))
        crVersion <- tryCatch(numeric_version(basename(as.character(param$CellRangerVersion))), error = function(e) NULL)
        custom <- gex && (ezIsSpecified(param$controlSeqs) || ezIsSpecified(param$secondRef) || ezIsSpecified(param$extendThreePrime))
        c(
          "10x Genomics. Cell Ranger. https://www.10xgenomics.com/support/software/cell-ranger",
          "Zheng, G.X.Y. et al. Massively parallel digital transcriptional profiling of single cells. Nature Communications 8, 14049 (2017). https://doi.org/10.1038/ncomms14049",
          if (isTRUE(as.logical(param$runVeloCyto))) "La Manno, G. et al. RNA velocity of single cells. Nature 560, 494-498 (2018). https://doi.org/10.1038/s41586-018-0414-6",
          if (gex && isTRUE(crVersion >= "10.1.0") && identical(getSpecies(param$refBuild), "Human")) "Sarkar, S. et al. Organism-scale annotation with Pan-human Azimuth. bioRxiv (2026) [preprint, not peer-reviewed]. https://doi.org/10.64898/2026.07.16.738997",
          if (isTRUE(as.numeric(param$nReads) > 0)) "Li, H. seqtk: a fast and lightweight tool for processing FASTA or FASTQ sequences. https://github.com/lh3/seqtk",
          if (gex && isTRUE(as.logical(param$bamStats)) && (keep || isTRUE(crVersion < "8"))) "Morgan, M. & Pagès, H. Rsamtools: Binary alignment (BAM), FASTA, variant call (BCF), and tabix file import. R package. https://doi.org/10.18129/B9.bioc.Rsamtools",
          if (custom) "Pagès, H., Aboyoun, P., Gentleman, R. & DebRoy, S. Biostrings: Efficient manipulation of biological strings. R package. https://doi.org/10.18129/B9.bioc.Biostrings"
        )
      },
      initialize = function() {
        "Initializes the application using its specific defaults."
        runMethod <<- ezMethodCellRanger
        name <<- "EzAppCellRanger"
        appDefaults <<- rbind(
          TenXLibrary = ezFrame(
            Type = "charVector",
            DefaultValue = "GEX",
            Description = "Which 10X library? GEX or VDJ."
          ),
          chemistry = ezFrame(
            Type = "character",
            DefaultValue = "auto",
            Description = "Assay configuration."
          ),
          expectedCells = ezFrame(
            Type = "numeric",
            DefaultValue = 10000,
            Description = "Expected number of cells."
          ),
          includeIntrons = ezFrame(
            Type = "logical",
            DefaultValue = TRUE,
            Description = "Count reads on introns."
          ),
          controlSeqs = ezFrame(
            Type = "charVector",
            DefaultValue = "",
            Description = "control sequences to add"
          ),
          bamStats = ezFrame(
            Type = "logical",
            DefaultValue = TRUE,
            Description = "compute per cell alignment stats"
          ),
          runVeloCyto = ezFrame(
            Type = "logical",
            DefaultValue = FALSE,
            Description = "run velocyto and generate loom file"
          ),
          keepAlignment = ezFrame(
            Type = "logical",
            DefaultValue = TRUE,
            Description = "create and keep BAM/CRAM file (controls --create-bam for CellRanger 8+)"
          )
        )
      }
    )
  )
