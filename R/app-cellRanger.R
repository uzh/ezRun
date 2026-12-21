###################################################################
# Functional Genomics Center Zurich
# This code is distributed under the terms of the GNU General
# Public License Version 3, June 2007.
# The terms are available here: http://www.gnu.org/licenses/gpl.html
# www.fgcz.ch

ezMethodCellRanger <- function(input = NA, output = NA, param = NA) {
  sampleName <- input$getNames()

  # Check which input method to use
  ## the sample-name part of the FASTQ file names that Cell Ranger looks for
  fastqSampleName <- sampleName
  ## stops if subsampleReads or nReads does not fit the kind of input
  subsampleReads <- check_10x_subsampling(
    param,
    fastqInput = input$hasColumn("Read1")
  )
  if (input$hasColumn("Read1")) {
    #1. Link the fastq files to a temporary directory, or subsample them into it
    fileLevelDirs <- link10xFastqPaths(
      input,
      param,
      sampleName,
      subsampleReads = subsampleReads
    )
    fastqSampleName <- tenxFastqId(sampleName)
    if (subsampleReads > 1) {
      ezLogMethods(
        "Before Cell Ranger, each FASTQ file was randomly subsampled to 1/",
        subsampleReads, " of its read pairs with seqtk."
      )
    }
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
        paste0("--sample=", fastqSampleName),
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
        paste0("--sample=", fastqSampleName),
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
    cellRangerBuildRefCommand(param$CellRangerVersion, "gex"),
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
    cellRangerBuildRefCommand(param$CellRangerVersion, "vdj"),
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

## The sample-name part (fastq_id) of the file names under which
## link10xFastqPaths() provides the reads of a sample, or of one of its other
## libraries (modality, e.g. "VdjT"). Cell Ranger accepts only letters, digits,
## underscores and hyphens there.
tenxFastqId <- function(sampleName, modality = "") {
  fastqId <- sampleName
  if (nzchar(modality)) {
    fastqId <- paste(sampleName, modality, sep = "_")
  }
  gsub("[^A-Za-z0-9_-]", "_", fastqId)
}

## Names Cell Ranger accepts for the read pairs of one FASTQ folder:
## <fastqId>_S<n>_L<lane>_R1_<chunk>.fastq.gz and the R2 mate (bcl2fastq / BCL
## Convert naming). read1Files are the R1 files of the pairs. Their sample
## number, lane and chunk are kept if all of them are named that way and the
## names stay distinct; a run without lane splitting has no lane and gets L001.
## Otherwise the pairs are numbered as the lanes of S1.
tenxFastqNames <- function(read1Files, fastqId) {
  parts <- stringr::str_match(
    basename(read1Files),
    "_S(\\d+)(?:_L(\\d+))?_R1_(\\d+)\\.fastq(?:\\.gz)?$"
  )
  lane <- ifelse(is.na(parts[, 3]), "001", parts[, 3])
  read1 <- sprintf("%s_S%s_L%s_R1_%s", fastqId, parts[, 2], lane, parts[, 4])
  if (anyNA(parts[, 1]) || anyDuplicated(read1) > 0) {
    read1 <- sprintf("%s_S1_L%03d_R1_001", fastqId, seq_along(read1Files))
  }
  extension <- ifelse(grepl("\\.gz$", read1Files), ".fastq.gz", ".fastq")
  data.frame(
    Read1 = paste0(read1, extension),
    Read2 = paste0(sub("_R1_(\\d+)$", "_R2_\\1", read1), extension),
    stringsAsFactors = FALSE
  )
}

## The factor by which the reads are subsampled: 1 keeps all reads, 4 keeps a
## quarter of them. A subsampleReads that is not set counts as 1. Any other
## value below 1 is an error, since the reads would otherwise all be used
## without notice. subsampleReads is an integer parameter, so a share such as
## 0.5 arrives here as 0.
tenx_subsample_factor <- function(subsampleReads) {
  if (length(subsampleReads) == 0) {
    return(1)
  }
  subsampleFactor <- suppressWarnings(as.numeric(subsampleReads))
  if (
    length(subsampleFactor) != 1 ||
      is.na(subsampleFactor) ||
      subsampleFactor < 1
  ) {
    stop(
      "subsampleReads must be 1 (use all reads) or a larger whole number: ",
      "the reads are thinned to 1/subsampleReads, so 4 keeps a quarter. ",
      "A share such as 0.5 is not accepted. Got: ",
      paste(subsampleReads, collapse = ", ")
    )
  }
  subsampleFactor
}

## Checks the subsampling options of the Cell Ranger apps against the kind of
## input and returns the subsampling factor. FASTQ files in the Read1/Read2
## columns are subsampled by the factor subsampleReads, the tar archives of
## RawDataDir to nReads reads per file. The option that does not fit the input
## is an error, since it would otherwise be ignored without notice.
check_10x_subsampling <- function(param, fastqInput) {
  subsampleFactor <- tenx_subsample_factor(param$subsampleReads)
  if (fastqInput && isTRUE(as.numeric(param$nReads) > 0)) {
    stop(
      "nReads needs RawDataDir input; ",
      "use subsampleReads to subsample Read1/Read2 input."
    )
  }
  if (!fastqInput && subsampleFactor > 1) {
    stop(
      "subsampleReads needs Read1/Read2 input; ",
      "use nReads to subsample RawDataDir input."
    )
  }
  subsampleFactor
}

## Provides the FASTQ files of a sample for Cell Ranger / Space Ranger. Read1
## and Read2 (or "<modality> Read1" / "<modality> Read2") may each list several
## comma-separated files (lanes, runs). Every source folder gets one folder
## fastqs/run<i>/<fastqId>/, with fastqId = tenxFastqId(sampleName, modality),
## that holds its files under the names tenxFastqNames() gives them. The files
## are symlinks or, with subsampleReads > 1, copies that hold about
## 1/subsampleReads of the read pairs of each file; a pair left without reads
## is not kept. Returns the folders that hold files.
link10xFastqPaths <- function(
  input,
  param,
  sampleName,
  modality = "",
  subsampleReads = 1
) {
  subsampleReads <- tenx_subsample_factor(subsampleReads)

  # Modalities like VdjT, VdjB, etc. are in the columns "VdjT Read1",
  # "VdjT Read2", etc.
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

  # Handle comma-separated paths in Read1 and Read2
  read1Files <- strsplit(input$getColumn(r1ColumnName), ",")[[1]]
  read1Files <- file.path(param$dataRoot, read1Files)
  read2Files <- strsplit(input$getColumn(r2ColumnName), ",")[[1]]
  read2Files <- file.path(param$dataRoot, read2Files)
  stopifnot(
    "Unequal number of Read1 and Read2 files!" = length(read1Files) ==
      length(read2Files),
    "A Read1 or Read2 file is listed more than once!" = !anyDuplicated(c(
      read1Files,
      read2Files
    ))
  )

  # The i-th Read1 and Read2 file form a pair. Where the Read2 files carry the
  # Read1 names with R2 in place of R1, they are paired by name instead, so the
  # two lists do not have to be in the same order.
  read1Mates <- file.path(
    dirname(read1Files),
    sub("_R1(_\\d+\\.fastq(\\.gz)?)$", "_R2\\1", basename(read1Files))
  )
  if (setequal(read1Mates, read2Files)) {
    read2Files <- read1Mates
  }
  stopifnot(
    "Read1 and Read2 files from the same run must be in the same directories!" = all(
      dirname(read1Files) == dirname(read2Files)
    )
  )

  # One folder per source folder, the files named as Cell Ranger requires
  fastqId <- tenxFastqId(sampleName, modality)
  sourceDirs <- unique(sort(dirname(read1Files)))
  fastqDirs <- file.path(
    getwd(),
    "fastqs",
    paste0("run", seq_along(sourceDirs)),
    fastqId
  )
  pairs <- lapply(seq_along(sourceDirs), function(i) {
    inRun <- dirname(read1Files) == sourceDirs[i]
    linkNames <- tenxFastqNames(read1Files[inRun], fastqId)
    data.frame(
      Read1 = read1Files[inRun],
      Read2 = read2Files[inRun],
      Link1 = file.path(fastqDirs[i], linkNames$Read1),
      Link2 = file.path(fastqDirs[i], linkNames$Read2),
      stringsAsFactors = FALSE
    )
  })
  pairs <- do.call(rbind, pairs)
  for (fastqDir in fastqDirs) {
    dir.create(fastqDir, recursive = TRUE, showWarnings = FALSE)
  }

  # the files in the order R1, R2 of the first pair, R1, R2 of the second, ...
  sourceFiles <- c(rbind(pairs$Read1, pairs$Read2))
  targetFiles <- c(rbind(pairs$Link1, pairs$Link2))
  if (subsampleReads > 1) {
    # Every file is thinned with the same seed and fraction. seqtk then keeps
    # the same read pairs in the R1 and the R2 file of a pair, and each file
    # keeps its share of the reads of the sample without being counted first.
    # The files are separate jobs, so the two files of a pair run side by
    # side. A job decompresses, picks reads and compresses in a pipe of three
    # processes: half as many jobs as cores run at a time, and the cores a job
    # has beyond the first go to the compression.
    nCores <- max(1L, as.integer(param$cores), na.rm = TRUE)
    nJobs <- min(length(sourceFiles), max(1L, nCores %/% 2L))
    ezLog(
      "subsampling ", length(sourceFiles), " FASTQ files to 1/", subsampleReads,
      " of their reads, ", nJobs, " at a time"
    )
    ezMclapply(
      seq_along(sourceFiles),
      function(i, sourceFiles, targetFiles, fraction, threads) {
        subsampleFastqFile(
          sourceFiles[i],
          targetFiles[i],
          fraction = fraction,
          threads = threads
        )
      },
      sourceFiles = sourceFiles,
      targetFiles = targetFiles,
      fraction = 1 / subsampleReads,
      threads = max(1L, nCores %/% nJobs - 1L),
      mc.preschedule = FALSE,
      mc.cores = nJobs
    )
    # A file with only a few reads can be left without any. Cell Ranger gets
    # the pairs that still have reads and the folders that still hold files.
    isEmpty <- vapply(
      pairs$Link1,
      function(fastqFile) length(readLines(fastqFile, n = 1L)) == 0,
      logical(1)
    )
    if (all(isEmpty)) {
      stop(
        "No reads are left after subsampling the FASTQ files of ", fastqId,
        " by the factor ", subsampleReads, "; use a smaller subsampleReads."
      )
    }
    if (any(isEmpty)) {
      ezLog(
        "left without reads by the subsampling and not used: ",
        paste(pairs$Read1[isEmpty], collapse = ", ")
      )
      file.remove(c(pairs$Link1[isEmpty], pairs$Link2[isEmpty]))
      fastqDirs <- unique(dirname(pairs$Link1[!isEmpty]))
    }
  } else if (!all(file.symlink(sourceFiles, targetFiles))) {
    stop(
      "Could not link the FASTQ files of ", sampleName, " into ",
      paste(fastqDirs, collapse = ", ")
    )
  }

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
      ## nReads > 0 or subsampleReads > 1; Rsamtools (computeBamStatsSC) only for GEX + bamStats with a BAM (keepAlignment,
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
          if (isTRUE(as.numeric(param$nReads) > 0) || isTRUE(as.numeric(param$subsampleReads) > 1)) "Li, H. seqtk: a fast and lightweight tool for processing FASTA or FASTQ sequences. https://github.com/lh3/seqtk",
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
