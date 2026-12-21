###################################################################
# Functional Genomics Center Zurich
# This code is distributed under the terms of the GNU General
# Public License Version 3, June 2007.
# The terms are available here: http://www.gnu.org/licenses/gpl.html
# www.fgcz.ch

ezMethodCellRangerMulti <- function(input = NA, output = NA, param = NA) {
  sampleName <- input$getNames()

  dirList <- prepareFastqData(input, param)
  sampleDirs <- dirList$sampleDirs

  #3. Create the multi configuration file and command
  conf <- buildMultiConfigFile(input, param, dirList)
  configFileName <- conf$configFileName
  refDir <- conf$refDir

  cellRangerFolder <- str_sub(sampleName, 1, 45) %>% str_c("-cellRanger")
  #3. Build command
  # CellRanger 11 removed `cellranger multi` ("cellranger multi is obsolete.
  # Use: cellranger count"); `count --config <csv>` takes the same config CSV.
  cmd <- paste(
    cellRangerMultiSubcommand(param$CellRangerVersion),
    paste0("--id=", cellRangerFolder),
    paste0("--localmem=", param$ram),
    paste0("--localcores=", param$cores),
    paste0("--csv=", configFileName)
  )

  #4. Add additional cellranger options if specified
  if (ezIsSpecified(param$cmdOptions)) {
    cmd <- paste(cmd, param$cmdOptions)
  }

  #5. Execute the command
  ezSystem(cmd)

  #7. Delete temp files and rename the final cellranger output folder.
  # FASTQ input mode places its files under fastqs/run<N>/<fastq_id>/; tar
  # mode extracts directly into cwd, so cleanup paths differ.
  if (input$hasColumn("Read1")) {
    unlink(file.path(getwd(), "fastqs"), recursive = TRUE)
  } else {
    unlink(basename(sampleDirs), recursive = TRUE)
  }
  if (exists("featureDirs")) {
    unlink(basename(featureDirs))
  }
  file.rename(file.path(cellRangerFolder, "outs"), sampleName)
  unlink(cellRangerFolder, recursive = TRUE)
  if (ezIsSpecified(param$controlSeqs) || ezIsSpecified(param$secondRef)) {
    futile.logger::flog.info(sprintf("Removing %s", refDir))
    unlink(refDir, recursive = TRUE)
  }

  #8. Optional removal of the bam files
  if (!param$keepBam) {
    futile.logger::flog.info(ezSystem(
      'find . -name "*_alignments.bam*" -type f'
    ))
    ezSystem('find . -name "*_alignments.bam*" -type f -delete')
  } else if (ezIsSpecified(param$secondRef) && param$secondRef != '') {
    bamFiles <- ezSystem(
      'find . -name "*_alignments.bam" -type f',
      intern = TRUE
    )
    refDir <- param$ezRef["refFastaFile"]
    for (bamFile in bamFiles) {
      out <- tryCatch(
        ezSystem(paste(
          'samtools view',
          '-T',
          refDir,
          '-@',
          param$cores,
          '-o',
          sub('.bam$', '.cram', bamFile),
          '-C',
          bamFile
        )),
        error = function(e) NULL
      )
      ezSystem(paste('rm', bamFile))
    }
  }

  #9. Generate expanded dataset.tsv:
  libraryTypes <- as.vector(str_split(param$TenXLibrary, ",", simplify = TRUE))
  ds <- output$meta
  samplePath <- file.path(sampleName, 'per_sample_outs')
  subSampleDirs <- list.dirs(samplePath, recursive = FALSE)
  subSamples <- basename(subSampleDirs)

  # Detect CellRanger version from param$CellRangerVersion
  # Format: "Aligner/CellRanger/X.Y.Z" - extract major version
  # v10+ changed output structure: removed count/ subdirectory and multi/count/ path
  crVersion <- as.numeric(
    str_extract(param$CellRangerVersion, "(?<=/)[0-9]+(?=\\.)")
  )
  isV9OrBelow <- crVersion <= 9

  expandedDS <- data.frame(
    Name = subSamples,
    Species = ds$Species,
    refBuild = ds$refBuild,
    refFeatureFile = ds$refFeatureFile,
    featureLevel = ds$featureLevel,
    transcriptTypes = ds$transcriptTypes,
    SCDataOrigin = '10X'
  )
  expandedDS[['ResultDir [File]']] <- file.path(
    param[['resultDir']],
    samplePath,
    subSamples
  )
  expandedDS[['Report [Link]']] <- file.path(
    expandedDS[['ResultDir [File]']],
    'web_summary.html'
  )
  if (isV9OrBelow) {
    # v9 and below: count/ subdirectory exists
    expandedDS[['CountMatrix [Link]']] <- file.path(
      expandedDS[['ResultDir [File]']],
      'count',
      'sample_filtered_feature_bc_matrix'
    )
  } else {
    # v10+: matrices directly in sample dir
    expandedDS[['CountMatrix [Link]']] <- file.path(
      expandedDS[['ResultDir [File]']],
      'sample_filtered_feature_bc_matrix'
    )
  }
  if ("Multiplexing" %in% libraryTypes) {
    if (isV9OrBelow) {
      # v9 and below
      expandedDS[['UnfilteredCountMatrix [Link]']] <- file.path(
        expandedDS[['ResultDir [File]']],
        'count',
        'sample_raw_feature_bc_matrix'
      )
    } else {
      # v10+
      expandedDS[['UnfilteredCountMatrix [Link]']] <- file.path(
        expandedDS[['ResultDir [File]']],
        'sample_raw_feature_bc_matrix'
      )
    }
  } else {
    if (isV9OrBelow) {
      # v9 and below: multi/count/ exists
      expandedDS[['UnfilteredCountMatrix [Link]']] <- file.path(
        param[['resultDir']],
        sampleName,
        'multi/count',
        'raw_feature_bc_matrix'
      )
    } else {
      # v10+: aggregated at top level
      expandedDS[['UnfilteredCountMatrix [Link]']] <- file.path(
        param[['resultDir']],
        sampleName,
        'raw_feature_bc_matrix'
      )
    }
  }
  expandedDS[['Condition [Factor]']] = c('')
  expandedDS[['Order Id [B-Fabric]']] = ds[['Order Id [B-Fabric]']]
  commonPath <- file.path(
    '/srv/GT/analysis/CM_datasets',
    basename(param[['resultDir']])
  )
  if (!dir.exists(commonPath)) {
    success <- dir.create(commonPath, recursive = TRUE)
    if (!success) {
      stop(paste("Failed to create directory:", commonPath))
    }
  }
  dsPath <- file.path(commonPath, 'expanded_dataset.tsv')
  if (!file.exists(dsPath)) {
    ezWrite.table(expandedDS, dsPath, row.names = FALSE)
  } else {
    ezWrite.table(
      expandedDS,
      dsPath,
      row.names = FALSE,
      append = TRUE,
      col.names = FALSE
    )
  }
  ezSystem(paste(
    '/usr/local/ngseq/bin/g-req copynow -f',
    dsPath,
    file.path(param$dataRoot, param[['resultDir']])
  ))
  return("Success")
}

prepareFastqData <- function(input, param) {
  sampleName <- input$getNames()
  ## stops if subsampleReads or nReads does not fit the kind of input
  subsampleReads <- check_10x_subsampling(
    param,
    fastqInput = input$hasColumn("Read1")
  )

  #1. Prepare GEX data — input may be either Read1/Read2 (fastq) or RawDataDir (tar).
  if (input$hasColumn("Read1")) {
    # FASTQ input: link10xFastqPaths links (or, with subsampleReads > 1,
    # subsamples) the files of each unique parent dir into
    # fastqs/run<N>/<fastq_id>/ under the fastq_id tenxFastqId(sampleName).
    # cellranger multi matches by filename prefix. The other libraries get
    # the same treatment in getCellRangerMultiData().
    sampleDirs <- link10xFastqPaths(
      input,
      param,
      sampleName,
      subsampleReads = subsampleReads
    )
    sampleDirs <- normalizePath(sampleDirs)
    dirList <- list(sampleName = tenxFastqId(sampleName), sampleDirs = sampleDirs)
    if (subsampleReads > 1) {
      ezLogMethods(
        "Before Cell Ranger, each FASTQ file of every library was randomly subsampled to 1/",
        subsampleReads, " of its read pairs with seqtk."
      )
    }
  } else if (input$hasColumn("RawDataDir")) {
    rawSampleDirs <- getFastqDirs(input, "RawDataDir", sampleName)

    # Detect multi-pool case: RawDataDir contains comma-separated paths (multiple pools
    # from one chip sequenced in separate lanes/pools, to be combined in one CellRanger run)
    isMultiPool <- length(rawSampleDirs) > 1L
    poolNames <- NULL

    #1.1. decompress tar files if they are in tar format
    if (all(grepl("\\.tar$", rawSampleDirs))) {
      # Capture pool names from tarball basenames before extraction (e.g. "409691_1-A")
      if (isMultiPool) {
        poolNames <- gsub("\\.tar$", "", basename(rawSampleDirs))
      }
      sampleDirs <- tarExtract(rawSampleDirs)
    } else {
      sampleDirs <- rawSampleDirs
      if (isMultiPool && is.null(poolNames)) {
        poolNames <- basename(rawSampleDirs)
      }
    }

    #1.2. Subsample if chosen
    if (ezIsSpecified(param$nReads) && param$nReads > 0) {
      sampleDirs <- sapply(sampleDirs, subsample, param)
      ezLogMethods(
        "Before Cell Ranger, each Gene Expression FASTQ file was randomly subsampled to ",
        param$nReads, " reads with seqtk."
      )
    }

    sampleDirs <- normalizePath(sampleDirs)

    if (!isMultiPool) {
      #1.3. Fix FileNames if sampleName in dataset was changed (single-pool only)
      fileLevelDirs <- list.files(sampleDirs)
      if (length(fileLevelDirs) == 1L) {
        if (fileLevelDirs != sampleName) {
          setwd(sampleDirs)
          ezSystem(paste('mv', fileLevelDirs, sampleName))
          cmd <- paste(
            'rename',
            paste0('s/', fileLevelDirs, '/', sampleName, '/'),
            paste0(sampleName, '/*.gz')
          )
          ezSystem(cmd)
          setwd('..')
        }
      } else if (length(fileLevelDirs) > 1L) {
        if (all(fileLevelDirs %in% sampleName)) {
          #...
        } else {
          stop('multiple runs and renaming samples is an unsupported case')
        }
      }
      dirList <- list(sampleName = sampleName, sampleDirs = sampleDirs)
    } else {
      # Multi-pool: all tarballs share the same parent dir (tarExtract returns identical paths).
      # Use per-pool names as fastq_id in the [libraries] section so CellRanger can match
      # each pool's FASTQ files by their filename prefix.
      message(sprintf(
        "Multi-pool mode: combining %d pools into one CellRanger run (%s)",
        length(poolNames),
        paste(poolNames, collapse = ", ")
      ))
      ezLogMethods(
        "The Gene Expression reads of ", length(poolNames),
        " sequencing pools of this sample were analysed together in one Cell Ranger multi run."
      )
      dirList <- list(sampleName = poolNames, sampleDirs = sampleDirs)
    }
  } else {
    stop("Neither Read1 nor RawDataDir is specified in the input!")
  }

  #2. Check the dataset for the other modalities and get the fastq files
  libraryTypes <- as.vector(str_split(param$TenXLibrary, ",", simplify = TRUE))
  otherModColNames <- c(
    "MultiDataDir",
    "FeatureDataDir",
    "VdjTDataDir",
    "VdjBDataDir"
  )
  #2.1 VDJ-T
  if ("VDJ-T" %in% libraryTypes) {
    dataInfo <- getCellRangerMultiData(input, "VdjTDataDir", sampleName, param)
    dirList <- c(
      dirList,
      list(
        vdjtName = dataInfo[["multiName"]],
        vdjtDirs = dataInfo[["multiDirs"]]
      )
    )
  }
  #2.2 VDJ-B
  if ("VDJ-B" %in% libraryTypes) {
    dataInfo <- getCellRangerMultiData(input, "VdjBDataDir", sampleName, param)
    dirList <- c(
      dirList,
      list(
        vdjbName = dataInfo[["multiName"]],
        vdjbDirs = dataInfo[["multiDirs"]]
      )
    )
  }
  #2.3 Feature Barcoding
  if (
    "FeatureBarcoding" %in%
      libraryTypes ||
      (param$MultiplexingType == "antibody")
  ) {
    dataInfo <- getCellRangerMultiData(input, "FeatureDataDir", sampleName, param)
    dirList <- c(
      dirList,
      list(
        featureName = dataInfo[["multiName"]],
        featureDirs = dataInfo[["multiDirs"]]
      )
    )
  }
  #2.4 Multiplexing (CMO only - OCM multiplexing info is embedded in GEX reads)
  if (
    "Multiplexing" %in%
      libraryTypes &&
      !("fixedRNA" %in% libraryTypes) &&
      param$MultiplexingType != "antibody" &&
      param$MultiplexingType != "ocm"
  ) {
    dataInfo <- getCellRangerMultiData(input, "MultiDataDir", sampleName, param)
    dirList <- c(
      dirList,
      list(
        multiplexName = dataInfo[["multiName"]],
        multiplexDirs = dataInfo[["multiDirs"]]
      )
    )
  }

  return(dirList)
}

getSampleMultiplexFiles <- function(input) {
  sampleName <- rownames(input$meta)
  # projectId is the leading path segment of either RawDataDir (legacy tar
  # input) or Read1 (FASTQ input); both live under pXXXXX/. getColumn() strips
  # the [File]/[B-Fabric]/etc. column-name tags that meta[[...]] preserves.
  if (input$hasColumn("RawDataDir")) {
    inputPath <- as.character(input$getColumn("RawDataDir"))[1]
  } else if (input$hasColumn("Read1")) {
    inputPath <- strsplit(as.character(input$getColumn("Read1"))[1], ",")[[1]][1]
  } else {
    stop("Cannot locate Sample2Barcode metadata: neither RawDataDir nor Read1 is present in the dataset.")
  }
  projectId <- strsplit(dirname(inputPath), '/')[[1]][1]
  orderId <- as.character(input$getColumn("Order Id"))[1]
  sampleMultiplexFolder <- file.path(
    input$dataRoot,
    projectId,
    paste0('o', orderId, '_metaData')
  )
  sampleMultiplexFiles <- list.files(sampleMultiplexFolder, full.names = TRUE)
  if (length(sampleMultiplexFiles) == 0) {
    stop(paste0(
      'No multiplexing files found in ',
      sampleMultiplexFolder,
      '. Please add this information to gstore!'
    ))
  }
  return(sampleMultiplexFiles)
}

getCellRangerMultiData <- function(input, multiColName, sampleName, param) {
  # multiColName is the legacy tar column (e.g. "VdjTDataDir"). The corresponding
  # FASTQ-mode columns are "<modality> Read1" / "<modality> Read2", where
  # modality = sub("DataDir$", "", multiColName) (e.g. "VdjT").
  modality <- sub("DataDir$", "", multiColName)
  read1ColName <- paste0(modality, " Read1")

  if (input$hasColumn(read1ColName)) {
    # FASTQ input: link10xFastqPaths provides the files under the fastq_id
    # tenxFastqId(sampleName, modality), in folders of their own, whatever
    # prefixes the source files have.
    multiName <- tenxFastqId(sampleName, modality)
    multiDirs <- link10xFastqPaths(
      input,
      param,
      sampleName,
      modality = modality,
      subsampleReads = param$subsampleReads
    )
    multiDirs <- normalizePath(multiDirs)
  } else {
    #2.1. Legacy tar input: locate the multiplex sample
    if (isTRUE(as.numeric(param$subsampleReads) > 1)) {
      stop("subsampleReads needs Read1/Read2 input for every library; ", multiColName, " is a tar archive.")
    }
    multiDirs <- getFastqDirs(input, multiColName, sampleName)
    multiName <- gsub(".tar", "", basename(multiDirs))

    #2.2. Decompress if in tar format
    if (all(grepl("\\.tar$", multiDirs))) {
      multiDirs <- tarExtract(multiDirs)
    }

    multiDirs <- normalizePath(multiDirs)
  }
  return(list(multiName = multiName, multiDirs = multiDirs))
}

buildMultiConfigFile <- function(input, param, dirList) {
  configFileName <- tempfile(
    pattern = "multi_config",
    tmpdir = ".",
    fileext = ".csv"
  )
  fileConn <- file(configFileName)
  fileContents <- c()
  refDir <- NULL

  libraryTypes <- as.vector(str_split(param$TenXLibrary, ",", simplify = TRUE))

  # Add 'GEX' to libraryTypes if 'fixedRNA' is in libraryTypes and 'GEX' is not
  libraryTypes <- if (
    "fixedRNA" %in% libraryTypes && !"GEX" %in% libraryTypes
  ) {
    union(libraryTypes, "GEX")
  } else {
    libraryTypes
  }

  hasFb <- "FeatureBarcoding" %in% libraryTypes
  hasMult <- "Multiplexing" %in% libraryTypes
  isFixed <- "fixedRNA" %in% libraryTypes

  # Write [Gene Expression] section
  if ("GEX" %in% libraryTypes) {
    refDir <- getCellRangerGEXReference(param)
    fileContents <- append(fileContents, "[gene-expression]")
    fileContents <- append(fileContents, sprintf("reference,%s", refDir))
    if (ezIsSpecified(param$chemistry) && !(param$chemistry %in% c("auto", ""))) {
      # 10x's chemistry auto-detector can misidentify a plain GEX library (e.g.
      # as ARC-v1) when there is no paired VDJ/Feature library to disambiguate;
      # let the caller pin the known chemistry instead.
      fileContents <- append(fileContents, sprintf("chemistry,%s", param$chemistry))
    }
    fileContents <- append(fileContents, paste("create-bam,true"))
    if (ezIsSpecified(param$expectedCells)) {
      fileContents <- append(
        fileContents,
        sprintf("expect-cells,%s", param$expectedCells)
      )
    }
    if (!(isFixed)) {
      # include introns option only available with plain GEX, not fixedRNA
      includeIntronsLine <-
        ifelse(
          ezIsSpecified(param$includeIntrons) && param$includeIntrons,
          "include-introns,true",
          "include-introns,false"
        )
      fileContents <- append(fileContents, includeIntronsLine)
      if (includeIntronsLine == "include-introns,true") {
        ezLogMethods(
          "Cell Ranger multi included intronic reads in the gene counts."
        )
      } else {
        ezLogMethods(
          "Cell Ranger multi excluded intronic reads from the gene counts."
        )
      }
    }
    fileContents <- append(fileContents, c(""))
  }
  if (isFixed) {
    refDir <- getCellRangerGEXReference(param)
    myProbesetFile <- file.path(
      '/srv/GT/databases/10x_Probesets/Chromium',
      param$probesetFile
    )
    outputFile <- sub('.csv', '_filtered.csv', basename(myProbesetFile))
    maxHeaderLine <- max(grep('#', readLines(myProbesetFile)))
    headerSection <- readLines(myProbesetFile, n = maxHeaderLine)
    headerSection[grep('reference_genome', headerSection)] = paste0(
      '#reference_genome=',
      basename(refDir)
    )
    probeInfo <- ezRead.table(
      myProbesetFile,
      sep = ',',
      row.names = NULL,
      skip = maxHeaderLine
    )
    if (ezIsSpecified(param$customProbesFile) && param$customProbesFile != '') {
      customProbes <- ezRead.table(
        file.path(param$dataRoot, param$customProbesFile),
        sep = ',',
        row.names = NULL
      ) %>%
        mutate(
          gene_id = ifelse(
            startsWith(gene_id, "Gene_"),
            gene_id,
            paste0("Gene_", gene_id)
          ),
          probe_id = ifelse(
            startsWith(probe_id, "Gene_"),
            probe_id,
            paste0("Gene_", probe_id)
          )
        )
      probeInfo <- bind_rows(list(probeInfo, customProbes))
      ezLogMethods(
        "Custom probes were added to the Flex probe set."
      )
    }
    annotation <- ezRead.table(
      file.path(refDir, 'star', 'geneInfo.tab'),
      row.names = NULL,
      skip = 1,
      header = FALSE
    )
    intersectionGeneIDs <- intersect(annotation$V1, probeInfo$gene_id)
    probeInfo <- probeInfo[probeInfo$gene_id %in% intersectionGeneIDs, ]
    if (length(probeInfo$gene_name) == 0) {
      probeInfo_gene_name <- limma::strsplit2(probeInfo$probe_id, '\\|')[, 2]
    } else {
      probeInfo_gene_name <- probeInfo$gene_name
    }
    intersectionGeneNames <- intersect(annotation$V2, probeInfo_gene_name)
    probeInfo <- probeInfo[probeInfo_gene_name %in% intersectionGeneNames, ]
    probeInfo_gene_name <- probeInfo_gene_name[
      probeInfo_gene_name %in% intersectionGeneNames
    ]
    myID_probes <- paste0(probeInfo_gene_name, '--', probeInfo$gene_id)
    annotationIDs <- paste0(annotation$V2, '--', annotation$V1)

    probeInfo <- probeInfo[which(myID_probes %in% annotationIDs), ]

    writeLines(headerSection, outputFile)
    ezWrite.table(
      probeInfo,
      outputFile,
      sep = ',',
      row.names = FALSE,
      append = TRUE
    )
    fileContents <- append(
      fileContents,
      sprintf("probe-set,%s", file.path(getwd(), outputFile))
    )
    ezLogMethods(
      "The Flex probe set was restricted to the probes of genes in the reference."
    )

    # Determine Chemistry for Flex v1/v2
    # Priority 1: User specified chemistry - already written by the
    #   [gene-expression] block above; a second chemistry line would duplicate it.
    # Priority 2: Flex v2 multiplex - from the measured R1/R2 read lengths
    #   (flexV2Chemistry); NA = leave it to CellRanger's auto-detection.
    # Priority 3: Flex v2 singleplex / Flex v1 MFRP-SFRP defaults.
    if (ezIsSpecified(param$chemistry) && !(param$chemistry %in% c("auto", ""))) {
      chemistry <- NA
    } else if (grepl("v2\\.", param$probesetFile)) {
      # Flex v2: Matches v2.0.0, v2.1.0, etc.
      if (hasMult) {
        r1Files <- list.files(
          dirList$sampleDirs,
          pattern = "_R1_.*\\.fastq\\.gz$",
          recursive = TRUE,
          full.names = TRUE
        )
        if (length(r1Files) == 0) {
          chemistry <- NA
          warning("Flex v2: no R1 FASTQ found to measure read lengths; leaving the chemistry to CellRanger auto-detection")
        } else {
          r1Length <- maxFastqReadLength(r1Files[1])
          r2Length <- maxFastqReadLength(sub("_R1_", "_R2_", r1Files[1]))
          chemistry <- flexV2Chemistry(r1Length, r2Length, hasAntibody = hasFb)
          message(sprintf(
            "Flex v2 chemistry: R1 = %d nt, R2 = %d nt -> %s",
            r1Length,
            r2Length,
            ifelse(is.na(chemistry), "auto (CellRanger detects per library)", chemistry)
          ))
          if (!is.na(chemistry)) {
            ezLogMethods(
              "The Flex chemistry was set to ", chemistry,
              ", from the version 2 probe set, the multiplexed design and the read lengths."
            )
          }
        }
      } else {
        chemistry <- "Flex-v2-singleplex"
        ezLogMethods(
          "The Flex chemistry was set to Flex-v2-singleplex (singleplex design, version 2 probe set)."
        )
      }
    } else {
      # Flex v1: Default legacy behavior (MFRP/SFRP)
      chemistry <- ifelse(hasMult, "MFRP", "SFRP")
      ezLogMethods(
        "The Flex chemistry was set to ",
        chemistry,
        if (hasMult) " (multiplexed Flex v1)." else " (singleplex Flex v1)."
      )
    }
    if (!is.na(chemistry)) {
      fileContents <- append(fileContents, sprintf("chemistry,%s", chemistry))
    }
    fileContents <- append(fileContents, c(""))
  }
  if (any(c("VDJ-T", "VDJ-B") %in% libraryTypes)) {
    vdjRefDir <- getCellRangerVDJReference(param)
    fileContents <- append(fileContents, "[vdj]")
    fileContents <- append(fileContents, sprintf("reference,%s", vdjRefDir))
    fileContents <- append(fileContents, c(""))
  }
  combinedFeatureFile <- NULL
  if (hasFb && hasMult && param$MultiplexingType == "antibody") {
    # Both CITE-seq ADT and HTO antibody multiplexing: use a single combined
    # feature reference file (CellRanger only allows one reference per [feature])
    combinedFeatureFile <- tempfile(
      pattern = "combined_feature_ref",
      tmpdir = ".",
      fileext = ".csv"
    )
    combinedFeatureFile <- file.path(getwd(), combinedFeatureFile)
    fileContents <- append(fileContents, "[feature]")
    fileContents <- append(
      fileContents,
      sprintf("reference,%s", combinedFeatureFile)
    )
    fileContents <- append(fileContents, c(""))
  } else if (hasFb) {
    featureRefFile <- file.path(param$dataRoot, param$FeatureBarcodeFile)
    fileContents <- append(fileContents, "[feature]")
    fileContents <- append(
      fileContents,
      sprintf("reference,%s", featureRefFile)
    )
    fileContents <- append(fileContents, c(""))
  }
  if (hasMult) {
    multiplexBarcodeFile <- NULL # Initialize as NULL; only created for CMO/HTO
    if (param$MultiplexingType == "antibody") {
      # HTO/Hashtag multiplexing - needs [feature] section
      if (!is.null(combinedFeatureFile)) {
        # Combined mode: HTO barcodes will be merged with ADT into combinedFeatureFile
        multiplexBarcodeFile <- combinedFeatureFile
      } else {
        # HTO only (no CITE-seq ADT panel)
        multiplexBarcodeFile <- tempfile(
          pattern = "multi_barcode_set",
          tmpdir = ".",
          fileext = ".csv"
        )
        multiplexBarcodeFile <- file.path(getwd(), multiplexBarcodeFile)
        fileContents <- append(fileContents, "[feature]")
        fileContents <- append(
          fileContents,
          sprintf("reference,%s", multiplexBarcodeFile)
        )
        fileContents <- append(fileContents, c(""))
      }
    } else if (!isFixed && param$MultiplexingType != "ocm") {
      # CMO/CellPlex multiplexing - needs cmo-set reference
      multiplexBarcodeFile <- tempfile(
        pattern = "multi_barcode_set",
        tmpdir = ".",
        fileext = ".csv"
      )
      multiplexBarcodeFile <- file.path(getwd(), multiplexBarcodeFile)
      fileContents <- append(
        fileContents,
        sprintf("cmo-set,%s", multiplexBarcodeFile)
      )
      fileContents <- append(fileContents, c(""))
    }
    # OCM: No barcode reference file needed - chemistry handles it internally
  }

  # Fastq Files
  fileContents <- append(
    fileContents,
    c("[libraries]", "fastq_id,fastqs,feature_types")
  )
  if (any(c("GEX", "fixedRNA") %in% libraryTypes)) {
    fileContents <- append(
      fileContents,
      sprintf(
        "%s,%s,%s",
        dirList$sampleName,
        dirList$sampleDirs,
        "Gene Expression"
      )
    )
  }
  if ("VDJ-T" %in% libraryTypes) {
    fileContents <- append(
      fileContents,
      sprintf("%s,%s,%s", dirList$vdjtName, dirList$vdjtDirs, "VDJ-T")
    )
  }
  if ("VDJ-B" %in% libraryTypes) {
    fileContents <- append(
      fileContents,
      sprintf("%s,%s,%s", dirList$vdjbName, dirList$vdjbDirs, "VDJ-B")
    )
  }
  if (hasFb) {
    fileContents <- append(
      fileContents,
      sprintf(
        "%s,%s,%s",
        dirList$featureName,
        dirList$featureDirs,
        "Antibody Capture"
      )
    )
  }
  # Multiplexing library entry - skip for OCM (multiplexing info embedded in GEX reads)
  if (hasMult && !isFixed && param$MultiplexingType != "ocm") {
    if (param$MultiplexingType == "antibody") {
      # Skip if FeatureBarcoding already added the same Antibody Capture library
      if (!hasFb) {
        fileContents <- append(
          fileContents,
          sprintf(
            "%s,%s,%s",
            dirList$featureName,
            dirList$featureDirs,
            "Antibody Capture"
          )
        )
      }
    } else {
      fileContents <- append(
        fileContents,
        sprintf(
          "%s,%s,%s",
          dirList$multiplexName,
          dirList$multiplexDirs,
          "Multiplexing Capture"
        )
      )
    }
  }
  fileContents <- append(fileContents, "")

  # sample mapping
  if (hasMult) {
    sampleName <- rownames(input$meta)
    sampleMultiplexFiles <- getSampleMultiplexFiles(input)
    # we match according to just the beginning ^ and the sample names as a
    # prefix, since sometimes parts of the library information are
    # as postfixes. Use word-boundary anchor (_|$) to avoid ^1 matching "13".
    names(sampleMultiplexFiles) <- paste0(
      '^',
      sub('_Sample2Barcode.csv', '', basename(sampleMultiplexFiles)),
      '(_|$)'
    )
    sampleMultiplexFile <- sampleMultiplexFiles[sapply(
      names(sampleMultiplexFiles),
      \(pat) grepl(pattern = pat, x = sampleName, ignore.case = TRUE)
    )]
    sampleMultiplexMapping <- read_csv(
      sampleMultiplexFile,
      show_col_types = FALSE
    )
    concatCols <- function(y) {
      return(paste(as.character(y), collapse = ","))
    }
    if (!("fixedRNA" %in% libraryTypes)) {
      if (param$MultiplexingType == "ocm") {
        # OCM: No barcode reference file needed - use ocm_barcode_ids column directly
        fileContents <- append(
          fileContents,
          c("[samples]", "sample_id,ocm_barcode_ids")
        )
        ezLogMethods(
          "For On-Chip Multiplexing, Cell Ranger multi assigned cells to samples by their OCM barcodes."
        )
        fileContents <- append(
          fileContents,
          apply(sampleMultiplexMapping, 1, concatCols)
        )
      } else {
        # CMO or HTO: Load and filter barcode reference file
        multiplexBarcodeSet <- read_csv(
          file.path(
            "/srv/GT/databases/10x/CMO_files",
            param$MultiplexBarcodeSet
          ),
          show_col_types = FALSE
        )
        # Handle pipe-separated IDs for double-hashing (e.g., "B0301|B0304")
        all_barcode_ids <- unique(unlist(strsplit(
          sampleMultiplexMapping$cmo_ids,
          "\\|"
        )))
        multiplexBarcodeSet <- multiplexBarcodeSet %>%
          filter(id %in% all_barcode_ids)
        if (!is.null(combinedFeatureFile)) {
          # Merge ADT cocktail reference with filtered HTO barcodes into one file
          adtRef <- read_csv(
            file.path(param$dataRoot, param$FeatureBarcodeFile),
            show_col_types = FALSE
          )
          combined <- bind_rows(adtRef, multiplexBarcodeSet)
          data.table::fwrite(combined, file = multiplexBarcodeFile, sep = ",")
        } else {
          data.table::fwrite(
            multiplexBarcodeSet,
            file = multiplexBarcodeFile,
            sep = ","
          )
        }

        if (param$MultiplexingType == "antibody") {
          fileContents <- append(
            fileContents,
            c("[samples]", "sample_id,hashtag_ids")
          )
          ezLogMethods(
            "Cell Ranger multi assigned cells to samples by their hashtags (HTO)",
            if (!is.null(combinedFeatureFile)) {
              ", with hashtags and antibodies (ADT) in one Antibody Capture library"
            },
            "."
          )
        } else {
          fileContents <- append(
            fileContents,
            c("[samples]", "sample_id,cmo_ids")
          )
          ezLogMethods(
            "Cell Ranger multi assigned cells to samples by their CellPlex (CMO) barcodes."
          )
        }
        fileContents <- append(
          fileContents,
          apply(sampleMultiplexMapping, 1, concatCols)
        )
      }
    } else if ("fixedRNA" %in% libraryTypes) {
      sampleMultiplexMapping$description = sampleMultiplexMapping$sample_id
      fileContents <- append(
        fileContents,
        c("[samples]", "sample_id,probe_barcode_ids,description")
      )
      ezLogMethods(
        "For multiplexed Flex, Cell Ranger multi assigned cells to samples by their probe barcodes."
      )
      fileContents <- append(
        fileContents,
        apply(sampleMultiplexMapping, 1, concatCols)
      )
    }
  }

  # write outputs
  writeLines(fileContents, fileConn)
  close(fileConn)

  return(list(configFileName = configFileName, refDir = refDir))
}

##' @author Noé, Falko
##' @template app-template
##' @templateVar method ezMethodCellRanger(input=NA, output=NA, param=NA)
##' @description Use this reference class to run
EzAppCellRangerMulti <-
  setRefClass(
    "EzAppCellRangerMulti",
    contains = "EzApp",
    methods = list(
      ## cellranger multi unconditional; samtools (CRAM) only for keepBam + secondRef; seqtk only when
      ## nReads > 0 or subsampleReads > 1; Biostrings only with a customised reference (controlSeqs, secondRef or extendThreePrime). No Rsamtools::scanBam/bamStats here, unlike CellRangerApp.
      citation = function(param = list()) {
        libs <- trimws(unlist(strsplit(paste(param$TenXLibrary, collapse = ","), ",")))
        gexRef <- any(c("GEX", "fixedRNA") %in% libs)
        custom <- gexRef && (ezIsSpecified(param$controlSeqs) || ezIsSpecified(param$secondRef) || ezIsSpecified(param$extendThreePrime))
        c(
          "10x Genomics. Cell Ranger. https://www.10xgenomics.com/support/software/cell-ranger",
          "Zheng, G.X.Y. et al. Massively parallel digital transcriptional profiling of single cells. Nature Communications 8, 14049 (2017). https://doi.org/10.1038/ncomms14049",
          if (isTRUE(as.logical(param$keepBam)) && ezIsSpecified(param$secondRef)) "Li, H. et al. The Sequence Alignment/Map format and SAMtools. Bioinformatics 25(16), 2078-2079 (2009). https://doi.org/10.1093/bioinformatics/btp352",
          if (isTRUE(as.numeric(param$nReads) > 0) || isTRUE(as.numeric(param$subsampleReads) > 1)) "Li, H. seqtk: a fast and lightweight tool for processing FASTA or FASTQ sequences. https://github.com/lh3/seqtk",
          if (custom) "Pagès, H., Aboyoun, P., Gentleman, R. & DebRoy, S. Biostrings: Efficient manipulation of biological strings. R package. https://doi.org/10.18129/B9.bioc.Biostrings"
        )
      },
      initialize = function() {
        "Initializes the application using its specific defaults."
        runMethod <<- ezMethodCellRangerMulti
        name <<- "EzAppCellRangerMulti"
        appDefaults <<- rbind(
          TenXLibrary = ezFrame(
            Type = "charVector",
            DefaultValue = "GEX",
            Description = "Which 10X library?"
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
          keepBam = ezFrame(
            Type = "logical",
            DefaultValue = FALSE,
            Description = "keep bam file produced by CellRanger"
          )
        )
      }
    )
  )

## Flex v2 multiplex chemistry from the read lengths (CellRanger 10.1
## chemistry_defs.json): Flex-v2-R1 reads the probe barcode at R1[40:50],
## Flex-v2-RNA-R2 at R2[79:89]; both quantify RNA from R2[0:50].
## - R1 >= 50 -> Flex-v2-R1, even when R2 is long too: it also covers protein
##   libraries, and 10x allows only the Read 1 config for PTG+BioLegend antibody
##   mixes and v1 custom probes without Constant Sequence-NN.
## - else R2 >= 89 -> Flex-v2-RNA-R2, but NA (no chemistry line, CellRanger
##   auto-detects per library) when an Antibody Capture library is present:
##   [gene-expression] chemistry applies to every library, so Flex-v2-RNA-R2
##   would be forced onto the protein library, whose barcode sits at R2:45 or
##   R2:64 (measured with CellRanger 10.1 on synthetic reads, 2026-10-14).
flexV2Chemistry <- function(r1Length, r2Length, hasAntibody = FALSE) {
  if (r1Length >= 50) {
    return("Flex-v2-R1")
  }
  if (r2Length >= 89) {
    return(if (hasAntibody) NA_character_ else "Flex-v2-RNA-R2")
  }
  stop(sprintf(
    paste(
      "Flex v2: R1 = %d nt and R2 = %d nt are too short for the probe barcode.",
      "Read 1 config needs R1 >= 50 (sequenced 54/50); Read 2 config needs R2 >= 89 (sequenced 28/90).",
      "Check the demultiplexing read lengths."
    ),
    r1Length,
    r2Length
  ))
}

## Longest read among the first n reads of a (gzipped) FASTQ.
maxFastqReadLength <- function(fastqFile, n = 1000) {
  con <- gzfile(fastqFile, "r")
  on.exit(close(con))
  lines <- readLines(con, n = 4 * n)
  max(nchar(lines[seq(2, length(lines), by = 4)]))
}

##' @title Major version of a Cell Ranger module string
##' @param crVersion the module string, e.g. "Aligner/CellRanger/11.0.0".
##' @return the major version as a number, NA when it cannot be parsed
##'   (NULL, empty, or an app that does not set CellRangerVersion).
cellRangerMajorVersion <- function(crVersion) {
  if (length(crVersion) != 1 || is.na(crVersion)) {
    return(NA_real_)
  }
  suppressWarnings(as.numeric(
    str_extract(as.character(crVersion), "(?<=/)[0-9]+(?=\\.)")
  ))
}

##' @title Cell Ranger subcommand that runs a multi config CSV
##' @description CellRanger 11 removed `cellranger multi` and runs the same
##'   config CSV through `cellranger count --config` (`--csv` is an alias).
##' @param crVersion the module string, e.g. "Aligner/CellRanger/11.0.0".
##' @return "cellranger count" for major version >= 11, else "cellranger multi".
cellRangerMultiSubcommand <- function(crVersion) {
  if (isTRUE(cellRangerMajorVersion(crVersion) >= 11)) {
    "cellranger count"
  } else {
    "cellranger multi"
  }
}

##' @title Cell Ranger command that builds a reference
##' @description CellRanger 11 replaced `mkref` and `mkvdjref` by
##'   `buildref gex` and `buildref vdj` (same --genome/--fasta/--genes flags);
##'   the old names are deprecated in 11.0.0 and will be removed.
##' @param crVersion the module string, e.g. "Aligner/CellRanger/11.0.0".
##' @param type "gex" or "vdj".
##' @return the command, without arguments.
cellRangerBuildRefCommand <- function(crVersion, type = c("gex", "vdj")) {
  type <- match.arg(type)
  if (isTRUE(cellRangerMajorVersion(crVersion) >= 11)) {
    paste("cellranger buildref", type)
  } else {
    c(gex = "cellranger mkref", vdj = "cellranger mkvdjref")[[type]]
  }
}
