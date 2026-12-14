###################################################################
# Functional Genomics Center Zurich
# This code is distributed under the terms of the GNU General
# Public License Version 3, June 2007.
# The terms are available here: http://www.gnu.org/licenses/gpl.html
# www.fgcz.ch

ezMethodBdRhapsodySA <- function(input = NA, output = NA, param = NA) {
  sampleName <- input$getNames()

  #1. Get the reference
  if (ezIsSpecified(param$refBuild)) {
    bdRef <- getBdWtaReference(param)
  } else {
    bdRef <- NULL
  }
  bdRhapsodyFolder <- str_sub(sampleName, 1, 45) %>% str_c("-BD-Rhapsody")

  #2. Generate the yml file
  bdYmlFile <- makeBdYmlFile(input, param, bdRef)

  #3. Build command
  cmd <- paste(
    "rhapsody",
    "pipeline",
    "--tmpdir-prefix ./bd_sa_tmp/",
    "--outdir",
    sampleName,
    bdYmlFile
  )

  #3. Execute the command
  ezSystem(cmd)

  #4. Post-process results
  #4.1 Unzip general results
  cwd <- getwd()
  on.exit(setwd(cwd), add = TRUE)
  setwd(sampleName)
  cellsMexOutput <- basename(output$getColumn("CountMatrix"))
  ezSystem(sprintf("unzip %s.zip -d %s", cellsMexOutput, cellsMexOutput))
  cellsMexUnfilteredOutput <- basename(output$getColumn(
    "UnfilteredCountMatrix"
  ))
  ezSystem(sprintf(
    "unzip %s.zip -d %s",
    cellsMexUnfilteredOutput,
    cellsMexUnfilteredOutput
  ))
  #4.2 Unzip tag-specific count matrices
  if (ezIsSpecified(param$sampleTagsVersion)) {
    postProcessTagResults(param, output, sampleName)
  }
  return("Success")
}

getJobConfig <- function(param) {
  require(yaml)
  jobParams <- list(
    "ResourceRequirement" = list(
      ramMin = param$ram,
      tmpdirMin = param$scratch,
      outdirMin = param$scratch
    )
  )
  jobYamlFile <- "job.yml"
  write_yaml(jobParams, jobYamlFile)
  return(jobYamlFile)
}

makeBdYmlFile <- function(input, param, bdRef) {
  require(yaml)

  # define read file locations and general parameters
  bdParams <- list(
    "cwl:tools" = "Rhapsody",
    "Reads" = c(
      lapply(input$getFullPathsList("Read1")[[1]], function(x) {
        list("class" = "File", "location" = x)
      }),
      lapply(input$getFullPathsList("Read2")[[1]], function(x) {
        list("class" = "File", "location" = x)
      })
    ),
    "Enable_Refined_Cell_Call" = param$enableRefinedPutativeCellCalling,
    "Generate_Bam" = param$generateBamOutput,
    "Exclude_Intronic_Reads" = param$excludeIntronicReads,
    "Putative_Cell_Call" = param$putativeCellCalling,
    "Run_Name" = input$getNames(),
    "Maximum_Threads" = param$cores
  )
  if (ezIsSpecified(param$exactCellCount)) {
    bdParams$Exact_Cell_Count <- param$exactCellCount
  }
  if (ezIsSpecified(param$expectedCellCount)) {
    bdParams$Expected_Cell_Count <- param$expectedCellCount
  }
  if (ezIsSpecified(param$sampleTagsVersion)) {
    bdParams$Sample_Tags_Version <- param$sampleTagsVersion
    if (ezIsSpecified(param$tagNames)) {
      bdParams$Tag_Names <- param$tagNames
    }
  }
  if (ezIsSpecified(param$vdjSpeciesVersion)) {
    bdParams$VDJ_Version <- param$vdjSpeciesVersion
  }

  # lastly the references
  if (ezIsSpecified(param$refBuild)) {
    bdParams$Reference_Archive <- list(
      "class" = "File",
      "location" = bdRef
    )
  }
  if (ezIsSpecified(param$abSeqReference)) {
    bdParams$AbSeq_Reference <- list(
      list(
        "class" = "File",
        "location" = file.path(param$dataRoot, param$abSeqReference)
      )
    )
  }
  if (ezIsSpecified(param$targetedReference)) {
    bdParams$Targeted_Reference <- list(
      list(
        "class" = "File",
        "location" = file.path(param$dataRoot, param$targetedReference)
      )
    )
  }

  bdYaml <- "bd_sa.yaml"
  write_yaml(
    bdParams,
    bdYaml,
    handlers = list(
      logical = function(x) {
        result <- ifelse(x, "true", "false")
        class(result) <- "verbatim"
        return(result)
      }
    )
  )
  return(bdYaml)
}


makeBdRhapRefYmlFile <- function(fasta_path, gtf_path, archive_prefix, param) {
  require(yaml)

  # define file locations and general parameters
  bdParams <- list(
    "cwl:tools" = "Rhapsody",
    "Genome_fasta" = list(
      list("class" = "File", "location" = fasta_path)
    ),
    "Gtf" = list(
      list("class" = "File", "location" = gtf_path)
    ),
    "Archive_prefix" = archive_prefix,
    "Maximum_Threads" = param$cores,
    "Filtering_off" = FALSE,
    "Extra_STAR_params" = "",
    "ResourceRequirement" = list(
      ramMin = param$ram,
      tmpdirMin = param$scratch,
      outdirMin = param$scratch
    )
  )

  bdYaml <- "bd_sa_make_ref.yaml"
  write_yaml(
    bdParams,
    bdYaml,
    handlers = list(
      logical = function(x) {
        result <- ifelse(x, "true", "false")
        class(result) <- "verbatim"
        return(result)
      }
    )
  )
  return(bdYaml)
}

## FGCZ GENCODE GTFs are not gene-transcript consistent (Release_48: 186
## genes have transcripts but no `gene` row, e.g. ENSG00000285629; 220 `gene`
## rows have no transcript). Rhapsody 3.0's mist_annotation_filter stops with
## KeyError on the first kind; Rhapsody 4.0's mist_validate_gtf rejects the
## second. Drop childless gene rows, and add one gene row per gene that lacks
## it, spanning its transcripts, placed first.
addMissingGeneRows <- function(gtf) {
  isTx <- gtf$type == "transcript"
  txGenes <- unique(gtf$gene_id[isTx])
  childless <- gtf$type == "gene" & !(gtf$gene_id %in% txGenes)
  if (any(childless)) {
    message("addMissingGeneRows: dropped ", sum(childless), " gene rows without transcripts")
    gtf <- gtf[!childless]
    isTx <- gtf$type == "transcript"
  }
  missing <- setdiff(txGenes, gtf$gene_id[gtf$type == "gene"])
  if (length(missing) == 0) {
    return(gtf)
  }
  tx <- gtf[isTx & gtf$gene_id %in% missing]
  first <- match(missing, tx$gene_id)
  geneGr <- tx[first]
  start(geneGr) <- tapply(start(tx), tx$gene_id, min)[missing]
  end(geneGr) <- tapply(end(tx), tx$gene_id, max)[missing]
  mc <- mcols(geneGr)
  txCols <- grep(
    "^(transcript|exon|protein|ccds|havana_transcript|tag$|level$)",
    colnames(mc),
    value = TRUE
  )
  for (col in txCols) {
    mc[[col]][] <- NA
  }
  if (is.factor(mc$type)) {
    levels(mc$type) <- union(levels(mc$type), "gene")
  }
  mc$type[] <- "gene"
  mcols(geneGr) <- mc
  message("addMissingGeneRows: added ", length(geneGr), " gene rows")
  c(geneGr, gtf)
}

getBdWtaReference <- function(param) {
  require(rtracklayer)
  cwd <- getwd()
  on.exit(setwd(cwd), add = TRUE)

  if (ezIsSpecified(param$controlSeqs)) {
    refDir <- file.path(getwd(), "BD-WTA_customised_Ref")
  } else {
    if (ezIsSpecified(param$transcriptTypes)) {
      bdWtaBase <- paste(sort(param$transcriptTypes), collapse = "-")
      ## This is a combination of transcript types to use.
    } else {
      bdWtaBase <- ""
    }
    refDir <- sub(
      "\\.gtf$",
      paste0("_BD-WTA_SC_", bdWtaBase, "_Index"),
      param$ezRef["refFeatureFile"]
    )
  }
  refArchive <- paste0(refDir, "_Rhap_reference.tar.gz") # the actual output of the workflow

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
  if (file.exists(refArchive)) {
    ## we assume the index is built and complete
    return(refArchive)
  }

  ## we have to build the reference
  ezWrite(Sys.info(), con = lockFile)
  on.exit(file.remove(lockFile), add = TRUE)

  job <- ezJobStart("BD WTA build")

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
    gtf <- gtfByTxTypes(param, param$transcriptTypes)
  } else {
    gtf <- import(param$ezRef@refFeatureFile)
  }
  export.gff2(addMissingGeneRows(gtf), con = gtfFile)
  rm(gtf)
  if (ezIsSpecified(param$controlSeqs)) {
    extraGR <- makeExtraControlSeqGR(param)
    gtfExtraFn <- tempfile(
      pattern = "extraSeqs",
      tmpdir = getwd(),
      fileext = ".gtf"
    )
    on.exit(file.remove(gtfExtraFn), add = TRUE)
    export.gff2(extraGR, con = gtfExtraFn)
    ezSystem(paste("cat", gtfExtraFn, ">>", gtfFile))
  }

  # Download the cwl for building the reference
  cmd <- paste(
    "rhapsody",
    "makeRhapReference",
    "--tmpdir-prefix ./tmp_ref/",
    makeBdRhapRefYmlFile(genomeLocalFn, gtfFile, basename(refDir), param)
  )
  ezSystem(cmd)

  # Move the result over and remove files
  moveBdRefArchive(refArchive)
  file.remove(gtfFile)

  return(refArchive)
}

## makeRhapReference writes the archive to the working dir. Move it to its
## final place, unless that is the working dir already (controlSeqs builds
## the reference in the job dir, and `mv` fails on source == target).
moveBdRefArchive <- function(refArchive) {
  target <- dirname(refArchive)
  if (normalizePath(target) != normalizePath(getwd())) {
    ezSystem(sprintf("mv %s %s", basename(refArchive), target))
  }
  invisible(refArchive)
}

postProcessTagResults <- function(param, output, sampleName) {
  datasetByTagFn <- "datasetByTag.tsv"
  # Get the tag numbers and tag names
  if (ezIsSpecified(param$tagNames)) {
    tagsSplit <- str_split(param$tagNames, pattern = "-", simplify = TRUE)
    tagNums <- tagsSplit[, 1] %>% as.integer()
    tagNames <- tagsSplit[, 2]
  } else {
    tagNums <- 1:12 # The maximum number of possible tags
    tagNames <- sprintf("Sample%02d", tagNums)
  }
  # Recursively unzip the by-tag count matrix results
  sampleNameMut <- str_replace_all(sampleName, "_", "-")
  sampleTagZips <- c()
  for (i in seq_along(tagNums)) {
    myZipFile <- Sys.glob(sprintf(
      "%s_SampleTag%02d*.zip",
      sampleNameMut,
      tagNums[i]
    ))
    sampleTagZips[i] <- switch(
      as.character(length(myZipFile)),
      "0" = '',
      "1" = myZipFile
    )
  }
  tagIsFound <- sampleTagZips != ""
  mtxFolders <- sapply(sampleTagZips[tagIsFound], function(tagZip) {
    sampleTagFolder <- tools::file_path_sans_ext(tagZip)
    ezSystem(sprintf("unzip %s -d %s", tagZip, sampleTagFolder))
    mtxZip <- Sys.glob(file.path(sampleTagFolder, "*.zip"))
    mtxFolder <- basename(tools::file_path_sans_ext(mtxZip))
    ezSystem(sprintf("unzip %s -d %s", mtxZip, mtxFolder))
    unlink(sampleTagFolder, recursive = TRUE)
    return(mtxFolder)
  })
  # Create a dataset file split by sample
  bySampleOutput <- tibble(
    `Name` = tagNames[tagIsFound],
    `Condition [Factor]` = output$getColumn("Condition"),
    `Species` = output$getColumn("Species"),
    `refBuild` = output$getColumn("refBuild"),
    `SCDataOrigin` = output$getColumn("SCDataOrigin"),
    `CountMatrix [Link]` = file.path(output$getColumn("ResultDir"), mtxFolders),
    `UnfilteredCountMatrix [File]` = output$getColumn("UnfilteredCountMatrix"),
    `ResultDir [File]` = output$getColumn("ResultDir")
  )
  ezWrite.table(bySampleOutput, file = datasetByTagFn, row.names = FALSE)
  return(datasetByTagFn)
}

##' @author Noé, Falko
##' @template app-template
##' @templateVar method ezMethodBdRhapsodySA(input=NA, output=NA, param=NA)
##' @description Use this reference class to run
EzAppBDRhapsodySA <-
  setRefClass(
    "EzAppBDRhapsodySA",
    contains = "EzApp",
    methods = list(
      ## BD Rhapsody Sequence Analysis Pipeline (`rhapsody pipeline` in ezMethodBdRhapsodySA): every
      ## job; it has no publication, so the software is cited. STAR (alignment) and IgBLAST (VDJ) run
      ## inside the vendor pipeline and are not cited separately, as for Cell Ranger.
      citation = function(param = list()) {
        c(
          "BD Biosciences. BD Rhapsody Sequence Analysis Pipeline. https://bd-rhapsody-bioinfo-docs.genomics.bd.com"
        )
      },
      initialize = function() {
        "Initializes the application using its specific defaults."
        runMethod <<- ezMethodBdRhapsodySA
        name <<- "EzAppBDRhapsodySA"
        appDefaults <<- rbind(
          controlSeqs = ezFrame(
            Type = "charVector",
            DefaultValue = "",
            Description = "control sequences to add"
          ),
          enableRefinedPutativeCellCalling = ezFrame(
            Type = "logical",
            DefaultValue = FALSE,
            Description = "enable refined putative cell calling"
          ),
          exactCellCount = ezFrame(
            Type = "integer",
            DefaultValue = 10000,
            Description = "exact number of cells"
          ),
          expectedCellCount = ezFrame(
            Type = "integer",
            DefaultValue = 10000,
            Description = "Expected number of cells"
          ),
          generateBamOutput = ezFrame(
            Type = "logical",
            DefaultValue = FALSE,
            Description = "Should we output the bam file"
          ),
          excludeIntronicReads = ezFrame(
            Type = "logical",
            DefaultValue = FALSE,
            Description = "Should we exclude intronic reads"
          ),
          putativeCellCalling = ezFrame(
            Type = "character",
            DefaultValue = "mRNA",
            Description = "Specify the data to be used for putative cell calling"
          ),
          tagNames = ezFrame(
            Type = "charVector",
            DefaultValue = "",
            Description = "Names of the tags"
          )
        )
      }
    )
  )
