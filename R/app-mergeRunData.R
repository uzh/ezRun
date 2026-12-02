###################################################################
# Functional Genomics Center Zurich
# This code is distributed under the terms of the GNU General
# Public License Version 3, June 2007.
# The terms are available here: http://www.gnu.org/licenses/gpl.html
# www.fgcz.ch
ezMethodMergeRunData <- function(input = NA, output = NA, param = NA) {
  setwdNew(param[['Name']])
  project = dirname(param[['resultDir']])
  containerId <- sub('p', '', project)
  matchCol = param[['matchingColumn']]

  dataset1 = input$meta
  dataset1$Name = rownames(dataset1)
  rownames(dataset1) <- NULL
  dataset1 <- dataset1[, c(
    'Name',
    colnames(dataset1)[1:(length(colnames(dataset1)) - 1)]
  )]

  inputDir2 = file.path(param[['dataRoot']], project, param[['DataSetName2']])
  if (!file.exists(inputDir2)) {
    allDirs <- list.dirs(
      file.path('/srv/gstore/projects', project),
      recursive = FALSE
    )
    runName <- sub('.*_', '', param[['DataSetName2']])
    inputDir2 = allDirs[grep(runName, allDirs)][1]
  }
  datasetFile2 = list.files(
    inputDir2,
    pattern = '^dataset.tsv$',
    full.names = TRUE
  )
  stopifnot(file.exists(datasetFile2))
  input2 <- EzDataset(datasetFile2)
  dataset2 <- input2$meta
  dataset2$Name = rownames(dataset2)
  rownames(dataset2) <- NULL
  dataset2 <- dataset2[, c(
    'Name',
    colnames(dataset2)[1:(length(colnames(dataset2)) - 1)]
  )]

  #Remove almost empty dataFiles:
  dataset1 = dataset1[dataset1[['Read Count']] >= param$minReadCount, ]
  dataset2 = dataset2[dataset2[['Read Count']] >= param$minReadCount, ]

  commonCols = intersect(colnames(dataset1), colnames(dataset2))
  matchCol <- commonCols[grep(paste0('^', matchCol), commonCols)]

  dataset1 = dataset1[, commonCols]
  dataset2 = dataset2[, commonCols]
  dataset1[[matchCol]] = gsub('/', '_', dataset1[[matchCol]])
  dataset2[[matchCol]] = gsub('/', '_', dataset2[[matchCol]])

  if (!('Read2 [File]' %in% commonCols) && param$paired) {
    ezLog('At least run is not in paired end mode. Read2 is ignored!')
    param$paired = FALSE
  }

  #SampleData to Pool:
  intersectNames = intersect(dataset1[[matchCol]], dataset2[[matchCol]])
  uniqSet1 = setdiff(dataset1[[matchCol]], dataset2[[matchCol]])
  uniqSet2 = setdiff(dataset2[[matchCol]], dataset1[[matchCol]])
  outputRunName = paste(gsub('-', '', Sys.Date()), '.X-', sep = '')

  ezLog(paste("#Files to merge:", length(intersectNames)))
  ezLog(paste(
    "#Files only in ",
    param[['FirstDataSet']],
    ':',
    length(uniqSet1)
  ))
  ezLog(paste("#Files only in ", basename(inputDir2), ':', length(uniqSet2)))

  for (i in seq_along(intersectNames)) {
    file1 = file.path(
      param[['dataRoot']],
      dataset1[dataset1[[matchCol]] == intersectNames[i], 'Read1 [File]']
    )
    file2 = file.path(
      param[['dataRoot']],
      dataset2[dataset2[[matchCol]] == intersectNames[i], 'Read1 [File]']
    )

    mergedFile = paste0(outputRunName, intersectNames[i], '_R1.fastq.gz')
    cmd = paste('cat', file1, file2, '>', mergedFile)
    ezSystem(cmd)

    if (param[['paired']]) {
      file1 = file.path(
        param[['dataRoot']],
        dataset1[dataset1[[matchCol]] == intersectNames[i], 'Read2 [File]']
      )
      file2 = file.path(
        param[['dataRoot']],
        dataset2[dataset2[[matchCol]] == intersectNames[i], 'Read2 [File]']
      )

      mergedFile = paste0(outputRunName, intersectNames[i], '_R2.fastq.gz')
      cmd = paste('cat', file1, file2, '>', mergedFile)
      ezSystem(cmd)
    }
  }

  ###Create new dataset
  dataset = rbind(dataset1, dataset2)
  dataset = dataset[order(dataset[[matchCol]]), ]
  dataset = dataset[dataset[[matchCol]] %in% intersectNames, ]
  if ('Order Id [B-Fabric]' %in% colnames(dataset)) {
    containerId <- unique(dataset[['Order Id [B-Fabric]']])
  }
  uniqueDataset <- merge_run_dataset_rows(dataset, matchCol, param[['paired']])

  ###Add Read1 Column
  uniqueDataset[['Read1 [File]']] = file.path(
    param[['resultDir']],
    param[['Name']],
    paste0(outputRunName, uniqueDataset[[matchCol]], '_R1.fastq.gz')
  )
  if (param[['paired']]) {
    uniqueDataset[['Read2 [File]']] = file.path(
      param[['resultDir']],
      param[['Name']],
      paste0(outputRunName, uniqueDataset[[matchCol]], '_R2.fastq.gz')
    )
  }

  datasetKeep = rbind(
    dataset1[which(dataset1[[matchCol]] %in% uniqSet1), ],
    dataset2[which(dataset2[[matchCol]] %in% uniqSet2), ]
  )
  if (nrow(datasetKeep) > 0) {
    ##add unique rows to dataset and transfer run specific samples to gstore
    datasetKeep = datasetKeep[, intersect(
      colnames(uniqueDataset),
      colnames(datasetKeep)
    )]
    uniqueDataset = rbind(uniqueDataset, datasetKeep)
    cmd <- paste(
      'rsync',
      file.path(param[['dataRoot']], datasetKeep[['Read1 [File]']]),
      '.'
    )
    for (k in 1:length(cmd)) {
      ezSystem(cmd[k])
    }
    if (param[['paired']]) {
      cmd <- paste(
        'rsync',
        file.path(param[['dataRoot']], datasetKeep[['Read2 [File]']]),
        '.'
      )
      for (k in 1:length(cmd)) {
        ezSystem(cmd[k])
      }
    }
  }
  ezWrite.table(uniqueDataset, 'dataset.tsv', row.names = FALSE)
  ##compute md5 sums
  ezSystem('md5sum *.gz > md5.txt')

  ##Register dataset/resources in BF as short term storage
  datasetName = paste0('MergeRunData_', containerId)
  myCmd <- paste(
    'register_sushi_dataset_into_bfabric',
    containerId,
    'dataset.tsv',
    datasetName,
    '-b ~/.bfabricpy.yml --skip-file-check -a 372'
  )
  out <- tryCatch(ezSystem(myCmd), error = function(e) NULL)

  return('success')
}

##' @template app-template
##' @templateVar method ezMethodMergeRunData(input=NA, output=NA, param=NA)
##' @description Use this reference class to run
EzAppMergeRunData <-
  setRefClass(
    "EzAppMergeRunData",
    contains = "EzApp",
    methods = list(
      ## Empty on purpose: the app only concatenates the FASTQ files of the same sample from
      ## two runs (`cat`, ezMethodMergeRunData :77-105) and rewrites the dataset table;
      ## no tool or resource that defines the result runs here.
      citation = function(param = list()) {
        character(0)
      },
      initialize = function() {
        "Initializes the application using its specific defaults."
        runMethod <<- ezMethodMergeRunData
        name <<- "EzAppMergeRunData"
        appDefaults <<- rbind(
          minReadCount = ezFrame(
            Type = "integer",
            DefaultValue = 10000,
            Description = "minimal Read Count to consider a sample for merging in a run"
          )
        )
      }
    )
  )

## Collapse the rows of two merged runs to one row per sample: drop the
## run-specific columns, keep the rest via unique() and sum the read counts.
## `dataset` must be sorted by `matchCol`.
merge_run_dataset_rows <- function(dataset, matchCol, paired) {
  colsToRemove <- c(
    'Read1 [File]',
    'Read Count',
    'SampleConc [Characteristic]',
    'InputAmount [Characteristic]',
    'RIN [Characteristic]',
    'PlatePosition [Characteristic]',
    'LibConc_100_800bp [Characteristic]',
    'LibraryPrepKit',
    'LibraryPrepKit [Characteristic]',
    'PlateName [Characteristic]',
    'barcode1',
    'barcode2',
    'Sample Id [B-Fabric]'
  )

  if ('Order Id [B-Fabric]' %in% colnames(dataset)) {
    if (length(unique(dataset[['Order Id [B-Fabric]']])) > 1) {
      colsToRemove <- c(
        colsToRemove,
        'Order Id [B-Fabric]',
        'Tube [Characteristic]',
        'EnrichmentMethod',
        'SequencingApplication [Characteristic]',
        'CustomProtocol [Characteristic]'
      )
    }
  }

  if ('Species' %in% colnames(dataset)) {
    if (length(unique(dataset[['Species']])) > 1) {
      colsToRemove <- c(colsToRemove, 'Species')
    }
  }

  uniqueDataset = unique(dataset[, -which(colnames(dataset) %in% colsToRemove)])
  if (paired) {
    uniqueDataset = unique(uniqueDataset[,
      -which(colnames(uniqueDataset) %in% c('Read2 [File]'))
    ])
  }
  if (anyDuplicated(uniqueDataset[[matchCol]]) > 0) {
    differingCols <- Filter(
      function(col) {
        any(tapply(uniqueDataset[[col]], uniqueDataset[[matchCol]], function(x) {
          length(unique(x)) > 1
        }))
      },
      colnames(uniqueDataset)
    )
    stop(
      'Samples still have more than one row after merging; ',
      'these columns differ between the runs: ',
      paste(differingCols, collapse = ', ')
    )
  }
  uniqueDataset[['Read Count']] = tapply(
    dataset[['Read Count']],
    dataset[[matchCol]],
    sum
  )
  uniqueDataset
}
