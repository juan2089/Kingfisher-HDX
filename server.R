# ============================================================
# Global paths and visitor storage
# ============================================================
visitor_dir <- "/home/d30183jr/ShinyApps/Kingfisher/logs"

if (!dir.exists(visitor_dir)) {
  dir.create(visitor_dir, recursive = TRUE)
}

visitor_file <- file.path(
  visitor_dir,
  "visitor_counts.rds"
)



# ============================================================
# Libraries and global options
# ============================================================
suppressPackageStartupMessages({
  pkgs <- c(
    "readxl", "openxlsx", "writexl", "rlist", "seqinr", "gridExtra", "grid",
    "shiny", "shinydashboard", "shinyjs", "NGLVieweR",
    "shinyWidgets", "shinydisconnect", "shinyBS", "hdxstats", "RColorBrewer",
    "pheatmap", "scales", "viridis", "patchwork", "Biostrings", "tidyverse",
    "qpdf", "ggpubr", "plyr","svglite",("DT")
  )
  invisible(lapply(pkgs, library, character.only = TRUE, warn.conflicts = FALSE))
})

library(writexl)
library(rlist)
library(pheatmap)
library (ggpubr)
library (svglite)

options(shiny.maxRequestSize = 30 * 1024^2)


write_visitors <- function(df) {
  saveRDS(df, visitor_file)
}


# ============================================================
# Helper functions
# ============================================================

# ------------------------------------------------------------
# Build QFeatures object
# ------------------------------------------------------------
.build_qf <- function(data, replicates, timepoints, states) {
  TF2 <- data %>%
    subset(select = -c(`pepnumber`)) %>%
    pivot_longer(
      cols = contains("_"),
      names_to = c("Time", "Replicate"),
      values_transform = list(Replicate = as.double, Time = as.double),
      names_pattern = "X?(.*)s_(.*)",
      values_to = "D"
    ) %>%
    dplyr::rename(
      "pep_sequence" = "Sequence",
      "pep_charge" = "Charge",
      "d" = "D",
      "hx_time" = "Time",
      "replicate_cnt" = "Replicate",
      "hx_sample" = "State"
    ) %>%
    mutate(
      hx_time = as.numeric(hx_time),
      replicate_cnt = as.numeric(replicate_cnt)
    ) %>%
    dplyr::group_by(pep_sequence, pep_charge, hx_time, replicate_cnt, hx_sample) %>%
    dplyr::mutate(n = dplyr::n()) %>%
    dplyr::ungroup() %>%
    filter(n == 1)
  
  HDX_wide <- pivot_wider(
    data.frame(TF2),
    values_from = d,
    names_from = c("hx_time", "replicate_cnt", "hx_sample"),
    id_cols = c("pep_sequence", "pep_charge")
  )
  
  new.colnames <- gsub("0_", "0rep", paste0("X", colnames(HDX_wide)[-c(1, 2)]))
  new.colnames <- gsub("_", "cond", new.colnames)
  new.colnames <- gsub(" ", "", new.colnames)
  new.colnames <- gsub(".", "", new.colnames, fixed = TRUE)
  
  HDXqf <- suppressWarnings(
    parseDeutData(
      object = DataFrame(HDX_wide),
      design = new.colnames,
      quantcol = 3:((replicates * timepoints * states) + 2)
    )
  )
  
  return(HDXqf)
}

# ------------------------------------------------------------
# Calculate means and standard deviations
# ------------------------------------------------------------
.add_mean_sd <- function(HDXdatastates, timepoints, replicates, labelingtimepoints, start_state, end_state) {
  for (z in start_state:end_state) {
    HDXdatastates[[z]][["pepnumber"]] <- seq_len(nrow(HDXdatastates[[z]]))
    
    for (i in seq_len(timepoints)) {
      cols <- (5 + ((i - 1) * replicates) + 1):(5 + (i * replicates))
      vals <- as.matrix(HDXdatastates[[z]][, cols, drop = FALSE])
      
      mean1 <- rowMeans(vals, na.rm = TRUE)
      sd1 <- apply(vals, 1, sd, na.rm = TRUE)
      sd1[is.na(sd1)] <- 0
      
      HDXdatastates[[z]] <- cbind(HDXdatastates[[z]], mean1)
      colnames(HDXdatastates[[z]])[ncol(HDXdatastates[[z]])] <- paste("Average D at ", labelingtimepoints[i], "sec")
      
      HDXdatastates[[z]] <- cbind(HDXdatastates[[z]], sd1)
      colnames(HDXdatastates[[z]])[ncol(HDXdatastates[[z]])] <- paste("SD for ", labelingtimepoints[i], "sec")
    }
  }
  
  return(HDXdatastates)
}

# ------------------------------------------------------------
# Calculate pooled standard deviation
# ------------------------------------------------------------
.calc_pooled_sd <- function(HDXdatastates, timepoints, replicates) {
  npooledSD <- 0
  dpooledSD <- 0
  
  for (z in 1:2) {
    for (i in seq_len(timepoints)) {
      cols <- (5 + ((i - 1) * replicates) + 1):(5 + (i * replicates))
      vals <- as.matrix(HDXdatastates[[z]][, cols, drop = FALSE])
      
      sds <- apply(vals, 1, sd, na.rm = TRUE)
      ns <- apply(vals, 1, function(x) sum(!is.na(x)))
      
      sds[is.na(sds)] <- 0
      valid <- ns > 1
      
      npooledSD <- npooledSD + sum((sds[valid]^2) * (ns[valid] - 1))
      dpooledSD <- dpooledSD + sum(ns[valid] - 1)
    }
  }
  
  return(sqrt(npooledSD / dpooledSD))
}

# ------------------------------------------------------------
# Fit kinetic models
# ------------------------------------------------------------
.fit_model <- function(HDXqf, all_peptides, starting_parameters, input) {
  if (input$selectedeq == "equationwithd") {
    hdxstats::analyse_kinetics(
      data = HDXqf,
      method = "fit",
      formula = value ~ a * (1 - exp(-b * (timepoint)^p)) + d,
      peptide_selection = all_peptides,
      start = starting_parameters,
      maxAttempts = 20
    )
  } else if (input$selectedeq == "equationwithoutd") {
    hdxstats::analyse_kinetics(
      data = HDXqf,
      method = "fit",
      formula = value ~ a * (1 - exp(-b * (timepoint)^p)),
      peptide_selection = all_peptides,
      start = starting_parameters,
      maxAttempts = 20
    )
  } else if (input$selectedeq == "equationwithdwithoutP") {
    hdxstats::analyse_kinetics(
      data = HDXqf,
      method = "fit",
      formula = value ~ a * (1 - exp(-b * (timepoint))) + d,
      peptide_selection = all_peptides,
      start = starting_parameters,
      maxAttempts = 20
    )
  } else {
    hdxstats::analyse_kinetics(
      data = HDXqf,
      method = "fit",
      formula = value ~ a * (1 - exp(-b * (timepoint))),
      peptide_selection = all_peptides,
      start = starting_parameters,
      maxAttempts = 20
    )
  }
}

# ------------------------------------------------------------
# Calculate Delta D and p-values
# ------------------------------------------------------------
.compute_stats <- function(HDXdatastates, timepoints, replicates, cantdeut, labelingtimepoints, significancelevel) {
  listtestresults <- data.frame(
    HDXdatastates[[1]][2],
    HDXdatastates[[1]][3],
    HDXdatastates[[1]][4],
    HDXdatastates[[1]][5]
  )
  
  clusteringresults <- listtestresults
  
  for (m in seq_len(timepoints)) {
    cols <- (5 + ((m - 1) * replicates) + 1):(5 + (m * replicates))
    
    difference <- rep(NA_real_, nrow(HDXdatastates[[1]]))
    ttest <- rep(NA_real_, nrow(HDXdatastates[[1]]))
    normvalues <- rep(NA_real_, nrow(HDXdatastates[[1]]))
    
    for (n in seq_len(nrow(HDXdatastates[[1]]))) {
      dataset1 <- as.numeric(HDXdatastates[[1]][n, cols])
      dataset2 <- as.numeric(HDXdatastates[[2]][n, cols])
      
      if (sum(!is.na(dataset1)) < 2 || sum(!is.na(dataset2)) < 2) {
        ttest[n] <- NA
        difference[n] <- NA
        normvalues[n] <- NA
      } else {
        ttest[n] <- t.test(
          na.omit(dataset2),
          na.omit(dataset1),
          var.equal = FALSE,
          conf.level = significancelevel / 2,
          alternative = "two.sided"
        )$p.value
        
        difference[n] <- mean(dataset2, na.rm = TRUE) - mean(dataset1, na.rm = TRUE)
        
        exchangable <- str_length(HDXdatastates[[1]][n, 5]) -
          str_count(HDXdatastates[[1]][n, 5], "P") - cantdeut
        
        normvalues[n] <- difference[n] / exchangable
      }
    }
    
    listtestresults <- cbind(listtestresults, difference)
    colnames(listtestresults)[ncol(listtestresults)] <- paste0("Delta D at ", labelingtimepoints[m], "sec")
    
    listtestresults <- cbind(listtestresults, ttest)
    colnames(listtestresults)[ncol(listtestresults)] <- paste0("t test ", labelingtimepoints[m], "sec")
    
    clusteringresults <- cbind(clusteringresults, difference)
    colnames(clusteringresults)[ncol(clusteringresults)] <- paste0("Delta D at ", labelingtimepoints[m], "sec")
    
    clusteringresults <- cbind(clusteringresults, normvalues)
    colnames(clusteringresults)[ncol(clusteringresults)] <- paste0("Cluster", labelingtimepoints[m], "sec")
    
    clusteringresults <- cbind(clusteringresults, ttest)
    colnames(clusteringresults)[ncol(clusteringresults)] <- paste0("t test", labelingtimepoints[m], "sec")
  }
  
  return(list(listtestresults = listtestresults, clusteringresults = clusteringresults))
}

# ------------------------------------------------------------
# Classify peptide significance
# ------------------------------------------------------------
.classify_significance <- function(listtestresults, timepoints, threshold, significancelevel) {
  significant <- rep(0, nrow(listtestresults))
  
  for (i in seq_len(nrow(listtestresults))) {
    var2 <- rep(0, timepoints)
    
    for (j in seq_len(timepoints)) {
      delta_col <- (2 * j) + 3
      p_col <- (2 * j) + 4
      
      if (is.na(listtestresults[i, delta_col]) || is.na(listtestresults[i, p_col])) {
        var2[j] <- 0
      } else if (listtestresults[i, delta_col] >= threshold && listtestresults[i, p_col] < significancelevel) {
        var2[j] <- 1
      } else if (listtestresults[i, delta_col] <= -threshold && listtestresults[i, p_col] < significancelevel) {
        var2[j] <- -1
      } else {
        var2[j] <- 0
      }
    }
    
    if (any(var2 > 0) && !any(var2 < 0)) {
      significant[i] <- 1
    } else if (any(var2 < 0) && !any(var2 > 0)) {
      significant[i] <- -1
    } else if (any(var2 > 0) && any(var2 < 0)) {
      significant[i] <- 5
    } else {
      significant[i] <- 0
    }
  }
  
  listtestresults <- cbind(listtestresults, significant)
  colnames(listtestresults)[ncol(listtestresults)] <- "SignificantResults"
  
  return(listtestresults)
}

# ------------------------------------------------------------
# Prepare clustering values
# ------------------------------------------------------------
.compute_allvalues <- function(listtestresults, HDXdatastates, timepoints, cantdeut) {
  exchangableamides <- rep(NA_real_, nrow(HDXdatastates[[1]]))
  allvalues <- c()
  
  for (i in seq_len(nrow(HDXdatastates[[1]]))) {
    peptideseq <- listtestresults[i, 4]
    exchangableamides[i] <- (
      str_length(peptideseq) -
        cantdeut -
        str_count(
          str_sub(
            peptideseq,
            start = cantdeut + 1
          ),
          "P"
        )
    )
    
    for (h in seq_len(timepoints)) {
      delta_col <- (h * 2) + 3
      if (!is.na(listtestresults[i, delta_col])) {
        allvalues <- c(allvalues, listtestresults[i, delta_col] / exchangableamides[i])
      }
    }
  }
  
  return(as.data.frame(allvalues))
}

# ------------------------------------------------------------
# General utility functions
# ------------------------------------------------------------
round_df <- function(df, digits = 3) {
  df[] <- lapply(df, function(x) {
    if (is.numeric(x)) round(x, digits) else x
  })
  df
}

`%||%` <- function(a, b) {
  if (!is.null(a) && length(a) > 0 && !is.na(a) && nzchar(a)) a else b
}

flag_img_url <- function(code) {
  code <- tolower(trimws(code))
  if (is.na(code) || nchar(code) != 2) {
    return("https://flagcdn.com/24x18/un.png")
  }
  paste0("https://flagcdn.com/24x18/", code, ".png")
}

to_hex_color <- function(x) {
  rgb_mat <- grDevices::col2rgb(x)
  grDevices::rgb(rgb_mat[1], rgb_mat[2], rgb_mat[3], maxColorValue = 255)
}

# ------------------------------------------------------------
# Progress helpers
# ------------------------------------------------------------
make_progress <- function(session, message = "Working...", max = 1, button_ids = NULL) {
  p <- shiny::Progress$new(session, min = 0, max = max)
  p$set(message = message, value = 0)
  
  if (!is.null(button_ids)) {
    for (id in button_ids) {
      try(shinyjs::disable(id), silent = TRUE)
    }
  }
  
  list(
    set = function(value = NULL, detail = NULL, message = NULL) {
      p$set(value = value, detail = detail, message = message)
    },
    inc = function(amount = 0.1, detail = NULL, message = NULL) {
      p$inc(amount, detail = detail, message = message)
    },
    close = function() {
      p$close()
      if (!is.null(button_ids)) {
        for (id in button_ids) {
          try(shinyjs::enable(id), silent = TRUE)
        }
      }
    }
  )
}


# ------------------------------------------------------------
# Error and validation helpers
# ------------------------------------------------------------
stop_user <- function(...) {
  stop(paste0(...), call. = FALSE)
}

check_required_columns <- function(df, required, where = "input file") {
  missing <- setdiff(required, colnames(df))
  if (length(missing) > 0) {
    stop_user(
      "The ", where, " is missing required column(s): ",
      paste(missing, collapse = ", ")
    )
  }
}

safe_max <- function(x) {
  x <- suppressWarnings(as.numeric(x))
  x <- x[is.finite(x)]
  if (length(x) == 0) return(NA_real_)
  max(x)
}

combine_chain_and_residue_selection <- function(chain_selection, residue_selection) {
  if (
    is.null(residue_selection) ||
    length(residue_selection) == 0 ||
    is.na(residue_selection) ||
    residue_selection == "" ||
    residue_selection == "none"
  ) {
    return("none")
  }
  
  if (identical(residue_selection, "all")) {
    return(chain_selection)
  }
  
  paste0(
    chain_selection,
    " and (",
    residue_selection,
    ")"
  )
}

format_user_error <- function(prefix, e) {
  msg <- conditionMessage(e)
  paste0(prefix, ": ", msg)
}

# ============================================================
# Main Shiny server
# ============================================================
server <- function(input, output, session) {
  
  # ------------------------------------------------------------
  # Startup dialog
  # ------------------------------------------------------------
  session$onFlushed(
    function() {
      showModal(
        modalDialog(
          title = "Welcome to Kingfisher HDX-MS",
          size = "m",
          
          tags$div(
            style = "text-align:center;",
            
            tags$img(
              src = "UoMlogo2.png",
              alt = "The University of Manchester logo",
              style = paste(
                "display:block;",
                "max-width:80%;",
                "max-height:200px;",
                "width:auto;",
                "height:auto;",
                "margin:0 auto 16px auto;",
                "object-fit:contain;"
              )
            ),
            
            tags$p(
              style = paste(
                "font-size:16px;",
                "line-height:1.5;",
                "margin-bottom:15px;"
              ),
              "Kingfisher HDX-MS is now kindly hosted by ",
              tags$strong("The University of Manchester")
            )
          ),
          
          easyClose = FALSE,
          fade = TRUE,
          
          footer = tags$div(
            style = "width:100%; text-align:center;",
            modalButton("I understand")
          )
        )
      )
    },
    once = TRUE
  )
  
  
  # ------------------------------------------------------------
  # App status and error handling
  # ------------------------------------------------------------
  app_status <- reactiveVal("Ready")
  app_error  <- reactiveVal(NULL)
  last_error <- reactiveVal(NULL)
  
  
  # Current peptide used by Previous/Next uptake navigation
  selected_peptide <- reactiveVal(NULL)
  output$app_error_banner <- renderUI({
    req(app_error())
    
    div(
      style = paste(
        "background:#f8d7da;",
        "color:#842029;",
        "border:1px solid #f5c2c7;",
        "border-radius:8px;",
        "padding:12px 14px;",
        "margin-bottom:15px;"
      ),
      tags$div(
        style = "display:flex; justify-content:space-between; align-items:flex-start; gap:12px;",
        tags$div(
          tags$strong("Please check your inputs"),
          tags$div(style = "margin-top:4px;", app_error())
        ),
        actionLink("dismiss_app_error", "Dismiss", style = "white-space:nowrap;")
      )
    )
  })
  
  observeEvent(input$dismiss_app_error, {
    isolate({
      app_error(NULL)
      last_error(NULL)
      app_status("Ready")
    })
  })
  
  set_app_error <- function(msg, status = "Analysis error") {
    msg <- as.character(msg)[1]
    status <- as.character(status)[1]
    
    isolate({
      current_error <- last_error()
      current_status <- app_status()
      
      if (!identical(current_error, msg)) {
        last_error(msg)
        app_error(msg)
      }
      
      if (!identical(current_status, status)) {
        app_status(status)
      }
    })
  }
  
  clear_app_error <- function() {
    isolate({
      if (!is.null(app_error())) {
        app_error(NULL)
      }
      
      if (!is.null(last_error())) {
        last_error(NULL)
      }
      
      if (!identical(app_status(), "Ready")) {
        app_status("Ready")
      }
    })
  }  
  
  last_initialdata <- reactiveVal(NULL)
  last_variables <- reactiveVal(NULL)
  last_fitting <- reactiveVal(NULL)
  
  # ------------------------------------------------------------
  # Visitor tracking
  # ------------------------------------------------------------
  visitors_data <- reactiveFileReader(
    intervalMillis = 2000,
    session = session,
    filePath = visitor_file,
    readFunc = function(path) {
      if (file.exists(path)) {
        tryCatch(readRDS(path), error = function(e) {
          data.frame(
            country_code = character(),
            country_name = character(),
            visits = integer(),
            stringsAsFactors = FALSE
          )
        })
      } else {
        data.frame(
          country_code = character(),
          country_name = character(),
          visits = integer(),
          stringsAsFactors = FALSE
        )
      }
    }
  )
  # ------------------------------------------------------------
  # Basic reactive inputs
  # ------------------------------------------------------------
  cantdeut <- reactive({
    as.numeric(input$cantdeutbutton)
  })
  
  timepoints <- reactive({
    input$timepoints
  })
  
  replicates <- reactive({
    input$replicates
  })
  
  states <- reactive({
    input$states
  })
  
  significancelevel <- reactive({
    input$significancelevel
  })
  
  labelingtimepoints <- reactive({
    as.numeric(unlist(strsplit(input$labelingtimepoints, ",")))
  })
  
  visitor_logged <- reactiveVal(FALSE)
  
  observeEvent(input$visitor_country, {
    req(input$visitor_country)
    
    if (visitor_logged()) return()
    
    info <- input$visitor_country
    country_code <- toupper(info$country_code %||% "UN")
    country_name <- info$country_name %||% "Unknown"
    
    visitors <- visitors_data()
    
    if (country_code %in% visitors$country_code) {
      idx <- match(country_code, visitors$country_code)
      visitors$visits[idx] <- visitors$visits[idx] + 1
    } else {
      visitors <- rbind(
        visitors,
        data.frame(
          country_code = country_code,
          country_name = country_name,
          visits = 1,
          stringsAsFactors = FALSE
        )
      )
    }
    
    write_visitors(visitors)
    visitor_logged(TRUE)
  }, ignoreInit = TRUE)
  
  
  # ------------------------------------------------------------
  # Input controls
  # ------------------------------------------------------------
  output$state1box <- renderUI({
    req(initialdata())
    selectInput(inputId = "state1", label = "Select reference state:", choices = "", selected = NULL)
  })
  
  output$state2box <- renderUI({
    req(initialdata())
    selectInput(inputId = "state2", label = "Select state 2:", choices = "", selected = NULL)
  })
  
  observeEvent(input$refresh, {
    session$reload()
  })
  
  output$analyze <- renderUI({
    req(
      input$hdexaminerfile,
      input$fastafile,
      input$timepoints,
      input$replicates,
      input$states,
      input$significancelevel,
      input$labelingtimepoints
    )
    
    div(
      style = paste(
        "display: flex;",
        "justify-content: center;",
        "width: 100%;",
        "margin-top: 20px;"
      ),
      
      actionButton(
        inputId = "start",
        label = tagList(
          icon("calculator"),
          "Run analysis"
        ),
        class = "btn-primary btn-lg",
        width = "50%",
        style = paste(
          "font-weight: 700;",
          "padding: 14px 28px;",
          "border-radius: 8px;",
          "box-shadow: 0 3px 8px rgba(0, 0, 0, 0.20);"
        )
      )
    )
  })
  
  # ------------------------------------------------------------
  # Data import and preprocessing
  # ------------------------------------------------------------
  initialdata <- eventReactive(input$start, {
    req(
      input$hdexaminerfile,
      input$fastafile,
      input$timepoints,
      input$replicates,
      input$states,
      input$significancelevel,
      input$labelingtimepoints
    )
    
    app_status("Loading input data...")
    
    tp <- timepoints()
    rp <- replicates()
    st <- states()
    lt <- labelingtimepoints()
    
    tryCatch({
      
      if (length(lt) != tp) {
        stop_user(
          "You entered ", length(lt),
          " labeling times, but 'Number of labeling times' is set to ",
          tp, ". Please make these match."
        )
      }
      
      if (anyDuplicated(lt)) {
        stop_user("The labeling times contain duplicates. Please enter unique values.")
      }
      
      if (rp < 2) {
        stop_user("Number of replicates must be at least 2.")
      }
      
      if (st < 2) {
        stop_user("Number of protein states must be at least 2.")
      }
      
      if (length(input$datacheck) == 0) {
        rawdata <- read.csv(
          input$hdexaminerfile$datapath,
          header = FALSE,
          stringsAsFactors = FALSE
        )
        
        if (nrow(rawdata) < 3) {
          stop_user("The HDExaminer file appears to be empty or malformed.")
        }
        
        HDXdata <- rawdata[-1, ]
        colnames(HDXdata) <- HDXdata[1, ]
        HDXdata <- HDXdata[-1, ]
        colnames(HDXdata)[2] <- "pepnumber"
        HDXdata <- HDXdata[-c(6, 8)]
        
        for (x in seq_len(tp * rp)) {
          needed_col <- x + 6
          if (needed_col > ncol(HDXdata)) {
            stop_user(
              "The HDExaminer file does not contain enough uptake columns for ",
              tp, " timepoints and ", rp, " replicates."
            )
          }
          
          HDXdata <- HDXdata[-c(x + 6, x + 7, x + 9, x + 10, x + 11, x + 12, x + 13)]
          HDXdata[, x + 6] <- sapply(HDXdata[, x + 6], as.numeric)
        }
        
      } else if (input$datacheck == "WATERS/DynamX output file") {
        watersdata <- read.csv(
          input$hdexaminerfile$datapath,
          header = TRUE,
          stringsAsFactors = FALSE
        )
        
        check_required_columns(
          watersdata,
          c("Sequence", "Start", "End", "State", "Exposure", "Center", "z"),
          where = "WATERS/DynamX file"
        )
        
        watersdata <- watersdata[-c(5, 6, 7, 8, 11, 13, 14)]
        watersdata["Exposure"] <- watersdata["Exposure"] * 60
        watersdata$Exposure <- as.integer(watersdata$Exposure)
        
        watersdata <- watersdata %>%
          group_by(Sequence, State, z, Exposure) %>%
          dplyr::mutate(Exposure = paste0(Exposure, "s_", row_number()))
        
        watersdata <- watersdata %>%
          pivot_wider(names_from = Exposure, values_from = Center) %>%
          relocate(State)
        
        wdata <- subset(watersdata, select = c(1:6))
        wdata2 <- subset(watersdata, select = c(7:length(watersdata)))
        
        names <- c()
        for (i in seq_len(rp)) {
          names <- append(names, paste0(lt, "s_", i))
        }
        
        df <- data.frame(matrix(ncol = tp * rp, nrow = 0))
        names(df) <- names
        wdata2[setdiff(names(df), names(wdata2))] <- NA
        wdata2 <- wdata2[, order(as.numeric(sub("\\D*(\\d+).*", "\\1", colnames(wdata2))))]
        
        watersdata <- cbind(wdata, wdata2)
        
        names(watersdata)[2] <- "pepnumber"
        names(watersdata)[6] <- "Charge"
        watersdata <- data.frame(watersdata, check.names = FALSE)
        
        nonddata <- watersdata %>% select(starts_with("0s_"))
        nonddata$mean <- rowMeans(nonddata, na.rm = TRUE)
        
        watersdata <- cbind(watersdata, mean = nonddata$mean)
        initialdata <- watersdata %>% select(-starts_with("0s_"))
        initialdata <- initialdata %>% drop_na(mean)
        
        for (i in 7:(tp * rp + 6)) {
          initialdata[, i] <- (initialdata[, i] - initialdata$mean) * initialdata[, 6]
        }
        
        HDXdata <- initialdata %>% select(-mean)
        HDXdata$pepnumber <- ""
        
      } else {
        HDXdata <- read.csv(
          input$hdexaminerfile$datapath,
          header = TRUE,
          stringsAsFactors = FALSE
        )
        
        check_required_columns(
          HDXdata,
          c("State", "Start", "End", "Sequence"),
          where = "custom CSV file"
        )
        
        HDXdata[1:6] <- BiocGenerics::lapply(HDXdata[1:6], as.character)
        HDXdata$pepnumber <- ""
      }
      
      raw_rows <- nrow(HDXdata)
      
      HDXdata <- HDXdata[
        rowSums(is.na(HDXdata[, 7:((tp * rp) + 6)])) <= (tp * rp) - rp,
      ]
      
      HDXdata <- HDXdata %>%
        group_by(Sequence, Charge) %>%
        filter(n_distinct(State) == st)
      
      if (nrow(HDXdata) == 0) {
        stop_user(
          "After filtering, no peptides remain in all ", st,
          " states. Please check the file format and state count."
        )
      }
      
      pepcharge <- HDXdata[, 6]
      HDXdata <- HDXdata[, -6]
      HDXdata <- data.frame(HDXdata)
      
      if ((5 + tp * rp) > ncol(HDXdata)) {
        stop_user(
          "The input file does not contain enough uptake columns for ",
          tp, " timepoints and ", rp, " replicates."
        )
      }
      
      colnames(HDXdata)[6:(5 + tp * rp)] <- unlist(lapply(seq_len(tp), function(i) {
        paste0(lt[i], "s_", seq_len(rp))
      }))
      
      shinyjs::show("functional")
      
      uptake_cols <- grep("s_$|s_[0-9]+$", names(HDXdata), value = FALSE)
      if (length(uptake_cols) == 0) {
        uptake_cols <- which(grepl("s_", names(HDXdata), fixed = TRUE))
      }
      
      diagnostics <- list(
        rows_imported = raw_rows,
        rows_kept = nrow(HDXdata),
        rows_removed = raw_rows - nrow(HDXdata),
        detected_states = unique(as.character(HDXdata$State)),
        n_states_detected = length(unique(as.character(HDXdata$State))),
        n_unique_peptides = if (all(c("Sequence", "Start", "End") %in% colnames(HDXdata))) {
          dplyr::n_distinct(paste(HDXdata$Sequence, HDXdata$Start, HDXdata$End, sep = "_"))
        } else {
          NA_integer_
        },
        missing_uptake_values = if (length(uptake_cols) > 0) {
          sum(is.na(HDXdata[, uptake_cols, drop = FALSE]))
        } else {
          NA_integer_
        },
        total_uptake_cells = if (length(uptake_cols) > 0) {
          nrow(HDXdata) * length(uptake_cols)
        } else {
          NA_integer_
        },
        max_end = if ("End" %in% colnames(HDXdata)) {
          safe_max(HDXdata$End)
        } else {
          NA_real_
        }
      )
      
      result <- list(
        HDXdata = HDXdata,
        pepcharge = pepcharge,
        diagnostics = diagnostics
      )
      
      last_initialdata(result)
      clear_app_error()
      return(result)
      
    }, error = function(e) {
      set_app_error(
        format_user_error("Could not process input files", e)
      )
      
      last_good <- last_initialdata()
      if (!is.null(last_good)) {
        return(last_good)
      } else {
        return(NULL)
      }
    })
  })
  
  
  # ------------------------------------------------------------
  # Data validation summary
  # ------------------------------------------------------------
  output$validation_summary <- renderUI({
    req(initialdata(), input$fastafile)
    
    diagnostics <- initialdata()$diagnostics
    
    fasta_length <- tryCatch({
      fasta_seq <- seqinr::read.fasta(
        input$fastafile$datapath,
        seqtype = "AA",
        whole.header = FALSE,
        seqonly = FALSE,
        as.string = TRUE
      )
      fasta_seq <- gsub(" ", "", as.character(fasta_seq))
      nchar(fasta_seq)
    }, error = function(e) {
      NA_integer_
    })
    
    missing_pct <- if (!is.na(diagnostics$total_uptake_cells) && diagnostics$total_uptake_cells > 0) {
      round(100 * diagnostics$missing_uptake_values / diagnostics$total_uptake_cells, 1)
    } else {
      NA_real_
    }
    
    fasta_ok <- if (!is.na(fasta_length) && !is.na(diagnostics$max_end)) {
      fasta_length >= diagnostics$max_end
    } else {
      NA
    }
    
    status_text <- if (isTRUE(fasta_ok)) {
      "FASTA length is compatible with the peptide residue range."
    } else if (identical(fasta_ok, FALSE)) {
      "FASTA appears shorter than the maximum peptide end position. Please check sequence numbering."
    } else {
      "FASTA compatibility could not be evaluated."
    }
    
    status_color <- if (isTRUE(fasta_ok)) {
      "#dff0d8"
    } else if (identical(fasta_ok, FALSE)) {
      "#f2dede"
    } else {
      "#fcf8e3"
    }
    
    state_tags <- lapply(diagnostics$detected_states, function(x) {
      tags$span(
        x,
        style = "display:inline-block; background:#3c8dbc; color:white; padding:3px 8px; border-radius:10px; margin-right:6px; margin-bottom:4px; font-size:12px;"
      )
    })
    
    box(
      title = "Data validation summary",
      width = 12,
      status = "primary",
      solidHeader = TRUE,
      collapsible = TRUE,
      
      fluidRow(
        column(
          3,
          tags$div(style = "font-weight:bold;", "Rows imported"),
          tags$div(style = "font-size:18px;", diagnostics$rows_imported)
        ),
        column(
          3,
          tags$div(style = "font-weight:bold;", "Rows kept"),
          tags$div(style = "font-size:18px;", diagnostics$rows_kept)
        ),
        column(
          3,
          tags$div(style = "font-weight:bold;", "Rows removed"),
          tags$div(style = "font-size:18px;", diagnostics$rows_removed)
        ),
        column(
          3,
          tags$div(style = "font-weight:bold;", "Unique peptides"),
          tags$div(style = "font-size:18px;", diagnostics$n_unique_peptides)
        )
      ),
      
      tags$hr(),
      
      fluidRow(
        column(
          4,
          tags$div(style = "font-weight:bold; margin-bottom:5px;", "Detected states"),
          tags$div(state_tags)
        ),
        column(
          4,
          tags$div(style = "font-weight:bold;", "Missing uptake values"),
          tags$div(
            style = "font-size:16px;",
            if (!is.na(missing_pct)) {
              paste0(diagnostics$missing_uptake_values, " (", missing_pct, "%)")
            } else {
              diagnostics$missing_uptake_values
            }
          )
        ),
        column(
          4,
          tags$div(style = "font-weight:bold;", "FASTA length / max peptide end"),
          tags$div(
            style = "font-size:16px;",
            paste0(fasta_length, " / ", diagnostics$max_end)
          )
        )
      ),
      
      tags$div(
        style = paste0(
          "margin-top:15px; padding:10px; border-radius:6px; background:",
          status_color,
          ";"
        ),
        tags$strong("Status: "),
        status_text
      )
    )
  })
  
  observe({
    if (length(input$datacheck) == 2) {
      showModal(modalDialog(
        title = "Please select only ONE option",
        footer = NULL,
        easyClose = TRUE
      ))
      updateCheckboxGroupInput(
        session,
        "datacheck",
        choices = c("WATERS/DynamX output file", "Custom .csv output file"),
        selected = NULL
      )
    }
  })
  
  observe({
    req(initialdata())
    HDXdata <- initialdata()$HDXdata
    states <- unique(HDXdata$State)
    updateSelectInput(session, "state1", label = "Select reference state:", choices = states, selected = states[1])
  })
  
  observe({
    req(initialdata())
    HDXdata <- initialdata()$HDXdata
    states <- unique(HDXdata$State)
    updateSelectInput(session, "state2", label = "Select state 2:", choices = states[!states == input$state1])
  })
  
  # ------------------------------------------------------------
  # Main HDX analysis
  # ------------------------------------------------------------
  variables <- reactive({
    req(initialdata(), input$state1, input$state2, input$state1 != input$state2)
    
    app_status("Running statistical analysis...")
    
    tryCatch({
      
      tp <- timepoints()
      rp <- replicates()
      st <- states()
      lt <- labelingtimepoints()
      sl <- significancelevel()
      cd <- cantdeut()
      
      sequence <- read.fasta(
        input$fastafile$datapath,
        seqtype = "AA",
        whole.header = FALSE,
        seqonly = FALSE,
        as.string = TRUE
      )
      sequence <- gsub(" ", "", sequence)
      
      if (nchar(sequence) == 0) {
        stop_user("The FASTA file could not be read correctly or is empty.")
      }
      
      withProgress(message = "Analyzing data", value = 0, {
        incProgress(1 / 10)
        
        HDXdata <- initialdata()$HDXdata
        HDXdata$State <- factor(HDXdata$State, levels = unique(HDXdata$State))
        HDXdatastates <- list()
        
        otherstates <- unique(HDXdata$State)
        otherstates <- otherstates[!otherstates == input$state1]
        otherstates <- otherstates[!otherstates == input$state2]
        
        HDXdatastates[[1]] <- filter(HDXdata, State == input$state1)
        HDXdatastates[[2]] <- filter(HDXdata, State == input$state2)
        
        if (nrow(HDXdatastates[[1]]) == 0 || nrow(HDXdatastates[[2]]) == 0) {
          stop_user("One of the selected states has no peptides after filtering.")
        }
        
        if (st > 2) {
          for (i in 3:st) {
            HDXdatastates[[i]] <- filter(HDXdata, State == otherstates[i - 2])
          }
        }
        
        data <- add_column(initialdata()$HDXdata, initialdata()$pepcharge, .after = "Sequence")
        data <- data %>% dplyr::relocate(Charge, .after = Sequence)
        TF1 <- data
        
        HDXqf <- .build_qf(TF1, replicates = rp, timepoints = tp, states = st)
        
        incProgress(2 / 10)
        
        subHDXqf <- list()
        if (st > 2) {
          subTF2 <- TF1 %>% filter(State %in% c(input$state1, input$state2))
          subHDXqf <- .build_qf(subTF2, replicates = rp, timepoints = tp, states = 2)
        }
        
        incProgress(3 / 10)
        
        heatmap_data <- t(assay(HDXqf))
        
        heatmap_min <- min(heatmap_data, na.rm = TRUE)
        heatmap_max <- max(heatmap_data, na.rm = TRUE)
        
        heatmap_breaks <- seq(
          from = heatmap_min,
          to = heatmap_max,
          length.out = 8
        )
        
        legend_midpoints <- (
          heatmap_breaks[-1] +
            heatmap_breaks[-length(heatmap_breaks)]
        ) / 2
        
        heatmap <- pheatmap(
          heatmap_data,
          cluster_rows = FALSE,
          cluster_cols = FALSE,
          color = brewer.pal(
            n = 7,
            name = "BuPu"
          ),
          breaks = heatmap_breaks,
          main = "Deuterium Incorporation Heatmap",
          fontsize = 7,
          fontsize_row = 9,
          cellheight = 15,
          legend = TRUE,
          legend_breaks = legend_midpoints,
          legend_labels = format(
            round(legend_midpoints, digits = 1),
            nsmall = 1,
            trim = TRUE
          )
        )
        
        HDXdatastates <- .add_mean_sd(
          HDXdatastates = HDXdatastates,
          timepoints = tp,
          replicates = rp,
          labelingtimepoints = lt,
          start_state = 1,
          end_state = 2
        )
        
        if (isTRUE(input$showallstates) && st > 2) {
          HDXdatastates <- .add_mean_sd(
            HDXdatastates = HDXdatastates,
            timepoints = tp,
            replicates = rp,
            labelingtimepoints = lt,
            start_state = 3,
            end_state = st
          )
        }
        
        incProgress(4 / 10)
        
        pooledSD <- .calc_pooled_sd(HDXdatastates, timepoints = tp, replicates = rp)
        SEM <- sqrt(2 * (pooledSD^2) / rp)
        threshold <- qt(p = sl / 2, df = (2 * rp) - 2, lower.tail = FALSE) * SEM
        
        parameters <- data.frame(
          PooledSD = pooledSD,
          StrdErrorMean = SEM,
          alpha = sl,
          tValUsed = qt(p = sl / 2, df = (2 * rp) - 2, lower.tail = FALSE),
          StatisticalThreshold = threshold
        )
        
        parameters[5, 1] <- "Peptides presenting protection and deprotection at different labeling times are colored yellow (Check data in HDExaminer)"
        parameters[6,1] <- "Bold numbers are the indivisual measured considered significant by the hybrid significant test"
        
        stats_out <- .compute_stats(
          HDXdatastates = HDXdatastates,
          timepoints = tp,
          replicates = rp,
          cantdeut = cd,
          labelingtimepoints = lt,
          significancelevel = sl
        )
        
        listtestresults <- stats_out$listtestresults
        clusteringresults <- stats_out$clusteringresults
        
        incProgress(5 / 10)
        
        listtestresults <- .classify_significance(
          listtestresults = listtestresults,
          timepoints = tp,
          threshold = threshold,
          significancelevel = sl
        )
        
        allvalues <- .compute_allvalues(
          listtestresults = listtestresults,
          HDXdatastates = HDXdatastates,
          timepoints = tp,
          cantdeut = cd
        )
        
        kmeansclust <- kmeans(abs(na.omit(allvalues)), 3, iter.max = 200)
        centers <- sort(kmeansclust$centers)
        
        limit1 <- -(((centers[3] - centers[2]) / 2) + centers[2])
        limit2 <- -(((centers[2] - centers[1]) / 2) + centers[1])
        limit3 <- -limit2
        limit4 <- -limit1
        
        incProgress(8 / 10)
        
        for (l in 1:nrow(HDXdatastates[[1]])) {
          for (m in 1:tp) {
            cluster_col <- (m * 3) + 3
            delta_col <- (m * 3) + 2
            p_col <- (m * 3) + 4
            
            if (is.na(clusteringresults[l, cluster_col])) {
              clusteringresults[l, cluster_col] <- 1
            } else if (clusteringresults[l, cluster_col] > limit4) {
              clusteringresults[l, cluster_col] <- 3
            } else if (clusteringresults[l, cluster_col] > limit3) {
              clusteringresults[l, cluster_col] <- 2
            } else if (clusteringresults[l, cluster_col] > limit2) {
              clusteringresults[l, cluster_col] <- 1
            } else if (clusteringresults[l, cluster_col] > limit1) {
              clusteringresults[l, cluster_col] <- 2
            } else {
              clusteringresults[l, cluster_col] <- 3
            }
            
            if (is.na(abs(clusteringresults[l, delta_col]))) {
              clusteringresults[l, cluster_col] <- 1
            } else if (abs(clusteringresults[l, delta_col]) < threshold) {
              clusteringresults[l, cluster_col] <- 1
            }
            
            if (is.na(clusteringresults[l, p_col])) {
              clusteringresults[l, cluster_col] <- 1
            } else if (-log10(clusteringresults[l, p_col]) < (-log10(sl))) {
              clusteringresults[l, cluster_col] <- 1
            }
          }
        }
        
        clustvec <- c()
        for (i in 1:nrow(clusteringresults)) {
          for (j in 1:tp) {
            delta_col <- (j * 3) + 2
            cluster_col <- (j * 3) + 3
            p_col <- (j * 3) + 4
            
            if (is.na(clusteringresults[i, delta_col])) clusteringresults[i, delta_col] <- 0
            if (is.na(clusteringresults[i, p_col])) clusteringresults[i, p_col] <- 0
            
            if (abs(clusteringresults[i, delta_col]) >= threshold && clusteringresults[i, p_col] <= sl) {
              clustvec <- append(clustvec, clusteringresults[i, cluster_col])
            } else {
              clustvec <- append(clustvec, 1)
            }
          }
          
          clusteringresults[i, (3 * tp) + 5] <- max(clustvec)
          clustvec <- c()
        }
        
        colnames(clusteringresults)[(3 * tp) + 5] <- "Highest significant cluster in peptide"
        cluster_centres <- as.numeric(
          kmeansclust$centers
        )
        cluster_order <- order(
          abs(cluster_centres)
        )
        ordered_cluster_sizes <- kmeansclust$size[
          cluster_order
        ]
        
        a <- ncol(clusteringresults)
        clusteringresults[1, a + 1] <- "Cluster sizes"
        colnames(clusteringresults)[a + 1] <- ""
        clusteringresults[2, (a + 1):(a + 3)] <- ordered_cluster_sizes
        colnames(clusteringresults)[a + 2] <- ""
        colnames(clusteringresults)[a + 3] <- ""
        clusteringresults[3, a + 1] <- "Cluster 1 (abs values)"
        clusteringresults[4, a + 1] <- "Cluster 2 (abs values)"
        clusteringresults[5, a + 1] <- "Cluster 3 (abs values)"
        clusteringresults[3, a + 2] <- paste("From", 0, "to", signif(limit3, 3))
        clusteringresults[4, a + 2] <- paste("From", signif(limit3, 3), "to", signif(limit4, 3))
        clusteringresults[5, a + 2] <- paste("From", signif(limit4, 3), "to max value")
        clusteringresults[6, a + 1] <- "k-means clustering iterations"
        clusteringresults[6, a + 2] <- kmeansclust$iter
        clusteringresults[7, a + 1] <- "Datapoints in cluster 1 are considered insignificant or negligible within your dataset"
        clusteringresults[8, a + 1] <- "Datapoints in cluster 2 are intermediate effects within your dataset"
        clusteringresults[9, a + 1] <- "Datapoints in cluster 3 are strong effects within your dataset"
        
        incProgress(9 / 10)
      })
      
      if (nchar(sequence) < max(as.numeric(HDXdatastates[[1]]$End))) {
        set_app_error(
          "Your FASTA file appears to have fewer residues than the maximum peptide end position. Please check the FASTA sequence or residue numbering.",
          status = "Input warning"
        )
      }
      
      result <- list(
        HDXdatastates = HDXdatastates,
        listtestresults = listtestresults,
        parameters = parameters,
        threshold = threshold,
        clusteringresults = clusteringresults,
        sequence = sequence,
        centers = centers,
        allvalues = allvalues,
        HDXqf = HDXqf,
        heatmap = heatmap,
        subHDXqf = subHDXqf
      )
      
      last_variables(result)
      clear_app_error()
      return(result)
      
    }, error = function(e) {
      set_app_error(
        format_user_error("Could not analyze the current inputs", e),
        status = "Analysis error"
      )
      
      last_good <- last_variables()
      if (!is.null(last_good)) {
        return(last_good)
      } else {
        return(NULL)
      }
    })
  })
  
  # ------------------------------------------------------------
  # Heatmap output and download
  # ------------------------------------------------------------
  output$heatmap <- renderPlot({
    req(variables())
    return(variables()$heatmap)
  })
  
  output$heatbutton <- downloadHandler(
    filename = function() {
      paste0("Heat map", input$heattype)
    },
    
    content = function(file) {
      req(variables()$heatmap)
      
      file_type <- tolower(input$heattype)
      
      if (file_type == ".pdf") {
        grDevices::pdf(
          file = file,
          width = 20,
          height = 12,
          onefile = TRUE
        )
        
      } else if (file_type == ".svg") {
        svglite::svglite(
          file = file,
          width = 20,
          height = 12
        )
        
      } else if (file_type == ".eps") {
        grDevices::postscript(
          file = file,
          width = 20,
          height = 12,
          horizontal = FALSE,
          onefile = FALSE,
          paper = "special"
        )
        
      } else {
        stop("Unsupported heatmap file type.")
      }
      
      grid::grid.newpage()
      grid::grid.draw(variables()$heatmap$gtable)
      
      grDevices::dev.off()
    }
  )
  
  # ------------------------------------------------------------
  # Functional fitting
  # ------------------------------------------------------------
  realfit <- reactiveVal(value = 1)
  
  observe({
    if (input$selectedeq == "equationwithoutd") {
      shinyjs::disable("d_input")
      shinyjs::enable("p_input")
      updateNumericInput(session, "d_input", value = "NULL")
      updateNumericInput(session, "p_input", value = 1)
    }
    if (input$selectedeq == "equationwithd") {
      shinyjs::enable("d_input")
      shinyjs::enable("p_input")
      updateNumericInput(session, "d_input", value = 0)
      updateNumericInput(session, "p_input", value = 1)
    }
    if (input$selectedeq == "equationwithdwithoutP") {
      shinyjs::enable("d_input")
      shinyjs::disable("p_input")
      updateNumericInput(session, "d_input", value = 0)
      updateNumericInput(session, "p_input", value = "NULL")
    }
    if (input$selectedeq == "equationwithoutdorP") {
      shinyjs::disable("d_input")
      shinyjs::disable("p_input")
      updateNumericInput(session, "d_input", value = "NULL")
      updateNumericInput(session, "p_input", value = "NULL")
    }
  })
  
  counter <- reactiveVal(value = 0)
  
  observeEvent(input$reset, {
    counter(counter() + 1)
  })
  
  event_trigger <- reactive({
    list(input$state1, input$state2)
  })
  
  observeEvent(ignoreInit = TRUE, event_trigger(), {
    click("reset")
  })
  
  fitting <- eventReactive(input$startfitting, {
    req(variables())
    
    app_status("Running kinetic fitting...")
    
    tryCatch({
      
      st <- states()
      all_peptides <- rownames(variables()$HDXqf)[[1]]
      
      if (length(all_peptides) == 0) {
        stop_user("No peptides are available for fitting.")
      }
      
      if (st > 2) {
        suball_peptides <- rownames(variables()$subHDXqf)[[1]]
      }
      
      if (input$selectedeq == "equationwithd") {
        starting_parameters <- list(a = input$a_input, b = input$b_input, d = input$d_input, p = input$p_input)
      } else if (input$selectedeq == "equationwithdwithoutP") {
        starting_parameters <- list(a = input$a_input, b = input$b_input, d = input$d_input)
      } else if (input$selectedeq == "equationwithoutd") {
        starting_parameters <- list(a = input$a_input, b = input$b_input, p = input$p_input)
      } else {
        starting_parameters <- list(b = input$b_input, a = input$a_input)
      }
      
      subresults <- list()
      
      withProgress(message = "Fitting data", min = 0, max = 1, {
        incProgress(1 / 10)
        
        results <- .fit_model(
          HDXqf = variables()$HDXqf,
          all_peptides = all_peptides,
          starting_parameters = starting_parameters,
          input = input
        )
        
        if (st > 2) {
          subresults <- .fit_model(
            HDXqf = variables()$subHDXqf,
            all_peptides = suball_peptides,
            starting_parameters = starting_parameters,
            input = input
          )
        }
        
        incProgress(6 / 10)
        
        graphics_kinetics <- hdxstats::visualise_hdx_data(results, type = "kinetics")
        graphics_forest <- if (st == 2) {
          hdxstats::visualise_hdx_data(results, type = "forest")
        } else {
          hdxstats::visualise_hdx_data(subresults, type = "forest")
        }
        
        summary <- BiocGenerics::lapply(results[["fitted_models"]]@statmodels, summary)
        
        incProgress(9 / 10)
      })
      
      shinyjs::show("fdabox")
      realfit(2)
      counter(0)
      
      result <- list(
        kinetics = graphics_kinetics,
        forest = graphics_forest,
        fittingparameters = results$functional_analysis@results,
        summary = summary,
        results = results,
        subresults = subresults
      )
      
      last_fitting(result)
      clear_app_error()
      return(result)
      
    }, error = function(e) {
      set_app_error(
        format_user_error("Could not fit the kinetic model", e),
        status = "Fitting error"
      )
      
      last_good <- last_fitting()
      if (!is.null(last_good)) {
        return(last_good)
      } else {
        return(NULL)
      }
    })
  })
  # ------------------------------------------------------------
  # Functional analysis raw results
  # ------------------------------------------------------------
  functional_raw_results <- reactive({
    req(fitting())
    
    raw_results <- fitting()$fittingparameters
    
    validate(
      need(
        !is.null(raw_results),
        "No raw functional-analysis results are available."
      )
    )
    
    raw_results <- as.data.frame(
      raw_results,
      check.names = FALSE
    )
    
    validate(
      need(
        nrow(raw_results) > 0,
        "The functional analysis did not return any results."
      )
    )
    
    # Preserve peptide identifiers currently stored as row names.
    peptide_ids <- rownames(raw_results)
    
    if (
      !is.null(peptide_ids) &&
      !identical(
        peptide_ids,
        as.character(seq_len(nrow(raw_results)))
      )
    ) {
      raw_results <- data.frame(
        Peptide = peptide_ids,
        raw_results,
        check.names = FALSE,
        row.names = NULL
      )
    }
    
    raw_results
  })
  output$functional_raw_results_table <- DT::renderDT({
    req(fitting())
    
    # Prevent old fitting results from being displayed after the
    # selected reference or comparison state has changed.
    validate(
      need(
        counter() == 0,
        paste(
          "The reference or comparison state has changed.",
          "Please refit the data to update the raw results."
        )
      )
    )
    
    raw_results <- functional_raw_results()
    
    numeric_columns <- vapply(
      raw_results,
      is.numeric,
      FUN.VALUE = logical(1)
    )
    
    table_output <- DT::datatable(
      raw_results,
      rownames = FALSE,
      filter = "top",
      extensions = "Buttons",
      class = "stripe hover compact functional-raw-table",
      selection = "single",
      
      options = list(
        dom = "Bfrtip",
        
        buttons = list(
          list(
            extend = "copy",
            text = "Copy"
          ),
          list(
            extend = "csv",
            text = "CSV",
            filename = "Kingfisher_functional_raw_results"
          ),
          list(
            extend = "excel",
            text = "Excel",
            filename = "Kingfisher_functional_raw_results"
          )
        ),
        
        paging = FALSE,
        scrollX = TRUE,
        scrollY = "600px",
        scrollCollapse = FALSE,
        deferRender = TRUE,
        autoWidth = TRUE
      )
    )
    
    # Display numerical results consistently without modifying
    # the values in the downloadable table.
    if (any(numeric_columns)) {
      table_output <- DT::formatRound(
        table_output,
        columns = names(raw_results)[numeric_columns],
        digits = 4
      )
    }
    
    table_output
  })
  # ------------------------------------------------------------
  # Statistical summary and fitted peptide outputs
  # ------------------------------------------------------------
  output$stat_summary_strip <- renderUI({
    req(variables(), input$state1, input$state2)
    
    listtestresults <- variables()$listtestresults
    threshold <- round(as.numeric(variables()$threshold), 3)
    
    sig <- as.character(listtestresults$SignificantResults)
    
    total_peptides <- nrow(listtestresults)
    n_protected <- sum(sig == "-1", na.rm = TRUE)
    n_deprotected <- sum(sig == "1", na.rm = TRUE)
    n_mixed <- sum(sig == "5", na.rm = TRUE)
    n_nochange <- sum(sig == "0", na.rm = TRUE)
    
    tagList(
      fluidRow(
        column(
          2,
          valueBox(
            value = total_peptides,
            subtitle = "Total peptides",
            icon = icon("table"),
            color = "light-blue",
            width = 12
          )
        ),
        column(
          2,
          valueBox(
            value = n_protected,
            subtitle = "Protected",
            icon = icon("shield"),
            color = "blue",
            width = 12
          )
        ),
        column(
          2,
          valueBox(
            value = n_deprotected,
            subtitle = "Deprotected",
            icon = icon("unlock"),
            color = "red",
            width = 12
          )
        ),
        column(
          2,
          valueBox(
            value = n_mixed,
            subtitle = "Mixed",
            icon = icon("shuffle"),
            color = "yellow",
            width = 12
          )
        ),
        column(
          2,
          valueBox(
            value = n_nochange,
            subtitle = "No change",
            icon = icon("minus"),
            color = "green",
            width = 12
          )
        ),
        column(
          2,
          valueBox(
            value = threshold,
            subtitle = "Threshold (Da)",
            icon = icon("sliders"),
            color = "purple",
            width = 12
          )
        )
      ),
      
      tags$div(
        style = "margin-top: -5px; margin-bottom: 12px; padding: 8px 12px; background: #f7f7f7; border-radius: 6px; font-size: 14px;",
        tags$strong("Comparison: "),
        paste0(input$state1, " vs ", input$state2)
      )
    )
  })
  
  singlefittedplot <- reactive({
    req(fitting())
    
    graphics_kinetics <- fitting()$kinetics
    graphics_forest <- fitting()$forest
    summary <- fitting()$summary
    wanted <- as.numeric(str_split(input$selpeptide2, ":")[[1]][1])
    
    null <- data.frame(coef(summary[[wanted]]$null), check.names = FALSE)
    null$variable <- substr(rownames(null), 1, 1)
    null <- null %>% select(variable, everything())
    null[, 6] <- "Null"
    colnames(null)[6] <- "State"
    
    for (i in 1:states()) {
      df <- data.frame(coef(summary[[wanted]][[i + 1]]), check.names = FALSE)
      df$variable <- substr(rownames(df), 1, 1)
      df <- df %>% select(variable, everything())
      df[, 6] <- paste0("State", i)
      colnames(df)[6] <- "State"
      null <- rbind(null, df)
    }
    
    if (is.null(graphics_forest[[wanted]])) {
      plot2 <- NULL
    } else {
      plot2 <- graphics_forest[[wanted]] +
        ggtitle(paste0("Forest plot ", input$state1, " vs. ", input$state2)) +
        theme(plot.title = element_text(hjust = 0.5))
    }
    
    return(list(plot1 = graphics_kinetics[[wanted]], plot2 = plot2, summary = null))
  })
  
  output$kineticplot <- renderPlot({
    print(singlefittedplot()$plot1)
  })
  
  output$forestplot <- renderPlot({
    test <- counter()
    text <- paste("\n Your reference/comparison states have changed. Please refit the data.\n")
    
    if (test != 0) {
      ggplot() +
        annotate("text", x = 4, y = 25, size = 7, label = text) +
        theme_void()
    } else {
      singlefittedplot()$plot2
    }
  })
  
  output$summary <- renderTable({
    singlefittedplot()$summary
  }, digits = 3)
  
  observe({
    req(fitting())
    labels <- c()
    for (i in 1:length(fitting()$kinetics)) {
      labels <- append(labels, paste0(i, ": ", fitting()$kinetics[[i]]$data$rowname[1]))
    }
    updateSelectInput(session, "selpeptide2", label = "Select peptide:", choices = labels)
  })
  
  output$kineticbutton <- downloadHandler(
    filename = function() {
      paste0("Fitted plot", input$kinetictype)
    },
    content = function(file) {
      pdf(file, width = 7, height = 7)
      print(singlefittedplot()$plot1)
      print(singlefittedplot()$plot2)
      dev.off()
    }
  )
  
  kineticdocument <- reactive({
    req(fitting())
    graphs <- list()
    a <- 1
    
    withProgress(message = "Creating document", min = 0.5, max = 1, {
      for (i in 1:length(fitting()$kinetics)) {
        graphs[[a]] <- fitting()$kinetics[[i]]
        graphs[[a + 1]] <- fitting()$forest[[i]]
        a <- a + 2
      }
      
      return(marrangeGrob(graphs, ncol = 2, nrow = 2, top = NULL, layout_matrix = matrix(1:4, 2, 2, TRUE)))
    })
  })
  
  observeEvent(input$downloadallkinetic, {
    showModal(modalDialog(
      title = "Please wait. Creating your document...",
      easyClose = FALSE,
      modalButton("Cancel"),
      downloadButton("allkineticbutton", "Download all kinetic plots"),
      footer = NULL
    ))
    
    shinyjs::disable(id = "allkineticbutton")
    a <- kineticdocument()
    shinyjs::enable(id = "allkineticbutton")
  })
  
  output$allkineticbutton <- downloadHandler(
    filename = "Allfittedplots.pdf",
    content = function(file) {
      withProgress(message = "Exporting", min = 0, max = 1, {
        ggsave(file, kineticdocument(), width = 14, height = 8)
      })
    }
  )
  
  observe({
    req(initialdata())
    updateSelectInput(
      session,
      "seltimemanhattan",
      label = "",
      choices = as.numeric(unlist(strsplit(input$labelingtimepoints, ",")))
    )
  })
  
  # ------------------------------------------------------------
  # Manhattan plot
  # ------------------------------------------------------------
  manhattan <- reactive({
    req(fitting())
    
    if (states() == 2) {
      results <- fitting()$results
      HDXqf <- variables()$HDXqf
    } else {
      results <- fitting()$subresults
      HDXqf <- variables()$subHDXqf
    }
    
    data <- add_column(initialdata()$HDXdata, initialdata()$pepcharge, .after = "Sequence")
    labelingtimes <- as.numeric(unlist(strsplit(input$labelingtimepoints, ",")))
    time <- which(labelingtimes == input$seltimemanhattan)[1]
    
    diffdata <- rowMeans(
      assay(HDXqf)[, (((replicates() * (time - 1)) + 1):(replicates() * time))],
      na.rm = TRUE
    ) - rowMeans(
      assay(HDXqf)[, (((replicates() * timepoints()) + (replicates() * (time - 1)) + 1):((replicates() * timepoints()) + (replicates() * time)))],
      na.rm = TRUE
    )
    
    out <- hdxstats::processFunctional(object = HDXqf, params = results$fitted_models)
    
    data$names <- paste0(data$Sequence, "_", data$Charge)
    data$peptide <- paste0("[", data$Start, ":", data$End, "]")
    data <- data %>% distinct(names, .keep_all = TRUE)
    
    df <- data.frame(out@results)
    df$names <- rownames(df)
    
    diffdata <- data.frame(diffdata)
    diffdata$names <- rownames(diffdata)
    diffdata <- drop_na(diffdata)
    
    signs <- inner_join(diffdata, df)
    names <- inner_join(data, df)
    all <- inner_join(signs, names)
    all$plot_effect <- dplyr::case_when(
      is.na(all$ebayes.fdr) | is.na(all$diffdata) ~ "No significant difference",
      
      all$ebayes.fdr < input$significancelevel &
        all$diffdata < 0 ~ "Deprotected",
      
      all$ebayes.fdr < input$significancelevel &
        all$diffdata > 0 ~ "Protected",
      
      TRUE ~ "No significant difference"
    )
    all <- all %>% distinct(names, .keep_all = TRUE)
    all$tooltip <- paste0(
      "Sequence: ", all$Sequence,
      "<br>Residues: ", all$Start, "-", all$End,
      "<br>Charge: ", all$Charge,
      "<br>Labelling time: ", input$seltimemanhattan, " s",
      "<br>Uptake difference: ", round(all$diffdata, 3),
      "<br>-log ebayes FDR : ", signif(-log10(all$ebayes.fdr), 3),
      "<br>Effect: ",
      dplyr::case_when(
        is.na(all$ebayes.fdr) | is.na(all$diffdata) ~ "Not available",
        
        all$ebayes.fdr < input$significancelevel &
          all$diffdata < 0 ~ "Significantly deprotected",
        
        all$ebayes.fdr < input$significancelevel &
          all$diffdata > 0 ~ "Significantly protected",
        
        TRUE ~ "No significant difference"
      )
    )
    manhplot <- ggplot(all, aes(x = 1:nrow(all), y = -log10(ebayes.fdr), color = plot_effect)) +
      suppressWarnings(
        geom_point(
          aes(text = tooltip),
          size = 2
        )
      ) +
      scale_color_manual(
        values = c(
          "Deprotected" = input$colorflex,
          "Protected" = input$colorprot,
          "No significant difference" = "gray"
        ),
        breaks = c(
          "Deprotected",
          "Protected",
          "No significant difference"
        )
      ) +
      scale_x_continuous(
        expand = c(0, 1.2),
        breaks = scales::breaks_pretty(n = 15)
        ) +
      theme_classic() +
      geom_hline(
        yintercept = -log10(input$significancelevel),
        linetype = "dashed",
        colour = "red",
        linewidth = 2
      ) +
      xlab("Peptide number") +
      ylab("-log(ebayes FDR)") +
      theme(
        axis.text.x = element_text(size = 10, angle = 90, vjust = 0.5, hjust = 1),
        panel.border = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.line = element_line(colour = "black")
      ) +
      labs(color = "Effect") +
      ggtitle(paste0("Manhattan plot ", input$state1, " vs. ", input$state2)) +
      theme(plot.title = element_text(hjust = 0.5))
    
    return(manhplot)
  })
  
  output$manhattanplot <- plotly::renderPlotly({
    test <- counter()
    
    if (test != 0) {
      message_plot <- ggplot() +
        annotate(
          "text",
          x = 4,
          y = 25,
          size = 10,
          label = paste(
            "\nYour reference/comparison states have changed.",
            "Please refit the data.\n"
          )
        ) +
        theme_void()
      
      return(
        plotly::ggplotly(message_plot)
      )
    }
    
    req(manhattan())
    manhattan_plot <- manhattan()
    
    peptide_labels <- as.character(
      manhattan_plot$data$peptide
    )
    
    plotly::ggplotly(
      manhattan_plot,
      tooltip = "text",
      source = "manhattan"
    ) %>%
      plotly::layout(
        dragmode = "zoom",
        
        margin = list(
          b = 60
        ),
        
        xaxis = list(
          title = list(text = "Peptide number"),
          showticklabels = TRUE,
          tickmode = "auto",
          tickformat = "d",
          tickangle = 0,
          tickfont = list(size = 11),
          automargin = TRUE
        )
      ) %>%
      plotly::config(
        displaylogo = FALSE,
        modeBarButtonsToRemove = c(
          "select2d",
          "lasso2d",
          "autoScale2d"
        )
      )
  })
  
  output$manhattanbutton <- downloadHandler(
    filename = function() {
      paste0("ManhattanPlot", input$seltimemanhattan, "s", input$manhattantype)
    },
    content = function(file) {
      ggsave(
        file,
        (manhattan() + ggtitle("Manhattan plot") + theme(plot.title = element_text(hjust = 0.5, size = 20))),
        height = 7,
        width = 14
      )
    }
  )
  
  observe({
    if (input$clusteringsel == TRUE) shinyjs::show("panel")
    if (input$clusteringsel == FALSE) shinyjs::hide("panel")
  })
  
  observeEvent(input$start, {
    shinyjs::show("panel2")
  })
  
  # ------------------------------------------------------------
  # Volcano plot and clustering histogram
  # ------------------------------------------------------------
  volcanoplot <- reactive({
    req(variables())
    
    threshold <- variables()$threshold
    listtestresults <- variables()$listtestresults
    clusteringresults <- variables()$clusteringresults
    
    maxvalue <- c()
    maxpvalue <- c()
    
    for (i in 1:timepoints()) {
      maxvalue <- append(maxvalue, listtestresults[, (2 * i) + 3])
      maxpvalue <- append(maxpvalue, listtestresults[, (2 * i) + 4])
    }
    
    volcanoplot <- ggplot(data = clusteringresults) +
      BiocGenerics::lapply(seq(timepoints()), function(f) {
        
        delta_vals <- as.numeric(clusteringresults[, (f * 3) + 2])
        p_vals <- as.numeric(clusteringresults[, (f * 3) + 4])
        cluster_vals <- as.numeric(clusteringresults[, (f * 3) + 3])
        
        effect_vals <- ifelse(
          is.na(delta_vals) | is.na(p_vals),
          "Missing",
          ifelse(
            delta_vals >= threshold & p_vals < significancelevel(),
            "Deprotected",
            ifelse(
              delta_vals <= -threshold & p_vals < significancelevel(),
              "Protected",
              "Not significant"
            )
          )
        )
        
        tooltip_vals <- paste0(
          "Peptide: ", listtestresults$pepnumber,
          "<br>Sequence: ", listtestresults$Sequence,
          "<br>Residues: ", listtestresults$Start, "-", listtestresults$End,
          "<br>Time: ", labelingtimepoints()[f], " s",
          "<br>ΔD: ", round(delta_vals, 3),
          "<br>p-value: ", signif(p_vals, 3),
          "<br>Class: ", effect_vals
        )
        
        peptide_vals <- suppressWarnings(
          as.numeric(listtestresults$pepnumber)
        )
        
        if (input$clusteringsel == TRUE) {
          geom_point(
            aes(
              x = clusteringresults[, (f * 3) + 2],
              y = -log10(clusteringresults[, (f * 3) + 4]),
              color = factor(clusteringresults[, (f * 3) + 3]),
              text = tooltip_vals,
              key = peptide_vals
            ),
            na.rm = TRUE
          )
        } else {
          geom_point(
            aes(
              x = clusteringresults[, (f * 3) + 2],
              y = -log10(clusteringresults[, (f * 3) + 4]),
              text = tooltip_vals,
              key = peptide_vals
            ),
            na.rm = TRUE,
            color = "black"
          )
        }
      })
    
    ymaxlim <- if (-log10(min(abs(maxpvalue), na.rm = TRUE)) <= -log10(significancelevel())) {
      -log10(significancelevel()) + 0.1
    } else {
      -log10(min(abs(maxpvalue), na.rm = TRUE))
    }
    
    volcanoplot <- volcanoplot +
      geom_segment(x = threshold, xend = 100, y = -log10(significancelevel()), yend = -log10(significancelevel()), color = "red", linewidth = 1.1, linetype = "dashed") +
      geom_segment(x = -threshold, xend = -100, y = -log10(significancelevel()), yend = -log10(significancelevel()), color = "red", linewidth = 1.1, linetype = "dashed") +
      geom_segment(x = threshold, xend = threshold, y = -log10(significancelevel()), yend = 100, color = "red", linewidth = 1.1, linetype = "dashed") +
      geom_segment(x = -threshold, xend = -threshold, y = -log10(significancelevel()), yend = 100, color = "red", linewidth = 1.1, linetype = "dashed") +
      xlab("mass difference(Da)") +
      ylab("-log(p value)") +
      xlim((0 - max(abs(maxvalue), na.rm = TRUE)), (0 + max(abs(maxvalue), na.rm = TRUE))) +
      ylim(0, ymaxlim) +
      theme_bw() +
      theme(
        axis.title = element_text(size = 12),
        panel.border = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.line = element_line(colour = "black")
      )
    
    if (input$clusteringsel == TRUE) {
      volcanoplot <- volcanoplot +
        scale_colour_manual(values = c("gray50", input$colorint, input$colorstr)) +
        theme(legend.position = "none")
    }
    
    return(volcanoplot)
  })
  
  output$volcanoplot <- renderPlotly({
    req(volcanoplot())
    
    shinyjs::runjs(
      "$('#volcano_loader').css('display', 'flex');"
    )
    
    p <- ggplotly(
      volcanoplot(),
      tooltip = "text",
      source = "volcano"
    ) %>%
      layout(
        dragmode = "zoom"
      ) %>%
      config(
        displaylogo = FALSE,
        modeBarButtonsToRemove = c(
          "select2d",
          "lasso2d",
          "autoScale2d"
        )
      )
    
    p <- plotly::event_register(
      p,
      "plotly_click"
    )
    
    p
  })
  
  observeEvent(
    input[["plotly_click-volcano"]],
    {
      click_data <- input[["plotly_click-volcano"]]
      
      # Convert Plotly JSON input into an R object
      if (is.character(click_data)) {
        click_data <- jsonlite::fromJSON(
          click_data,
          simplifyVector = TRUE
        )
      }
      
      req(!is.null(click_data$key))
      
      peptide_number <- suppressWarnings(
        as.numeric(click_data$key[1])
      )
      
      req(!is.na(peptide_number))
      
      open_uptake_peptide(peptide_number)
    },
    ignoreInit = TRUE
  )
  
  output$binsize <- renderUI({
    req(input$clusteringsel == TRUE)
    selectInput(inputId = "selbinsize", label = "Select number of bins:", c("little", "few", "many"), selected = "little")
  })
  
  histogram <- reactive({
    req(input$selbinsize)
    
    centers <- variables()$centers
    allvalues <- variables()$allvalues
    
    limit1 <- -(((centers[3] - centers[2]) / 2) + centers[2])
    limit2 <- -(((centers[2] - centers[1]) / 2) + centers[1])
    limit3 <- -limit2
    limit4 <- -limit1
    
    bins_n <- switch(input$selbinsize, little = 15L, few = 50L, many = 100L)
    bins <- seq(min(allvalues), max(allvalues), length.out = bins_n)
    
    hist <- ggplot(allvalues, aes(x = allvalues)) +
      geom_histogram(data = subset(allvalues, allvalues <= limit1), color = "black", fill = input$colorstr, breaks = bins) +
      geom_histogram(data = subset(allvalues, allvalues <= limit2 & allvalues > limit1), color = "black", fill = input$colorint, breaks = bins) +
      geom_histogram(data = subset(allvalues, allvalues <= limit3 & allvalues > limit2), color = "black", fill = "gray50", breaks = bins) +
      geom_histogram(data = subset(allvalues, allvalues <= limit4 & allvalues > limit3), color = "black", fill = input$colorint, breaks = bins) +
      geom_histogram(data = subset(allvalues, allvalues > limit4), color = "black", fill = input$colorstr, breaks = bins) +
      geom_vline(aes(xintercept = limit1), color = "red", linetype = "dashed") +
      geom_vline(aes(xintercept = limit2), color = "red", linetype = "dashed") +
      geom_vline(aes(xintercept = limit3), color = "red", linetype = "dashed") +
      geom_vline(aes(xintercept = limit4), color = "red", linetype = "dashed") +
      theme_bw() +
      xlab("normalized mass difference(Da)") +
      ylab("frequency")
    
    return(hist)
  })
  
  output$volcanotext <- renderUI({
    req(volcanoplot())
    tagList(
      tags$iframe(
        id = "volcano_iframe",
        src = "./volcano.html",
        width = "100%",
        height = "100px",
        frameborder = 0,
        scrolling = "no",
        align = "center",
        onload = "this.style.height = this.contentWindow.document.body.scrollHeight + 'px';"
      )
    )
  })
  
  output$histogramclustplot <- renderPlot({
    req(input$clusteringsel)
    if (input$clusteringsel == TRUE) print(histogram())
  })
  
  output$volcanotype <- renderUI({
    req(volcanoplot())
    selectInput("volcanotypes", label = NULL, choices = c(".pdf", ".svg", ".eps"), selected = ".pdf")
  })
  
  output$volcanodownload <- renderUI({
    req(volcanoplot())
    downloadButton("volcanobutton", "Download Volcano plot")
  })
  
  output$histdownload <- renderUI({
    req(histogram())
    req(input$clusteringsel == TRUE)
    downloadButton("histbutton", "Download Histogram")
  })
  
  output$histbutton <- downloadHandler(
    filename = function() {
      paste0("Histogram", input$volcanotypes)
    },
    content = function(file) {
      ggsave(
        file,
        histogram() + ggtitle("Histogram of normalized differences") +
          theme(plot.title = element_text(hjust = 0.5, size = 20))
      )
    }
  )
  
  output$volcanobutton <- downloadHandler(
    filename = function() {
      paste0("VolcanoPlot", input$volcanotypes)
    },
    content = function(file) {
      ggsave(
        file,
        volcanoplot() + ggtitle("Hybrid significance test") +
          theme(plot.title = element_text(hjust = 0.5, size = 20))
      )
    }
  )
  
  # ------------------------------------------------------------
  # Global Woods plot
  # ------------------------------------------------------------
  woods_zoom <- reactiveValues(x = NULL, y = NULL)
  
  woodsplots <- reactive({  # calculation of global woods plot
    
    req(variables())
    
    listtestresults <- variables()$listtestresults
    sequence <- variables()$sequence
    
    listtestresults$SignificantResults <- as.numeric(listtestresults$SignificantResults)
    listtestresults$Start <- as.numeric(listtestresults$Start)
    listtestresults$End <- as.numeric(listtestresults$End)
    listtestresults$pepnumber <- as.numeric(listtestresults$pepnumber)
    
    colors <- c("0" = "gray43", "-1" = input$colorprot, "1" = input$colorflex, "5" = "yellow")
    
    p <- ggplot() +
      geom_rect(
        data = listtestresults,
        color = "black",
        linewidth = 0.1,
        mapping = aes(
          xmin = pepnumber - 0.40,
          xmax = pepnumber + 0.40,
          ymin = Start,
          ymax = End,
          fill = factor(SignificantResults)
        )
      ) +
      scale_fill_manual(values = colors, guide = "none") +
      scale_x_continuous(
        expand = c(0, 2),
        breaks = seq(0, 1000, by = 20)
      ) +
      theme_bw() +
      labs(x = "Peptide number", y = "Protein residue") +
      theme(
        legend.position = "",
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank()
      ) +
      scale_y_continuous(
        expand = c(0, 2),
        breaks = seq(0, 1000, by = 20),
        limits = c(0, nchar(sequence) + 5)
      )
    
    return(p)
  })
  
  output$globwoodsplot <- renderPlotly({
    req(variables())
    
    shinyjs::runjs(
      "$('#global_woods_loader').css('display', 'flex');"
    )
    
    df <- as.data.frame(variables()$listtestresults, stringsAsFactors = FALSE)
    sequence <- as.character(variables()$sequence)
    
    required_cols <- c("pepnumber", "Start", "End", "Sequence", "SignificantResults")
    validate(
      need(
        all(required_cols %in% colnames(df)),
        paste("Global Woods plot is missing required columns:",
              paste(setdiff(required_cols, colnames(df)), collapse = ", "))
      )
    )
    
    df$pepnumber <- suppressWarnings(as.numeric(df$pepnumber))
    df$Start <- suppressWarnings(as.numeric(df$Start))
    df$End <- suppressWarnings(as.numeric(df$End))
    df$SignificantResults <- as.character(df$SignificantResults)
    
    df <- df[!is.na(df$pepnumber) & !is.na(df$Start) & !is.na(df$End), , drop = FALSE]
    
    validate(
      need(nrow(df) > 0, "No valid peptide rectangles available for the Global Woods plot.")
    )
    
    color_map <- c(
      "0"  = to_hex_color("gray43"),
      "-1" = to_hex_color(input$colorprot),
      "1"  = to_hex_color(input$colorflex),
      "5"  = to_hex_color("yellow")
    )
    
    p <- plotly::plot_ly(
      source = "global_woods"
    )
    
    for (i in seq_len(nrow(df))) {
      sig_i <- df$SignificantResults[i]
      if (!(sig_i %in% names(color_map))) sig_i <- "0"
      
      fill_col <- color_map[[sig_i]]
      
      hover_txt <- paste0(
        "Peptide: ", df$pepnumber[i],
        "<br>Sequence: ", df$Sequence[i],
        "<br>Residues: ", df$Start[i], "-", df$End[i]
      )
      
      p <- p %>%
        plotly::add_trace(
          x = c(
            df$pepnumber[i] - 0.40,
            df$pepnumber[i] + 0.40,
            df$pepnumber[i] + 0.40,
            df$pepnumber[i] - 0.40,
            df$pepnumber[i] - 0.40
          ),
          y = c(
            df$Start[i],
            df$Start[i],
            df$End[i],
            df$End[i],
            df$Start[i]
          ),
          type = "scatter",
          mode = "lines",
          fill = "toself",
          fillcolor = fill_col,
          line = list(color = "black", width = 0.5),
          text = hover_txt,
          customdata = rep(df$pepnumber[i], 5),
          hoverinfo = "text",
          hoveron = "fills",
          showlegend = FALSE
        )
      p <- p %>%
        plotly::add_markers(
          x = df$pepnumber[i],
          y = mean(c(df$Start[i], df$End[i])),
          customdata = df$pepnumber[i],
          text = hover_txt,
          hoverinfo = "text",
          marker = list(
            size = 18,
            color = fill_col,
            opacity = 0.01,
            line = list(
              color = "rgba(0,0,0,0)",
              width = 0
            )
          ),
          hoverlabel = list(
            bgcolor = fill_col,
            bordercolor = "black",
            font = list(
              color = if (sig_i == "5") "black" else "white"
            )
          ),
          showlegend = FALSE,
          inherit = FALSE
        )
      
    }
    
    p <- p %>%
      plotly::layout(
        showlegend = FALSE,
        hovermode = "closest",
        dragmode = "zoom",
        margin = list(l = 60, r = 20, t = 20, b = 50),
        xaxis = list(
          title = list(text="Peptide number",
                       font = list(size = 20)),
          ticks = "outside",
          tickfont = list(size = 20),
          showgrid = FALSE,
          zeroline = FALSE,
          showline = TRUE,
          linecolor = "black",
          linewidth = 2,
          range = c(min(df$pepnumber, na.rm = TRUE) - 1, max(df$pepnumber, na.rm = TRUE) + 1)
        ),
        yaxis = list(
          title = list(text="Protein residue",
                       font = list(size = 20)),
          ticks = "outside",
          tickfont = list(size = 20),
          showgrid = FALSE,
          zeroline = FALSE,
          showline = TRUE,
          linecolor = "black",
          linewidth = 2,
          range = c(0, nchar(sequence) + 5)
        )
      ) %>%
      plotly::config(
        displaylogo = FALSE,
        modeBarButtonsToRemove = c("select2d", "lasso2d", "autoScale2d")
      )
    
    p <- plotly::event_register(
      p,
      "plotly_click"
    )
    
    p
  })
  
  observeEvent(
    input[["plotly_click-global_woods"]],
    {
      click_data <- input[["plotly_click-global_woods"]]
      
      if (is.character(click_data)) {
        click_data <- jsonlite::fromJSON(
          click_data,
          simplifyVector = TRUE
        )
      }
      
      req(!is.null(click_data$customdata))
      
      peptide_number <- suppressWarnings(
        as.numeric(click_data$customdata[1])
      )
      
      req(!is.na(peptide_number))
      
      open_uptake_peptide(peptide_number)
    },
    ignoreInit = TRUE
  )
  
  output$globwoodstype <- renderUI({
    req(woodsplots())
    selectInput("woodstypes", label = NULL, choices = c(".pdf", ".svg", ".eps"), selected = ".pdf")
  })
  
  output$woodsplottext <- renderUI({
    req(woodsplots())
    tags$iframe(
      id = "woods_iframe",
      src = "./woodstext.html",
      width = "100%",
      height = "100px",
      frameborder = 0,
      scrolling = "no",
      align = "center",
      onload = "this.style.height = (this.contentWindow.document.body.scrollHeight + 20) + 'px';"
    )
  })
  
  output$globwoodsdownload <- renderUI({
    req(woodsplots())
    downloadButton("woodsbutton", "Download")
  })
  
  output$woodsbutton <- downloadHandler(
    filename = function() {
      paste0("Global woods plots", input$woodstypes)
    },
    content = function(file) {
      ggsave(file, woodsplots() + ggtitle("Global woods plot") + theme(plot.title = element_text(hjust = 0.5, size = 20)))
    }
  )
  
  observe({
    req(
      input$hdexaminerfile,
      input$fastafile,
      input$timepoints,
      input$replicates,
      input$states,
      input$significancelevel,
      input$labelingtimepoints
    )
    
    updateSelectInput(session, "timepoint", label = "Select labeling time:", choices = labelingtimepoints())
  })
  
  # ------------------------------------------------------------
  # Woods plots by labeling time
  # ------------------------------------------------------------
  woodsbytimepoint <- reactive({ # wood's plots by time point
    req(variables())
    
    listtestresults <- variables()$listtestresults
    HDXdatastates <- variables()$HDXdatastates
    threshold <- variables()$threshold
    
    plotsbytimepoint <- list()
    
    listtestresults$Start <- as.numeric(HDXdatastates[[1]]$Start)
    listtestresults$End <- as.numeric(HDXdatastates[[1]]$End)
    
    maxvalue2 <- c()
    for (b in 1:timepoints()) {
      maxvalue2 <- append(maxvalue2, listtestresults[, (b * 2) + 3])
    }
    maxvalue2 <- as.numeric(maxvalue2)
    
    for (a in 1:timepoints()) {
      
      delta_values <- as.numeric(listtestresults[, (2 * a) + 3])
      p_values <- as.numeric(listtestresults[, (2 * a) + 4])
      
      color1 <- c()
      for (i in 1:nrow(listtestresults)) {
        if (is.na(delta_values[i]) || is.na(p_values[i])) {
          color1 <- append(color1, 0)
        } else if ((delta_values[i] >= threshold) && (p_values[i] < significancelevel())) {
          color1 <- append(color1, 1)
        } else if ((delta_values[i] <= -threshold) && (p_values[i] < significancelevel())) {
          color1 <- append(color1, -1)
        } else {
          color1 <- append(color1, 0)
        }
      }
      
      color1 <- as.character(color1)
      
      plotdata <- data.frame(
        pepnumber = suppressWarnings(
          as.numeric(listtestresults$pepnumber)
        ),
        Start = listtestresults$Start,
        End = listtestresults$End,
        delta = delta_values,
        ymin = delta_values - 0.05,
        ymax = delta_values + 0.05,
        color1 = color1,
        Sequence = listtestresults$Sequence
      )
      
      plotdata$tooltip <- paste0(
        "Peptide: ", plotdata$pepnumber,
        "<br>Sequence: ", plotdata$Sequence,
        "<br>Residues: ", plotdata$Start, "-", plotdata$End,
        "<br>ΔHX: ", round(plotdata$delta, 3),
        "<br>Time: ", labelingtimepoints()[a], " s"
      )
      
      plotsbytimepoint[[a]] <- ggplot(plotdata) +
        geom_rect(
          aes(
            xmin = Start,
            xmax = End,
            ymin = ymin,
            ymax = ymax,
            fill = color1,
            text = tooltip,
            key = pepnumber
          ),
          color = "black",
          linewidth = 0.15,
          na.rm = TRUE
        ) +
        scale_x_continuous(expand = c(0, 2), breaks = seq(-1000, 1000, by = 35)) +
        scale_y_continuous(breaks = seq(-1000, 1000, by = 0.5)) +
        theme_bw() +
        ylim(
          -max(abs(maxvalue2), na.rm = TRUE) - 0.05,
          max(abs(maxvalue2), na.rm = TRUE) + 0.05
        ) +
        labs(
          x = "Residue",
          y = paste("delta HX (Da) ", labelingtimepoints()[a], "s", sep = "")
        ) +
        geom_hline(yintercept = threshold, color = "red", linewidth = 1.0, linetype = "dashed") +
        geom_hline(yintercept = -threshold, color = "red", linewidth = 1.0, linetype = "dashed") +
        theme(
          legend.position = "",
          panel.grid.major = element_blank()
        ) +
        scale_fill_manual(values = c("0" = "gray43", "-1" = input$colorprot, "1" = input$colorflex))
    }
    return(plotsbytimepoint)
  })
  
  output$woodsbytimepointplot <- renderPlotly({
    req(woodsbytimepoint(), input$timepoint)
    
    shinyjs::runjs(
      "$('#woods_timepoint_loader').css('display', 'flex');"
    )
    
    wanted <- as.numeric(input$timepoint)
    number <- match(wanted, labelingtimepoints())
    
    validate(
      need(!is.na(number), "Selected labeling time not found.")
    )
    
    plots <- woodsbytimepoint()
    p <- plotly::ggplotly(
      plots[[number]],
      tooltip = "text",
      source = "woods_timepoint"
    )
    
    for (i in seq_along(p$x$data)) {
      p$x$data[[i]]$showlegend <- FALSE
    }
    
    p <- p %>%
      plotly::layout(
        showlegend = FALSE,
        dragmode = "zoom",
        margin = list(l = 60, r = 20, t = 20, b = 60),
        xaxis = list(
          ticks = "outside",
          showgrid = FALSE,
          zeroline = FALSE,
          showline = TRUE,
          linecolor = "black",
          linewidth = 1
        ),
        yaxis = list(
          ticks = "outside",
          showgrid = FALSE,
          zeroline = FALSE,
          showline = TRUE,
          linecolor = "black",
          linewidth = 1
        )
      ) %>%
      plotly::config(
        displaylogo = FALSE,
        modeBarButtonsToRemove = c("select2d", "lasso2d", "autoScale2d")
      )
    
    p <- plotly::event_register(
      p,
      "plotly_click"
    )
    
    p
  })
  
  observeEvent(
    input[["plotly_click-woods_timepoint"]],
    {
      click_data <- input[["plotly_click-woods_timepoint"]]
      
      if (is.character(click_data)) {
        click_data <- jsonlite::fromJSON(
          click_data,
          simplifyVector = TRUE
        )
      }
      
      req(!is.null(click_data$key))
      
      peptide_number <- suppressWarnings(
        as.numeric(click_data$key[1])
      )
      
      req(!is.na(peptide_number))
      
      open_uptake_peptide(peptide_number)
    },
    ignoreInit = TRUE
  )
  
  output$woodsbytimepointtype <- renderUI({
    req(woodsbytimepoint())
    selectInput("woodsbytimepointtypes", label = NULL, choices = c(".pdf", ".svg", ".eps"), selected = ".pdf")
  })
  
  output$woodsplotbytimetext <- renderUI({
    req(woodsbytimepoint())
    tags$iframe(
      id = "woodsbytime_iframe",
      src = "./woodsbytimetext.html",
      width = "100%",
      height = "100px",
      frameborder = 0,
      scrolling = "no",
      align = "center",
      onload = "
      var iframe = this;
      setTimeout(function() {
        iframe.style.height = (iframe.contentWindow.document.body.scrollHeight + 30) + 'px';
      }, 100);
    "
    )
  })
  
  output$woodsbytimepointdownload <- renderUI({
    req(woodsbytimepoint())
    downloadButton("woodsbytimepointbutton", "Download all")
  })
  
  output$woodsbytimepointbutton <- downloadHandler(
    filename = function() {
      paste0("Woodsplot by timepoint", input$woodsbytimepointtypes)
    },
    content = function(file) {
      ggsave(file, marrangeGrob(woodsbytimepoint(), nrow = timepoints(), ncol = 1, top = "Woods-plot by timepoint"), width = 8.5, height = 11)
    }
  )
  
  # ------------------------------------------------------------
  # Digestion efficiency
  # ------------------------------------------------------------
  digestion <- reactive({
    req(variables())
    
    HDXdatastates <- variables()$HDXdatastates
    sequence <- variables()$sequence
    
    coverage <- as.character(sequence)
    
    for (i in 1:2) {
      HDXdatastates[[i]]$Start <- as.numeric(HDXdatastates[[i]]$Start)
      HDXdatastates[[i]]$End <- as.numeric(HDXdatastates[[i]]$End)
    }
    
    for (i in 1:nrow(HDXdatastates[[1]])) {
      substr(
        coverage,
        HDXdatastates[[1]][i, 3],
        HDXdatastates[[1]][i, 4]
      ) <- strrep(
        "Z",
        HDXdatastates[[1]][i, 4] - HDXdatastates[[1]][i, 3] + 1
      )
    }
    
    digestion <- data.frame()
    digestion[1, 1] <- nrow(HDXdatastates[[1]])
    digestion[1, 2] <- signif((str_count(coverage, "Z") / str_length(coverage)) * 100, 4)
    digestion[1, 3] <- signif(mean(HDXdatastates[[1]]$End - HDXdatastates[[1]]$Start), 4)
    
    redundancy <- rep(0, str_length(sequence))
    for (i in 1:nrow(HDXdatastates[[1]])) {
      for (j in HDXdatastates[[1]][i, 3]:HDXdatastates[[1]][i, 4]) {
        redundancy[j] <- redundancy[j] + 1
      }
    }
    
    digestion[1, 4] <- signif(mean(redundancy), 4)
    names(digestion) <- c("Number of peptides", "% coverage", "Avg peptide length", "Redundancy")
    
    avglength <- ggplot(data = HDXdatastates[[1]], aes(x = End - Start)) +
      geom_histogram(binwidth = 1, color = "black", fill = "gray") +
      theme_bw() +
      xlab("Peptide length") +
      ylab("frequency") +
      geom_vline(
        aes(xintercept = mean(HDXdatastates[[1]]$End - HDXdatastates[[1]]$Start)),
        color = "red",
        linewidth = 1.5,
        linetype = "dashed"
      )
    
    efftable <- gridExtra::tableGrob(digestion, rows = NULL)
    
    download_plot <- gridExtra::arrangeGrob(
      avglength,
      efftable,
      ncol = 1,
      heights = c(3, 1),
      top = NULL
    )
    
    return(list(
      plot = avglength,              # used in the UI
      digestion = digestion,         # used in the summary panel
      download_plot = download_plot  # used in the download
    ))
  })
  
  
  output$digestionplot <- renderPlot({
    req(digestion())
    print(digestion()$plot)
  })
  
  output$digestion_summary_panel <- renderUI({
    req(digestion())
    
    dg <- digestion()$digestion
    
    metric_box <- function(title, value, bg = "#f7f7f7") {
      div(
        style = paste0(
          "background:", bg, ";",
          "border:1px solid #dddddd;",
          "border-radius:10px;",
          "padding:14px 16px;",
          "text-align:center;",
          "height:100%;"
        ),
        tags$div(
          style = "font-size:13px; color:#666; margin-bottom:6px; font-weight:600;",
          title
        ),
        tags$div(
          style = "font-size:24px; font-weight:700; color:#222;",
          value
        )
      )
    }
    
    div(
      class = "instruction-card",
      h4("Digestion summary", style = "text-align:center; margin-top:0;"),
      tags$p(
        class = "small-note",
        style = "text-align:center;",
        "Quick overview of the digestion quality metrics for the current dataset."
      ),
      
      fluidRow(
        column(
          3,
          metric_box("Number of peptides", dg[1, "Number of peptides"], "#eef3f8")
        ),
        column(
          3,
          metric_box("% coverage", paste0(dg[1, "% coverage"], "%"), "#eef8ee")
        ),
        column(
          3,
          metric_box("Avg peptide length", dg[1, "Avg peptide length"], "#fff8e8")
        ),
        column(
          3,
          metric_box("Redundancy", dg[1, "Redundancy"], "#f7eef8")
        )
      )
    )
  })
  outputOptions(output, "digestionplot", suspendWhenHidden = FALSE)
  
  output$digestiontype <- renderUI({
    req(digestion())
    selectInput("digestiontypes", label = NULL, choices = c(".pdf", ".svg", ".eps"), selected = ".pdf")
  })
  
  output$digestiondownload <- renderUI({
    req(digestion())
    downloadButton("digestionbutton", "Download")
  })
  
  output$digestionbutton <- downloadHandler(
    filename = function() {
      paste0("Digestion", input$digestiontypes)
    },
    content = function(file) {
      ggsave(
        file,
        plot = digestion()$download_plot,
        height = 8,
        width = 7
      )
    }
  )
  
  
  output$digestiontext <- renderUI({
    req(digestion())
    tags$iframe(src = "./digestiontext.html", width = "100%", height = "310px", frameborder = 0, scrolling = "auto", align = "center")
  })
  
  # ------------------------------------------------------------
  # Peptide maps
  # ------------------------------------------------------------
  peptidemap <- reactive({
    req(variables())
    req(digestion())
    
    digestion <- digestion()$digestion
    shinyjs::show("pep2")
    
    HDXdatastates <- variables()$HDXdatastates
    sequence <- paste0(as.character(variables()$sequence), collapse = "")
    sequence <- gsub("\\s+", "", sequence)
    
    sequence_length <- stringr::str_length(sequence)
    features <- structural_features()
    if (nrow(features) > 0) {
      
      features$Start <- suppressWarnings(
        as.numeric(features$Start)
      )
      
      features$End <- suppressWarnings(
        as.numeric(features$End)
      )
      
      features <- features[
        !is.na(features$Start) &
          !is.na(features$End) &
          features$Start >= 1 &
          features$End >= features$Start &
          features$Start <= sequence_length &
          features$End <= sequence_length,
        ,
        drop = FALSE
      ]
    }
    
    HDXdatastates[[1]] <- HDXdatastates[[1]][, -1]
    pepmap <- HDXdatastates[[1]][, 1:3]
    
    pepmap[, 1] <- suppressWarnings(as.numeric(pepmap[, 1]))
    pepmap[, 2] <- suppressWarnings(as.numeric(pepmap[, 2]))
    pepmap[, 3] <- suppressWarnings(as.numeric(pepmap[, 3]))
    
    # Identify peptides with valid coordinates within the FASTA sequence
    valid_peptides <- (
      !is.na(pepmap[, 2]) &
        !is.na(pepmap[, 3]) &
        pepmap[, 2] >= 1 &
        pepmap[, 3] >= pepmap[, 2] &
        pepmap[, 2] <= sequence_length &
        pepmap[, 3] <= sequence_length
    )
    
    n_excluded_peptides <- sum(!valid_peptides)
    
    # Keep the excluded peptide information for the notification
    excluded_peptides <- pepmap[!valid_peptides, , drop = FALSE]
    
    if (n_excluded_peptides > 0) {
      
      excluded_ranges <- paste0(
        excluded_peptides[, 2],
        "-",
        excluded_peptides[, 3],
        collapse = ", "
      )
      
      showNotification(
        tags$div(
          tags$b(
            paste0(
              n_excluded_peptides,
              ifelse(
                n_excluded_peptides == 1,
                " peptide was excluded from the peptide map.",
                " peptides were excluded from the peptide map."
              )
            )
          ),
          tags$br(),
          paste0(
            "The uploaded FASTA contains ",
            sequence_length,
            " residues, but the following experimental peptide coordinates ",
            "fall partially or completely outside this range: ",
            excluded_ranges,
            "."
          )
        ),
        id = "peptide_map_fasta_warning",
        type = "warning",
        duration = 12,
        closeButton = TRUE
      )
      
    } else {
      removeNotification("peptide_map_fasta_warning")
    }
    
    # Ignore peptides that fall partially or completely outside the FASTA
    pepmap <- pepmap[valid_peptides, , drop = FALSE]
    
    validate(
      need(
        nrow(pepmap) > 0,
        paste0(
          "The peptide map cannot be generated because none of the ",
          "experimental peptides fall within the uploaded FASTA sequence."
        )
      )
    )
    
    pepmap[, 4] <- rep(1, nrow(pepmap))
    
    # Match each retained peptide to its statistical classification
    statistical_results <- variables()$listtestresults
    
    statistical_class <- statistical_results$SignificantResults[
      match(
        pepmap[, 1],
        suppressWarnings(as.numeric(statistical_results$pepnumber))
      )
    ]
    
    # Use statistical colours only when Statistics is selected
    if (tolower(input$colorpep) == "statistical differences") {
      pepmap$plot_color <- dplyr::case_when(
        statistical_class == -1 ~ input$colorprot,
        statistical_class == 1  ~ input$colorflex,
        statistical_class == 5  ~ "yellow",
        TRUE                    ~ "gray43"
      )
    } else {
      pepmap$plot_color <- input$colorpep
    }
    
    height <- list()
    height[[1]] <- rep(0, sequence_length)
    
    for (b in seq_len(nrow(pepmap))) {
      c <- 1
      if (all(height[[c]][pepmap[b, 2]:pepmap[b, 3]] == 0)) {
        pepmap[b, 4] <- c
        height[[c]][pepmap[b, 2]:pepmap[b, 3]] <- rep(1, pepmap[b, 3] - pepmap[b, 2] + 1)
      } else {
        while (is.element(1, height[[c]][pepmap[b, 2]:pepmap[b, 3]])) {
          c <- c + 1
          
          if ((c - 1) == length(height)) {
            height[[c]] <- rep(0, str_length(sequence))
          }
          
          if (all(height[[c]][pepmap[b, 2]:pepmap[b, 3]] == 0)) {
            pepmap[b, 4] <- c
            height[[c]][pepmap[b, 2]:pepmap[b, 3]] <- rep(1, pepmap[b, 3] - pepmap[b, 2] + 1)
            break
          }
        }
      }
    }
    
    # ------------------------------------------------------------
    # Position structural annotations above the peptide rectangles
    # ------------------------------------------------------------
    
    maximum_peptide_row <- max(
      suppressWarnings(
        as.numeric(pepmap[, 4])
      ),
      na.rm = TRUE
    )
    
    # Separation between the highest peptide row and structural features
    feature_gap <- 3
    
    secondary_structure_y <- (
      maximum_peptide_row + feature_gap
    )
    
    binding_feature_y <- (
      secondary_structure_y + 2
    )
    
    # Structural tracks used across the complete map
    occupied_feature_tracks <- numeric(0)
    
    if (nrow(features) > 0) {
      
      # Put every structural feature on the same track
      features$Track <- secondary_structure_y
      
      features$Ymin <- features$Track - 0.95
      features$Ymax <- features$Track + 0.95
      
      # Only one connector line is needed
      occupied_feature_tracks <- secondary_structure_y
      
      plot_y_max <- max(
        features$Ymax,
        maximum_peptide_row + 0.5,
        na.rm = TRUE
      ) + 0.8
      
    } else {
      
      occupied_feature_tracks <- numeric(0)
      
      plot_y_max <- maximum_peptide_row + 1
    }
    
    # ------------------------------------------------------------
    # Calculate coverage using only retained peptides
    # ------------------------------------------------------------
    
    covered_residues <- rep(
      FALSE,
      sequence_length
    )
    
    for (b in seq_len(nrow(pepmap))) {
      
      covered_residues[
        pepmap[b, 2]:pepmap[b, 3]
      ] <- TRUE
    }
    
    filtered_coverage <- round(
      100 * sum(covered_residues) / sequence_length,
      digits = 2
    )
    
    filtered_peptide_count <- nrow(
      pepmap
    )
    
    # ------------------------------------------------------------
    # Sequence letters and residue-number labels
    # ------------------------------------------------------------
    
    residue_number_positions <- unique(
      c(
        1,
        seq(
          from = 25,
          to = sequence_length,
          by = 25
        )
      )
    )
    
    labels <- data.frame(
      x = c(
        seq_len(sequence_length),
        residue_number_positions
      ),
      
      label = c(
        format(
          s2c(sequence),
          length.out = sequence_length
        ),
        
        paste0(
          "\n",
          residue_number_positions
        )
      ),
      
      stringsAsFactors = FALSE
    )
    
    # ------------------------------------------------------------
    # Create detailed 100-residue peptide-map sections
    # ------------------------------------------------------------
    
    plots <- list()
    
    number_of_sections <- ceiling(
      sequence_length / 100
    )
    
    for (d in seq_len(number_of_sections)) {
      
      section_start <- (
        (d - 1) * 100
      ) + 1
      
      # Final real residue within the current section
      section_sequence_end <- min(
        d * 100,
        sequence_length
      )
      
      # Every panel retains a fixed 100-residue display width
      section_display_end <- (
        section_start + 99
      )
      
      # ----------------------------------------------------------
      # Select and clip peptides crossing section boundaries
      # ----------------------------------------------------------
      
      section_peptides <- pepmap[
        pepmap$End >= section_start &
          pepmap$Start <= section_sequence_end,
        ,
        drop = FALSE
      ]
      
      section_peptides$PlotStart <- pmax(
        section_peptides$Start,
        section_start
      )
      
      section_peptides$PlotEnd <- pmin(
        section_peptides$End,
        section_sequence_end
      )
      
      # Preserve the row assigned before dividing into sections
      section_peptides$PlotRow <- suppressWarnings(
        as.numeric(
          section_peptides[[4]]
        )
      )
      
      # ----------------------------------------------------------
      # Base peptide rectangles
      # ----------------------------------------------------------
      
      section_plot <- ggplot(
        data = section_peptides
      ) +
        
        geom_rect(
          aes(
            xmin = PlotStart,
            xmax = PlotEnd,
            ymin = PlotRow - 0.5,
            ymax = PlotRow + 0.5,
            fill = plot_color
          ),
          colour = "black",
          linewidth = 0.07
        ) +
        
        scale_fill_identity() +
        
        theme(
          axis.text.y = element_blank(),
          axis.ticks.y = element_blank(),
          axis.line.y = element_blank(),
          
          axis.text = element_text(
            size = 8
          ),
          
          panel.background = element_rect(
            fill = "white",
            colour = "white"
          ),
          
          panel.grid.major = element_blank(),
          panel.grid.minor = element_blank(),
          
          axis.line.x = element_line(
            colour = "black",
            linewidth = 0.5
          ),
          
          axis.line.x.top = element_line(
            colour = "black",
            linewidth = 0.5
          ),
          
          axis.ticks.x = element_line(
            colour = "black",
            linewidth = 0.5
          ),
          
          axis.text.x.top = element_text(
            face = "bold"
          )
        )
      
      # ----------------------------------------------------------
      # Structural-feature connector lines
      # ----------------------------------------------------------
      
      if (length(occupied_feature_tracks) > 0) {
        
        for (track_y in occupied_feature_tracks) {
          
          section_plot <- section_plot +
            
            annotate(
              geom = "segment",
              x = section_start,
              xend = section_sequence_end,
              y = track_y,
              yend = track_y,
              colour = "black",
              linewidth = 0.3
            )
        }
      }
      
      # ----------------------------------------------------------
      # Structural-feature rectangles and labels
      # ----------------------------------------------------------
      
      if (nrow(features) > 0) {
        
        section_features <- features[
          features$End >= section_start &
            features$Start <= section_sequence_end,
          ,
          drop = FALSE
        ]
        
        if (nrow(section_features) > 0) {
          
          # Clip each structural feature at the section boundaries
          section_features$PlotStart <- pmax(
            section_features$Start,
            section_start
          )
          
          section_features$PlotEnd <- pmin(
            section_features$End,
            section_sequence_end
          )
          
          # Midpoint of the complete, unclipped feature
          section_features$FeatureMidpoint <- (
            section_features$Start +
              section_features$End
          ) / 2
          
          # Draw every visible portion of the feature
          section_plot <- section_plot +
            
            geom_rect(
              data = section_features,
              
              mapping = aes(
                xmin = PlotStart,
                xmax = PlotEnd,
                ymin = Ymin,
                ymax = Ymax,
                fill = Colour
              ),
              
              inherit.aes = FALSE,
              colour = "black",
              linewidth = 0.5,
              alpha = 0.9
            )
          
          # Show each label only once, in the panel containing
          # the midpoint of the complete structural feature
          section_feature_labels <- section_features[
            section_features$FeatureMidpoint >= section_start &
              section_features$FeatureMidpoint <= section_sequence_end,
            ,
            drop = FALSE
          ]
          
          if (nrow(section_feature_labels) > 0) {
            
            section_feature_labels$LabelX <- (
              section_feature_labels$FeatureMidpoint
            )
            
            section_plot <- section_plot +
              
              geom_text(
                data = section_feature_labels,
                
                mapping = aes(
                  x = LabelX,
                  y = Track,
                  label = Label
                ),
                
                inherit.aes = FALSE,
                size = 3.1,
                fontface = "bold",
                colour = "black",
                check_overlap = TRUE
              )
          }
        }
      }
      
      # ----------------------------------------------------------
      # Labels belonging to the current section only
      # ----------------------------------------------------------
      
      section_label_rows <- (
        labels$x >= section_start &
          labels$x <= section_sequence_end
      )
      
      # ----------------------------------------------------------
      # Final section plot
      # ----------------------------------------------------------
      
      plots[[d]] <- section_plot +
        
        scale_x_continuous(
          breaks = labels$x[
            section_label_rows
          ],
          
          labels = labels$label[
            section_label_rows
          ],
          
          minor_breaks = NULL,
          expand = c(0, 0)
        ) +
        
        labs(
          x = NULL,
          y = NULL,
          fill = NULL
        ) +
        
        coord_cartesian(
          xlim = c(
            section_start - 1.5,
            section_display_end + 2.5
          ),
          
          ylim = c(
            0.5,
            plot_y_max
          ),
          
          clip = "off"
        ) +
        
        theme(
          axis.title.x = element_blank(),
          axis.title.y = element_blank(),
          
          plot.margin = margin(
            t = 10,
            r = 15,
            b = 5,
            l = 10
          )
        )
    }
    
    
    coveragemap2 <- ggplot(data = pepmap) +
      geom_rect(
        aes(
          xmin = Start,
          xmax = End,
          ymin = 0,
          ymax = 1,
          fill = plot_color
        )
      ) +
      scale_fill_identity() +
      theme_void() +
      theme(panel.background = element_rect(fill = "gray")) +
      scale_x_continuous(expand = c(0, 0), limits = c(1, nchar(sequence))) +
      scale_y_continuous(expand = c(0, 0)) +
      ggtitle(
        paste0(
          filtered_coverage,
          "% coverage with ",
          filtered_peptide_count,
          " peptides"
        )
      ) +
      theme(plot.title = element_text(face = "bold"))
    
    coveragepep <- ggplot(data = pepmap) +
      geom_rect(
        aes(
          xmin = Start,
          xmax = End,
          ymin = -pepmap[, 4] - 0.44,
          ymax = -pepmap[, 4] + 0.44,
          fill = plot_color
        ),
        color = "black",
        linewidth = 0.03
      ) +
      scale_fill_identity() +
      scale_x_continuous(expand = c(0, 0), breaks = seq(0, nchar(sequence), by = 50), limits = c(1, nchar(sequence))) +
      scale_y_continuous(expand = c(0, 0)) +
      xlab("residue number") +
      theme(
        axis.text.x = element_text(face = "bold"),
        axis.line.x = element_line(color = "black", linewidth = 1),
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_blank()
      )
    
    summary <- coveragemap2 / coveragepep + plot_layout(heights = c(1, 3))
    
    return(list(
      peptidemap = marrangeGrob(plots, nrow = ceiling(str_length(sequence) / 100), ncol = 1, top = NULL),
      summary = summary
    ))
  })
  #-----------------------------------------------------
  # Structural feature for the detailed peptide map
  #-----------------------------------------------------
  
  output$structural_features_button <- renderUI({
    
    req(
      variables(),
      digestion()
    )
    
    fluidRow(
      column(
        width = 12,
        align = "center",
        
        actionButton(
          inputId = "open_structural_features",
          label = tagList(
            icon("layer-group"),
            "Add structural features"
          ),
          class = "btn-primary",
          style = paste(
            "font-weight: 600;",
            "padding: 9px 18px;",
            "border-radius: 7px;",
            "margin-top: 12px;",
            "margin-bottom: 12px;"
          )
        )
      )
    )
  })
  
  structural_features <- reactiveVal(
    data.frame(
      ID = integer(),
      Type = character(),
      Label = character(),
      Start = numeric(),
      End = numeric(),
      Colour = character(),
      stringsAsFactors = FALSE
    )
  )
  
  observeEvent(input$open_structural_features, {
    
    req(variables())
    
    sequence <- paste0(
      as.character(variables()$sequence),
      collapse = ""
    )
    
    sequence <- gsub("\\s+", "", sequence)
    sequence_length <- stringr::str_length(sequence)
    
    showModal(
      modalDialog(
        title = tagList(
          icon("layer-group"),
          "Structural features"
        ),
        
        size = "m",
        easyClose = TRUE,
        footer = tagList(
          modalButton("Close"),
          
          actionButton(
            "clear_structural_features",
            "Clear all",
            icon = icon("trash"),
            class = "btn-danger"
          ),
          
          actionButton(
            "save_structural_feature",
            "Add feature",
            icon = icon("plus"),
            class = "btn-primary"
          )
        ),
        
        selectInput(
          inputId = "structural_feature_type",
          label = "Feature type:",
          choices = c(
            "Alpha helix" = "alpha_helix",
            "Beta sheet" = "beta_sheet",
            "Binding site" = "binding_site",
            "Custom feature" = "custom"
          ),
          selected = "alpha_helix"
        ),
        
        textInput(
          inputId = "structural_feature_label",
          label = "Label:",
          placeholder = "For example: α1, β2 or Binding"
        ),
        
        fluidRow(
          column(
            width = 6,
            
            numericInput(
              inputId = "structural_feature_start",
              label = "Start residue:",
              value = 1,
              min = 1,
              max = sequence_length,
              step = 1
            )
          ),
          
          column(
            width = 6,
            
            numericInput(
              inputId = "structural_feature_end",
              label = "End residue:",
              value = min(10, sequence_length),
              min = 1,
              max = sequence_length,
              step = 1
            )
          )
        ),
        
        selectInput(
          inputId = "structural_feature_colour",
          label = "Feature color:",
          choices = c(
            "Steel blue" = "#4682B4",
            "Firebrick" = "#B22222",
            "Dark cyan" = "#008B8B",
            "Goldenrod" = "#DAA520",
            "Purple" = "#7B3294",
            "Grey" = "#808080"
          ),
          selected = "#4682B4"
        ),
        
        tags$hr(),
        
        h4("Features currently added"),
        
        uiOutput("structural_features_modal_table")
      )
    )
  })
  
  observeEvent(input$save_structural_feature, {
    
    req(
      variables(),
      input$structural_feature_type,
      input$structural_feature_start,
      input$structural_feature_end,
      input$structural_feature_colour
    )
    
    sequence <- paste0(
      as.character(variables()$sequence),
      collapse = ""
    )
    
    sequence <- gsub("\\s+", "", sequence)
    
    sequence_length <- stringr::str_length(
      sequence
    )
    
    feature_start <- suppressWarnings(
      as.numeric(input$structural_feature_start)
    )
    
    feature_end <- suppressWarnings(
      as.numeric(input$structural_feature_end)
    )
    
    # Coordinates must be finite whole numbers
    if (
      !is.finite(feature_start) ||
      !is.finite(feature_end) ||
      feature_start != floor(feature_start) ||
      feature_end != floor(feature_end)
    ) {
      showNotification(
        "Start and end residues must be whole numbers.",
        type = "error",
        duration = 6
      )
      
      return()
    }
    
    # Coordinates cannot be below residue 1
    if (
      feature_start < 1 ||
      feature_end < 1
    ) {
      showNotification(
        "Structural features cannot begin below residue 1.",
        type = "error",
        duration = 6
      )
      
      return()
    }
    
    # End cannot precede start
    if (feature_end < feature_start) {
      showNotification(
        "The end residue must be equal to or greater than the start residue.",
        type = "error",
        duration = 6
      )
      
      return()
    }
    
    # Explicit FASTA sequence-length check
    if (
      feature_start > sequence_length ||
      feature_end > sequence_length
    ) {
      showNotification(
        paste0(
          "The uploaded FASTA contains ",
          sequence_length,
          " residues. Structural features must remain between residues 1 and ",
          sequence_length,
          "."
        ),
        type = "error",
        duration = 8
      )
      
      return()
    }
    
    current_features <- structural_features()
    
    next_id <- if (nrow(current_features) == 0) {
      1L
    } else {
      max(current_features$ID) + 1L
    }
    
    feature_label <- trimws(
      input$structural_feature_label
    )
    
    if (!nzchar(feature_label)) {
      feature_label <- switch(
        input$structural_feature_type,
        alpha_helix = "α-helix",
        beta_sheet = "β-sheet",
        binding_site = "Binding",
        custom = "Feature"
      )
    }
    
    new_feature <- data.frame(
      ID = next_id,
      Type = input$structural_feature_type,
      Label = feature_label,
      Start = feature_start,
      End = feature_end,
      Colour = input$structural_feature_colour,
      stringsAsFactors = FALSE
    )
    
    structural_features(
      rbind(
        current_features,
        new_feature
      )
    )
    
    showNotification(
      paste0(
        feature_label,
        " added at residues ",
        feature_start,
        "–",
        feature_end,
        "."
      ),
      type = "message",
      duration = 4
    )
  })
  
  observeEvent(
    variables(),
    {
      req(variables())
      
      sequence <- paste0(
        as.character(variables()$sequence),
        collapse = ""
      )
      
      sequence <- gsub("\\s+", "", sequence)
      
      sequence_length <- stringr::str_length(
        sequence
      )
      
      current_features <- structural_features()
      
      if (nrow(current_features) == 0) {
        return()
      }
      
      valid_features <- (
        current_features$Start >= 1 &
          current_features$End >= current_features$Start &
          current_features$Start <= sequence_length &
          current_features$End <= sequence_length
      )
      
      removed_features <- sum(
        !valid_features
      )
      
      if (removed_features > 0) {
        structural_features(
          current_features[
            valid_features,
            ,
            drop = FALSE
          ]
        )
        
        showNotification(
          paste0(
            removed_features,
            ifelse(
              removed_features == 1,
              " structural feature was removed because it falls outside the new FASTA sequence.",
              " structural features were removed because they fall outside the new FASTA sequence."
            )
          ),
          type = "warning",
          duration = 8
        )
      }
    },
    ignoreInit = TRUE
  )
  
  output$structural_features_modal_table <- renderUI({
    
    features <- structural_features()
    
    if (nrow(features) == 0) {
      return(
        tags$div(
          style = paste(
            "padding: 12px;",
            "text-align: center;",
            "color: #666;",
            "background-color: #f7f7f7;",
            "border: 1px solid #dddddd;",
            "border-radius: 5px;"
          ),
          "No structural features have been added."
        )
      )
    }
    
    feature_names <- c(
      alpha_helix = "Alpha helix",
      beta_sheet = "Beta sheet",
      binding_site = "Binding site",
      custom = "Custom feature"
    )
    
    display_features <- features
    
    colour_names <- c(
      "#4682B4" = "Steel blue",
      "#B22222" = "Firebrick",
      "#008B8B" = "Dark cyan",
      "#DAA520" = "Goldenrod",
      "#7B3294" = "Purple",
      "#808080" = "Grey"
    )
    
    display_features$ColourName <- unname(
      colour_names[toupper(display_features$Colour)]
    )
    
    # Fallback for any colour added later that is not in the lookup
    display_features$ColourName[
      is.na(display_features$ColourName)
    ] <- display_features$Colour[
      is.na(display_features$ColourName)
    ]
    
    display_features$Type <- unname(
      feature_names[display_features$Type]
    )
    
    display_features$Region <- paste0(
      display_features$Start,
      "–",
      display_features$End
    )
    
    feature_rows <- lapply(
      seq_len(nrow(display_features)),
      function(i) {
        
        tags$tr(
          tags$td(
            display_features$ID[i]
          ),
          
          tags$td(
            display_features$Type[i]
          ),
          
          tags$td(
            display_features$Label[i]
          ),
          
          tags$td(
            display_features$Region[i]
          ),
          
          tags$td(
            tags$div(
              style = paste(
                "display: flex;",
                "align-items: center;",
                "gap: 8px;"
              ),
              
              tags$span(
                style = paste0(
                  "display: inline-block;",
                  "width: 28px;",
                  "height: 18px;",
                  "background-color: ",
                  display_features$Colour[i],
                  ";",
                  "border: 1px solid #333333;",
                  "border-radius: 3px;"
                )
              ),
              
              tags$span(
                style = "font-weight: 600;",
                display_features$ColourName[i]
              )
            )
          ),
          
          # Remove this feature
          tags$td(
            style = paste(
              "text-align: center;",
              "vertical-align: middle;"
            ),
            
            actionButton(
              inputId = paste0(
                "remove_structural_feature_",
                display_features$ID[i]
              ),
              label = NULL,
              icon = icon("trash"),
              class = "btn-danger btn-xs",
              title = paste0(
                "Remove ",
                display_features$Label[i]
              ),
              
              onclick = sprintf(
                paste0(
                  "Shiny.setInputValue(",
                  "'remove_structural_feature', ",
                  "%s, ",
                  "{priority: 'event'}",
                  ");"
                ),
                display_features$ID[i]
              )
            )
          )
        )
      }
    )
    
    tags$table(
      class = "table table-striped table-bordered table-condensed",
      style = "width: 100%; margin-bottom: 0;",
      
      tags$thead(
        tags$tr(
          tags$th("ID"),
          tags$th("Type"),
          tags$th("Label"),
          tags$th("Region"),
          tags$th("Color"),
          
          tags$th(
            "Remove",
            style = "text-align: center;"
          )
        )
      ),
      
      tags$tbody(
        feature_rows
      )
    )
  })
  
  observeEvent(input$clear_structural_features, {
    
    structural_features(
      data.frame(
        ID = integer(),
        Type = character(),
        Label = character(),
        Start = numeric(),
        End = numeric(),
        Colour = character(),
        stringsAsFactors = FALSE
      )
    )
    
    showNotification(
      "All structural features were removed.",
      type = "message",
      duration = 4
    )
  })
  observeEvent(
    input$remove_structural_feature,
    {
      feature_id <- suppressWarnings(
        as.integer(
          input$remove_structural_feature
        )
      )
      
      req(!is.na(feature_id))
      
      current_features <- structural_features()
      
      feature_to_remove <- current_features[
        current_features$ID == feature_id,
        ,
        drop = FALSE
      ]
      
      if (nrow(feature_to_remove) == 0) {
        return()
      }
      
      structural_features(
        current_features[
          current_features$ID != feature_id,
          ,
          drop = FALSE
        ]
      )
      
      showNotification(
        paste0(
          feature_to_remove$Label[1],
          " was removed."
        ),
        type = "message",
        duration = 4
      )
    },
    ignoreInit = TRUE
  )
  output$structural_features_status <- renderUI({
    
    features <- structural_features()
    
    if (nrow(features) == 0) {
      return(NULL)
    }
    
    tags$div(
      style = paste(
        "text-align: center;",
        "color: #555;",
        "font-size: 13px;",
        "margin-bottom: 10px;"
      ),
      
      icon("layer-group"),
      
      paste0(
        " ",
        nrow(features),
        ifelse(
          nrow(features) == 1,
          " structural feature added",
          " structural features added"
        )
      )
    )
  })
  # ------------------------------------------------------------
  # Peptide cleavage warnings
  # ------------------------------------------------------------
  peptide_warning_info <- reactive({
    req(variables())
    
    HDXdatastates <- variables()$HDXdatastates
    
    sequence <- paste0(as.character(variables()$sequence), collapse = "")
    sequence <- gsub("\\s+", "", sequence)
    sequence <- toupper(sequence)
    sequence_length <- nchar(sequence)
    
    pepdf <- HDXdatastates[[1]]
    
    pepdf$pepnumber <- suppressWarnings(as.numeric(pepdf$pepnumber))
    pepdf$Start <- suppressWarnings(as.numeric(pepdf$Start))
    pepdf$End <- suppressWarnings(as.numeric(pepdf$End))
    pepdf$Sequence <- as.character(pepdf$Sequence)
    
    flagged <- list()
    
    star_char <- intToUtf8(42)
    
    get_first_residue <- function(x) {
      if (!is.na(x) && nchar(x) >= 1) {
        substr(x, 1, 1)
      } else {
        NA_character_
      }
    }
    
    get_second_residue <- function(x) {
      if (!is.na(x) && nchar(x) >= 2) {
        substr(x, 2, 2)
      } else {
        NA_character_
      }
    }
    
    get_last_residue <- function(x) {
      if (!is.na(x) && nchar(x) >= 1) {
        substr(x, nchar(x), nchar(x))
      } else {
        NA_character_
      }
    }
    
    get_second_last_residue <- function(x) {
      if (!is.na(x) && nchar(x) >= 2) {
        substr(x, nchar(x) - 1, nchar(x) - 1)
      } else {
        NA_character_
      }
    }
    
    for (i in seq_len(nrow(pepdf))) {
      pep_num <- pepdf$pepnumber[i]
      reported_start <- pepdf$Start[i]
      reported_end <- pepdf$End[i]
      
      pep_seq_raw <- as.character(pepdf$Sequence[i])
      
      pep_seq <- gsub(star_char, "", pep_seq_raw, fixed = TRUE)
      pep_seq <- gsub("\\s+", "", pep_seq)
      pep_seq <- toupper(pep_seq)
      
      if (is.na(pep_seq) || !nzchar(pep_seq)) next
      
      match_positions <- gregexpr(pep_seq, sequence, fixed = TRUE)[[1]]
      
      if (length(match_positions) == 1 && match_positions[1] == -1) {
        flagged[[length(flagged) + 1]] <- data.frame(
          pepnumber = pep_num,
          Start = reported_start,
          End = reported_end,
          Sequence = pep_seq_raw,
          MatchStart = NA_integer_,
          P2 = "",
          P1 = "",
          P1prime = get_first_residue(pep_seq),
          P2prime = get_second_residue(pep_seq),
          Cterminal_P2 = get_second_last_residue(pep_seq),
          Cterminal_P1 = get_last_residue(pep_seq),
          Reason = "Peptide sequence not found in FASTA",
          stringsAsFactors = FALSE
        )
        next
      }
      
      match_positions <- as.integer(match_positions)
      
      chosen_start <- NA_integer_
      
      if (!is.na(reported_start) && reported_start %in% match_positions) {
        chosen_start <- reported_start
      } else if (length(match_positions) == 1) {
        chosen_start <- match_positions[1]
      } else {
        flagged[[length(flagged) + 1]] <- data.frame(
          pepnumber = pep_num,
          Start = reported_start,
          End = reported_end,
          Sequence = pep_seq_raw,
          MatchStart = NA_integer_,
          P2 = "",
          P1 = "",
          P1prime = get_first_residue(pep_seq),
          P2prime = get_second_residue(pep_seq),
          Cterminal_P2 = get_second_last_residue(pep_seq),
          Cterminal_P1 = get_last_residue(pep_seq),
          Reason = paste0(
            "Peptide sequence found multiple times in FASTA (starts: ",
            paste(match_positions, collapse = ", "),
            ") and none matches reported Start"
          ),
          stringsAsFactors = FALSE
        )
        next
      }
      
      chosen_end <- chosen_start + nchar(pep_seq) - 1
      
      contains_n_terminus <- !is.na(chosen_start) && chosen_start == 1
      contains_c_terminus <- !is.na(chosen_end) && chosen_end == sequence_length
      
      p1 <- if (!contains_n_terminus && chosen_start > 1) {
        substr(sequence, chosen_start - 1, chosen_start - 1)
      } else {
        NA_character_
      }
      
      p2 <- if (!contains_n_terminus && chosen_start > 2) {
        substr(sequence, chosen_start - 2, chosen_start - 2)
      } else {
        NA_character_
      }
      
      p1prime <- get_first_residue(pep_seq)
      p2prime <- get_second_residue(pep_seq)
      
      cterminal_p1 <- get_last_residue(pep_seq)
      cterminal_p2 <- get_second_last_residue(pep_seq)
      
      p1 <- if (!is.na(p1)) toupper(p1) else NA_character_
      p2 <- if (!is.na(p2)) toupper(p2) else NA_character_
      p1prime <- if (!is.na(p1prime)) toupper(p1prime) else NA_character_
      p2prime <- if (!is.na(p2prime)) toupper(p2prime) else NA_character_
      cterminal_p1 <- if (!is.na(cterminal_p1)) toupper(cterminal_p1) else NA_character_
      cterminal_p2 <- if (!is.na(cterminal_p2)) toupper(cterminal_p2) else NA_character_
      
      reasons <- c()
      
      if (!contains_n_terminus) {
        if (!is.na(p1) && p1 %in% c("H", "K", "R", "P")) {
          reasons <- c(reasons, paste0("N-side P1 = ", p1))
        }
        
        if (!is.na(p2) && p2 == "P") {
          reasons <- c(reasons, "N-side P2 = P")
        }
      }
      
      if (!contains_c_terminus) {
        if (!is.na(cterminal_p1) && cterminal_p1 %in% c("H", "K", "R", "P")) {
          reasons <- c(reasons, paste0("C-side P1 = ", cterminal_p1))
        }
        
        if (!is.na(cterminal_p2) && cterminal_p2 == "P") {
          reasons <- c(reasons, "C-side P2 = P")
        }
      }
      
      if (length(reasons) > 0) {
        flagged[[length(flagged) + 1]] <- data.frame(
          pepnumber = pep_num,
          Start = reported_start,
          End = reported_end,
          Sequence = pep_seq_raw,
          MatchStart = chosen_start,
          P2 = ifelse(is.na(p2), "", p2),
          P1 = ifelse(is.na(p1), "", p1),
          P1prime = ifelse(is.na(p1prime), "", p1prime),
          P2prime = ifelse(is.na(p2prime), "", p2prime),
          Cterminal_P2 = ifelse(is.na(cterminal_p2), "", cterminal_p2),
          Cterminal_P1 = ifelse(is.na(cterminal_p1), "", cterminal_p1),
          Reason = paste(reasons, collapse = "; "),
          stringsAsFactors = FALSE
        )
      }
    }
    
    if (length(flagged) == 0) return(NULL)
    
    do.call(rbind, flagged)
  })
  
  output$peptide_warning_banner <- renderUI({
    flagged <- peptide_warning_info()
    
    if (is.null(flagged) || nrow(flagged) == 0) {
      return(NULL)
    }
    
    make_warning_side <- function(reason) {
      sides <- c()
      
      if (grepl("N-side", reason, fixed = TRUE)) {
        sides <- c(sides, "N-terminal cleavage side")
      }
      
      if (grepl("C-side", reason, fixed = TRUE)) {
        sides <- c(sides, "C-terminal cleavage side")
      }
      
      if (length(sides) == 0) {
        sides <- c("FASTA matching issue")
      }
      
      paste(sides, collapse = "; ")
    }
    
    clean_reason <- function(reason) {
      reason <- gsub("N-side ", "", reason, fixed = TRUE)
      reason <- gsub("C-side ", "", reason, fixed = TRUE)
      reason
    }
    
    table_rows <- lapply(seq_len(nrow(flagged)), function(i) {
      match_text <- if (!is.na(flagged$MatchStart[i])) {
        flagged$MatchStart[i]
      } else {
        "Not assigned"
      }
      
      tags$tr(
        tags$td(flagged$pepnumber[i]),
        tags$td(paste0(flagged$Start[i], "-", flagged$End[i])),
        tags$td(
          style = "font-family:monospace; word-break:break-all;",
          flagged$Sequence[i]
        ),
        tags$td(match_text),
        tags$td(make_warning_side(flagged$Reason[i])),
        tags$td(clean_reason(flagged$Reason[i]))
      )
    })
    
    div(
      style = paste(
        "background:#fff3cd;",
        "color:#856404;",
        "border:1px solid #ffeeba;",
        "border-radius:8px;",
        "padding:14px 16px;",
        "margin-top:15px;",
        "margin-bottom:15px;"
      ),
      
      h4(
        style = "margin-top:0; margin-bottom:8px;",
        icon("exclamation-triangle"),
        "Warning"
      ),
      
      tags$p(
        style = "margin-bottom:10px;",
        "These peptides are unlikely to be seen under HDX-MS conditions if using pepsin as a protease as published in: Hamuro, Y., et al. (2008), Specificity of immobilized porcine pepsin in H/D exchange compatible conditions. Rapid Commun. Mass Spectrom., 22: 1041-1046.
         "
      ),
      
      tags$p(
        style = "margin-bottom:10px;",
        "As convention, P1 is the residue immediately before the matched peptide and P2 is the second residue before the matched peptide.
        Warnings below are based on exact peptide-sequence matching to the FASTA file."
      ),
      
      tags$a(
        href = "https://doi.org/10.1002/rcm.3467",
        target = "_blank",
        "View manuscript"
      ),
      
      tags$div(
        style = "margin-top:14px; margin-bottom:8px;",
        tags$b(paste0(nrow(flagged), " peptide(s) flagged"))
      ),
      
      tags$div(
        style = "overflow-x:auto;",
        tags$table(
          style = paste(
            "width:100%;",
            "border-collapse:collapse;",
            "background:white;",
            "color:#333;",
            "font-size:13px;"
          ),
          
          tags$thead(
            tags$tr(
              tags$th(style = "border:1px solid #e0e0e0; padding:7px; background:#f6e9b8;", "Peptide"),
              tags$th(style = "border:1px solid #e0e0e0; padding:7px; background:#f6e9b8;", "Residues"),
              tags$th(style = "border:1px solid #e0e0e0; padding:7px; background:#f6e9b8;", "Sequence"),
              tags$th(style = "border:1px solid #e0e0e0; padding:7px; background:#f6e9b8;", "FASTA start"),
              tags$th(style = "border:1px solid #e0e0e0; padding:7px; background:#f6e9b8;", "Warning location"),
              tags$th(style = "border:1px solid #e0e0e0; padding:7px; background:#f6e9b8;", "Rule triggered")
            )
          ),
          
          tags$tbody(
            lapply(table_rows, function(row) {
              row$children <- lapply(row$children, function(cell) {
                cell$attribs$style <- paste(
                  cell$attribs$style %||% "",
                  "border:1px solid #e0e0e0;",
                  "padding:7px;",
                  "vertical-align:top;"
                )
                cell
              })
              row
            })
          )
        )
      )
    )
  })
  
  output$summaryplot <- renderPlot({
    peptidemap()$summary
  })
  
  output$summarypepbutton <- downloadHandler(
    filename = function() {
      paste0("Summary Peptide map", input$peptidetypes)
    },
    content = function(file) {
      ggsave(file, peptidemap()$summary, height = 3.5, width = 14)
    }
  )
  
  output$peptideplot <- renderPlot(
    {
      map_object <-peptidemap()
      req(map_object)
      shinyjs::show("pep")
      
      print(
        map_object$peptidemap
      )
    },
    
    height = function() {
      
      req(variables())
      
      sequence <- paste0(
        as.character(variables()$sequence),
        collapse = ""
      )
      
      sequence <- gsub(
        "\\s+",
        "",
        sequence
      )
      
      number_of_sections <- ceiling(
        stringr::str_length(sequence) / 100
      )
      
      # Give every 100-residue section enough vertical space
      max(
        700,
        number_of_sections * 160
      )
    },
    
    res = 96
  )
  
  output$peptidetype <- renderUI({
    req(
      variables(),
      digestion()
    )
    selectInput("peptidetypes", label = NULL, choices = c(".pdf", ".svg", ".eps"), selected = ".pdf")
  })
  
  output$peptidedownload <- renderUI({
    req(
      variables(),
      digestion()
    )
    downloadButton("peptidebutton", "Download peptide map")
  })
  
  output$summarypepbuttonh <- renderUI({
    req(
      variables(),
      digestion()
    )
    downloadButton("summarypepbutton", "Download summary plot")
  })
  
  output$peptidebutton <- downloadHandler(
    filename = function() {
      paste0("Peptide map", input$peptidetypes)
    },
    content = function(file) {
      
      sequence <- paste0(
        as.character(variables()$sequence),
        collapse = ""
      )
      
      sequence <- gsub(
        "\\s+",
        "",
        sequence
      )
      
      number_of_sections <- ceiling(
        stringr::str_length(sequence) / 100
      )
      
      export_height <- max(
        7,
        number_of_sections * 1.6
      )
      
      ggsave(
        filename = file,
        plot = peptidemap()$peptidemap,
        height = export_height,
        width = 14,
        limitsize = FALSE
      )
    }
  )
  
  output$peptidemaptext <- renderUI({
    req(
      variables(),
      digestion()
    )
    tags$iframe(
      id = "peptidemap_iframe",
      src = "./peptidemaptext.html",
      width = "100%",
      height = "100px",
      frameborder = 0,
      scrolling = "no",
      align = "center",
      onload = "
      var iframe = this;
      setTimeout(function() {
        iframe.style.height = (iframe.contentWindow.document.body.scrollHeight + 30) + 'px';
      }, 100);
    "
    )
  })
  
  observe({
    req(variables())
    HDXdatastates <- variables()$HDXdatastates
    
    pepfield <- if ("pepnum" %in% colnames(HDXdatastates[[1]])) "pepnum" else "pepnumber"
    
    updateSelectInput(
      session,
      "selpeptide",
      label = "Select peptide:",
      choices = paste0(
        HDXdatastates[[1]][[pepfield]],
        ": (",
        HDXdatastates[[1]]$Start, "-",
        HDXdatastates[[1]]$End,
        ") ",
        HDXdatastates[[1]]$Sequence
      )
    )
  })
  
  open_uptake_peptide <- function(peptide_number) {
    req(variables())
    
    peptide_number <- suppressWarnings(
      as.numeric(peptide_number)
    )
    
    if (length(peptide_number) == 0 || is.na(peptide_number)) {
      return()
    }
    
    selected_peptide(peptide_number)
    HDXdatastates <- variables()$HDXdatastates
    peptide_data <- HDXdatastates[[1]]
    
    pepfield <- if (
      "pepnum" %in% colnames(peptide_data)
    ) {
      "pepnum"
    } else {
      "pepnumber"
    }
    
    peptide_ids <- suppressWarnings(
      as.numeric(peptide_data[[pepfield]])
    )
    
    peptide_row <- peptide_data[
      peptide_ids == peptide_number,
      ,
      drop = FALSE
    ]
    
    if (nrow(peptide_row) == 0) {
      showNotification(
        paste0(
          "Peptide ",
          peptide_number,
          " could not be found."
        ),
        type = "warning",
        duration = 5
      )
      
      return()
    }
    
    peptide_choice <- paste0(
      peptide_number,
      ": (",
      peptide_row$Start[1],
      "-",
      peptide_row$End[1],
      ") ",
      peptide_row$Sequence[1]
    )
    
    updateSelectInput(
      session,
      "selpeptide",
      selected = peptide_choice
    )
    
    updateTabItems(
      session,
      "tabs",
      selected = "uptake_plotsub"
    )
  }
  
  # Move through the available peptide list without assuming consecutive IDs
  move_uptake_peptide <- function(direction = 1L) {
    req(variables())
    
    peptide_data <- variables()$HDXdatastates[[1]]
    pepfield <- if ("pepnum" %in% colnames(peptide_data)) "pepnum" else "pepnumber"
    peptide_ids <- suppressWarnings(as.numeric(peptide_data[[pepfield]]))
    peptide_ids <- unique(peptide_ids[is.finite(peptide_ids)])
    
    if (length(peptide_ids) == 0) return()
    
    current <- selected_peptide()
    if (is.null(current) || length(current) == 0 || is.na(current)) current <- peptide_ids[1]
    
    current_index <- match(as.numeric(current), peptide_ids)
    if (is.na(current_index)) current_index <- 1L
    
    next_index <- max(1L, min(length(peptide_ids), current_index + as.integer(direction)))
    open_uptake_peptide(peptide_ids[next_index])
  }
  
  observeEvent(input$previous_peptide, {
    move_uptake_peptide(-1L)
  }, ignoreInit = TRUE)
  
  observeEvent(input$next_peptide, {
    move_uptake_peptide(1L)
  }, ignoreInit = TRUE)
  
  # Keep Previous/Next synchronized when the sidebar selector changes
  observeEvent(input$selpeptide, {
    req(input$selpeptide)
    peptide_number <- suppressWarnings(
      as.numeric(stringr::str_split(input$selpeptide, ":")[[1]][1])
    )
    if (!is.na(peptide_number)) selected_peptide(peptide_number)
  }, ignoreInit = FALSE)
  
  # ------------------------------------------------------------
  # Uptake plots
  # ------------------------------------------------------------
  output$uptaketype <- renderUI({
    req(variables())
    selectInput("uptaketypes", label = NULL, choices = c(".pdf", ".svg", ".eps"), selected = ".pdf")
  })
  
  singleplot <- reactive({
    req(variables())
    shinyjs::show("plotssettings")
    shinyjs::show("limits")
    req(input$coloring, input$thickness, input$fontsize)
    
    if (states() > 2) {
      shinyjs::show("allplotscheck")
    }
    
    wanted <- input$selpeptide
    selected <- as.numeric(str_split(wanted, ":")[[1]][1])
    
    HDXdatastates <- variables()$HDXdatastates
    listtestresults <- variables()$listtestresults
    tp <- timepoints()
    
    if (requireNamespace("ggthemr", quietly = TRUE)) {
      ggthemr::ggthemr(input$coloring)
    }
    
    deut <- c()
    sd <- c()
    state <- c()
    times <- c()
    
    end <- if (isTRUE(input$showallstates)) states() else 2
    
    for (h in 1:end) {
      rowdata <- HDXdatastates[[h]][HDXdatastates[[h]]$pepnumber == selected, , drop = FALSE]
      
      deut <- c(deut, as.numeric(rowdata %>% select(matches("Average"))))
      sd <- c(sd, as.numeric(rowdata %>% select(matches("SD"))))
      state <- c(state, rep(as.character(rowdata$State), each = tp))
      times <- c(times, labelingtimepoints())
    }
    
    uptake <- data.frame(Prostate = state, deuteration = deut, stddev = sd, time = times)
    
    sig_result <- listtestresults %>% filter(pepnumber == selected) %>% pull(SignificantResults)
    title_suffix <- ifelse(sig_result == 5, "**", ifelse(abs(sig_result) == 1, "*", ""))
    
    title <- paste(
      HDXdatastates[[1]][selected, 3], "-",
      HDXdatastates[[1]][selected, 4], ":",
      HDXdatastates[[1]][selected, 5], title_suffix,
      sep = ""
    )
    
    plot <- ggplot(data = uptake, aes(x = time, y = deuteration, color = Prostate)) +
      scale_x_continuous(trans = "log10") +
      scale_color_discrete(name = "Protein State") +
      xlab("Labeling time (sec)") +
      ylab("Average deuteration (Da)") +
      ggtitle(title) +
      theme_bw() +
      expand_limits(y = 0) +
      geom_line(linewidth = input$thickness) +
      geom_point(na.rm = TRUE, size = input$thickness * 1.5) +
      geom_errorbar(
        aes(ymin = deuteration - stddev, ymax = deuteration + stddev),
        width = 0.05,
        linewidth = input$thickness * 0.5,
        color = "black"
      ) +
      theme(
        legend.title = element_text(size = input$fontsize + 2),
        axis.text = element_text(size = input$fontsize + 2),
        axis.title = element_text(size = input$fontsize + 2),
        legend.text = element_text(size = input$fontsize),
        plot.title = element_text(hjust = 0.5, size = input$fontsize + 8)
      )
    
    y_min <- suppressWarnings(as.numeric(input$yminvalue))
    y_max <- suppressWarnings(as.numeric(input$ymaxvalue))
    
    y_min_valid <- (
      length(y_min) == 1 &&
        is.finite(y_min)
    )
    
    y_max_valid <- (
      length(y_max) == 1 &&
        is.finite(y_max)
    )
    
    if (y_min_valid && y_max_valid) {
      
      validate(
        need(
          y_min < y_max,
          "Y min must be smaller than Y max."
        )
      )
      
      plot <- plot +
        coord_cartesian(
          ylim = c(y_min, y_max)
        )
      
    } else if (y_min_valid) {
      
      plot <- plot +
        coord_cartesian(
          ylim = c(y_min, NA)
        )
      
    } else if (y_max_valid) {
      
      plot <- plot +
        coord_cartesian(
          ylim = c(NA, y_max)
        )
    }
    
    return(plot)
    
  })
  
  output$uptakeplot <- renderPlot({
    singleplot()
  })
  output$uptake_peptide_info <- renderUI({
    req(variables(), input$selpeptide)
    
    wanted <- input$selpeptide
    selected <- suppressWarnings(as.numeric(stringr::str_split(wanted, ":")[[1]][1]))
    
    validate(
      need(!is.na(selected), "No peptide selected.")
    )
    
    HDXdatastates <- variables()$HDXdatastates
    listtestresults <- variables()$listtestresults
    
    rowdata <- HDXdatastates[[1]][HDXdatastates[[1]]$pepnumber == selected, , drop = FALSE]
    
    validate(
      need(nrow(rowdata) > 0, "Selected peptide not found.")
    )
    
    sig_result <- tryCatch({
      listtestresults %>%
        dplyr::filter(pepnumber == selected) %>%
        dplyr::pull(SignificantResults)
    }, error = function(e) {
      NA
    })
    
    sig_label <- "No significant change"
    sig_bg <- "#e8f5e9"
    
    if (length(sig_result) > 0 && !is.na(sig_result[1])) {
      if (as.character(sig_result[1]) == "1") {
        sig_label <- "Increased flexibility"
        sig_bg <- "#fdecea"
      } else if (as.character(sig_result[1]) == "-1") {
        sig_label <- "Increased protection"
        sig_bg <- "#e8f0fe"
      } else if (as.character(sig_result[1]) == "5") {
        sig_label <- "Mixed significance pattern"
        sig_bg <- "#fff8e1"
      }
    }
    
    tags$div(
      class = "instruction-card",
      fluidRow(
        column(
          3,
          tags$div(style = "font-weight:600; color:#666;", "Peptide number"),
          tags$div(style = "font-size:20px;", selected)
        ),
        column(
          3,
          tags$div(style = "font-weight:600; color:#666;", "Residue range"),
          tags$div(style = "font-size:20px;",
                   paste0(rowdata$Start[1], "–", rowdata$End[1]))
        ),
        column(
          4,
          tags$div(style = "font-weight:600; color:#666;", "Sequence"),
          tags$div(
            style = "font-size:18px; word-break: break-word;",
            as.character(rowdata$Sequence[1])
          )
        ),
        column(
          2,
          tags$div(style = "font-weight:600; color:#666;", "Status"),
          tags$div(
            style = paste0(
              "display:inline-block; padding:6px 10px; border-radius:10px; background:",
              sig_bg,
              "; font-weight:600;"
            ),
            sig_label
          )
        )
      )
    )
  })
  output$uptakedownload <- renderUI({
    req(variables())
    actionButton("uptakebutton", "Download all", icon = icon("download"))
  })
  
  observeEvent(input$selpeptide, {
    updateNumericInput(session, "yminvalue", value = "", min = 0, max = 25)
    updateNumericInput(session, "ymaxvalue", value = "", min = 0, max = 25)
  })
  
  output$singledownload <- renderUI({
    req(variables())
    downloadButton("singlebutton", "Download", icon = icon("download"))
  })
  
  x <- 3
  y <- 6
  
  observeEvent(input$uptakebutton, {
    showModal(modalDialog(
      title = "Please select number of rows and columns to export your uptakeplots",
      easyClose = TRUE,
      column(5, numericInput("columns", "Select number of columns:", value = 2, min = 1, max = 6)),
      column(4, numericInput("rows", "Select number of rows:", value = 4, min = 1, max = 6)),
      br(),
      footer = tagList(
        column(2, modalButton("Cancel"), offset = 6),
        downloadButton("downloadall", "Download uptake plots")
      )
    ))
    x <- input$columns
    y <- input$rows
  })
  
  output$singlebutton <- downloadHandler(
    filename = function() {
      paste0("Uptakeplot", input$uptaketypes)
    },
    content = function(file) {
      withProgress(message = "Creating plot", min = 0, max = 1, {
        ggsave(file, plot = singleplot(), width = 8.5)
      })
    }
  )
  
  allplots <- reactive({
    req(variables())
    
    app_status("Preparing all uptake plots...")
    
    pr <- make_progress(
      session = session,
      message = "Creating uptake plot collection...",
      max = 1
    )
    
    on.exit({
      pr$close()
      app_status("Ready")
    }, add = TRUE)
    
    HDXdatastates <- variables()$HDXdatastates
    
    if (requireNamespace("ggthemr", quietly = TRUE)) {
      ggthemr::ggthemr(input$coloring)
    }
    
    uptakeplots <- list()
    end <- if (input$showallstates) states() else 2
    
    for (i in 1:nrow(HDXdatastates[[1]])) {
      deut <- c()
      sd <- c()
      state <- c()
      times <- c()
      
      for (h in 1:end) {
        rowdata <- HDXdatastates[[h]][HDXdatastates[[h]]$pepnumber == i, , drop = FALSE]
        
        deut <- c(deut, as.numeric(rowdata %>% select(matches("Average"))))
        sd <- c(sd, as.numeric(rowdata %>% select(matches("SD"))))
        state <- c(state, rep(as.character(rowdata$State), each = timepoints()))
        times <- c(times, labelingtimepoints())
      }
      
      uptake <- data.frame(Prostate = state, deuteration = deut, stddev = sd, time = times)
      
      title <- paste(
        HDXdatastates[[1]][i, 3], "-",
        HDXdatastates[[1]][i, 4], ":",
        HDXdatastates[[1]][i, 5],
        sep = ""
      )
      
      uptakeplots[[i]] <- ggplot(data = uptake, aes(x = time, y = deuteration, color = Prostate)) +
        geom_point(na.rm = TRUE, size = 1.2) +
        geom_line(linewidth = 0.7) +
        geom_errorbar(
          aes(ymin = deuteration - stddev, ymax = deuteration + stddev),
          width = 0.05, linewidth = 0.1, color = "black"
        ) +
        scale_x_continuous(trans = "log10") +
        scale_color_discrete(name = "Protein State") +
        xlab("Labeling time (sec)") +
        ylab("Average deuteration (Da)") +
        ggtitle(title) +
        theme_bw() +
        expand_limits(y = 0) +
        theme(
          legend.title = element_text(size = 40 / (x + y)),
          axis.text = element_text(size = 64 / (x + y)),
          axis.title = element_text(size = 40 / (x + y / 2)),
          legend.text = element_text(size = 32 / (x + y)),
          plot.title = element_text(hjust = 0.5, size = 70 / (x + y)),
          legend.position = c(0.87, 0.26),
          legend.background = element_rect(fill = "white", color = "gray")
        )
      
      pr$set(
        value = i / nrow(HDXdatastates[[1]]),
        detail = paste("Preparing peptide", i, "of", nrow(HDXdatastates[[1]]))
      )
    }
    
    app_status("All uptake plots prepared")
    
    return(uptakeplots)
  })
  
  
  output$downloadall <- downloadHandler(
    filename = function() {
      paste0("All uptakeplots.pdf")
    },
    content = function(file) {
      withProgress(message = "Exporting", min = 0, max = 1, {
        on.exit(removeModal())
        ggsave(file, marrangeGrob(allplots(), nrow = input$rows, ncol = input$columns), width = 8.5, height = 11)
      })
    }
  )
  
  output$uptaketext <- renderUI({
    req(variables())
    tags$iframe(src = "./uptaketext.html", width = "100%", height = "310px", frameborder = 0, scrolling = "auto", align = "center")
  })
  
  
  # ------------------------------------------------------------
  # 3D structure input and chain selection
  # ------------------------------------------------------------
  output$pdbselector <- renderUI({
    req(variables())
    radioButtons("pdbfiletype", "Please select how to import your PDB file:",
                 choices = c("Using PDB file", "Using PDB number"),
                 selected = "Using PDB file"
    )
  })
  
  output$pdbtext <- renderUI({
    req(input$pdbfiletype)
    req(variables())
    if (input$pdbfiletype == "Using PDB number") {
      textInput("pdbinputtext", "Type PDB code here:", value = "")
    } else {
      NULL
    }
  })
  
  output$pdbinput <- renderUI({
    req(input$pdbfiletype)
    req(variables())
    if (input$pdbfiletype == "Using PDB file") {
      fileInput("pdbfile", "Select PDB file:", multiple = FALSE, accept = c(".pdb"))
    } else {
      NULL
    }
  })
  
  output$showactionbutton <- renderUI({
    req(variables())
    actionButton("showplot", "Calculate")
  })
  
  extract_pdb_chains <- function(pdb_path) {
    if (is.null(pdb_path) || !file.exists(pdb_path)) {
      return(character())
    }
    
    pdb_lines <- tryCatch(
      readLines(pdb_path, warn = FALSE),
      error = function(e) character()
    )
    
    if (length(pdb_lines) == 0) {
      return(character())
    }
    
    atom_lines <- pdb_lines[
      grepl("^(ATOM  |HETATM)", pdb_lines)
    ]
    
    if (length(atom_lines) == 0) {
      return(character())
    }
    
    chain_ids <- trimws(substr(atom_lines, 22, 22))
    
    chain_ids[chain_ids == ""] <- "[blank]"
    
    sort(unique(chain_ids))
  }
  
  pdbstructure <- eventReactive(input$showplot, {
    if (input$pdbfiletype == "Using PDB file") {
      req(input$pdbfile)
      pdbstructure <- input$pdbfile$datapath
    } else if (input$pdbfiletype == "Using PDB number") {
      req(input$pdbinputtext)
      pdbstructure <- input$pdbinputtext
    } else {
      pdbstructure <- NULL
    }
    
    return(pdbstructure)
  })
  
  pdb_file_for_chains <- reactive({
    req(input$pdbfiletype)
    
    if (input$pdbfiletype == "Using PDB file") {
      req(input$pdbfile)
      return(input$pdbfile$datapath)
    }
    
    if (input$pdbfiletype == "Using PDB number") {
      req(input$pdbinputtext)
      
      pdb_code <- toupper(trimws(input$pdbinputtext))
      
      validate(
        need(
          grepl("^[A-Z0-9]{4}$", pdb_code),
          "Please enter a valid four-character PDB code."
        )
      )
      
      temp_pdb <- tempfile(
        pattern = paste0(pdb_code, "_"),
        fileext = ".pdb"
      )
      
      pdb_url <- paste0(
        "https://files.rcsb.org/download/",
        pdb_code,
        ".pdb"
      )
      
      download_ok <- tryCatch({
        utils::download.file(
          url = pdb_url,
          destfile = temp_pdb,
          mode = "wb",
          quiet = TRUE
        )
        
        file.exists(temp_pdb) && file.info(temp_pdb)$size > 0
      }, error = function(e) {
        FALSE
      })
      
      validate(
        need(
          download_ok,
          paste0(
            "The PDB file for ",
            pdb_code,
            " could not be downloaded for chain detection."
          )
        )
      )
      
      return(temp_pdb)
    }
    
    NULL
  })
  
  available_pdb_chains <- reactive({
    pdb_path <- pdb_file_for_chains()
    
    chains <- extract_pdb_chains(pdb_path)
    
    validate(
      need(
        length(chains) > 0,
        "No chain identifiers were found in the selected PDB structure."
      )
    )
    
    chains
  })
  
  output$chainselector <- renderUI({
    req(pdbstructure())
    
    chains <- available_pdb_chains()
    
    checkboxGroupInput(
      inputId = "selected_pdb_chains",
      label = "Select chain(s) to display:",
      choices = chains,
      selected = chains,
      inline = TRUE
    )
  })
  
  selected_chain_expression <- reactive({
    req(available_pdb_chains())
    
    selected_chains <- input$selected_pdb_chains
    
    validate(
      need(
        !is.null(selected_chains) && length(selected_chains) > 0,
        "Please select at least one PDB chain."
      )
    )
    
    chain_terms <- vapply(
      selected_chains,
      function(chain_id) {
        if (identical(chain_id, "[blank]")) {
          "^"
        } else {
          paste0(":", chain_id)
        }
      },
      character(1)
    )
    
    paste0(
      "(",
      paste(chain_terms, collapse = " or "),
      ")"
    )
  })
  
  # ------------------------------------------------------------
  # Significant residue mapping
  # ------------------------------------------------------------
  significantresidues <- reactive({
    req(variables())
    
    sequence <- variables()$sequence
    listtestresults <- variables()$listtestresults
    clusteringresults <- variables()$clusteringresults
    
    listtestresults$Start <- as.numeric(listtestresults$Start)
    listtestresults$End <- as.numeric(listtestresults$End)
    
    if (input$clustercoloring == TRUE) {
      sigresidues <- as.numeric(rep(0, str_length(sequence)))
      
      for (i in 1:nrow(clusteringresults)) {
        for (j in clusteringresults[i, 2]:clusteringresults[i, 3]) {
          if (sigresidues[j] == 0) {
            sigresidues[j] <- clusteringresults[i, (timepoints() * 3) + 5]
          } else if (sigresidues[j] != 0 && clusteringresults[i, (timepoints() * 3) + 5] > sigresidues[j]) {
            sigresidues[j] <- clusteringresults[i, (timepoints() * 3) + 5]
          }
        }
      }
    } else {
      sigresidues <- as.numeric(rep(0, str_length(sequence)))
      
      for (i in 1:nrow(listtestresults)) {
        for (j in listtestresults[i, 2]:listtestresults[i, 3]) {
          if (sigresidues[j] == 0) {
            sigresidues[j] <- listtestresults[i, (timepoints() * 2) + 5]
          } else if (sigresidues[j] == 1 && (listtestresults[i, (timepoints() * 2) + 5] == -1 | listtestresults[i, (timepoints() * 2) + 5] == 5)) {
            sigresidues[j] <- 5
          } else if (sigresidues[j] == -1 && (listtestresults[i, (timepoints() * 2) + 5] == 1 | listtestresults[i, (timepoints() * 2) + 5] == 5)) {
            sigresidues[j] <- 5
          }
        }
      }
    }
    
    if (input$clustercoloring == FALSE) {
      return(list(
        all = paste((input$aaoffset + which(sigresidues == 0)), collapse = " or "),
        a = paste((input$aaoffset + which(sigresidues == 5)), collapse = " or "),
        b = paste((input$aaoffset + which(sigresidues == 1)), collapse = " or "),
        c = paste((input$aaoffset + which(sigresidues == -1)), collapse = " or ")
      ))
    } else {
      return(list(
        all = paste((input$aaoffset + which(sigresidues == 0)), collapse = " or "),
        a = paste((input$aaoffset + which(sigresidues == 1)), collapse = " or "),
        b = paste((input$aaoffset + which(sigresidues == 2)), collapse = " or "),
        c = paste((input$aaoffset + which(sigresidues == 3)), collapse = " or ")
      ))
    }
  })
  
  
  # ------------------------------------------------------------
  # 3D structure rendering
  # ------------------------------------------------------------
  output$structure <- renderNGLVieweR({
    req(pdbstructure())
    req(input$structuretype)
    req(input$selected_pdb_chains)
    req(significantresidues())
    
    chain_selection <- selected_chain_expression()
    
    if (input$colorflex == "firebrick2") {
      flex <- "#EE2C2C"
    } else if (input$colorflex == "cyan") {
      flex <- "#00FFFF"
    } else if (input$colorflex == "deeppink") {
      flex <- "#FF1493"
    } else {
      flex <- "#EE2C2C"
    }
    
    if (input$colorprot == "blue") {
      prot <- "#0000FF"
    } else if (input$colorprot == "darkcyan") {
      prot <- "#008B8B"
    } else if (input$colorprot == "chocolate") {
      prot <- "#D2691E"
    } else {
      prot <- "#0000FF"
    }
    
    has_residue_selection <- function(x) {
      !is.null(x) &&
        length(x) > 0 &&
        !is.na(x[1]) &&
        nzchar(trimws(x[1])) &&
        trimws(x[1]) != "none"
    }
    
    restrict_to_selected_chains <- function(residues) {
      if (!has_residue_selection(residues)) {
        return(NULL)
      }
      
      paste0(
        chain_selection,
        " and (",
        residues,
        ")"
      )
    }
    
    residue_a <- significantresidues()$a
    residue_b <- significantresidues()$b
    residue_c <- significantresidues()$c
    
    has_a <- has_residue_selection(residue_a)
    has_b <- has_residue_selection(residue_b)
    has_c <- has_residue_selection(residue_c)
    
    selection_a <- restrict_to_selected_chains(residue_a)
    selection_b <- restrict_to_selected_chains(residue_b)
    selection_c <- restrict_to_selected_chains(residue_c)
    
    viewer <- NGLVieweR(
      pdbstructure(),
      width = "100%"
    ) %>%
      stageParameters(
        backgroundColor = "white",
        zoomSpeed = 1
      )
    
    if (identical(input$structuretype, "surface")) {
      
      viewer <- viewer %>%
        addRepresentation(
          "surface",
          param = list(
            name = "grey_base_structure",
            sele = chain_selection,
            color = "gray",
            opacity = 0.55,
            surfaceType = "av",
            probeRadius = 1.4
          )
        )
      
    } else {
      
      viewer <- viewer %>%
        addRepresentation(
          input$structuretype,
          param = list(
            name = "grey_base_structure",
            sele = chain_selection,
            color = "gray"
          )
        )
    }
    
    add_significant_overlay <- function(
    viewer,
    representation_name,
    selection,
    colour
    ) {
      if (
        is.null(selection) ||
        length(selection) == 0 ||
        is.na(selection) ||
        !nzchar(trimws(selection)) ||
        identical(trimws(selection), "none")
      ) {
        return(viewer)
      }
      
      if (identical(input$structuretype, "surface")) {
        
        surface_colour <- tryCatch(
          to_hex_color(colour),
          error = function(e) colour
        )
        
        viewer %>%
          addRepresentation(
            "surface",
            param = list(
              name = representation_name,
              sele = selection,
              colorScheme = "uniform",
              colorValue = surface_colour,
              opacity = 1
            )
          )
        
      } else {
        
        viewer %>%
          addRepresentation(
            input$structuretype,
            param = list(
              name = representation_name,
              sele = selection,
              color = colour
            )
          )
      }
    }
    
    if (!isTRUE(input$clustercoloring)) {
      
      if (has_a) {
        viewer <- add_significant_overlay(
          viewer = viewer,
          representation_name = "mixed_residues",
          selection = selection_a,
          colour = "yellow"
        )
      }
      
      if (has_b) {
        viewer <- add_significant_overlay(
          viewer = viewer,
          representation_name = "deprotected_residues",
          selection = selection_b,
          colour = flex
        )
      }
      
      if (has_c) {
        viewer <- add_significant_overlay(
          viewer = viewer,
          representation_name = "protected_residues",
          selection = selection_c,
          colour = prot
        )
      }
      
    } else {
      
      if (has_a) {
        viewer <- add_significant_overlay(
          viewer = viewer,
          representation_name = "negligible_effects",
          selection = selection_a,
          colour = "gray"
        )
      }
      
      if (has_b) {
        viewer <- add_significant_overlay(
          viewer = viewer,
          representation_name = "intermediate_effects",
          selection = selection_b,
          colour = input$colorint
        )
      }
      
      if (has_c) {
        viewer <- add_significant_overlay(
          viewer = viewer,
          representation_name = "strong_effects",
          selection = selection_c,
          colour = input$colorstr
        )
      }
    }
    
    viewer <- viewer %>%
      setQuality("high") %>%
      setSpin(isTRUE(input$spinstructure))
    
    if (identical(input$structuretype, "surface")) {
      viewer <- viewer %>%
        zoomMove(
          chain_selection,
          chain_selection,
          0,
          -20
        )
    }
    
    viewer
  })
  
  output$hrline <- renderUI({
    req(pdbstructure())
    hr(style = "border-top: 1px solid #000000;")
  })
  
  output$representation <- renderUI({
    req(pdbstructure())
    shinyjs::show("3dtoggles")
    selectInput("structuretype", label = "Select Representation", choices = c("ball+stick", "surface", "cartoon"), selected = "cartoon")
  })
  
  output$spinbox <- renderUI({
    req(pdbstructure())
    materialSwitch("spinstructure", label = "Spin", value = TRUE, status = "primary")
  })
  
  output$structureoffset <- renderUI({
    req(pdbstructure())
    numericInput("aaoffset", label = "Amino acid offset", value = 0, min = -50, max = 50, step = 1)
  })
  
  observeEvent(input$spinstructure, {
    NGLVieweR_proxy("structure", session = session) %>% updateSpin(input$spinstructure)
  })
  
  output$snapshot <- renderUI({
    req(pdbstructure())
    actionButton("screenshot", "Save screenshot")
  })
  
  # ------------------------------------------------------------
  # FASTA and PDB sequence preview
  # ------------------------------------------------------------
  output$sequenceoffset <- renderUI({
    req(pdbstructure(), variables())
    
    sequence <- as.character(variables()$sequence)
    sequence <- gsub(" ", "", sequence)
    
    short_sequence <- substr(sequence, 1, 50)
    if (nchar(sequence) > 50) {
      short_sequence <- paste0(short_sequence, "...")
    }
    
    tags$div(
      style = "display: flex; align-items: flex-start; font-family: monospace; font-size: 13px;",
      tags$div(
        "FASTA:",
        style = "font-weight: bold; width: 60px; flex-shrink: 0;"
      ),
      tags$div(
        short_sequence,
        style = "white-space: pre-wrap; word-break: break-all;"
      )
    )
  })
  
  output$pdbsequence <- renderUI({
    req(pdbstructure(), variables(), input$structure_sequence, input$aaoffset)
    
    offset <- as.integer(input$aaoffset)
    if (is.na(offset)) offset <- 0
    
    pdb_seq <- paste(as.character(input$structure_sequence), collapse = "")
    pdb_seq <- gsub(" ", "", pdb_seq)
    
    if (offset >= 0) {
      shifted_pdb_seq <- paste0(strrep(" ", offset), pdb_seq)
    } else {
      shift_left <- abs(offset)
      if (shift_left < nchar(pdb_seq)) {
        shifted_pdb_seq <- substr(pdb_seq, shift_left + 1, nchar(pdb_seq))
      } else {
        shifted_pdb_seq <- ""
      }
    }
    
    short_sequence <- substr(shifted_pdb_seq, 1, 50)
    if (nchar(shifted_pdb_seq) > 50) {
      short_sequence <- paste0(short_sequence, "...")
    }
    
    tags$div(
      style = "display: flex; align-items: flex-start; font-family: monospace; font-size: 13px;",
      tags$div(
        "PDB:",
        style = "font-weight: bold; width: 60px; flex-shrink: 0;"
      ),
      tags$div(
        short_sequence,
        style = "white-space: pre;"
      )
    )
  })
  
  # ------------------------------------------------------------
  # Structure screenshot and PyMOL export
  # ------------------------------------------------------------
  observeEvent(input$screenshot, {
    req(pdbstructure())
    
    NGLVieweR_proxy("structure") %>%
      snapShot(
        fileName = "Structurescreenshot.PNG",
        param = list(
          antialias = TRUE,
          trim = FALSE,
          transparent = FALSE,
          scale = 2
        )
      )
  }, ignoreInit = TRUE)
  
  output$pymolbutton <- renderUI({
    req(pdbstructure())
    downloadButton("pymolscript", "Download pymol script")
  })
  
  observe({
    if (input$clustercoloring == TRUE) {
      showModal(modalDialog(
        title = "IMPORTANT!",
        "When coloring using clustering results, colors indicate if the peptides have an intermediate or strong effect. Colors DO NOT indicate protection or deprotection",
        footer = NULL,
        easyClose = TRUE
      ))
    }
  })
  
  pymoloutput <- reactive({
    req(pdbstructure())
    req(significantresidues())
    
    if (input$clustercoloring == TRUE) {
      colorstr <- col2rgb(input$colorstr)
      colorstr <- paste0("[", colorstr[1], ",", colorstr[2], ",", colorstr[3], "]")
      colorint <- col2rgb(input$colorint)
      colorint <- paste0("[", colorint[1], ",", colorint[2], ",", colorint[3], "]")
    }
    
    significantresidues <- significantresidues()
    export <- data.frame()
    
    mixed <- gsub(" or ", "+", significantresidues$a)
    deprotected <- gsub(" or ", "+", significantresidues$b)
    protected <- gsub(" or ", "+", significantresidues$c)
    
    export[1, 1] <- "hide everything"
    export[2, 1] <- "show cartoon"
    export[3, 1] <- "color gray,all"
    
    if (input$clustercoloring == TRUE) {
      export[4, 1] <- paste0("set_color strong, ", colorstr)
      export[5, 1] <- paste0("select strongeffects, (i. ", protected, ")")
      export[6, 1] <- "color strong, strongeffects"
      export[7, 1] <- paste0("set_color inter, ", colorint)
      export[8, 1] <- paste0("select intermediateeffects, (i. ", deprotected, ")")
      export[9, 1] <- "color inter, intermediateeffects"
      export[10, 1] <- paste0("select negligibleeffects, (i. ", mixed, ")")
      export[11, 1] <- "color gray, negligibleeffects"
      export[12, 1] <- "deselect"
    } else {
      export[4, 1] <- paste0("select mixedpep, (i. ", mixed, ")")
      export[5, 1] <- "color yellow, mixedpep"
      
      if (input$colorflex == "firebrick2") {
        flexcode <- "[238,44,44]"
      } else if (input$colorflex == "cyan") {
        flexcode <- "[0,255,255]"
      } else if (input$colorflex == "deeppink") {
        flexcode <- "[255,20,147]"
      } else {
        flexcode <- "[238,44,44]"
      }
      
      export[6, 1] <- paste0("set_color deprotected, ", flexcode)
      export[7, 1] <- paste0("select deprotectedpep, (i. ", deprotected, ")")
      export[8, 1] <- "color deprotected, deprotectedpep"
      
      if (input$colorprot == "blue") {
        protcode <- "[0,0,255]"
      } else if (input$colorprot == "darkcyan") {
        protcode <- "[0,139,139]"
      } else if (input$colorprot == "chocolate") {
        protcode <- "[210,105,30]"
      } else {
        protcode <- "[0,0,255]"
      }
      
      export[9, 1] <- paste0("set_color protected, ", protcode)
      export[10, 1] <- paste0("select protectedpep, (i. ", protected, ")")
      export[11, 1] <- "color protected, protectedpep"
      export[12, 1] <- "deselect"
    }
    
    return(export)
  })
  
  output$pymolscript <- downloadHandler(
    filename = function() {
      paste0("Pymol script.pml")
    },
    content = function(file) {
      write.table(pymoloutput(), file, na = "", row.names = FALSE, col.names = FALSE, quote = FALSE)
    }
  )
  
  # ------------------------------------------------------------
  # Results workbook and table
  # ------------------------------------------------------------
  output$datadownload <- renderUI({
    req(variables())
    downloadButton("exportbutton", "Export results")
  })
  
  exportdata <- reactive({
    req(variables())
    req(realfit())
    
    app_status("Exporting results workbook...")
    
    pr <- make_progress(
      session = session,
      message = "Exporting data...",
      max = 1
    )
    
    on.exit({
      pr$close()
      app_status("Ready")
    }, add = TRUE)
    
    pepcharge <- initialdata()$pepcharge
    HDXdatastates <- variables()$HDXdatastates
    clusteringresults <- variables()$clusteringresults
    listtestresults <- variables()$listtestresults
    parameters <- variables()$parameters
    threshold <- variables()$threshold
    
    parameters[3, 1] <- paste0("Positive deltaD values (State2-State ref) means increase in flexibility by state 2 compared to the reference (Peptides colored ", input$colorflex, ")")
    parameters[4, 1] <- paste0("Negative deltaD values (State2-State ref) means increase in protection by state 2 (Peptides colored ", input$colorprot, ")")
    
    pr$set(value = 0.20, detail = "Preparing state tables")
    
    for (i in 1:2) {
      HDXdatastates[[i]] <- cbind(
        HDXdatastates[[i]][, 1:5],
        pepcharge,
        HDXdatastates[[i]][, 6:((timepoints() * replicates()) + (timepoints() * 2) + 5)]
      )
    }
    
    wb <<- openxlsx::createWorkbook()
    
    pr$set(value = 0.40, detail = "Writing worksheets")
    
    openxlsx::addWorksheet(wb, paste("State 1", HDXdatastates[[1]][1, 1], "(Ref)"))
    openxlsx::writeData(wb, paste("State 1", HDXdatastates[[1]][1, 1], "(Ref)"), HDXdatastates[[1]])
    
    openxlsx::addWorksheet(wb, paste("State 2", as.character(HDXdatastates[[2]][1, 1])))
    openxlsx::writeData(wb, paste("State 2", as.character(HDXdatastates[[2]][1, 1])), HDXdatastates[[2]])
    
    openxlsx::addWorksheet(wb, "Statistical parameters")
    openxlsx::writeData(wb, "Statistical parameters", parameters)
    
    openxlsx::addWorksheet(wb, "Statistics 2 vs ref")
    listtestresults$SignificantResults[listtestresults$SignificantResults == 5] <- "check"
    openxlsx::writeData(wb, "Statistics 2 vs ref", listtestresults)
    
    openxlsx::addWorksheet(wb, paste("Clustering", 2, "vs ref"))
    openxlsx::writeData(wb, paste("Clustering", 2, "vs ref"), clusteringresults)
    
    style1 <- openxlsx::createStyle(fontColour = input$colorflex)
    style2 <- openxlsx::createStyle(fontColour = input$colorprot)
    style3 <- openxlsx::createStyle(fontColour = "yellow3")
    style4 <- openxlsx::createStyle(fontColour = input$colorprot, textDecoration = "bold")
    style5 <- openxlsx::createStyle(fontColour = input$colorflex, textDecoration = "bold")
    
    pr$set(value = 0.60, detail = "Writing fitting outputs")
    
    if (realfit() == 2) {
      peptide <- c()
      for (i in 1:length(fitting()$kinetics)) {
        peptide <- append(peptide, fitting()$kinetics[[i]]$data$rowname[1])
      }
      
      openxlsx::addWorksheet(wb, "Fitting parameters")
      openxlsx::writeData(wb, "Fitting parameters", cbind(fitting()$fittingparameters, peptide))
      
      table <- data.frame()
      summary <- fitting()$summary
      
      for (k in 1:length(fitting()$kinetics)) {
        null <- data.frame(coef(summary[[k]]$null), check.names = FALSE)
        null$variable <- substr(rownames(null), 1, 1)
        null <- null %>% select(variable, everything())
        null[, 6] <- "Null"
        colnames(null)[6] <- "State"
        
        for (l in 1:states()) {
          df <- data.frame(coef(summary[[k]][[l + 1]]), check.names = FALSE)
          df$variable <- substr(rownames(df), 1, 1)
          df <- df %>% select(variable, everything())
          df[, 6] <- paste0("State", l)
          colnames(df)[6] <- "State"
          null <- rbind.fill(null, df)
        }
        
        null <- null %>% unite("variable", c(variable, State), remove = TRUE)
        null <- pivot_wider(null, names_from = variable, values_from = c(Estimate, "Std. Error", "t value", "Pr(>|t|)"))
        table <- rbind.fill(table, null)
      }
      
      openxlsx::addWorksheet(wb, "Calculated parameters")
      openxlsx::writeData(wb, "Calculated parameters", cbind(peptide, table))
    }
    
    pr$set(value = 0.80, detail = "Applying workbook styling")
    
    openxlsx::addStyle(wb, sheet = "Statistical parameters", style = style1, rows = 4, cols = 1, gridExpand = TRUE)
    openxlsx::addStyle(wb, sheet = "Statistical parameters", style = style2, rows = 5, cols = 1, gridExpand = TRUE)
    openxlsx::addStyle(wb, sheet = "Statistical parameters", style = style3, rows = 6, cols = 1, gridExpand = TRUE)
    
    for (j in 1:nrow(listtestresults)) {
      if (listtestresults$SignificantResults[j] == "-1") {
        openxlsx::addStyle(wb, sheet = paste("Statistics", 2, "vs ref"), style = style2, rows = j + 1, cols = 1:ncol(listtestresults), gridExpand = TRUE)
      } else if (listtestresults$SignificantResults[j] == "1") {
        openxlsx::addStyle(wb, sheet = paste("Statistics", 2, "vs ref"), style = style1, rows = j + 1, cols = 1:ncol(listtestresults), gridExpand = TRUE)
      } else if (listtestresults$SignificantResults[j] == "check") {
        openxlsx::addStyle(wb, sheet = paste("Statistics", 2, "vs ref"), style = style3, rows = j + 1, cols = 1:ncol(listtestresults), gridExpand = TRUE)
      }
    }
    
    for (i in 1:nrow(listtestresults)) {
      for (j in 1:timepoints()) {
        if (!is.na(listtestresults[i, (2 * j) + 3]) && !is.na(listtestresults[i, (2 * j) + 4])) {
          if (listtestresults[i, (2 * j) + 3] >= threshold && listtestresults[i, (2 * j) + 4] < significancelevel()) {
            openxlsx::addStyle(wb, sheet = paste("Statistics", 2, "vs ref"), style = style5, rows = i + 1, cols = (((2 * j) + 3):((2 * j) + 4)))
          } else if (listtestresults[i, (2 * j) + 3] <= -threshold && listtestresults[i, (2 * j) + 4] < significancelevel()) {
            openxlsx::addStyle(wb, sheet = paste("Statistics", 2, "vs ref"), style = style4, rows = i + 1, cols = (((2 * j) + 3):((2 * j) + 4)))
          }
        }
      }
    }
    
    pr$set(value = 1, detail = "Done")
    app_status("Workbook export prepared")
    
    return(wb)
  })
  
  output$tableresults <- renderUI({
    req(variables())
    DT::DTOutput("outputresults")
  })
  
  output$outputresults <- DT::renderDT({
    req(variables())
    
    listtestresults <- variables()$listtestresults
    listtestresults$SignificantResults[listtestresults$SignificantResults == 5] <- "check"
    
    tbl <- round_df(listtestresults, digits = 3)
    
    DT::datatable(
      tbl,
      rownames = FALSE,
      filter = "top",
      selection = list(
        mode = "single",
        target = "row"
      ),
      extensions = c("Buttons", "Scroller"),
      options = list(
        dom = "Bfrtip",
        buttons = c("copy", "csv", "excel"),
        pageLength = 10,
        lengthMenu = c(10, 25, 50, 100),
        scrollX = TRUE,
        deferRender = TRUE,
        scrollY = 400,
        scroller = TRUE,
        autoWidth = TRUE,
        
        initComplete = DT::JS(
          "function(settings, json) {",
          "  var container = $(this.api().table().container());",
          "  container.css({'font-size': '11px'});",
          "  container.find('table.dataTable thead th').css({",
          "    'font-size': '11px',",
          "    'padding': '6px 8px'",
          "  });",
          "  container.find('table.dataTable tbody td').css({",
          "    'font-size': '11px',",
          "    'padding': '4px 8px'",
          "  });",
          "  container.find('table.dataTable thead input').css({",
          "    'font-size': '11px',",
          "    'height': '26px',",
          "    'padding': '3px 5px'",
          "  });",
          "  container.find('.dt-button').css({",
          "    'font-size': '11px',",
          "    'padding': '4px 8px'",
          "  });",
          "}"
        )
      )
    )
  }, server = FALSE)
  
  output$exportbutton <- downloadHandler(
    filename = function() {
      paste0("HDX Analysis results.xlsx")
    },
    content = function(file) {
      openxlsx::saveWorkbook(exportdata(), file)
    }
  )
  
  # ------------------------------------------------------------
  # Export all plots
  # ------------------------------------------------------------
  output$allplotsdownload <- renderUI({
    req(variables())
    actionButton("exportallaction", "Download all plots", icon = icon("download"))
  })
  
  document2 <- reactive({
    volcano <- volcanoplot() + ggtitle("Statistical analysis")+ theme(plot.title = element_text(hjust = 0.5))
    histogram_plot <- NULL
    if (input$clusteringsel == TRUE) histogram_plot <- histogram()
    woodsplots_obj <- woodsplots()
    woods <- woodsbytimepoint()
    digestion_obj <- digestion()
    peptide <- peptidemap()
    
    return(list(
      volcano = volcano,
      histogram = histogram_plot,
      woodsplots = woodsplots_obj,
      digestion = digestion_obj,
      peptide = peptide,
      woods = woods
    ))
  })
  
  observeEvent(input$exportallaction, {
    
    showModal(
      modalDialog(
        title = tags$span(
          id = "export_modal_title",
          "Please wait. Creating your document..."
        ),
        easyClose = FALSE,
        
        modalButton("Cancel"),
        downloadButton(
          "exportallplotsbutton",
          "Download all plots"
        ),
        
        footer = NULL
      )
    )
    
    shinyjs::disable(id = "exportallplotsbutton")
    
    if (realfit() == 2) {
      kineticdocument()
    }
    
    allplots()
    document2()
    
    shinyjs::enable(id = "exportallplotsbutton")
    
    shinyjs::html(
      id = "export_modal_title",
      html = paste0(
        "<span style='color:#228B22;'>",
        "<i class='fa fa-check-circle'></i> ",
        "Your document is ready!",
        "</span>"
      )
    )
  })
  
  output$exportallplotsbutton <- downloadHandler(
    filename = "All plots.pdf",
    content = function(file) {
      app_status("Exporting all plots...")
      
      pr <- make_progress(
        session = session,
        message = "Working...",
        max = 1,
        button_ids = c("exportallplotsbutton")
      )
      
      on.exit({
        pr$close()
        app_status("Ready")
      }, add = TRUE)
      
      pdf(paste0(file, ".7x7"), width = 7, height = 7)
      print(document2()$volcano)
      pr$set(value = 1 / 7, detail = "Exported volcano plot")
      
      if (input$clusteringsel == TRUE && !is.null(document2()$histogram)) {
        print(document2()$histogram)
      }
      
      print(document2()$woodsplots)
      print(marrangeGrob(document2()$woods, nrow = timepoints(), ncol = 1, top = "Woods-plot by timepoint"))
      pr$set(value = 2 / 7, detail = "Exported Woods plots")
      
      print(digestion()$plot)
      dev.off()
      
      # ------------------------------------------------------------
      # Export the compact summary peptide map
      # ------------------------------------------------------------
      pdf(
        paste0(file, ".peptide_summary"),
        width = 14,
        height = 3.5
      )
      
      print(
        document2()$peptide$summary
      )
      
      dev.off()
      
      sequence <- paste0(
        as.character(variables()$sequence),
        collapse = ""
      )
      
      sequence <- gsub(
        "\\s+",
        "",
        sequence
      )
      
      number_of_sections <- ceiling(
        stringr::str_length(sequence) / 100
      )
      
      detailed_map_height <- max(
        7,
        number_of_sections * 1.6
      )
      
      pdf(
        paste0(file, ".peptide_detail"),
        width = 14,
        height = detailed_map_height
      )
      
      print(
        document2()$peptide$peptidemap
      )
      
      dev.off()
      
      pr$set(
        value = 3 / 7,
        detail = "Exported summary and detailed peptide maps"
      )
      
      pdf(paste0(file, ".8x11"), width = 8, height = 11)
      pr$set(value = 4 / 7, detail = "Exporting uptake plots")
      print(marrangeGrob(allplots(), nrow = 4, ncol = 2, top = NULL))
      dev.off()
      
      if (realfit() == 2) {
        pdf(paste0(file, ".14x8"), width = 14, height = 8)
        print(kineticdocument())
        dev.off()
      }
      
      pr$set(value = 5 / 7, detail = "Combining PDF outputs")
      
      qpdf::pdf_subset(
        paste0(file, ".8x11"),
        pages = 2:(qpdf::pdf_length(paste0(file, ".8x11"))),
        output = paste0(file, ".8")
      )
      
      if (realfit() == 1) {
        
        temporary_pdfs <- paste0(
          file,
          c(
            ".7x7",
            ".peptide_summary",
            ".peptide_detail",
            ".8"
          )
        )
        
      } else {
        
        temporary_pdfs <- paste0(
          file,
          c(
            ".7x7",
            ".peptide_summary",
            ".peptide_detail",
            ".8",
            ".14x8"
          )
        )
      }
      
      qpdf::pdf_combine(
        input = temporary_pdfs,
        output = file
      )
      
      file.remove(
        temporary_pdfs
      )
      file.remove(
        paste0(file, ".8x11")
      )
      pr$set(value = 1, detail = "Done")
      app_status("All plots exported")
    }
  )
  
  # ------------------------------------------------------------
  # Visitor banner and navigation
  # ------------------------------------------------------------
  output$visitor_banner <- renderUI({
    visitors <- visitors_data()
    
    if (nrow(visitors) == 0) {
      return(tags$div(class = "visitor-banner"))
    }
    
    visitors <- visitors[order(-visitors$visits), ]
    
    tags$div(
      class = "visitor-banner",
      lapply(seq_len(nrow(visitors)), function(i) {
        tags$span(
          class = "visitor-item",
          tags$img(
            src = flag_img_url(visitors$country_code[i]),
            height = "16px",
            style = "border:1px solid #ddd; border-radius:2px;"
          ),
          tags$span(
            style = "font-size: 12px; font-weight: 600;",
            visitors$visits[i]
          )
        )
      })
    )
  })
  observeEvent(input$go_input, {
    updateTabItems(session, "tabs", selected = "input_dash")
  })
  
  observeEvent(input$go_faq, {
    updateTabItems(session, "tabs", selected = "faq_dash")
  })
  
  observe({
    req(input$intro_doc)
    
    shinyjs::runjs(sprintf(
      "document.getElementById('intro_pdf_viewer').src = '%s';",
      input$intro_doc
    ))
  })
  
  # ------------------------------------------------------------
  # Citation download and dialog
  # ------------------------------------------------------------
  output$download_citation_endnote <- downloadHandler(
    filename = function() {
      "Kingfisher_HDX_MS_Citation.ris"
    },
    content = function(file) {
      ris_lines <- c(
        "TY  - JOUR",
        "T1  - Kingfisher: An open-sourced web-based platform for the analysis of hydrogen exchange mass spectrometry data",
        "AU  - McLaughlin, Nolan K.",
        "AU  - Rincon Pabon, Juan P.",
        "AU  - Gies, Samantha",
        "AU  - Dastvan, Reza",
        "AU  - Gross, Michael L.",
        "Y1  - 2025/04/01",
        "PY  - 2025",
        "DA  - 2025/04/01",
        "DO  - 10.1002/pro.70096",
        "T2  - Protein Science",
        "JF  - Protein Science",
        "JO  - Protein Science",
        "JA  - Protein Science",
        "SP  - e70096",
        "VL  - 34",
        "IS  - 4",
        "KW  - HDX statistics",
        "KW  - hydrogen–deuterium exchange mass spectrometry",
        "KW  - open-source software",
        "KW  - protein",
        "KW  - R programming",
        "KW  - structural proteomics",
        "PB  - John Wiley & Sons, Ltd",
        "SN  - 0961-8368",
        "UR  - https://doi.org/10.1002/pro.70096",
        "Y2  - 2026/06/22",
        paste0(
          "N2  - Abstract Hydrogen-deuterium exchange mass spectrometry (HDX-MS) is now a critical tool in molecular biology and structural proteomics. ",
          "It is routinely used to probe protein and conformational dynamics through a well-established experiment where amide hydrogens exchange with deuterium atoms in a buffer containing D2O. ",
          "Although there have been numerous advances in the field, data analysis still poses challenges mainly due to the need for manual curation of the data and the lack of standardized statistics and accessible software. ",
          "In response, we developed Kingfisher, an open-source, user-friendly, web-based solution that facilitates downstream analysis using well-established statistics and provides advanced high-resolution representations of the HDX results. ",
          "Kingfisher is able to read data directly as exported from common software packages and usually takes less than a minute to run the analysis, without the need to download the raw code or install any software. ",
          "We foresee Kingfisher as a valuable tool for both newcomers and experts in the field of Hydrogen Exchange Mass Spectrometry. ",
          "Kingfisher is available to all users as an interactive web application at https://kingfisher.wustl.edu/."
        ),
        "ER  -"
      )
      writeLines(ris_lines, file, useBytes = TRUE)
    }
  )
  
  observeEvent(input$show_citation, {
    showModal(
      modalDialog(
        title = "How to cite Kingfisher HDX-MS",
        easyClose = TRUE,
        size = "l",
        footer = tagList(
          downloadButton("download_citation_endnote", "Download for EndNote"),
          modalButton("Close")
        ),
        
        tags$p(
          "If you use Kingfisher HDX-MS in your work, please cite the manuscript below:"
        ),
        
        tags$div(
          class = "instruction-card",
          tags$p(tags$b("Plain-text citation")),
          tags$pre(
            "McLaughlin NK, Rincon Pabon JP, Gies S, Dastvan R, Gross ML. Kingfisher: An open-sourced web-based platform for the analysis of hydrogen exchange mass spectrometry data. Protein Science. 2025;34(4):e70096. https://doi.org/10.1002/pro.70096"
          )
        ),
        
        tags$div(
          class = "instruction-card",
          tags$p(tags$b("DOI")),
          tags$a(
            href = "https://doi.org/10.1002/pro.70096",
            target = "_blank",
            "https://doi.org/10.1002/pro.70096"
          )
        ),
        
        tags$div(
          class = "instruction-card",
          tags$p(tags$b("BibTeX")),
          tags$pre(
            "@article{https://doi.org/10.1002/pro.70096,
author = {McLaughlin, Nolan K. and Rincon Pabon, Juan P. and Gies, Samantha and Dastvan, Reza and Gross, Michael L.},
title = {Kingfisher: An open-sourced web-based platform for the analysis of hydrogen exchange mass spectrometry data},
journal = {Protein Science},
volume = {34},
number = {4},
pages = {e70096},
keywords = {HDX statistics, hydrogen–deuterium exchange mass spectrometry, open-source software, protein, R programming, structural proteomics},
doi = {https://doi.org/10.1002/pro.70096},
url = {https://onlinelibrary.wiley.com/doi/abs/10.1002/pro.70096},
eprint = {https://onlinelibrary.wiley.com/doi/pdf/10.1002/pro.70096},
abstract = {Abstract Hydrogen–deuterium exchange mass spectrometry (HDX-MS) is now a critical tool in molecular biology and structural proteomics. It is routinely used to probe protein and conformational dynamics through a well-established experiment where amide hydrogens exchange with deuterium atoms in a buffer containing D2O. Although there have been numerous advances in the field, data analysis still poses challenges mainly due to the need for manual curation of the data and the lack of standardized statistics and accessible software. In response, we developed Kingfisher, an open-source, user-friendly, web-based solution that facilitates downstream analysis using well-established statistics and provides advanced high-resolution representations of the HDX results. Kingfisher is able to read data directly as exported from common software packages and usually takes less than a minute to run the analysis, without the need to download the raw code or install any software. We foresee Kingfisher as a valuable tool for both newcomers and experts in the field of Hydrogen Exchange Mass Spectrometry. Kingfisher is available to all users as an interactive web application at https://kingfisher.wustl.edu/.},
year = {2025}
}

"
          )
        )
      )
    )
  })
  
  
}