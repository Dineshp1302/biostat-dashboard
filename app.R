required <- c("shiny", "bslib", "ggplot2", "survival", "DT", "readxl", "scales")
missing_pkgs <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs)) {
  stop("Install the missing packages first:\n  install.packages(c(",
       paste0('"', missing_pkgs, '"', collapse = ", "), "))", call. = FALSE)
}

library(shiny)
library(bslib)
library(ggplot2)
library(survival)
library(DT)

options(shiny.maxRequestSize = 50 * 1024^2)  # allow uploads up to 50 MB

# Sample data: simulated two-arm hypertension trial

make_sample <- function(n = 240, seed = 2026) {
  set.seed(seed)
  group <- factor(rep(c("Control", "Treatment"), length.out = n),
                  levels = c("Control", "Treatment"))
  trt   <- group == "Treatment"
  age   <- pmin(pmax(round(rnorm(n, 58, 10)), 30), 85)
  sex   <- factor(ifelse(runif(n) < 0.48, "Female", "Male"))
  bmi   <- round(rnorm(n, 28, 4.5), 1)
  site  <- factor(sample(c("Boston", "Chicago", "Denver", "Atlanta"), n, replace = TRUE))
  baseline_sbp <- round(152 + 0.3 * (age - 58) + rnorm(n, 0, 12))
  sbp_change   <- round(ifelse(trt, -14, -6) + 0.15 * (baseline_sbp - 152) -
                          0.1 * (age - 58) + rnorm(n, 0, 9), 1)
  response <- factor(ifelse(sbp_change <= -10, "Yes", "No"), levels = c("No", "Yes"))
  rate     <- 0.03 * ifelse(trt, 0.6, 1) * exp(0.03 * (age - 58))
  t_event  <- rexp(n, rate)
  t_cens   <- runif(n, 6, 36)
  time_months <- round(pmin(t_event, t_cens, 36), 1)
  event       <- as.integer(t_event <= pmin(t_cens, 36))
  data.frame(id = seq_len(n), group, age, sex, bmi, site, baseline_sbp,
             sbp_change, response, time_months, event)
}

# Helpers
PAL <- c("#1F6F8B", "#8A3B78", "#C08A1E", "#3E7D4E", "#5A5FB0", "#B0503C")
pal_for <- function(k) rep(PAL, length.out = k)

n_unique  <- function(x) length(unique(x[!is.na(x)]))
num_cols  <- function(df) names(df)[vapply(df, is.numeric, logical(1))]
cat_cols  <- function(df) names(df)[vapply(df, function(x) { u <- n_unique(x); u >= 2 && u <= 12 }, logical(1))]
bin_cols  <- function(df) names(df)[vapply(df, function(x) n_unique(x) == 2, logical(1))]
is_id_col <- function(df, n) {
  x <- df[[n]]
  is.numeric(x) && grepl("(^|_)id$|^id|patient|subject", n, ignore.case = TRUE) &&
    n_unique(x) == sum(!is.na(x))
}

fmt_p <- function(p) {
  if (is.na(p)) return("p unavailable")
  if (p < 0.001) "p < 0.001" else sprintf("p = %.3f", p)
}
fmt_a    <- function(a) format(signif(a, 2), scientific = FALSE, drop0trailing = TRUE)
conf_lab <- function(a) paste0(format(signif((1 - a) * 100, 4), drop0trailing = TRUE), "%")
f2 <- function(x, d = 2) {
  x <- as.numeric(x)
  out <- formatC(x, format = "f", digits = d, big.mark = ",")
  out[is.infinite(x)] <- ifelse(x[is.infinite(x)] > 0, "\u221e", "\u2212\u221e")
  out[is.na(x)] <- "\u2013"
  sub("^-", "\u2212", out)
}

# Turn an event column into 1 = event, 0 = censored
event_vector <- function(x) {
  yes <- c("1", "yes", "y", "true", "event", "dead", "died", "death",
           "deceased", "failure", "relapse")
  v <- tolower(trimws(as.character(x)))
  if (any(v %in% yes, na.rm = TRUE)) return(ifelse(is.na(x), NA_integer_, as.integer(v %in% yes)))
  u <- sort(unique(x[!is.na(x)]))
  if (length(u) == 2) return(ifelse(is.na(x), NA_integer_, as.integer(x == u[2])))
  rep(NA_integer_, length(x))
}
event_label <- function(x) {
  ev <- event_vector(x)
  vals <- unique(as.character(x[!is.na(ev) & ev == 1]))
  if (length(vals)) paste(vals, collapse = ", ") else "none"
}

describe <- function(x, a) {
  x <- x[!is.na(x)]
  n <- length(x)
  if (n == 0) return(NULL)
  m  <- mean(x)
  s  <- if (n > 1) sd(x) else NA
  tc <- if (n > 1) qt(1 - a / 2, n - 1) else NA
  se <- s / sqrt(n)
  data.frame(n = n, mean = m, sd = s, median = median(x),
             q1 = quantile(x, .25, names = FALSE), q3 = quantile(x, .75, names = FALSE),
             min = min(x), max = max(x), lo = m - tc * se, hi = m + tc * se)
}

stats_table <- function(d, y, a) {
  rows <- lapply(levels(d$.g), function(l) {
    s <- describe(d[[y]][d$.g == l], a)
    if (is.null(s)) return(NULL)
    data.frame(Group = l, n = s$n, Mean = f2(s$mean), SD = f2(s$sd), Median = f2(s$median),
               IQR = paste(f2(s$q1), "\u2013", f2(s$q3)),
               Range = paste(f2(s$min), "\u2013", f2(s$max)),
               CI = paste(f2(s$lo), "to", f2(s$hi)), check.names = FALSE)
  })
  out <- do.call(rbind, rows)
  names(out)[names(out) == "CI"] <- paste(conf_lab(a), "CI (mean)")
  out
}

split_num <- function(df, y, g) {
  has_g <- isTruthy(g) && g %in% names(df)
  keep  <- !is.na(df[[y]]) & (if (has_g) !is.na(df[[g]]) else TRUE)
  d <- df[keep, , drop = FALSE]
  d$.g <- if (has_g) droplevels(factor(d[[g]])) else factor(rep("All", nrow(d)))
  d
}

# Result card with a log-scale p-value gauge and the alpha line
result_card <- function(title, p, alpha, detail) {
  sig <- !is.na(p) && p < alpha
  pos <- function(v) (log10(max(v, 1e-6)) + 6) / 6 * 100
  div(class = paste("result", if (sig) "is-sig" else "is-ns"),
      div(class = "result-head",
          h5(title),
          span(class = "verdict",
               sprintf("%s at \u03b1 = %s", if (sig) "Significant" else "Not significant", fmt_a(alpha)))),
      div(class = "pline",
          span(class = "pval", fmt_p(p)),
          div(class = "gauge", title = "p-value on a log scale; the dark line is \u03b1",
              div(class = "gauge-sig",   style = sprintf("width:%.1f%%", pos(alpha))),
              div(class = "gauge-alpha", style = sprintf("left:%.1f%%", pos(alpha))),
              div(class = "gauge-dot",   style = sprintf("left:%.1f%%", pos(ifelse(is.na(p), 1, p)))),
              div(class = "gauge-labels", span("10\u207b\u2076"), span("10\u207b\u2074"),
                  span("0.01"), span("1")))),
      p(class = "detail", HTML(detail)))
}

# Simple HTML table that can highlight significant rows
html_table <- function(df, sig = NULL) {
  tags$div(class = "table-wrap",
    tags$table(class = "table table-sm bench",
      tags$thead(tags$tr(lapply(names(df), tags$th))),
      tags$tbody(lapply(seq_len(nrow(df)), function(i) {
        tags$tr(class = if (!is.null(sig) && isTRUE(sig[i])) "sig-row",
                lapply(df[i, ], function(v) tags$td(as.character(v))))
      }))))
}

theme_bench <- function() {
  theme_minimal(base_size = 13, base_family = "") +
    theme(panel.grid.minor = element_blank(),
          panel.grid.major.x = element_blank(),
          legend.position = "top",
          legend.title = element_blank(),
          axis.title = element_text(colour = "#5B6875"),
          plot.caption = element_text(colour = "#5B6875", size = 10))
}

# Kaplan–Meier data from a survfit object, with time 0 rows added
km_df <- function(fit, lv) {
  st <- if (is.null(fit$strata)) rep(lv[1], length(fit$time))
        else sub("^grp=", "", rep(names(fit$strata), fit$strata))
  d <- data.frame(strata = st, time = fit$time, surv = fit$surv,
                  lower = fit$lower, upper = fit$upper, n.censor = fit$n.censor)
  d$lower[is.na(d$lower)] <- d$surv[is.na(d$lower)]
  d$upper[is.na(d$upper)] <- d$surv[is.na(d$upper)]
  d <- do.call(rbind, lapply(split(d, d$strata), function(s)
    rbind(data.frame(strata = s$strata[1], time = 0, surv = 1, lower = 1, upper = 1, n.censor = 0), s)))
  d$strata <- factor(d$strata, levels = lv)
  d
}
step_ribbon <- function(d) {
  do.call(rbind, lapply(split(d, d$strata), function(s) {
    s <- s[order(s$time), ]
    n <- nrow(s)
    if (n < 2) return(s)
    idx <- c(1, as.vector(rbind(1:(n - 1), 2:n)))
    out <- s[idx, ]
    out$time <- c(s$time[1], rep(s$time[2:n], each = 2))
    out
  }))
}

pretty_terms <- function(terms, d, xs) {
  terms <- gsub("`", "", terms)
  for (x in xs) if (is.factor(d[[x]])) {
    hit <- startsWith(terms, x) & terms != x
    terms[hit] <- paste0(x, ": ", substring(terms[hit], nchar(x) + 1))
  }
  terms
}

# Styles
css <- "
body { font-variant-numeric: tabular-nums; }
.alpha-big { font-family: Spectral, Georgia, serif; font-size: 2.3rem; font-weight: 600;
             color: #1F6F8B; line-height: 1; margin: .2rem 0 .3rem; }
.presets { display: flex; gap: .35rem; flex-wrap: wrap; margin-bottom: .6rem; }
.presets .btn { border: 1px solid #C9D3DC; background: #fff; padding: .15rem .55rem; }
.presets .btn:hover { border-color: #1F6F8B; color: #1F6F8B; }
.hint { font-size: .82rem; color: #5B6875; }
.ds-name { font-weight: 600; margin-bottom: 0; word-break: break-word; }
.sidebar h6 { font-family: Spectral, Georgia, serif; font-size: 1.05rem; font-weight: 600; margin-top: .3rem; }
.results-grid { display: grid; grid-template-columns: repeat(auto-fit, minmax(290px, 1fr));
                gap: .9rem; margin-bottom: 1rem; }
.result { border: 1px solid #D5DCE3; border-left: 4px solid #8C96A0; border-radius: .5rem;
          padding: .8rem 1rem; background: #fff; }
.result.is-sig { border-left-color: #0F7B5C; }
.result-head { display: flex; justify-content: space-between; gap: .5rem; align-items: baseline; flex-wrap: wrap; }
.result-head h5 { margin: 0; font-size: 1rem; font-family: inherit; font-weight: 600; }
.verdict { font-size: .78rem; padding: .15rem .6rem; border-radius: 999px; background: #EDF0F3; color: #47525D; }
.is-sig .verdict { background: #DDF1E8; color: #0B5E46; }
.pline { display: flex; align-items: center; gap: 1rem; margin: .65rem 0 .45rem; }
.pval { font-family: Spectral, Georgia, serif; font-size: 1.45rem; font-weight: 600; white-space: nowrap; }
.gauge { position: relative; flex: 1; height: 8px; border-radius: 4px; background: #E3E8ED; margin-bottom: 14px; min-width: 120px; }
.gauge-sig { position: absolute; left: 0; top: 0; bottom: 0; background: #BFE3D3; border-radius: 4px 0 0 4px; }
.gauge-alpha { position: absolute; top: -5px; bottom: -5px; width: 2px; background: #18222D; transform: translateX(-1px); }
.gauge-dot { position: absolute; top: 50%; width: 13px; height: 13px; border-radius: 50%; background: #8C96A0;
             border: 2px solid #fff; transform: translate(-50%, -50%); box-shadow: 0 0 0 1px #8C96A0; }
.is-sig .gauge-dot { background: #0F7B5C; box-shadow: 0 0 0 1px #0F7B5C; }
.gauge-labels { position: absolute; top: 12px; left: 0; right: 0; display: flex; justify-content: space-between;
                font-size: .68rem; color: #5B6875; }
.detail { margin: 0; font-size: .9rem; color: #33404C; }
.table-wrap { overflow-x: auto; }
table.bench td, table.bench th { white-space: nowrap; }
table.bench tr.sig-row td { background: #EEF8F3; }
.note { font-size: .88rem; color: #5B6875; margin-bottom: .6rem; }
.card-header { font-family: Spectral, Georgia, serif; font-weight: 600; font-size: 1.05rem; }
"

theme <- bs_theme(
  version = 5, bg = "#F4F7F9", fg = "#18222D",
  primary = "#1F6F8B", secondary = "#5B6875", success = "#0F7B5C",
  base_font    = font_collection("Public Sans", "Segoe UI", "system-ui", "sans-serif"),
  heading_font = font_collection("Spectral", "Georgia", "serif"),
  "border-radius" = "0.5rem"
)

# UI
ui <- page_navbar(
  title = "Biostatistics workbench",
  theme = theme,
  fillable = FALSE,
  header = tags$head(
    tags$link(rel = "stylesheet",
              href = "https://fonts.googleapis.com/css2?family=Public+Sans:wght@400;500;600&family=Spectral:wght@500;600&display=swap"),
    tags$style(HTML(css))
  ),
  sidebar = sidebar(
    width = 300,
    h6("Dataset"),
    uiOutput("data_info"),
    fileInput("file", NULL, buttonLabel = "Upload CSV or Excel", placeholder = "No file chosen",
              accept = c(".csv", ".tsv", ".txt", ".xlsx", ".xls")),
    actionButton("reset", "Back to sample data", class = "btn-sm btn-outline-secondary"),
    p(class = "hint", style = "margin-top:.6rem",
      "First row = column names, one row per participant. Empty cells, NA and . count as missing."),
    hr(),
    h6("Significance level"),
    div(class = "alpha-big", textOutput("alpha_text", inline = TRUE)),
    sliderInput("alpha", NULL, min = 0.001, max = 0.2, value = 0.05, step = 0.001),
    div(class = "presets",
        actionButton("a10", "0.10", class = "btn-sm"),
        actionButton("a05", "0.05", class = "btn-sm"),
        actionButton("a01", "0.01", class = "btn-sm"),
        actionButton("a001", "0.001", class = "btn-sm")),
    p(class = "hint", textOutput("ci_text", inline = TRUE))
  ),

  #Summary
  nav_panel("Summary",
    layout_columns(fill = FALSE,
      value_box("Participants (rows)", textOutput("vb_n")),
      value_box("Variables", textOutput("vb_vars")),
      value_box("Missing cells", textOutput("vb_miss"))),
    card(card_header("Variables at a glance"), DTOutput("var_table")),
    card(card_header("Explore a variable"),
      layout_columns(selectInput("sum_var", "Numeric variable", NULL),
                     selectInput("sum_by", "Split by", NULL)),
      plotOutput("sum_hist", height = 320),
      uiOutput("sum_stats")),
    card(card_header("Data preview"), DTOutput("preview"))
  ),

  #Group comparisons 
  nav_panel("Compare groups",
    card(card_header("Numeric outcome by group"),
      layout_columns(col_widths = c(4, 4, 4),
        selectInput("cmp_y", "Outcome", NULL),
        selectInput("cmp_g", "Group", NULL),
        radioButtons("cmp_alt", "Alternative hypothesis (two groups)",
                     c("Two-sided" = "two.sided", "Greater" = "greater", "Less" = "less"),
                     inline = TRUE)),
      uiOutput("cmp_results"),
      layout_columns(col_widths = c(6, 6),
        plotOutput("cmp_plot", height = 340),
        uiOutput("cmp_table"))),
    card(card_header("Association between two categorical variables"),
      layout_columns(selectInput("chi_a", "Rows", NULL),
                     selectInput("chi_b", "Columns", NULL)),
      uiOutput("chi_results"),
      layout_columns(col_widths = c(6, 6),
        uiOutput("chi_table"),
        plotOutput("chi_plot", height = 300)))
  ),

  #Survival
  nav_panel("Survival",
    card(card_header("Kaplan\u2013Meier curves"),
      layout_columns(col_widths = c(3, 3, 3, 3),
        selectInput("surv_t", "Time", NULL),
        selectInput("surv_e", "Event indicator", NULL),
        selectInput("surv_g", "Compare groups", NULL),
        div(style = "padding-top:2rem", checkboxInput("surv_ci", "Show confidence bands", TRUE))),
      uiOutput("surv_note"),
      plotOutput("km_plot", height = 380),
      h6("Number at risk"),
      uiOutput("risk_table")),
    layout_columns(col_widths = c(5, 7),
      card(card_header("Median survival"), uiOutput("median_table")),
      card(card_header("Log-rank test and hazard ratios"), uiOutput("logrank")))
  ),

  #Regression 
  nav_panel("Regression",
    card(card_header("Model"),
      layout_columns(col_widths = c(3, 3, 6),
        radioButtons("reg_type", "Model type", c("Linear" = "lm", "Logistic" = "logit")),
        selectInput("reg_y", "Outcome", NULL),
        selectizeInput("reg_x", "Predictors", NULL, multiple = TRUE)),
      uiOutput("reg_note"),
      uiOutput("reg_fit")),
    card(card_header("Coefficients"), uiOutput("reg_coef")),
    layout_columns(col_widths = c(6, 6),
      card(card_header("Effect plot"), plotOutput("reg_forest", height = 320)),
      card(card_header("Outcome vs one predictor"),
        selectInput("reg_plot_x", "Predictor to plot", NULL),
        plotOutput("reg_scatter", height = 300)))
  )
)


# Server
server <- function(input, output, session) {

  dat   <- reactiveVal(make_sample())
  dname <- reactiveVal("Sample: hypertension trial")
  alpha <- reactive(req(input$alpha))

  # ---- alpha controls --------------------------------------------------------
  observeEvent(input$a10,  updateSliderInput(session, "alpha", value = 0.10))
  observeEvent(input$a05,  updateSliderInput(session, "alpha", value = 0.05))
  observeEvent(input$a01,  updateSliderInput(session, "alpha", value = 0.01))
  observeEvent(input$a001, updateSliderInput(session, "alpha", value = 0.001))
  output$alpha_text <- renderText(paste0("\u03b1 = ", fmt_a(alpha())))
  output$ci_text    <- renderText(paste0("Confidence intervals are shown at ", conf_lab(alpha()),
                                         ". A result is significant when p < \u03b1."))

  # ---- data loading ----------------------------------------------------------
  observeEvent(input$file, {
    f   <- input$file
    ext <- tolower(tools::file_ext(f$name))
    na  <- c("", "NA", "N/A", "NaN", "null", "NULL", ".")
    df <- tryCatch({
      if (ext %in% c("xlsx", "xls")) {
        as.data.frame(readxl::read_excel(f$datapath, na = na))
      } else {
        first <- readLines(f$datapath, n = 1, warn = FALSE)
        cnt   <- sapply(c(",", ";", "\t"), function(s) lengths(regmatches(first, gregexpr(s, first, fixed = TRUE))))
        read.csv(f$datapath, sep = names(which.max(cnt)), check.names = FALSE, na.strings = na,
                 stringsAsFactors = FALSE, strip.white = TRUE, fileEncoding = "UTF-8-BOM")
      }
    }, error = function(e) NULL)

    if (is.null(df) || nrow(df) < 2 || ncol(df) < 1) {
      showNotification("Couldn\u2019t read that file. Check that the first row holds column names and values are comma-, semicolon- or tab-separated.",
                       type = "error", duration = 8)
      return()
    }
    nm <- trimws(names(df))
    nm[nm == ""] <- paste0("col", which(nm == ""))
    names(df) <- make.unique(nm)
    df[] <- lapply(df, function(x) if (is.character(x)) { x <- trimws(x); x[x == ""] <- NA; x } else x)
    if (!length(num_cols(df)))
      showNotification("No numeric columns were found, so most analyses won\u2019t be available.", type = "warning")
    dat(df)
    dname(f$name)
    showNotification(sprintf("Loaded %s: %d rows, %d columns.", f$name, nrow(df), ncol(df)), type = "message")
  })
  observeEvent(input$reset, { dat(make_sample()); dname("Sample: hypertension trial") })

  # ---- smart defaults when data changes --------------------------------------
  defaults <- reactive({
    df    <- dat()
    nums  <- num_cols(df); cats <- cat_cols(df); bins <- bin_cols(df)
    ids   <- names(df)[vapply(names(df), function(n) is_id_col(df, n), logical(1))]
    t_col <- head(nums[grepl("time|month|day|week|year|surv|follow|dur", nums, ignore.case = TRUE)], 1)
    e_col <- head(bins[grepl("event|status|death|dead|died|censor", bins, ignore.case = TRUE)], 1)
    if (!length(e_col)) e_col <- head(bins, 1)
    small <- cats[vapply(cats, function(n) n_unique(df[[n]]) <= 6, logical(1))]
    grp   <- head(setdiff(small, e_col), 1)
    cand  <- setdiff(nums, c(ids, t_col, e_col))
    y     <- tail(cand, 1)
    preds <- names(df)[vapply(names(df), function(n) is.numeric(df[[n]]) || n_unique(df[[n]]) <= 12, logical(1))]
    list(nums = setdiff(nums, ids), cats = cats, bins = bins, t = t_col, e = e_col, grp = grp,
         y = y, ybin = tail(setdiff(bins, c(e_col, grp)), 1),
         chi_b = tail(setdiff(cats, c(grp, e_col)), 1),
         preds = setdiff(preds, ids),
         x_default = c(grp, head(setdiff(cand, y), 3)))
  })

  observeEvent(dat(), {
    d0 <- defaults()
    updateSelectInput(session, "sum_var", choices = d0$nums, selected = d0$y)
    updateSelectInput(session, "sum_by",  choices = c("None" = "", d0$cats), selected = d0$grp)
    updateSelectInput(session, "cmp_y",   choices = d0$nums, selected = d0$y)
    updateSelectInput(session, "cmp_g",   choices = d0$cats, selected = d0$grp)
    updateSelectInput(session, "chi_a",   choices = d0$cats, selected = d0$grp)
    updateSelectInput(session, "chi_b",   choices = d0$cats, selected = d0$chi_b)
    updateSelectInput(session, "surv_t",  choices = d0$nums, selected = d0$t)
    updateSelectInput(session, "surv_e",  choices = d0$bins, selected = d0$e)
    updateSelectInput(session, "surv_g",  choices = c("None" = "", d0$cats), selected = d0$grp)
    updateSelectizeInput(session, "reg_x", choices = d0$preds, selected = d0$x_default)
  }, priority = 10)

  observeEvent(list(dat(), input$reg_type), {
    d0 <- defaults()
    if (identical(input$reg_type, "logit"))
      updateSelectInput(session, "reg_y", choices = d0$bins, selected = d0$ybin)
    else
      updateSelectInput(session, "reg_y", choices = d0$nums, selected = d0$y)
  })


  # SUMMARY

  output$data_info <- renderUI({
    df <- dat()
    tagList(p(class = "ds-name", dname()),
            p(class = "hint", sprintf("%s rows, %d variables", format(nrow(df), big.mark = ","), ncol(df))))
  })
  output$vb_n    <- renderText(format(nrow(dat()), big.mark = ","))
  output$vb_vars <- renderText({
    df <- dat(); sprintf("%d  (%d numeric)", ncol(df), length(num_cols(df)))
  })
  output$vb_miss <- renderText({
    df <- dat(); m <- sum(is.na(df)); sprintf("%s  (%.1f%%)", format(m, big.mark = ","), 100 * m / (nrow(df) * ncol(df)))
  })

  output$var_table <- renderDT({
    df <- dat()
    rows <- lapply(names(df), function(n) {
      x <- df[[n]]; nn <- sum(!is.na(x)); u <- n_unique(x)
      type <- if (is.numeric(x)) (if (u >= 2 && u <= 12) "Numeric (few values)" else "Numeric")
              else if (u <= 12) sprintf("Categorical, %d levels", u) else "Text"
      summ <- if (nn == 0) "No values"
        else if (is.numeric(x))
          sprintf("mean %s (SD %s); median %s; range %s to %s", f2(mean(x, na.rm = TRUE)),
                  f2(sd(x, na.rm = TRUE)), f2(median(x, na.rm = TRUE)),
                  f2(min(x, na.rm = TRUE)), f2(max(x, na.rm = TRUE)))
        else {
          tb <- sort(table(x), decreasing = TRUE); k <- min(3, length(tb))
          paste0(paste(sprintf("%s %d (%.0f%%)", names(tb)[1:k], as.integer(tb)[1:k],
                               100 * as.integer(tb)[1:k] / nn), collapse = ", "),
                 if (length(tb) > 3) sprintf(", +%d more", length(tb) - 3) else "")
        }
      data.frame(Variable = n, Type = type, n = nn, Missing = sum(is.na(x)), Summary = summ,
                 check.names = FALSE)
    })
    datatable(do.call(rbind, rows), rownames = FALSE, class = "compact stripe",
              options = list(dom = "tp", pageLength = 12, scrollX = TRUE))
  })

  output$sum_hist <- renderPlot({
    df <- dat(); y <- input$sum_var
    req(isTruthy(y), y %in% names(df))
    d <- split_num(df, y, input$sum_by)
    validate(need(nrow(d) > 0, "No values to plot."))
    k <- nlevels(d$.g)
    bins <- max(10, min(40, round((log2(nrow(d)) + 1) * if (k > 1) 1 else 1.5)))
    ggplot(d, aes(x = .data[[y]], fill = .g)) +
      geom_histogram(bins = bins, position = "identity", alpha = if (k > 1) .45 else .85,
                     colour = "white", linewidth = .2) +
      scale_fill_manual(values = pal_for(k)) +
      labs(x = y, y = "Count") + theme_bench() +
      (if (k == 1) theme(legend.position = "none"))
  }, res = 110)

  output$sum_stats <- renderUI({
    df <- dat(); y <- input$sum_var
    req(isTruthy(y), y %in% names(df))
    d <- split_num(df, y, input$sum_by)
    validate(need(nrow(d) > 0, ""))
    html_table(stats_table(d, y, alpha()))
  })

  output$preview <- renderDT({
    datatable(dat(), rownames = FALSE, class = "compact stripe",
              options = list(pageLength = 10, scrollX = TRUE))
  })


  # GROUP COMPARISONS

  cmp <- reactive({
    df <- dat(); y <- input$cmp_y; g <- input$cmp_g
    req(isTruthy(y), isTruthy(g), y %in% names(df), g %in% names(df))
    validate(need(y != g, "Pick different variables for outcome and group."))
    d <- split_num(df, y, g)
    cnt <- table(d$.g); keep <- names(cnt)[cnt >= 2]
    d <- d[d$.g %in% keep, , drop = FALSE]; d$.g <- droplevels(d$.g)
    validate(need(nlevels(d$.g) >= 2, "Need at least two groups with two or more values each."))
    d
  })

  output$cmp_results <- renderUI({
    d <- cmp(); a <- alpha(); y <- input$cmp_y; lv <- levels(d$.g)
    if (length(lv) == 2) {
      alt <- input$cmp_alt
      x1 <- d[[y]][d$.g == lv[1]]; x2 <- d[[y]][d$.g == lv[2]]
      n1 <- length(x1); n2 <- length(x2)
      tt <- t.test(x1, x2, alternative = alt, conf.level = 1 - a)
      wt <- suppressWarnings(wilcox.test(x1, x2, alternative = alt, exact = FALSE, correct = TRUE))
      sp <- sqrt(((n1 - 1) * var(x1) + (n2 - 1) * var(x2)) / (n1 + n2 - 2))
      dd <- (mean(x1) - mean(x2)) / sp
      diff <- mean(x1) - mean(x2)
      alt_txt <- switch(alt, two.sided = "differs from", greater = "is greater than", less = "is less than")
      div(class = "results-grid",
        result_card("Welch\u2019s t-test", tt$p.value, a,
          sprintf("Tests whether mean <b>%s</b> in <b>%s</b> %s <b>%s</b>. Difference %s, %s CI %s to %s; t = %s, df = %s; Cohen\u2019s d = %s.",
                  y, lv[1], alt_txt, lv[2], f2(diff), conf_lab(a), f2(tt$conf.int[1]), f2(tt$conf.int[2]),
                  f2(tt$statistic), f2(tt$parameter, 1), f2(dd))),
        result_card("Mann\u2013Whitney U (Wilcoxon rank-sum)", wt$p.value, a,
          sprintf("Rank-based test that doesn\u2019t assume normal data. W = %s; medians %s vs %s.",
                  f2(wt$statistic, 0), f2(median(x1)), f2(median(x2)))))
    } else {
      fit <- aov(d[[y]] ~ d$.g); s <- summary(fit)[[1]]
      kw  <- kruskal.test(d[[y]] ~ d$.g)
      eta <- s[1, "Sum Sq"] / sum(s[, "Sum Sq"])
      tagList(
        p(class = "note", sprintf("%d groups, so ANOVA and Kruskal\u2013Wallis are used; the alternative-hypothesis setting applies to two-group tests only.", length(lv))),
        div(class = "results-grid",
          result_card("One-way ANOVA", s[1, "Pr(>F)"], a,
            sprintf("F(%d, %d) = %s; \u03b7\u00b2 = %s.", s[1, "Df"], s[2, "Df"], f2(s[1, "F value"]), f2(eta, 3))),
          result_card("Kruskal\u2013Wallis", kw$p.value, a,
            sprintf("Rank-based alternative to ANOVA. H = %s, df = %d.", f2(kw$statistic), kw$parameter))))
    }
  })

  output$cmp_plot <- renderPlot({
    d <- cmp(); y <- input$cmp_y; a <- alpha(); k <- nlevels(d$.g)
    ms <- do.call(rbind, lapply(levels(d$.g), function(l) {
      s <- describe(d[[y]][d$.g == l], a)
      data.frame(.g = factor(l, levels = levels(d$.g)), m = s$mean, lo = s$lo, hi = s$hi)
    }))
    ggplot(d, aes(.g, .data[[y]], colour = .g, fill = .g)) +
      geom_point(position = position_jitter(width = .14, height = 0, seed = 1), alpha = .35, size = 1.4) +
      geom_boxplot(width = .38, alpha = .12, outlier.shape = NA, linewidth = .5) +
      geom_pointrange(data = ms, aes(x = as.numeric(.g) + .34, y = m, ymin = lo, ymax = hi),
                      inherit.aes = FALSE, colour = "#18222D", size = .35) +
      scale_colour_manual(values = pal_for(k)) + scale_fill_manual(values = pal_for(k)) +
      labs(x = NULL, y = y, caption = sprintf("Black: mean with %s CI", conf_lab(a))) +
      theme_bench() + theme(legend.position = "none")
  }, res = 110)

  output$cmp_table <- renderUI(html_table(stats_table(cmp(), input$cmp_y, alpha())))

  chi <- reactive({
    df <- dat(); A <- input$chi_a; B <- input$chi_b
    req(isTruthy(A), isTruthy(B), A %in% names(df), B %in% names(df))
    validate(need(A != B, "Pick two different variables."))
    d <- df[!is.na(df[[A]]) & !is.na(df[[B]]), c(A, B)]
    tb <- table(factor(d[[A]]), factor(d[[B]]), dnn = c(A, B))
    validate(need(nrow(tb) >= 2 && ncol(tb) >= 2, "Each variable needs at least two levels."))
    tb
  })

  output$chi_results <- renderUI({
    tb <- chi(); a <- alpha()
    ct <- suppressWarnings(chisq.test(tb, correct = FALSE))
    n  <- sum(tb)
    v  <- sqrt(unname(ct$statistic) / (n * (min(dim(tb)) - 1)))
    low <- sum(ct$expected < 5)
    cards <- list(result_card("Pearson\u2019s chi-square test", ct$p.value, a,
      sprintf("\u03c7\u00b2 = %s, df = %d, n = %d; Cram\u00e9r\u2019s V = %s.",
              f2(ct$statistic), ct$parameter, n, f2(v, 3))))
    if (low > 0) {
      set.seed(1)
      fe <- tryCatch(fisher.test(tb, simulate.p.value = length(tb) > 4, B = 1e4), error = function(e) NULL)
      if (!is.null(fe)) cards <- c(cards, list(result_card("Fisher\u2019s exact test", fe$p.value, a,
        sprintf("%d of %d cells have expected counts below 5, so the chi-square approximation may be unreliable. Fisher\u2019s test doesn\u2019t depend on it.",
                low, length(tb)))))
    }
    div(class = "results-grid", cards)
  })

  output$chi_table <- renderUI({
    tb <- chi()
    pct <- prop.table(tb, 1) * 100
    m <- matrix(sprintf("%d (%.0f%%)", tb, pct), nrow = nrow(tb))
    out <- data.frame(rownames(tb), m, rowSums(tb), check.names = FALSE)
    names(out) <- c(names(dimnames(tb))[1], colnames(tb), "Total")
    tagList(p(class = "note", "Counts with row percentages."), html_table(out))
  })

  output$chi_plot <- renderPlot({
    tb <- chi(); d <- as.data.frame(tb); names(d) <- c("A", "B", "Freq")
    ggplot(d, aes(x = A, y = Freq, fill = B)) +
      geom_col(position = "fill", width = .65) +
      coord_flip() + scale_y_continuous(labels = scales::percent) +
      scale_fill_manual(values = pal_for(nlevels(d$B))) +
      labs(x = names(dimnames(tb))[1], y = paste("Share of", names(dimnames(tb))[2])) +
      theme_bench()
  }, res = 110)


  # SURVIVAL

  surv_data <- reactive({
    df <- dat(); tcol <- input$surv_t; ecol <- input$surv_e; g <- input$surv_g
    req(isTruthy(tcol), isTruthy(ecol), tcol %in% names(df), ecol %in% names(df))
    d <- data.frame(time = df[[tcol]], event = event_vector(df[[ecol]]))
    d$grp <- if (isTruthy(g) && g %in% names(df) && g != ecol) factor(df[[g]]) else factor(rep("All", nrow(df)))
    d <- d[!is.na(d$time) & !is.na(d$event) & !is.na(d$grp) & d$time >= 0, ]
    d$grp <- droplevels(d$grp)
    validate(need(nrow(d) >= 3, "Not enough complete rows. Time needs numbers \u2265 0 and the event column needs two values (for example 0/1)."),
             need(sum(d$event) > 0, "No events found in the event column."))
    d
  })

  surv_fit <- reactive({
    d <- surv_data()
    fml <- if (nlevels(d$grp) > 1) Surv(time, event) ~ grp else Surv(time, event) ~ 1
    survfit(fml, data = d, conf.int = 1 - alpha(), conf.type = "log-log")
  })

  output$surv_note <- renderUI({
    d <- surv_data(); df <- dat()
    p(class = "note", sprintf("%d participants, %d events, %d censored. Counted as an event: %s. Curves are Kaplan\u2013Meier estimates with %s log-log confidence bands; + marks censored observations.",
                              nrow(d), sum(d$event), sum(d$event == 0), event_label(df[[input$surv_e]]), conf_lab(alpha())))
  })

  output$km_plot <- renderPlot({
    fit <- surv_fit(); d <- surv_data(); lv <- levels(d$grp)
    kd  <- km_df(fit, lv); rib <- step_ribbon(kd)
    ggplot(kd, aes(time, surv, colour = strata)) +
      (if (isTRUE(input$surv_ci))
        geom_ribbon(data = rib, aes(x = time, ymin = lower, ymax = upper, fill = strata),
                    inherit.aes = FALSE, alpha = .14)) +
      geom_hline(yintercept = .5, linetype = "dashed", colour = "grey65", linewidth = .3) +
      geom_step(linewidth = .9) +
      geom_point(data = kd[kd$n.censor > 0, ], shape = 3, size = 1.8) +
      scale_y_continuous(limits = c(0, 1), labels = scales::percent) +
      scale_colour_manual(values = pal_for(length(lv))) +
      scale_fill_manual(values = pal_for(length(lv))) +
      labs(x = input$surv_t, y = "Survival probability") +
      theme_bench() + theme(panel.grid.major.x = element_line(colour = "grey92")) +
      (if (length(lv) == 1) theme(legend.position = "none"))
  }, res = 110)

  output$risk_table <- renderUI({
    fit <- surv_fit(); d <- surv_data()
    br <- pretty(c(0, max(d$time)), n = 6); br <- br[br <= max(d$time)]
    s  <- summary(fit, times = br, extend = TRUE)
    st <- if (is.null(s$strata)) rep(levels(d$grp)[1], length(s$time)) else sub("^grp=", "", as.character(s$strata))
    m  <- tapply(s$n.risk, list(factor(st, levels = levels(d$grp)), factor(s$time, levels = br)), sum)
    out <- data.frame(Group = rownames(m), m, check.names = FALSE)
    names(out) <- c("Group", f2(br, if (all(br == round(br))) 0 else 1))
    html_table(out)
  })

  output$median_table <- renderUI({
    fit <- surv_fit(); d <- surv_data()
    tb <- summary(fit)$table
    if (is.null(dim(tb))) { tb <- t(as.matrix(tb)); rownames(tb) <- levels(d$grp)[1] }
    lcl <- grep("LCL", colnames(tb), value = TRUE); ucl <- grep("UCL", colnames(tb), value = TRUE)
    out <- data.frame(Group = sub("^grp=", "", rownames(tb)), n = tb[, "records"], Events = tb[, "events"],
                      Median = f2(tb[, "median"], 1),
                      CI = paste(f2(tb[, lcl], 1), "to", f2(tb[, ucl], 1)), check.names = FALSE)
    names(out)[5] <- paste(conf_lab(alpha()), "CI")
    tagList(html_table(out),
            p(class = "note", "A dash means the curve (or its confidence limit) never drops to 50% during follow-up."))
  })

  output$logrank <- renderUI({
    d <- surv_data(); a <- alpha()
    if (nlevels(d$grp) < 2) return(p(class = "note", "Choose a grouping variable to compare survival curves."))
    sdf <- survdiff(Surv(time, event) ~ grp, data = d)
    pv  <- pchisq(sdf$chisq, length(sdf$n) - 1, lower.tail = FALSE)
    cx  <- coxph(Surv(time, event) ~ grp, data = d)
    cs  <- summary(cx, conf.int = 1 - a)
    ci  <- cs$conf.int
    hr  <- data.frame(Comparison = paste(sub("^grp", "", rownames(ci)), "vs", levels(d$grp)[1]),
                      HR = f2(ci[, 1]), CI = paste(f2(ci[, 3]), "to", f2(ci[, 4])),
                      p = vapply(cs$coefficients[, "Pr(>|z|)"], fmt_p, ""), check.names = FALSE)
    names(hr)[3] <- paste(conf_lab(a), "CI")
    oe <- data.frame(Group = levels(d$grp), Observed = sdf$obs, Expected = f2(sdf$exp, 1),
                     `O/E` = f2(sdf$obs / sdf$exp), check.names = FALSE)
    tagList(
      result_card("Log-rank test", pv, a,
        sprintf("Tests whether survival differs across %d groups. \u03c7\u00b2 = %s, df = %d.",
                length(sdf$n), f2(sdf$chisq), length(sdf$n) - 1)),
      h6(style = "margin-top:1rem", "Observed vs expected events"), html_table(oe),
      h6(style = "margin-top:.8rem", "Cox hazard ratios"),
      html_table(hr, sig = cs$coefficients[, "Pr(>|z|)"] < a),
      p(class = "note", "HR below 1 means a lower event rate than the reference group. Check the proportional-hazards assumption before reporting.")
    )
  })


  # REGRESSION

  reg <- reactive({
    df <- dat(); y <- input$reg_y
    req(isTruthy(y), y %in% names(df))
    xs <- intersect(setdiff(input$reg_x, y), names(df))
    validate(need(length(xs) > 0, "Choose at least one predictor."))
    d <- df[, c(y, xs), drop = FALSE]
    d <- d[complete.cases(d), , drop = FALSE]
    for (x in xs) if (!is.numeric(d[[x]])) d[[x]] <- droplevels(factor(d[[x]]))
    dropped <- xs[vapply(xs, function(x) n_unique(d[[x]]) < 2, logical(1))]
    xs <- setdiff(xs, dropped)
    validate(need(length(xs) > 0, "None of the chosen predictors vary in the complete rows."))
    modelled <- NULL
    if (input$reg_type == "logit") {
      modelled <- event_label(d[[y]])
      d[[y]] <- event_vector(d[[y]])
      validate(need(n_unique(d[[y]]) == 2, "The outcome needs exactly two values for logistic regression."))
    } else {
      validate(need(is.numeric(d[[y]]), "Linear regression needs a numeric outcome."))
    }
    validate(need(nrow(d) > length(xs) + 2, "Too few complete rows for this many predictors."))
    fml <- as.formula(paste(sprintf("`%s`", y), "~", paste(sprintf("`%s`", xs), collapse = " + ")))
    fit <- if (input$reg_type == "lm") lm(fml, data = d) else glm(fml, data = d, family = binomial)
    list(fit = fit, d = d, y = y, xs = xs, dropped = dropped, n_all = nrow(df), modelled = modelled)
  })

  observeEvent(list(input$reg_x, input$reg_y, dat()), {
    df <- dat()
    xs <- intersect(setdiff(input$reg_x, input$reg_y), num_cols(df))
    ch <- if (length(xs)) xs else setdiff(num_cols(df), input$reg_y)
    sel <- if (isolate(input$reg_plot_x) %in% ch) isolate(input$reg_plot_x) else head(ch, 1)
    updateSelectInput(session, "reg_plot_x", choices = ch, selected = sel)
  })

  output$reg_note <- renderUI({
    r <- reg()
    msg <- sprintf("Using %d of %d rows (complete cases).", nrow(r$d), r$n_all)
    if (!is.null(r$modelled)) msg <- paste(msg, sprintf("Modelling the probability of: %s.", r$modelled))
    if (length(r$dropped)) msg <- paste(msg, "Dropped (no variation):", paste(r$dropped, collapse = ", "))
    p(class = "note", msg)
  })

  output$reg_fit <- renderUI({
    r <- reg(); a <- alpha(); fit <- r$fit
    if (input$reg_type == "lm") {
      s <- summary(fit); f <- s$fstatistic
      pv <- pf(f[1], f[2], f[3], lower.tail = FALSE)
      div(class = "results-grid", result_card("Overall model (F-test)", pv, a,
        sprintf("R\u00b2 = %s, adjusted R\u00b2 = %s; F(%d, %d) = %s; residual SE = %s; n = %d.",
                f2(s$r.squared, 3), f2(s$adj.r.squared, 3), f[2], f[3], f2(f[1]), f2(s$sigma), nrow(r$d))))
    } else {
      lr <- fit$null.deviance - fit$deviance; df <- fit$df.null - fit$df.residual
      pv <- pchisq(lr, df, lower.tail = FALSE)
      div(class = "results-grid", result_card("Overall model (likelihood-ratio test)", pv, a,
        sprintf("\u03c7\u00b2 = %s, df = %d; McFadden R\u00b2 = %s; AIC = %s; n = %d.",
                f2(lr), df, f2(1 - fit$deviance / fit$null.deviance, 3), f2(AIC(fit), 1), nrow(r$d))))
    }
  })

  coef_df <- reactive({
    r <- reg(); a <- alpha(); fit <- r$fit
    cf <- summary(fit)$coefficients
    ci <- if (input$reg_type == "lm") confint(fit, level = 1 - a) else confint.default(fit, level = 1 - a)
    data.frame(term = pretty_terms(rownames(cf), r$d, r$xs), est = cf[, 1], se = cf[, 2],
               stat = cf[, 3], p = cf[, 4], lo = ci[, 1], hi = ci[, 2], row.names = NULL)
  })

  output$reg_coef <- renderUI({
    cd <- coef_df(); a <- alpha()
    ci_name <- paste(conf_lab(a), "CI")
    if (input$reg_type == "lm") {
      out <- data.frame(Term = cd$term, Estimate = f2(cd$est, 3), SE = f2(cd$se, 3),
                        t = f2(cd$stat), p = vapply(cd$p, fmt_p, ""),
                        CI = paste(f2(cd$lo, 3), "to", f2(cd$hi, 3)), check.names = FALSE)
      expl <- "Estimate = change in the outcome per one-unit increase (or vs the reference level), holding the other predictors fixed."
    } else {
      out <- data.frame(Term = cd$term, `Odds ratio` = f2(exp(cd$est), 3), `Log-odds` = f2(cd$est, 3),
                        z = f2(cd$stat), p = vapply(cd$p, fmt_p, ""),
                        CI = paste(f2(exp(cd$lo), 3), "to", f2(exp(cd$hi), 3)), check.names = FALSE)
      expl <- "Odds ratio above 1 means higher odds of the outcome. Confidence intervals are Wald intervals on the odds-ratio scale."
    }
    names(out)[names(out) == "CI"] <- ci_name
    tagList(html_table(out, sig = cd$p < a),
            p(class = "note", paste("Highlighted rows have p <", fmt_a(a), ".", expl)))
  })

  output$reg_forest <- renderPlot({
    cd <- coef_df(); a <- alpha()
    cd <- cd[cd$term != "(Intercept)", ]
    validate(need(nrow(cd) > 0, "No predictors to plot."))
    logit <- input$reg_type == "logit"
    if (logit) { cd$est <- exp(cd$est); cd$lo <- exp(cd$lo); cd$hi <- exp(cd$hi) }
    cd$sig  <- ifelse(cd$p < a, "Significant", "Not significant")
    cd$term <- factor(cd$term, levels = rev(cd$term))
    g <- ggplot(cd, aes(x = est, y = term, colour = sig)) +
      geom_vline(xintercept = if (logit) 1 else 0, linetype = "dashed", colour = "grey60") +
      geom_errorbarh(aes(xmin = lo, xmax = hi), height = .2, linewidth = .7) +
      geom_point(size = 2.6) +
      scale_colour_manual(values = c("Significant" = "#0F7B5C", "Not significant" = "#8C96A0")) +
      labs(x = if (logit) paste("Odds ratio with", conf_lab(a), "CI (log scale)")
               else paste("Estimate with", conf_lab(a), "CI"), y = NULL) +
      theme_bench() + theme(panel.grid.major.x = element_line(colour = "grey92"))
    if (logit) g <- g + scale_x_log10()
    g
  }, res = 110)

  output$reg_scatter <- renderPlot({
    r <- reg(); x <- input$reg_plot_x; a <- alpha()
    req(isTruthy(x), x %in% names(dat()))
    df <- dat()
    y <- r$y
    d <- data.frame(x = df[[x]], y = if (input$reg_type == "logit") event_vector(df[[y]]) else df[[y]])
    d <- d[complete.cases(d), ]
    validate(need(nrow(d) > 2 && is.numeric(d$x), "Pick a numeric predictor to plot."))
    g <- ggplot(d, aes(x, y))
    if (input$reg_type == "lm") {
      g <- g + geom_point(alpha = .45, colour = "#1F6F8B", size = 1.6) +
        geom_smooth(method = "lm", formula = y ~ x, level = 1 - a, colour = "#8A3B78", fill = "#8A3B78", alpha = .15)
    } else {
      g <- g + geom_point(position = position_jitter(width = 0, height = .04, seed = 1),
                          alpha = .4, colour = "#1F6F8B", size = 1.6) +
        geom_smooth(method = "glm", formula = y ~ x, method.args = list(family = binomial),
                    level = 1 - a, colour = "#8A3B78", fill = "#8A3B78", alpha = .15) +
        scale_y_continuous(breaks = c(0, .5, 1), labels = c("0", "0.5", "1"))
    }
    g + labs(x = x, y = if (input$reg_type == "logit") paste("P(", y, ")") else y,
             caption = sprintf("Unadjusted fit with %s confidence band", conf_lab(a))) +
      theme_bench()
  }, res = 110)
}

shinyApp(ui, server)
