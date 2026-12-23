##
## ---- Simulation results ------------------------------------------------------------------------------------------------------------
##

library(shiny)

results <- read.delim("results.tsv",
                      colClasses = "character",
                      na.strings = NULL,
                      check.names = FALSE,
                      encoding = "UTF-8",
                      quote = "",
                      comment.char = "")
outcomes <- unique(results$outcome)
models <- c("CLC-MVOP-pCor-pCut", "2LC-MVOP-CD", "2LC-MVOP-CI")
groups <- c("Best", "Borderline", "Worse")
measures <- c("RMSE" = "RMSE", "Bias" = "bias")
sets <- list("All 48 scenarios" = as.character(1:6),
             "DGMs 1-4: 32 scenarios" = as.character(1:4),
             "DGMs 5-6: 16 scenarios" = as.character(5:6))

##
## ---- Model comparisons -------------------------------------------------------------------------------------------------------------
##

ui <- fluidPage(
        title = "CLC-MVOP | Simulation study",
        tags$head(includeCSS("style.css")),
        tags$main(
                tags$header(
                        tags$span(class = "wordmark", "CLC-MVOP"),
                        tags$span(class = "kicker", "Simulation study"),
                        tags$button(type = "button", onclick = "window.print()", "Print results")
                ),
                h1("How do the six models compare?"),
                p(class = "intro", "Compare three models across the six data-generating mechanisms (DGMs) or ",
                  a(href = "#rankings", "view all six models by scenario"), "."),
                tags$section(
                        h2("How often was each model in each group?"),
                        div(class = "controls",
                            radioButtons("measure", "Performance measure", measures, inline = TRUE),
                            radioButtons("units", "Display", c("Counts", "Percentages"), inline = TRUE)),
                        radioButtons("panel", "Scenarios", names(sets), inline = TRUE),
                        p("For each outcome and scenario, we compare each model with the lowest RMSE or bias of the six models. ",
                          "The lower limits are 0.5 and 10% of that minimum; the upper limits are 1 and 20% of it."),
                        div(class = "key",
                            div(class = "best", tags$u("Best"), "Within both lower limits, or above either upper limit but not statistically significant."),
                            div(class = "borderline", tags$u("Borderline"), "Above either lower limit but within both upper limits."),
                            div(class = "worse", tags$u("Worse"), "Above either upper limit and statistically significant.")),
                        uiOutput("counts"),
                        p(class = "notes", "2LC-MVOP-CD allows the two tests for each condition to be correlated ",
                          "within classes. 2LC-MVOP-CI assumes conditional independence.")
                ),
                tags$section(
                        id = "rankings",
                        h2("Detailed rankings for all six models"),
                        div(class = "controls",
                            selectInput("outcome", "Outcome", outcomes, selectize = FALSE),
                            selectInput("pair", "DGMs", c("5 and 6" = 5, "1 and 2" = 1, "3 and 4" = 3),
                                        selectize = FALSE),
                            selectInput("nv", tags$span("Verification (", tags$i("N"), tags$sub("v"), ")"),
                                        c("50%" = "50", "10%" = "10"), selectize = FALSE),
                            selectInput("prior", "Priors", c("Weak" = "weak", "Clinical" = "clin"),
                                        selectize = FALSE)),
                        radioButtons("rank", "Rank by", measures, inline = TRUE),
                        p(tags$b("Model [RMSE, bias]"), " (%)."),
                        div(class = "legend",
                            p(tags$b("Both measures: "), "* marks the lowest value or a value not ",
                              "significantly higher. No * means significantly higher."),
                            p(tags$b("Bias only: "), "†† within both lower limits; ",
                              "† Borderline; no dagger above either upper limit.")),
                        uiOutput("rankings")
                ),
                tags$details(
                        tags$summary("How to read the rankings"),
                        p("RMSE is root mean squared error. For bias we average the absolute values. ",
                          "Se is sensitivity and Sp is specificity. ",
                          "Smaller errors are better."),
                        p("For each measure, * marks the minimum or a difference smaller than 1.96 times ",
                          "the square root of the sum of the two squared Monte Carlo standard errors. ",
                          "We estimated these by jackknife, leaving out one simulation replicate at a time."),
                        p("pCor and sCor denote partially pooled and separate correlations. ",
                          "pCut and sCut denote partially pooled and separate cutpoints. ",
                          "The two 2LC-MVOP models fit each condition separately."),
                        p("DGMs 1 and 2 have partially pooled cutpoints; DGMs 3 and 4 have separate cutpoints. ",
                          "Correlations are partially pooled in DGMs 1 and 3 and separate in DGMs 2 and 4. ",
                          "In DGMs 5 and 6 the conditions are independent given covariates and stratum. ",
                          "Only DGM 6 assumes conditional independence of the tests.")
                )
        )
)


##
## ---- Counts and percentages by outcome ---------------------------------------------------------------------------------------------
##

shinyApp(ui = ui, server = function(input, output, session) {

        output$counts <- renderUI({

                req(input$measure, input$panel, input$units)
                part <- results[results$DGM %in% sets[[input$panel]] & results$model %in% models, ]
                counts <- table(factor(part$outcome, levels = outcomes),
                                factor(part[[paste0(input$measure, "_group")]], levels = groups),
                                factor(part$model, levels = models))
                n <- nrow(unique(part[c("DGM", "N", "Nv", "prior")]))
                rows <- lapply(outcomes, function(outcome) {

                        label <- sub("^S[ep]: ", "", outcome)
                        row <- tags$tr(
                                tags$th(scope = "row", label),
                                lapply(models, function(model) {

                                        lapply(groups, function(group) {

                                                k <- counts[outcome, group, model]
                                                value <- if (input$units == "Counts") k else sprintf("%.1f%%", 100 * k / n)
                                                tags$td(class = tolower(group), title = paste(k, "of", n), value)

                                        })

                                }))
                        heading <- switch(outcome,
                                          "Se: ADOS-4" = "Sensitivity",
                                          "Sp: ADOS-4" = "Specificity",
                                          "Prevalences" = "Five prevalences together")
                        if (is.null(heading)) return(row)
                        tagList(tags$tr(class = "band", tags$th(colspan = 10, heading)), row)

                })
                tagList(
                        p(class = "reading", "Each model is classified in ", n, " scenarios per outcome. ",
                          "More than one model can be in Best in a scenario."),
                        div(class = "scroll", tabindex = 0,
                            tags$table(class = "counts",
                                tags$caption(names(measures)[measures == input$measure], " | ", input$panel),
                                tags$thead(
                                        tags$tr(tags$th(rowspan = 2, scope = "col", "Outcome"),
                                                lapply(models, function(m) tags$th(colspan = 3, scope = "colgroup", m))),
                                        tags$tr(lapply(rep(groups, length(models)), function(g) {

                                                tags$th(scope = "col", tags$u(g))

                                        }))),
                                tags$tbody(rows))))

        })

        output$rankings <- renderUI({

                req(input$outcome, input$pair, input$nv, input$prior, input$rank)
                dgms <- as.integer(input$pair) + 0:1
                x <- results[results$outcome == input$outcome & results$DGM %in% dgms &
                             results$Nv == input$nv & results$prior == input$prior, ]
                tagList(lapply(dgms, function(dgm) {

                        div(class = "scroll", tabindex = 0,
                            tags$table(class = "ranks",
                                tags$caption("DGM ", dgm, " | ", input$outcome),
                                tags$thead(tags$tr(tags$th(scope = "col", "Group"),
                                                   tags$th(scope = "col", "N = 500"),
                                                   tags$th(scope = "col", "N = 7500"))),
                                tags$tbody(lapply(groups, function(group) {

                                        tags$tr(tags$th(scope = "row", class = tolower(group), tags$u(group)),
                                                lapply(c("500", "7500"), function(n) {

                                                        y <- x[x$DGM == dgm & x$N == n &
                                                               x[[paste0(input$rank, "_group")]] == group, ]
                                                        order_y <- order(as.integer(y[[paste0(input$rank, "_rank")]]))
                                                        tags$td(if (!nrow(y)) "None" else lapply(order_y, function(i) {

                                                                div(class = "entry",
                                                                    tags$b(y$model[i]),
                                                                    span("[", y$RMSE[i], tags$sup(y$RMSE_symbol[i]),
                                                                         ", ", y$bias[i], tags$sup(y$bias_symbol[i]),
                                                                         "]"))

                                                        }))

                                                }))

                                }))))

                }))

        })

})
