suppressPackageStartupMessages({
    library(shiny)
    library(ga.data)
  #  library(bettertrace)
    library(shinyjs)
})

shinyUI(fluidPage(

    useShinyjs(),
    ## Application title
    ## headerPanel("Plate Analyzer"),

    tags$head(
        tags$style("#diPlot {height:60vh !important;}"),
        tags$link( rel="stylesheet", type="text/css", href="extra-styles.css" )
    ),

    tabsetPanel(

        tabPanel(

            "Experimantal Report",

            wellPanel(
                fluidRow(

                    column(
                        4,
                        fileInput("bc_file", label=h4("Plate Analyzer v4.0.0"),
                                  accept="text/csv" )
                    ),
                    column(
                        4,
                        selectInput(
                            "kitlot",
                            label=h4("Kitlot"),
                            choices=local({
                                ab <- available.batches()
                                o <- order( grepl("^[RLK]",ab), ab, decreasing=TRUE )
                                as.list(ab[o])
                            }),
                            selected = 1
                        )
                    ),
                    shinyjs::hidden(column(
                                 4,
                                 h4("DI, DIV and Bacteria Abundance Table"),
                                 downloadButton("downloadResults","Download",style="color:red"),
                                 style="color:red",
                                 id="download-button-column"
                             )),
                 
                  shinyjs::hidden(column(
                    4,
                    h4("Normalized signals"),
                    downloadButton("downloadResults2","Download",style="color:blue"),
                    style="color:blue",
                    id="download-button-column2"
                  ))
                ),
                fluidRow(
                  
                  ## COL 1-9
                  column(12,
                        
                         ## Controls:
                         wellPanel(
                           fluidRow(
                            
                             column(1,checkboxInput("qcc30_filter", label="QC on/off", value=TRUE))
                            
                           )
                         )
                  )
                ),
            )

            

        )
     )        
))
