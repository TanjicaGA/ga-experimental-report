options( stringsAsFactors=FALSE )

suppressPackageStartupMessages({
    library(shiny)
    library(shinyjs)
    library(devtools)
    library(ga.data)
    library(ga.gamap)
    library(ga.utils)
    library(ga.gamapqc)
    library(foreach)
    library(ggplot2)
    library(purrr)
    library(stringr)
    library(ga.software)
    library(ga.software.dd)
    library(dplyr)
    library(ga.biobank)
    library(ga.diversityindex)
    library(cowplot)
    library(tibble)
    
    
})

testfile <- file.path( Sys.getenv("BIOINFORMATICS"), "Experiments/AID/AID20/AID200625/Data/PlateScans/AID200625 L2001 LX1819 LAR original.csv" )
testfile_R <- file.path( Sys.getenv("BIOINFORMATICS"), "Production/Kitlot/R2103/Data/PlateScans/Q2-015 R2103 LX1819 LO.csv" )
run.gamap.from.plate.data <- function(x, input, stop.at, ... ) {

    args <- list(
        x=x,
        batch = input$kitlot,
        start.from = "file",
        qc.check.qcc30 = input$qcc30_filter,
        thalys.model = FALSE,
        ...
    )

    if(!missing(stop.at))
        args$stop.at <- stop.at

    do.call( gamap, args )

}

run.gamap.batchcorrect.qcc29.from.plate.data <- function(x, input, stop.at, ... ) {
  
  args <- list(
    x=x,
    batch = input$kitlot,
    start.from = "file",
    qc.check.qcc30 = input$qcc30_filter,
    qcc29.correction.variant="mean",
    ...
  )
  
  if(!missing(stop.at))
    args$stop.at <- stop.at
  
  do.call( gamap.batchcorrect.qcc29, args )
  
}
run.div.from.plate.data<-function(x,input,...)
{
      
  
  args<- list(
    x=x,
    batch=input$kitlot,
    start.from="file",
    qc.check.qcc30 = input$qcc30_filter,
    ...
    
  )
  do.call(divind, args)
}


translate.probes <- function( probes, mode=c("probe","phylum","bacteria") ) {
    mode <- match.arg( mode )
    prn <- paste( probe.numbers( probes ) )
    switch(
        mode,
        probe = probe.codes(probes),
        phylum = prn,
        bacteria = unlist(report.bacteria.names())[prn]
    )
}



DEBUG <- FALSE

## Define server logic required to draw a histogram
shinyServer(function(input, output, session) {

    input_file <- function() {
        b <- input$bc_file
        if( DEBUG ) {
            b$datapath <- testfile
            b$name <- basename(testfile)
        }
        b
    }
    

    ## FUNCTIONS
    

    qcc <- function(qn) {

        pd <- req(plateData())

        dd <- data.frame(
            QCC    = pd$Sample,
            DI        = din(),
            div    = div(),
            row.names = NULL
        )
        nn <- dd$QCC

        i <- grepl( paste0("^",qn), nn )

        d <- dd[i,]
        names(d)[1] <- qn

        return( d )
    }
    qctable <- function(qn) {

        pd <- req(plateData())
        pd$DI <- sprintf( "%.2f", req(din()) )
        pd$div <- sprintf( "%.2f", req(div()) )

      
        platform <- pd$Platform[1]
       	
        pd2 <- pd[ grep( paste0("^",qn), pd$Sample ),  ]

        i <- grep( "BLANK|UNI05|HYC01|DI|div", colnames(pd2), value=TRUE )
        pd3 <- pd2[, c("Sample","Row","Col","Well",i)]

        j <- grepl("BLANK", colnames(pd3))
        if( all(is.na(pd3[,j]))) {
            pd3 <- pd3[, !j]
        }

        xr <- probe.data( pd2 )

        if( platform == "lx200.RUOII" ) {
            pd3 <- pd3[, colnames(pd3) %!~% "BLANK[12]" ]
            xr <- xr[, colnames(xr) %!in% lx200.missing.probes() ]
        }
	      if( platform == "Lx200" ) {
            pd3 <- pd3[, colnames(pd3) %!~% "BLANK[12]" ]
            xr <- xr[, colnames(xr) %!in% lx200.missing.probes() ]
        }


        pd3$Total <- sprintf( "%.0f", rowSums(xr, na.rm=TRUE) )

        o <- order(
            pd3$Sample %!~% "^QCC30",
            pd3$Sample %!~% "^QCC29",
            pd3$Sample %!~% "^QCC23",
            pd3$Sample %!~% "^QCC33"
        )

        pd4 <- pd3[o,]

        for( v in c("Row","Col","Well") ) {
            pd4[,v] <- paste(pd4[,v])
        }

        cn <- colnames(pd4)

        pd5 <- foreach( i=1:ncol(pd4), .combine = cbind.data.frame ) %do% {
            v <- pd4[,i]
            d <- data.frame(v=v)
            colnames(d) <- cn[i]

            if( cn[i] == "UNI05" ) {
                d <- cbind.data.frame( d, "" )
                colnames(d)[2] <- "?"
            }


            d

        }

        colnames(pd5)[ colnames(pd5) == "?" ] <- ""
        pd5

    }
   
    ddQcTables <- function() {
        ##ADDED NEW FUNCTION FOR QC RANGES IN R KIT
        
        if(grepl("^R",input$kitlot)){
                
             
               pd<-req(plateData())
	             pd$Platform=rep("lx200.RUOII",length(pd$Platform))	
         }
        
        else{    
        
        pd <- req(plateData())
	
	}
        set.dd.qc.ranges(use.lower.qc.criterion=input$qcc30_filter)
        qc <- abundancy.table.qc( pd, start.from="file", batch=input$kitlot, report.per.sample=FALSE, kitlots=input$kitlot, akkermansia_pos=input$akkermansia_pos,variant="aa",bt.args=list())
    
        clear.dd.qc.ranges()
        
        
        qc.data <- attr( qc, "qc.data" )[["1"]]

        ## say( jsonlite::toJSON( qc.data, pretty=TRUE, auto_unbox=TRUE ))

        sum.probes <- function( .x, limit, cumsum=TRUE ) {
            l <- length( .x$probes[[limit]] )
            if( cumsum ) {
                n <- as.numeric( sub("\\D","", limit) )
                if( n < 3 )
                    l <- l + sum.probes( .x, paste0("±",n+1), cumsum=cumsum )
            }
            return( l )
        }
        list.probes <- function( .x, limit, cumsum=TRUE ) {
            p <- unique( translate.probes( .x$probes[[limit]], currentProbeAnnotation() ) )
            if( cumsum ) {
                n <- as.numeric( sub("\\D","", limit) )
                if( n < 3 )
                    p <- unique( append(p, list.probes( .x, paste0("±",n+1), cumsum=cumsum ) ))
            }
            return( p )
        }

        set.criteria <- function( set ) {
            l <- bacteria.table.qc.parameters(input$kitlot)[[set]]$limits
            paste( imap_chr( l, ~{ paste0( paste0("[ ±",.y), " <= " , .x, " ]" ) } ), collapse=" & " )
        }

       
    }
    

    plateData <- reactive({

        bc.file <- req(input_file())
        
        x_run=gamap(  
            x       = bc.file$datapath,
            stop.at = "file"
        )
       x_run
    })
    

    di <- reactive({
        pd <- req( plateData() )
	      if(grepl("^R",input$kitlot)){
  
               pd$Platform=rep("lx200.RUOII",length(pd$Platform))
         
         }
       
         run.gamap.from.plate.data( x=pd, input, stop.at="dysbiosis")
            
    })
    bt <- reactive({
        pd <- req( plateData() )
        if(grepl("^R",input$kitlot)){

               pd$Platform=rep("lx200.RUOII",length(pd$Platform))

         }

        b <- gamap.probe.levels.ga(
            x              = pd,
            start.from     = "file",
            batch          = input$kitlot,
            qc.check.qcc30 = input$qcc30_filter,
            akkermansia_pos= FALSE
        )
        bl <- bacteria.limits( dont.warn.missing.revision = TRUE, revision="rev5" )
        colnames(b) <- bl$Bacteria

        sn <- rownames(b)

        #b[ !grepl("QCC(30|29|23|33)",sn), ]
        b


    })
    norm_sig <- reactive({
      pd <- req( plateData() )
      if(grepl("^R",input$kitlot)){
        pd$Platform=rep("lx200.RUOII",length(pd$Platform))
      }
      
      
      run.gamap.batchcorrect.qcc29.from.plate.data( x=pd, input)
      
      
    })
    
    din <- reactive({
        pd <- req( plateData() )
	if(grepl("^R",input$kitlot)){
               pd$Platform=rep("lx200.RUOII",length(pd$Platform))
         }

          
          run.gamap.from.plate.data( x=pd, input)
          

    })
    
    
    div<-reactive({
   
      pd <- req( plateData() )
      if(grepl("^R",input$kitlot)){
               pd$Platform=rep("lx200.RUOII",length(pd$Platform))
         }

          run.div.from.plate.data(x=pd,input)
    })

    ## Page 1: DI table, BT and DI-Plot:

    output$BacteriaTable <- renderTable( bt(), digits=0, rownames=TRUE )
    i.qcc <- reactive( grepl( "^QCC", names(din()) ) )

    for( n in "Other" ) {
        output[[paste0(n,"table")]] <- renderTable({

            dd <- data.frame(
                Sample    = names(din()),
                DI        = din(),
                div       = div(),
                row.names = NULL
            )

            dd[!i.qcc(),]

        })
    }

                                                                                                                                                                                                                                                                                                                                                
  
    output$downloadResults <- downloadHandler(

        filename = function() {
            sub( "\\.csv$", "-results.csv", input_file()$name, ignore.case=TRUE )
        },

        content = function(file) {
            d <- req(din())
            #d <- d[ !grepl("QCC(30|29|23|33)",names(d)) ]
            b <- bt()
            div<-req(div())
            #div <- div[ !grepl("QCC(30|29|23|33)",names(div)) ]
            bl <- bacteria.limits()
            colnames(b) <- probe.numbers( bl$Probe )
            dd <- cbind.data.frame( Sample=names(d), DI=d, DIV=div,b )
            write.csv( dd, file,row.names=FALSE)
        }

    )
    output$downloadResults2 <- downloadHandler(
      
      filename = function() {
        sub( "\\.csv$", "-results_2.csv", input_file()$name, ignore.case=TRUE )
      },
      
      content = function(file) {
        d <- req(norm_sig())
        d[d<5]=-1
        data_norm_df<-as.data.frame(d) %>% rownames_to_column("Sample")
        data_norm_df$Sample<-gsub("\\.","-",as.character(data_norm_df$Sample))
        data_norm_df$AG0342=NULL
        data_norm_df$AG0854=NULL
        data_norm_df$AG1118=NULL
        data_norm_df$AG1267=NULL
        data_norm_df$AG1647=NULL
        data_norm_df$AG1652=NULL
        
        bacteria.table.revision <- available.bacteria.table.revisions()[1]
        d0 <- d <- ga.data::bacteria.limits( revision=bacteria.table.revision )
        colnames(data_norm_df)[2:49]<-d0$ProbeNo
        bn<-c("GA Sample ID",bacteria.names(d0$ProbeNo))
        bf<-rbind(bn,data_norm_df)
        write.csv( bf, file,row.names=FALSE)
      }
      
    )
    observeEvent( input_file(), {
        if( is.null(input_file()) ) {
            shinyjs::hideElement( id="download-button-column" )
        } else {
            shinyjs::showElement( id="download-button-column" )
            shinyjs::showElement( id="download-button-column2" )
        }
     })
    ## output$showDownload <- eventReactive( input_file(), {!is.null(input_file())}, ignoreInit=TRUE )

   

})
