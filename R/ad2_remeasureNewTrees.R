



#' 
#' Runs the function grabDBH( ) for all latest files in one directory
#' 
#' 
#' @param dir_completedInputLists path to the list of exported trees (new trees > 9000)
#' @param dirPath path to all processed files after function extractVegetation( )
#' @param appendix add string(s) with "_" to the fileFinders list to match different year sets
#' @param allTrees all trees considered, not only +9000 ids
#' @param tileClipping global setting for all tiles (standard setting 2x2 for small points, if large forest scan, set to 4x4 or 5x5 tiles)
#' @export
remeasureNewTrees <- function(dir_completedInputLists, appendix = "", fileFinders_selected = "", 
                              filterDIST = 50, filterINT = 50, filterKDE = 94, 
                              dirPath = paste0(getwd(), "/"), tileClipping = 2, nr_cores = 1, allTrees = F){
  
  {
    
    suppressPackageStartupMessages(library("Cairo", character.only = T))
    suppressPackageStartupMessages(library("data.table", character.only = T))
    suppressPackageStartupMessages(library("dplyr", character.only = T))
    
    #plot(1, 1, type = "n", xaxt = "n", yaxt = "n", 
    #     ylab = "", xlab = "", main = "initializing plot area", bty = "n")
    
    #dir_completedInputLists <- "D:/completed_220422_in_all/"
    
    lists <- list.files(dir_completedInputLists, pattern = "_trees_", full.names = T)
    cat("BATCH REMEASURING NEW TREES\n")
    cat("Analyzing directory with completed lists:\n     ", dir_completedInputLists)
    
    fileFinders_list <- sub("_.*", "", basename(lists))
    
    date_time <- sub(".*_.*_.*_([0-9]{8}_[0-9]{6}).*", "\\1", 
                     basename(lists))
    
    inputFiles <- data.frame(
      fileFinders_list = fileFinders_list,
      date_time = date_time,
      listPath = lists,
      stringsAsFactors = FALSE
    )
    
    inputFiles$date_time <- as.POSIXct(inputFiles$date_time, 
                                       format = "%Y%m%d_%H%M%S")
    
    uniqueFiles_total <- inputFiles %>%
      group_by(fileFinders_list) %>%
      slice_max(order_by = date_time, n = 1) %>%
      ungroup()
    
    head(uniqueFiles_total)
    cat("\ncontaining", nrow(uniqueFiles_total), "unique fileFinders")
    cat(" (of total", length(lists), "lists)\n")
    
    
    if(length(fileFinders_selected) < 2 && fileFinders_selected == ""){
      fileFinders_existing <- list.files(paste0(dirPath, "_total_ground_veg/"), pattern = "_clusterSlice_100to300.laz")
      fileFinders_existing <- gsub("_clusterSlice_100to300.laz", "", basename(fileFinders_existing))
      # 
      # fileFinders_existing <- basename(list.dirs(dirPath, recursive = F))
      # fileFinders_existing <- fileFinders_existing[grep("_ALLGO", 
      #                                                   basename(fileFinders_existing))]
      # 
      # if(length(fileFinders_existing) == 0){
      #     fileFinders_existing <- basename(list.dirs(dirPath, recursive = F))
      #     fileFinders_existing <- fileFinders_existing[ !endsWith(fileFinders_existing, "_images") ]
      #     fileFinders_existing <- fileFinders_existing[ !endsWith(fileFinders_existing, "_in_laz") ]
      #     fileFinders_existing <- fileFinders_existing[ !endsWith(fileFinders_existing, "_total_ground_veg") ]
      #     fileFinders_existing <- fileFinders_existing[ !endsWith(fileFinders_existing, "app") ]
      #     fileFinders_existing <- fileFinders_existing[ !endsWith(fileFinders_existing, "appOld") ]
      #     fileFinders_existing <- fileFinders_existing[ !endsWith(fileFinders_existing, "parallel_console") ]
      #     fileFinders_existing
      # }
      cat("Working directory", dirPath, "\ncontaining", length(fileFinders_existing), "fileFinders.\n")
      print(fileFinders_existing)
      
    } else {
      fileFinders_existing <- fileFinders_selected
      cat("Working in", dirPath, "\nselecting", length(fileFinders_existing), "fileFinders.\n")
    }
    
    
    if(appendix != ""){
      uniqueFiles_total$fileFinders_list <- paste0(uniqueFiles_total$fileFinders_list, "_", appendix)
    }
    uniqueFiles <- uniqueFiles_total[
      is.element(toupper(uniqueFiles_total$fileFinders_list), 
                 toupper(fileFinders_existing)), ]
    
    
    if(nrow(uniqueFiles) != length(fileFinders_existing)){
      cat("WARNING - some plots or lists are missing:\n")
      if(nrow(uniqueFiles) > length(fileFinders_existing)){
        # more lists than filefinders
        cat("Missing fileFinders (no point cloud set detected):")
        cat(paste(uniqueFiles$fileFinders_list[!is.element(uniqueFiles$fileFinders_list, fileFinders_existing)], collapse = ", "))
        cat("\n")
        
      } else {
        # more existing fileFinders than lists
        cat("Missing lists (no completed app file for existing point cloud set:")
        cat(paste(fileFinders_existing[!is.element(fileFinders_existing, uniqueFiles$fileFinders_list)], collapse = ", "))
        cat("\n")
      }
      
    }
    
    cat("\n\nProcessing now", nrow(uniqueFiles), "fileFinders:\n")
    cat("Ranging from", uniqueFiles$fileFinders_list[1], "to", 
        uniqueFiles$fileFinders_list[length(uniqueFiles$fileFinders_list)], "\n")
    
  }
  
  
  if(nr_cores == 1){
    # SERIAL SCRIPT
    for(i in 1:nrow(uniqueFiles)){
      nowFileFinder <- uniqueFiles$fileFinders_list[i]
      nowTreeList <- uniqueFiles$listPath[i]
      
      {
        #LASfile <- NA
        cat("\n###########################\n",
            "#\n",
            "# REMEASURING NEW TREES #", i, "\n", sep = "")
        cat("# FILEFINDER =",nowFileFinder,"\n")
        cat("# COMPLETED LIST =",nowTreeList,"\n")
        cat("# TODAY IS", paste(Sys.time()),"\n")
        cat("#\n")
        cat("#############################\n")
      }
      
      
      try(grabDBH(nowFileFinder, treeList.path = nowTreeList, allTrees = allTrees, 
                  filterDIST = filterDIST, filterINT = filterINT, filterKDE = filterKDE,  
                  regenerateCylinderLAS = T, tileClipping = tileClipping))
      
    }
    
    
  } else {
    # PARALLEL SCRIPT
    
    
    
    cat("\n\n")
    if(nrow(uniqueFiles) < 50){
      print(data.frame("fileFinder" = uniqueFiles$fileFinders_list, 
                       "path_to_completedList" = basename(uniqueFiles$listPath)), row.names = F)
      cat("\n\n")
    }
    
    
    {
      #LASfile <- NA
      cat("\n###########################\n",
          "#\n",
          "# REMEASURING NEW TREES PARALLEL FOR", nrow(uniqueFiles), "SETS\n", sep = "")
      cat("# ON", nr_cores, "PARALLEL CORES\n")
      cat("# TODAY IS", paste(Sys.time()),"\n")
      cat("#\n")
      cat("#############################\n")
    }
    
    
    
    if(nr_cores > nrow(uniqueFiles)) nr_cores <- nrow(uniqueFiles)
    
    cat("Circle-fitting parallel on", nr_cores,"cores...\n")
    
    if (.Platform$OS.type == "windows") {
      library(doParallel)
      cl <- makeCluster(nr_cores, outfile="")
      registerDoParallel(cl)
      cat("   (on windows system using doParallel)\n")
    } else {
      doParallel::registerDoParallel(cores = nr_cores)
      cat("   (on Unix-like system (macOS/Linux) using doParallel fork backend)\n")
    }
    cat("\n")
    
    
    i <- 1
    timePar1 <- Sys.time()
    
    fdc <<- foreach(i = 1:nrow(uniqueFiles), .errorhandling = 'remove',
                    .packages = c("treeX", "dplyr", "mgcv", "spatstat", "Morpho", "Rvcg", "rgl"), 
                    .verbose = FALSE, 
                    .export = c("grabDBH")) %dopar% {
                      nowFileFinder <- uniqueFiles$fileFinders_list[i]
                      nowTreeList <- uniqueFiles$listPath[i]
                      
                      try(grabDBH(nowFileFinder, treeList.path = nowTreeList, allTrees = allTrees,  
                                  filterDIST = filterDIST, filterINT = filterINT, filterKDE = filterKDE,  
                                  regenerateCylinderLAS = T, tileClipping = tileClipping))
                    }
  }
  
}





calcSensorDist <- function(las, trajPath){
  suppressPackageStartupMessages(library("data.table", character.only = T))
  # ---------- TOTAL TIMER ----------
  t_total_start <- Sys.time()
  
  # Extract data
  x <- las@data$X
  y <- las@data$Y
  z <- las@data$Z
  t_points <- las@data$gpstime
  min_t_points <- min(t_points, na.rm = TRUE)
  
  # ---------- LOAD TRAJECTORY ----------
  #cat("traj read + ")
  
  co <- suppressWarnings(traj <- fread(trajPath, sep = " ", header = "auto"))
  colnames(traj)[1] <- "world_time"
  setnames(traj, make.names(names(traj)))
  
  t_traj <- as.numeric(traj[["world_time"]])
  min_t_traj <- min(t_traj, na.rm = TRUE)
  if(min_t_traj != min_t_points){
    warning(paste0("Trajectory time was forced to begin with laz gps time!\n", 
                   "Might induce filterDist inacurracies...\n", 
                   "Regarding traj: ", basename(trajPath)))
    cat("!!! Trajectory time does not equal laz gps time!\n")
    cat("Minimum t_traj =", min_t_traj, "and t_points =", min_t_points, "\n")
    deltaT <- min_t_traj - min_t_points
    cat("Shifting t_traj to t_points by subtracting", deltaT, "...\n")
    t_traj <- t_traj - deltaT
    min_t_traj <- min(t_traj, na.rm = TRUE)
    if(min_t_traj == min_t_points){
      cat("Equal starting point of trajectory forced!\n")
    } else {
      stop("Error in calculating traj distance - no common starting point!")
    }
  }
  x_traj <- as.numeric(traj[["x"]])
  y_traj <- as.numeric(traj[["y"]])
  z_traj <- as.numeric(traj[["z"]])
  
  # ---------- SORT TRAJECTORY ----------
  #cat("sort + ")
  
  order_idx <- order(t_traj)
  
  t_traj <- t_traj[order_idx]
  x_traj <- x_traj[order_idx]
  y_traj <- y_traj[order_idx]
  z_traj <- z_traj[order_idx]
  
  # ---------- MATCHING ----------
  #cat("match + ")
  
  idx <- findInterval(t_points, t_traj)
  if(sum(idx == 0)==length(idx)){
    # traj timestamp doesn't match laz timestamp - move laz timestamp to beginning of traj
    stop("Error - traj distance still not matching to laz gps time...")
  }
  
  idx[idx < 1] <- 1
  idx[idx >= length(t_traj)] <- length(t_traj) - 1
  
  #left <- idx
  #right <- idx + 1
  #choose_right <- abs(t_traj[right] - t_points) < abs(t_traj[left] - t_points)
  #nearest_idx <- ifelse(choose_right, right, left)
  nearest_idx <- idx
  
  xs <- x_traj[nearest_idx]
  ys <- y_traj[nearest_idx]
  zs <- z_traj[nearest_idx]
  
  # ---------- COMPUTE DISTANCE ----------
  #cat("dist calc + ")
  
  dist <- round(sqrt((x - xs)^2 + (y - ys)^2 + (z - zs)^2),2)*100
  
  # ---------- ADD DIMENSION ----------
  #cat("add.\n")
  
  las <- add_lasattribute_manual(
    las,
    x = dist,
    name = "SensorDistance",
    desc = "cm dist scanhead to point", 
    type = "ushort"
  )
  
  # ---------- TOTAL END ----------
  t_total_end <- Sys.time()
  
  cat(sprintf("Sensor distance computed in %.2f sec\n", as.numeric(difftime(t_total_end, t_total_start, units = "secs"))))
  return(las)
}



grabDBH_i <- function(seedLAS, nowMeta, 
                      filterDIST = 50, filterINT = 50, filterKDE = 94, 
                      circleImagePath = paste0(getwd(), "/circleFits/")){
  
  # seedLAS 
  # nowMeta = clustList[i,]
  # circleImagePath = circleImagePath
  
  if(!dir.exists(circleImagePath)) dir.create(circleImagePath, recursive = T)
  dbhStart <- Sys.time()
  
  nowId <- nowMeta$id
  nowDBHref <- nowMeta$dbh.ref
  
  clustCloud <- filter_poi(seedLAS, StemID == nowId)
  
  nPointsOri <- clustCloud@header@PHB$`Number of point records`
  #plot(clustCloud)
  
  
  
  nowMeta$nP.orig <- nPointsOri
  
  if(nPointsOri < 10){
    cat("\n",nowMeta$id, "- too few points in seed, skip this one\n")
    return(nowMeta)
  }
  
  if(filterDIST < 100){
    # DISTANCE FILTERING
    thresholdDIST <- quantile(clustCloud@data$SensorDistance, filterDIST / 100, na.rm = TRUE) # all above are 5 %
    if(thresholdDIST > 0){
      clustCloud <- filter_poi(clustCloud, SensorDistance < thresholdDIST)
    } else {
      cat("!!! SENSOR DISTANCE NOT ACCOUNTED FOR, QUANITLE REPORTED 0! CHECK SENSOR DISTANCE FIELD IN SEEDLAS!\n\n")
      warning(paste0("Sensor distance not found - setting filterDIST to 100% in stem ", nowId))
      }
  }
  
  if(filterINT < 100){
    # INTENSITY FILTERING
    thresholdINT <- quantile(clustCloud@data$Intensity, 1 - filterINT / 100, na.rm = TRUE) # all above are 5 %
    clustCloud <- filter_poi(clustCloud, Intensity > thresholdINT)
    #cat(" ", clustCloud@header@PHB$`Number of point records`, "pts ")
  }
  
  if(filterKDE < 100){
    # WEIGHED KERNEL DENSITY 2D
    #image(kde$eval.points[[1]], kde$eval.points[[2]], kde$estimate,
    # col = viridis::viridis(20), xlab = "x", ylab = "y")
    kde_dat <- data.frame("x" = clustCloud@data$X, "y" = clustCloud@data$Y)
    
    kde_sample <- ks::kde(x = kde_dat, eval.points = kde_dat)
    #n_cols <- 20
    #quantiles <- quantile(kde_sample$estimate, probs = seq(0, 1, l = n_cols + 1))
    #col <- viridis::viridis(n_cols)[cut(kde_sample$estimate, breaks = quantiles)]
    #points(kde$x, pch = ".", col = col) # The data is returned in $x
    #plot(kde$x, col = col, pch = 19, xlab = "x", ylab = "y")
    clustCloud <- add_lasattribute(clustCloud, kde_sample$estimate, name = "kde", desc = "2D kernel density")
    
    # KDE filtering for circles density
    #hist(kde_sample$estimate)
    threshold_kde <- quantile(clustCloud@data$kde, 1 - filterKDE / 100, na.rm = TRUE) # all above are 5 %
    clustCloud <- filter_poi(clustCloud, kde > threshold_kde)
  }
  
  nPoints <- clustCloud@header@PHB$`Number of point records`
  nowMeta$nP.filt <- nPoints
  
  #plot(clustCloud)
  
  if(nPoints < 10){
    cat("\n",nowMeta$id, "- too few points in seed, skip this one\n")
    return(nowMeta)
  }
  
  #plot(clustCloud@data$X, clustCloud@data$Y, pch = ".", col = clustCloud@data$kde, asp = 1)
  
  sliceHeight <- 0.1 # m
  slices <- seq(from = clustCloud@header@PHB$`Min Z`,
                to = clustCloud@header@PHB$`Max Z`, by = sliceHeight)
  
  
  par(mfrow = c(1, 1))
  {
    library(Cairo)
    CairoPNG(filename = paste0(circleImagePath, nowId, "_circles.png"), width = 1400, height = 800)
    par(mfrow = c(3, 4), oma = c(1,1,4,1))
    circles <- NULL
    
    for(j in 1:length(slices)){
      par.circle.1 <- rep(-1, 7)
      slice <- filter_poi(clustCloud, Z >= slices[j], Z < slices[j] + sliceHeight)
      #cat("There were", thMk(slice@header@PHB$`Number of point records`), "points found.\n")
      #plot(slice@data$Y, slice@data$X, pch = ".", col = slice@data$Intensity)
      #hist(slice@data$Intensity)
      #filterINT <- 100
      #threshold <- quantile(slice@data$Intensity, 1 - filterINT / 100) # all above are 5 %
      #lasInt <- filter_poi(slice, Intensity >= threshold)
      #cat("After Intensity filtering there are", thMk(lasInt@header@PHB$`Number of point records`), "points remaining (equals only",
      # round(lasInt@header@PHB$`Number of point records` / slice@header@PHB$`Number of point records`*100, 1), "% of original data).\n")
      lasInt <- slice # no intensity filtering
      
      if(lasInt@header@PHB$`Number of point records` < 5){
        #cat("SLICE",j,"- TOO LITTLE POINTS IN SLICE!\n")
        next()
      }
      
      class(try({
        plot(lasInt@data$X, lasInt@data$Y, pch = 16, col = "black", asp = 1, cex = 0.5)
        points(nowMeta$x.ref, nowMeta$y.ref, col = "grey", cex = 2, pch = 4)
        
        # c2 <- CircleFitByLandau(cbind(lasInt@data$X, lasInt@data$Y), IterMAX = 1000)
        #
        # draw.circle(c2[1], c2[2], c2[3] / 2, border = "red")
        #
        
        nowErr <- FALSE
        
        tryCatch({
          co <- capture.output(
            find.clust.circ <- circMclust(datax=lasInt@data$X,
                                          datay=lasInt@data$Y,
                                          method="const",
                                          # nx=1, ny=1, nr=1, # nx=10, ny=10, nr=25,
                                          #nx=25, ny=25, nr=5,
                                          nx=10, ny=10, nr=5,
                                          minsr=0.01, maxsr=0.5,
                                          brmaxit = 200,
                                          nc=2, # nc=1,
                                          # minsd=0.1, maxsd=0.5,
                                          bw=0.01 # bw=0.05
            ))},
          error = function(error_condition) {
            #cat("Error in the circle finding in slice",j,"!\n")
            nowErr <<- TRUE
          })
        
        if(nowErr){
          nowErr <<- FALSE 
          tryCatch({
            co <- capture.output(
              find.clust.circ <- circMclust(datax=lasInt@data$X,
                                            datay=lasInt@data$Y,
                                            method="const",
                                            # nx=1, ny=1, nr=1, # nx=10, ny=10, nr=25,
                                            #nx=25, ny=25, nr=5,
                                            nx=5, ny=5, nr=3,
                                            minsr=0.01, maxsr=0.5,
                                            brmaxit = 200,
                                            nc=2, # nc=1,
                                            # minsd=0.1, maxsd=0.5,
                                            bw=0.01 # bw=0.05
              ))},
            error = function(error_condition) {
              #cat("Error in the circle finding in slice",j,"!\n")
              nowErr <<- TRUE
            })
        }
        
        
        if(nowErr){
          #cat("NEXT SLICE\n")
          plot(1, type = "n")
          next()
        }
        
        if(!is.null(find.clust.circ)){
          par.circle.1 <- as.numeric(bestMclust(find.clust.circ, 1))
          dbh.circle <- round(2 * par.circle.1[3] * 100, 3)
          x.circle <- par.circle.1[1]
          y.circle <- par.circle.1[2]
          mtext(paste0("x=", round(x.circle, 1), " \ny=", round(y.circle, 1),
                       " \nd=", round(dbh.circle, 1), " "),
                side = 1, adj = 1, line = -2, col = "red", cex = 1.5)
          
          mtext(paste0(" move ", round(100*sqrt((x.circle - nowMeta$x.ref)^2 + (y.circle - nowMeta$y.ref)^2), 1)),
                side = 1, adj = 0, line = -2, col = "grey", cex = 1.5)
          draw.circle(x.circle, y.circle, dbh.circle / 200, border = "red")
          
          points(x.circle, y.circle, col = "red", cex = 2, pch = 4)
          lines(x = c(x.circle, nowMeta$x.ref),
                y = c(y.circle, nowMeta$y.ref), col = "grey")
          
          par.circle.1[6] <- NA
          par.circle.1[7] <- NA
        } else {
          circles <- cbind(circles, par.circle.1)
          #cat("SLICE",j,"- IMPLEMENT SOMETHING, CIRCLE DOESN'T WORK!\n")
          next()
        }
        
        
        # ESTIMATE GAM DBH FROM POINTS
        if(!is.null(find.clust.circ)){
          
          #plot(plot.j$X, plot.j$Y, asp=1)
          auffalten <- lasInt@data
          x_null <- auffalten$X - x.circle
          y_null <- auffalten$Y - y.circle
          
          auffalten$dist <- sqrt(x_null**2 + y_null**2)
          auffalten$winkel <- atan2(y_null, x_null)
          
          
          
          
          # shift starting point
          if(1==1){
            
            # detect quarter with max points and then sixteenth with max points, take average as starting point
            ho <- hist(auffalten$winkel, breaks = c(seq(from=-pi, to = pi + 0.1, by = pi/2)), plot = F)
            quarter.from <- ho$breaks[which(max(ho$counts) == ho$counts)[1]]
            quarter.to <- quarter.from + pi/2
            auffalten_quart <- auffalten[auffalten$winkel >= quarter.from & auffalten$winkel <= quarter.to,]
            ho2 <- hist(auffalten_quart$winkel, breaks = c(seq(from=quarter.from, to = quarter.to + 0.1, by = pi/8)), plot = F)
            piece.from <- ho2$breaks[which(max(ho2$counts) == ho2$counts)[1]]
            piece.to <- piece.from + pi/8
            shift_maxDensity <- mean(piece.from, piece.to)
            
            
            
            auffalten$winkel_old <- auffalten$winkel
            #plot(auffalten$winkel_old, auffalten$dist, xlim=c(-pi, pi), ylim=c(0, 0.5), xlab="Winkel", ylab="Distanz")
            #abline(v = shift_maxDensity, col = "green")
            
            auffalten$winkel <- auffalten$winkel - (shift_maxDensity + pi)
            auffalten$winkel[auffalten$winkel < -pi] <- auffalten$winkel[auffalten$winkel < -pi] + 2*pi
            
          }
          
          #range(auffalten$winkel)
          
          nowErr <- FALSE
          tryCatch({
            gam_winkel <- mgcv::gam(dist ~ s(winkel, bs="cc"), data = auffalten)}, 
            error = function(error_condition) {
              #cat("Error in the gam in slice",j,"!\n")
              nowErr <<- TRUE
            })
          
          
          if(nowErr){
            #cat("NEEEXTice!")
            plot(1, type = "n")
            circles <- cbind(circles, par.circle.1)
            next()
          } 
          
          #gam.check(gam_winkel)
          #summary(gam_winkel)
          res_gam <- residuals(gam_winkel) #Residuen vom GAM
          #hist(res_gam)
          sd(res_gam) #Standardabweichung Residuen #0.02072122
          
          #st_res_gam <- (res_gam - mean(res_gam))/sd(res_gam) #Standardisierte Residuen vom Gam
          #hist(st_res_gam)
          
          
          gamfunc <- function(winkel) { predict(gam_winkel, newdata=data.frame("winkel"=winkel)) }
          
          werte <- data.frame("winkel"=seq(-pi, pi, 2*pi/360))
          werte$ergeb <- gamfunc(werte$winkel)
          
          #title(main = paste(cluster.vec[i], "_", cluster2[clust2], "_", cluster3[clust3], ", ", u.grenzen.vec[j], sep=""))
          
          #?gam
          
          vorhersage <- data.frame("winkel"=seq(-pi, pi, 2*pi/360))
          vorhersage$dist <- gamfunc(vorhersage$winkel)
          vorhersage$winkel <- vorhersage$winkel + (shift_maxDensity + pi)
          vorhersage$X <- x.circle + cos(vorhersage$winkel) * vorhersage$dist
          vorhersage$Y <- y.circle + sin(vorhersage$winkel) * vorhersage$dist
          
          #plot(auffalten$X, auffalten$Y, asp=1) #Zeichnen der Punkte
          
          w <- owin(poly=list(x=c(vorhersage$X), y=c(vorhersage$Y)))
          
          #d aus flaeche
          area <- area.owin(w)
          d.gam <- sqrt(area/pi*4) * 100 #d aus flaeche
          
          
          #points(vorhersage$X, vorhersage$Y, col=2, cex=1.5, pch=18)
          # green line is the starting point of the gam
          lines(x = c(x.circle, x.circle + d.gam/200 * cos(shift_maxDensity)),
                y = c(y.circle, y.circle + d.gam/200 * sin(shift_maxDensity)), col = "green")
          plot(w, add=T, border = "green")
          
          plot(auffalten$winkel, auffalten$dist, xlim=c(-pi, pi), ylim=c(0, 0.5), xlab="Winkel", ylab="Distanz")
          lines(werte$winkel, werte$ergeb, col="green", lwd=2)
          mtext(paste0("sd=", round(sd(res_gam)*100,1),
                       " \nd.gam=", round(d.gam, 1), " "),
                side = 3, adj = 1, line = -5, col = "green", cex = 1.5)
          
          #title(main = paste(cluster.vec[i], "_", cluster2[clust2], "_", cluster3[clust3], ", ", u.grenzen.vec[j], ", \n d.circ: ",
          #                   round(dbh.circle, 2), ", d.circ2: ", round(dbh.circle.2, 2), ", d.ell: ", round(dbh.ellipse, 2), ", d.gam: ", round(d.gam, 2), sep=""))
          
          d.gam
          par.circle.1[6] <- d.gam
          par.circle.1[7] <- sd(res_gam)*100
          
          
        }
        
        circles <- cbind(circles, par.circle.1)
      }))
    }
    
    try(mtext(
      paste0(nowMeta$id, 
             " dbhs: circ ", round(median(circles[3, ])*200, 1),
             " (vr", round(sd(circles[3, ]*200, na.rm = T),2), ")",
             " gam ", round(median(circles[6, ], na.rm = T), 1), 
             " (vr", round(sd(circles[6, ], na.rm = T),2), ")",
             " sd ", round(median(circles[7, ], na.rm = T), 1), 
             " (vr", round(sd(circles[7, ], na.rm = T),2), ")",
             " --- alt ", round(nowMeta$dbh.ref, 1)), 
      outer = T, cex = 3
    )
    )
    
    dev.off()
    dbhStop <- Sys.time()
    if(!is.null(circles)){
      x.mean <- round(median(circles[1, ]), 3)
      y.mean <- round(median(circles[2, ]), 3)
      dbh.mean <- round(median(circles[3, ], na.rm = T)*200, 3)
      dbh.gam.mean <- round(median(circles[6, ], na.rm = T), 3)
      gam.sd.mean <- round(median(circles[7, ], na.rm = T), 3)
      
      #cat("DBH circle", dbh.mean, "cm and gam",dbh.gam.mean,"cm in", round(timeNB, 1), units(timeNB), "\n")
      
      nowMeta$dbh <- dbh.mean
      nowMeta$dbh.gam <- round(dbh.gam.mean,2)
      nowMeta$sd.gam <- gam.sd.mean
      nowMeta$var.dbh <- round(sd(circles[3, ]*200, na.rm = T),2)
      nowMeta$var.dbh.gam <- round(sd(circles[6, ], na.rm = T),2)
      nowMeta$var.sd.gam <- round(sd(circles[7, ], na.rm = T),4)
      # HUOM: Not real variance, but sd just to prevent name confusion with gam sd (scattering)
      nowMeta$x <- x.mean
      nowMeta$y <- y.mean
      nowMeta$slices <- length(slices)
      nowMeta$move <- round(100*sqrt((x.mean - nowMeta$x.ref)^2 + (y.mean - nowMeta$y.ref)^2), 1)
    } else {
      #cat("No DBH estimated in", round(timeNB, 1), units(timeNB), "\n")
    }
    
    timeNB <- as.numeric(difftime(dbhStop, dbhStart, units = "secs"))
    nowMeta$timeSec <- round(timeNB, 1)
    
    
    #dev.off()
    
  }
  
  return(nowMeta)
  
}




# new idea to prevent merging of close together trees: 
# _______________________________________________________
#
# it is very important that a clean seed set is produced, 
# therefore it would be good to calculate nearest distance to the neighbor, 
# and if that is closer than the enlarged distance, lets say 1.5x radius, 
# then use only radius + a little bit of tolerance, or, better, move away 
# from other tree in opposite direction (to yield a lune halfmoon)
#
#


#' Remeasure best fitting DBH for new trees that have xy and approximate DBH
#'
#'
#' @param treeList.path input path of trees that should be re-measured
#' @param tileClipping how many tiles should be created (3 means: 3x3 = 9 tiles), set to 4 (= 16 tiles) for big files, for circular plots 2 is fine or even 1 (smaller than 10 m radius)
#' @param regenerateCylinderLAS creates new cylinderLAS for measuring diameters, set FALSE only if cylinderLAS is already up to date, otherwise some trees might be missing
#' @param allTrees set this TRUE to also measure trees with numbers less than 9000
#' @param retainPointClouds set this TRUE to quicken repetitive measurements for parameter tuning (saves input point clouds in LAS_ground and LAS_veg)
#' @param new.numbers assign new sequential numbers for circles (1 being the thickest tree)
#' @param moveOnly set to TRUE to keep old DBHs in the main list (in case there is a lot of movement expected and circles are not perfectly centered)
#' @param filterINT quantile that is kept with highest intensity (remove branches), default: 50, 95 means that only 5 percent are cut away (takes longer)
#' @param filterDIST quantile that is kept with closest points from trajectory, default: 50, 95 means that only 5 percent are cut away (takes longer)
#' @param frame.up delta z up from 1.30 m for circle fitting
#' @param frame.down delta z down from 1.30 m for circle fitting
#' @param frame.rad re-locating circles: factor of which input DBH will be multiplied to extend circle-fitting
#' @param frame.minD minimum distance (in meter) to fetch the circle around for re-locating, set to 1 m for a tolerant fit (mis-matching systems)
#' @export
grabDBH <- function(fileFinder, 
                    
                    treeList.path = NA, 
                    transformList.fileFinder = "", 
                    transformList.path = "",
                    transformList.matrix = "",
                    transformSlice = "_clusterSlice_120to140.laz",
                    moveOnly = F,
                    
                    filterDIST = 50, 
                    filterINT = 50, 
                    filterKDE = 94, 
                    
                    nr_cores = 1,
                    
                    dirPath = paste0(getwd(), "/"),
                    tileClipping = -1, 
                    overWriteDBHlist = TRUE, # shall old trees_dbh.txt be replaced for segmenting new volumes
                    keepBorderTrees = F, # set TRUE if there are many trees outside of DTM (check if thats a good idea)
                    regenerateCylinderLAS = T, 
                    
                    
                    retainPointClouds = F,
                    allTrees = F, new.numbers = F, 
                    frame.up = 0.3, frame.down = 0.3, 
                    frame.rad = 1.3, frame.minD = 0.05){
  library(treeX)
  library(mgcv)
  library(spatstat)
  library(Cairo)
  library(Morpho)
  library(Rvcg)
  library(rgl)
  
  
  if(2==1){
    filterDIST = 50
    filterINT = 70
    nr_cores = 1
    dirPath <- "D:/Species/awayyyyy/"
    treeList.path <- "Z:/DIGI_LF/Baumfindung/app/_completed_2/116_trees_all_20261217_210350_db.txt"
    fileFinder <- "116"
    regenerateCylinderLAS = F
    allTrees = T
    new.numbers = F
    tileClipping = 3
    
    frame.up = 0.3
    frame.down = 0.3
    frame.rad = 1.6
    # OLD #frame.rad.impr = 3
    frame.minD = 1
    
    
    
    allTrees = F
    new.numbers = F 
  }
  
  groundPath <- "_total_ground_veg/"
  dbhPath <- paste0(dirPath, fileFinder, "_ALLGO_100to300_dbh/")
  if(!dir.exists(dbhPath)){
    dbhPath <- paste0(dirPath, fileFinder, "/")
  }
  if(!dir.exists(dbhPath)){
    dir.create(dbhPath)
  }
  circleImagePath <- paste0(dbhPath, "circleFits/")
  if(!dir.exists(circleImagePath)) dir.create(circleImagePath)
  
  if(transformList.fileFinder != ""){
    if(transformList.path == ""){
      transformList.path <- paste0(dirname(dirname(treeList.path)), "/")
    }
  }
  
  sink(paste0(dbhPath,"grabDBH_",format(Sys.time(), "%Y%m%d_%H%M"),"_Rcons.txt"), append = TRUE, split = TRUE)
  
  cat("Starting with dbh re-measurement for set",fileFinder,"\n")
  
  
  cat("Today is", format(Sys.time()), "\n")
  
  allStart <- Sys.time()
  # Seed DBH Measurement mode, here the DBH will be calculated
  # from a 80 cm cylinder with frame up and down borders (30 cm pre-setting)
  
  #plot(clustCloud)
  
  #plot(clustCloud@data$X, clustCloud@data$Y, pch = ".", col = clustCloud@data$Intensity, asp = 1)
  
  
  
  if(is.na(treeList.path)){
    # automatically detect treeList.path
    if(transformList.fileFinder != "" && transformList.path != ""){
      treeList.path <- paste0(transformList.path, "/",
                              transformList.fileFinder, "/trees_dbh.txt")
      if(!file.exists(treeList.path)){
        treeList.path <- paste0(transformList.path, "/",
                                transformList.fileFinder, "_ALLGO_100to300_dbh/trees_dbh.txt")
      }
      if(!file.exists(treeList.path)){
        stop(paste0("The set ", transformList.fileFinder, " for transforming old tree positions\n",
                     "        in \"", transformList.path, "\" contains no trees_dbh.txt!\n", 
                    "Please specify \"treeList.path\" or remove transform arguments\n"))
      }
    } else {
      treeList.path <- paste0(dbhPath, "trees_dbh.txt")
      if(!file.exists(treeList.path)){
        stop(paste0("Please specify a tree list in \"treeList.path\"\n",
                    "        No trees_dbh.txt was found in \"", dirPath,"\"  !\n"))
      }
    }
  }
  
  cat("Reading tree list from", treeList.path, ".\n\n")
  tryCatch({
    metaList <- read.table(treeList.path, header = T, sep = "\t")
  }, error=function(cond) {
    metaList <<- read.csv(treeList.path)
  })
  
  
  
  if(transformList.fileFinder != "" | transformList.matrix != ""){
    cat("TRANSFORMING old tree position list\n")
    movingTrees1 <- Sys.time()
    
    
    
    if(transformList.matrix == ""){
      
      
      path_oldSlice <- paste0(transformList.path, "/_total_ground_veg/", transformList.fileFinder, transformSlice)
      if(!file.exists(path_oldSlice)){
        stop(paste0("Could not transform, old slice file is missing in", 
                    path_oldSlice, "\n"))
      }
      cat(" - reading slice at old tree list from", basename(path_oldSlice), "\n")
      co <- capture.output(oldSlice <- readLAS(path_oldSlice))
      #oldSlice <- voxelize_points(oldSlice, 0.005)
      # keep the full old slice to match few points of new slice into it
      oldSlice@data$Z <- 0
      
      path_newSlice <- paste0(dirPath, "/_total_ground_veg/", fileFinder, transformSlice)
      if(!file.exists(path_newSlice)){
        stop(paste0("Could not transform, current slice file is missing in", 
                    path_newSlice, "\n"))
      }
      cat(" - reading current slice from", basename(path_newSlice), "\n")
      co <- capture.output(newSlice <- readLAS(path_newSlice))
      newSlice <- voxelize_points(newSlice, 0.01)
      newSlice@data$Z <- 0
      
      old_mat <- as.matrix(oldSlice@data[, c("X", "Y", "Z")])
      old_mat <- old_mat[!duplicated.array(old_mat),]
      new_mat <- as.matrix(newSlice@data[, c("X", "Y", "Z")])
      new_mat <- new_mat[!duplicated.array(new_mat),]
      
      
      #plot3d(old_mat)
      
      cat(" - Merging lists via ICP - iterative closest point algorithm (Morpho)...\n")
      timeICP1 <- Sys.time()
      icp_result <- icpmat(new_mat, old_mat, mindist = 1, iterations = 100, type = "similarity")
      # moving = first, new_mat
      # fix = second, old_mat  
      timeICP2 <- Sys.time()
      cat("      Done in a ")
      print.difftime(round(timeICP2 - timeICP1,1))
      #cat("\n")
      #plot3d(old_mat, col = "blue")
      #plot3d(icp_result, col = "gold", add = T)
      
      #plot3d(old_mat, col = "blue")
      #plot3d(new_mat, col = "red", add = T)
      
      
      matr <- computeTransform(new_mat, icp_result)
      
    } else {
      cat(" - reading matrix from", basename(transformList.matrix), "\n")
      suppressWarnings(matr <- as.matrix(read.table(transformList.matrix)))
      matr <- matr[c(1:4), c(1:4)]
    }
    
    cat(" - converting with matrix ")
    prmatrix(matr, rowlab=rep("  ",4), collab=rep("",4))
    
    newCoords <- applyTransform(as.matrix(data.frame(metaList$x, metaList$y, 1)), matr)
    
    metaList$oldX <- metaList$x
    metaList$oldY <- metaList$y
    metaList$oldZ <- metaList$z
    metaList$z <- NULL
    metaList$x <- round(newCoords[, 1],3)
    metaList$y <- round(newCoords[, 2],3)
    
    cat("\n")
    cat("Writing out to trees_dbh_converted.txt\n")
    write.table(metaList, paste0(dbhPath, "trees_dbh_converted.txt"), 
                row.names = F, sep = "\t")
    write.table(matr, paste0(dbhPath, "trafo_from_", transformList.fileFinder, "_to_",  fileFinder, ".txt"), 
                row.names = F, sep = "\t", col.names = F)
    
    
    cat("Drawing image to check for right transformation... ")
    
    drawSlice <- decimate_points(newSlice, random(300))
    imagePath <- paste0(dirPath, "_images/transformed_tree_lists/")
    if(!dir.exists(imagePath)) dir.create(imagePath, recursive = T)
    CairoPNG(paste0(imagePath, fileFinder, "_tree_centers.png"), 
        height = 4000, width = 4000)
    plot(drawSlice@data$X, drawSlice@data$Y, cex = 0.001, asp = 1)
    points(metaList$x, metaList$y, col = "green", cex = 3, pch = 16)
    dev.off()
    cat("done!\n")
    
    
    
    
    
    
    
    
    movingTrees2 <- Sys.time()
    cat("Moving old tree list completed in a ")
    print.difftime(round(movingTrees2 - movingTrees1,1))
    cat("\n\n")
    
  } 
  
  
  

  
  if(is.element("Xlm", colnames(metaList))){
    # parsing Maissau lists into our format
    metaList$x <- metaList$Xlm
    metaList$y <- metaList$Ylm
    metaList$z <- NA
    metaList$id <- metaList$BaumNummer
    metaList$species <- metaList$FK_Baumart
    metaList$dbh <- metaList$DBH
    # delete columns here
    metaList <- metaList[, !is.element(colnames(metaList), 
                                       c("Xlm", "Ylm", "Zlm", "BaumNummer", "FK_Baumart", "DBH"))]
    
    metaList$speciesNum <- metaList$species
    
  }
  
  cat(length(metaList$id), "trees found in trees_dbh.txt.\n")
  
  if(!allTrees){
    cat("Only remeasuring", sum(metaList$id >= 9000), "trees with an id > 9000.\n")
  }
  
  
  metaList$oldZ <- metaList$z
  
  cat("Fixing the z-coordinates of the newly found trees.\n")
  tryCatch(
    {
      # read in raster file
      dtm_z.path <- paste0(groundPath, fileFinder, "_ground_min.grd")
      if(!file.exists(dtm_z.path)){
        dtm_z.path <- paste0(groundPath, fileFinder, "_ground_clip.grd")
      }
      dtm_z <- raster(dtm_z.path)
      metaList$z <- round(extract(dtm_z, SpatialPoints(data.frame(x = metaList$x, y = metaList$y))) + 1.3, 3)
      rems <- sum(is.na(metaList$z))
      if(rems != 0){
        pdf(file = paste0(dbhPath, "remeasure_remove.pdf"), width = 6, height = 6)
        plot(metaList$y ~ metaList$x, asp = 1, cex = 0.4, 
             pch = 16, col = "grey", main = paste0(fileFinder, " - rems: ", rems, " trees"))
        points(metaList$y[is.na(metaList$z)] ~ metaList$x[is.na(metaList$z)], 
               cex = 0.4, pch = 16, col = "red")
        if(!keepBorderTrees){
          cat("Removing", rems, "trees that were out of the DTM area.\n")
          metaList <- metaList[!is.na(metaList$z),]
        } else {
          cat("Removing prohibited - ", rems, "border trees set to z = 0.\n")
          metaList$z[is.na(metaList$z)] <- 0
        }
        dev.off()
      }
    }, error = function(error_condition) {
      cat("Error in reading the dtm-model!\n")
      return()
    })
  
  metaList <- metaList[order(metaList$dbh, decreasing = T),]
  # best way to remove columns: 
  #metaList <- metaList[, !is.element(colnames(metaList), 
  #                                   c("height", "vol", "fz"))]
  if(!is.element("species", colnames(metaList))){
    metaList$species <- "NE"
  }
  if(is.element("speciesNum", colnames(metaList))){
    treeSpecies <- function(number) {
      species <- "YY"
      
      species <- switch (paste0(number),
                         "10" = "Bu",
                         "1" = "Fi",
                         "2" = "Ta",
                         "3" = "La",
                         "11" = "Ei",
                         "4" = "Ki",
                         "5" = "Sk",
                         "25" = "Pa",
                         "27" = "We",
                         "30" = "XL",
                         "19" = "Bi",
                         "12" = "Hb",
                         "18" = "Ki",
                         "14" = "Ah",
                         "15" = "Ul",
                         "13" = "Es",
                         "XX")
      
      return(species)
    }
    
    treeSpecies <- Vectorize(treeSpecies)
    
    metaList$species <- treeSpecies(metaList$speciesNum)
    
  }
  
  metaList$species[is.na(metaList$species)] <- "NE"
  metaList$species[metaList$species == "XX"] <- "NE"
  
  table(metaList$species)
  
  if(!is.element("comment", colnames(metaList))){
    metaList$comment <- ""
  }
  table(metaList$comment)
  
  
  # FIXING comment MISSINGNOS
  metaList$comment[is.na(metaList$comment)] <- 0
  if(!is.element("comment", colnames(metaList)) || sum(metaList$comment == 0) > 0){
    cat("We need new random numbers, as there were none in the stem list!\n")
    rnlist <- sample(1:65535, length(metaList$x))
    metaList$comment <- rnlist
    write.table(metaList, file = paste0(dbhPath, fileFinder, "_inTrees.txt"), 
                row.names = FALSE, sep = "\t")
  }
  
  # CREATE NEW SEED LAS SET
  # frame.up <- 0.3
  # frame.down <- 0.3
  # frame.rad <- 1.6
  # frame.rad.impr <- 3 # if tree is smaller than 5 cm, radius factor is x2
  
  
  if(!allTrees & max(metaList$id) < 9000){
    cat("\nThis set has no trees to be measured. Specify them by id 9000+!")
    if(overWriteDBHlist){
      
      metaList.name <- paste0(dbhPath, "trees_dbh.txt")
      write.table(metaList, file = metaList.name,
                  row.names = FALSE, sep = "\t")
      warning(paste0("Only input file list copied to trees_dbh.txt for set",fileFinder,"!"))
    }
    sink()
    return()
  }
  

  
  seedLAS_file <- paste0(dbhPath, "seedLAS_cylinders_remeasure.las")
  if(!file.exists(seedLAS_file)){
    seedLAS_file <- paste0(dbhPath, "seedLAS_cylinders.las")
  }
  
  if(!regenerateCylinderLAS && file.exists(seedLAS_file)){
    cat("Reading old", basename(seedLAS_file), "file... ")
    co <- capture.output(seedLAS <- readLAS(seedLAS_file, select = "xyzcit0"))
    cat("done!\n")
    
  } 
  else 
  {
    timeSeedCylinder1 <- Sys.time()
    cat("\nCutting a cylinder of each seed tree:\n")
    
    cat("Settings for seedLAS_cylinders: fr.up =", frame.up, "  fr.down =", frame.down, 
        "  fr.rad =", frame.rad," fr.minDist = ", frame.minD, "m.\n")
    
    vegCloud.name <- paste0(dirPath, groundPath, fileFinder, "_raw_veg.laz")
    groundCloud.name <- paste0(dirPath, groundPath, fileFinder, "_ground.laz")
    if(exists("LAS_veg_name") && LAS_veg_name == fileFinder){
      if(exists("LAS_veg") && !is.na(LAS_veg)){
        cat("Using old vegetationCloud!\n")
        totalCloud <- LAS_veg
      } else {
        cat("Reading in totalCloud from", vegCloud.name, "\n")
        co <- capture.output(totalCloud <- readLAS(vegCloud.name, select = "xyzcit0"))
        if(retainPointClouds){
          cat("Retaining vegetation point cloud in global variable LAS_veg!\n")
          LAS_veg <<- totalCloud
          LAS_veg_name <<- fileFinder
        }
      }
      if (exists("LAS_ground") && !is.na(LAS_ground)) {
        cat("Also using old groundCloud!\n")
        totalCloud <- rbind(totalCloud, LAS_ground)
      } else {
        cat("    Reading in ground cloud from", groundCloud.name, "\n")
        co <- capture.output(groundCloud <- readLAS(groundCloud.name, select = "xyzcit0"))
        if(retainPointClouds){
          cat("Retaining ground point cloud in global variable LAS_ground!\n")
          LAS_ground <<- groundCloud
          LAS_veg_name <<- fileFinder
        }
        totalCloud <- rbind(totalCloud, groundCloud)
      }
    } else {
      cat("Reading in vegetation cloud from", vegCloud.name, "\n")
      co <- capture.output(totalCloud <- readLAS(vegCloud.name, select = "xyzcit0"))
      cat("    Reading in ground cloud from", groundCloud.name, "\n")
      co <- capture.output(groundCloud <- readLAS(groundCloud.name, select = "xyzcit0"))
      
      if(retainPointClouds){
        cat("Retaining point clouds in global variables LAS_veg and LAS_ground!\n")
        LAS_veg <<- totalCloud
        LAS_ground <<- groundCloud
        LAS_veg_name <<- fileFinder
      }
      totalCloud <- rbind(totalCloud, groundCloud)
      
    }
    
    
    
    
    if(filterDIST < 100 & !is.element("SensorDistance", colnames(totalCloud@data))){
      cat("\nCalculating sensor distance for total point cloud...\n")
      
      traj_path <- paste0(dirPath, groundPath, fileFinder, "_traj.txt")
      if(!file.exists(traj_path)){
        stop(paste0("ERROR - trajectory for sensor distance not found in", traj_path,"\nPlease set filterDist to 100 or specify right trajectory!"))
      }
      totalCloud <- calcSensorDist(totalCloud, trajPath = traj_path)
    }
    
    
    totalCloud <- add_lasattribute(totalCloud, 0, "StemID", "Single Stem ID")
    totalCloud <- add_lasattribute(totalCloud, 0, "comment", "Random Stem ID")
    
    seedLAS <- filter_poi(totalCloud, StemID != 0) # getting every detected stempoint as seed
    
    
    
    
    
    
    # IDEA: plotting the overall outline of the LAS to remove non-tree points
    
    #plot(metaList$y ~ metaList$x, asp = 1, cex = 0.3)
    #abline(v = c(totalCloud@header@PHB$`Max X`, totalCloud@header@PHB$`Min X`), col = "red")
    #abline(h = c(totalCloud@header@PHB$`Max Y`, totalCloud@header@PHB$`Min Y`), col = "red")
    
    if (!keepBorderTrees) {
      metaList <- metaList[metaList$x >= totalCloud@header@PHB$`Min X` & metaList$x <= totalCloud@header@PHB$`Max X`,]
      metaList <- metaList[metaList$y >= totalCloud@header@PHB$`Min Y` & metaList$y <= totalCloud@header@PHB$`Max Y`,]
      
      cat("Reduced the metaList to", length(metaList$id), "trees in",fileFinder,"\n\n")
      
    }
    
    #for every tree! put into seed set
    i <- 1
    
    if(tileClipping == 0){
      tileClipping <- 1
    }
    
    if(tileClipping < 0){
      # automatic tile clipping setting
      xSpan <- (totalCloud@header@PHB$`Max X` - totalCloud@header@PHB$`Min X`)
      ySpan <- (totalCloud@header@PHB$`Max Y` - totalCloud@header@PHB$`Min Y`)
      cat("Automatic tile detection for", round(xSpan*ySpan), "m2.\n")
      if((xSpan * ySpan) < 5000){
        # half a hectare means 70x70 m square (or 35 m radius circle 3800 m2)
        tileClipping <- 2
      } else {
        tileClipping <- 3
      }
    }
    
    
    
    
    if(tileClipping == 1){
      cat("Efficiency improvement: Cutting slice from", min(metaList$z, na.rm = TRUE), "to",
          max(metaList$z, na.rm = TRUE), "m.\n")
      cat("Reducing total", thMk(totalCloud@header@PHB$`Number of point records`), "points to ")
      reducedTotalCloud <- filter_poi(totalCloud, Z > min(metaList$z, na.rm = TRUE) - frame.down,
                                      Z < max(metaList$z, na.rm = TRUE) + frame.up)
      cat("cut", thMk(reducedTotalCloud@header@PHB$`Number of point records`), "points.\n")
    }
    
    start <- Sys.time()
    dropoutList <- metaList[0, ]
    metaListSafe <- metaList
    #metaList <- metaListSafe
    
    
    ## TILE GENERATION
    
    tileNumber <- tileClipping #5x5 = 25
    tileBuffer <- 1
    
    xMax <- max(metaList$x) + 0.1
    xMin <- min(metaList$x)-0.1
    yMax <- max(metaList$y) + 0.1
    yMin <- min(metaList$y)-0.1
    
    totalSize.x <- xMax - xMin
    totalSize.y <- yMax - yMin
    
    gridX <- totalSize.x / tileNumber
    gridY <- totalSize.y / tileNumber
    
    
    
    cat("Spanning net of", tileNumber*tileNumber, "tiles x", totalSize.x, 
        "and y", totalSize.y, "m (buffer is", tileBuffer, "m).\n")
    cat(" -> Single tile has x", gridX, "and y", gridY, "m.\n")
    
    xLs <- seq(from = xMin, to = xMax, by = gridX)
    yLs <- seq(from = yMin, to = yMax, by = gridY)
    
    alltexts <- merge(xLs, yLs)
    gridTileName <- function(x, y, noLetters = FALSE){
      ydif <- yMax - y
      xdif <- x - xMin
      
      number <- trunc(xdif / gridX)
      row <- trunc(ydif / gridY)
      outName <- (number + tileNumber*row)
      return(outName)
    }
    
    
    alltexts$tileName <- (gridTileName(alltexts$x + 0.01, alltexts$y-0.01, noLetters = TRUE))
    
    
    #clip(x1 = XU, x2 = XO, y1 = YU, y2 = YO)
    #abline(h = c(YO, YU), v = c(XO, XU), col = "blue")
    
    
    pdf(file = paste0(dbhPath, "tiles", tileClipping, "x", tileClipping, ".pdf"), width = 7, height = 7)
    tryCatch(
      {
        cexFactor <- 5 / mean(gridX + gridY)
        
        plot(metaList$x, metaList$y, type = "n", xlim = c(xMin, xMax), ylim = c(yMin, yMax), asp = 1)
        clip(x1 = xMin, x2 = xMax, y1 = yMin, y2 = yMax)
        abline(h = yLs, v = xLs, col = "grey")
        text(x = alltexts$x + gridX / 2,
             y = alltexts$y-gridY / 2,
             labels = alltexts$tileName, cex = 1.2)
        text(x = metaList$x + 0.5 + cexFactor,
             y = metaList$y-0.5-cexFactor,
             labels = metaList$id, cex = cexFactor*2)
        points(metaList$x, metaList$y, cex = cexFactor)
        
        dev.off()
      }, error=function(e){
        dev.off()
        cat("Error when writing the .pdf, closing device.\n")
      })
    
    
    metaList$tileName <- strtoi(gridTileName(metaList$x, metaList$y, noLetters = TRUE), base = 10)
    cat("Trees per tile: ")
    print(table(metaList$tileName))
    cat("\n")
    tiles <- unique(metaList$tileName)
    tiles <- tiles[order(tiles)]
    
    cat("\nProcessing seeds:\n")
    for(a in 1:length(tiles)){
      if(a %% tileClipping == 0){
        if(exists("tilesLAS")) rm(tilesLAS)
        gc()
      }
      cat("-- tile", tiles[a])
      #sta <- Sys.time()
      
      metaList.sub <- metaList[metaList$tileName == tiles[a], ]
      
      xu <- alltexts$x[alltexts$tileName == tiles[a]]
      xo <- xu + gridX
      yo <- alltexts$y[alltexts$tileName == tiles[a]]
      yu <- yo - gridY
      
      tilesLAS <- filter_poi(totalCloud, X > xu - tileBuffer, X < xo + tileBuffer,
                             Y > yu - tileBuffer, Y < yo + tileBuffer)
      cat("", thMk(tilesLAS@header@PHB$`Number of point records`), "pts")
      
      
      for(b in 1:length(metaList.sub$id)){
        
        i <- b
        if(b == 1){
          cat(" - ")
        } else {
          cat(", ")
        }
        cat(metaList.sub$id[b])
        #sta <- Sys.time()
        nowClust <- metaList.sub[b, ]
        # print(nowClust)
        nowZ <- nowClust$z
        # cat("b")
        
        
        
        cutRadius <- nowClust$dbh / 200 * frame.rad
        if(cutRadius < frame.minD) { 
          cutRadius <- frame.minD
        }
        
        clustCloud <- clip_circle(tilesLAS, xcenter = nowClust$x, ycenter = nowClust$y,
                                  radius = cutRadius)
        # cat("c", clustCloud@header@PHB$`Number of point records`)
        #cat("Reduced seed to", thMk(clustCloud@header@PHB$`Number of point records`), "points.\n")
        clustCloud <- filter_poi(clustCloud, Z > nowClust$z - frame.down, Z < nowClust$z + frame.up)
        
        if(clustCloud@header@PHB$`Number of point records` == 0){
          cat("_DEL(!)")
          #deleting seed, as there were no seed points at breast height found
          #cat(" DISCARD: no seed points at DBH found (!)")
          dropoutList[length(dropoutList[, 1]) + 1, ] <- nowClust
          next()
        }
        
        # cat("d", clustCloud@header@PHB$`Number of point records`)
        clustCloud@data$StemID <- nowClust$id
        
        # cat("e", clustCloud@header@PHB$`Number of point records`)
        try({clustCloud@data$comment <- nowClust$comment})
        
        # cat(clustCloud@header@PHB$`Number of point records`, "points. - -\n")
        seedLAS@data <- rbind(clustCloud@data, seedLAS@data)
        #sto <- Sys.time()
        #print.difftime(sto-sta)
      }
      cat("\n\n")
    }
    
    write.table(dropoutList, file = paste0(dbhPath, "trees_dropped.txt"),
                row.names = FALSE, sep = "\t")
    
    
    if(keepBorderTrees){
      table(metaList$comment)
      metaList$comment <- ""
      metaList$comment[is.element(metaList$id, dropoutList$id)] <- "skip"
      
      table(metaList$comment)
      cat(nrow(dropoutList), "trees have no points within", frame.minD, "m (comment = \"skip\").\n")
    } else {
      if(length(dropoutList[, 1])!=0){
        cat("\nThese seeds were deleted as false positives, no points present at DBH region:\n")
        dropoutList <- dropoutList[order(dropoutList$id),]
        print(dropoutList)
      } else {
        cat("\n")
      }
      cleanList <- metaList[!is.element(metaList$id, dropoutList$id),]
      write.table(cleanList, file = paste0(dbhPath, "trees_nonDropped.txt"),
                  row.names = FALSE, sep = "\t")
    }
    
    cat("Generating seedLAS_cylinders.las... \n")
    seedLAS <- add_lasattribute(seedLAS, 1L, "comment", "random Col")
    writeLAS(seedLAS, paste0(dbhPath, "seedLAS_cylinders_remeasure.las"))
  
    timeSeedCylinder2 <- Sys.time()
    cat("seedLAS (cylinders) generated in a")
    print.difftime(round(timeSeedCylinder2 - timeSeedCylinder1, 1))
  }
  
  
  
  #plot(seedLAS)
  idList <- sort(unique(seedLAS@data$StemID))
  clustList <- data.frame("id" = idList, "dbh.ref" = NA)
  
  
  metaList <- merge.data.frame(clustList, metaList, by = "id")
  
  if(new.numbers){
    metaList <- metaList[order(metaList$dbh, decreasing = T),]
  }
  
  clustList <- data.frame("id" = metaList$id, "dbh.ref" = metaList$dbh)
  clustList$nP.orig <- 0
  clustList$nP.filt <- 0
  clustList$dbh <- -1
  clustList$dbh.gam <- -1
  clustList$sd.gam <- -1 
  clustList$var.dbh <- -1 
  clustList$var.dbh.gam <- -1 
  clustList$var.sd.gam <- -1      
  clustList$x <- -1
  clustList$x.ref <- metaList$x
  clustList$y <- -1
  clustList$y.ref <- metaList$y
  {
    cat("Distribution of dbhs:")
    clustList$dbhGroup <- ceiling(clustList$dbh.ref/10)*10
    print(table(clustList$dbhGroup))
  }
  clustList$move <- -1
  clustList$slices <- -1
  clustList$timeSec <- 0
  
  
  if(!allTrees & max(clustList$id) < 9000){
    cat("\n\nAfter processing seed trees no more trees to be remeasured, terminating!\n\n")
    sink()
    warning(paste0("No trees remeasured in set", fileFinder, "!"))
    return()
  }
  if(allTrees){
    firstTreeMeasured <- 1
  } else {
    firstTreeMeasured <- which(clustList$id >= 9000)[1]
  }
  
  
  n.remeasure <- (length(clustList$id) - firstTreeMeasured+1)
  #clustList[firstTreeMeasured,]
  
  
  

  
  if(filterDIST < 100){
    if(!is.element("SensorDistance", colnames(seedLAS@data))){
      cat("\nCalculating sensor distance for seedLAS point cloud...\n")
      
      traj_path <- paste0(dirPath, groundPath, fileFinder, "_traj.txt")
      if(!file.exists(traj_path)){
        cat("WARNING - No traj found, no distance filtering possible (missing SensorDistance field)!\n")
        filterDIST <- 100
      } else {
        seedLAS <- calcSensorDist(seedLAS, trajPath = traj_path)
        if(sum(seedLAS@data$SensorDistance == 0) == seedLAS@header$`Number of point records`){
          warning("Could not perform trajectory distance calculation in set ", fileFinder)
        }
      }
    }
    cat("Distance filtering per seed is",filterDIST,"%.\n")
  }
  if(filterINT < 100){
    cat("Intensity filtering per seed is",filterINT,"%.\n")
  }
  
  if(filterKDE < 100){
    cat("KDE filtering per slice is",filterKDE,"%.\n")
  }
  cat("\n")
  
  #nowId <- 9208
  #i <- which(clustList$id == nowId)
  
  selectorius <- c(1,3,4,2,6,5,11, 13, 16, 17, 18)
  
  
  if(nr_cores == 1){
    
    timeSer1 <- Sys.time()
    {
      #LASfile <- NA
      cat("\n###########################\n",
          "#\n",
          "# SERIAL MEASURING OF NEW DBHs (CIRCLE AND GAM)\n", sep = "")
      if(allTrees){
        cat("# FOR", n.remeasure, "TREES ON THE PLOT\n")
      } else {
        cat("# FOR", n.remeasure, "NEW TREES 9000+ (ADDED BY TABLET APP)\n")
      }
      cat("# TODAY IS", paste(Sys.time()),"\n")
      cat("#\n")
      cat("#############################\n")
    }
    
    
    cat("\t")
    cat(paste(colnames(clustList)[selectorius]), sep = "\t")
    cat("\n")
    # measure this all trees
    for(i in firstTreeMeasured:length(clustList$id)){
      dbhMeta <- grabDBH_i(seedLAS, nowMeta = clustList[i,], circleImagePath = circleImagePath,
                           filterDIST = filterDIST, 
                           filterINT = filterINT, filterKDE = filterKDE)
      
      printString <- paste0(i - firstTreeMeasured + 1, "/", n.remeasure, "\t",
                            dbhMeta$id, "\t", sprintf(paste0("%", 6, "s"), thMk(dbhMeta$nP.orig)), "\t",
                            sprintf(paste0("%", 6, "s"), thMk(dbhMeta$nP.filt)), "\t", dbhMeta$dbh.ref, "\t", 
                            paste(dbhMeta[selectorius[c(5:length(selectorius))]], collapse = "\t"), "\n")
      cat(printString)
      clustList[i, ] <- dbhMeta
    }
    
    timeSer2 <- Sys.time()
    
    cat("\nSerial work is done in a ")
    print.difftime(round(timeSer2 - timeSer1, 1))
    cat("\n")
    
    
  } else {
    
    timePar1 <- Sys.time()
    
    {
      #LASfile <- NA
      cat("\n###########################\n",
          "#\n",
          "# PARALLEL MEASURING OF NEW DBHs (CIRCLE AND GAM)\n", sep = "")
      if(allTrees){
        cat("# FOR", n.remeasure, "TREES ON THE PLOT\n")
      } else {
        cat("# FOR", n.remeasure, "NEW TREES 9000+ (ADDED BY TABLET APP)\n")
      }
      cat("# ON", nr_cores, "PARALLEL CORES\n")
      cat("# TODAY IS", paste(Sys.time()),"\n")
      cat("#\n")
      cat("#############################\n")
    }
    
    
    if(nr_cores > n.remeasure){
      nr_cores <- n.remeasure
    }
    
    # PARALLEL PART
    cat(fileFinder, " - Going parallel on", nr_cores, "cores.\n")
    
    if (.Platform$OS.type == "windows") {
      library(doParallel)
      cl <- makeCluster(nr_cores)
      registerDoParallel(cl)
      cat("   (on windows system using doParallel)\n")
    } else {
      doParallel::registerDoParallel(cores = nr_cores)
      cat("   (on Unix-like system (macOS/Linux) using doParallel fork backend)\n")
    }
    cat("\n")
    
    file_parallelProtocol <- paste0(dbhPath, "temp_par_grabDBH_", format(Sys.time(), "%Y%m%d_%H%M"), ".txt")
    file.create(file_parallelProtocol)
    sink(file_parallelProtocol)
    cat("\t")
    cat(paste(colnames(clustList)[selectorius]), sep = "\t")
    cat("\n")
    sink()
    fdc <<- foreach(i=firstTreeMeasured:length(clustList$id),  .errorhandling = 'remove', 
                    .export=c('grabDBH_i', 'v.env', 'seedLAS'), 
                    .packages = c("treeX", "mgcv"))%dopar% {
                      t1 <- Sys.time()
                      sink(file_parallelProtocol, append = T)
                      
                      dbhMeta <- grabDBH_i(seedLAS, nowMeta = clustList[i,], circleImagePath = circleImagePath,
                                           filterDIST = filterDIST, 
                                           filterINT = filterINT, filterKDE = filterKDE)
                      
                      printString <- paste0(i - firstTreeMeasured + 1, "/", n.remeasure, "\t",
                                            dbhMeta$id, "\t", sprintf(paste0("%", 6, "s"), thMk(dbhMeta$nP.orig)), "\t",
                                            sprintf(paste0("%", 6, "s"), thMk(dbhMeta$nP.filt)), "\t", dbhMeta$dbh.ref, "\t", 
                                            paste(dbhMeta[selectorius[c(5:length(selectorius))]], collapse = "\t"), "\n")
                      cat(printString)
                      sink()
                      return(dbhMeta)
                    }
    if (exists("cl")) stopCluster(cl)
    timePar2 <- Sys.time()
    gc()
    
    cat("Parallel work is done in a ")
    print.difftime(round(timePar2 - timePar1, 1))
    
    clustList <- data.frame(matrix(unlist(fdc), nrow=length(fdc), byrow=TRUE))
    colnames(clustList) <- colnames(fdc[[1]])
    for(j in c(1:length(clustList[1,]))){ # all num 
      clustList[,j] <- as.numeric(as.character(clustList[,j]))
    }
  }
    
    
  write.table(clustList, paste0(dbhPath, "trees_remeasured_dbh_circleFits.txt"), row.names = F, sep = "\t", dec = ".")
  
  
  
  
  
  
  # rulebook ####
  {
    cat("\nDeciding now, which new diameters to take as valid.\n")
    # check which new measured to take into
    # CURRENT PROJECT RULE BOOK (ladiwaldi): 
    #    > 140 cm -> GAM dbh is considered invalid 
    #    take GAM 
    #    Label as BAD if: 
    #      REF - GAM > 5 cm absolute
    #         still good if: CIRC / GAM between 0.9 and 1.1 (90 - 110 % relative)
    #         still good if: CIRC - GAM < 5 cm absolute
    #    take CIRC if: 
    #      BAD and REF - CIRC <= 5 cm
    #    DBH < 1 cm = 1 cm
    # # # # # 
    # shift if: 
    #    move distance < radius 
    #    move distance < 20 cm
    
    if(allTrees){
      improveList <- clustList
    } else {
      improveList <- clustList[clustList$id >= 9000,] 
    }
    improveList$dbh.gam[improveList$dbh.gam > 140] <- -11
    improveList$dbh.gam[improveList$dbh.gam < 0] <- -11
    improveList$dbh.gam[is.na(improveList$dbh.gam)] <- -11
    improveList$dbh[improveList$dbh < 0] <- -11
    improveList$dbh[is.na(improveList$dbh)] <- -11
    cat("In total there are", length(improveList$id), 
        "new measured dbhs ( na.gam =",sum(improveList$dbh.gam == -11),
        "and na.circ =", sum(improveList$dbh == -11),").\n")
    
    improveList$diff.dist <- sqrt((improveList$x.ref - improveList$x)^2 + (improveList$y.ref - improveList$y)^2 )
    improveList$diff.dbh <- abs(improveList$dbh.ref - improveList$dbh)
    improveList$diff.dbh.gam <- abs(improveList$dbh.ref - improveList$dbh.gam)
    
    cat("5 cm accepted tolerance to guessed DBH: ")
    acceptToleranceCM <- 5
    #table(improveList$dbh.gam != -11) 
    improveList$dbh.check <- "Fi" #good ones
    improveList$dbh.sugg <- improveList$dbh.gam
    improveList$dbh.bad <- " "
    improveList$dbh.bad[improveList$diff.dbh.gam > acceptToleranceCM] <- "X"
    #improveList$dbh.bad[improveList$dbh.gam == -11] <- "X"
    table(improveList$dbh.bad[improveList$dbh.gam != -11]) 
    
    cat(sum(improveList$dbh.bad[improveList$dbh.gam != -11] != "X"), "assigned\n") 
    table(improveList$dbh.bad) 
    
    
    
    cat("90-110 % accepted ratio to guessed DBH: ")
    #set 90 - 110 % circle/gam equivalence of both measures as acceptable (Buche)
    improveList$dbh.check[improveList$dbh.bad == "X"] <- "Bu" #65 with 90-110% equivalence
    improveList$dbh.est.ratio <- improveList$dbh/improveList$dbh.gam*100
    improveList$dbh.bad[improveList$dbh.est.ratio >= 90 & 
                          improveList$dbh.est.ratio <= 110 & 
                          improveList$dbh.gam != -11] <- " "
    table(improveList$dbh.bad[improveList$dbh.gam != -11])
    cat(sum(improveList$dbh.bad[improveList$dbh.gam != -11] != "X"), "assigned\n") 
    table(improveList$dbh.bad)
    
    
    
    
    cat("5 cm allowed discrepancy to circle DBH: ")
    #set absolute difference 5 cm as acceptable (Ulme)
    improveList$dbh.check[improveList$dbh.bad == "X"] <- "Ul" #6 with 5cm difference
    improveList$dbh.est.ratio.diff <- abs(improveList$dbh - improveList$dbh.gam)
    improveList$dbh.bad[improveList$dbh.est.ratio.diff <= acceptToleranceCM & 
                          improveList$dbh.gam != -11] <- " "
    table(improveList$dbh.bad[improveList$dbh.gam != -11]) 
    #a_Rosalia: 1 bad ones + 133
    #b_Altmuenster: 2 bad ones + 58
    cat(sum(improveList$dbh.bad[improveList$dbh.gam != -11] != "X"), "assigned\n") 
    table(improveList$dbh.bad)
    
    
    
    cat("CIRCLE 5 cm discrepancy to guessed DBH: ")
    # 133 bad gam ones: take the dbh of circular measurements if difference is less than 5 cm
    improveList$dbh.check[improveList$dbh.bad == "X"] <- "Ta" #51 dbh circle values
    choice.bad.takeCircledbh <- improveList$dbh.bad == "X" & improveList$diff.dbh <= 5
    improveList$dbh.bad[choice.bad.takeCircledbh] <- " "
    table(improveList$dbh.bad) #82 left
    improveList$dbh.sugg[choice.bad.takeCircledbh] <- improveList$dbh[choice.bad.takeCircledbh]
    table(improveList$dbh.bad) #82 no good measurement, Altmuenster: 18 no good
    cat(sum(improveList$dbh.bad != "X"), "assigned\n") 
    #improveList[improveList$dbh.bad=="X",]
    
    
    
    
    # trees smaller than 1 cm dbh
    #
    thoseSmallerThanOneCm <- improveList$dbh.sugg != -11 & improveList$dbh.sugg < 1
    if(sum(thoseSmallerThanOneCm) > 0){
      cat("Trees smaller than 1 cm correction for",sum(thoseSmallerThanOneCm),"trees.")
      improveList[improveList$dbh.sugg != -11 & improveList$dbh.sugg < 1,]
      improveList$dbh.sugg[improveList$dbh.sugg != -11 & improveList$dbh.sugg < 1] <- 1 # set to 1 cm
      
    }
    improveList$dbh.check[improveList$dbh.sugg == -11] <- "Ks" #82 not measured, stay estimates
    print(table(improveList$dbh.check))
    sum(improveList$dbh.gam == -11) #133 no gam
    sum(improveList$dbh.sugg == -11) #82 not measured (51 from circle dbh)
    notImprovedList <- improveList[improveList$dbh.sugg == -11,]
    #table(notImprovedList$dbh.ref) # only up to 5 cm dbh, Altmuenster one very outside 30 cm (not anymore in area)
    
    
    
    cat("There are",length(notImprovedList$dbh),"new trees without improved dbh.\n")
    cat(notImprovedList$id, sep = " - ")
    cat("\n")
    
    
    #improveList <- improveList[improveList$dbh.gam != -1,]
    #improveList$id[improveList$dbh.check == "X"] # check these ones, they have
    #improveList[improveList$dbh.sugg > 100,]
    
    
    
    
    
    improveList$shift.x <- NA
    improveList$shift.y <- NA
    
    # SHIFT ALL
    shiftAll <- FALSE
    if(shiftAll){
      cat("Force to shift all trees!\n")
      shift.those <- improveList$move/100 < frame.minD
      improveList[!shift.those,]
      cat("\nShifting",sum(shift.those, na.rm = T),"to new center, at most", frame.minD * 100, "cm.")
      
    } else {
      shift.those <- improveList$diff.dist < improveList$dbh.ref/100*2
      shift.those.also <- improveList$diff.dist < 0.2
      shift.those <- shift.those | shift.those.also
      table(shift.those)
      cat("\nShifting",sum(shift.those, na.rm = T),"to new center, at most 20 cm or 2x dbh.")
      
      
      
      # check the ones that need to be manually shifted
      check.shift.man <- improveList[!is.na(improveList$diff.dist) & improveList$diff.dist > 0.2,]
      check.shift.man <- check.shift.man[order(check.shift.man$id),]
      
      check.shift.man[,c(1:3,8,9:12,14)]
      
      #shift.man <- c(488, 9778, )
    }
    
    
    
    clustList$x[clustList$x == -1] <- NA
    clustList$y[clustList$y == -1] <- NA
    
    unshifted <- !shift.those & improveList$dbh.sugg != -11
    if(sum(unshifted > 0)){
      cat("Not shifted trees of improved file: \n")
      print(improveList[unshifted,c(1,2,3,4,9:12,14)])
    } else {
      cat("All trees shifted!")
    }
    
    improveList$shift.x[shift.those] <- improveList$x[shift.those]
    improveList$shift.y[shift.those] <- improveList$y[shift.those]
    improveList$shift.col <- "Ta"
    improveList$shift.col[shift.those] <- "Vb"
    
    mergeImprove <- data.frame("id" = improveList$id, 
                               "dbh.ref" = improveList$dbh.ref, 
                               "dbh.sugg" = improveList$dbh.sugg, 
                               "dbh.check" = improveList$dbh.check, 
                               "shift.x" = improveList$shift.x, 
                               "shift.y" = improveList$shift.y, 
                               "shift.col" = improveList$shift.col)
    mergeImprove$dbh.sugg[mergeImprove$dbh.sugg == -11] <- NA
    write.table(mergeImprove, paste0(dbhPath, "trees_rem_shift_compare.txt"), row.names = F, sep = "\t", dec = ".")
    
    
    
    
    
    
    
    # applying new measurements to trees_dbh.txt
    
    cat("\nCombining into new trees_dbh.txt... (dropping old column dbh.ref)\n")
    metaList$dbh.ref <- NULL
    trees_out <- merge.data.frame(metaList, mergeImprove, by = "id", all.x = T)
    
    
    if(moveOnly){
      cat("Keeping the old DBH values (remeasured is found in dbh.sugg)\n")
      trees_out$dbh <- trees_out$dbh.ref
      #table(trees_out$dbh.check)
      trees_out$dbh.check[is.na(trees_out$dbh.check)] <- "Ei" # old kept dbh of CG found trees
      trees_out$shift.col[is.na(trees_out$shift.col)] <- "Ei" # old not shifted of CG found trees
    } else {
      trees_out$dbh[!is.na(trees_out$dbh.sugg)] <- round(trees_out$dbh.sugg[!is.na(trees_out$dbh.sugg)],1)
    }
    
    shift.those <- !is.na(trees_out$shift.x)
    table(shift.those)
    
    trees_out$x_old <- trees_out$x
    trees_out$y_old <- trees_out$y
    
    trees_out$x[shift.those] <- trees_out$shift.x[shift.those]
    trees_out$y[shift.those] <- trees_out$shift.y[shift.those]
    
    
    
    
    
    
    trees_out$oldID <- trees_out$id
    if(new.numbers){
      
      trees_out <- trees_out[order(trees_out$dbh, decreasing = T),]
      # #trees_out$oldID <- metaList$id
      # trees_out$newID <- c(1:length(trees_out$id))
      trees_out$id <- c(1:length(trees_out$id))
      trees_out <- trees_out[order(trees_out$id, decreasing = F),]
      write.table(trees_out, paste0(dbhPath, "trees_remeasured_total.txt"), row.names = F, sep = "\t", dec = ".")
      
      cat(" -> file", paste0("\"trees_remeasured_total.txt\""), "successfully created!\n")
      
      
      
    }
    
    
    #trees_out$species <- trees_out$dbh.check
    #trees_out$oldID <- trees_out$id
    #trees_out$species <- metaList$species
    #trees_out$id <- metaList$id
    #trees_out <- trees_out[order(trees_out$id, decreasing = F),]
    
    
    appList <- trees_out[,c(which(colnames(trees_out) == "x"),
                            which(colnames(trees_out) == "y"),
                            which(colnames(trees_out) == "z"),
                            which(colnames(trees_out) == "id"),
                            which(colnames(trees_out) == "comment"),
                            which(colnames(trees_out) == "species"),
                            which(colnames(trees_out) == "dbh"),
                            which(colnames(trees_out) == "height"),
                            which(colnames(trees_out) == "vol"),
                            which(colnames(trees_out) == "fz"),
                            which(colnames(trees_out) == "inside"),
                            which(colnames(trees_out) == "selected"))]
    
    if(regenerateCylinderLAS){
      appList.dropped <- dropoutList[,c(which(colnames(dropoutList) == "x"),
                                        which(colnames(dropoutList) == "y"),
                                        which(colnames(dropoutList) == "z"),
                                        which(colnames(dropoutList) == "id"),
                                        which(colnames(dropoutList) == "comment"),
                                        which(colnames(dropoutList) == "species"),
                                        which(colnames(dropoutList) == "dbh"),
                                        which(colnames(dropoutList) == "height"),
                                        which(colnames(dropoutList) == "vol"),
                                        which(colnames(dropoutList) == "fz"),
                                        which(colnames(dropoutList) == "inside"),
                                        which(colnames(dropoutList) == "selected"))]
      
      appList <- rbind(appList, appList.dropped)
    }
    
    
    appList <- appList[order(appList$id, decreasing = F),]
    
    outFolder <- paste0(dirPath, "/app/remeasured/")
    if(!dir.exists(outFolder)) dir.create(outFolder, recursive = T)
    write.table(appList, 
                file = paste0(outFolder, "/", 
                              tolower(strRep(fileFinder, "_", "+")), 
                              "_trees_all_", format(Sys.time(), "%Y%m%d_%H%M%S"), 
                              "_remeasured.txt"),
                row.names = FALSE, sep = "\t")
    
    
    
    
    if(overWriteDBHlist){
      
      
      outList <- trees_out[,c(which(colnames(trees_out) == "x"),
                              which(colnames(trees_out) == "y"),
                              which(colnames(trees_out) == "z"),
                              which(colnames(trees_out) == "id"),
                              which(colnames(trees_out) == "comment"),
                              which(colnames(trees_out) == "dbh"),
                              which(colnames(trees_out) == "dbh.ref"),
                              which(colnames(trees_out) == "oldID"),
                              which(colnames(trees_out) == "species"),
                              which(colnames(trees_out) == "dist"),
                              which(colnames(trees_out) == "angle"),
                              which(colnames(trees_out) == "inside"))
      ]
      outList$x <- round(outList$x, 3)
      outList$y <- round(outList$y, 3)
      outList$z <- round(outList$z, 3)
      outList$dbh <- round(outList$dbh, 1)
      outList$dbh.ref[is.na(outList$dbh.ref)] <- outList$dbh[is.na(outList$dbh.ref)]
      
      metaList.name <- paste0(dbhPath, "trees_dbh.txt")
      metaList.name.old <- paste0(dbhPath, "trees_dbh_uncorrected_", format(Sys.time(), "%Y%m%d_%H%M"), ".txt")
      
      if(file.exists(metaList.name)){
        if(file.rename(from = metaList.name, to = metaList.name.old)){
          cat("Old file renamed to", basename(metaList.name.old), "!\n")
        } else {
          cat("Something went wrong with renaming sophisticated trees_dbh.txt (file was not present)...\n")
        }
      }

      cat("File", (metaList.name), "succesfully created.\n")
      write.table(outList, file = metaList.name,
                  row.names = FALSE, sep = "\t")
    }
    
  }
  
  
  
  
  
  cat("\nDBH re-measurement for set",fileFinder,"done in a ")
  print.difftime(round(Sys.time() - allStart, 1))
  sink()
  cat("\n\n\n")
}





#' Merge multiple re-measured sets to an original big tree list
#'
#' When multiple scans are co-registered into a joint coordinate system, 
#' the big tree list (after app completion) gets split up into as many lists
#' as there are plots. This function reads each re-measured list
#' and joins them in a smart and reproducible way with respect
#' of irregular or obviously wrong tree re-measurements. 
#' 
#' @param dirPath directory that holds all possible plots, if fileFinders is empty, this function lists all folders except for arg exludeDirs
#' @param excludeDirs folders that are ommitted in automatic fileFinder detection, defaults per treeX incluce _images, _total_ground_veg, and app
#' @param ignoreMissingLists function terminates if one fileFinder has no trees_dbh.txt, set to TRUE to ignore them
#' @param outFileName set the name for the merged list to write, usually trees_merged_dbh.txt
#' @param fileFinders in case you want to directly specify, which plots to merge
#' @param newNumbers assigns new numbers from 1 (strongest tree) to length (weakest tree), is automatically set TRUE if one ID exceeds 65535
#' 
#' @export
mergeTreeLists <- function(outFileName = "", 
                           excludeDirs = c(""),  fileFinders = "", 
                           newNumbers = FALSE,
                           dirPath = paste0(getwd(), "/"), 
                           ignoreMissingLists = FALSE){
  
  
  if(1 == 2){
    
    {
      fileFinders = ""
      dirPath = paste0(getwd(), "/")
      excludeDirs = c("")
      ignoreMissingLists = FALSE
      newNumbers = FALSE
    }
  }
  
  
  
  cat("Starting tree merging in folder", dirPath, "\nToday is", format(Sys.time()), "\n\n")
  
  if(length(fileFinders) == 1 && fileFinders == ""){
    if(fileFinders != ""){
      stop("Cannot merge only one set!\n")
    }
    cat("Automatic detection of fileFinders to be merged...")
    
    
    dirList <- list.dirs(dirPath, recursive = F, full.names = F)
    totalExcludes <- c("_images", "_total_ground_veg", "app")
    totalExcludes <- c(totalExcludes, excludeDirs)
    dirList <- dirList[!is.element(dirList, totalExcludes)]
    lineBreaks <- trunc(length(dirList)/10)
    cat("Found", length(dirList), "plots:\n    ")
    cat(
      sapply(seq(1, length(dirList), by = 10),
             function(i) paste(dirList[i:min(i + 9, length(dirList))], collapse = ", ")),
      sep = "\n    "
    )
    
    allowedYes <- c("yes", "y", "1", "j", "ok", "")
    hi <- readline(prompt = "Please insert yes / ok / 1 to proceed if this seems correct:")
    if(!is.element(hi, allowedYes)) stop("User not agreed with automatic fileFinder selection!")
    if(hi == "") hi <- "ENTER"
    cat("<user input> ", hi, "\n")
    fileFinders <- dirList
    cat("Proceeding with", length(fileFinders), "fileFinders.\n\n")
  }
  
  
  dbhLists <- paste0(dirPath, "/", fileFinders, "/trees_dbh.txt")
  dbhLists <- gsub("//", "/", dbhLists)
  
  missingLists <- dbhLists[!file.exists(dbhLists)]
  if(length(missingLists)> 0 && !ignoreMissingLists){
    stop(paste0("Error - following plots have no \"trees_dbh.txt\":\n    ", print(basename(dirname(missingLists)), collapse = ", "), "\nhint: set arg ignoreMissingLists = TRUE"))
  }
  
  cat("Reading now", length(dbhLists), "tree lists to combine:\n")
  newTrees <- data.frame()
  
  for(i in 1:length(dbhLists)){
    
    nowTrees <- read.table(dbhLists[i], header = T, sep = "\t")
    nowTrees$randomCol <- NULL
    nowTrees$tileName <- NULL
    nowTrees$plot <- fileFinders[i]
    nowTrees$comm2 <- nowTrees$comment
    nowTrees$comment <- NULL
    
    
    if(i > 1){
      if(paste(colnames(nowTrees), collapse = ", ") != paste(colnames(newTrees), collapse = ", ")){
        cat("\nColumn name discrepancy:")
        cat("\nPrevious sets: ", paste0(colnames(newTrees), collapse = ", "))
        cat("\nNow joined set:", paste0(colnames(nowTrees), collapse = ", "))
        
        if(length(colnames(nowTrees)) < length(colnames(newTrees))){
          stop(paste0("Attention!\nSet ", fileFinders[i], " has no re-measured dbhs (still original dbh list...)"))
        } else {
          stop(paste0("Attention!\nDifference in header column numbers!"))
        }
      }
    }
    newTrees <- rbind(newTrees, nowTrees)
  }
  
  
  
  
  newTrees$deltaDBH <- round(abs(newTrees$dbh - newTrees$dbh.ref),1)
  newTrees <- newTrees[order(newTrees$deltaDBH, decreasing = F),]
  outTrees <- newTrees[!duplicated(newTrees$id),]
  
  if(max(outTrees$id) > 65535 & !newNumbers){
    warning("Attention! Max-ID of tree list exceeds the lidR limit of 2 bytes for StemID - generating new Numbers!")
  }
  
  if(newNumbers){
    cat("Assigning new numbers to the trees in the list... ")
    
    maxNumber <- nrow(outTrees)
    
    outTrees <- outTrees[order(outTrees$dbh, decreasing = T),]
    outTrees$oldID <- outTrees$id
    outTrees$id <- c(1:maxNumber)
    cat("done! maxnum =", maxNumber,"\n")
    
    cat("Tree table in 10 cm classes (abs and rel%):\n")
    print(    table(trunc(outTrees$dbh/10))   )
    print(    round(table(trunc(outTrees$dbh/10))/maxNumber*100,2)   )
    
    
  }
  
  # if(outFileName == ""){
  #   outFileName <- basename(dirPath)
  #   if(is.element(outFileName, c("Baumfindung", "Einzelbaum", "Prozessierung"))){
  #     outFileName <- basename(dirname(dirPath))
  #   }
  #   outFileName <- gsub("_", "", outFileName)
  #   outFileName <- gsub(" ", "", outFileName)
  # }
  
  if(outFileName != ""){
    outFileName <- paste0(outFileName, "_")
  }
  
  outFileName <- paste0("trees_", outFileName, "merged_dbh.txt")
  cat("Writing outFile", paste0(dirPath, outFileName),"")
  write.table(outTrees, paste0(dirPath, outFileName), 
              row.names = F, sep = "\t")
  
  
  
  
}






