library(tidyverse)
bart_cv <- function(dat,
                   Y_name,
                   X_names,
                   cv.object,
                   space.id, 
                   time.id, 
                   spacetime.id,
                   just.fit.i = NULL) {

    cv.id <- cv.object$cv.id

    Y.cv <- data.frame(time_id = time.id, 
                      space_id = space.id, 
                      spacetime_id = spacetime.id,
                      obs = dat[, Y_name][[1]],
                      estimate = NA, 
                      sd = NA)
  
  
    for (cv.i in 1:cv.object$num.folds) {
        
        #just.fit.i override
        if (!is.null(just.fit.i)) cv.i <- just.fit.i
    
        print(paste0("Performing CV Experiment ---- Fold ", cv.i))

        if (cv.object$type == "spatial_buffered") {

            train.id <- cv.id != cv.i & cv.id != 0 & (!cv.object$drop.matrix[, cv.i])

        } else {

            train.id <- cv.id != cv.i & cv.id != 0

        }

        test.id.temp <- cv.id == cv.i
        #remove any test observations that are not within the training observations time range
        #these will be NA's in final cv predictions
        test.id.remove <- (min(time.id[train.id]) > time.id | max(time.id[train.id]) < time.id) & test.id.temp
        test.id <- test.id.temp & !test.id.remove

        time.id.train <- time.id[train.id]
        time.id.test <- time.id[test.id]

    
        space.id.train <- space.id[train.id]
        space.id.test <- space.id[test.id]

        #grm requires space.id to be from 1:max(space_id)
        #spatial cross validation breaks this assumption (missing space_id values)
        #here we create temporary space.id values that are from 1:length(unique(space.id))
        space.id.train.key <- sort(unique(space.id.train))
        space.id.test.key <- sort(unique(space.id.test))
        space.id.train.temp <- sapply(space.id.train, 
                                     function(x) which(space.id.train.key == x))
        space.id.test.temp <- sapply(space.id.test,
                                    function(x) which(space.id.test.key == x))
        spacetime.id.train <- spacetime.id[train.id]
        spacetime.id.test <- spacetime.id[test.id]
   
        fit.cv <- dbarts::bart2(formula = as.formula(paste0(Y_name, " ~ . ")),
                        n.samples = 500,
                        data = dat[train.id, c(Y_name, X_names)],
                        n.cuts = 100,
                        keepTrees = T)
    

        cv.test <- predict(fit.cv, 
                           newdata = dat[test.id, X_names])



        sigma2_bart <- mean(fit.cv$sigma^2)


        Y.cv$estimate[test.id] <- colMeans(cv.test)
        Y.cv$sd[test.id] <- sqrt(apply(cv.test, 2, var) + sigma2_bart)

        if (!is.null(just.fit.i)) break

    }
 
    Y.cv$upper_95 <- Y.cv$estimate + 1.96 * Y.cv$sd
    Y.cv$lower_95 <- Y.cv$estimate - 1.96 * Y.cv$sd
  
    return(Y.cv)
}

################################
###prepare model fitting data###
################################

load("~/ensembleDownscaleR/data/modis_aqs_matched.rda")
atl_aqs <- modis_aqs_matched |>
    mutate(time_id = as.integer(as.factor(time_id)),
           space_id = as.integer(as.factor(space_id)),
           spacetime_id = as.integer(as.factor(spacetime_id)))


##########################
###fit component models###
##########################
cv_info <- ensembleDownscaleR::create_cv(
    space.id = atl_aqs$space_id,
    time.id = atl_aqs$time_id, 
    spacetime.id = atl_aqs$spacetime_id,
    type = "spatial"
)


cmaq_cv <- ensembleDownscaleR::grm_cv(
    Y = atl_aqs$pm25,
    X = atl_aqs$cmaq,
    L = atl_aqs[, c("elevation", "forestcover",
                   "hwy_length", "lim_hwy_length", 
                   "local_rd_length", "point_emi_any")],
    M = atl_aqs[, c("tmp", "wind")],
    coords = atl_aqs[, c("x", "y")],
    space.id = atl_aqs$space_id,
    time.id = atl_aqs$time_id,
    spacetime.id = atl_aqs$spacetime_id,
    cv.object = cv_info,
    n.iter = 5000,
    burn = 1000,
    thin = 4
)

atl_aqs$cmaqgrm_model_estimate <- cmaq_cv$estimate
atl_aqs$cmaqgrm_model_sd <- cmaq_cv$sd



modis_cv <- ensembleDownscaleR::grm_cv(
    Y = atl_aqs$pm25,
    X = atl_aqs$aod,
    L = atl_aqs[, c("elevation", "forestcover",
                   "hwy_length", "lim_hwy_length", 
                   "local_rd_length", "point_emi_any")],
    M = atl_aqs[, c("tmp", "wind", "cmaq", "tempaod", 
                   "windaod", "elevationaod")],
    coords = atl_aqs[, c("x", "y")],
    space.id = atl_aqs$space_id,
    time.id = atl_aqs$time_id,
    spacetime.id = atl_aqs$spacetime_id,
    cv.object = cv_info,
    n.iter = 5000,
    burn = 1000,
    thin = 4
)


atl_aqs$modisgrm_model_estimate <- modis_cv$estimate
atl_aqs$modisgrm_model_sd <- modis_cv$sd



Y_name <- "pm25"
X_names <- c("cmaq", "aod", "elevation", "forestcover",
             "hwy_length", "lim_hwy_length", "local_rd_length", 
             "point_emi_any", "tmp", "wind", "tempaod", 
             "windaod", "elevationaod",
             "x", "y")
bart_fit_cv <- bart_cv(
    dat = atl_aqs[, c(Y_name, X_names)],
    Y_name = Y_name,
    X_names = X_names,
    cv.object = cv_info,
    space.id = atl_aqs$space_id,
    time.id = atl_aqs$time_id,
    spacetime.id = atl_aqs$spacetime_id
)
atl_aqs$bart_model_estimate <- bart_fit_cv$estimate
atl_aqs$bart_model_sd <- bart_fit_cv$sd

atl_aqs <- atl_aqs |>
    filter(!is.na(modisgrm_model_estimate),
           !is.na(cmaqgrm_model_estimate),
           !is.na(bart_model_estimate))

atl_aqs$time_id <- as.integer(as.factor(atl_aqs$time_id))
atl_aqs$space_id <- as.integer(as.factor(atl_aqs$space_id))
atl_aqs$spacetime_id <- as.integer(as.factor(atl_aqs$spacetime_id))

#rmse check
sqrt(mean((atl_aqs$cmaqgrm_model_estimate - atl_aqs$pm25)^2))
sqrt(mean((atl_aqs$modisgrm_model_estimate - atl_aqs$pm25)^2))
sqrt(mean((atl_aqs$bart_model_estimate - atl_aqs$pm25)^2))

#coverage check
mean(atl_aqs$pm25 > atl_aqs$cmaqgrm_model_estimate - 1.96 * atl_aqs$cmaqgrm_model_sd &
         atl_aqs$pm25 < atl_aqs$cmaqgrm_model_estimate + 1.96 * atl_aqs$cmaqgrm_model_sd)
mean(atl_aqs$pm25 > atl_aqs$modisgrm_model_estimate - 1.96 * atl_aqs$modisgrm_model_sd &
            atl_aqs$pm25 < atl_aqs$modisgrm_model_estimate + 1.96 * atl_aqs$modisgrm_model_sd)
mean(atl_aqs$pm25 > atl_aqs$bart_model_estimate - 1.96 * atl_aqs$bart_model_sd &
            atl_aqs$pm25 < atl_aqs$bart_model_estimate + 1.96 * atl_aqs$bart_model_sd)

usethis::use_data(atl_aqs, overwrite = TRUE)

#############################
###prepare prediction data###
#############################
load("../data/atl_aqs.rda")
cmaq_fit <- ensembleDownscaleR::grm(
    Y = atl_aqs$pm25,
    X = atl_aqs$cmaq,
    L = atl_aqs[, c("elevation", "forestcover",
                   "hwy_length", "lim_hwy_length", 
                   "local_rd_length", "point_emi_any")],
    M = atl_aqs[, c("tmp", "wind")],
    coords = atl_aqs[, c("x", "y")],
    space.id = atl_aqs$space_id,
    time.id = atl_aqs$time_id,
    spacetime.id = atl_aqs$spacetime_id,
    n.iter = 5000,
    burn = 1000,
    thin = 4
)

modis_fit <- ensembleDownscaleR::grm(
    Y = atl_aqs$pm25,
    X = atl_aqs$aod,
    L = atl_aqs[, c("elevation", "forestcover",
                   "hwy_length", "lim_hwy_length", 
                   "local_rd_length", "point_emi_any")],
    M = atl_aqs[, c("tmp", "wind", "cmaq", "tempaod", 
                   "windaod", "elevationaod")],
    coords = atl_aqs[, c("x", "y")],
    space.id = atl_aqs$space_id,
    time.id = atl_aqs$time_id,
    spacetime.id = atl_aqs$spacetime_id,
    n.iter = 5000,
    burn = 1000,
    thin = 4
)

bart_fit <- dbarts::bart2(formula = as.formula(paste0(Y_name, " ~ . ")),
                        data = atl_aqs[, c(Y_name, X_names)],
                        keepTrees = T)



load("~/ensembleDownscaleR/data/modis_full.rda")
atl_grid <- modis_full

##preds
atl_grid <- atl_grid |>
    mutate(time_id = as.integer(as.factor(time_id)),
           space_id = as.integer(as.factor(space_id)),
           spacetime_id = as.integer(as.factor(spacetime_id)))


cmaq_pred <- ensembleDownscaleR::grm_pred(
    grm.fit = cmaq_fit,
    X = atl_grid$cmaq,
    L = atl_grid[, c("elevation", "forestcover",
                   "hwy_length", "lim_hwy_length", 
                   "local_rd_length", "point_emi_any")],
    M = atl_grid[, c("tmp", "wind")],
    coords = atl_grid[, c("x", "y")],
    space.id = atl_grid$space_id,
    time.id = atl_grid$time_id,
    spacetime.id = atl_grid$spacetime_id,
    verbose = T
)

modis_pred <- ensembleDownscaleR::grm_pred(
    grm.fit = modis_fit,
    X = atl_grid$aod,
    L = atl_grid[, c("elevation", "forestcover",
                   "hwy_length", "lim_hwy_length", 
                   "local_rd_length", "point_emi_any")],
    M = atl_grid[, c("tmp", "wind", "cmaq", "tempaod", 
                   "windaod", "elevationaod")],
    coords = atl_grid[, c("x", "y")],
    space.id = atl_grid$space_id,
    time.id = atl_grid$time_id,
    spacetime.id = atl_grid$spacetime_id,
    verbose = T
)

bart_pred <- predict(
    bart_fit,
    newdata = atl_grid[, X_names]
)

atl_grid$cmaqgrm_model_estimate <- cmaq_pred$estimate
atl_grid$cmaqgrm_model_sd <- cmaq_pred$sd

atl_grid$modisgrm_model_estimate <- modis_pred$estimate
atl_grid$modisgrm_model_sd <- modis_pred$sd

sigma2_bart <- mean(bart_fit$sigma^2)
atl_grid$bart_model_estimate <- colMeans(bart_pred)
atl_grid$bart_model_sd <- sqrt(apply(bart_pred, 2, var) + sigma2_bart)


usethis::use_data(
    atl_grid, 
    overwrite = TRUE
)
