library(devtools) 
library(dplyr)       # Data manipulation (0.8.0.1)
library(fBasics)     # Summary statistics (3042.89)
library(corrplot)    # Correlations (0.84)
library(psych)       # Correlation p-values (1.8.12)
library(grf)         # Generalized random forests (0.10.2)
library(rpart)       # Classification and regression trees, or CART (4.1-13)
library(rpart.plot)  # Plotting trees (3.0.6)
library(treeClust)   # Predicting leaf position for causal trees (1.1-7)
library(car)         # linear hypothesis testing for causal tree (3.0-2)
library(remotes)    # Install packages from github (2.0.1)
library(readr)       # Reading csv files (1.3.1)
library(tidyr)       # Database operations (0.8.3)
library(tibble)      # Modern alternative to data frames (2.1.1)
library(knitr)       # RMarkdown (1.21)
library(kableExtra)  # Prettier RMarkdown (1.0.1)
library(ggplot2)     # general plotting tool (3.1.0)
library(haven)       # read stata files (2.0.0)
library(aod)         # hypothesis testing (1.3.1)
library(evtree)      # evolutionary learning of globally optimal trees (1.0-7)
library(estimatr)    # simple interface for OLS estimation w/ robust std errors ()
library(causalTree)
library(sufrep)
library(xgboost)

# read data 
sampled_data_2068 <- read.csv("sampled_data_2068.csv")

# 1. CAUSAL TREE 

#set seed to make the split reproducible:
set.seed(1)
## split the data
df <- sampled_data_2068
train_fraction <- 0.8
n <- dim(df)[1]
train_idx <- sample.int(n, replace =F, size = floor(n* train_fraction))
df_train <- df[train_idx,]
df_test <- df[-train_idx,]

# 40%-40%-20% for splitting, estimation and validation
split_size <- floor(nrow(df_train)*0.5)
split_idx <- sample(nrow(df_train),replace = F, size = split_size)
df_split <- df_train[split_idx,]
df_est <- df_train[-split_idx,]

# fit the tree
ct_unpruned <- honest.causalTree(visit ~ f0 + f1 + f2 + f3 + f4 + f5 + f6 + f7 + f8 + f9 + f10 + f11, 
                                 data = df_split,
                                 est_data = df_est,
                                 treatment = df_split$treatment,
                                 est_treatment = df_est$treatment,
                                 split.Rule = "CT",
                                 cv.option = "TOT",
                                 cp = 0,
                                 split.Honest = TRUE,
                                 cv.Honest = TRUE,
                                 minsize = dim(df_split)[1]/30,
                                 HonestSampleSize = nrow(df_est))


# cross validation, prune the tree by cross validation to avoid overfitting
ct_cptable <- as.data.frame(ct_unpruned$cptable)

# Obtain optimal complexity parameter to prune tree.
selected_cp <- which.min(ct_cptable$xerror)
optim_cp_ct <- ct_cptable[selected_cp, "CP"]

# Prune the tree at optimal complexity parameter.
ct_pruned <- prune(tree=ct_unpruned, cp=optim_cp_ct)

# predict point estimation (on estimation sample)
tauhat_ct_est <- predict(ct_pruned, newdata=df_est)

num_leaves <- length(unique(tauhat_ct_est))  # There are as many leaves as there are predictions
df_est$leaf <- factor(tauhat_ct_est, labels = seq(num_leaves))

# Run the regression
ols_ct <- lm_robust(visit ~ 0 + leaf + treatment:leaf, data=df_est)
ols_ct_summary <- summary(ols_ct)
te_summary <- coef(ols_ct_summary)[(num_leaves+1):(2*num_leaves), c("Estimate", "Std. Error")]


# predict point estimation (on test sample)
tauhat_ct_test <- predict(ct_pruned, newdata=df_test)
rpart.plot(
  x=ct_pruned,        # Pruned tree
  type=3,             # Draw separate split labels for the left and right directions
  fallen=TRUE,        # Position the leaf nodes at the bottom of the graph
  leaf.round=1,       # Rounding of the corners of the leaf node boxes
  extra=100,          # Display the percentage of observations in the node
  branch=.1,          # Shape of the branch lines
  box.palette="RdBu") # Palette for coloring the node



# Covariate Heterogeneity
# We want to know that how much the average level of each covariate changes across leaves.

# Null hypothesis: the mean is equal across all leaves
covariate_names <-c("f0", "f1", "f2", "f3", "f4", "f5", "f6", "f7", "f8", "f9", "f10", "f11")
hypothesis <- paste0("leaf1 = leaf", seq(2, num_leaves))
means_per_leaf <- matrix(nrow = num_leaves, ncol = num_leaves)
significance <- matrix(nrow = 2, ncol=12)
# Regress each covariate on leaf assignment to means p
cov_means <- lapply(covariate_names, function(covariate) {
  lm_robust(as.formula(paste0(covariate, ' ~ 0 + leaf')), data = df_est)
})

cov_means
# Extract the mean and standard deviation of each covariate per leaf
cov_table <- lapply(cov_means, function(cov_mean) {
  as.data.frame(t(coef(summary(cov_mean))[,c("Estimate", "Std. Error")]))
})

# Test if means are the same across leaves
cov_ftests <- sapply(cov_means, function(cov_mean) {
  # Sometimes the regression has no residual (SSE = 0), 
  # so we cannot perform an F-test
  tryCatch({
    linearHypothesis(cov_mean, hypothesis)[2, c("Chisq","Pr(>Chisq)")]
  },
  error = function(cond) {
    message(paste0("Error message during F-test for`", cov_mean$terms[[2]], "`:"))
    message(cond)
    return(c("Chisq","Pr(>Chisq)"))
  })
})

# 2.CAUSAL FORESTS
cf <- causal_forest(
  X = as.matrix(df_train[,covariate_names]),
  Y = df_train$visit,
  W = df_train$treatment,
  num.trees=200) 

ggplot(data.frame(W.hat = cf$W.hat, W = factor(cf$W.orig))) +
  geom_histogram(aes(x = W.hat, y = stat(density), fill = W), alpha=0.3, position = "identity") +
  geom_density(aes(x = W.hat, color = W)) +
  xlim(0,1) +
  labs(title = "Causal forest propensity scores",
       caption = "The propensity scores are learned via GRF's regression forest")

DF <- data.frame(
  W          = df_train$treatment,
  e.bar      = mean(cf$W.hat),
  e.residual = cf$W.hat - mean(cf$W.hat)
)
best.linear.predictor <- lm(W ~ e.bar + e.residual + 0, data = DF)
blp.summary <- lmtest::coeftest(best.linear.predictor,
                                vcov = sandwich::vcovCL,
                                type = "HC3")
dimnames(blp.summary)[[2]][4] <- gsub("[|]", "", dimnames(blp.summary)[[2]][4])
blp.summary[, 4] <- ifelse(blp.summary[, 3] < 0, 1 - blp.summary[, 4] / 2, blp.summary[, 4] / 2)


oob_pred <- predict(cf, estimate.variance=TRUE)
oob_tauhat_cf <- oob_pred$predictions
oob_tauhat_cf_se <- sqrt(oob_pred$variance.estimates)

test_pred <- predict(cf, newdata=as.matrix(df_test[covariate_names]), estimate.variance=TRUE)
tauhat_cf_test <- test_pred$predictions
tauhat_cf_test_se <- sqrt(test_pred$variance.estimates)


# the histogram of out-of-bag CATE estimates
hist(oob_tauhat_cf, main="Causal forests: out-of-bag CATE")

# grf package also produces a measure of variable importance that indicates how often a variable was used in a tree split
var_imp <- c(variable_importance(cf))
names(var_imp) <- covariate_names
sorted_var_imp <- sort(var_imp, decreasing=TRUE)
sorted_var_imp

#3. X-learner using xgboost as the base-learner:
#list all of the covariates:
covariate_list <- c("f0", "f1", "f2", "f3", "f4",
                    "f5", "f6", "f7", "f8", "f9",
                    "f10", "f11")

x_learner_xgb <- function(df, covariate_list = covariate_list,
                          params = list(objective = "binary:logistic", eval_metric = "auc", eta = "0.1", 
                                        alpha = 1, max_depth = 4, colsample_bylevel = 0.95, 
                                        subsample = 0.9)
){
  n <- dim(df)
  #split into the valid data and train_data and get the data requied:
  vali_frac <- 0.25
  vali_idx <- sample.int(n, replace = FALSE, size = floor(n * vali_frac))
  df_train <- df[-vali_idx, ]
  df_ctl_train <- df_train[df_train$treatment == 0, ]
  df_tr_train <- df_train[df_train$treatment == 1, ]
  df_valid <- df[vali_idx, ]
  df_ctl_valid <- df_valid[df_valid$treatment == 0, ]
  df_tr_valid <- df_valid[df_valid$treatment == 1, ]
  X_tr_train <- df_tr_train[, covariate_list]
  X_ctl_train <- df_ctl_train[, covariate_list]
  X_tr_valid <- df_tr_valid[, covariate_list]
  X_ctl_valid <- df_ctl_valid[, covariate_list]
  Y_tr_train <- df_tr_train$visit
  Y_ctl_train <- df_ctl_train$visit
  Y_tr_valid <- df_tr_valid$visit
  Y_ctl_valid <- df_ctl_valid$visit
  df_tr <- df[df$treatment == 0, ]
  X_tr <- df_tr[, covariate_list]
  Y_tr <- df_tr$visit
  df_ctl <- df[df$treatment == 1, ]
  X_ctl <- df_ctl[, covariate_list]
  Y_ctl <- df_ctl$visit
  #Estimate the response function for both categories:
  #First on treatment = 0:
  train_data0 <- xgb.DMatrix(data.matrix(X_ctl_train), label = Y_ctl_train)
  valid_data0 <- xgb.DMatrix(data.matrix(X_ctl_valid), label = Y_ctl_valid)
  watchlist = list(train = train_data0, eval_1 = valid_data0)
  response_model1 <- xgb.train(data = train_data0, params = params, nround = 100, watchlist)
  #Then on treatment = 1:
  train_data1 <- xgb.DMatrix(data.matrix(X_tr_train), label = Y_tr_train)
  valid_data1 <- xgb.DMatrix(data.matrix(X_tr_valid), label = Y_tr_valid)
  watchlist = list(train = train_data1, eval_1 = valid_data1)
  response_model2 <- xgb.train(data = train_data1, params = params, nround = 100, watchlist)
  #Compute the imputed treatment effect on the other group:
  D0 <- predict(response_model2, xgb.DMatrix(data.matrix(X_ctl))) - Y_ctl
  D1 <- Y_tr - predict(response_model1, xgb.DMatrix(data.matrix(X_tr)))
  #Compute the cross-estimate for the second stage model:
  second_stage_model1 <- regression_forest(X_tr, D1, num.trees = 100)
  second_stage_model0 <- regression_forest(X_ctl, D0, num.trees = 100)
  #Fit a propensity score model:
  train_data_psm <- xgb.DMatrix(data.matrix(df[, covariate_list]), label = df$treatment)
  psm <- xgb.train(data = train_data_psm, params = params, nround = 100)
  #Predict the treatment effect here:
  W <- df$treatment
  preds0 <- predict(second_stage_model0, df[, covariate_list])$predictions
  preds1 <- predict(second_stage_model1, df[, covariate_list])$predictions
  psm_hat <- predict(psm, train_data_psm)
  tau_xlearner <- (1 - psm_hat) * preds1 + psm_hat * preds0
  return(list(tau_xlearner = tau_xlearner, model2_tr = second_stage_model1,
              model2_ctl = second_stage_model0, psm_model = psm,
              preds0 = preds0, preds1 = preds1))
}
output1 <- x_learner_xgb(df_train, covariate_list)
x_learner_prediction <- function(newdata, xlearner, covariate_list = covariate_list){
  X_test <- newdata[, covariate_list]
  X_test_mat <- xgb.DMatrix(data.matrix(X_test))
  ehat_test <- predict(xlearner$psm_model, X_test_mat)
  predict1_test <- predict(xlearner$model2_tr, X_test)$predictions
  predict0_test <- predict(xlearner$model2_ctl, X_test)$predictions
  tauhat_xl_test <- (1 - ehat_test) * predict1_test + ehat_test * predict0_test
  return(list(tauhat_xl_test = tauhat_xl_test, ps = ehat_test,
              predict1_test = predict1_test, predict0_test = predict0_test))
}
test_output <- x_learner_prediction(df_test, output1, covariate_list)
tauhat_xl_test <- test_output$tauhat_xl_test
ps_xl_test <- test_output$ps
mean(tauhat_xl_test)#mean of the cate on the test data is 0.00548479

#Perform sensitivity analysis on the X-learner, the sensitivity, each time we remove one of the covariate 
#and refit the whole model here and compare the difference between the prediction here.
#is calculated as 1 - rank correlation between the original cate and new cate.
#larger difference means more sensitive here.
sensitivity_analysis <- function(df, covariate_list = covariate_list, original_tau){
  n_covari <- length(covariate_list)
  output <- data.frame(sensitivity = rep(0, n_covari), covariate = covariate_list)
  for(i in 1:n_covari){
    cur_covariate_list <- covariate_list[-i]
    estimated_tau <- x_learner_xgb(df, cur_covariate_list)$tau_xlearner
    output$sensitivity[i] <- 1 - cor(original_tau, estimated_tau)
  }
  return(output)
}
sensitivity_rank <- sensitivity_analysis(df_train, covariate_list, output1$tau_xlearner)
#The sensitivity rank is here:
#sensitivity covariate, 1 - corr(original_tau, sensitivized_tau, "spearman")
#1    0.03456739        f0
#2    0.03172034        f1
#3    0.05295433        f2 
#4    0.03207847        f3
#5    0.03109138        f4
#6    0.03204916        f5
#7    0.03429065        f6
#8    0.03066192        f7
#9    0.05550628        f8
#10   0.04413891        f9
#11   0.03165127       f10
#12   0.03104288       f11


#Making the X-learner estimator doubly robust here:
doubly_robust_prediction <- function(newdata, outcome1, outcome0, covariate_list = covariate_list,
                                     ps){
  treatment_vec <- newdata$treatment
  outcome_vec <- newdata$visit
  cate_dr <- mean(treatment_vec * outcome_vec/ ps - (1 - treatment_vec) * outcome_vec/(1 - ps) -
                    outcome1 * (treatment_vec  - ps)/ps - outcome0 * (treatment_vec - ps)/(1 - ps))
  return(cate_dr)
}
#doubly robust estimator here:
cate_dr_test <- doubly_robust_prediction(df_test, test_output$predict1_test,
                                         test_output$predict0_test, covariate_list = covariate_list,
                                         ps_xl_test)#0.0071289, much more consistent here.

#Implement the T-learner, the performance may not be very well here
t_learner <- function(df, covariate_list = covariate_list,
                      params = list(objective = "binary:logistic", eval_metric = "auc", eta = "0.1" , 
                                    alpha = 1, max_depth = 4, colsample_bylevel = 0.8, 
                                    subsample = 0.8)){
  #Then on treatment = 1:
  df_ctl <- df[df$treatment == 0, ]
  df_tr <- df[df$treatment == 1, ]
  n_ctl <- nrow(df_ctl)
  valid_idx_ctl <- sample.int(n_ctl, round(0.2 * n_ctl), replace = FALSE)
  df_train_ctl <- df_ctl[-valid_idx_ctl, ]
  df_valid_ctl <- df_ctl[valid_idx_ctl, ]
  X_train_ctl <- df_train_ctl[, covariate_list]
  Y_train_ctl <- df_train_ctl$visit
  X_valid_ctl <- df_valid_ctl[, covariate_list]
  Y_valid_ctl <- df_valid_ctl$visit
  train_data_ctl <- xgb.DMatrix(data.matrix(X_train_ctl), label = Y_train_ctl)
  valid_data_ctl <- xgb.DMatrix(data.matrix(X_valid_ctl), label = Y_valid_ctl)
  watchlist = list(train = train_data_ctl, eval_1 = valid_data_ctl)
  Model_tr <- xgb.train(data = train_data_ctl, params = params,  nround = 100, watchlist = watchlist)
  n_tr <- nrow(df_tr)
  valid_idx_tr <- sample.int(n_tr, round(0.2 * n_tr), replace = FALSE)
  df_train_tr <- df_tr[-valid_idx_tr, ]
  df_valid_tr <- df_tr[valid_idx_tr, ]
  X_train_tr <- df_train_tr[, covariate_list]
  Y_train_tr <- df_train_tr$visit
  X_valid_tr <- df_valid_tr[, covariate_list]
  Y_valid_tr <- df_valid_tr$visit
  train_data_tr <- xgb.DMatrix(data.matrix(X_train_tr), label = Y_train_tr)
  valid_data_tr <- xgb.DMatrix(data.matrix(X_valid_tr), label = Y_valid_tr)
  watchlist = list(train = train_data_tr, eval_1 = valid_data_tr)
  Model_ctl <- xgb.train(data = train_data_tr, params = params, nround = 100, watchlist = watchlist)
  return(list(Model_tr = Model_tr, Model_ctl = Model_ctl))
}
t_learner_prediction <- function(newdata, tlearner, covariate_list = covariate_list){
  X_tr <- newdata[newdata$treatment == 1, covariate_list]
  X_ctl <- newdata[newdata$treatment == 0, covariate_list]
  mu_tr_hat <- predict(tlearner$Model_tr, xgb.DMatrix(data.matrix(X_tr)))
  mu_ctl_hat <- predict(tlearner$Model_ctl, xgb.DMatrix(data.matrix(X_ctl)))
  estimated_cate <- mean(mu_tr_hat) - mean(mu_ctl_hat)
  return(list(estimated_cate = estimated_cate, 
              mu_tr_hat = mu_tr_hat,
              mu_ctl_hat = mu_ctl_hat))
}
#Not a trustworthy estimation:
t_learner_output_test <- t_learner_prediction(df_test, t_learner(df_train, covariate_list), covariate_list)
t_learner_output_test$estimated_cate#-0.003861, doens't work well here.

cate_df1 <- data.frame(causalforest = tauhat_cf_test,
                      causaltree = tauhat_ct_test,
                      xlearner = tauhat_xl_test)

#To evaluate them:
cate_result <- read.csv("cate_df.csv")
#Evaluate the treatment effect estimation, draw the qini_curve(cumulative uplift effect)
#Input is the treatment vector and the predicted-uplift.
qini_curve <- function(treatment_vec, predicted_uplift){
  treatment_vec <- treatment_vec[order(predicted_uplift)]
  predicted_uplift <- sort(predicted_uplift)
  n_obs <- length(predicted_uplift)
  qini_value <- rep(0, n_obs)
  for(t in 1:n_obs){
    cur_treatment_vec <- treatment_vec[1:t]
    cur_predicted_uplift <- predicted_uplift[1:t]
    treatment_idx <- which(cur_treatment_vec == 1)
    control_idx <- which(cur_treatment_vec == 0)
    n_tT <- length(treatment_idx)
    n_tC <- length(control_idx)
    Y_tT <- sum(cur_predicted_uplift[treatment_idx])
    Y_tC <- sum(cur_predicted_uplift[control_idx])
    if((n_tT == 0) | (n_tC == 0)){
      qini_value[t] <- 0
    }
    else{
      qini_value[t] <- (Y_tT/n_tT - Y_tC / n_tC) * sqrt((n_tT + n_tC))
    }
  }
  return(qini_value)
}