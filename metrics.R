# Evaluation metrics of SurvNMF fits: Uno's C-index, integrated Brier score
# and Cox log-likelihood (partial log-likelihood on the training set,
# Verweij and Van Houwelingen on the test set).

# ---- Evaluation ------------------------------------------------------------
# The metrics use the linear predictors eta = W beta. Test W always comes from
# predict.SurvNMF (W from X given H, without the survival term). Training W
# comes either from predict.SurvNMF too (same scale as the test risk scores)
# or from the fit itself (fit$W, which also uses the survival term).

# Cox partial log-likelihood (Breslow ties) of the linear predictor eta
cox_loglik = function(time, status, eta) {
    eta = eta - max(eta)  # the partial likelihood is invariant to shifts of eta
    # sum of exp(eta) over the risk set {j: t_j >= t_i}, ties included
    o = order(time)
    rs_sum = numeric(length(time))
    rs_sum[o] = rev(cumsum(rev(exp(eta[o]))))[match(time[o], time[o])]
    sum(status*(eta - log(rs_sum)))
}

# Verweij and Van Houwelingen (1993) predictive partial log-likelihood of the
# test set: l_{train+test}(beta_train) - l_train(beta_train)
vvh_loglik = function(y_train, eta_train, y_test, eta_test) {
    cox_loglik(c(y_train[,1], y_test[,1]), c(y_train[,2], y_test[,2]),
               c(eta_train, eta_test)) -
        cox_loglik(y_train[,1], y_train[,2], eta_train)
}

# Breslow estimator of the baseline cumulative hazard (step function)
breslow_cumhaz = function(time, status, eta) {
    ev = sort(unique(time[status == 1]))
    h = vapply(ev, \(t) sum(status[time == t])/sum(exp(eta[time >= t])), 0)
    stepfun(ev, c(0, cumsum(h)))
}

# Kaplan-Meier estimator of the censoring survival function: G(t) and G(t-),
# with the times and values of the KM curve
censoring_km = function(time, status) {
    km = survival::survfit(survival::Surv(time, 1 - status) ~ 1)
    list(G=stepfun(km$time, c(1, km$surv)),
         G_minus=stepfun(km$time, c(1, km$surv), right=TRUE),
         time=km$time, surv=km$surv)
}

# p-quantile of the censoring distribution: first time t with 1 - G(t) >= p.
# If the KM curve never reaches it, the last time of the curve (the end of
# the follow-up) is returned.
censoring_quantile = function(cens, p) {
    reached = cens$surv <= 1 - p + sqrt(.Machine$double.eps)
    if (any(reached)) cens$time[which(reached)[1]] else max(cens$time)
}

# IPCW Brier score (Graf et al., 1999) at each of the times, with surv the
# n_test x length(times) matrix of predicted survival probabilities S(t | x)
brier_ipcw = function(time, status, surv, times, cens) {
    w_event = ifelse(status == 1, 1/cens$G_minus(time), 0)
    vapply(seq_along(times), \(k) {
        t = times[k]
        mean(surv[, k]^2*(time <= t)*w_event +
             (1 - surv[, k])^2*(time > t)/cens$G(t))
    }, 0)
}

# Uno's C-index (Uno et al., 2011): concordance over the pairs with T_i < T_j,
# d_i = 1 and T_i < tau, weighted by 1/G(T_i-)^2 (ties in eta count 1/2).
# Higher eta = higher risk.
uno_cindex = function(time, status, eta, cens, tau) {
    w = ifelse(status == 1 & time < tau, 1/cens$G_minus(time)^2, 0)
    comparable = outer(time, time, "<")*w
    concordant = outer(eta, eta, ">") + 0.5*outer(eta, eta, "==")
    sum(comparable*concordant)/sum(comparable)
}

# Uno's C-index, integrated Brier score and Cox log-likelihood on an evaluation
# set (y_eval, eta_eval). The baseline hazard and the censoring distribution
# (for the IPCW weights) are estimated on the training set (y_train,
# eta_train).
# in_sample: TRUE if the evaluation set is the training set. The log-likelihood
#   is then the partial log-likelihood of the training set, otherwise the
#   Verweij and Van Houwelingen log-likelihood of the evaluation set.
# tau: truncation time of the C-index and upper bound of the IBS integral
#   (default: the tau_quantile-quantile of the training censoring
#   distribution, so that G > 1 - tau_quantile on [0, tau) and the IPCW
#   weights stay bounded; the same tau for the training and test sets).
evaluate_set = function(y_train, eta_train, y_eval, eta_eval, in_sample=FALSE,
                        tau=NULL, tau_quantile=0.9) {
    time = y_eval[,1]
    status = y_eval[,2]
    cens = censoring_km(y_train[,1], y_train[,2])
    if (is.null(tau)) tau = censoring_quantile(cens, tau_quantile)

    c_uno = uno_cindex(time, status, eta_eval, cens, tau)

    # Integrated Brier score: the Brier score is a step function of t, which
    # changes only at the evaluation times and the jumps of the baseline hazard, so
    # it is integrated exactly on [0, tau] (BS(0) = 0) and divided by tau
    H0 = breslow_cumhaz(y_train[,1], y_train[,2], eta_train)
    grid = sort(unique(c(0, time, y_train[y_train[,2] == 1, 1])))
    grid = grid[grid < tau]
    surv = exp(-outer(exp(eta_eval), H0(grid)))
    bs = brier_ipcw(time, status, surv, grid, cens)
    ibs = sum(bs*diff(c(grid, tau)))/tau

    loglik = if (in_sample) {
        cox_loglik(time, status, eta_eval)
    } else {
        vvh_loglik(y_train, eta_train, y_eval, eta_eval)
    }

    list(c_uno=unname(c_uno), ibs=ibs, loglik=loglik, tau=tau,
         brier=data.table::data.table(time=grid, brier=bs))
}

# Unpenalised Cox model (Breslow ties) on the training W, for the fits without
# the survival term (c2 = 0, beta = 0): measures the survival information that
# the unsupervised factorisation captures. Coefficients that can't be
# estimated (e.g. a column of W equal to 0) are set to 0.
cox_on_W = function(W, y) {
    cox = survival::coxph(y ~ W, ties="breslow")
    beta = unname(coef(cox))
    beta[is.na(beta)] = 0
    beta
}

# Metrics on the training and test sets, for each training linear predictor
# ("predict": predict(fit, X_train)$W %*% beta, "fitted": fit$W %*% beta).
# beta: Cox coefficients of the linear predictors (default: those of the fit).
# Returns a table of the metrics (one row per linear predictor and set) and a
# table of the Brier score curves.
evaluate_fit = function(fit, instance, beta=fit$beta, tau_quantile=0.9) {
    y_train = instance$train$y
    y_test = instance$test$y
    eta_test = as.numeric(predict(fit, instance$test$X)$W %*% beta)
    eta_train = list(
        predict=as.numeric(predict(fit, instance$train$X)$W %*% beta),
        fitted=as.numeric(fit$W %*% beta)
    )

    res = list()
    for (lp in names(eta_train)) {
        res[[paste(lp, "train")]] = c(list(lp_train=lp, set="train"),
            evaluate_set(y_train, eta_train[[lp]], y_train, eta_train[[lp]],
                         in_sample=TRUE, tau_quantile=tau_quantile))
        res[[paste(lp, "test")]] = c(list(lp_train=lp, set="test"),
            evaluate_set(y_train, eta_train[[lp]], y_test, eta_test,
                         tau_quantile=tau_quantile))
    }

    list(
        metrics=data.table::rbindlist(lapply(res, \(r) r[c("lp_train", "set", "c_uno",
                                              "ibs", "loglik", "tau")])),
        brier=data.table::rbindlist(lapply(res, \(r) cbind(lp_train=r$lp_train,
                                               set=r$set, r$brier)))
    )
}

