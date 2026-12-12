library(data.table)
library(batchtools)
reg = makeExperimentRegistry(file.dir="registries/experiment1_20261212", seed=1)

devtools::install_local("../SurvNMF")

clearRegistry()
problem1 = function(data, job, n, p_ratio, k_tot, k_star, snr, pcens, maxt,
    train_split, empirical=FALSE, w_mean=2, h_mean=2, idd_noise=0) {
    data = simulate_data_hals(
        n=n,
        p_ratio=p_ratio,
        k_tot=k_tot,
        k_star=k_star,
        snr=snr,
        pcens=pcens,
        maxt=maxt, 
        train_split=train_split,
        w_mean=w_mean,
        h_mean=h_mean,
        iid_noise=iid_noise,
        empirical=empirical,
        lambda=4, nu=5
    )
}
addProblem(name="problem1", data=NULL, fun=problem1, seed=42)

get_risk_set = function(y, t) {
    return(y[,1]>=t)
}
# Smallest penalties setting beta (resp. W) to 0: largest absolute gradient of
# the Cox negative log-likelihood in beta at beta = 0, and largest gradient of
# the NMF loss in W at W = 0, given H
estimate_lambda_max = function(W, y, X, H) {
    haz = rep(1, nrow(W))
    rs <- 1*t(sapply(y[,1], \(ti) get_risk_set(y, ti)))
    P = haz %*% t(1/(rs%*%haz)) * t(rs)
    mu = P%*%y[,2] - y[,2]
    lambda_max_beta = max(abs(t(W)%*%mu))
    lambda_max_W = max(X%*%t(H))
    return(list(beta=lambda_max_beta, W=lambda_max_W))
}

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
         brier=data.table(time=grid, brier=bs))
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
        metrics=rbindlist(lapply(res, \(r) r[c("lp_train", "set", "c_uno",
                                              "ibs", "loglik", "tau")])),
        brier=rbindlist(lapply(res, \(r) cbind(lp_train=r$lp_train,
                                               set=r$set, r$brier)))
    )
}

hals_cox_wrapper = function(
    data, job, instance, seed, k, eta, alpha1, lambda1, alpha2, lambda2,
    maxiter=2000, n_inits=10, tol=1e-06,
    center=FALSE, scale=FALSE, scale_frob=FALSE
) {
    c1 = 1-eta
    c2 = eta
    fit0 = SurvNMF(
        instance$train$X, instance$train$y, k=k, c1=1, c2=0,
        alpha1=0, lambda1=0, alpha2=0, lambda2=0,
        n_inits=n_inits, maxiter=maxiter,
        verbose=FALSE, print_freq=1000, tol=tol,
        use_cpp=TRUE, use_cd=FALSE,
        center=center, scale=scale, scale_frob=scale_frob
    )
    if (eta!=0) {
        lambda_max = estimate_lambda_max(fit0$W, instance$train$y,
                                         instance$train$X, fit0$H)
        lambda1 = lambda1*(c2/nrow(instance$train$X))*lambda_max$beta/max(alpha1, 1e-03)
        lambda2 = lambda2*c1*lambda_max$W/max(alpha2, 1e-03)
        fit = SurvNMF(
            instance$train$X, instance$train$y, k=k, c1=c1, c2=c2,
            alpha1=alpha1, lambda1=lambda1, alpha2=alpha2, lambda2=lambda2,
            n_inits=n_inits, maxiter=maxiter,
            verbose=FALSE, print_freq=1000, tol=tol,
            use_cpp=TRUE, use_cd=FALSE,
            center=center, scale=scale, scale_frob=scale_frob
        )
    } else fit = fit0

    # Without the survival term (c2 = 0), beta = 0: the metrics then use the
    # coefficients of a Cox model fitted afterwards on the training W
    beta_posthoc = c2 <= 0
    beta_eval = if (beta_posthoc) cox_on_W(fit$W, instance$train$y) else fit$beta

    pred = predict(fit, instance$test$X)
    pred$eta = as.numeric(pred$W %*% beta_eval)
    eval = evaluate_fit(fit, instance, beta=beta_eval)
    eval$metrics[, beta_posthoc := beta_posthoc]

    return(list(data=instance, W=fit$W, H=fit$H, beta=fit$beta,
                beta_eval=beta_eval, beta_posthoc=beta_posthoc,
                pred=pred, metrics=eval$metrics, brier=eval$brier, fit=fit))
}
addAlgorithm(name="hals_cox", fun=hals_cox_wrapper)

pdes = list(
    problem1=CJ(
        n=100,
        p_ratio=c(1e-1, 1, 10),
        k_tot=5,
        k_star=c(3),
        snr=c(1e-3, 1e-2, 1e-1, 1),
        pcens=0.1,
        maxt=5,
        train_split=0.8,
        empirical=TRUE,
        w_mean=2,
        h_mean=2,
        idd_noise=0)
)

ades = list(
    hals_cox=CJ(
        k=c(3, 5),
        eta=c(0, 0.2, 0.5, 0.8),
        alpha1=c(0, 0.2, 0.5),
        lambda1=c(pracma::logspace(-2, 0, n=20)),
        alpha2=c(0, 0.2, 0.5),
        lambda2=c(pracma::logspace(-2, 0, n=20)),
        seed=42,
        maxiter=2000,
        tol=1e-08,
        n_inits=100
    )
)
addExperiments(pdes, ades, repls=20)

tab = unwrap(getJobPars())

test1 = testJob(360)

test1 = testJob(3601)

test1 = testJob(41)

test2 = testJob(1800)

test2 = testJob(5276)

plot(test1$nmf$crit$crit[-1], log="xy")

any(diff(test2$crit)>0)
which(diff(test2$crit)>0)

library(benchbatch)
resources = list(
    walltime=60*60*24,
    ntasks=400,
    mem="10G",
    log="logs",
    partition="normal")
benchbatch::run(reg, cluster="pegasus", resources=resources, resubmit_not_finished=T,
    resubmit_errors=F)

getStatus()
